#include "../core/integrator.h"
#include "wavefront.h"
#include "../materials/virtualtexture.h"
#include "full_pose_shutter.h"

#include "../math/RayMatrix.h"
#include "../math/float.h"
// #define DEBUG
#include "RcppThread.h"
#include "RProgress.h"
#include "../core/adaptivesampler.h"
#include "../core/color.h"
#include "../math/mathinline.h"
#include "../math/filter.h"
#include "../math/sampler.h"
#include "../core/PreviewDisplay.h"
#include "../core/oidn_aux.h"
#include "../core/render_jobs.h"
#include "../volumes/boundary.h"
#include "../core/oidn_denoiser.h"
#include "../utils/raylog.h"

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <future>
#include <limits>
#include <thread>

void pathtracer(std::size_t numbercores, std::size_t nx, std::size_t ny, std::size_t ns, int debug_channel,
                Float min_variance, std::size_t min_adaptive_size,
                RayMatrix& rgb_output, RayMatrix& normalOutput, RayMatrix& albedoOutput,
                RayMatrix& alpha_output,
                RayMatrix& draw_rgb_output,
                bool progress_bar, int sample_method, int stratified_x, int stratified_y,
                bool verbose, RayCamera* cam,
                Float fov,
                hitable_list& world, hitable_list& hlist,
                Float clampval, std::size_t max_depth, std::size_t roulette_active,
                PreviewDisplay& display, IntegratorType integrator_type, random_gen* rng_override,
                WavefrontReport* wavefront_report, WavefrontContext* retained_wavefront,
                VirtualTextureCache* tiled) {
  display.volume_scene = hlist.volume_scene;
  display.InitializeNavigation(&world);
  auto navigating = [&display] {
    return display.preview && display.interactive &&
           !(display.deferred_render && display.render_requested);
  };
  if (tiled) tiled->BeginView(navigating());
  WavefrontContext local_wavefront;
  auto &context = retained_wavefront ? *retained_wavefront : local_wavefront;
  auto &wavefront_scene = context.scene;
  auto &wavefront = context.session;
  if(wavefront_report && wavefront_report->requested)
    context.BeginFrame(world, hlist, *cam, nx*ny, sample_method,
                       *wavefront_report, numbercores);

  const char* cpu_integrator = integrator_type == IntegratorType::ShadowRays ? "CPU (NEE)" :
    integrator_type == IntegratorType::BasicPathGuiding ? "CPU (RTIOW)" : "CPU (basic)";
  display.integrator_name = wavefront ? "Metal" : cpu_integrator;

  RProgress::RProgress pb_sampler("Generating Samples [:bar] :percent%");
  pb_sampler.set_width(70);
  RProgress::RProgress pb("Adaptive Raytracing [:bar] :percent%");
  pb.set_width(70);

  Environment pkg = Environment::namespace_env("rayrender");
  Function print_time = pkg["print_time"];

  if(progress_bar) {
    pb_sampler.set_total(ny);
    pb.set_total(ns);
  }
  RayMatrix rgb_output2(nx,ny,3);
  display.write_fast_output = false;
  FullPoseShutter shutter;
  if (cam->scene_camera_time) {
    auto &clock = *cam->scene_camera_time;
    clock.shutter_samples = 0;
    clock.shutter_times.clear();
    clock.shutter_pose_seconds = clock.shutter_refit_seconds = 0;
  }
  // Early spatial convergence must not remove pixels before temporal coverage.
  bool adaptive_on = min_variance > 0 && !FullPoseShutter::Enabled(*cam);
  bool has_media = hlist.volume_scene && hlist.volume_scene->has_media;
  // Opaque output discards alpha. Do not impose alpha's 64-sample safety floor
  // on every pixel merely because some distant object contains a medium.
  bool track_alpha = has_media && hlist.volume_scene->transparent_background;
  display.volume_scene = hlist.volume_scene;
  display.transparent_volume_background = hlist.volume_scene && hlist.volume_scene->transparent_background;
  if(hlist.volume_scene) {
    // Read once before workers start. The fixed distribution is retained as a
    // reproducible reference for light-tree timing and variance comparisons.
    const char *light_method = std::getenv("RAYRENDER_LIGHT_SAMPLER");
    auto method = integrator_type != IntegratorType::ShadowRays ||
        (light_method && std::string(light_method) == "fixed")
        ? VolumeLightSampler::SelectionMethod::Fixed : VolumeLightSampler::SelectionMethod::BVH;
    hlist.volume_scene->light_sampler = std::make_shared<VolumeLightSampler>(hlist, method);
    hlist.volume_scene->statistics.Reset();
  }
  adaptive_sampler adaptive_pixel_sampler(numbercores, nx, ny, ns, debug_channel,
                                          min_variance, min_adaptive_size,
                                          rgb_output,
                                          rgb_output2,
                                          normalOutput, albedoOutput,
                                          alpha_output, draw_rgb_output,
                                          adaptive_on, track_alpha);

  size_t nx_small = nx*0.25;
  size_t ny_small = ny*0.25;
  RayMatrix rgb_output_small(nx_small,ny_small,3);
  RayMatrix rgb_output_small2(nx_small,ny_small,3);
  RayMatrix draw_rgb_output_small(nx_small,ny_small,3);

  RayMatrix normal_output_small(nx_small,ny_small,3);
  RayMatrix albedo_output_small(nx_small,ny_small,3);

  RayMatrix alpha_output_small(nx_small,ny_small,1);

  adaptive_sampler adaptive_pixel_sampler_small(numbercores, nx_small, ny_small,
                                                1, debug_channel,
                                                0, 1,
                                                rgb_output_small,
                                                rgb_output_small2,
                                                normal_output_small,
                                                albedo_output_small,
                                                alpha_output_small,
                                                draw_rgb_output_small,
                                                adaptive_on, track_alpha);

#ifdef HAS_OIDN
  RayMatrix oidn_normal_output_small(nx_small, ny_small, 3);
  RayMatrix oidn_albedo_output_small(nx_small, ny_small, 3);
  RayOidnDenoiser fast_preview_denoiser;
#endif

  std::vector<random_gen > rngs;
  std::vector<random_gen > rngs_small;

  std::vector<std::unique_ptr<Sampler> > samplers;
  std::vector<std::unique_ptr<Sampler> > samplers_small;
  std::vector<unsigned int> seeds;
  std::vector<unsigned int> seeds_small;

  auto next_seed = [rng_override]() {
    Float rand_unit = rng_override ? rng_override->unif_rand() : unif_rand();
    return static_cast<unsigned int>(rand_unit * std::pow(2, 32));
  };

  seeds.reserve(nx * ny);
  for(unsigned int j = 0; j < ny; j++) {
    if(progress_bar) {
      pb_sampler.tick();
    }
    for(unsigned int i = 0; i < nx; i++) {
      seeds.push_back(next_seed());
    }
  }

  seeds_small.reserve(nx_small * ny_small);
  for(size_t j = 0; j < ny_small; j++) {
    if(progress_bar) {
      pb_sampler.tick();
    }
    for(size_t i = 0; i < nx_small; i++) {
      seeds_small.push_back(next_seed());
    }
  }

  // Diffuse normal mapping consumes both 1D and 2D samples. Always keep those
  // dimensions independent, including diffuse materials discovered by importers.
  const bool independent_dimensions = true;
  auto reset_sampler_state = [sample_method, ns, stratified_x, stratified_y, &wavefront] (
      size_t width, size_t height, const std::vector<unsigned int>& state_seeds,
      std::vector<random_gen>& state_rngs, std::vector<std::unique_ptr<Sampler> >& state_samplers) {
    state_rngs.clear();
    state_samplers.clear();
    if(wavefront) return; // GPU paths own their sampler dimensions and state.
    state_rngs.reserve(state_seeds.size());
    state_samplers.reserve(state_seeds.size());
    size_t index = 0;
    for(size_t j = 0; j < height; j++) {
      for(size_t i = 0; i < width; i++) {
        random_gen rng_single(state_seeds[index]);
        state_rngs.push_back(rng_single);
        if(sample_method == 0) {
          state_samplers.push_back(std::unique_ptr<Sampler>(new RandomSampler(rng_single)));
          state_samplers.back()->StartPixel(0,0);
        } else if (sample_method == 1) {
          state_samplers.push_back(std::unique_ptr<Sampler>(new StratifiedSampler(stratified_x, stratified_y,
                                                                                   true, 5, rng_single)));
          state_samplers.back()->StartPixel(0,0);
        } else if (sample_method == 2) {
          state_samplers.push_back(std::unique_ptr<Sampler>(new SobolSampler(ns, rng_single)));
          state_samplers.back()->StartPixel(i,j);
        } else {
          state_samplers.push_back(std::unique_ptr<Sampler>(new SobolBlueNoiseSampler(rng_single)));
          state_samplers.back()->StartPixel(i,j);
        }
        state_samplers.back()->independent_dimensions = independent_dimensions;
        state_samplers.back()->SetSampleNumber(0);
        index++;
      }
    }
  };

  reset_sampler_state(nx, ny, seeds, rngs, samplers);
  reset_sampler_state(nx_small, ny_small, seeds_small, rngs_small, samplers_small);
  random_gen rng_interactive(next_seed());
  // Opt-in plain-text progress for supervised headless development renders.
  // Read/log only on the R thread; leave sampling and the terminal bar unchanged.
  const char* progress_log = std::getenv("RAYRENDER_PROGRESS_LOG");
  const bool log_sample_progress = progress_log && std::string(progress_log) == "1";
  const auto tracing_started = std::chrono::steady_clock::now();

  auto copy_small_color = [nx_small, ny_small, nx, ny] (RayMatrix& target, RayMatrix& source) {
    Float ratio_x = (Float)nx_small/(Float)nx;
    Float ratio_y = (Float)ny_small/(Float)ny;
    for(size_t ii = 0; ii < nx; ii++) {
      for(size_t jj = 0; jj < ny; jj++) {
        int iii = (Float)ii * ratio_x;
        int jjj = (Float)jj * ratio_y;
        target(ii,jj,0) = source(iii,jjj,0);
        target(ii,jj,1) = source(iii,jjj,1);
        target(ii,jj,2) = source(iii,jjj,2);
      }
    }
  };

  auto copy_small_preview = [&adaptive_pixel_sampler, &adaptive_pixel_sampler_small, nx_small, ny_small, nx, ny]() {
    Float ratio_x = (Float)nx_small/(Float)nx;
    Float ratio_y = (Float)ny_small/(Float)ny;
    for(size_t ii = 0; ii < nx; ii++) {
      for(size_t jj = 0; jj < ny; jj++) {
        int iii = (Float)ii * ratio_x;
        int jjj = (Float)jj * ratio_y;
        adaptive_pixel_sampler.a(ii,jj,0) = adaptive_pixel_sampler_small.a(iii,jjj,0);
      }
    }
  };

#ifdef HAS_OIDN
  // Both preview resolutions follow the current switch. Bind the filter
  // on first use so a session started with denoise = FALSE can enable it.
  auto denoise_preview = [&](size_t samples) {
    if (!display.preview || !display.denoise || display.PollCloseEvent()) return;
    const bool fast = display.write_fast_output;
    auto &film = fast ? adaptive_pixel_sampler_small : adaptive_pixel_sampler;
    auto &filter = fast ? fast_preview_denoiser : *display.denoiser;
    auto &normal = fast ? oidn_normal_output_small : *display.oidn_normal_output;
    auto &albedo = fast ? oidn_albedo_output_small : *display.oidn_albedo_output;
    if (!filter.Ready()) {
      filter.Setup(film.rgb, albedo, normal, film.draw_rgb_output, film.nx, film.ny,
                   fast ? RayOidnQuality::Fast : RayOidnQuality::Balanced, false, false);
    }
    if (has_media || wavefront || FullPoseShutter::Enabled(*cam)) {
      film.copy_denoising_features(normal, albedo);
    } else if (fast ? display.oidn_fast_aux_dirty : display.oidn_aux_dirty) {
      OidnAuxRenderOptions options;
      options.samples = 1;
      options.max_depth = max_depth;
      options.max_dielectric_splits = 1;
      options.sample_method = sample_method;
      options.stratified_x = stratified_x;
      options.stratified_y = stratified_y;
      render_oidn_aux_features(numbercores, film.nx, film.ny, cam, fov, &world,
                               options, normal, albedo, [&display]() { return display.PollCloseEvent(); });
    }
    if (display.PollCloseEvent()) return;
    display.MarkOidnAuxClean(fast);
    filter.Execute();
    if (filter.ReportError()) {
      display.InvalidateOidnAux();
      return;
    }
    if (fast) copy_small_color(adaptive_pixel_sampler.draw_rgb_output, film.draw_rgb_output);
    display.MarkDenoisedPreviewReady(samples);
  };
#endif

  std::atomic<bool> render_cancelled(false);
  // Retain worker threads across full-resolution and interactive preview
  // samples. Pixel-owned RNGs and samplers keep results independent of which
  // worker executes a tile. The pool is destroyed before captured render state.
  RcppThread::ThreadPool render_pool(numbercores);

  auto report_diffusion_interior = [&hlist]() {
    if (hlist.volume_scene && hlist.volume_scene->path_diagnostics.TakeDiffusionInteriorNotice()) {
      // Console notice on the R thread, once per render, even without debug
      // logging. Avoid an R warning condition: options(warn=2) must not turn
      // unsupported camera rays into a fatal render error.
      Rcpp::Rcout << "Warning: rays starting inside active subsurface_diffusion() regions are being terminated; rendering continues. Move the camera outside or use subsurface() for interior transport.\n";
    }
  };

  // Sampled haze corrections may be signed. Clamping them before accumulation
  // would bias their expectation; ordinary rendering keeps its existing floor.
  auto sample_floor = [&hlist]() -> Float {
    return hlist.volume_scene && hlist.volume_scene->atmosphere &&
        hlist.volume_scene->atmosphere->DeferredHaze() ? -std::numeric_limits<Float>::infinity() : 0;
  };

  auto validate_wavefront_camera = [&]() {
    if(wavefront && WavefrontLightsChanged(wavefront_scene)) {
      // H/Y replace the native sky model. Recompile only after the current
      // sample completes, so no query can retain stale atmospheric pointers.
      context.BeginFrame(world, hlist, *cam, nx*ny, sample_method,
                         *wavefront_report, numbercores);
      display.integrator_name = wavefront ? "Metal" : cpu_integrator;
      if (!wavefront) {
        reset_sampler_state(nx, ny, seeds, rngs, samplers);
        reset_sampler_state(nx_small, ny_small, seeds_small, rngs_small, samplers_small);
      }
    }
  };

  auto prepare_shutter_sample = [&](size_t sample) {
    if (!shutter.Prepare(*cam, sample, seeds[0] ^ 0x9e3779b9u)) return;
    adaptive_pixel_sampler.adaptive_on = false;
    adaptive_pixel_sampler_small.adaptive_on = false;
    if (wavefront) {
      // BeginFrame updates resident mesh ranges and refits existing structures.
      // Keep accumulated render statistics instead of resetting them per pose.
      WavefrontReport update;
      update.requested = true;
      context.BeginFrame(world, hlist, *cam, nx*ny, sample_method, update, numbercores);
      wavefront_report->upload_seconds += update.upload_seconds;
      wavefront_report->acceleration_builds += update.acceleration_builds;
      wavefront_report->acceleration_refits += update.acceleration_refits;
      wavefront_report->geometry_bytes_updated += update.geometry_bytes_updated;
      if (!wavefront) {
        wavefront_report->used = false;
        wavefront_report->fallback = update.fallback;
        display.integrator_name = cpu_integrator;
        reset_sampler_state(nx, ny, seeds, rngs, samplers);
        reset_sampler_state(nx_small, ny_small, seeds_small, rngs_small, samplers_small);
        for (auto &sampler : samplers) sampler->SetSampleNumber(sample);
        for (auto &sampler : samplers_small) sampler->SetSampleNumber(sample);
      }
    }
  };

  auto render_full_sample = [&adaptive_pixel_sampler, nx, ny, ns, sample_method,
                             &rngs, &fov, &samplers, &cam, &world, &hlist,
                             clampval, sample_floor, max_depth, roulette_active, integrator_type,
                             &render_cancelled, &render_pool, &display, &report_diffusion_interior,
                             &wavefront, &wavefront_scene, wavefront_report,
                             &validate_wavefront_camera, &prepare_shutter_sample, &seeds] (size_t s) -> bool {
    render_cancelled.store(false, std::memory_order_relaxed);
    validate_wavefront_camera();
    prepare_shutter_sample(s);
    bool completed_sample;
    if(wavefront) {
      completed_sample = RenderWavefrontSample(*wavefront, wavefront_scene, *cam,
          adaptive_pixel_sampler, s, sample_method, seeds[0], max_depth, roulette_active, clampval,
          [&display] { Rcpp::checkUserInterrupt(); return display.PollCloseEvent(); }, *wavefront_report);
    } else {
    const Float sample_minimum = sample_floor();
    auto worker = [&adaptive_pixel_sampler,
                   nx, ny, ns, s,
                   &rngs, fov, &samplers,
                   cam, &world, &hlist,
                   clampval, sample_minimum, max_depth, roulette_active, integrator_type,
                   &render_cancelled] (RenderTile tile) {
                     int nx_begin = tile.x_begin, ny_begin = tile.y_begin;
                     int nx_end = tile.x_end, ny_end = tile.y_end;

                     std::vector<dielectric*> mat_stack;
                     for(int i = nx_begin; i < nx_end; i++) {
                       if(render_cancelled.load(std::memory_order_relaxed)) {
                         break;
                       }
                       for(int j = ny_begin; j < ny_end; j++) {
                         if(render_cancelled.load(std::memory_order_relaxed)) {
                           break;
                         }
                         int index = j + ny * i;
                         Ray r;
                         vec2f u2 = samplers[index]->Get2D();
                         Float weight(1.0);
                         Float u = (Float(i) + u2.xy.x) / Float(nx);
                         Float v = (Float(j) + u2.xy.y) / Float(ny);

                         if(fov >= 0) {
                           r = cam->get_ray_differential(u,v, convert_to_point3(rand_to_unit(samplers[index]->Get2D())),
                                            samplers[index]->Get1D(), 1.f/nx, 1.f/ny, std::max(Float(.125), Float(1/std::sqrt(double(ns)))));
                         } else {
                           CameraSample samp({1-u,1-v},samplers[index]->Get2D(), samplers[index]->Get1D());
                           weight = cam->GenerateRayDifferential(samp, &r, -1.f/nx, -1.f/ny, std::max(Float(.125), Float(1/std::sqrt(double(ns)))));
                         }
                         r.pri_stack = &mat_stack;
                         Float alpha = 0;
                         point3f color_sample;
                         normal3f normal_sample;
                         point3f albedo_sample;
                         color(r, &world, &hlist, max_depth, roulette_active, rngs[index],
                               samplers[index].get(), alpha,integrator_type,
                               color_sample, normal_sample, albedo_sample,
                               &render_cancelled);
                         point3f col = weight != 0 ? clamp_point(de_nan(color_sample),
                                                                 sample_minimum, clampval) * weight * cam->get_iso() : 0;
                         adaptive_pixel_sampler.add_alpha_count(i,j, alpha);
                         mat_stack.clear();
                         adaptive_pixel_sampler.add_color_main(i, j, col);
                         if(s % 2 == 0) {
                           adaptive_pixel_sampler.add_color_sec(i, j, col);
                         }
                         adaptive_pixel_sampler.add_albedo(i, j, albedo_sample);
                         adaptive_pixel_sampler.add_normal(i, j, normal_sample);
                         samplers[index]->StartNextSample();
                       }
                     }
                   };
    std::vector<std::future<void> > futures;
    auto tiles = make_render_tiles(adaptive_pixel_sampler.pixel_chunks);
    futures.reserve(tiles.size());
    for (const auto& tile : tiles)
      futures.push_back(render_pool.pushReturn(worker, tile));
    completed_sample = wait_for_render_jobs(futures, render_cancelled,
                                                 [&display] { return display.PollCloseEvent(); });
    report_diffusion_interior();
    }
    // All pixels in each original block must be complete before its error is
    // tested. Scheduling tiles must not change adaptive thresholds or splits.
    if (completed_sample && adaptive_pixel_sampler.adaptive_on &&
        ((s % 2 == 1 && s > 3 && sample_method != 2) ||
         (s % 2 == 1 && sample_method == 2 && s > 64))) {
      for (size_t k = 0; k < adaptive_pixel_sampler.size(); ++k) {
        const auto& block = adaptive_pixel_sampler.pixel_chunks[k];
        adaptive_pixel_sampler.test_for_convergence(k, s, block.endx, block.startx,
                                                     block.endy, block.starty);
      }
    }
    if (adaptive_pixel_sampler.adaptive_on) {
      if(completed_sample && s % 2 == 1 && s > 1) {
        adaptive_pixel_sampler.split_remove_chunks(s);
      }
    }
    if(completed_sample) {
      adaptive_pixel_sampler.max_s++;
    }
    return completed_sample;
  };

  auto render_small_sample = [&adaptive_pixel_sampler_small, nx_small, ny_small, sample_method,
                              &rngs_small, &fov, &samplers_small, &cam, &world, &hlist,
                              clampval, sample_floor, max_depth, roulette_active, integrator_type,
                              &render_cancelled, &render_pool, &display, &report_diffusion_interior,
                             &wavefront, &wavefront_scene, wavefront_report,
                             &validate_wavefront_camera, &prepare_shutter_sample, &seeds] (size_t s) -> bool {
    render_cancelled.store(false, std::memory_order_relaxed);
    validate_wavefront_camera();
    prepare_shutter_sample(s);
    bool completed_sample;
    if(wavefront) {
      completed_sample = RenderWavefrontSample(*wavefront, wavefront_scene, *cam,
          adaptive_pixel_sampler_small, s, sample_method, seeds[0], max_depth, roulette_active, clampval,
          [&display] { Rcpp::checkUserInterrupt(); return display.PollCloseEvent(); }, *wavefront_report);
    } else {
    const Float sample_minimum = sample_floor();
    auto worker = [&adaptive_pixel_sampler_small,
                   nx_small, ny_small, s,
                   &rngs_small, fov, &samplers_small,
                   cam, &world, &hlist,
                   clampval, sample_minimum, max_depth, roulette_active, integrator_type,
                   &render_cancelled] (RenderTile tile) {
                     int nx_begin = tile.x_begin, ny_begin = tile.y_begin;
                     int nx_end = tile.x_end, ny_end = tile.y_end;

                     std::vector<dielectric*> mat_stack;
                     for(int i = nx_begin; i < nx_end; i++) {
                       if(render_cancelled.load(std::memory_order_relaxed)) {
                         break;
                       }
                       for(int j = ny_begin; j < ny_end; j++) {
                         if(render_cancelled.load(std::memory_order_relaxed)) {
                           break;
                         }
                         int index = j + ny_small * i;
                         Ray r;
                         vec2f u2 = samplers_small[index]->Get2D();
                         Float weight(1.0);
                         Float u = (Float(i) + u2.xy.x) / Float(nx_small);
                         Float v = (Float(j) + u2.xy.y) / Float(ny_small);

                         if(fov >= 0) {
                           r = cam->get_ray_differential(u,v, convert_to_point3(rand_to_unit(samplers_small[index]->Get2D())),
                                            samplers_small[index]->Get1D(), 1.f/nx_small, 1.f/ny_small, Float(.5));
                         } else {
                           CameraSample samp({1-u,1-v},samplers_small[index]->Get2D(), samplers_small[index]->Get1D());
                           weight = cam->GenerateRayDifferential(samp, &r, -1.f/nx_small, -1.f/ny_small, Float(.5));
                         }
                         r.pri_stack = &mat_stack;
                         Float alpha = 0;
                         point3f color_sample;
                         normal3f normal_sample;
                         point3f albedo_sample;
                         color(r, &world, &hlist, max_depth, roulette_active,
                               rngs_small[index],
                               samplers_small[index].get(),
                               alpha, integrator_type,
                               color_sample, normal_sample, albedo_sample,
                               &render_cancelled);
                         point3f col = weight != 0 ? clamp_point(de_nan(color_sample),
                                                                 sample_minimum, clampval) * weight * cam->get_iso() : 0;
                         adaptive_pixel_sampler_small.add_alpha_count(i,j, alpha);
                         adaptive_pixel_sampler_small.add_albedo(i, j, albedo_sample);
                         adaptive_pixel_sampler_small.add_normal(i, j, normal_sample);
                         mat_stack.clear();
                         adaptive_pixel_sampler_small.add_color_main(i, j, col);
                         if(s % 2 == 0) {
                           adaptive_pixel_sampler_small.add_color_sec(i, j, col);
                         }
                         samplers_small[index]->StartNextSample();
                       }
                     }
                   };
    std::vector<std::future<void> > futures;
    auto tiles = make_render_tiles(adaptive_pixel_sampler_small.pixel_chunks);
    futures.reserve(tiles.size());
    for (const auto& tile : tiles)
      futures.push_back(render_pool.pushReturn(worker, tile));
    completed_sample = wait_for_render_jobs(futures, render_cancelled,
                                                 [&display] { return display.PollCloseEvent(); });
    report_diffusion_interior();
    }
    // All pixels in each original block must be complete before its error is
    // tested. Scheduling tiles must not change adaptive thresholds or splits.
    if (completed_sample && adaptive_pixel_sampler_small.adaptive_on &&
        ((s % 2 == 1 && s > 3 && sample_method != 2) ||
         (s % 2 == 1 && sample_method == 2 && s > 64))) {
      for (size_t k = 0; k < adaptive_pixel_sampler_small.size(); ++k) {
        const auto& block = adaptive_pixel_sampler_small.pixel_chunks[k];
        adaptive_pixel_sampler_small.test_for_convergence(k, s, block.endx, block.startx,
                                                     block.endy, block.starty);
      }
    }
    if (adaptive_pixel_sampler_small.adaptive_on) {
      if(completed_sample && s % 2 == 1 && s > 1) {
        adaptive_pixel_sampler_small.split_remove_chunks(s);
      }
    }
    if(completed_sample) {
      adaptive_pixel_sampler_small.max_s++;
    }
    return completed_sample;
  };

  auto render_fast_preview_sample = [&render_small_sample,
                                     &copy_small_color,
                                     &copy_small_preview,
                                     &adaptive_pixel_sampler,
                                     &adaptive_pixel_sampler_small,
                                     &display] (size_t s) -> bool {
    // Show each sample before processing camera input again. Batching several
    // low-resolution samples repeats GPU submission costs and delays movement.
    // Both films now accumulate one sample per display update, so their color,
    // denoising features, and alpha share the display's (s + 1) normalization.
    if(display.PollCloseEvent() || !render_small_sample(s)) {
      return false;
    }
    if(display.PollCloseEvent()) {
      return false;
    }
    copy_small_color(adaptive_pixel_sampler.rgb, adaptive_pixel_sampler_small.rgb);
    copy_small_color(adaptive_pixel_sampler.normalOutput, adaptive_pixel_sampler_small.normalOutput);
    copy_small_color(adaptive_pixel_sampler.albedoOutput, adaptive_pixel_sampler_small.albedoOutput);
    copy_small_preview();
    adaptive_pixel_sampler.max_s = std::max(adaptive_pixel_sampler.max_s, s + 1);
    return true;
  };

  auto reset_render_state = [&]() {
    adaptive_pixel_sampler.reset();
    adaptive_pixel_sampler_small.reset();
    if (tiled && wavefront_report) wavefront_report->completed_samples = 0;
    display.ResetPreviewExposure();
#ifdef HAS_OIDN
    display.InvalidateOidnAux();
#endif
    reset_sampler_state(nx, ny, seeds, rngs, samplers);
    reset_sampler_state(nx_small, ny_small, seeds_small, rngs_small, samplers_small);
  };

  bool termination_sample_count_set = false;
  auto restart_after_preview_change = [&]() {
    bool atmosphere = display.ConsumeAtmosphereChange();
    bool timeline = display.ConsumeTimelineChange();
    if(!atmosphere && !timeline && cam == display.cam && fov == display.cam->get_fov()) {
      if (!tiled) return false;
      // Navigation edits a camera in place. DrawImage resets both films on
      // movement, so a pointer comparison alone cannot identify a new view.
      if (!adaptive_pixel_sampler.max_s) {
        // Start a read for the just-drawn view even during continuous input.
        // The next pass will keep only requests shared with the new camera.
        if (tiled->Pending()) tiled->Refine(true);
        tiled->BeginView(navigating());
      } else if (tiled->Pending() && tiled->Refine(true)) {
        reset_render_state();
        return true;
      }
      return false;
    }
    if (tiled) tiled->BeginView(navigating());
    // Interactive and timeline projection cuts replace the camera after the old batch
    // has finished. All subsequent workers capture this newly published view.
    cam = display.cam;
    fov = cam->get_fov();
    if(wavefront_report && wavefront_report->requested) {
      context.BeginFrame(world, hlist, *cam, nx*ny, sample_method, *wavefront_report, numbercores);
      display.integrator_name = wavefront ? "Metal" : cpu_integrator;
    }
    // Backend selection can fall back for this exposure. Allocate/reset the
    // sampler state after that decision, before either worker path can run.
    reset_render_state();
    return true;
  };
  auto finish_preview_termination = [&](size_t rendered_samples) {
    if(display.preview && !termination_sample_count_set) {
      adaptive_pixel_sampler.ns = std::max<size_t>(rendered_samples, 1);
      adaptive_pixel_sampler.max_s = adaptive_pixel_sampler.ns;
      termination_sample_count_set = true;
    }
  };

  auto render_sample = [&](size_t s) {
    // Metal resolves offline misses before committing pixels to the film.
    // CPU paths write to the film directly and still need a full replay.
    for (;;) {
      bool complete = display.write_fast_output ? render_fast_preview_sample(s) : render_full_sample(s);
      if (!complete) {
        finish_preview_termination(s);
        return false;
      }
      if (!tiled || navigating() || !tiled->Pending() || !tiled->Refine(false)) break;
      shutter.Restore();
      reset_render_state();
    }
#ifdef HAS_OIDN
    denoise_preview(s + 1);
#endif
    if (display.PollCloseEvent()) {
      finish_preview_termination(s + 1);
      return false;
    }
    return true;
  };

  // A stationary preview would discard every sample rendered while the
  // first view's tile batches are in flight. Keep pumping camera input
  // instead. Movement resets max_s, so the next view renders immediately.
  auto waiting_for_tiles = [&]() {
    return tiled && navigating() && adaptive_pixel_sampler.max_s && tiled->Pending();
  };

  print_time(verbose, "Allocating sampler" );
  if(display.deferred_render) {
    size_t preview_sample = 0;
    bool completed_final_render = false;
    while(!display.terminate && !completed_final_render) {
      while(!display.render_requested && !display.terminate) {
        Rcpp::checkUserInterrupt();
        if(display.PollCloseEvent()) {
          finish_preview_termination(preview_sample);
          break;
        }
        if (waiting_for_tiles()) {
          size_t last = adaptive_pixel_sampler.max_s - 1;
          display.DrawImage(adaptive_pixel_sampler, adaptive_pixel_sampler_small,
                            last, pb, false, 0, &world, rng_interactive);
          restart_after_preview_change();
          preview_sample = adaptive_pixel_sampler.max_s;
          std::this_thread::sleep_for(std::chrono::milliseconds(2));
          continue;
        }
        if (!render_sample(preview_sample)) break;
        if (display.preview) shutter.Restore();
        display.DrawImage(adaptive_pixel_sampler, adaptive_pixel_sampler_small,
                          preview_sample, pb, false,
                          0, &world, rng_interactive);
        if(restart_after_preview_change()) {
          preview_sample = 0;
        } else if(!display.render_requested && !display.terminate) {
          // DrawImage may clear both films after a camera/light/F-key change.
          // Resume from the actual accumulated count: incrementing the reset
          // index skips sample zero and divides one new sample by two.
          preview_sample = adaptive_pixel_sampler.max_s;
        }
      }
      if(display.terminate) {
        finish_preview_termination(preview_sample + 1);
        break;
      }

      display.write_fast_output = false;
      if (tiled) tiled->BeginView();
      reset_render_state();

      for(size_t s = 0; s < static_cast<size_t>(ns); s = adaptive_pixel_sampler.max_s) {
        Rcpp::checkUserInterrupt();
        if(display.PollCloseEvent()) {
          finish_preview_termination(s);
          break;
        }
        if(progress_bar && !display.preview) {
          pb.tick();
        }
        if (!render_sample(s)) break;
        if (display.preview) shutter.Restore();
        display.DrawImage(adaptive_pixel_sampler, adaptive_pixel_sampler_small,
                          s, pb, progress_bar,
                          (Float)s/(Float)ns, &world, rng_interactive);
        if(display.terminate && display.preview) {
          finish_preview_termination(s + 1);
          break;
        }
        restart_after_preview_change();
        if(!display.render_requested) {
          preview_sample = 0;
          if (tiled) tiled->BeginView(true);
          reset_render_state();
          break;
        }
      }
      if(display.terminate) {
        break;
      }
      if(display.render_requested) {
        completed_final_render = true;
      }
    }
  } else {
    for(size_t s = 0; s < static_cast<size_t>(ns) ||
        ((display.timeline || (tiled && tiled->Pending())) &&
         display.preview && display.interactive && !display.terminate);
        s = adaptive_pixel_sampler.max_s) {
      Rcpp::checkUserInterrupt();
      if(display.PollCloseEvent()) {
        finish_preview_termination(s);
        break;
      }
      if(waiting_for_tiles() || (s >= ns && display.timeline)) {
#ifdef HAS_OIDN
        // A paused timeline can switch denoising without taking another sample.
        if (!display.HasDenoisedPreview()) denoise_preview(s);
#endif
        if (display.preview) shutter.Restore();
        // A held timeline can keep refining ghosts without adding a primary
        // sample. DrawImage takes the index of the last completed sample.
        size_t last = s ? s - 1 : 0;
        display.DrawImage(adaptive_pixel_sampler, adaptive_pixel_sampler_small,
                          last, pb, false, std::min(1.f, float(s) / ns), &world, rng_interactive);
        restart_after_preview_change();
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
        continue;
      }
      if(progress_bar && !display.preview) {
        pb.tick();
      }
      if (!render_sample(s)) break;
      if(log_sample_progress && !display.preview) {
        const double elapsed = std::chrono::duration<double>(
          std::chrono::steady_clock::now() - tracing_started).count();
        Rcpp::Rcout << "Completed sample " << s + 1 << "/" << ns
                    << " after " << elapsed << " tracing seconds\n";
      }
      if (display.preview) shutter.Restore();
      display.DrawImage(adaptive_pixel_sampler, adaptive_pixel_sampler_small,
                        s, pb, progress_bar,
                        (Float)s/(Float)ns, &world, rng_interactive);
      if(display.terminate && display.preview) {
        finish_preview_termination(s + 1);
        break;
      }
      restart_after_preview_change();
    }
  }

  shutter.Restore();

  #ifdef RAY_COLOR_DEBUG
  Rcpp::Rcout << "ns: " << adaptive_pixel_sampler.ns << " adaptive_pixel_sampler.rgb pre divide:\n";
  adaptive_pixel_sampler.rgb.print();
  #endif
  // Optional headless capture exercises the same RGBA snapshot path as the UI.
  if(const char* capture=std::getenv("RAYRENDER_VOLUME_SNAPSHOT")) {
    if(*capture && display.transparent_volume_background) {
      display.UpdateGhosts(true);
      display.SetSnapshotFilename(capture);
    display.CaptureVolumeSnapshot(adaptive_pixel_sampler,display.PreviewColor(adaptive_pixel_sampler),
                                    adaptive_pixel_sampler.ns,&world,rng_interactive);
      display.SavePreviewSnapshot();
    }
  }
  adaptive_pixel_sampler.write_final_pixels();
#ifdef HAS_OIDN
  if(display.terminate && display.HasDenoisedPreview()) {
    adaptive_pixel_sampler.write_final_denoised_pixels(display.DenoisedPreviewSampleCount());
  }
#endif
}
