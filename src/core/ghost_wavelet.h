#ifndef RAYRENDER_GHOST_WAVELET_H
#define RAYRENDER_GHOST_WAVELET_H

#include <RcppThread.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>

// Reconstruct only the current ghost exposure. RGB is planar, with y varying
// fastest. The same host filter follows CPU and Metal optical transfers.
class GhostWavelet {
  const int nx, ny;
  const size_t area;
  RcppThread::ThreadPool &pool;
  // The fourth plane follows the signed noise estimate through the same
  // transform as RGB. Reuse all scratch storage between preview updates.
  std::vector<double> fine, low, gain, scratch;

  template <typename F>
  void lines(int count, F run) {
    if (pool.getNumThreads() > 1 && count > 1) {
      pool.parallelFor(0, count, run);
      pool.join();
    } else {
      for (int i = 0; i < count; ++i) run(i);
    }
  }

  // Reflect about the outer pixel boundaries. A coarse tap can cross both
  // edges several times on a small film, including a one-pixel axis.
  static int mirror(int i, int length) {
    if (i >= 0 && i < length) return i;
    int64_t p = i < 0 ? -int64_t(i) - 1 : i;
    p %= 2LL * length;
    return int(std::min<int64_t>(p, 2LL * length - 1 - p));
  }

  // Dilated cubic B-spline [1 4 6 4 1] / 16, without downsampling. Each
  // worker can finish both axes for its column using one temporary line.
  void smooth(int x, int step) {
    const size_t col = size_t(x) * ny;
    double *tmp = scratch.data() + col;
    for (int c = 0; c < 4; ++c) {
      auto column = [&](int k) {
        return fine.data() + c * area + size_t(mirror(x + k * step, nx)) * ny;
      };
      const double *a = column(-2), *b = column(-1), *d = column(1), *e = column(2);
      double *src = column(0), *dst = low.data() + c * area + col;
      for (int y = 0; y < ny; ++y)
        tmp[y] = (a[y] + 4*b[y] + 6*src[y] + 4*d[y] + e[y]) / 16;
      for (int y = 0; y < ny; ++y) {
        dst[y] = (tmp[mirror(y-2*step, ny)] + 4*tmp[mirror(y-step, ny)] +
                  6*tmp[y] + 4*tmp[mirror(y+step, ny)] + tmp[mirror(y+2*step, ny)]) / 16;
      }
    }
  }

  // Sliding means keep the cost per pixel independent of the window area.
  void box(double *field, int radius) {
    const double scale = 1. / (2*radius + 1);
    lines(nx, [&](int x) {
      const double *src = field + size_t(x)*ny;
      double *dst = scratch.data() + size_t(x)*ny;
      double sum = 0;
      for (int j = -radius; j <= radius; ++j) sum += src[mirror(j, ny)];
      dst[0] = sum * scale;
      for (int y = 1; y < ny; ++y) {
        sum += src[mirror(y+radius, ny)] - src[mirror(y-radius-1, ny)];
        dst[y] = sum * scale;
      }
    });
    // Walk adjacent rows together to read the strided axis in cache lines.
    constexpr int rows = 64;
    lines(1 + (ny-1)/rows, [&](int block) {
      const int first = block*rows, count = std::min(rows, ny-first);
      auto column = [&](int x) { return scratch.data() + size_t(mirror(x, nx))*ny + first; };
      double sum[rows] = {};
      for (int j = -radius; j <= radius; ++j) {
        const double *p = column(j);
        for (int k = 0; k < count; ++k) sum[k] += p[k];
      }
      for (int x = 0; x < nx; ++x) {
        if (x) {
          const double *add = column(x+radius), *drop = column(x-radius-1);
          for (int k = 0; k < count; ++k) sum[k] += add[k] - drop[k];
        }
        double *dst = field + size_t(x)*ny + first;
        for (int k = 0; k < count; ++k) dst[k] = sum[k] * scale;
      }
    });
  }

public:
  GhostWavelet(int width, int height, RcppThread::ThreadPool &workers)
      : nx(width), ny(height), area(size_t(nx)*ny), pool(workers),
        fine(4*area), low(4*area), gain(area), scratch(area) {}

  static double luminance(double r, double g, double b) {
    return .2126*r + .7152*g + .0722*b;
  }

  // image is the mean of all batches. subset is the luminance SUM of
  // even-numbered batches, or a random half of the rays on the first update.
  void reconstruct(double *image, const double *subset, int64_t batches) {
    const double even = double(batches / 2), odd = double(batches) - even;
    const double noiseScale = batches == 1 ? 2. : 1. / std::sqrt(even * odd);
    double flux[3] = {};
    for (int c = 0; c < 3; ++c) {
      double *p = image + c*area;
      flux[c] = std::accumulate(p, p + area, 0.);
    }
    if (flux[0] == 0 && flux[1] == 0 && flux[2] == 0) return;
    std::copy_n(image, 3*area, fine.data());
    for (size_t i = 0; i < area; ++i) {
      const double mean = luminance(image[i], image[i+area], image[i+2*area]);
      // Scale the difference of the two group means to estimate the noise
      // of the combined mean, including when the counts differ by one.
      fine[i+3*area] = (subset[i] - (batches == 1 ? .5 : even) * mean) * noiseScale;
    }

    for (int step : {1, 2, 4, 8, 16}) {
      lines(nx, [&](int x) { smooth(x, step); });
      double *noise = fine.data() + 3*area;
      lines(nx, [&](int x) {
        for (size_t i = size_t(x)*ny; i < size_t(x+1)*ny; ++i) {
          for (int c = 0; c < 4; ++c) fine[i+c*area] -= low[i+c*area];
          double detail = luminance(fine[i], fine[i+area], fine[i+2*area]);
          gain[i] = detail * detail;
          noise[i] *= noise[i];
        }
      });
      int radius = std::max(5, 2*step);
      box(gain.data(), radius);
      box(noise, radius);
      // Estimate the fraction of detail energy above the noise floor.
      // Suppress isolated speckles more strongly in the two finest bands.
      const bool finest = step <= 2;
      for (size_t i = 0; i < area; ++i) {
        double ratio = std::max(0., noise[i]) / std::max(1e-20, gain[i]);
        double g = std::max(0., 1 - (finest ? 1.35 : 1.) * ratio);
        gain[i] = finest ? g*g : g;
      }
      box(gain.data(), std::max(1, step/2));
      // The input already includes all bands and the coarsest residual.
      // Subtract rejected detail with one common gain for all three colors.
      lines(nx, [&](int x) {
        for (int c = 0; c < 3; ++c)
          for (size_t i = size_t(x)*ny; i < size_t(x+1)*ny; ++i)
            image[i+c*area] -= (1 - gain[i]) * fine[i+c*area];
      });
      fine.swap(low);
    }

    // Shrinkage can create negative sidelobes. Restore measured energy in
    // each channel after clamping, in a fixed order across worker counts.
    for (int c = 0; c < 3; ++c) {
      double *p = image + c*area;
      double sum = 0;
      for (size_t i = 0; i < area; ++i) {
        p[i] = std::max(0., p[i]);
        sum += p[i];
      }
      if (sum > 0) {
        double scale = flux[c] / sum;
        for (size_t i = 0; i < area; ++i) p[i] *= scale;
      }
    }
  }
};

#endif
