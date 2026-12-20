#include "ghost_metal.h"
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <algorithm>
#include <stdexcept>

namespace ghostmetal {
namespace {
const char *source = "#include <metal_stdlib>\nusing namespace metal;\n"
#define GHOST_LAYOUT(...) #__VA_ARGS__
#include "ghost_layout.inc"
#undef GHOST_LAYOUT
#include "ghost_kernel.inc"
;

std::runtime_error failure(NSError *error) {
  return std::runtime_error(error ? error.localizedDescription.UTF8String :
                                   "Metal ghost resource unavailable");
}

struct Pipeline {
  id<MTLDevice> device;
  id<MTLComputePipelineState> state;
  Pipeline() {
    device = MTLCreateSystemDefaultDevice();
    if (!device) throw failure(nil);
    NSError *error = nil;
    auto options = [MTLCompileOptions new];
    // Clipping and exceptional paths need IEEE comparisons.
#if __MAC_OS_X_VERSION_MAX_ALLOWED >= 150000
    if (@available(macOS 15.0, *))
      options.mathMode = MTLMathModeSafe;
    else
#endif
    {
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
      options.fastMathEnabled = NO;
#pragma clang diagnostic pop
    }
    options.languageVersion = MTLLanguageVersion2_3;
    auto library = [device newLibraryWithSource:[NSString stringWithUTF8String:source]
                                       options:options error:&error];
    if (!library) throw failure(error);
    auto kernel = [library newFunctionWithName:@"ghost_transfer"];
    if (!kernel) throw failure(nil);
    state = [device newComputePipelineStateWithFunction:kernel error:&error];
    if (!state) throw failure(error);
  }
};

struct Frame final : Session {
  const Pipeline &pipeline;
  id<MTLCommandQueue> queue;
  id<MTLBuffer> surfaces, pairs, directory, fits, rays, results;
  Params params;

  template <typename T>
  id<MTLBuffer> upload(const std::vector<T> &values) {
    // Exact-only prescriptions never index the empty coefficient tables.
    if (values.empty())
      return [pipeline.device newBufferWithLength:sizeof(T) options:MTLResourceStorageModeShared];
    return [pipeline.device newBufferWithBytes:values.data() length:values.size()*sizeof(T)
                                       options:MTLResourceStorageModeShared];
  }

  Frame(const Pipeline &pipe, const Lens &lens, const std::vector<int> &index, size_t capacity)
    : pipeline(pipe), params{int(lens.surfaces.size()), int(lens.pairs.size()), lens.iris, 0} {
    queue = [pipe.device newCommandQueue];
    surfaces = upload(lens.surfaces);
    pairs = upload(lens.pairs);
    directory = upload(index);
    fits = upload(lens.fits);
    rays = [pipe.device newBufferWithLength:capacity*sizeof(Ray) options:MTLResourceStorageModeShared];
    results = [pipe.device newBufferWithLength:capacity*params.pairs*sizeof(Result)
                                       options:MTLResourceStorageModeShared];
    if (!queue || !surfaces || !pairs || !directory || !fits || !rays || !results)
      throw failure(nil);
  }

  Ray *Inputs() override { return static_cast<Ray *>(rays.contents); }
  const Result *Run(size_t count) override {
    @autoreleasepool {
      auto command = [queue commandBuffer];
      auto encoder = [command computeCommandEncoder];
      if (!encoder) throw failure(nil);
      command.label = @"Lens ghost transfers";
      [encoder setComputePipelineState:pipeline.state];
      [encoder setBuffer:surfaces offset:0 atIndex:0];
      [encoder setBuffer:pairs offset:0 atIndex:1];
      [encoder setBuffer:directory offset:0 atIndex:2];
      [encoder setBuffer:fits offset:0 atIndex:3];
      [encoder setBuffer:rays offset:0 atIndex:4];
      [encoder setBuffer:results offset:0 atIndex:5];
      params.count = static_cast<unsigned int>(count * params.pairs);
      [encoder setBytes:&params length:sizeof(params) atIndex:6];
      NSUInteger width = std::min<NSUInteger>(128, pipeline.state.maxTotalThreadsPerThreadgroup);
      [encoder dispatchThreadgroups:MTLSizeMake((params.count+width-1)/width,1,1)
              threadsPerThreadgroup:MTLSizeMake(width,1,1)];
      [encoder endEncoding];
      [command commit];
      [command waitUntilCompleted];
      if (command.status != MTLCommandBufferStatusCompleted) throw failure(command.error);
      return static_cast<const Result *>(results.contents);
    }
  }
};
} // namespace

std::unique_ptr<Session> Session::Create(const Lens &lens, const std::vector<int> &directory,
                                         size_t capacity) {
  @autoreleasepool {
    static const Pipeline pipeline;
    return std::make_unique<Frame>(pipeline, lens, directory, capacity);
  }
}
} // namespace ghostmetal
