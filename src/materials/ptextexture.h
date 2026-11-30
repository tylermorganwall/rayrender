#ifndef RAYRENDER_PTEX_TEXTURE_H
#define RAYRENDER_PTEX_TEXTURE_H

#include "texture.h"
#include <cstdint>
#include <atomic>
#include <mutex>
#include <string>
#include <vector>

// Face metadata and filter IDs shared with the ptexr v1 runtime.
struct ptex_info_v1 {
  int32_t mesh_type, data_type, faces, channels, alpha_channel, u_border, v_border;
};
struct ptex_face_v1 {
  int32_t width, height, adjacent_faces[4], adjacent_edges[4], subface;
};
struct ptex_api_v1;
struct ptex_cache;
struct ptex_texture;
constexpr int PTEX_POINT = 0;
constexpr int PTEX_MITCHELL = 7;

// The provider owns its implementation. Only opaque handles and the versioned
// C function table cross the package boundary (no Ptex C++ ABI or static link).
class PtexRuntime {
public:
  PtexRuntime();
  ~PtexRuntime();
  PtexRuntime(const PtexRuntime&) = delete;
  PtexRuntime& operator=(const PtexRuntime&) = delete;
  void RecordFailure(const std::string& filename, const std::string& message) const;
  void Report(bool verbose); // Main thread, after rendering workers have joined.
  const ptex_api_v1* api = nullptr;
  ptex_cache* cache = nullptr;
private:
  Rcpp::RObject api_handle; // Roots the provider namespace until all handles die.
  mutable std::atomic<uint64_t> failures{0};
  mutable std::mutex failure_mutex;
  mutable std::string first_failure;
};

class PtexTextureResource {
public:
  PtexTextureResource(std::shared_ptr<PtexRuntime> runtime, std::string filename);
  ~PtexTextureResource();
  PtexTextureResource(const PtexTextureResource&) = delete;
  PtexTextureResource& operator=(const PtexTextureResource&) = delete;
  point3f Sample(const TextureEvalContext& context, int filter) const;
  const ptex_info_v1 &Info() const { return info; }
  std::vector<ptex_face_v1> Faces() const;
private:
  std::shared_ptr<PtexRuntime> runtime;
  std::string filename;
  ptex_texture* handle = nullptr;
  ptex_info_v1 info{};
};

#endif
