#define TINYPLY_IMPLEMENTATION

#include "../ext/miniply/miniply.h"
#include <climits>
#include "../hitables/plymesh.h"
#include "../math/loopsubdiv.h"
#include "../math/calcnormals.h"
#include "../utils/raylog.h"

inline char separator_ply() {
#if defined _WIN32 || defined __CYGWIN__
  return '\\';
#else
  return '/';
#endif
}


struct TriMesh {
  // Per-vertex data
  float* pos          = nullptr; // has 3*numVerts elements.
  float* normal       = nullptr; // if non-null, has 3 * numVerts elements.
  float* uv           = nullptr; // if non-null, has 2 * numVerts elements.
  uint32_t numVerts   = 0;
  
  // Per-index data
  int* indices        = nullptr; // has numIndices elements.
  size_t numIndices = 0; // number of indices = 3 times the number of faces.
  std::vector<int> ptex_face_indices;
  
  ~TriMesh() {
    delete[] pos;
    delete[] normal;
    delete[] uv;
    delete[] indices;
  }
  
};

static std::unique_ptr<TriMesh> parse_file_with_miniply(const std::string& filename) {
  miniply::PLYReader reader(filename.c_str());
  if (!reader.valid())
    throw std::runtime_error(filename + ": invalid PLY file");

  uint32_t indexes[3];
  bool gotVerts = false, gotFaces = false;
  
  auto trimesh = std::make_unique<TriMesh>();
  while (reader.has_element() && (!gotVerts || !gotFaces)) {
    if (reader.element_is(miniply::kPLYVertexElement) && reader.load_element() && reader.find_pos(indexes)) {
      const size_t vertices = reader.num_rows();
      if (vertices == 0 || vertices > INT_MAX)
        throw std::runtime_error(filename + ": invalid PLY vertex count");
      trimesh->numVerts = reader.num_rows();
      trimesh->pos = new float[vertices * 3];
      if (!reader.extract_properties(indexes, 3, miniply::PLYPropertyType::Float, trimesh->pos))
        throw std::runtime_error(filename + ": cannot read PLY vertices");
      if (reader.find_normal(indexes)) {
        trimesh->normal = new float[vertices * 3];
        if (!reader.extract_properties(indexes, 3, miniply::PLYPropertyType::Float, trimesh->normal))
          throw std::runtime_error(filename + ": cannot read PLY normals");
      }
      if (reader.find_texcoord(indexes)) {
        trimesh->uv = new float[vertices * 2];
        if (!reader.extract_properties(indexes, 2, miniply::PLYPropertyType::Float, trimesh->uv))
          throw std::runtime_error(filename + ": cannot read PLY texture coordinates");
      }
      gotVerts = true;
    } else if (reader.element_is(miniply::kPLYFaceElement) && reader.load_element() && reader.find_indices(indexes)) {
      const auto& property = reader.element()->properties[indexes[0]];
      const auto& counts = property.rowCount;
      if (counts.empty() || counts.size() != reader.num_rows() ||
          property.type >= miniply::PLYPropertyType::Float)
        throw std::runtime_error(filename + ": expected PLY face lists of integer vertex indices");

      size_t corners = 0;
      for (size_t face = 0; face < counts.size(); ++face) {
        if (counts[face] < 3)
          throw std::runtime_error(filename + ": incomplete PLY face " + std::to_string(face + 1));
        corners += counts[face];
        if (corners > INT_MAX)
          throw std::runtime_error(filename + ": too many PLY vertex indices");
      }
      if (reader.sum_of_list_counts(indexes[0]) != corners)
        throw std::runtime_error(filename + ": inconsistent PLY face list lengths");
      trimesh->numIndices = 3 * (corners - 2 * counts.size());
      if (trimesh->numIndices > INT_MAX)
        throw std::runtime_error(filename + ": too many triangulated PLY indices");
      trimesh->indices = new int[trimesh->numIndices];
      const bool polygons = corners != trimesh->numIndices;
      std::unique_ptr<int[]> polygon_indices;
      if (polygons) {
        if (!gotVerts)
          throw std::runtime_error(filename + ": PLY polygons require vertex positions before faces");
        polygon_indices.reset(new int[corners]);
      }
      int* data = polygons ? polygon_indices.get() : trimesh->indices;
      if (!reader.extract_list_property(indexes[0], miniply::PLYPropertyType::Int, data))
        throw std::runtime_error(filename + ": cannot read PLY vertex indices");
      if (polygons) {
        // The bulk extractor can leave holes when triangulation fails. Check
        // its per-face result before consuming any of the output indices.
        int* out = trimesh->indices;
        for (size_t face = 0; face < counts.size(); ++face) {
          const uint32_t count = counts[face];
          if (!miniply::triangulate_polygon(count, trimesh->pos, trimesh->numVerts, data, out)) {
            for (uint32_t k = 0; k < count; ++k) {
              if (data[k] < 0 || static_cast<size_t>(data[k]) >= trimesh->numVerts)
                throw std::runtime_error(filename + ": invalid PLY vertex index " +
                  std::to_string(data[k]) + " at face " + std::to_string(face + 1) +
                  " (" + std::to_string(trimesh->numVerts) + " available)");
            }
            throw std::runtime_error(filename + ": cannot triangulate PLY face " + std::to_string(face + 1));
          }
          // Ear clipping decrements its local count. A successful call writes
          // count - 2 triangles even when it returns only the last triangle.
          out += 3 * (count - 2);
          data += count;
        }
      }
      const uint32_t face_property = reader.find_property("face_indices");
      if (face_property != miniply::kInvalidIndex) {
        std::vector<int> source_faces(reader.num_rows());
        if (!reader.extract_properties(&face_property, 1, miniply::PLYPropertyType::Int, source_faces.data())) {
          throw std::runtime_error(filename + ": cannot read PLY face_indices");
        }
        trimesh->ptex_face_indices.reserve(trimesh->numIndices / 3);
        for (size_t i = 0; i < source_faces.size(); ++i) {
          if (source_faces[i] < 0) {
            throw std::runtime_error(filename + ": invalid PLY face_indices");
          }
          // miniply emits each source polygon's n-2 triangles contiguously.
          trimesh->ptex_face_indices.insert(trimesh->ptex_face_indices.end(), counts[i] - 2, source_faces[i]);
        }
      }
      gotFaces = true;
    }
    if (gotVerts && gotFaces) {
      break;
    }
    reader.next_element();
  }
  if (!gotVerts || !gotFaces) {
    throw std::runtime_error(filename + ": failed to load PLY vertices or faces");
  }

  return trimesh;
}


plymesh::plymesh(std::string inputfile, std::string basedir, std::shared_ptr<material> mat, 
                 std::shared_ptr<alpha_texture> alpha, std::shared_ptr<bump_texture> bump,
                 Float scale, int subdivision_levels, bool recalculate_normals,
                 bool verbose,
                 Float shutteropen, Float shutterclose, const BVHBuildOptions& bvh_type, random_gen rng,
                 Transform* ObjectToWorld, Transform* WorldToObject, bool reverseOrientation,
                 bool calculate_consistent_normals) :
  hitable(ObjectToWorld, WorldToObject, mat, reverseOrientation) {
  auto tri = parse_file_with_miniply(inputfile);

  mesh = std::unique_ptr<TriangleMesh>(new TriangleMesh(tri->pos, tri->indices, tri->normal, tri->uv, 
                                                        tri->numVerts, tri->numIndices,
                                                        alpha, bump, 
                                                        mat,
                                                        ObjectToWorld, WorldToObject, reverseOrientation,
                                                        calculate_consistent_normals, inputfile));

  mesh->ptex_face_indices = std::move(tri->ptex_face_indices);
  // TriangleMesh copied the parser arrays; release them before refinement/BVH.
  tri.reset();

  //Loop subdivision automatically calculates new normals
  if(subdivision_levels > 0) {
    LoopSubdivide(mesh.get(),
                  subdivision_levels,
                  verbose);
  } else if (recalculate_normals) {
    CalculateNormals(mesh.get());
  }
  
  size_t n = mesh->nTriangles * 3;
  triangles.objects.reserve(mesh->nTriangles);
  
  for(size_t i = 0; i < n; i += 3) {
    triangles.add(std::make_shared<triangle>(mesh.get(), 
                                             &mesh->vertexIndices[i], 
                                             &mesh->normalIndices[i],
                                             &mesh->texIndices[i], i / 3,
                                             ObjectToWorld, WorldToObject, reverseOrientation));
  }
  // All triangle geometry/material tables are loaded; these queries only read them.
  auto mesh_build = bvh_type;
  mesh_build.parallel_primitive_queries = true;
  ply_mesh_bvh = std::make_shared<BVHAggregate>(std::move(triangles.objects), shutteropen, shutterclose, 1, true, mesh_build);
  // ply_mesh_bvh->validate_bvh();
  // Transfer ownership to the BVH; retain no empty construction buffer.
  std::vector<std::shared_ptr<hitable>>().swap(triangles.objects);
};


const bool plymesh::hit(const Ray& r, Float t_min, Float t_max, hit_record& rec, random_gen& rng) const {
  SCOPED_CONTEXT("MultiHit");
  SCOPED_TIMER_COUNTER("PlyMesh");
  return(ply_mesh_bvh->hit(r, t_min, t_max, rec, rng));
};

const bool plymesh::hit(const Ray& r, Float t_min, Float t_max, hit_record& rec, Sampler* sampler) const {
  SCOPED_CONTEXT("MultiHit");
  SCOPED_TIMER_COUNTER("PlyMesh");
  
  return(ply_mesh_bvh->hit(r, t_min, t_max, rec, sampler));
};

bool plymesh::HitP(const Ray& r, Float t_min, Float t_max,random_gen& rng) const {
  SCOPED_CONTEXT("MultiHit");
  SCOPED_TIMER_COUNTER("PlyMesh");
  return(ply_mesh_bvh->HitP(r, t_min, t_max, rng));
};

bool plymesh::HitP(const Ray& r, Float t_min, Float t_max, Sampler* sampler) const {
  SCOPED_CONTEXT("MultiHit");
  SCOPED_TIMER_COUNTER("PlyMesh");
  return(ply_mesh_bvh->HitP(r, t_min, t_max, sampler));
};

bool plymesh::bounding_box(Float t0, Float t1, aabb& box) const {
  return(ply_mesh_bvh->bounding_box(t0,t1,box));
};

std::pair<size_t,size_t> plymesh::CountNodeLeaf() {
  return(ply_mesh_bvh->CountNodeLeaf());
}
