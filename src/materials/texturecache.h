#ifndef TEXTURECACHE
#define TEXTURECACHE

//This should include three containers for data: an std::vector<Float* > that holds the raw pointers from
//loading the data via stb_image/OpenEXR, a std::vector<bool> that tracks whether it was stb_image 
//or OpenEXR that loaded it (to properly free the memory at the end),
//and a std::vector<std::shared_ptr<texture> > hashTable to hold the rayrender texture classes that will be looked up in the hash table,
//This should have a lookup function that returns a raw ptr (using ,get()) for a given image filename.
//If the filename isn't in the hash table, then it will load the file and put it in the hash table, and then return the pointer.
//It should ensure the filename is standardized (so as to avoid different hashes from capitalization
//and so on) so that when it encounters the same filename twice, it won't load the image again.
//It should track whether the files were loaded via stb_image or OpenEXR so it knows how to free them.

#include "../materials/texture.h"
#include <vector>
#include <memory>
#include <unordered_map>
#include <string>
#include <algorithm>
#include <cctype>
#include <filesystem>
namespace fs = std::filesystem;

struct DecodedTextureImage {
  int width = 0, height = 0;
  std::vector<point3f> pixels;
};

class VirtualTextureCache;
class PtexRuntime;
class PtexTextureResource;

class TextureCache {
public:
  double texture_cache_mb = 256;
  std::shared_ptr<VirtualTextureCache> tiled;
  Rcpp::List TiledReport() const;
  ~TextureCache();
  std::shared_ptr<const PtexTextureResource> LookupPtex(const std::string& filename);
  void ReportPtex(bool verbose);
  std::shared_ptr<const DecodedTextureImage> LookupGraphImage(const std::string& filename,
                                                            const std::string& encoding);
  std::shared_ptr<const HeightImage> LookupHeight(const std::string& filename, int& nx, int& ny, int& nn);
  
  Float* LookupFloat(const std::string& filename,
                     int& nx, int& ny, int& nn, int desired_channels = 3);
  unsigned char * LookupChar(const std::string& filename,
                             int& nx, int& ny, int& nn, int desired_channels = 3,
                             const std::string& variant = "");

private:
  std::shared_ptr<PtexRuntime> ptexRuntime;
  std::unordered_map<std::string, std::shared_ptr<const PtexTextureResource>> ptexTextures;
  std::unordered_map<std::string, std::shared_ptr<const DecodedTextureImage>> graphImages;
  std::unordered_map<std::string, std::shared_ptr<const HeightImage>> heightImages;
  std::vector<float*> rawDataFloat;
  std::vector<unsigned char *> rawDataChar;
  
  std::vector<bool> loadedBySTB; // For floats: true for stb_image, false for OpenEXR
  std::unordered_map<std::string, Float*> hashTableFloat;
  std::unordered_map<std::string, unsigned char *> hashTableChar;
  
  std::unordered_map<std::string, std::tuple<int, int, int> > hashTableDims;
  
  static std::string StandardizeFilename(const std::string& filename);
  float* LoadImageFloat(const std::string& filename, int& width, int& height, int& channels, int desired_channels);
  unsigned char * LoadImageChar(const std::string& filename, int& width, int& height, int& channels, int desired_channels);
  
};

#endif // TEXTURECACHE
