// cache.hpp: the folder CACHE_PATH, which holds everything made from a .code file.
//
//   code.code     copy of the .code file
//   kernel.cl     its kernels
//   kernel.exe    kernel.cl, compiled by OpenCL for one device
//   main.hpp, main.tpp, main.cpp    a program for this solver only, to edit
//   CMakeLists.txt                  compiles it
//   cache.txt     what the files were made from
#pragma once

#include <filesystem>
#include <string>

#include "code.hpp"
#include "constants.hpp"
#include "grid.hpp"
#include "hpcbackend.hpp"

namespace ogk {

// Make the folder fit the code. The generator only runs if something changed that the files
// depend on (generated_from in generator.hpp). An edited file is never overwritten: it is
// renamed, for example to main.edited.cpp.
void update_cache(const std::filesystem::path& folder, const code_t& code, const mesh_t& mesh);

// Throws if kernel.cl was generated with other KERNEL_ options than the code has.
void require_options(const std::filesystem::path& folder, const code_t& code);

// The halo that the kernels in kernel.cl need.
long halo_of(const std::filesystem::path& folder);

// The kernels in kernel.cl with the values of the constants, from kernel.exe if that fits.
kernels_t load_kernels(const std::filesystem::path& folder, const values_t& values, const mesh_t& mesh,
                       backend_t& backend);

// The same for source that is not in a folder. `compiled` as in compiler.hpp.
kernels_t make_kernels(const std::string& source, const values_t& values, const mesh_t& mesh, backend_t& backend,
                       const std::filesystem::path& compiled = {});

}  // namespace ogk
