// generator.hpp: turns equations into the files of a cache folder, with the Python module pyOGK.
//
// The environment variable OGK_PYTHON replaces the Python that CMake was given.
#pragma once

#include <filesystem>
#include <map>
#include <string>

#include "code.hpp"
#include "grid.hpp"

namespace ogk {

// Name -> text: kernel.cl, which begins with a description (generic_solver.hpp),
// and the program for this solver only.
using files_t = std::map<std::string, std::string>;

files_t generate(const code_t& code, const mesh_t& mesh, const std::filesystem::path& cache_path);

// All that the files depend on: the generator itself, the equations however they are spaced, the
// axes of the mesh, the KERNEL_ options, the sizes, and which entries of the constants are zero.
std::string generated_from(const code_t& code, const mesh_t& mesh);

}  // namespace ogk
