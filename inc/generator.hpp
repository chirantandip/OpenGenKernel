// generator.hpp: turns equations into the files of a cache folder.
#pragma once

#include <filesystem>
#include <functional>
#include <map>
#include <string>

namespace ogk {

// Name -> text: kernel.cl, which begins with a description (generic_solver.hpp),
// and the program for this solver only.
using files_t = std::map<std::string, std::string>;

using generator_t = std::function<files_t(const std::string& equations, const std::filesystem::path& cache_path)>;

// Through the Python module pyOGK. The environment variable OGK_PYTHON replaces the Python
// that CMake was given.
files_t pystencils(const std::string& equations, const std::filesystem::path& cache_path);

}  // namespace ogk
