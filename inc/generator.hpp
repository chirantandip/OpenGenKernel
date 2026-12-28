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

struct generator_t
{
    // `axes` as mesh_t::axes gives them. The kernels have no derivatives along the others.
    std::function<files_t(const std::string& equations, const std::string& axes,
                          const std::filesystem::path& cache_path)> files;

    // Any text that changes when the files it makes may change.
    std::function<std::string()> version;
};

// The Python module pyOGK. The environment variable OGK_PYTHON replaces the Python
// that CMake was given.
extern const generator_t pystencils;

}  // namespace ogk
