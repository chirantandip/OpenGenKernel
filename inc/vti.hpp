// vti.hpp: VTI, the XML image format of VTK, one scalar array per component.
#pragma once

#include <filesystem>
#include <optional>
#include <string>

#include "compression.hpp"
#include "grid.hpp"
#include "integrator.hpp"
#include "ndfield.hpp"

namespace ogk {

struct compression_t
{
    compressor_t compressor;
    int          level;
};

void save_vti(const std::filesystem::path& path, const std::string& name, const ndarray_t& values, const mesh_t& mesh,
              const progress_t& now, const std::optional<compression_t>& compression);

struct loaded_t
{
    ndarray_t                 values;
    std::optional<progress_t> progress;        // the step and time it was saved at, if the file has them
};

loaded_t load_vti(const std::filesystem::path& path, const layout_t& layout, const mesh_t& mesh);

}  // namespace ogk
