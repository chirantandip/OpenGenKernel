// data.hpp: fields saved in files, for looking at them and for restarting.
//
// A run can only continue from .vti files. It can do so with any DATA_FORMAT.
//
//   DATA_FORMAT = vti;                            uncompressed
//   DATA_FORMAT = vti : compressed : gzip : 4;    gzip, lz4 or lzma; level 1 (fastest) to 9 (smallest)
//   DATA_FORMAT = png;                            pictures, only to look at
#pragma once

#include <filesystem>
#include <functional>
#include <optional>
#include <string>
#include <vector>

#include "code.hpp"
#include "grid.hpp"
#include "integrator.hpp"
#include "ndfield.hpp"

namespace ogk {

// ---- saving

struct data_format_t
{
    std::string extension;
    std::function<void(const std::filesystem::path& path, const std::string& name, const ndarray_t& values,
                       const mesh_t& mesh, const progress_t& now)> save;
};

// ---- loading

struct loaded_t
{
    ndarray_t                 values;
    std::optional<progress_t> progress;        // the step and time it was saved at, if the file has them
};

loaded_t load_vti(const std::filesystem::path& path, const layout_t& layout, const mesh_t& mesh);

// ---- the DATA_ settings of a .code file

// Makes a format from what follows its name in DATA_FORMAT, split at each colon.
using data_format_maker_t = std::function<data_format_t(const std::vector<std::string>& arguments)>;

extern options_t<data_format_maker_t> data_formats;        // vti, png

struct data_t
{
    std::filesystem::path folder;
    data_format_t         format;

    // folder/c_4000.vti
    std::filesystem::path file(const std::string& field, long step, const std::string& extension) const;
};

data_t read_data(settings_t& settings);

}  // namespace ogk
