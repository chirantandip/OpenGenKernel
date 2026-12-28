#include "data.hpp"

#include <optional>
#include <stdexcept>

#include "image.hpp"
#include "vti.hpp"

namespace ogk {

static std::optional<compression_t> read_compression(const std::vector<std::string>& arguments)
{
    if (arguments.empty()) return {};
    if (arguments.size() != 3 || arguments[0] != "compressed")
        throw std::runtime_error("DATA_FORMAT must be 'vti' or 'vti : compressed : gzip : 4'");
    const compression_t compression{choose(compressors, arguments[1]), to_number<int>(arguments[2])};
    if (compression.level < 1 || compression.level > 9)
        throw std::runtime_error("DATA_FORMAT: the compression level must be 1 to 9");
    return compression;
}

static data_format_t vti(const std::vector<std::string>& arguments)
{
    const std::optional<compression_t> compression = read_compression(arguments);
    const auto save = [=](const std::filesystem::path& path, const std::string& name, const ndarray_t& values,
                          const mesh_t& mesh, const progress_t& now) {
        save_vti(path, name, values, mesh, now, compression);
    };
    return {.extension = ".vti", .save = save};
}

static data_format_t png(const std::vector<std::string>& arguments)
{
    if (!arguments.empty()) throw std::runtime_error("DATA_FORMAT: nothing can follow 'png'");
    const auto save = [](const std::filesystem::path& path, const std::string&, const ndarray_t& values, const mesh_t&,
                         const progress_t&) { write_file(path, to_png(values)); };
    return {.extension = ".png", .save = save};
}

options_t<data_format_maker_t> data_formats{{"vti", vti}, {"png", png}};

static data_format_t read_format(const std::string& text)
{
    const std::vector<std::string> parts = split(text, ':');
    return choose(data_formats, parts[0])({parts.begin() + 1, parts.end()});
}

std::filesystem::path data_t::file(const std::string& field, long step, const std::string& extension) const
{
    return folder / (field + "_" + std::to_string(step) + extension);
}

data_t read_data(settings_t& settings)
{
    return {.folder = take(settings, "DATA_PATH"),
            .format = read_format(take(settings, "DATA_FORMAT"))};
}

}  // namespace ogk
