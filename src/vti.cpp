#include "vti.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <limits>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "code.hpp"

namespace ogk {

// A text header describes the mesh. The numbers of each array follow in base64,
// inside its own tag. They are saved as float if the field is stored so or in 16
// bits as f16, else as double, so that nothing is lost of up to 32 bits. They are in the byte order of this
// computer, x fastest. Base64 makes an uncompressed file a third larger, but
// raw bytes in one part at the end, as in older files, cannot be read by
// ParaView 5.11 of Ubuntu 24.04. Those older files can still be read here.

static const std::string byte_order  = std::endian::native == std::endian::little ? "LittleEndian" : "BigEndian";
static const std::string raw_part    = "<AppendedData encoding=\"raw\">\n_";        // only in older files

template<class Number>
static std::string to_bytes(const std::vector<Number>& numbers)
{
    return {reinterpret_cast<const char*>(numbers.data()), numbers.size() * sizeof(Number)};
}

template<class Number>
static std::vector<Number> from_bytes(const std::string& bytes)
{
    std::vector<Number> numbers(bytes.size() / sizeof(Number));
    std::memcpy(numbers.data(), bytes.data(), numbers.size() * sizeof(Number));
    return numbers;
}

// visit({x, y, z}) in the order of the file.
template<class Visit>
static void for_each_vti_point(const index3_t& points, Visit&& visit)
{
    for_each_point({points[2], points[1], points[0]},
                   [&](const index3_t& zyx) { visit(index3_t{zyx[2], zyx[1], zyx[0]}); });
}

// ---- base64: 3 bytes become 4 letters

static const std::string letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

static std::string to_base64(const std::string& bytes)
{
    std::string text((bytes.size() + 2) / 3 * 4, '=');
    for (size_t i = 0, at = 0; i < bytes.size(); i += 3, at += 4) {
        const size_t count = std::min<size_t>(3, bytes.size() - i);
        uint32_t group = 0;
        for (size_t j = 0; j < 3; ++j) group = group << 8 | (j < count ? static_cast<unsigned char>(bytes[i + j]) : 0);
        for (size_t j = 0; j <= count; ++j) text[at + j] = letters[group >> (18 - 6 * j) & 63];
    }
    return text;
}

// Also reads several base64 texts in a row, each with its own '=' at the end.
static std::string from_base64(std::string_view text)
{
    std::array<int, 256> value;
    value.fill(-1);
    for (size_t i = 0; i < letters.size(); ++i) value[static_cast<unsigned char>(letters[i])] = static_cast<int>(i);

    std::string bytes;
    bytes.reserve(text.size() / 4 * 3);
    uint32_t group = 0;
    int read = 0, padding = 0;
    for (const char letter : text) {
        if (letter == '\n' || letter == '\r' || letter == ' ' || letter == '\t') continue;
        const int bits = letter == '=' ? 0 : value[static_cast<unsigned char>(letter)];
        if (bits < 0 || (padding > 0 && letter != '=')) throw std::runtime_error("its base64 text is damaged");
        if (letter == '=') ++padding;
        group = group << 6 | static_cast<uint32_t>(bits);
        if (++read < 4) continue;
        if (padding > 2) throw std::runtime_error("its base64 text is damaged");
        for (int j = 0; j < 3 - padding; ++j) bytes.push_back(static_cast<char>(group >> (16 - 8 * j) & 255));
        group = 0;
        read = padding = 0;
    }
    if (read != 0) throw std::runtime_error("it ends too early");
    return bytes;
}

// ---- how the bytes of an array are stored

static std::string bytes_at(const std::string& file, size_t start, size_t size)
{
    if (start > file.size() || size > file.size() - start) throw std::runtime_error("it ends too early");
    return file.substr(start, size);
}

// Uncompressed, the number of bytes and then the bytes. Compressed, four sizes
// and then one compressed block. VTK wants these sizes as a base64 text of their own.
static std::string pack(const std::string& bytes, const std::optional<compression_t>& compression)
{
    if (!compression) return to_base64(to_bytes<uint64_t>({bytes.size()}) + bytes);
    const std::string block = compression->compressor.compress(bytes, compression->level);
    const size_t blocks = 1, shorter_last_block = 0;
    return to_base64(to_bytes<uint64_t>({blocks, bytes.size(), shorter_last_block, block.size()})) + to_base64(block);
}

static std::string unpack(const std::string& file, size_t start, size_t size,
                          const std::optional<compressor_t>& compressor)
{
    const size_t header = (compressor ? 4 : 1) * sizeof(uint64_t);
    const std::vector<uint64_t> sizes = from_bytes<uint64_t>(bytes_at(file, start, header));
    if (compressor ? sizes[0] != 1 || sizes[1] != size : sizes[0] != size)
        throw std::runtime_error("an array has the wrong size");
    if (!compressor) return bytes_at(file, start + header, size);
    return compressor->decompress(bytes_at(file, start + header, sizes[3]), size);
}

// ---- writing VTI

static const std::string real_type = real_is_float ? "Float32" : "Float64";

template<class Number>
static std::string component_bytes(const ndarray_t& values, int component)
{
    std::vector<Number> numbers;
    numbers.reserve(product(values.layout.points));
    for_each_vti_point(values.layout.points,
                       [&](const index3_t& point) { numbers.push_back(values(point, component)); });
    return to_bytes(numbers);
}

// ParaView shows TimeValue as the time of the file.
static void write_header(std::ostream& file, const std::optional<compression_t>& compression, const mesh_t& mesh,
                         const progress_t& now)
{
    const std::string compressor = compression ? " compressor=\"" + compression->compressor.vtk_name + "\"" : "";
    const auto& [nx, ny, nz] = mesh.points;
    const auto& [dx, dy, dz] = mesh.spacing;
    std::ostringstream extent;
    extent << "0 " << nx - 1 << " 0 " << ny - 1 << " 0 " << nz - 1;

    file << std::setprecision(std::numeric_limits<real_t>::max_digits10)
         << "<?xml version=\"1.0\"?>\n"
         << "<VTKFile type=\"ImageData\" version=\"1.0\" byte_order=\"" << byte_order << "\" header_type=\"UInt64\""
         << compressor << ">\n"
         << "<ImageData WholeExtent=\"" << extent.str() << "\" Origin=\"0 0 0\" Spacing=\"" << dx << " " << dy << " "
         << dz << "\">\n"
         << "<FieldData>\n"
         << "<DataArray type=\"Int64\" Name=\"Step\" NumberOfTuples=\"1\" format=\"ascii\">" << now.step()
         << "</DataArray>\n"
         << "<DataArray type=\"" << real_type << "\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">" << now.time()
         << "</DataArray>\n"
         << "</FieldData>\n"
         << "<Piece Extent=\"" << extent.str() << "\">\n<PointData>\n";
}

void save_vti(const std::filesystem::path& path, const std::string& name, const ndarray_t& values, const mesh_t& mesh,
              const progress_t& now, const std::optional<compression_t>& compression)
{
    const encoding_t& stored = encoding_of(values.layout.storage);
    const bool as_float = !stored.is_integer() && stored.bytes <= sizeof(float);
    std::vector<std::string> arrays;
    for (int l = 0; l < values.layout.components; ++l)
        arrays.push_back(pack(as_float ? component_bytes<float>(values, l) : component_bytes<double>(values, l),
                              compression));
    write_file(path, [&](std::ostream& file) {
        write_header(file, compression, mesh, now);
        for (size_t l = 0; l < arrays.size(); ++l)
            file << "<DataArray type=\"" << (as_float ? "Float32" : "Float64") << "\" Name=\"" << name << "_" << l
                 << "\" format=\"binary\">\n"
                 << arrays[l] << "\n</DataArray>\n";
        file << "</PointData>\n</Piece>\n</ImageData>\n</VTKFile>\n";
    });
}

// ---- reading VTI, in the layout written above or with the older raw part at the end

// The first match of a pattern with one group.
static std::optional<std::string> find(const std::string& text, const std::string& pattern)
{
    std::smatch match;
    if (!std::regex_search(text, match, std::regex(pattern))) return {};
    return match[1];
}

static std::string attribute(const std::string& tag, const std::string& name)
{
    const auto value = find(tag, "\\s" + name + "=\"([^\"]*)\"");
    if (!value) throw std::runtime_error("it has no " + name);
    return *value;
}

static std::optional<progress_t> progress_in(const std::string& header)
{
    const auto step = find(header, "Name=\"Step\"[^>]*>([^<]*)<");
    const auto time = find(header, "Name=\"TimeValue\"[^>]*>([^<]*)<");
    if (!step || !time) return {};
    return progress_t(to_number<long>(*step), to_number<real_t>(*time));
}

static void require_same_mesh(const std::string& header, const mesh_t& mesh)
{
    std::istringstream extent(attribute(header, "WholeExtent")), spacings(attribute(header, "Spacing"));
    for (int axis = 0; axis < 3; ++axis) {
        long first = 0, last = 0;
        real_t spacing = 0;
        extent >> first >> last;
        spacings >> spacing;
        if (last - first + 1 != mesh.points[axis])
            throw std::runtime_error("it has a different number of cells than the mesh");
        if (!(std::abs(spacing - mesh.spacing[axis]) < real_t(1e-5) * mesh.spacing[axis]))
            throw std::runtime_error("it has a different spacing than the mesh");
    }
}

// The file says how it is compressed, so reading needs no settings.
static std::optional<compressor_t> compressor_in(const std::string& header)
{
    const auto vtk_name = find(header, "\\scompressor=\"([^\"]*)\"");
    if (!vtk_name) return {};
    for (const auto& [name, compressor] : compressors)
        if (compressor.vtk_name == *vtk_name) return compressor;
    throw std::runtime_error("its compressor " + *vtk_name + " is not known here");
}

struct saved_array_t
{
    std::string tag;
    size_t      text;        // where the text after the tag starts in the file
};

static std::vector<saved_array_t> arrays_between(const std::string& file, size_t start, size_t end)
{
    std::vector<saved_array_t> arrays;
    for (size_t at = file.find("<DataArray", start); at < end; at = file.find("<DataArray", at)) {
        const size_t close = file.find('>', at);
        if (close >= end) throw std::runtime_error("it ends too early");
        arrays.push_back({file.substr(at, close - at + 1), close + 1});
        at = close;
    }
    return arrays;
}

// The `size` bytes of an array, from its own tag or from the raw part.
static std::string bytes_of(const std::string& file, const saved_array_t& array, size_t size,
                            const std::optional<compressor_t>& compressor)
{
    const std::string format = attribute(array.tag, "format");
    if (format == "binary") {
        const size_t end = std::min(file.find('<', array.text), file.size());
        return unpack(from_base64(std::string_view(file).substr(array.text, end - array.text)), 0, size, compressor);
    }
    const size_t raw = file.find(raw_part);
    if (format != "appended" || raw == std::string::npos)
        throw std::runtime_error("its numbers are neither in base64 nor in a raw part");
    return unpack(file, raw + raw_part.size() + to_number<size_t>(attribute(array.tag, "offset")), size, compressor);
}

template<class Number>
static void set_component(ndarray_t& values, int component, const std::string& bytes)
{
    const std::vector<Number> numbers = from_bytes<Number>(bytes);
    size_t i = 0;
    for_each_vti_point(values.layout.points,
                       [&](const index3_t& point) { values(point, component) = numbers[i++]; });
}

static loaded_t read_vti(const std::string& file, const layout_t& layout, const mesh_t& mesh)
{
    const size_t start = file.find("<PointData"), end = file.find("</PointData>");
    if (start == std::string::npos || end == std::string::npos)
        throw std::runtime_error("it is not a complete .vti file with values at points");
    const std::string header = file.substr(0, start);
    if (attribute(header, "byte_order") != byte_order || attribute(header, "header_type") != "UInt64")
        throw std::runtime_error("its byte_order or header_type is not the one written here");
    require_same_mesh(header, mesh);

    const std::vector<saved_array_t> arrays = arrays_between(file, start, end);
    if (arrays.size() != static_cast<size_t>(layout.components))
        throw std::runtime_error("it has " + std::to_string(arrays.size()) + " components, the field has " +
                                 std::to_string(layout.components));

    const std::optional<compressor_t> compressor = compressor_in(header);
    loaded_t loaded{ndarray_t(layout), progress_in(header)};
    for (int l = 0; l < layout.components; ++l) {
        const std::string type = attribute(arrays[l].tag, "type");
        const auto bytes = [&](size_t number) {
            return bytes_of(file, arrays[l], product(layout.points) * number, compressor);
        };
        if (type == "Float32") set_component<float>(loaded.values, l, bytes(sizeof(float)));
        else if (type == "Float64") set_component<double>(loaded.values, l, bytes(sizeof(double)));
        else throw std::runtime_error("its numbers are " + type + ", not Float32 or Float64");
    }
    return loaded;
}

loaded_t load_vti(const std::filesystem::path& path, const layout_t& layout, const mesh_t& mesh)
{
    const std::string file = read_file(path);
    try {
        return read_vti(file, layout, mesh);
    } catch (const std::exception& error) {
        throw std::runtime_error("cannot use " + path.string() + ": " + error.what());
    }
}

}  // namespace ogk
