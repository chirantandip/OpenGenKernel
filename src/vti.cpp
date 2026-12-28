#include "vti.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <limits>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "code.hpp"

namespace ogk {

// A text header describes the mesh and the arrays. The numbers follow in one
// binary part, where each array has its own offset. They are saved as real_t, in
// the byte order of this computer, x fastest.

static const std::string byte_order  = std::endian::native == std::endian::little ? "LittleEndian" : "BigEndian";
static const std::string binary_part = "<AppendedData encoding=\"raw\">\n_";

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

// ---- how the bytes of an array are stored

static std::string bytes_at(const std::string& file, size_t start, size_t size)
{
    if (start > file.size() || size > file.size() - start) throw std::runtime_error("it ends too early");
    return file.substr(start, size);
}

// Uncompressed, the number of bytes and then the bytes. Compressed, four sizes
// and then one compressed block.
static std::string pack(const std::string& bytes, const std::optional<compression_t>& compression)
{
    if (!compression) return to_bytes<uint64_t>({bytes.size()}) + bytes;
    const std::string block = compression->compressor.compress(bytes, compression->level);
    const size_t blocks = 1, shorter_last_block = 0;
    return to_bytes<uint64_t>({blocks, bytes.size(), shorter_last_block, block.size()}) + block;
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

static std::string component_bytes(const ndarray_t& values, int component)
{
    std::vector<real_t> numbers;
    numbers.reserve(product(values.layout.points));
    for_each_vti_point(values.layout.points,
                       [&](const index3_t& point) { numbers.push_back(values(point, component)); });
    return to_bytes(numbers);
}

// ParaView shows TimeValue as the time of the file.
static void write_header(std::ostream& file, const std::string& name, const std::vector<std::string>& arrays,
                         const std::optional<compression_t>& compression, const mesh_t& mesh, const progress_t& now)
{
    const std::string type = real_is_float ? "Float32" : "Float64";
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
         << "<DataArray type=\"" << type << "\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">" << now.time()
         << "</DataArray>\n"
         << "</FieldData>\n"
         << "<Piece Extent=\"" << extent.str() << "\">\n<PointData>\n";
    size_t offset = 0;
    for (size_t l = 0; l < arrays.size(); ++l) {
        file << "<DataArray type=\"" << type << "\" Name=\"" << name << "_" << l << "\" format=\"appended\" offset=\""
             << offset << "\"/>\n";
        offset += arrays[l].size();
    }
    file << "</PointData>\n</Piece>\n</ImageData>\n";
}

void save_vti(const std::filesystem::path& path, const std::string& name, const ndarray_t& values, const mesh_t& mesh,
              const progress_t& now, const std::optional<compression_t>& compression)
{
    std::vector<std::string> arrays;
    for (int l = 0; l < values.layout.components; ++l) arrays.push_back(pack(component_bytes(values, l), compression));
    write_file(path, [&](std::ostream& file) {
        write_header(file, name, arrays, compression, mesh, now);
        file << binary_part;
        for (const std::string& array : arrays) file << array;
        file << "\n</AppendedData>\n</VTKFile>\n";
    });
}

// ---- reading VTI, in the layout written above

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

static std::vector<std::string> array_tags(const std::string& header)
{
    const std::regex tag("<DataArray[^>]*format=\"appended\"[^>]*>");
    std::vector<std::string> tags;
    for (std::sregex_iterator found(header.begin(), header.end(), tag), end; found != end; ++found)
        tags.push_back(found->str());
    return tags;
}

template<class Number>
static void set_component(ndarray_t& values, int component, const std::string& bytes)
{
    const std::vector<Number> numbers = from_bytes<Number>(bytes);
    size_t i = 0;
    for_each_vti_point(values.layout.points,
                       [&](const index3_t& point) { values(point, component) = static_cast<real_t>(numbers[i++]); });
}

static loaded_t read_vti(const std::string& file, const layout_t& layout, const mesh_t& mesh)
{
    const size_t end = file.find(binary_part);
    if (end == std::string::npos) throw std::runtime_error("it is not a .vti file with raw appended data");
    const std::string header = file.substr(0, end);
    if (attribute(header, "byte_order") != byte_order || attribute(header, "header_type") != "UInt64")
        throw std::runtime_error("its byte_order or header_type is not the one written here");
    require_same_mesh(header, mesh);

    const std::vector<std::string> tags = array_tags(header);
    if (tags.size() != static_cast<size_t>(layout.components))
        throw std::runtime_error("it has " + std::to_string(tags.size()) + " components, the field has " +
                                 std::to_string(layout.components));

    const std::optional<compressor_t> compressor = compressor_in(header);
    loaded_t loaded{ndarray_t(layout), progress_in(header)};
    for (int l = 0; l < layout.components; ++l) {
        const size_t start = end + binary_part.size() + to_number<size_t>(attribute(tags[l], "offset"));
        const std::string type = attribute(tags[l], "type");
        const auto bytes = [&](size_t number) {
            return unpack(file, start, product(layout.points) * number, compressor);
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
