#include "cache.hpp"

#include <algorithm>
#include <iostream>
#include <iterator>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

#include "generic_solver.hpp"

namespace ogk {

static std::string hash_of(const std::string& text) { return std::to_string(std::hash<std::string>{}(text)); }

// ---- what the kernels depend on: the generator, the equations, the options, the axes, the sizes, and which entries are zero

static std::set<std::string> sizes_in(const std::string& equations)
{
    const std::regex index_space("INDEX_t\\s+\\w+\\s*\\(\\s*(\\w+)");
    std::set<std::string> sizes;
    for (std::sregex_iterator match(equations.begin(), equations.end(), index_space), end; match != end; ++match)
        sizes.insert((*match)[1]);
    return sizes;
}

static std::string structure_of(const code_t& code, const mesh_t& mesh, const generator_t& generator)
{
    std::ostringstream text;
    text << generator.version() << "\n" << equations_only(code) << "\naxes " << mesh.axes();
    for (const auto& [name, value] : code.kernel_options) text << "\n" << name << " " << value;
    const std::set<std::string> sizes = sizes_in(code.equations);
    for (const auto& [name, tensor] : read_values(code.assigned)) {
        text << "\n" << name;
        for (int n : tensor.shape) text << " " << n;
        text << ":";
        for (real_t x : tensor.values) text << " " << (sizes.contains(name) ? x : real_t(x != 0));
    }
    return text.str();
}

// ---- cache.txt: lines with a name and a hash

using records_t = std::map<std::string, std::string>;

static records_t read_records(const std::filesystem::path& path)
{
    records_t records;
    if (!std::filesystem::exists(path)) return records;
    std::istringstream words(read_file(path));
    for (std::string name, hash; words >> name >> hash;) records[name] = hash;
    return records;
}

static void write_records(const std::filesystem::path& path, const records_t& records)
{
    std::string text;
    for (const auto& [name, hash] : records) text += name + " " + hash + "\n";
    write_file(path, text);
}

// ---- writing a file without losing an edited one

static std::filesystem::path unused_name(const std::filesystem::path& path)
{
    const std::filesystem::path start = path.parent_path() / path.stem();
    std::filesystem::path name = start.string() + ".edited" + path.extension().string();
    for (int i = 2; std::filesystem::exists(name); ++i)
        name = start.string() + ".edited" + std::to_string(i) + path.extension().string();
    return name;
}

static void keep_if_edited(const std::filesystem::path& path, const std::string& recorded)
{
    if (!std::filesystem::exists(path) || hash_of(read_file(path)) == recorded) return;
    const std::filesystem::path kept = unused_name(path);
    std::filesystem::rename(path, kept);
    std::cout << "you edited " << path.string() << "; your version is now " << kept.string() << "\n";
}

// If the file would become what was written last time, it stays, edited or not.
static void replace_file(const std::filesystem::path& path, const std::string& text, records_t& records)
{
    std::string& recorded = records[path.filename().string()];
    if (std::filesystem::exists(path) && hash_of(text) == recorded) return;
    keep_if_edited(path, recorded);
    write_file(path, text);
    recorded = hash_of(text);
}

// ---- the folder

static bool has_all_files(const std::filesystem::path& folder)
{
    const auto names = {"kernel.cl", "main.hpp", "main.tpp", "main.cpp", "CMakeLists.txt"};
    return std::all_of(names.begin(), names.end(),
                       [&](const char* name) { return std::filesystem::exists(folder / name); });
}

void update_cache(const std::filesystem::path& folder, const code_t& code, const mesh_t& mesh,
                  const generator_t& generator)
{
    records_t records = read_records(folder / "cache.txt");
    const std::string structure = hash_of(structure_of(code, mesh, generator));
    if (records["structure"] != structure || !has_all_files(folder)) {
        for (const auto& [name, text] : generator.files(code, mesh.axes(), folder))
            replace_file(folder / name, text, records);
        records["structure"] = structure;
        std::cout << "generated " << (folder / "kernel.cl").string() << "\n";
    }
    replace_file(folder / "code.code", code.text, records);
    write_records(folder / "cache.txt", records);
}

// ---- kernels

static void require_zeros(const std::vector<std::string>& zeros, const values_t& values)
{
    const std::set<std::string> left_out(zeros.begin(), zeros.end());
    for (const auto& [name, tensor] : values)
        for (size_t i = 0; i < tensor.values.size(); ++i)
            if (tensor.values[i] != 0 && left_out.contains(entry_name(name, tensor, i)))
                throw std::runtime_error(entry_name(name, tensor, i) + " was 0 when the kernels were generated, "
                                         "so they do not use it; generate them again");
}

static void require_axes(const std::string& axes, const mesh_t& mesh)
{
    for (char axis : mesh.axes())
        if (axes.find(axis) == std::string::npos)
            throw std::runtime_error(std::string("the kernels were generated for a mesh with one cell along ") + axis +
                                     "; generate them again");
}

void require_options(const std::filesystem::path& folder, const code_t& code)
{
    for (const auto& [name, value] : read_program(read_file(folder / "kernel.cl")).options)
        if (!code.kernel_options.contains(name) || code.kernel_options.at(name) != value)
            throw std::runtime_error("the kernels were generated with " + name + " = " + value + "; generate them again");
}

kernels_t make_kernels(const std::string& source, const values_t& values, const mesh_t& mesh, backend_t& backend,
                       const std::filesystem::path& compiled)
{
    const program_t program = read_program(source);
    require_zeros(program.zeros, values);
    require_axes(program.axes, mesh);
    return backend.compiler->compile(defines(values) + source, compiled);
}

kernels_t load_kernels(const std::filesystem::path& folder, const values_t& values, const mesh_t& mesh,
                       backend_t& backend)
{
    return make_kernels(read_file(folder / "kernel.cl"), values, mesh, backend, folder / "kernel.exe");
}

}  // namespace ogk
