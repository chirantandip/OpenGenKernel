#include "cache.hpp"

#include <algorithm>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

#include "generator.hpp"
#include "generic_solver.hpp"

namespace ogk {

// ---- cache.txt: lines with a name and a hash, one for each file and one for what they were made from

using records_t = std::map<std::string, std::string>;

static const std::string made_from = "made_from";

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

static bool has_all_files(const std::filesystem::path& folder, const records_t& records)
{
    return std::all_of(records.begin(), records.end(), [&](const auto& record) {
        return record.first == made_from || std::filesystem::exists(folder / record.first);
    });
}

void update_cache(const std::filesystem::path& folder, const code_t& code, const mesh_t& mesh)
{
    records_t records = read_records(folder / "cache.txt");
    const std::string now = hash_of(generated_from(code, mesh));
    if (records[made_from] != now || !has_all_files(folder, records)) {
        for (const auto& [name, text] : generate(code, mesh, folder)) replace_file(folder / name, text, records);
        records[made_from] = now;
        std::cout << "generated " << (folder / "kernel.cl").string() << "\n";
    }
    replace_file(folder / "code.code", code.text, records);
    write_records(folder / "cache.txt", records);
}

// ---- kernels

static program_t program_in(const std::filesystem::path& folder)
{
    return read_program(read_file(folder / "kernel.cl"));
}

static void require_zeros(const std::vector<std::string>& zeros, const values_t& values)
{
    const std::set<std::string> left_out(zeros.begin(), zeros.end());
    for (const auto& [name, tensor] : values)
        for (size_t i = 0; i < tensor.values.size(); ++i)
            if (tensor.values[i] != 0 && left_out.contains(entry_name(name, tensor, i)))
                throw std::runtime_error(entry_name(name, tensor, i) + " was 0 when the kernels were generated, "
                                         "so they do not use it; generate them again");
}

static void require_patterns(const std::map<std::string, std::vector<int>>& patterns, const values_t& values)
{
    for (const auto& [name, pattern] : patterns)
        if (!values.contains(name) || !fits(values.at(name), pattern))
            throw std::runtime_error("other entries of " + name + " were equal, 1 or -1 when the kernels were "
                                     "generated, and they rely on that; generate them again");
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
    const settings_t made_with = program_in(folder).options;
    if (made_with == code.kernel_options) return;
    std::string list;
    for (const auto& [name, value] : made_with) list += " " + name + " = " + value + ";";
    throw std::runtime_error("the kernels were generated with other KERNEL_ settings:" + list + " Generate them again");
}

long halo_of(const std::filesystem::path& folder)
{
    return program_in(folder).halo;
}

kernels_t make_kernels(const std::string& source, const values_t& values, const mesh_t& mesh, backend_t& backend,
                       const std::filesystem::path& compiled)
{
    const program_t program = read_program(source);
    require_zeros(program.zeros, values);
    require_patterns(program.patterns, values);
    require_axes(program.axes, mesh);
    const long step = layout_t{mesh.points, 1, program.halo, backend.order}.component_step();
    return backend.compiler.compile("#define COMPONENT " + std::to_string(step) + "L\n" + defines(values) + source,
                                    compiled);
}

kernels_t load_kernels(const std::filesystem::path& folder, const values_t& values, const mesh_t& mesh,
                       backend_t& backend)
{
    return make_kernels(read_file(folder / "kernel.cl"), values, mesh, backend, folder / "kernel.exe");
}

}  // namespace ogk
