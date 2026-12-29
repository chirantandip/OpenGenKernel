#include "generator.hpp"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "constants.hpp"

namespace ogk {

// ---- running a command

// For the shell, so that no character of `word` is special.
static std::string quoted(const std::string& word)
{
    std::string text = "'";
    for (char c : word) text += (c == '\'') ? std::string("'\\''") : std::string(1, c);
    return text + "'";
}

static std::string joined(const std::vector<std::string>& words)
{
    std::string line;
    for (const std::string& word : words) line += quoted(word) + " ";
    return line;
}

static std::string read_all(FILE* pipe)
{
    std::string text;
    std::array<char, 4096> chunk;
    while (const size_t n = std::fread(chunk.data(), 1, chunk.size(), pipe)) text.append(chunk.data(), n);
    return text;
}

// The command's own error messages go to the terminal. Throws if it fails.
static std::string run_command(const std::vector<std::string>& words)
{
    FILE* pipe = popen(joined(words).c_str(), "r");
    if (!pipe) throw std::runtime_error("cannot start a shell");
    const std::string output = read_all(pipe);
    if (pclose(pipe) != 0) throw std::runtime_error("a command failed; its message is above");
    return output;
}

// ---- what the generator is told about the constants and options

// The names in INDEX_t comp(NumComps);
static std::set<std::string> sizes_in(const std::string& equations)
{
    const std::regex index_space("INDEX_t\\s+\\w+\\s*\\(\\s*(\\w+)");
    std::set<std::string> sizes;
    for (std::sregex_iterator match(equations.begin(), equations.end(), index_space), end; match != end; ++match)
        sizes.insert((*match)[1]);
    return sizes;
}

// Every `count` parts in a row become one part [a,b,...].
static std::vector<std::string> grouped(const std::vector<std::string>& parts, size_t count)
{
    std::vector<std::string> groups;
    for (size_t i = 0; i < parts.size(); ++i)
        if (i % count == 0) groups.push_back("[" + parts[i]);
        else groups.back() += "," + parts[i];
    for (std::string& group : groups) group += "]";
    return groups;
}

// Such as [[2,3],[3,1]]: the pattern of the entries, not their values.
static std::string pattern_text(const tensor_t& tensor)
{
    std::vector<std::string> parts;
    for (int entry : pattern_of(tensor)) parts.push_back(std::to_string(entry));
    for (auto n = tensor.shape.rbegin(); n != tensor.shape.rend(); ++n) parts = grouped(parts, *n);
    return parts.front();
}

// NAME=VALUE for every option and constant.
static std::vector<std::string> given(const code_t& code)
{
    std::vector<std::string> words;
    for (const auto& [name, value] : code.kernel_options) words.push_back(name + "=" + value);
    const std::set<std::string> sizes = sizes_in(code.equations);
    for (const auto& [name, tensor] : read_values(code.assigned))
        words.push_back(name + "=" + (sizes.contains(name) ? trimmed(code.assigned.at(name)) : pattern_text(tensor)));
    return words;
}

// ---- pyOGK

static std::string python()
{
    const char* variable = std::getenv("OGK_PYTHON");
    return variable ? variable : OGK_PYTHON;
}

// Each file follows after a line "//@ file NAME".
static files_t split_files(const std::string& text)
{
    const std::string mark = "//@ file ";
    files_t files;
    std::string name;
    std::istringstream lines(text);
    for (std::string line; std::getline(lines, line);)
        if (line.starts_with(mark)) name = line.substr(mark.size());
        else files[name] += line + "\n";
    return files;
}

// -P: Python does not look for pyOGK in the folder where the program starts.
files_t generate(const code_t& code, const mesh_t& mesh, const std::filesystem::path& cache_path)
{
    const std::string folder = std::filesystem::absolute(cache_path).lexically_normal();
    std::vector<std::string> words{"env", "PYTHONPATH=" OGK_FOLDER, python(), "-P", "-m", "pyOGK",
                                   code.equations, mesh.axes(), folder, OGK_PACKAGE};
    for (const std::string& word : given(code)) words.push_back(word);
    return split_files(run_command(words));
}

// The text of the module and its templates.
static std::string module_text()
{
    std::set<std::filesystem::path> paths;
    for (const auto& entry : std::filesystem::recursive_directory_iterator(OGK_FOLDER "/pyOGK"))
        if (entry.is_regular_file() && entry.path().extension() != ".pyc") paths.insert(entry.path());
    std::string text;
    for (const std::filesystem::path& path : paths) text += read_file(path);
    return text;
}

std::string generated_from(const code_t& code, const mesh_t& mesh)
{
    const std::string equations = std::regex_replace(code.equations, std::regex("\\s+"), " ");
    std::string text = module_text() + "\n" + trimmed(equations) + "\naxes " + mesh.axes();
    for (const std::string& word : given(code)) text += "\n" + word;
    return text;
}

}  // namespace ogk
