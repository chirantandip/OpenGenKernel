#include "generator.hpp"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>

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

// ---- pystencils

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

static files_t generated(const code_t& code, const std::string& axes, const std::filesystem::path& cache_path)
{
    const std::string folder = std::filesystem::absolute(cache_path).lexically_normal();
    std::vector<std::string> words{"env", "PYTHONPATH=" OGK_FOLDER, python(), "-m", "pyOGK",
                                   code.equations, axes, folder, OGK_PACKAGE};
    for (const auto& [name, value] : code.kernel_options) words.push_back(name + "=" + value);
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

const generator_t pystencils{.files = generated, .version = module_text};

}  // namespace ogk
