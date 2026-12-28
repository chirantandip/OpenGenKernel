#include "code.hpp"

#include <fstream>
#include <iterator>
#include <regex>

namespace ogk {

// ---- files

std::string read_file(const std::filesystem::path& path)
{
    std::ifstream file(path, std::ios::binary);
    const std::string text{std::istreambuf_iterator<char>(file), {}};
    if (!file) throw std::runtime_error("cannot read " + path.string());
    return text;
}

void write_file(const std::filesystem::path& path, const std::function<void(std::ostream&)>& write)
{
    if (path.has_parent_path()) std::filesystem::create_directories(path.parent_path());
    const std::filesystem::path unfinished = path.string() + ".unfinished";
    std::ofstream file(unfinished, std::ios::binary);
    write(file);
    file.close();
    if (!file) throw std::runtime_error("cannot write " + path.string());
    std::filesystem::rename(unfinished, path);
}

void write_file(const std::filesystem::path& path, const std::string& text)
{
    write_file(path, [&](std::ostream& file) { file << text; });
}

// ---- a .code file

// Move every `name = value;` out of `text`, where `name` is a pattern with one group.
static settings_t extract(std::string& text, const std::string& name)
{
    const std::regex statement("\\b" + name + "\\s*=\\s*([^;]*?)\\s*;");
    settings_t found;
    for (std::sregex_iterator match(text.begin(), text.end(), statement), end; match != end; ++match)
        if (!found.emplace((*match)[1], (*match)[2]).second)
            throw std::runtime_error((*match)[1].str() + " is set twice");
    text = std::regex_replace(text, statement, "");
    return found;
}

static std::string without_comments(const std::string& text)
{
    return std::regex_replace(text, std::regex("(#|//)[^\n]*"), "");
}

static settings_t extract_assigned(std::string& equations) { return extract(equations, "ASSIGN\\s+(\\w+)"); }

code_t parse_code(const std::string& text)
{
    code_t code;
    code.text           = text;
    code.equations      = without_comments(text);
    code.settings       = extract(code.equations, "((?:MESH|SOLVERLOOP|DEVICE|DATA|CACHE)_\\w+)");
    code.kernel_options = extract(code.equations, "(KERNEL_\\w+)");
    code.initfields     = extract(code.equations, "INITFIELD\\s+(\\w+)");
    std::string rest = code.equations;
    code.assigned    = extract_assigned(rest);
    return code;
}

code_t read_code(const std::filesystem::path& path) { return parse_code(read_file(path)); }

std::string equations_only(const code_t& code)
{
    std::string equations = code.equations;
    extract_assigned(equations);
    return trimmed(std::regex_replace(equations, std::regex("\\s+"), " "));
}

// ---- taking settings

std::string take(settings_t& settings, const std::string& name)
{
    if (!settings.contains(name)) throw std::runtime_error("the .code file needs " + name + " = ...;");
    return take_or(settings, name, "");
}

std::string take_or(settings_t& settings, const std::string& name, const std::string& fallback)
{
    const auto setting = settings.extract(name);
    return setting ? setting.mapped() : fallback;
}

void require_all_taken(const settings_t& settings)
{
    if (!settings.empty()) throw std::runtime_error("unknown setting " + settings.begin()->first);
}

// ---- values

std::string trimmed(const std::string& text)
{
    const std::string blank = " \t\r\n";
    const size_t first = text.find_first_not_of(blank);
    return first == std::string::npos ? "" : text.substr(first, text.find_last_not_of(blank) - first + 1);
}

// The parts between commas that are not inside brackets.
std::vector<std::string> split(const std::string& text, char separator)
{
    std::vector<std::string> parts{""};
    int depth = 0;
    for (char c : text) {
        if (c == '[' || c == '{' || c == '(') ++depth;
        if (c == ']' || c == '}' || c == ')') --depth;
        if (c == separator && depth == 0) parts.emplace_back();
        else parts.back() += c;
    }
    for (std::string& part : parts) part = trimmed(part);
    return parts;
}

bool is_list(const std::string& text)
{
    const std::string list = trimmed(text);
    return (list.starts_with('[') && list.ends_with(']')) || (list.starts_with('{') && list.ends_with('}'));
}

std::vector<std::string> to_list(const std::string& text)
{
    const std::string list = trimmed(text);
    return split(is_list(list) ? list.substr(1, list.size() - 2) : list, ',');
}

static const std::regex call("\\s*(\\w+)\\s*\\(([\\s\\S]*)\\)\\s*");

bool is_call(const std::string& text) { return std::regex_match(text, call); }

call_t to_call(const std::string& text)
{
    std::smatch match;
    if (!std::regex_match(text, match, call))
        throw std::runtime_error("expected name(value, ...), got '" + text + "'");
    return {match[1], split(match[2], ',')};
}

}  // namespace ogk
