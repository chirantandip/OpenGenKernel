// code.hpp: reading a .code file.
//
// The file has four kinds of statements:
//   settings         MESH_..., SOLVERLOOP_..., DEVICE_..., DATA_..., CACHE_... and INITFIELD
//   kernel options   KERNEL_...; only the generator knows what they mean
//   constants        ASSIGN
//   the equations    all the rest; the generator turns them into kernels
// The kernels do not depend on the settings, except on which axes of the mesh have
// more than one cell, and hardly on the constants (generator.hpp). Comments start with # or //.
#pragma once

#include <filesystem>
#include <functional>
#include <map>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace ogk {

// ---- files

std::string read_file(const std::filesystem::path& path);

// Written beside an existing file and then renamed, so that a crash while
// writing leaves the old one intact.
void write_file(const std::filesystem::path& path, const std::function<void(std::ostream&)>& write);
void write_file(const std::filesystem::path& path, const std::string& text);

std::string hash_of(const std::string& text);        // to see later whether a text is the same

// ---- a .code file

using settings_t = std::map<std::string, std::string>;       // name -> value, without spaces around it

struct code_t
{
    std::string text;              // the whole file
    std::string equations;         // without all that follows
    settings_t  assigned;          // constant -> its ASSIGN value
    settings_t  settings;
    settings_t  kernel_options;
    settings_t  initfields;        // field -> its INITFIELD state
};

code_t parse_code(const std::string& text);
code_t read_code(const std::filesystem::path& path);

// ---- taking settings: each reader removes its own, so that what is left is a mistake

std::string take(settings_t& settings, const std::string& name);        // throws if it is missing
std::string take_or(settings_t& settings, const std::string& name, const std::string& fallback);
void        require_all_taken(const settings_t& settings);

// ---- what a value can be: a number, a list {a, b} or [a, b], an option by name, or a call name(a, b)

std::string              trimmed(const std::string& text);
bool                     is_list(const std::string& text);
std::vector<std::string> to_list(const std::string& text);        // a value without brackets is a list of one
std::vector<std::string> split(const std::string& text, char separator);        // not inside brackets

template<class Number>
Number to_number(const std::string& text)
{
    std::istringstream words(text);
    Number number;
    if (!(words >> number) || !(words >> std::ws).eof())
        throw std::runtime_error("cannot read the number '" + text + "'");
    return number;
}

struct call_t
{
    std::string              name;
    std::vector<std::string> arguments;
};

bool   is_call(const std::string& text);
call_t to_call(const std::string& text);

// The options of one kind of choice, by the name a .code file uses. A program
// can add its own:  integrators["mine"] = my_integrator;
template<class Option>
using options_t = std::map<std::string, Option>;

template<class Option>
const Option& choose(const options_t<Option>& options, const std::string& text)
{
    const auto found = options.find(trimmed(text));
    if (found != options.end()) return found->second;
    std::string names;
    for (const auto& [name, option] : options) names += " " + name;
    throw std::runtime_error("unknown option '" + trimmed(text) + "'; there are:" + names);
}

}  // namespace ogk
