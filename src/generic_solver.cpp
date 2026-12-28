#include "generic_solver.hpp"

#include <sstream>
#include <stdexcept>
#include <utility>

namespace ogk {

// ---- the description at the top of kernel.cl

static std::string read_name(std::istream& words)
{
    std::string name;
    words >> name;
    return name;
}

static std::vector<std::string> read_names(std::istream& words)
{
    std::vector<std::string> names;
    for (std::string name; words >> name;) names.push_back(name);
    return names;
}

static std::string read_rest(std::istream& words)
{
    std::string rest;
    std::getline(words, rest);
    return trimmed(rest);
}

static field_info_t read_field(std::istream& words)
{
    field_info_t field;
    words >> field.name >> field.components;
    field.sum_to_one = (read_name(words) == "SUM_TO_ONE");
    return field;
}

// Braces read from left to right.
static void read_entry(std::istream& words, program_t& program)
{
    const std::string kind = read_name(words);
    if (kind == "halo") words >> program.halo;
    else if (kind == "axes") words >> program.axes;
    else if (kind == "zero") program.zeros = read_names(words);
    else if (kind == "field") program.fields.push_back(read_field(words));
    else if (kind == "evolves") program.evolved.push_back(evolution_t{read_name(words), read_name(words)});
    else if (kind == "stores") program.stored.push_back(read_name(words));
    else if (kind == "given") program.given.push_back(read_name(words));
    else if (kind == "fill_halo") program.steps.push_back(step_t{"", read_name(words), {}});
    else if (kind == "launch") program.steps.push_back(step_t{read_name(words), read_name(words), read_names(words)});
    else if (kind == "option") {
        const std::string name = read_name(words);
        program.options[name] = read_rest(words);
    }
    else if (kind == "reflect") {
        const std::string field = read_name(words);
        program.flips[field] = read_names(words);
    }
    else throw std::runtime_error("unknown entry in the description of the kernels: " + kind);
}

program_t read_program(const std::string& kernel_source)
{
    const std::string mark = "//@ ";
    program_t program;
    std::istringstream lines(kernel_source);
    for (std::string line; std::getline(lines, line);) {
        if (!line.starts_with(mark)) continue;
        std::istringstream words(line.substr(mark.size()));
        read_entry(words, program);
    }
    if (program.steps.empty()) throw std::runtime_error("the kernel source has no //@ description of its kernels");
    return program;
}

// ---- the solver

generic_solver_t::generic_solver_t(const program_t& program, kernels_t kernels, const mesh_t& mesh, backend_t& backend,
                                   const boundaries_t& boundaries)
:   solver_t(std::move(kernels), program.halo, mesh, backend, boundaries), steps_(program.steps)
{
    for (const auto& [name, components, sum_to_one] : program.fields) {
        const auto flips = program.flips.find(name);
        fields_.emplace(name, make_field(name, components, sum_to_one,
                                         flips == program.flips.end() ? flips_t{} : flips->second));
    }
    for (const auto& [value, rate] : program.evolved) evolves(fields_.at(value), fields_.at(rate));
    for (const std::string& name : program.stored) stores(fields_.at(name));
    for (const std::string& name : program.given) given(fields_.at(name));
}

void generic_solver_t::compute_rates()
{
    for (const auto& [kernel, name, input_names] : steps_) {
        ndfield_t& field = fields_.at(name);
        if (kernel.empty()) {
            fill_halo(field);
            continue;
        }
        std::vector<const ndfield_t*> inputs;
        for (const std::string& input : input_names) inputs.push_back(&fields_.at(input));
        launch(kernel, field, inputs);
    }
}

}  // namespace ogk
