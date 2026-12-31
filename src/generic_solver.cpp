#include "generic_solver.hpp"

#include <algorithm>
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
    for (const std::string& property : read_names(words))
        if (property == "SUM_TO_ONE") field.sum_to_one = true;
        else field.storage = choose(storages, property);
    return field;
}

// Braces read from left to right.
static void read_entry(std::istream& words, program_t& program)
{
    const std::string kind = read_name(words);
    if (kind == "halo") words >> program.halo;
    else if (kind == "axes") words >> program.axes;
    else if (kind == "zero") program.zeros = read_names(words);
    else if (kind == "pattern") {
        std::vector<int>& pattern = program.patterns[read_name(words)];
        for (int number; words >> number;) pattern.push_back(number);
    }
    else if (kind == "field") program.fields.push_back(read_field(words));
    else if (kind == "evolves") program.evolved.push_back(evolution_t{read_name(words), read_name(words)});
    else if (kind == "stores") program.stored.push_back(read_name(words));
    else if (kind == "given") program.given.push_back(read_name(words));
    else if (kind == "fill_halo") program.steps.push_back(step_t{"", {read_name(words)}, {}});
    else if (kind == "launch") program.steps.push_back(step_t{read_name(words), split(read_name(words), ','), read_names(words)});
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
    for (const auto& [name, components, sum_to_one, storage] : program.fields) {
        const auto flips = program.flips.find(name);
        fields_.emplace(name, make_field(name, components, sum_to_one,
                                         flips == program.flips.end() ? flips_t{} : flips->second, storage));
    }
    for (const auto& [value, rate] : program.evolved) evolves(fields_.at(value), fields_.at(rate));
    for (const std::string& name : program.stored) stores(fields_.at(name));
    for (const std::string& name : program.given) given(fields_.at(name));
}

void generic_solver_t::run(std::optional<real_t> dt)
{
    for (const auto& [kernel, output_names, input_names] : steps_) {
        std::vector<ndfield_t*> outputs;
        for (const std::string& output : output_names) outputs.push_back(&fields_.at(output));
        if (kernel.empty()) {
            fill_halo(*outputs.front());
            continue;
        }
        std::vector<const ndfield_t*> inputs;
        for (const std::string& input : input_names) inputs.push_back(&fields_.at(input));
        if (dt && has_kernel(kernel + "_step")) launch(kernel + "_step", outputs, inputs, *dt);
        else launch(kernel, outputs, inputs);
    }
}

// The kernels read the old values of every field, because the new ones take their place only at the end.
bool generic_solver_t::make_step(real_t dt)
{
    const auto writes_rate = [&](const step_t& step) {
        return !step.kernel.empty() && std::any_of(evolved().begin(), evolved().end(), [&](const evolved_t& field) {
            return std::any_of(step.outputs.begin(), step.outputs.end(),
                               [&](const std::string& output) { return &fields_.at(output) == &field.rate; });
        });
    };
    for (const step_t& step : steps_)
        if (writes_rate(step) && !has_kernel(step.kernel + "_step")) return false;
    run(dt);
    for (const auto& [value, rate] : evolved()) swap_values(value, rate);
    return true;
}

}  // namespace ogk
