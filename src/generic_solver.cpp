#include "generic_solver.hpp"

#include <sstream>
#include <stdexcept>
#include <utility>

namespace ogk {

// ---- the description at the top of kernel.cl

static std::vector<std::string> read_names(std::istream& words)
{
    std::vector<std::string> names;
    for (std::string name; words >> name;) names.push_back(name);
    return names;
}

static field_info_t read_field(std::istream& words)
{
    field_info_t field;
    std::string property;
    words >> field.name >> field.components >> property;
    field.sum_to_one = (property == "SUM_TO_ONE");
    return field;
}

static evolution_t read_evolution(std::istream& words)
{
    evolution_t evolution;
    words >> evolution.value >> evolution.rate;
    return evolution;
}

static stage_t read_stage(std::istream& words)
{
    stage_t stage;
    words >> stage.kernel >> stage.output;
    stage.inputs = read_names(words);
    return stage;
}

static void read_flips(std::istream& words, program_t& program)
{
    std::string field;
    words >> field;
    program.flips[field] = read_names(words);
}

static void read_option(std::istream& words, program_t& program)
{
    std::string name, value;
    words >> name;
    std::getline(words, value);
    program.options[name] = trimmed(value);
}

static void read_entry(std::istream& words, program_t& program)
{
    std::string kind;
    words >> kind;
    if (kind == "option") read_option(words, program);
    else if (kind == "halo") words >> program.halo;
    else if (kind == "axes") words >> program.axes;
    else if (kind == "zero") program.zeros = read_names(words);
    else if (kind == "field") program.fields.push_back(read_field(words));
    else if (kind == "reflect") read_flips(words, program);
    else if (kind == "evolve") program.evolutions.push_back(read_evolution(words));
    else if (kind == "kernel") program.stages.push_back(read_stage(words));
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
    if (program.stages.empty()) throw std::runtime_error("the kernel source has no //@ description of its kernels");
    return program;
}

// ---- the solver

generic_solver_t::generic_solver_t(const program_t& program, kernels_t kernels, const mesh_t& mesh, backend_t& backend,
                                   const boundaries_t& boundaries)
:   solver_t(std::move(kernels), program.halo, mesh, backend, boundaries), program_(program)
{
    make_fields();
    name_roles();
}

void generic_solver_t::make_fields()
{
    for (const auto& [name, components, sum_to_one] : program_.fields)
        fields_.emplace(name, make_field(name, components, sum_to_one,
                                         program_.flips.contains(name) ? program_.flips.at(name) : flips_t{}));
}

void generic_solver_t::name_roles()
{
    std::set<std::string> computed, evolved;
    for (const stage_t& stage : program_.stages) computed.insert(stage.output);
    for (const auto& [value, rate] : program_.evolutions) {
        evolves(fields_.at(value), fields_.at(rate));
        evolved.insert(value);
        rates_.insert(rate);
    }
    for (const field_info_t& info : program_.fields) {
        ndfield_t& field = fields_.at(info.name);
        if (!computed.contains(info.name)) uncomputed_.push_back(&field);
        if (evolved.contains(info.name) || rates_.contains(info.name)) continue;
        if (computed.contains(info.name)) stores(field);
        else given(field);
    }
}

void generic_solver_t::compute_rates()
{
    for (ndfield_t* field : uncomputed_) fill_halo(*field);
    for (const stage_t& stage : program_.stages) run(stage);
}

void generic_solver_t::run(const stage_t& stage)
{
    std::vector<const ndfield_t*> inputs;
    for (const std::string& name : stage.inputs) inputs.push_back(&fields_.at(name));
    ndfield_t& output = fields_.at(stage.output);
    launch(stage.kernel, output, inputs);
    if (!rates_.contains(stage.output)) fill_halo(output);        // later kernels read its neighbours
}

}  // namespace ogk
