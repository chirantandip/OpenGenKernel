#include "solver.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace ogk {

solver_t::solver_t(kernels_t kernels, long halo, const mesh_t& m, backend_t& backend, const boundaries_t& boundaries)
:   mesh(m), kernels_(std::move(kernels)), halo_(halo), backend_(backend), boundaries_(boundaries)
{
    require_valid(mesh);
}

std::vector<const ndfield_t*> solver_t::state() const
{
    std::vector<const ndfield_t*> fields;
    for (const auto& [value, rate] : evolved_) fields.push_back(&value);
    fields.insert(fields.end(), given_.begin(), given_.end());
    return fields;
}

ndfield_t& solver_t::input(const std::string& name) const
{
    for (const auto& [value, rate] : evolved_) if (value.name == name) return value;
    for (ndfield_t* field : given_) if (field->name == name) return *field;
    for (ndfield_t* field : stored_)
        if (field->name == name) throw std::invalid_argument(name + " is computed, so it cannot have an INITFIELD");
    throw std::invalid_argument("the equations have no field " + name);
}

ndfield_t solver_t::make_field(const std::string& name, int components, bool sum_to_one, const flips_t& flips,
                               storage_t storage)
{
    return ndfield_t(name, layout_t{mesh.points, components, halo_, backend_.order, storage}, sum_to_one, flips,
                     backend_);
}

// The arguments of a kernel are the spacing, the time step if it makes one, the outputs and the inputs.
void solver_t::launch(const std::string& kernel, const std::vector<ndfield_t*>& outputs,
                      const std::vector<const ndfield_t*>& inputs, std::optional<real_t> dt)
{
    std::vector<argument_t> arguments{mesh.inverse_spacing()};
    if (dt) arguments.push_back(*dt);
    for (const ndfield_t* output : outputs) arguments.push_back(output->view());
    for (const ndfield_t* input : inputs) arguments.push_back(input->view());
    backend_.launcher.launch(kernels_.at(kernel), mesh.points, arguments);
}

real_t largest_rate(solver_t& solver)
{
    solver.compute_rates();
    real_t largest = 0;
    for (const auto& [value, rate] : solver.evolved()) largest = std::max(largest, largest_magnitude(rate.download()));
    return largest;
}

}  // namespace ogk
