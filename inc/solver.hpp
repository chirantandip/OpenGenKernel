// solver.hpp: solver_t, the fields of a set of equations and their rates of
// change. Advancing them in time is an integrator's job.
//
// Two kinds of solver are built on it: generic_solver_t, for any kernel.cl, and
// the class in the main.hpp of a cache folder, for one set of equations.
#pragma once

#include <optional>
#include <string>
#include <vector>

#include "boundary.hpp"
#include "grid.hpp"
#include "hpcbackend.hpp"
#include "ndfield.hpp"

namespace ogk {

// A field and the right-hand side of its DDT equation.
struct evolved_t
{
    ndfield_t& value;
    ndfield_t& rate;
};

class solver_t
{
public:
    const mesh_t mesh;

    virtual ~solver_t() = default;
    solver_t(const solver_t&) = delete;

    // Compute every stored field and every rate from the current values.
    virtual void compute_rates() = 0;

    // Make a step of explicit Euler in the same pass over the grid, if the solver has kernels for it.
    // Returns false if not, without a change. Afterwards the rates have no meaning.
    virtual bool make_step(real_t) { return false; }

    const std::vector<evolved_t>& evolved() const { return evolved_; }
    std::vector<const ndfield_t*> state() const;        // what a run needs to continue: no rates, no computed fields

    // The field an initial state can be given to: one that no kernel computes.
    ndfield_t& input(const std::string& name) const;

protected:
    // halo: points that the kernels read beyond their own.
    solver_t(kernels_t kernels, long halo, const mesh_t& mesh, backend_t& backend, const boundaries_t& boundaries);

    // ---- for the constructor: create the fields and say what they are

    ndfield_t make_field(const std::string& name, int components, bool sum_to_one = false, const flips_t& flips = {},
                         storage_t storage = storage_t::real);

    void evolves(ndfield_t& value, ndfield_t& rate)
    {
        rate.make_room_for(value);
        evolved_.push_back({value, rate});
    }
    void stores(ndfield_t& field) { stored_.push_back(&field); }        // computed by a kernel
    void given(ndfield_t& field) { given_.push_back(&field); }          // never changes

    // ---- for compute_rates

    void fill_halo(ndfield_t& field) { ogk::fill_halo(field, boundaries_); }        // before a kernel reads neighbours
    bool has_kernel(const std::string& kernel) const { return kernels_.contains(kernel); }
    void launch(const std::string& kernel, const std::vector<ndfield_t*>& outputs,
                const std::vector<const ndfield_t*>& inputs, std::optional<real_t> dt = {});

private:
    const kernels_t         kernels_;
    const long              halo_;
    backend_t&              backend_;
    const boundaries_t      boundaries_;
    std::vector<evolved_t>  evolved_;
    std::vector<ndfield_t*> stored_;
    std::vector<ndfield_t*> given_;
};

// The largest rate of any evolved field, computed from the current values.
real_t largest_rate(solver_t& solver);

}  // namespace ogk
