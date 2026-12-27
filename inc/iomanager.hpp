// iomanager.hpp: what a run prints and saves.
#pragma once

#include "data.hpp"
#include "integrator.hpp"
#include "solver.hpp"

namespace ogk {

class iomanager_t
{
public:
    explicit iomanager_t(const data_t& data) : data_(data) {}

    // Print mean, minimum and maximum of every evolved field. Throws if one is no longer finite.
    void check(const solver_t& solver, const progress_t& now) const;

    // Save every declared field to its own file.
    void save(solver_t& solver, const progress_t& now) const;

private:
    const data_t data_;
};

}  // namespace ogk
