// output.hpp: what a run prints and saves.
#pragma once

#include "data.hpp"
#include "integrator.hpp"
#include "solver.hpp"

namespace ogk {

// Print mean, minimum and maximum of every evolved field. Throws if one is no longer finite.
void check(const solver_t& solver, const progress_t& now);

// Save every declared field to its own file.
void save(const solver_t& solver, const progress_t& now, const data_t& data);

}  // namespace ogk
