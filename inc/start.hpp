// start.hpp: the state a run starts from.
//
//   INITFIELD c = noise(0.25, 0.05, 1);            a state from the table below
//   INITFIELD c = SOLVERLOOP_STEP:4000;            continue from a .vti file in DATA_PATH
//   INITFIELD c = ../output/ch/data/c_4000.vti;    continue from a file
#pragma once

#include <functional>
#include <optional>
#include <string>
#include <vector>

#include "code.hpp"
#include "data.hpp"
#include "grid.hpp"
#include "integrator.hpp"
#include "ndfield.hpp"
#include "solver.hpp"

namespace ogk {

// ---- the state of one field

// Sets the field. Returns the step and time of the state if it has them.
using initfield_t = std::function<std::optional<progress_t>(ndfield_t& field, const mesh_t& mesh)>;

// Every point gets means[component] plus uniform noise of the given amplitude.
// One mean stands for all components. If the components must sum to 1, the
// noise of each point sums to zero.
initfield_t from_noise(const std::vector<real_t>& means, real_t amplitude, unsigned long seed);

initfield_t from_file(const std::filesystem::path& path);

// ---- from a .code file

// Makes a state from the arguments in the file.
using initfield_maker_t = std::function<initfield_t(const std::vector<std::string>& arguments)>;

extern options_t<initfield_maker_t> initfield_states;        // noise(mean or {mean, ...}, amplitude, seed)

// Sets the fields that no kernel computes; those without an INITFIELD are
// zero. Returns the step and time the run starts at.
using start_t = std::function<progress_t(solver_t& solver)>;

start_t from_initfields(const settings_t& initfields, const data_t& data);

}  // namespace ogk
