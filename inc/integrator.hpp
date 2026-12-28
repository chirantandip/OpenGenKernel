// integrator.hpp: advancing a solver in time, and when to stop.
//
//   SOLVERLOOP_INTEGRATOR = rk4;
//   SOLVERLOOP_NSTEPS     = 20000;
#pragma once

#include <functional>
#include <vector>

#include "code.hpp"
#include "grid.hpp"
#include "solver.hpp"

namespace ogk {

// Advances every evolved field of one solver by dt.
using advance_t = std::function<void(real_t dt)>;

// Makes it for a solver, with the work fields it needs.
using integrator_t = std::function<advance_t(solver_t& solver)>;

advance_t euler(solver_t& solver);

// ---- explicit Runge-Kutta
//
//   k[0] = rate(y)
//   k[i] = rate(y + dt * advances[i-1] * k[i-1])
//   y   += dt * (weights[0] * k[0] + weights[1] * k[1] + ...)

struct scheme_t
{
    std::vector<real_t> weights;
    std::vector<real_t> advances;
};

integrator_t runge_kutta(const scheme_t& scheme);

extern const integrator_t rk2;        // second order, midpoint
extern const integrator_t rk4;        // the classic fourth order

// ---- where a run is

class progress_t
{
public:
    explicit progress_t(long step = 0, real_t time = 0) : step_(step), time_(time) {}

    long   step() const { return step_; }
    real_t time() const { return time_.total(); }

    void advance(real_t dt);

    // True every `every` steps, never if it is 0.
    bool is_due(long every) const { return every > 0 && step_ % every == 0; }

private:
    long  step_;
    sum_t time_;
};

// ---- when to stop

using stop_t = std::function<bool(solver_t& solver, const progress_t& now)>;

stop_t after_steps(long steps);

// When no evolved field changes faster than `rate`. Looks only every
// `check_every` steps, because it reads the rates back from the device.
stop_t when_steady(real_t rate, long check_every);

stop_t any_of(std::vector<stop_t> conditions);

// ---- the SOLVERLOOP_ settings of a .code file

extern options_t<integrator_t> integrators;        // euler, rk2, rk4

struct solverloop_t
{
    integrator_t integrator;
    real_t       dt;
    stop_t       stop;
    long         nsave;         // steps between saves,
    long         ncheck;        // and between checks; 0: only at the end
};

solverloop_t read_solverloop(settings_t& settings);

}  // namespace ogk
