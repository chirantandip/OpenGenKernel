#include "integrator.hpp"

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <utility>

#include "ndfield.hpp"

namespace ogk {

// ---- explicit Euler

advance_t euler(solver_t& solver)
{
    return [&solver](real_t dt) {
        solver.compute_rates();
        for (const auto& [value, rate] : solver.evolved()) value += dt * rate;
    };
}

// ---- explicit Runge-Kutta
//
// The rates are summed first and y is updated once per step, because in float
// every update of y rounds.

class runge_kutta_t
{
public:
    runge_kutta_t(const scheme_t& scheme, solver_t& solver) : scheme_(scheme), solver_(solver)
    {
        for (const auto& [value, rate] : solver.evolved())
            fields_.push_back({value, rate, zeros_like(value), zeros_like(rate)});
    }

    void advance(real_t dt)
    {
        for (field_t& f : fields_) {
            copy(f.value, f.start);
            fill(f.mean_rate, 0);
        }
        for (size_t i = 0; i < scheme_.weights.size(); ++i) {
            solver_.compute_rates();
            for (field_t& f : fields_) f.mean_rate += scheme_.weights[i] * f.rate;
            if (i < scheme_.advances.size())
                for (field_t& f : fields_) from_start(f, dt * scheme_.advances[i] * f.rate);
        }
        for (field_t& f : fields_) from_start(f, dt * f.mean_rate);
    }

private:
    struct field_t
    {
        ndfield_t &value, &rate;
        ndfield_t  start;            // the value before the step
        ndfield_t  mean_rate;        // the weighted sum of the rates
    };

    const scheme_t       scheme_;
    solver_t&            solver_;
    std::vector<field_t> fields_;

    static void from_start(field_t& f, const scaled_field_t& change)
    {
        copy(f.start, f.value);
        f.value += change;
    }
};

integrator_t runge_kutta(const scheme_t& scheme)
{
    return [scheme](solver_t& solver) {
        const auto method = std::make_shared<runge_kutta_t>(scheme, solver);
        return [method](real_t dt) { method->advance(dt); };
    };
}

const integrator_t rk2 = runge_kutta({.weights = {0.0, 1.0}, .advances = {0.5}});
const integrator_t rk4 = runge_kutta({.weights = {1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6}, .advances = {0.5, 0.5, 1.0}});

// ---- where a run is

void progress_t::advance(real_t dt)
{
    ++step_;
    time_.add(dt);
}

// ---- when to stop

stop_t after_steps(long steps)
{
    return [=](solver_t&, const progress_t& now) { return now.step() >= steps; };
}

stop_t when_steady(real_t rate, long check_every)
{
    return [=](solver_t& solver, const progress_t& now) {
        return now.is_due(check_every) && largest_rate(solver) < rate;
    };
}

stop_t any_of(std::vector<stop_t> conditions)
{
    return [conditions = std::move(conditions)](solver_t& solver, const progress_t& now) {
        return std::any_of(conditions.begin(), conditions.end(), [&](const stop_t& stop) { return stop(solver, now); });
    };
}

// ---- the SOLVERLOOP_ settings of a .code file

options_t<integrator_t> integrators{{"euler", euler}, {"rk2", rk2}, {"rk4", rk4}};

// After NSTEPS steps, or at an earlier check where no rate is above STEADY.
static stop_t read_stop(settings_t& settings, long ncheck)
{
    const stop_t at_end = after_steps(to_number<long>(take(settings, "SOLVERLOOP_NSTEPS")));
    if (!settings.contains("SOLVERLOOP_STEADY")) return at_end;
    if (ncheck == 0) throw std::runtime_error("SOLVERLOOP_STEADY needs SOLVERLOOP_NCHECK");
    return any_of({at_end, when_steady(to_number<real_t>(take(settings, "SOLVERLOOP_STEADY")), ncheck)});
}

solverloop_t read_solverloop(settings_t& settings)
{
    const long nsave  = to_number<long>(take_or(settings, "SOLVERLOOP_NSAVE", "0"));
    const long ncheck = to_number<long>(take_or(settings, "SOLVERLOOP_NCHECK", "0"));
    return {.integrator = choose(integrators, take(settings, "SOLVERLOOP_INTEGRATOR")),
            .dt         = to_number<real_t>(take(settings, "SOLVERLOOP_DT")),
            .stop       = read_stop(settings, ncheck),
            .nsave      = nsave,
            .ncheck     = ncheck};
}

}  // namespace ogk
