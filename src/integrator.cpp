#include "integrator.hpp"

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <utility>

#include "ndfield.hpp"

namespace ogk {

// ---- explicit Euler

void euler(solver_t& solver, real_t dt)
{
    solver.compute_rates();
    for (const auto& [value, rate] : solver.evolved()) value += dt * rate;
}

// ---- explicit Runge-Kutta
//
// The rates are summed first and y is updated once per step, because in float
// every update of y rounds.

class runge_kutta_t
{
public:
    explicit runge_kutta_t(scheme_t scheme) : scheme_(std::move(scheme)) {}

    void operator()(solver_t& solver, real_t dt)
    {
        begin(solver);
        for (size_t i = 0; i < scheme_.weights.size(); ++i) {
            solver.compute_rates();
            add_to_mean_rates(solver, scheme_.weights[i]);
            if (i < scheme_.advances.size()) advance_by_rates(solver, dt * scheme_.advances[i]);
        }
        advance_by_mean_rates(solver, dt);
    }

private:
    // Per evolved field: its value before the step, and the weighted sum of its rates.
    struct work_t
    {
        ndfield_t start;
        ndfield_t mean_rate;
    };

    scheme_t                             scheme_;
    std::shared_ptr<std::vector<work_t>> work_;
    long                                 made_for_ = 0;        // id of the solver `work_` belongs to

    void begin(solver_t& solver)
    {
        if (made_for_ != solver.id) allocate(solver);
        for (size_t f = 0; f < work_->size(); ++f) {
            copy(solver.evolved()[f].value, (*work_)[f].start);
            fill((*work_)[f].mean_rate, 0);
        }
    }

    void allocate(solver_t& solver)
    {
        work_ = std::make_shared<std::vector<work_t>>();
        for (const auto& [value, rate] : solver.evolved()) work_->push_back({zeros_like(value), zeros_like(rate)});
        made_for_ = solver.id;
    }

    void add_to_mean_rates(solver_t& solver, real_t weight)
    {
        for (size_t f = 0; f < work_->size(); ++f) (*work_)[f].mean_rate += weight * solver.evolved()[f].rate;
    }

    void advance_by_rates(solver_t& solver, real_t dt)
    {
        for (size_t f = 0; f < work_->size(); ++f) advance_from_start(solver, f, dt * solver.evolved()[f].rate);
    }

    void advance_by_mean_rates(solver_t& solver, real_t dt)
    {
        for (size_t f = 0; f < work_->size(); ++f) advance_from_start(solver, f, dt * (*work_)[f].mean_rate);
    }

    void advance_from_start(solver_t& solver, size_t f, const scaled_field_t& change)
    {
        ndfield_t& value = solver.evolved()[f].value;
        copy((*work_)[f].start, value);
        value += change;
    }
};

integrator_t runge_kutta(const scheme_t& scheme) { return runge_kutta_t(scheme); }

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
