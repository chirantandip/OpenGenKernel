#include "output.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>

namespace ogk {

// ---- mean, minimum and maximum of a component

struct statistics_t
{
    real_t mean, min, max;
};

static statistics_t statistics(const ndarray_t& array, int component)
{
    sum_t sum;
    real_t min = std::numeric_limits<real_t>::max(), max = std::numeric_limits<real_t>::lowest();
    for_each_point(array.layout.points, [&](const index3_t& point) {
        const real_t x = array(point, component);
        sum.add(x);
        min = std::min(min, x);
        max = std::max(max, x);
    });
    return {sum.total() / product(array.layout.points), min, max};
}

static real_t print_component(const std::string& name, const ndarray_t& array, int component)
{
    const auto [mean, min, max] = statistics(array, component);
    if (!std::isfinite(mean)) throw std::runtime_error(name + " is not finite; try a smaller time step");
    std::printf("  %s[%d] mean %.6f  min %.4f  max %.4f\n", name.c_str(), component, mean, min, max);
    return mean;
}

static void print_field(const ndfield_t& field)
{
    const ndarray_t array = field.download();
    real_t sum_of_means = 0;
    for (int l = 0; l < array.layout.components; ++l) sum_of_means += print_component(field.name, array, l);
    if (field.sum_to_one) std::printf("  sum of means %.6f\n", sum_of_means);
}

// ---- all output of one run

void check(const solver_t& solver, const progress_t& now)
{
    std::printf("step %ld  time %g\n", now.step(), now.time());
    for (const auto& [value, rate] : solver.evolved()) print_field(value);
}

// Stored fields such as mu are computed first, because they still belong to
// the previous step.
void save(solver_t& solver, const progress_t& now, const data_t& data)
{
    solver.compute_rates();
    for (const ndfield_t* field : solver.declared())
        data.format.save(data.file(field->name, now.step(), data.format.extension), field->name, field->download(),
                         solver.mesh, now);
}

}  // namespace ogk
