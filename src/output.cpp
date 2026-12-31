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

// A field that is stored as integers stops at the ends of its range. For ui16, ui32 and ui64, 0 is one of them, but a
// value like any other.
static void require_inside(const std::string& name, const encoding_t& as, real_t min, real_t max)
{
    if (!as.is_integer()) return;
    if (max < static_cast<real_t>(as.highest()) && (as.lowest() == 0 || min > static_cast<real_t>(as.lowest()))) return;
    throw std::runtime_error(name + " is at an end of the range of " + as.name + "; try a smaller time step, or " +
                             "scale " + name + " so that it stays inside");
}

static real_t print_component(const std::string& name, const ndarray_t& array, int component)
{
    const auto [mean, min, max] = statistics(array, component);
    if (!std::isfinite(mean)) throw std::runtime_error(name + " is not finite; try a smaller time step");
    std::printf("  %s[%d] mean %.6f  min %.4f  max %.4f\n", name.c_str(), component, mean, min, max);
    require_inside(name, encoding_of(array.layout.storage), min, max);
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

// Only what a run needs to continue. Everything else can be computed from it.
void save(const solver_t& solver, const progress_t& now, const data_t& data)
{
    for (const ndfield_t* field : solver.state())
        data.format.save(data.file(field->name, now.step(), data.format.extension), field->name, field->download(),
                         solver.mesh, now);
}

}  // namespace ogk
