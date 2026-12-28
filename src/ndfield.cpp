#include "ndfield.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace ogk {

// ---- in host memory

real_t largest_magnitude(const ndarray_t& array)
{
    real_t largest = 0;
    for_each_point(array.layout.points, [&](const index3_t& point) {
        for (int l = 0; l < array.layout.components; ++l) {
            const real_t x = array(point, l);
            if (!std::isfinite(x)) throw std::runtime_error("a field is not finite; try a smaller time step");
            largest = std::max(largest, std::abs(x));
        }
    });
    return largest;
}

// ---- in device memory

ndfield_t::ndfield_t(std::string n, const layout_t& l, bool sums_to_one, flips_t f, backend_t& b)
:   name(std::move(n)),
    layout(l),
    sum_to_one(sums_to_one),
    flips(std::move(f)),
    backend(b),
    buffer_(b.memory->allocate(l.size()))
{
    upload(ndarray_t(layout));
}

ndarray_t ndfield_t::download() const
{
    ndarray_t to(layout);
    backend.memory->download(*buffer_, to.values);
    return to;
}

ndfield_t zeros_like(const ndfield_t& field)
{
    return ndfield_t(field.name, field.layout, field.sum_to_one, field.flips, field.backend);
}

// ---- arithmetic

ndfield_t& operator+=(ndfield_t& y, const scaled_field_t& x)
{
    y.backend.launcher->launch(*y.backend.field_kernels.at("axpy"), y.layout.points,
                              {y.view(), x.factor, x.field.view(), y.layout.components});
    return y;
}

void copy(const ndfield_t& from, const index3_t& from_point, ndfield_t& to, const index3_t& to_point,
          const index3_t& range)
{
    to.backend.launcher->launch(*to.backend.field_kernels.at("copy"), range,
                               {from.view_from(from_point), to.view_from(to_point), to.layout.components});
}

void copy(const ndfield_t& from, ndfield_t& to) { copy(from, {0, 0, 0}, to, {0, 0, 0}, to.layout.points); }

void negate(ndfield_t& field, int component, const index3_t& point, const index3_t& range)
{
    field.backend.launcher->launch(*field.backend.field_kernels.at("negate"), range,
                                   {field.view_from(point, component)});
}

void fill(ndfield_t& field, real_t value)
{
    field.backend.launcher->launch(*field.backend.field_kernels.at("fill"), field.layout.points,
                                   {field.view(), value, field.layout.components});
}

}  // namespace ogk
