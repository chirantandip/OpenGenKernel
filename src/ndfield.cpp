#include "ndfield.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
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
    bytes_(l.size() * std::max(sizeof(real_t), encoding_of(l.storage).bytes)),
    buffer_(b.memory.allocate(bytes_))
{
    upload(ndarray_t(layout));
}

// The numbers that stand for the values on the device.
template<class Number>
static std::vector<Number> encoded(const ndfield_t& field, const std::vector<double>& values)
{
    const encoding_t& as = encoding_of(field.layout.storage);
    std::vector<Number> numbers;
    numbers.reserve(values.size());
    for (double x : values) {
        const double q = as.is_integer() ? std::nearbyint((x - as.middle) / as.unit) : x;
        if (as.is_integer() && !(q >= -as.count() && q < as.count())) {
            std::ostringstream message;
            message << field.name << " is " << x << " at a point, but " << as.name << " goes from " << as.lowest()
                    << " to " << as.highest();
            throw std::invalid_argument(message.str());
        }
        numbers.push_back(static_cast<Number>(q));
    }
    return numbers;
}

void ndfield_t::upload(const ndarray_t& from)
{
    with_number_of<real_t>(layout.storage, [&]<class Number>(Number) {
        backend.memory.upload(encoded<Number>(*this, from.values), buffer_);
    });
}

ndarray_t ndfield_t::download() const
{
    const encoding_t& as = encoding_of(layout.storage);
    ndarray_t to(layout);
    with_number_of<real_t>(layout.storage, [&]<class Number>(Number) {
        std::vector<Number> numbers(layout.size());
        backend.memory.download(buffer_, numbers);
        std::transform(numbers.begin(), numbers.end(), to.values.begin(), [&](Number q) {
            return as.is_integer() ? as.middle + as.unit * static_cast<double>(q) : static_cast<double>(q);
        });
    });
    return to;
}

void ndfield_t::make_room_for(const ndfield_t& other)
{
    if (bytes_ >= other.bytes_) return;
    bytes_ = other.bytes_;
    buffer_ = backend.memory.allocate(bytes_);
    upload(ndarray_t(layout));
}

ndfield_t zeros_like(const ndfield_t& field)
{
    return ndfield_t(field.name, field.layout, field.sum_to_one, field.flips, field.backend);
}

// ---- arithmetic

// Run one of the kernels in hpcbackend.cpp.
static void launch(backend_t& backend, const std::string& kernel, const index3_t& range,
                   const std::vector<argument_t>& arguments)
{
    backend.launcher.launch(backend.field_kernels.at(kernel), range, arguments);
}

static int component_step(const ndfield_t& field) { return static_cast<int>(field.layout.component_step()); }

static std::string kernel_for(const ndfield_t& field, const std::string& operation)
{
    return operation + "_" + encoding_of(field.layout.storage).name;
}

ndfield_t& operator+=(ndfield_t& y, const scaled_field_t& x)
{
    launch(y.backend, kernel_for(y, "axpy"), y.layout.points,
           {y.view(), x.factor, x.field.view(), y.layout.components, component_step(y), int(y.sum_to_one)});
    return y;
}

void set_to_sum(ndfield_t& y, const ndfield_t& x, const scaled_field_t& change)
{
    launch(y.backend, kernel_for(y, "sum"), y.layout.points,
           {y.view(), x.view(), change.factor, change.field.view(), y.layout.components, component_step(y),
            int(y.sum_to_one)});
}

void swap_values(ndfield_t& a, ndfield_t& b) { std::swap(a.buffer_, b.buffer_); }

void copy(const ndfield_t& from, const index3_t& from_point, ndfield_t& to, const index3_t& to_point,
          const index3_t& range)
{
    launch(to.backend, kernel_for(to, "copy"), range,
           {from.view_from(from_point), to.view_from(to_point), to.layout.components, component_step(to)});
}

void copy(const ndfield_t& from, ndfield_t& to) { copy(from, {0, 0, 0}, to, {0, 0, 0}, to.layout.points); }

void negate(ndfield_t& field, int component, const index3_t& point, const index3_t& range)
{
    launch(field.backend, kernel_for(field, "negate"), range, {field.view_from(point, component)});
}

void fill(ndfield_t& field, real_t value)
{
    launch(field.backend, "fill", field.layout.points,
           {field.view(), value, field.layout.components, component_step(field)});
}

}  // namespace ogk
