// ndfield.hpp: fields in host and device memory, and their arithmetic.
#pragma once

#include <string>
#include <vector>

#include "grid.hpp"
#include "hpcbackend.hpp"

namespace ogk {

// ---- in host memory, always as values

class ndarray_t
{
public:
    const layout_t      layout;
    std::vector<double> values;        // every element, halo included

    explicit ndarray_t(const layout_t& l) : layout(l), values(l.size()), frame_(l.frame()) {}

    double& operator()(const index3_t& point, int component) { return values[index(point, component)]; }
    double  operator()(const index3_t& point, int component) const { return values[index(point, component)]; }

private:
    frame_t frame_;

    size_t index(const index3_t& point, int component) const
    {
        return static_cast<size_t>(frame_.offset(point, component));
    }
};

real_t largest_magnitude(const ndarray_t& array);        // throws if a value is not finite

// ---- in device memory, as layout.storage says. Only upload and download translate.

// For each component the axes along which a reflection changes its sign, such as
// {"x", "y", "z"} for a spatial vector. "-", or an empty list, stands for none.
using flips_t = std::vector<std::string>;

// A new field starts at zero.

class ndfield_t
{
public:
    const std::string name;
    const layout_t    layout;
    const bool        sum_to_one;      // the components add up to 1 at every point
    const flips_t     flips;
    backend_t&        backend;

    ndfield_t(std::string n, const layout_t& l, bool sums_to_one, flips_t f, backend_t& b);
    ndfield_t(ndfield_t&&) = default;        // a copy would use the same buffer

    void      upload(const ndarray_t& from);        // throws if the storage cannot stand for a value
    ndarray_t download() const;

    view_t view() const { return {&buffer_, layout.frame()}; }

    // The field seen with `origin` as its point {0, 0, 0} and `component` as its first one.
    view_t view_from(const index3_t& origin, int component = 0) const
    {
        return {&buffer_, layout.frame().moved_to(origin, component)};
    }

    void make_room_for(const ndfield_t& other);        // so that they can exchange buffers; loses the values

    friend void swap_values(ndfield_t& a, ndfield_t& b);

private:
    size_t   bytes_;
    buffer_t buffer_;
};

ndfield_t zeros_like(const ndfield_t& field);

// ---- arithmetic, run on the device
//
//   value += dt * rate;
//
// Only a value can have another storage than real_t, not a rate. If the components of a value sum to 1 and are stored
// as integers, these keep their sum exactly.

struct scaled_field_t
{
    real_t           factor;
    const ndfield_t& field;
};

inline scaled_field_t operator*(real_t factor, const ndfield_t& field) { return {factor, field}; }

ndfield_t& operator+=(ndfield_t& y, const scaled_field_t& x);

void set_to_sum(ndfield_t& y, const ndfield_t& x, const scaled_field_t& change);        // y = x + change; y is not x
void swap_values(ndfield_t& a, ndfield_t& b);        // two fields with the same room exchange their buffers

void fill(ndfield_t& field, real_t value);
void copy(const ndfield_t& from, ndfield_t& to);

// Copy a block of `range` points between two places, in one field or in two of
// the same component count.
void copy(const ndfield_t& from, const index3_t& from_point, ndfield_t& to, const index3_t& to_point,
          const index3_t& range);

// Change the sign of one component in a block of `range` points.
void negate(ndfield_t& field, int component, const index3_t& point, const index3_t& range);

}  // namespace ogk
