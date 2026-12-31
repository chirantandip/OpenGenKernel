// grid.hpp: the number type, grid indices, the mesh, and how fields lie in memory.
#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <type_traits>

#include "code.hpp"
#include "storage.hpp"

namespace ogk {

// ---- the number type
//
// real_t is the one floating-point type of the project: host code, device memory
// and kernels all use it. It is float, or double with the CMake preset double.
// Only fields in host memory are always double, which also holds every 32-bit
// integer. On the device, a field can be stored in other types (storage.hpp).
// Programs get the same REAL as the library when they link with its CMake target.

#ifndef REAL
#define REAL float
#endif

using real_t  = REAL;
using real3_t = std::array<real_t, 3>;

inline constexpr bool real_is_float = std::is_same_v<real_t, float>;
static_assert(real_is_float || std::is_same_v<real_t, double>, "REAL must be float or double");

// Compensated summation, so that adding many float values stays accurate.
class sum_t
{
public:
    explicit sum_t(real_t start = 0) : total_(start) {}

    void   add(real_t x);
    real_t total() const { return total_; }

private:
    real_t total_;
    real_t lost_ = 0;
};

// ---- grid indices

using index3_t = std::array<long, 3>;      // x, y, z

inline long product(const index3_t& n) { return n[0] * n[1] * n[2]; }

// visit({i, j, k}) for every point of a points[0] x points[1] x points[2] grid.
template<class Visit>
void for_each_point(const index3_t& points, Visit&& visit)
{
    for (long i = 0; i < points[0]; ++i)
        for (long j = 0; j < points[1]; ++j)
            for (long k = 0; k < points[2]; ++k) visit(index3_t{i, j, k});
}

// ---- the mesh
//
// Uniform spacing. An axis with one point is switched off, so the mesh alone
// decides whether a solver is 1D, 2D or 3D.

struct mesh_t
{
    index3_t points;
    real3_t  spacing;

    real3_t inverse_spacing() const { return {1 / spacing[0], 1 / spacing[1], 1 / spacing[2]}; }

    std::string axes() const;        // the ones that are not switched off, such as "xy"
};

void require_valid(const mesh_t& mesh);

// ---- from a .code file
//
// MESH_CELLS, MESH_SPACING and MESH_SIZE = cells * spacing: any two of them.

std::array<std::string, 3> take_axes(settings_t& settings, const std::string& name);        // name = {x, y, z};
mesh_t                     read_mesh(settings_t& settings);

// ---- memory layout of a field; no other code knows it
//
// The order is (x, y, z, component) with the components of a point together, or
// (component, x, y, z) with every component apart, surrounded by a halo. Point
// {0, 0, 0} is the first interior point; halo points have indices below 0 or
// from points[axis] up.

enum class order_t { together, apart };

// Where the points of a field are: offset = origin + point . stride + component * step.
struct frame_t
{
    index3_t stride;
    long     step;        // memory distance between the components of a point
    long     origin;

    long offset(const index3_t& p, int component = 0) const
    {
        return origin + p[0] * stride[0] + p[1] * stride[1] + p[2] * stride[2] + component * step;
    }

    // The same field, with `p` as its new point {0, 0, 0} and `component` as its first one.
    frame_t moved_to(const index3_t& p, int component = 0) const { return {stride, step, offset(p, component)}; }
};

struct layout_t
{
    index3_t  points;
    int       components;
    long      halo;
    order_t   order   = order_t::together;
    storage_t storage = storage_t::real;

    // An axis with one point has no halo and stride 0: its neighbours are the
    // point itself.
    bool is_active(int axis) const { return points[axis] > 1; }
    long halo_width(int axis) const { return is_active(axis) ? halo : 0; }
    long padded(int axis) const { return points[axis] + 2 * halo_width(axis); }
    long stride(int axis) const { return is_active(axis) ? pitch(axis) : 0; }

    size_t size() const { return static_cast<size_t>(components * padded_points()); }

    long padded_points() const { return padded(0) * padded(1) * padded(2); }
    long component_step() const { return order == order_t::apart ? padded_points() : 1; }

    frame_t frame() const;
    long    pitch(int axis) const;        // memory distance between neighbours along an axis
};

}  // namespace ogk
