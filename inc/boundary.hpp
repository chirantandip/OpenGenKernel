// boundary.hpp: boundary conditions, chosen for each axis.
//
//   MESH_BOUNDARIES = {periodic, reflection, periodic};
#pragma once

#include <array>
#include <functional>

#include "code.hpp"
#include "grid.hpp"
#include "ndfield.hpp"

namespace ogk {

// Sets the halo at both ends of one axis from the interior points. Only called
// for axes that have a halo.
using boundary_t = std::function<void(ndfield_t& field, int axis)>;

using boundaries_t = std::array<boundary_t, 3>;        // x, y, z

void fill_halo(ndfield_t& field, const boundaries_t& boundaries);

// ---- the conditions

void periodic(ndfield_t& field, int axis);          // what leaves at one end enters at the other
void reflection(ndfield_t& field, int axis);        // mirrors half a spacing outside the last points

// ---- for writing others

void require_as_many_points_as_halo(const layout_t& layout, int axis);

// Copy `count` layers across an axis, starting at position `from`, to position `to`.
void copy_layers(ndfield_t& field, int axis, long from, long to, long count);

// Change the sign of one component in `count` layers across an axis, starting at position `from`.
void negate_layers(ndfield_t& field, int component, int axis, long from, long count);

// ---- from a .code file

extern options_t<boundary_t> boundary_conditions;        // periodic, reflection

boundaries_t read_boundaries(settings_t& settings);

}  // namespace ogk
