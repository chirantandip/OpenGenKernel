#include "boundary.hpp"

#include <stdexcept>

namespace ogk {

// Each axis also covers the halo of the axes before it, so that edges and
// corners are filled too.
void fill_halo(ndfield_t& field, const boundaries_t& boundaries)
{
    const boundary_t* const by_axis[] = {&boundaries.x, &boundaries.y, &boundaries.z};
    for (int axis = 0; axis < 3; ++axis)
        if (field.layout.halo_width(axis) > 0) (*by_axis[axis])(field, axis);
}

// ---- for writing conditions

void require_as_many_points_as_halo(const layout_t& layout, int axis)
{
    if (layout.points[axis] < layout.halo) throw std::invalid_argument("an axis has fewer points than the halo");
}

void copy_layers(ndfield_t& field, int axis, long from, long to, long count)
{
    const layout_t& layout = field.layout;
    index3_t range{layout.padded(0), layout.padded(1), layout.padded(2)};
    index3_t source{-layout.halo_width(0), -layout.halo_width(1), -layout.halo_width(2)};
    index3_t target = source;
    range[axis]  = count;
    source[axis] = from;
    target[axis] = to;
    copy(field, source, field, target, range);
}

// ---- periodic: what leaves at one end enters at the other

void periodic(ndfield_t& field, int axis)
{
    require_as_many_points_as_halo(field.layout, axis);
    const long points = field.layout.points[axis], halo = field.layout.halo;
    copy_layers(field, axis, points - halo, -halo, halo);
    copy_layers(field, axis, 0, points, halo);
}

// ---- no flux: walls half a spacing outside the last points
//
// The field is mirrored in the wall, so its gradient across the wall is zero.

void no_flux(ndfield_t& field, int axis)
{
    require_as_many_points_as_halo(field.layout, axis);
    const long points = field.layout.points[axis];
    for (long layer = 0; layer < field.layout.halo; ++layer) {
        copy_layers(field, axis, layer, -1 - layer, 1);
        copy_layers(field, axis, points - 1 - layer, points + layer, 1);
    }
}

// ---- from a .code file

options_t<boundary_t> boundary_conditions{{"periodic", periodic}, {"no_flux", no_flux}};

boundaries_t read_boundaries(settings_t& settings)
{
    const auto [x, y, z] = take_axes(settings, "MESH_BOUNDARIES");
    return {.x = choose(boundary_conditions, x),
            .y = choose(boundary_conditions, y),
            .z = choose(boundary_conditions, z)};
}

}  // namespace ogk
