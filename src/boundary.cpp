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
    if (layout.points[axis] >= layout.halo) return;
    throw std::invalid_argument("the kernels read " + std::to_string(layout.halo) + " cells away, but the mesh has only " +
                                std::to_string(layout.points[axis]) + " along " + "xyz"[axis]);
}

// The first point of the layer at `position` across an axis, and the size of `count` layers. They
// include the halo along the other axes.
static index3_t layer_start(const layout_t& layout, int axis, long position)
{
    index3_t start{-layout.halo_width(0), -layout.halo_width(1), -layout.halo_width(2)};
    start[axis] = position;
    return start;
}

static index3_t layers_size(const layout_t& layout, int axis, long count)
{
    index3_t size{layout.padded(0), layout.padded(1), layout.padded(2)};
    size[axis] = count;
    return size;
}

void copy_layers(ndfield_t& field, int axis, long from, long to, long count)
{
    const layout_t& layout = field.layout;
    copy(field, layer_start(layout, axis, from), field, layer_start(layout, axis, to), layers_size(layout, axis, count));
}

void negate_layers(ndfield_t& field, int component, int axis, long from, long count)
{
    negate(field, component, layer_start(field.layout, axis, from), layers_size(field.layout, axis, count));
}

// ---- periodic: what leaves at one end enters at the other

void periodic(ndfield_t& field, int axis)
{
    require_as_many_points_as_halo(field.layout, axis);
    const long points = field.layout.points[axis], halo = field.layout.halo;
    copy_layers(field, axis, points - halo, -halo, halo);
    copy_layers(field, axis, 0, points, halo);
}

// ---- reflection: mirrors half a spacing outside the last points
//
// The halo is what a mirror shows. A scalar looks the same, so its gradient across
// the mirror is zero; the component of a vector across the mirror changes its sign.

void reflection(ndfield_t& field, int axis)
{
    require_as_many_points_as_halo(field.layout, axis);
    const long points = field.layout.points[axis], halo = field.layout.halo;
    for (long layer = 0; layer < halo; ++layer) {
        copy_layers(field, axis, layer, -1 - layer, 1);
        copy_layers(field, axis, points - 1 - layer, points + layer, 1);
    }
    for (size_t component = 0; component < field.flips.size(); ++component) {
        if (field.flips[component].find("xyz"[axis]) == std::string::npos) continue;
        negate_layers(field, component, axis, -halo, halo);
        negate_layers(field, component, axis, points, halo);
    }
}

// ---- from a .code file

options_t<boundary_t> boundary_conditions{{"periodic", periodic}, {"reflection", reflection}};

boundaries_t read_boundaries(settings_t& settings)
{
    const auto [x, y, z] = take_axes(settings, "MESH_BOUNDARIES");
    return {.x = choose(boundary_conditions, x),
            .y = choose(boundary_conditions, y),
            .z = choose(boundary_conditions, z)};
}

}  // namespace ogk
