#include "grid.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace ogk {

void sum_t::add(real_t x)
{
    const real_t corrected = x - lost_, next = total_ + corrected;
    lost_  = (next - total_) - corrected;
    total_ = next;
}

// ---- the mesh

void require_valid(const mesh_t& mesh)
{
    for (int axis = 0; axis < 3; ++axis)
        if (mesh.points[axis] < 1 || !(mesh.spacing[axis] > 0))
            throw std::invalid_argument("the mesh needs at least 1 cell and a positive spacing on every axis");
}

std::string mesh_t::axes() const
{
    std::string names;
    for (int axis = 0; axis < 3; ++axis)
        if (points[axis] > 1) names += "xyz"[axis];
    return names;
}

// ---- from a .code file

std::array<std::string, 3> take_axes(settings_t& settings, const std::string& name)
{
    const std::vector<std::string> list = to_list(take(settings, name));
    if (list.size() != 3) throw std::runtime_error(name + " needs three values: {x, y, z}");
    return {list[0], list[1], list[2]};
}

template<class Number>
static std::array<Number, 3> take_numbers(settings_t& settings, const std::string& name)
{
    const auto [x, y, z] = take_axes(settings, name);
    return {to_number<Number>(x), to_number<Number>(y), to_number<Number>(z)};
}

static long whole_cells(real_t size, real_t spacing)
{
    const real_t cells = size / spacing, rounding = 8 * cells * std::numeric_limits<real_t>::epsilon();
    if (!std::isfinite(cells) || std::abs(cells - std::round(cells)) > rounding)
        throw std::runtime_error("MESH_SIZE is not a whole number of cells of MESH_SPACING");
    return std::lround(cells);
}

mesh_t read_mesh(settings_t& settings)
{
    const bool has_cells = settings.contains("MESH_CELLS"), has_spacing = settings.contains("MESH_SPACING"),
               has_size = settings.contains("MESH_SIZE");
    if (has_cells + has_spacing + has_size != 2)
        throw std::runtime_error("the .code file needs two of MESH_CELLS, MESH_SPACING and MESH_SIZE");

    index3_t cells{};
    real3_t  spacing{}, size{};
    if (has_cells)   cells   = take_numbers<long>(settings, "MESH_CELLS");
    if (has_spacing) spacing = take_numbers<real_t>(settings, "MESH_SPACING");
    if (has_size)    size    = take_numbers<real_t>(settings, "MESH_SIZE");
    for (int axis = 0; axis < 3; ++axis) {
        if (!has_cells)   cells[axis]   = whole_cells(size[axis], spacing[axis]);
        if (!has_spacing) spacing[axis] = size[axis] / cells[axis];
    }
    return {.points = cells, .spacing = spacing};
}

// ---- memory layout of a field

frame_t layout_t::frame() const
{
    const index3_t strides{stride(0), stride(1), stride(2)};
    const index3_t corner{halo_width(0), halo_width(1), halo_width(2)};
    return frame_t{strides, component_step(), 0}.moved_to(corner);
}

long layout_t::pitch(int axis) const
{
    long distance = order == order_t::together ? components : 1;
    for (int inner = 2; inner > axis; --inner) distance *= padded(inner);
    return distance;
}

}  // namespace ogk
