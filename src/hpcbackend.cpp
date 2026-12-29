#include "hpcbackend.hpp"

#include <optional>
#include <stdexcept>
#include <string>

#include "grid.hpp"

namespace ogk {

// ---- the five kernels that field operations are built from
//
// They use the names in the prelude (compiler.cpp). step is the memory distance between components.

const std::string field_kernels_source = R"CL(
// y += a * x
__kernel void axpy(__global real_t* restrict y, const long4 y_frame, const real_t a,
                   __global const real_t* restrict x, const long4 x_frame, const int components, const int step)
{
    const long to = offset_of(y_frame, this_point()), from = offset_of(x_frame, this_point());
    for (int l = 0; l < components; ++l) y[to + l*(long)step] += a*x[from + l*(long)step];
}

// y = x + a * z
__kernel void sum(__global real_t* restrict y, const long4 y_frame, __global const real_t* restrict x,
                  const long4 x_frame, const real_t a, __global const real_t* restrict z, const long4 z_frame,
                  const int components, const int step)
{
    const long to = offset_of(y_frame, this_point()), from = offset_of(x_frame, this_point()),
               change = offset_of(z_frame, this_point());
    for (int l = 0; l < components; ++l) y[to + l*(long)step] = x[from + l*(long)step] + a*z[change + l*(long)step];
}

// to = from; both may be parts of the same field
__kernel void copy(__global const real_t* source, const long4 source_frame,
                   __global real_t* target, const long4 target_frame, const int components, const int step)
{
    const long from = offset_of(source_frame, this_point()), to = offset_of(target_frame, this_point());
    for (int l = 0; l < components; ++l) target[to + l*(long)step] = source[from + l*(long)step];
}

// the first component = -itself
__kernel void negate(__global real_t* target, const long4 target_frame)
{
    const long at = offset_of(target_frame, this_point());
    target[at] = -target[at];
}

// every component = value
__kernel void fill(__global real_t* target, const long4 target_frame, const real_t value,
                   const int components, const int step)
{
    const long to = offset_of(target_frame, this_point());
    for (int l = 0; l < components; ++l) target[to + l*(long)step] = value;
}
)CL";

// ---- from a .code file

options_t<device_t> devices{{"gpu", device_t::gpu}, {"cpu", device_t::cpu}, {"any", device_t::any}};

options_t<order_t>  orders{{"together", order_t::together}, {"apart", order_t::apart}};
options_t<math_t>   maths{{"fast", math_t::fast}, {"strict", math_t::strict}};

// auto, or {x, y, z} that divides the mesh.
static std::optional<index3_t> read_workgroup(settings_t& settings, const mesh_t& mesh)
{
    const std::string name = "HPC_WORKGROUP_SIZE";
    if (!settings.contains(name)) return {};
    if (settings.at(name) == "auto") {
        take(settings, name);
        return {};
    }
    const auto [x, y, z] = take_axes(settings, name);
    const index3_t size{to_number<long>(x), to_number<long>(y), to_number<long>(z)};
    for (int axis = 0; axis < 3; ++axis)
        if (size[axis] < 1 || mesh.points[axis] % size[axis] != 0)
            throw std::runtime_error(name + ": " + std::to_string(size[axis]) + " along " + "xyz"[axis] +
                                     " does not divide the " + std::to_string(mesh.points[axis]) + " cells");
    return size;
}

static int read_max_registers(settings_t& settings)
{
    const std::string text = take_or(settings, "HPC_MAX_REGISTERS", "auto");
    if (text == "auto") return 0;
    const int count = to_number<int>(text);
    if (count < 1) throw std::runtime_error("HPC_MAX_REGISTERS is auto, or a number from 1 on");
    return count;
}

backend_t read_backend(settings_t& settings, const mesh_t& mesh)
{
    const order_t order = choose(orders, take_or(settings, "HPC_FIELD_LAYOUT", "together"));
    return backend_t(opencl_device_t(hpc_t{
        .device        = choose(devices, take(settings, "HPC_DEVICE_TYPE")),
        .number        = to_number<int>(take_or(settings, "HPC_DEVICE_NUMBER", "0")),
        .workgroup     = read_workgroup(settings, mesh),
        .math          = choose(maths, take_or(settings, "HPC_MATH", "fast")),
        .max_registers = read_max_registers(settings)}), order);
}

}  // namespace ogk
