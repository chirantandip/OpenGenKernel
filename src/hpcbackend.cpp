#include "hpcbackend.hpp"

#include <optional>
#include <stdexcept>
#include <string>

#include "grid.hpp"

namespace ogk {

// ---- the five kernels that field operations are built from
//
// They use the names in the prelude (compiler.cpp). step is the memory distance between components.

// These exist once for each way to store a field, as axpy_real, axpy_i32 and axpy_ui32. A copy as real_t would not be
// safe for an integer, because the device may change very small numbers to 0.
static const std::string kernels_for_each_storage = R"CL(
// y += a * x
__kernel void KERNEL(axpy)(__global STORED* restrict y, const long4 y_frame, const real_t a,
                           __global const real_t* restrict x, const long4 x_frame,
                           const int components, const int step, const int zero_sum)
{
    const long to = offset_of(y_frame, this_point()), from = offset_of(x_frame, this_point());
    UNITS others = 0;
    for (int l = 0; l < components; ++l) {
        const UNITS change = CHANGE(a*x[from + l*(long)step]);
        y[to + l*(long)step] = PLUS(y[to + l*(long)step], change);
        others += change;
    }
}

// y = x + a * z
__kernel void KERNEL(sum)(__global STORED* restrict y, const long4 y_frame, __global const STORED* restrict x,
                          const long4 x_frame, const real_t a, __global const real_t* restrict z, const long4 z_frame,
                          const int components, const int step, const int zero_sum)
{
    const long to = offset_of(y_frame, this_point()), from = offset_of(x_frame, this_point()),
               rate = offset_of(z_frame, this_point());
    UNITS others = 0;
    for (int l = 0; l < components; ++l) {
        const UNITS change = CHANGE(a*z[rate + l*(long)step]);
        y[to + l*(long)step] = PLUS(x[from + l*(long)step], change);
        others += change;
    }
}

// to = from; both may be parts of the same field
__kernel void KERNEL(copy)(__global const STORED* source, const long4 source_frame,
                           __global STORED* target, const long4 target_frame, const int components, const int step)
{
    const long from = offset_of(source_frame, this_point()), to = offset_of(target_frame, this_point());
    for (int l = 0; l < components; ++l) target[to + l*(long)step] = source[from + l*(long)step];
}

// the first component = -itself
__kernel void KERNEL(negate)(__global STORED* target, const long4 target_frame)
{
    const long at = offset_of(target_frame, this_point());
    target[at] = NEGATIVE(target[at]);
}
)CL";

static const std::string kernels_for_real = R"CL(
// every component = value
__kernel void fill(__global real_t* target, const long4 target_frame, const real_t value,
                   const int components, const int step)
{
    const long to = offset_of(target_frame, this_point());
    for (int l = 0; l < components; ++l) target[to + l*(long)step] = value;
}
)CL";

struct words_t
{
    std::string stored, units;                   // types: of a value, and of a change of it
    std::string change, plus = {}, negative = "(-(x))";        // plus: that of the prelude if it is empty
};

static std::string kernels_for(const std::string& storage, const words_t& words)
{
    return "\n#define KERNEL(name)     name##_" + storage + "\n#define STORED           " + words.stored +
           "\n#define UNITS            " + words.units + "\n#define CHANGE(x)        " + words.change +
           "\n#define PLUS(x, change)  " + (words.plus.empty() ? "plus_" + storage + "(x, change)" : words.plus) +
           "\n#define NEGATIVE(x)      " + words.negative + "\n" + kernels_for_each_storage +
           "#undef KERNEL\n#undef STORED\n#undef UNITS\n#undef CHANGE\n#undef PLUS\n#undef NEGATIVE\n";
}

// With zero_sum, the changes of the components add up to 0: the last one takes what rounding would add.
static std::string kernels_for_integers(const std::string& storage, const std::string& type)
{
    const std::string change = "(zero_sum && l == components - 1 ? (" + type + ")-others : units_" + storage + "(x))";
    return kernels_for(storage, {.stored = type, .units = type, .change = change});
}

const std::string field_kernels_source =
    kernels_for("real", {.stored = "real_t", .units = "real_t", .change = "(x)", .plus = "((x) + (change))"}) +
    kernels_for_integers("i16", "short") + kernels_for_integers("ui16", "short") + kernels_for_integers("i32", "int") +
    kernels_for_integers("ui32", "int") + kernels_for_integers("i64", "long") + kernels_for_integers("ui64", "long") +
    kernels_for("f16", {.stored = "short", .units = "float", .change = "units_f16(x)",
                        .negative = "((x) ^ SHRT_MIN)"}) +
    kernels_for("f32", {.stored = "float", .units = "float", .change = "units_f32(x)"}) + "\n#ifdef cl_khr_fp64" +
    kernels_for("f64", {.stored = "double", .units = "double", .change = "units_f64(x)"}) + "#endif\n" +
    kernels_for_real;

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
