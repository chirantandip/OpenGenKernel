#include "backend.hpp"

#include <string>
#include <utility>

namespace ogk {

// ---- the four kernels that field operations are built from
//
// They use the names in the prelude (compiler.cpp).

static const std::string field_kernels_source = R"CL(
// y += a * x
__kernel void axpy(__global real_t* restrict y, const long4 y_frame, const real_t a,
                   __global const real_t* restrict x, const long4 x_frame, const int components)
{
    const long to = offset_of(y_frame, this_point()), from = offset_of(x_frame, this_point());
    for (int l = 0; l < components; ++l) y[to + l] += a*x[from + l];
}

// to = from; both may be parts of the same field
__kernel void copy(__global const real_t* source, const long4 source_frame,
                   __global real_t* target, const long4 target_frame, const int components)
{
    const long from = offset_of(source_frame, this_point()), to = offset_of(target_frame, this_point());
    for (int l = 0; l < components; ++l) target[to + l] = source[from + l];
}

// the first component = -itself
__kernel void negate(__global real_t* target, const long4 target_frame)
{
    const long at = offset_of(target_frame, this_point());
    target[at] = -target[at];
}

// every component = value
__kernel void fill(__global real_t* target, const long4 target_frame, const real_t value, const int components)
{
    const long to = offset_of(target_frame, this_point());
    for (int l = 0; l < components; ++l) target[to + l] = value;
}
)CL";

// ---- any device

backend_t::backend_t(std::unique_ptr<memory_t> m, std::unique_ptr<compiler_t> c, std::unique_ptr<launcher_t> l)
:   memory(std::move(m)),
    compiler(std::move(c)),
    launcher(std::move(l)),
    field_kernels(compiler->compile(field_kernels_source)) {}

// ---- OpenCL

backend_t opencl(device_t kind)
{
    const auto device = std::make_shared<const opencl_device_t>(kind);
    return backend_t(std::make_unique<opencl_memory_t>(device),
                     std::make_unique<opencl_compiler_t>(device),
                     std::make_unique<opencl_launcher_t>(device));
}

// ---- from a .code file

options_t<device_t> devices{{"gpu", device_t::gpu}, {"cpu", device_t::cpu}, {"any", device_t::any}};

backend_t read_backend(settings_t& settings) { return opencl(choose(devices, take(settings, "DEVICE_TYPE"))); }

}  // namespace ogk
