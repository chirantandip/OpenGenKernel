// hpcbackend.hpp: what computes: a memory, a compiler and a launcher that fit together.
#pragma once

#include <string>

#include "code.hpp"
#include "compiler.hpp"
#include "launcher.hpp"
#include "memory.hpp"

namespace ogk {

extern const std::string field_kernels_source;        // axpy, sum, copy, negate and fill, for ndfield.hpp

// Its parts can be exchanged one by one, and one part can wrap another. All are made for the same device.
template<is_memory Memory, is_compiler Compiler, is_launcher<Memory, Compiler> Launcher>
struct hpcbackend_t
{
    using buffer_t   = typename Memory::buffer_t;
    using view_t     = view_of_t<buffer_t>;
    using argument_t = argument_of_t<buffer_t>;
    using kernels_t  = kernels_of_t<typename Compiler::kernel_t>;

    Memory    memory;
    Compiler  compiler;
    Launcher  launcher;
    kernels_t field_kernels;
    order_t   order;        // of the components of a new field

    template<class Device>
    explicit hpcbackend_t(const Device& on, order_t o = order_t::together)
    :   memory(on), compiler(on), launcher(on), field_kernels(compiler.compile(field_kernels_source, {})), order(o) {}
};

// ---- the backend of this build; the rest of the code only uses these names

using backend_t = hpcbackend_t<opencl_memory_t, opencl_compiler_t, opencl_launcher_t>;

using buffer_t   = backend_t::buffer_t;
using view_t     = backend_t::view_t;
using argument_t = backend_t::argument_t;
using kernels_t  = backend_t::kernels_t;

// ---- from a .code file
//
//   HPC_DEVICE_TYPE    = gpu;
//   HPC_WORKGROUP_SIZE = {1, 64, 1};

extern options_t<device_t> devices;        // gpu, cpu, any
extern options_t<math_t>   maths;          // fast, strict
extern options_t<order_t>  orders;         // together, apart

backend_t read_backend(settings_t& settings, const mesh_t& mesh);

}  // namespace ogk
