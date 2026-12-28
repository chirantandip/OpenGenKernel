// backend.hpp: the memory, compiler and launcher of one device, used together.
#pragma once

#include <memory>

#include "code.hpp"
#include "compiler.hpp"
#include "launcher.hpp"
#include "memory.hpp"

namespace ogk {

// One part can be replaced or wrapped:
//   backend.launcher = std::make_unique<my_launcher_t>(std::move(backend.launcher));
class backend_t
{
public:
    std::unique_ptr<memory_t>   memory;
    std::unique_ptr<compiler_t> compiler;
    std::unique_ptr<launcher_t> launcher;
    kernels_t                   field_kernels;        // axpy, copy, negate and fill, for ndfield.hpp

    backend_t(std::unique_ptr<memory_t> m, std::unique_ptr<compiler_t> c, std::unique_ptr<launcher_t> l);
};

backend_t opencl(device_t kind);

// ---- from a .code file: DEVICE_TYPE = gpu;

extern options_t<device_t> devices;        // gpu, cpu, any

backend_t read_backend(settings_t& settings);

}  // namespace ogk
