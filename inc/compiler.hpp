// compiler.hpp: turns kernel source into kernels: the interface and its OpenCL version.
#pragma once

#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <utility>

#include "memory.hpp"

namespace ogk {

// ---- interface

class kernel_t
{
public:
    virtual ~kernel_t() = default;
};

using kernels_t = std::map<std::string, std::unique_ptr<kernel_t>>;      // by name

class compiler_t
{
public:
    virtual ~compiler_t() = default;

    // Throws with the compiler's messages if the source does not compile. With a
    // path, the compiled kernels are loaded from that file if it was made from the
    // same source for the same device, and saved there if not.
    virtual kernels_t compile(const std::string& source, const std::filesystem::path& compiled = {}) = 0;
};

// ---- OpenCL compiler
//
// It places a prelude before the source (src/compiler.cpp), so kernels rely on
// real_t, real3, stencil_t, this_point, offset_of and stencil_at.

struct opencl_kernel_t : kernel_t
{
    cl::Kernel handle;

    explicit opencl_kernel_t(cl::Kernel h) : handle(std::move(h)) {}
};

inline const cl::Kernel& handle_of(const kernel_t& kernel)
{
    return static_cast<const opencl_kernel_t&>(kernel).handle;
}

class opencl_compiler_t : public compiler_t
{
public:
    explicit opencl_compiler_t(std::shared_ptr<const opencl_device_t> on) : on_(std::move(on)) {}

    kernels_t compile(const std::string& source, const std::filesystem::path& compiled = {}) override;

private:
    std::shared_ptr<const opencl_device_t> on_;
};

}  // namespace ogk
