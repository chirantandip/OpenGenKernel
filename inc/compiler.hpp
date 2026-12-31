// compiler.hpp: turns kernel source into kernels: what it must offer, and its OpenCL version.
#pragma once

#include <concepts>
#include <filesystem>
#include <map>
#include <string>

#include "memory.hpp"

namespace ogk {

// ---- what a compiler must offer
//
// compile returns the kernels by name, and throws with the compiler's messages if the
// source does not compile. If the path is not empty, the compiled kernels are loaded from
// that file if it was made from the same source for the same device, and saved there if not.

template<class Kernel>
using kernels_of_t = std::map<std::string, Kernel>;

template<class Compiler>
concept is_compiler = requires(Compiler compiler, const std::string& source, const std::filesystem::path& compiled)
{
    { compiler.compile(source, compiled) } -> std::same_as<kernels_of_t<typename Compiler::kernel_t>>;
};

// ---- OpenCL compiler
//
// It places a prelude before the source (src/compiler.cpp), so kernels rely on
// real_t, real3, stencil_t, this_point, offset_of and stencil_at, and on int_stencil_t,
// int_stencil_at and functions such as value_i32 for fields that are not stored as real_t.

class opencl_compiler_t
{
public:
    using kernel_t = cl::Kernel;

    explicit opencl_compiler_t(const opencl_device_t& on) : on_(on) {}

    kernels_of_t<kernel_t> compile(const std::string& source, const std::filesystem::path& compiled);

private:
    opencl_device_t on_;
};

}  // namespace ogk
