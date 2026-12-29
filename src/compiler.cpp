#include "compiler.hpp"

#include <algorithm>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <vector>

#include "code.hpp"

namespace ogk {

// ---- OpenCL C placed before every kernel source
//
// REAL is a build option.

static const std::string opencl_prelude = R"CL(
#ifdef cl_khr_fp64
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#endif

#define JOIN_(a, b) a##b
#define JOIN(a, b)  JOIN_(a, b)
typedef REAL          real_t;
typedef JOIN(REAL, 3) real3;

// A field seen from one grid point: component l at the x+1 neighbour is
// data[stride.x + l*COMPONENT]. COMPONENT is defined with the constants: 1 if the
// components of a point are together.
typedef struct {
    __global const real_t* data;
    long3 stride;
    real3 inv_dxyz;
} stencil_t;

// The launcher makes z, which is contiguous in memory, the fastest index.
static inline long3 this_point(void)
{
    return (long3)(get_global_id(2), get_global_id(1), get_global_id(0));
}

// frame = (stride x, y, z, origin): frame_t in grid.hpp
static inline long offset_of(long4 frame, long3 p)
{
    return frame.w + p.x*frame.x + p.y*frame.y + p.z*frame.z;
}

static inline stencil_t stencil_at(__global const real_t* field, long4 frame, long3 p, real3 inv_dxyz)
{
    stencil_t s;
    s.data = field + offset_of(frame, p);
    s.stride = frame.xyz;
    s.inv_dxyz = inv_dxyz;
    return s;
}
)CL";

// ---- OpenCL compiler

static bool has_extension(const cl::Device& device, const std::string& name)
{
    return device.getInfo<CL_DEVICE_EXTENSIONS>().find(name) != std::string::npos;
}

static std::string options(const opencl_device_t& on)
{
    std::string text = real_is_float ? "-cl-std=CL1.2 -DREAL=float -cl-single-precision-constant"
                                     : "-cl-std=CL1.2 -DREAL=double";
    if (on.settings.math == math_t::fast) text += " -cl-fast-relaxed-math -cl-denorms-are-zero";
    if (on.settings.max_registers > 0) {
        if (!has_extension(on.device, "cl_nv_compiler_options"))
            throw std::runtime_error("HPC_MAX_REGISTERS works only with the OpenCL of NVIDIA");
        text += " -cl-nv-maxrregcount=" + std::to_string(on.settings.max_registers);
    }
    return text;
}

static cl::Program built(const opencl_device_t& on, cl::Program program)
{
    try {
        program.build(on.device, options(on).c_str());
    } catch (const cl::Error&) {
        throw std::runtime_error("OpenCL build failed\n" + program.getBuildInfo<CL_PROGRAM_BUILD_LOG>(on.device));
    }
    return program;
}

static kernels_of_t<cl::Kernel> kernels_in(cl::Program program)
{
    std::vector<cl::Kernel> handles;
    program.createKernels(&handles);

    kernels_of_t<cl::Kernel> kernels;
    for (const cl::Kernel& handle : handles) kernels[handle.getInfo<CL_KERNEL_FUNCTION_NAME>()] = handle;
    return kernels;
}

// ---- compiled kernels in a file: a line that tells whether it fits, then the binary

using binary_t = std::vector<unsigned char>;

static std::string first_line(const opencl_device_t& on, const std::string& source, const std::string& binary)
{
    const std::string made_from = on.device.getInfo<CL_DEVICE_NAME>() + on.device.getInfo<CL_DEVICE_VERSION>() +
                                  on.device.getInfo<CL_DRIVER_VERSION>() + options(on) + source;
    return hash_of(made_from) + " " + hash_of(binary) + "\n";
}

static void save(const opencl_device_t& on, const std::string& source, const cl::Program& program,
                 const std::filesystem::path& path)
{
    const binary_t bytes = program.getInfo<CL_PROGRAM_BINARIES>().front();
    const std::string binary(bytes.begin(), bytes.end());
    write_file(path, first_line(on, source, binary) + binary);
}

static std::optional<cl::Program> load(const opencl_device_t& on, const std::string& source,
                                       const std::filesystem::path& path)
{
    if (!std::filesystem::exists(path)) return {};
    const std::string text = read_file(path), binary = text.substr(std::min(text.find('\n'), text.size() - 1) + 1);
    if (text != first_line(on, source, binary) + binary) return {};
    try {
        return built(on, cl::Program(on.context, {on.device}, {binary_t(binary.begin(), binary.end())}));
    } catch (const std::exception&) {
        return {};        // the device refuses it
    }
}

static cl::Program load_or_build(const opencl_device_t& on, const std::string& source,
                                 const std::filesystem::path& path)
{
    if (const auto program = load(on, source, path)) {
        std::cout << "loaded " << path.string() << "\n";
        return *program;
    }
    const cl::Program program = built(on, cl::Program(on.context, source));
    save(on, source, program, path);
    std::cout << "compiled " << path.string() << "\n";
    return program;
}

kernels_of_t<cl::Kernel> opencl_compiler_t::compile(const std::string& source, const std::filesystem::path& compiled)
{
    const std::string whole = opencl_prelude + source;
    if (compiled.empty()) return kernels_in(built(on_, cl::Program(on_.context, whole)));
    return kernels_in(load_or_build(on_, whole, compiled));
}

}  // namespace ogk
