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
#define convert_real  JOIN(convert_, REAL)

// Fields that are not stored as real_t (storage.hpp). For each storage, such as i32:
//   value_i32(q)        the value of the stored q
//   change_i32(q, p)    the value of q - p. For integers the subtraction is exact if it is below 2, or 1 for ui32
//   units_i32(x)        a change x as it is added: for integers the nearest one
//   plus_i32(q, u)      q after a change of u units. Integers stop at the ends of the range
// The integer `one` stands for 1. `bits` is the integer without the changed first bit of the unsigned ones.
#define STORED_AS_INTEGER(name, type, one, bits) \
    static inline real_t value_##name(type q) { return convert_real(bits)*(1/(real_t)one); } \
    static inline real_t change_##name(type q, type p) { return convert_real(sub_sat(q, p))*(1/(real_t)one); } \
    static inline type units_##name(real_t x) { return convert_##type##_sat_rte(x*(real_t)one); } \
    static inline type plus_##name(type q, type u) { return add_sat(q, u); }

STORED_AS_INTEGER(i16, short, 16384, q)
STORED_AS_INTEGER(i32, int, 1073741824, q)
STORED_AS_INTEGER(i64, long, 4611686018427387904L, q)
STORED_AS_INTEGER(ui16, short, 32768, (ushort)(q ^ 0x8000))
STORED_AS_INTEGER(ui32, int, 2147483648u, as_uint(q) ^ 0x80000000u)
STORED_AS_INTEGER(ui64, long, 9223372036854775808UL, as_ulong(q) ^ 0x8000000000000000UL)

// `change` is computed in the more exact one of real_t and the type.
#define STORED_AS_FLOAT(name, type, change) \
    static inline real_t value_##name(type q) { return convert_real(q); } \
    static inline real_t change_##name(type q, type p) { return change; } \
    static inline type units_##name(real_t x) { return convert_##type(x); } \
    static inline type plus_##name(type q, type u) { return q + u; }

STORED_AS_FLOAT(f32, float, convert_real(q) - convert_real(p))
#ifdef cl_khr_fp64
STORED_AS_FLOAT(f64, double, convert_real(q - p))
#endif

// f16 is stored as a short with the bits of a half, because not every device can compute with a half.
static inline float float_of(short q) { return vload_half(0, (const half*)&q); }
static inline real_t value_f16(short q) { return convert_real(float_of(q)); }
static inline real_t change_f16(short q, short p) { return value_f16(q) - value_f16(p); }
static inline float units_f16(real_t x) { return convert_float(x); }
static inline short plus_f16(short q, float u)
{
    short sum;
    vstore_half_rte(float_of(q) + u, 0, (half*)&sum);
    return sum;
}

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

// A field seen from one grid point: component l at the x+1 neighbour is
// data[stride.x + l*COMPONENT]. COMPONENT is defined with the constants: 1 if the
// components of a point are together.
#define STENCIL(name, type) \
    typedef struct { \
        __global const type* data; \
        long3 stride; \
        real3 inv_dxyz; \
    } name##_t; \
    static inline name##_t name##_at(__global const type* field, long4 frame, long3 p, real3 inv_dxyz) \
    { \
        name##_t s; \
        s.data = field + offset_of(frame, p); \
        s.stride = frame.xyz; \
        s.inv_dxyz = inv_dxyz; \
        return s; \
    }

STENCIL(stencil, real_t)
STENCIL(short_stencil, short)
STENCIL(int_stencil, int)
STENCIL(long_stencil, long)
STENCIL(float_stencil, float)
#ifdef cl_khr_fp64
STENCIL(double_stencil, double)
#endif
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
