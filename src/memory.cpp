#include "memory.hpp"

#include <iostream>
#include <stdexcept>
#include <string>

namespace ogk {

// ---- OpenCL device

static bool supports_real(const cl::Device& device)
{
    return real_is_float || device.getInfo<CL_DEVICE_EXTENSIONS>().find("cl_khr_fp64") != std::string::npos;
}

static std::vector<cl::Device> usable_devices(cl_device_type type)
{
    std::vector<cl::Platform> platforms;
    cl::Platform::get(&platforms);

    std::vector<cl::Device> usable;
    for (const cl::Platform& platform : platforms) {
        std::vector<cl::Device> devices;
        platform.getDevices(type, &devices);
        for (const cl::Device& device : devices)
            if (supports_real(device)) usable.push_back(device);
    }
    return usable;
}

static std::vector<cl_device_type> types_of(device_t kind)
{
    if (kind == device_t::gpu) return {CL_DEVICE_TYPE_GPU};
    if (kind == device_t::cpu) return {CL_DEVICE_TYPE_CPU};
    return {CL_DEVICE_TYPE_GPU, CL_DEVICE_TYPE_CPU};
}

static cl::Device find_device(device_t kind, int number)
{
    std::vector<cl::Device> found;
    for (cl_device_type type : types_of(kind))
        for (const cl::Device& device : usable_devices(type)) found.push_back(device);
    if (found.empty()) throw std::runtime_error("no OpenCL device of the chosen kind supports real_t");
    if (number < 0 || static_cast<size_t>(number) >= found.size())
        throw std::runtime_error("HPC_DEVICE_NUMBER = " + std::to_string(number) + ", but the numbers go from 0 to " +
                                 std::to_string(found.size() - 1));
    return found[number];
}

opencl_device_t::opencl_device_t(const hpc_t& hpc) : settings(hpc), device(find_device(hpc.device, hpc.number))
{
    std::cout << "device: " << device.getInfo<CL_DEVICE_NAME>() << "\n";
}

// ---- OpenCL memory

cl::Buffer opencl_memory_t::allocate(size_t count)
{
    return cl::Buffer(on_.context, CL_MEM_READ_WRITE, count * sizeof(real_t));
}

void opencl_memory_t::upload(const std::vector<real_t>& from, cl::Buffer& to)
{
    on_.queue.enqueueWriteBuffer(to, CL_TRUE, 0, from.size() * sizeof(real_t), from.data());
}

void opencl_memory_t::download(const cl::Buffer& from, std::vector<real_t>& to)
{
    on_.queue.enqueueReadBuffer(from, CL_TRUE, 0, to.size() * sizeof(real_t), to.data());
}

}  // namespace ogk
