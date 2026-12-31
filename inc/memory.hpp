// memory.hpp: device memory: what it must offer, and its OpenCL version.
#pragma once

#define CL_HPP_ENABLE_EXCEPTIONS
#define CL_HPP_TARGET_OPENCL_VERSION  120
#define CL_HPP_MINIMUM_OPENCL_VERSION 120
#include <CL/opencl.hpp>

#include <concepts>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

#include "grid.hpp"

namespace ogk {

// ---- what a memory must offer
//
// buffer_t is a block of memory for the device, freed with the last copy of the object. Vectors of any type of number
// can be copied from and to it.

template<class Memory>
concept is_memory = requires(Memory memory, typename Memory::buffer_t buffer, std::vector<real_t> values,
                             std::vector<int> integers, size_t bytes)
{
    { memory.allocate(bytes) } -> std::same_as<typename Memory::buffer_t>;
    memory.upload(std::as_const(values), buffer);
    memory.download(std::as_const(buffer), values);
    memory.upload(std::as_const(integers), buffer);
    memory.download(std::as_const(buffer), integers);
};

// ---- OpenCL device, shared by its memory, compiler and launcher

enum class device_t { gpu, cpu, any };      // any: a GPU if there is one, else a CPU
enum class math_t { fast, strict };         // strict: no option that lets the compiler change the rounding

// The HPC_ settings of a .code file.
struct hpc_t
{
    device_t                device        = device_t::any;
    int                     number        = 0;        // which of the devices of that kind
    std::optional<index3_t> workgroup     = {};       // work items along x, y, z; empty: the launcher chooses
    math_t                  math          = math_t::fast;
    int                     max_registers = 0;        // for each work item; 0: the driver chooses
};

struct opencl_device_t
{
    hpc_t            settings;
    cl::Device       device;
    cl::Context      context{device};
    cl::CommandQueue queue{context, device};

    explicit opencl_device_t(const hpc_t& hpc);
};

// ---- OpenCL memory

class opencl_memory_t
{
public:
    using buffer_t = cl::Buffer;

    explicit opencl_memory_t(const opencl_device_t& on) : on_(on) {}

    buffer_t allocate(size_t bytes);

    template<class Number>
    void upload(const std::vector<Number>& from, buffer_t& to)
    {
        on_.queue.enqueueWriteBuffer(to, CL_TRUE, 0, from.size() * sizeof(Number), from.data());
    }

    template<class Number>
    void download(const buffer_t& from, std::vector<Number>& to)
    {
        on_.queue.enqueueReadBuffer(from, CL_TRUE, 0, to.size() * sizeof(Number), to.data());
    }

private:
    opencl_device_t on_;
};

}  // namespace ogk
