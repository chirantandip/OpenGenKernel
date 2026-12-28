// memory.hpp: device memory: what it must offer, and its OpenCL version.
#pragma once

#define CL_HPP_ENABLE_EXCEPTIONS
#define CL_HPP_TARGET_OPENCL_VERSION  120
#define CL_HPP_MINIMUM_OPENCL_VERSION 120
#include <CL/opencl.hpp>

#include <concepts>
#include <cstddef>
#include <utility>
#include <vector>

#include "grid.hpp"

namespace ogk {

// ---- what a memory must offer
//
// buffer_t is a block of real_t for the device, freed with the last copy of the object.

template<class Memory>
concept is_memory = requires(Memory memory, typename Memory::buffer_t buffer, std::vector<real_t> values, size_t count)
{
    { memory.allocate(count) } -> std::same_as<typename Memory::buffer_t>;
    memory.upload(std::as_const(values), buffer);
    memory.download(std::as_const(buffer), values);
};

// ---- OpenCL device, shared by its memory, compiler and launcher

enum class device_t { gpu, cpu, any };      // any: a GPU if there is one, else a CPU

struct opencl_device_t
{
    cl::Device       device;
    cl::Context      context{device};
    cl::CommandQueue queue{context, device};

    explicit opencl_device_t(device_t kind);
};

// ---- OpenCL memory

class opencl_memory_t
{
public:
    using buffer_t = cl::Buffer;

    explicit opencl_memory_t(const opencl_device_t& on) : on_(on) {}

    buffer_t allocate(size_t count);
    void     upload(const std::vector<real_t>& from, buffer_t& to);
    void     download(const buffer_t& from, std::vector<real_t>& to);

private:
    opencl_device_t on_;
};

}  // namespace ogk
