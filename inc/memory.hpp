// memory.hpp: device memory: the interface and its OpenCL version.
#pragma once

#define CL_HPP_ENABLE_EXCEPTIONS
#define CL_HPP_TARGET_OPENCL_VERSION  120
#define CL_HPP_MINIMUM_OPENCL_VERSION 120
#include <CL/opencl.hpp>

#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

#include "grid.hpp"

namespace ogk {

// ---- interface

// A block of real_t on the device, freed with the object.
class buffer_t
{
public:
    virtual ~buffer_t() = default;
};

class memory_t
{
public:
    virtual ~memory_t() = default;

    virtual std::unique_ptr<buffer_t> allocate(size_t count) = 0;
    virtual void upload(const std::vector<real_t>& from, buffer_t& to) = 0;
    virtual void download(const buffer_t& from, std::vector<real_t>& to) = 0;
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

struct opencl_buffer_t : buffer_t
{
    cl::Buffer handle;

    explicit opencl_buffer_t(cl::Buffer h) : handle(std::move(h)) {}
};

inline const cl::Buffer& handle_of(const buffer_t& buffer)
{
    return static_cast<const opencl_buffer_t&>(buffer).handle;
}

class opencl_memory_t : public memory_t
{
public:
    explicit opencl_memory_t(std::shared_ptr<const opencl_device_t> on) : on_(std::move(on)) {}

    std::unique_ptr<buffer_t> allocate(size_t count) override;
    void upload(const std::vector<real_t>& from, buffer_t& to) override;
    void download(const buffer_t& from, std::vector<real_t>& to) override;

private:
    std::shared_ptr<const opencl_device_t> on_;
};

}  // namespace ogk
