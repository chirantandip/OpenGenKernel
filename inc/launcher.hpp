// launcher.hpp: runs kernels: what it must offer, and its OpenCL version.
#pragma once

#include <variant>
#include <vector>

#include "compiler.hpp"
#include "grid.hpp"
#include "memory.hpp"

namespace ogk {

// ---- what a kernel can be given; any other type does not compile

// A field as a kernel sees it. It must not outlive the buffer.
template<class Buffer>
struct view_of_t
{
    const Buffer* buffer;
    frame_t       frame;
};

template<class Buffer>
using argument_of_t = std::variant<view_of_t<Buffer>, int, real_t, real3_t>;

// ---- what a launcher must offer, for the buffers and kernels of a memory and a compiler
//
// launch runs the kernel at every point of a range[0] x range[1] x range[2] grid. It returns
// at once; launches take effect in the order they are made. wait waits for all of them.

template<class Launcher, class Memory, class Compiler>
concept is_launcher = requires(Launcher launcher, const typename Compiler::kernel_t& kernel, const index3_t& range,
                               const std::vector<argument_of_t<typename Memory::buffer_t>>& arguments)
{
    launcher.launch(kernel, range, arguments);
    launcher.wait();
};

// ---- OpenCL launcher

class opencl_launcher_t
{
public:
    explicit opencl_launcher_t(const opencl_device_t& on)
    :   on_(on), is_gpu_(on.device.getInfo<CL_DEVICE_TYPE>() == CL_DEVICE_TYPE_GPU) {}

    void launch(const cl::Kernel& kernel, const index3_t& range,
                const std::vector<argument_of_t<cl::Buffer>>& arguments);
    void wait() { on_.queue.finish(); }

private:
    opencl_device_t on_;
    bool            is_gpu_;
};

}  // namespace ogk
