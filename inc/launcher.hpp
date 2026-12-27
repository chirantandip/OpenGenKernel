// launcher.hpp: runs kernels: the interface and its OpenCL version.
#pragma once

#include <memory>
#include <utility>
#include <variant>
#include <vector>

#include "compiler.hpp"
#include "grid.hpp"
#include "memory.hpp"

namespace ogk {

// ---- interface

// A field as a kernel sees it. It must not outlive the buffer.
struct view_t
{
    const buffer_t* buffer;
    frame_t         frame;
};

// Everything a kernel can be given. Any other type does not compile.
using argument_t = std::variant<view_t, int, real_t, real3_t>;

class launcher_t
{
public:
    virtual ~launcher_t() = default;

    // Run the kernel at every point of a range[0] x range[1] x range[2] grid.
    // Returns at once; launches take effect in the order they are made.
    virtual void launch(const kernel_t& kernel, const index3_t& range, const std::vector<argument_t>& arguments) = 0;

    // Wait until every launch so far has finished.
    virtual void wait() = 0;
};

// ---- OpenCL launcher

class opencl_launcher_t : public launcher_t
{
public:
    explicit opencl_launcher_t(std::shared_ptr<const opencl_device_t> on) : on_(std::move(on)) {}

    void launch(const kernel_t& kernel, const index3_t& range, const std::vector<argument_t>& arguments) override;
    void wait() override { on_->queue.finish(); }

private:
    std::shared_ptr<const opencl_device_t> on_;
};

}  // namespace ogk
