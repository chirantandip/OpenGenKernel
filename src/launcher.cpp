#include "launcher.hpp"

#include <algorithm>
#include <array>
#include <type_traits>
#include <utility>
#include <vector>

namespace ogk {

using cl_real3 = std::conditional_t<real_is_float, cl_float3, cl_double3>;

// Sets the arguments of one kernel, in order. A view takes two: its buffer and
// its frame.
class opencl_arguments_t
{
public:
    explicit opencl_arguments_t(cl::Kernel kernel) : kernel_(std::move(kernel)) {}

    void operator()(int x) { add(cl_int(x)); }
    void operator()(real_t x) { add(x); }
    void operator()(const real3_t& x) { add(cl_real3{{x[0], x[1], x[2]}}); }
    void operator()(const view_of_t<cl::Buffer>& view)
    {
        const auto& [stride, step, origin] = view.frame;
        add(*view.buffer);
        add(cl_long4{{stride[0], stride[1], stride[2], origin}});
    }

private:
    cl::Kernel kernel_;
    cl_uint    index_ = 0;

    template<class Value>
    void add(const Value& value) { kernel_.setArg(index_++, value); }
};

// Reversed, so that z is the fastest index (this_point in compiler.cpp).
static cl::NDRange work_items(const index3_t& range)
{
    return cl::NDRange(static_cast<size_t>(range[2]), static_cast<size_t>(range[1]), static_cast<size_t>(range[0]));
}

// ---- work-groups
//
// Left to itself, a driver can choose groups of very few work items if the fastest axis has one point, as on every
// 2D mesh. That made the kernels up to 20 times slower on an NVIDIA GPU. Groups that also extend along a second
// axis were up to 1.5 times faster than groups along one, because their points share more neighbours.

static const std::array<size_t, 2> good_sizes{32, 4};        // along the fastest axis in use, and the next one
static const size_t least_size = 16, largest_size = 128;

static size_t largest_divisor(size_t n, size_t limit)
{
    for (size_t d = std::min(n, limit); d > 1; --d)
        if (n % d == 0) return d;
    return 1;
}

// `limit` is for all work items of a group, `most` for those along each axis, such as 1024, 1024 and 64.
static cl::NDRange group_of(const cl::NDRange& items, size_t limit, const std::vector<size_t>& most)
{
    std::array<size_t, 3> group{1, 1, 1};
    size_t used = 0;
    for (int axis = 0; axis < 3 && used < good_sizes.size(); ++axis) {
        if (items.get()[axis] == 1) continue;
        size_t size = good_sizes[used++];
        group[axis] = largest_divisor(items.get()[axis], std::min({size, limit, most[axis]}));
        // Such as 43 for the 258 points of a halo: better than small groups or a second launch.
        while (used == 1 && group[axis] < least_size && size < largest_size)
            group[axis] = largest_divisor(items.get()[axis], std::min({size *= 2, limit, most[axis]}));
        limit /= group[axis];
    }
    return cl::NDRange(group[0], group[1], group[2]);
}

static size_t size_of(const cl::NDRange& range) { return range.get()[0] * range.get()[1] * range.get()[2]; }

// Launches the points from `offset` on. If their number along the fastest axis has no good divisor, the rest of
// them gets its own launch.
static void enqueue(const cl::CommandQueue& queue, const cl::Kernel& kernel, const cl::NDRange& offset,
                    const cl::NDRange& items, size_t limit)
{
    const cl::Device device = queue.getInfo<CL_QUEUE_DEVICE>();
    const cl::NDRange group = group_of(items, limit, device.getInfo<CL_DEVICE_MAX_WORK_ITEM_SIZES>());
    std::array<size_t, 3> from, size;
    std::copy_n(offset.get(), 3, from.begin());
    std::copy_n(items.get(), 3, size.begin());
    const size_t axis = std::find_if(size.begin(), size.end(), [](size_t n) { return n > 1; }) - size.begin();
    if (axis < 3 && size_of(group) < std::min(least_size, limit) && size[axis] > least_size) {
        const size_t rest = size[axis] % least_size;
        if (rest > 0) {
            size[axis] -= rest;
            enqueue(queue, kernel, offset, cl::NDRange(size[0], size[1], size[2]), limit);
            from[axis] += size[axis];
            size[axis] = rest;
            enqueue(queue, kernel, cl::NDRange(from[0], from[1], from[2]), cl::NDRange(size[0], size[1], size[2]), limit);
            return;
        }
    }
    queue.enqueueNDRangeKernel(kernel, offset, items, group);
}

static bool divides(const index3_t& group, const index3_t& range)
{
    return range[0] % group[0] == 0 && range[1] % group[1] == 0 && range[2] % group[2] == 0;
}

void opencl_launcher_t::launch(const cl::Kernel& kernel, const index3_t& range,
                               const std::vector<argument_of_t<cl::Buffer>>& arguments)
{
    opencl_arguments_t set(kernel);
    for (const auto& argument : arguments) std::visit(set, argument);
    // The halo has other ranges than the mesh, so the setting need not fit there.
    if (const auto& given = on_.settings.workgroup; given && divides(*given, range))
        on_.queue.enqueueNDRangeKernel(kernel, cl::NullRange, work_items(range), work_items(*given));
    else if (is_gpu_)
        enqueue(on_.queue, kernel, cl::NDRange(0, 0, 0), work_items(range),
                kernel.getWorkGroupInfo<CL_KERNEL_WORK_GROUP_SIZE>(on_.device));
    else
        on_.queue.enqueueNDRangeKernel(kernel, cl::NullRange, work_items(range));
}

}  // namespace ogk
