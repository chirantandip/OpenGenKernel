#include "launcher.hpp"

#include <type_traits>
#include <utility>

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
        const auto& [stride, origin] = view.frame;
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

void opencl_launcher_t::launch(const cl::Kernel& kernel, const index3_t& range,
                               const std::vector<argument_of_t<cl::Buffer>>& arguments)
{
    opencl_arguments_t set(kernel);
    for (const auto& argument : arguments) std::visit(set, argument);
    on_.queue.enqueueNDRangeKernel(kernel, cl::NullRange, work_items(range));
}

}  // namespace ogk
