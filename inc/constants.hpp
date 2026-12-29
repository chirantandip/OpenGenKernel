// constants.hpp: the values that the ASSIGN statements of a .code file give the constants.
#pragma once

#include <map>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "code.hpp"
#include "grid.hpp"

namespace ogk {

// A number (empty shape), vector, matrix, ...
struct tensor_t
{
    std::vector<int>    shape;
    std::vector<real_t> values;        // last index fastest
};

using values_t = std::map<std::string, tensor_t>;

// ---- from ASSIGN statements: a number, a nested list, or one of
//
//   IDENTITY(n)
//   ROTATION_MATRIX(ax, ay, az)              turns about x, then y, then z, in degrees
//   LEVI_CIVITA                              3 x 3 x 3, for cross products
//   SYMMETRIC([[a, b, c], [d, e], [f]])      the rows from the diagonal on
//
// They can also be entries of a list. pyOGK/parse.py reads the same.

tensor_t read_tensor(const settings_t& assigned, const std::string& name);
values_t read_values(const settings_t& assigned);

// ---- for the kernels

// What the generated kernels rely on. A single number is 0 if it is zero, else 1. With indices, 0, 1 and -1 are these
// values; the other entries have a number from 2 on, the same for entries of equal size, and negative if the
// sign is not the one of the first of them.
std::vector<int> pattern_of(const tensor_t& tensor);

// Whether the values still have the equal entries, zeros and ones of a pattern.
bool fits(const tensor_t& tensor, const std::vector<int>& pattern);

std::string entry_name(const std::string& name, const tensor_t& tensor, size_t entry);        // Kappa_0_1
std::string defines(const values_t& values);        // "#define Kappa_0_1 ((real_t)0.5)" for every entry

// ---- to and from numbers and arrays such as real_t Kappa[4][4]

template<class Array>
std::vector<int> shape_of()
{
    if constexpr (!std::is_array_v<Array>) return {};
    else {
        std::vector<int> shape = shape_of<std::remove_extent_t<Array>>();
        shape.insert(shape.begin(), std::extent_v<Array>);
        return shape;
    }
}

// visit(x) for every number in it, last index fastest.
template<class Array, class Visit>
void for_each_entry(Array& array, Visit&& visit)
{
    if constexpr (!std::is_array_v<Array>) visit(array);
    else for (auto& row : array) for_each_entry(row, visit);
}

template<class Array>
tensor_t to_tensor(const Array& array)
{
    tensor_t tensor{shape_of<Array>(), {}};
    for_each_entry(array, [&](auto x) { tensor.values.push_back(static_cast<real_t>(x)); });
    return tensor;
}

template<class Array>
void read_constant(const settings_t& assigned, const std::string& name, Array& array)
{
    const tensor_t tensor = read_tensor(assigned, name);
    if (tensor.shape != shape_of<Array>()) throw std::runtime_error("ASSIGN " + name + " has the wrong shape");
    auto next = tensor.values.begin();
    for_each_entry(array, [&](auto& x) { x = static_cast<std::remove_reference_t<decltype(x)>>(*next++); });
}

// A size that the kernels were generated for, so that it cannot have another value.
void read_size(const settings_t& assigned, const std::string& name, int& size, int expected);

}  // namespace ogk
