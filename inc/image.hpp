// image.hpp: pictures of a field.
#pragma once

#include <string>

#include "ndfield.hpp"

namespace ogk {

// The content of a .png file, one pixel per cell.
//
// One panel per component, side by side, and then one of c0 + 2 c1 + 3 c2 + ...,
// which shows all components at once. In 3D it shows the middle plane across the
// shortest axis, or across z if that is as short. The colors go from the
// smallest to the largest value: one range for all components, one for the sum.
std::string to_png(const ndarray_t& values);

}  // namespace ogk
