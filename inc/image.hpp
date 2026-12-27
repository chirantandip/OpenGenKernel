// image.hpp: pictures, and the PNG file format.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "grid.hpp"

namespace ogk {

struct color_t
{
    uint8_t red, green, blue;
};

struct image_t
{
    long                 width, height;
    std::vector<color_t> pixels;        // row by row, from the top left

    image_t(long w, long h, color_t background) : width(w), height(h), pixels(w * h, background) {}

    color_t& operator()(long column, long row) { return pixels[row * width + column]; }
};

// The viridis colors, from dark blue at 0 to yellow at 1.
color_t viridis(real_t x);

// The content of a .png file.
std::string to_png(const image_t& image);

}  // namespace ogk
