#include "image.hpp"

#include <zlib.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include "compression.hpp"

namespace ogk {

// ---- colors

struct color_t
{
    uint8_t red, green, blue;
};

// From dark blue at 0 to yellow at 1.
static const std::array<color_t, 9> viridis_steps{{{68, 1, 84}, {71, 45, 123}, {59, 82, 139}, {44, 114, 142},
                                                   {33, 145, 140}, {40, 174, 128}, {94, 201, 98}, {173, 220, 48},
                                                   {253, 231, 37}}};

static uint8_t between(uint8_t a, uint8_t b, real_t x) { return static_cast<uint8_t>(std::lround(a + x * (b - a))); }

static color_t viridis(real_t x)
{
    const int intervals = viridis_steps.size() - 1;
    const real_t position = x > 0 ? std::min(x, real_t(1)) * intervals : 0;        // 0 also if x is not a number
    const int i = std::min(static_cast<int>(position), intervals - 1);
    const color_t &a = viridis_steps[i], &b = viridis_steps[i + 1];
    const real_t rest = position - i;
    return {between(a.red, b.red, rest), between(a.green, b.green, rest), between(a.blue, b.blue, rest)};
}

// ---- pixels

struct image_t
{
    long                 width, height;
    std::vector<color_t> pixels;        // row by row, from the top left

    image_t(long w, long h, color_t background) : width(w), height(h), pixels(w * h, background) {}

    color_t& operator()(long column, long row) { return pixels[row * width + column]; }
};

// ---- PNG: a signature, then chunks of size, name, content and checksum

static std::string big_endian(size_t number)
{
    if (number > UINT32_MAX) throw std::runtime_error("the picture is too large for a .png file");
    std::string bytes;
    for (int shift = 24; shift >= 0; shift -= 8) bytes += static_cast<char>(number >> shift & 0xff);
    return bytes;
}

static std::string chunk(const std::string& name, const std::string& content)
{
    const std::string named = name + content;
    const uLong checksum = crc32_z(0, reinterpret_cast<const Bytef*>(named.data()), named.size());
    return big_endian(content.size()) + named + big_endian(checksum);
}

static std::string header(const image_t& image)
{
    const char bits = 8, rgb = 2, compression = 0, filter = 0, interlace = 0;
    return big_endian(image.width) + big_endian(image.height) + std::string{bits, rgb, compression, filter, interlace};
}

static std::string rows(const image_t& image)
{
    const char unfiltered = 0;
    const size_t size = image.width * sizeof(color_t);
    std::string bytes;
    for (long row = 0; row < image.height; ++row) {
        bytes += unfiltered;
        bytes.append(reinterpret_cast<const char*>(&image.pixels[row * image.width]), size);
    }
    return bytes;
}

static std::string encoded(const image_t& image)
{
    const int level = 6;
    return "\x89PNG\r\n\x1a\n" + chunk("IHDR", header(image)) +
           chunk("IDAT", compressors.at("gzip").compress(rows(image), level)) + chunk("IEND", "");
}

// ---- the panels of a picture

struct plane_t
{
    int across, up, normal;        // axes
};

static plane_t shown_plane(const index3_t& points)
{
    int normal = 2;
    for (int axis : {1, 0})
        if (points[axis] < points[normal]) normal = axis;
    return {.across = normal == 0 ? 1 : 0, .up = normal == 2 ? 1 : 2, .normal = normal};
}

using panel_t = std::vector<real_t>;        // row by row, from the bottom left

static panel_t component_panel(const ndarray_t& values, int component)
{
    const index3_t& points = values.layout.points;
    const auto [across, up, normal] = shown_plane(points);
    panel_t panel;
    index3_t point;
    point[normal] = points[normal] / 2;
    for (point[up] = 0; point[up] < points[up]; ++point[up])
        for (point[across] = 0; point[across] < points[across]; ++point[across])
            panel.push_back(values(point, component));
    return panel;
}

static panel_t weighted_sum(const std::vector<panel_t>& panels)
{
    panel_t sum(panels[0].size());
    for (size_t l = 0; l < panels.size(); ++l)
        for (size_t i = 0; i < sum.size(); ++i) sum[i] += (l + 1) * panels[l][i];
    return sum;
}

// Panels drawn with the same colors. The range has a lower limit, so that a
// uniform field looks uniform and not like its rounding errors.
static void draw(image_t& image, long left, long width, long gap, const std::vector<panel_t>& panels)
{
    real_t min = std::numeric_limits<real_t>::max(), max = std::numeric_limits<real_t>::lowest();
    for (const panel_t& panel : panels)
        for (real_t value : panel) {
            min = std::min(min, value);
            max = std::max(max, value);
        }
    const real_t rounding = 1000 * std::numeric_limits<real_t>::epsilon();
    const real_t range = std::max(max - min, rounding * std::max(std::abs(min), std::abs(max)));
    for (const panel_t& panel : panels) {
        for (size_t i = 0; i < panel.size(); ++i)
            image(left + i % width, image.height - 1 - i / width) = viridis((panel[i] - min) / range);
        left += width + gap;
    }
}

static image_t drawing(const ndarray_t& values)
{
    std::vector<panel_t> components;
    for (int l = 0; l < values.layout.components; ++l) components.push_back(component_panel(values, l));

    const plane_t plane = shown_plane(values.layout.points);
    const long width = values.layout.points[plane.across], height = values.layout.points[plane.up], gap = 2;
    const long count = components.size(), panels = count > 1 ? count + 1 : 1;
    const color_t white{255, 255, 255};
    image_t image(panels * (width + gap) - gap, height, white);
    draw(image, 0, width, gap, components);
    if (count > 1) draw(image, count * (width + gap), width, gap, {weighted_sum(components)});
    return image;
}

std::string to_png(const ndarray_t& values) { return encoded(drawing(values)); }

}  // namespace ogk
