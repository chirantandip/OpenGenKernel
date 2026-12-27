#include "image.hpp"

#include <zlib.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#include "compression.hpp"

namespace ogk {

// ---- colors

static const std::array<color_t, 9> viridis_steps{{{68, 1, 84}, {71, 45, 123}, {59, 82, 139}, {44, 114, 142},
                                                   {33, 145, 140}, {40, 174, 128}, {94, 201, 98}, {173, 220, 48},
                                                   {253, 231, 37}}};

static uint8_t between(uint8_t a, uint8_t b, real_t x) { return static_cast<uint8_t>(std::lround(a + x * (b - a))); }

color_t viridis(real_t x)
{
    const int intervals = viridis_steps.size() - 1;
    const real_t position = x > 0 ? std::min(x, real_t(1)) * intervals : 0;        // 0 also if x is not a number
    const int i = std::min(static_cast<int>(position), intervals - 1);
    const color_t &a = viridis_steps[i], &b = viridis_steps[i + 1];
    const real_t rest = position - i;
    return {between(a.red, b.red, rest), between(a.green, b.green, rest), between(a.blue, b.blue, rest)};
}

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

std::string to_png(const image_t& image)
{
    const int level = 6;
    return "\x89PNG\r\n\x1a\n" + chunk("IHDR", header(image)) +
           chunk("IDAT", compressors.at("gzip").compress(rows(image), level)) + chunk("IEND", "");
}

}  // namespace ogk
