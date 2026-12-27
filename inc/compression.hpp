// compression.hpp: making saved data smaller without losing any of it.
#pragma once

#include <functional>
#include <string>

#include "code.hpp"

namespace ogk {

struct compressor_t
{
    std::string vtk_name;        // what files call it

    // Level 1 is the fastest, 9 gives the smallest result.
    std::function<std::string(const std::string& bytes, int level)> compress;

    // `size` is the number of bytes before compression. Throws if the block is
    // damaged; lz4 has no checksum, so it cannot always tell.
    std::function<std::string(const std::string& block, size_t size)> decompress;
};

// These are all that VTK files can have.
extern options_t<compressor_t> compressors;        // gzip, lz4, lzma

}  // namespace ogk
