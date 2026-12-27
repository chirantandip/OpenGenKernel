#include "compression.hpp"

#include <lz4.h>
#include <lzma.h>
#include <zlib.h>

#include <cstdint>
#include <stdexcept>

namespace ogk {

static void require(bool fine, const std::string& problem)
{
    if (!fine) throw std::runtime_error(problem);
}

static const std::string too_large = "the data is too large to compress", damaged = "its compressed data is damaged";

static uint8_t*       data_of(std::string& bytes) { return reinterpret_cast<uint8_t*>(bytes.data()); }
static const uint8_t* data_of(const std::string& bytes) { return reinterpret_cast<const uint8_t*>(bytes.data()); }

// ---- gzip, in the form VTK files use (zlib)

static std::string gzip_compress(const std::string& bytes, int level)
{
    uLongf size = compressBound(bytes.size());
    std::string block(size, '\0');
    require(compress2(data_of(block), &size, data_of(bytes), bytes.size(), level) == Z_OK, too_large);
    return block.substr(0, size);
}

static std::string gzip_decompress(const std::string& block, size_t size)
{
    uLongf found = size;
    std::string bytes(size, '\0');
    require(uncompress(data_of(bytes), &found, data_of(block), block.size()) == Z_OK && found == size, damaged);
    return bytes;
}

// ---- lz4, at most 2 GB per component; it has an acceleration instead of a level

static std::string lz4_compress(const std::string& bytes, int level)
{
    require(bytes.size() <= LZ4_MAX_INPUT_SIZE, too_large);
    std::string block(LZ4_compressBound(static_cast<int>(bytes.size())), '\0');
    const int size = LZ4_compress_fast(bytes.data(), block.data(), static_cast<int>(bytes.size()),
                                       static_cast<int>(block.size()), /*acceleration*/ 10 - level);
    require(size > 0, too_large);
    return block.substr(0, size);
}

static std::string lz4_decompress(const std::string& block, size_t size)
{
    require(size <= LZ4_MAX_INPUT_SIZE && block.size() <= INT32_MAX, damaged);
    std::string bytes(size, '\0');
    const int found = LZ4_decompress_safe(block.data(), bytes.data(), static_cast<int>(block.size()),
                                          static_cast<int>(size));
    require(found >= 0 && static_cast<size_t>(found) == size, damaged);
    return bytes;
}

// ---- lzma

static std::string lzma_compress(const std::string& bytes, int level)
{
    size_t size = 0;
    std::string block(lzma_stream_buffer_bound(bytes.size()), '\0');
    require(lzma_easy_buffer_encode(level, LZMA_CHECK_CRC32, nullptr, data_of(bytes), bytes.size(), data_of(block),
                                    &size, block.size()) == LZMA_OK, too_large);
    return block.substr(0, size);
}

static std::string lzma_decompress(const std::string& block, size_t size)
{
    uint64_t memory_limit = UINT64_MAX;
    size_t read = 0, found = 0;
    std::string bytes(size, '\0');
    require(lzma_stream_buffer_decode(&memory_limit, 0, nullptr, data_of(block), &read, block.size(), data_of(bytes),
                                      &found, size) == LZMA_OK && found == size, damaged);
    return bytes;
}

// ---- by name

options_t<compressor_t> compressors{
    {"gzip", {"vtkZLibDataCompressor", gzip_compress, gzip_decompress}},
    {"lz4", {"vtkLZ4DataCompressor", lz4_compress, lz4_decompress}},
    {"lzma", {"vtkLZMADataCompressor", lzma_compress, lzma_decompress}},
};

}  // namespace ogk
