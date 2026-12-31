// storage.hpp: how the values of a field are stored on the device.
//
//   NDFIELD_t<i32> phi;
#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>

#include "code.hpp"

namespace ogk {

// real: as real_t. The others have 16, 32 or 64 bits. An integer q stands for middle + unit * q. The kernels do the
// same with the functions in the prelude (src/compiler.cpp).
enum class storage_t { real, i16, i32, i64, ui16, ui32, ui64, f16, f32, f64 };

struct encoding_t
{
    std::string name;            // as in a .code file
    size_t      bytes;
    double      unit   = 0;      // 0: a floating-point number
    double      middle = 0;      // the value of q = 0

    bool   is_integer() const { return unit != 0; }
    double count() const { return std::ldexp(1.0, 8 * int(bytes) - 1); }        // q goes from -count to count - 1
    double lowest() const { return middle - unit * count(); }
    double highest() const { return middle + unit * (count() - 1); }
};

const encoding_t& encoding_of(storage_t storage);

extern options_t<storage_t> storages;        // all but real

// visit(Number()) with the type of the numbers in host memory that have the same bits as those on the device.
template<class Real, class Visit>
auto with_number_of(storage_t storage, Visit&& visit)
{
    switch (storage) {
        case storage_t::i16: case storage_t::ui16: return visit(int16_t());
        case storage_t::i32: case storage_t::ui32: return visit(int32_t());
        case storage_t::i64: case storage_t::ui64: return visit(int64_t());
        case storage_t::f16: return visit(_Float16());
        case storage_t::f32: return visit(float());
        case storage_t::f64: return visit(double());
        case storage_t::real: break;
    }
    return visit(Real());
}

}  // namespace ogk
