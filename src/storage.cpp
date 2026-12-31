#include "storage.hpp"

#include <map>

namespace ogk {

options_t<storage_t> storages{
    {"i16", storage_t::i16},   {"i32", storage_t::i32},   {"i64", storage_t::i64},
    {"ui16", storage_t::ui16}, {"ui32", storage_t::ui32}, {"ui64", storage_t::ui64},
    {"f16", storage_t::f16},   {"f32", storage_t::f32},   {"f64", storage_t::f64}};

// An unsigned integer is stored with its first bit changed. The order of the numbers is then the one of a signed one,
// so the same functions of OpenCL add, subtract and stop at the ends of the range for both.
const encoding_t& encoding_of(storage_t storage)
{
    const auto one_over = [](int power) { return std::ldexp(1.0, -power); };
    static const std::map<storage_t, encoding_t> encodings{
        {storage_t::i16, {"i16", 2, one_over(14)}},        {storage_t::ui16, {"ui16", 2, one_over(15), 1}},
        {storage_t::i32, {"i32", 4, one_over(30)}},        {storage_t::ui32, {"ui32", 4, one_over(31), 1}},
        {storage_t::i64, {"i64", 8, one_over(62)}},        {storage_t::ui64, {"ui64", 8, one_over(63), 1}},
        {storage_t::f16, {"f16", 2}}, {storage_t::f32, {"f32", 4}}, {storage_t::f64, {"f64", 8}},
        {storage_t::real, {"real", sizeof(REAL)}}};
    return encodings.at(storage);
}

}  // namespace ogk
