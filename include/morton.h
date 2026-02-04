/**
 * @file morton.h
 * @brief Morton (Z-order) encoding helpers.
 */
#ifndef MORTON_H
#define MORTON_H

#include <cstdint>

inline uint64_t part1By2(uint32_t x) {
    uint64_t v = x;
    v = (v | (v << 32)) & 0x1f00000000ffffULL;
    v = (v | (v << 16)) & 0x1f0000ff0000ffULL;
    v = (v | (v << 8)) & 0x100f00f00f00f00fULL;
    v = (v | (v << 4)) & 0x10c30c30c30c30c3ULL;
    v = (v | (v << 2)) & 0x1249249249249249ULL;
    return v;
}

inline uint64_t mortonEncode3D(uint32_t x, uint32_t y, uint32_t z) {
    return (part1By2(x) << 2) | (part1By2(y) << 1) | part1By2(z);
}

#endif
