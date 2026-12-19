#pragma once
#include <cstdint>
#include <stdexcept>

// Wire layout shared with the PF2 adapter: 31 run bits, 32 biased bits, one strand bit.
inline uint64_t pack_vote_key(uint64_t run, int64_t diag, uint32_t strand) {
    if (run >= (1ULL << 31) || diag < INT32_MIN || diag > INT32_MAX || strand > 1)
        throw std::out_of_range("vote key requires 31-bit run, signed 32-bit diagonal and binary strand");
    const uint32_t biased = uint32_t(diag) + 0x40000000u;
    return (run << 33) | (uint64_t(biased) << 1) | strand;
}

inline int32_t unpack_diag(uint64_t key) {
    return int32_t(uint32_t(key >> 1) - 0x40000000u);
}
