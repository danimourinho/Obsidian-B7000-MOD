// Obsidian B7000 for MOD (AGPL-3.0).
#pragma once

#include <cstdint>
#include <cstring>

namespace b7k {

// Reads the bits: DPF builds with -ffast-math, where std::isfinite() is always true.
inline bool isFinite(float x) noexcept
{
    uint32_t bits;
    std::memcpy(&bits, &x, sizeof(bits));
    return (bits & 0x7f800000u) != 0x7f800000u;
}

} // namespace b7k
