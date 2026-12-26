// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// RBJ biquads (transposed direct form II) for the voicing filters.
#pragma once

#include <algorithm>
#include <cmath>

namespace b7k {

class Biquad
{
public:
    void reset() noexcept { z1 = z2 = 0.0; }

    inline double process(double x) noexcept
    {
        const double y = b0 * x + z1;
        z1 = b1 * x - a1 * y + z2;
        z2 = b2 * x - a2 * y;
        return y;
    }

    void setPeaking(double sampleRate, double hz, double q, double gainDb) noexcept
    {
        const double A = std::pow(10.0, gainDb / 40.0);
        const double w = 2.0 * 3.14159265358979323846 * hz / sampleRate;
        const double alpha = std::sin(w) / (2.0 * q), c = -2.0 * std::cos(w);
        set(1.0 + alpha * A, c, 1.0 - alpha * A, 1.0 + alpha / A, c, 1.0 - alpha / A);
    }

    void setLowShelf(double sampleRate, double hz, double slope, double gainDb) noexcept
    {
        setShelf(sampleRate, hz, slope, gainDb, 1.0);
    }

    void setHighShelf(double sampleRate, double hz, double slope, double gainDb) noexcept
    {
        setShelf(sampleRate, hz, slope, gainDb, -1.0);
    }

private:
    // side: +1 low shelf, -1 high shelf (the two are mirror images in cos w).
    void setShelf(double sampleRate, double hz, double slope, double gainDb, double side) noexcept
    {
        const double A = std::pow(10.0, gainDb / 40.0);
        // Steeper than this and the shelf overshoots (its square root goes negative).
        const double limit = 1.0 - 2.0 / (A + 1.0 / A);
        const double S = limit > 1.0e-12 ? std::min(slope, 0.98 / limit) : slope;

        const double w = 2.0 * 3.14159265358979323846 * hz / sampleRate;
        const double c = side * std::cos(w);
        const double k = std::sqrt(A) * std::sin(w) * std::sqrt((A + 1.0 / A) * (1.0 / S - 1.0) + 2.0);
        const double p = A + 1.0, m = A - 1.0;
        set(A * (p - m * c + k), side * 2.0 * A * (m - p * c), A * (p - m * c - k),
            p + m * c + k, side * -2.0 * (m + p * c), p + m * c - k);
    }

    void set(double B0, double B1, double B2, double A0, double A1, double A2) noexcept
    {
        const double inv = 1.0 / A0;
        b0 = B0 * inv; b1 = B1 * inv; b2 = B2 * inv;
        a1 = A1 * inv; a2 = A2 * inv;
    }

    double b0 = 1.0, b1 = 0.0, b2 = 0.0, a1 = 0.0, a2 = 0.0;
    double z1 = 0.0, z2 = 0.0;
};

} // namespace b7k
