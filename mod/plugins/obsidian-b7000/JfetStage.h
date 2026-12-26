// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// Q1/Q2: the J201 gain stage. An input high-pass, the lift from the source bypass
// capacitor, then the transistor's own curve: even harmonics from its square law and a
// soft ceiling that is lower on one side. Its output is a current, which the
// treble network loads.
#pragma once

#include <cmath>

#include "Circuit.h"

namespace b7k {

class JfetStage
{
public:
    // The transistor as the next stage sees it (also used by TrebleAttack).
    static double transconductance() noexcept { return 0.10e-3; }
    static double sourceResistor() noexcept   { return 3.3e3; }
    static double sourceCap() noexcept        { return 220.0e-9; }

    void prepare(double sampleRate) noexcept
    {
        input.set(sampleRate, 1.0e-9, kGateSeries + kGateLeak);

        const double c = 2.0 * sampleRate;
        const double zero = sourceResistor() * sourceCap();
        const double pole = zero / degeneration();
        const double a0 = 1.0 + c * pole;
        b0 = (1.0 + c * zero) / a0;
        b1 = (1.0 - c * zero) / a0;
        a1 = (1.0 - c * pole) / a0;
        reset();
    }

    void reset() noexcept
    {
        input.reset();
        x1 = y1 = 0.0;
        prevU = 0.0;
        prevIntegral = integral(0.0);
    }

    inline double process(double x) noexcept
    {
        const double gate = input.process(x) * (kGateLeak / (kGateSeries + kGateLeak));
        const double lifted = b0 * gate + b1 * x1 - a1 * y1;
        x1 = gate;
        y1 = lifted;
        return -transconductance() * shape(lifted / degeneration());
    }

private:
    static constexpr double kGateSeries = 100.0e3, kGateLeak = 1.0e6;
    static constexpr double kSquareLawKnee = 0.4559, kSquareLaw = 1.9;
    static constexpr double kCeilingPos = 2.0111, kCeilingNeg = 0.65743, kExpansion = 0.46279;

    static double degeneration() noexcept { return 1.0 + transconductance() * sourceResistor(); }

    // First-order antiderivative antialiasing: the average of the curve between two
    // samples instead of its value at one.
    inline double shape(double u) noexcept
    {
        const double du = u - prevU;
        const double now = integral(u);
        const double y = std::fabs(du) < 1.0e-9 ? curve(0.5 * (u + prevU)) : (now - prevIntegral) / du;
        prevU = u;
        prevIntegral = now;
        return y;
    }

    static double curve(double w) noexcept
    {
        const double L = w >= 0.0 ? kCeilingPos : kCeilingNeg;
        const double c = kExpansion + 1.5 / (L * L);
        const double r = 1.0 + (w / L) * (w / L);
        const double t = std::tanh(w / kSquareLawKnee);
        return w * (1.0 + c * w * w) / (r * std::sqrt(r))
             + 0.5 * kSquareLaw * kSquareLawKnee * kSquareLawKnee * t * t;
    }

    static double integral(double w) noexcept
    {
        const double L = w >= 0.0 ? kCeilingPos : kCeilingNeg;
        const double c = kExpansion + 1.5 / (L * L);
        const double L2 = L * L, L3 = L2 * L;
        const double h = std::sqrt(L2 + w * w);
        const double ceiling = c * L3 * h + L3 * (c * L2 - 1.0) / h - L2 * (2.0 * c * L2 - 1.0);
        return ceiling + 0.5 * kSquareLaw * kSquareLawKnee * kSquareLawKnee
                         * (w - kSquareLawKnee * std::tanh(w / kSquareLawKnee));
    }

    CouplingCap input;
    double b0 = 1.0, b1 = 0.0, a1 = 0.0, x1 = 0.0, y1 = 0.0;
    double prevU = 0.0, prevIntegral = 0.0;
};

} // namespace b7k
