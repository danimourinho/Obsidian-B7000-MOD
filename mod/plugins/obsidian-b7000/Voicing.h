// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// Three correction filters on the overdrive path. They aren't in the schematic: the
// original's author fitted them to recordings of the real pedal. The numbers are theirs.
#pragma once

#include <algorithm>
#include <cmath>

#include "Biquad.h"
#include "Tapers.h"

namespace b7k {

// The 323 Hz notch, which moves with DRIVE, GRUNT and the amount of clean signal in the mix.
class ToneRestore
{
public:
    void prepare(double sampleRate) noexcept { fs = sampleRate; update(); reset(); }
    void reset() noexcept { notch.reset(); }

    void set(double newDrive, int newGrunt, double newCleanShare) noexcept
    {
        drive = newDrive;
        grunt = newGrunt;
        cleanShare = newCleanShare;
        update();
    }

    inline double process(double x) noexcept { return notch.process(x); }

private:
    void update() noexcept
    {
        // Rows in GRUNT order (boost, cut, flat), columns across the DRIVE travel.
        static const double depthDb[3][5] = {
            { 17.15, 18.06, 18.74, 17.24, 15.74 },
            {  1.16,  6.18, 12.34, 20.27, 27.98 },
            { 18.33, 20.65, 23.07, 26.45, 29.83 },
        };
        static const double depthPerMix[3][5] = {
            { -10.28,  -9.32,  -8.36,  -8.17, -7.98 },
            {  -9.01, -11.72, -14.43, -12.04, -9.65 },
            {  -6.23,  -5.32,  -4.41,  -5.79, -7.16 },
        };
        static const double q[3][5] = {
            { 16.71, 17.02, 17.68, 15.91, 14.15 },
            {  3.05, 10.01, 16.07, 18.19, 17.95 },
            { 14.62, 14.85, 15.77, 16.44, 17.10 },
        };
        static const Point mixCurve[8] = {
            { 0.02418, 0.951 }, { 0.210, -0.525 }, { 0.320, -0.195 }, { 0.440, 0.000 },
            { 0.560,   0.017 }, { 0.730,  0.177 }, { 0.870,  0.224 }, { 1.000, 0.252 },
        };
        const double depth = 3.0 + interpolate5(depthDb[grunt], drive)
                           + interpolate5(depthPerMix[grunt], drive) * interpolate(mixCurve, cleanShare);
        notch.setPeaking(fs, 323.0, interpolate5(q[grunt], drive), -depth);
    }

    Biquad notch;
    double fs = 48000.0, drive = 0.5, cleanShare = 0.441;
    int grunt = 0;
};

// Playing harder darkens the overdrive slightly: a high shelf that follows the input level.
class DriveTilt
{
public:
    void prepare(double sampleRate) noexcept
    {
        fs = sampleRate;
        smooth = 1.0 - std::exp(-1.0 / (0.050 * fs));
        reset();
    }

    void reset() noexcept
    {
        shelf.reset();
        power = 0.0;
        retune();
    }

    // Listens to the overdrive's input...
    inline void observe(double x) noexcept { power += smooth * (x * x - power); }

    // ...and shapes the signal after the clipper.
    inline double process(double x) noexcept
    {
        if (power < retuneBelow || power > retuneAbove)
            retune();
        return shelf.process(x);
    }

private:
    // Runs only once the gain has moved by kStepDb, so not per sample.
    void retune() noexcept
    {
        const double levelDb = 10.0 * std::log10(power + 1.0e-20);
        const double gainDb = std::max(-kMaxCutDb, std::min(0.0, -kDbPerDb * (levelDb - kReferenceDb)));
        shelf.setHighShelf(fs, 5388.0, 0.85, gainDb);
        retuneBelow = gainDb + kStepDb >= 0.0        ? 0.0    : powerFor(gainDb + kStepDb);
        retuneAbove = gainDb - kStepDb <= -kMaxCutDb ? 1.0e30 : powerFor(gainDb - kStepDb);
    }

    static double powerFor(double gainDb) noexcept
    {
        return std::pow(10.0, (kReferenceDb - gainDb / kDbPerDb) / 10.0);
    }

    static constexpr double kDbPerDb = 0.100, kReferenceDb = -33.9, kMaxCutDb = 6.0, kStepDb = 0.02;

    Biquad shelf;
    double fs = 48000.0, smooth = 1.0, power = 0.0;
    double retuneBelow = 0.0, retuneAbove = 0.0;
};

// Level and tone of the overdrive where it meets the clean signal.
class DriveMakeup
{
public:
    void prepare(double sampleRate) noexcept { fs = sampleRate; update(); reset(); }
    void reset() noexcept { low.reset(); high.reset(); presence.reset(); }

    void set(bool newGruntCut, double newCleanShare) noexcept
    {
        gruntCut = newGruntCut;
        cleanShare = newCleanShare;
        update();
    }

    inline double process(double x) noexcept
    {
        return kGain * presence.process(high.process(low.process(x)));
    }

private:
    void update() noexcept
    {
        const Point presenceDb[3] = { { 0.0, -4.5 }, { 0.43, gruntCut ? 3.3 : 0.0 }, { 1.0, 0.9 } };
        low.setLowShelf(fs, 200.0, 1.0, gruntCut ? -2.2 : -6.0);
        high.setHighShelf(fs, 1600.0, 0.9, -3.0);
        presence.setPeaking(fs, 5600.0, 2.0, interpolate(presenceDb, cleanShare));
    }

    static constexpr double kGain = 1.99526231496888;   // +6 dB

    Biquad low, high, presence;
    double fs = 48000.0, cleanShare = 0.0;
    bool gruntCut = false;
};

} // namespace b7k
