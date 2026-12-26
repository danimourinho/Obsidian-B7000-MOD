// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// Everything after the overdrive: LEVEL and BLEND, the four-band EQ, and MASTER.
#pragma once

#include <algorithm>

#include "Circuit.h"
#include "Tapers.h"

namespace b7k {

// LEVEL sets the overdrive's volume, BLEND crossfades it with the clean signal. The two
// pots load each other, as in the pedal. The Distortion footswitch fades to clean only.
class LevelBlend
{
public:
    void prepare(double sampleRate) noexcept
    {
        step = 1.0 / (0.012 * sampleRate);
        reset();
    }

    void reset() noexcept
    {
        engaged = target;
        odGain.finish();
        cleanGain.finish();
    }

    void set(double level, double blend) noexcept
    {
        static const Point taper[5] = {
            { 0.0, 0.0 }, { 0.206030, 0.026166 }, { 0.543750, 0.223470 }, { 0.775388, 0.528328 }, { 1.0, 1.0 },
        };
        const double load = 1.0 - 0.02418;   // the BLEND pot stops just short of full
        const double L = interpolate(taper, level);
        const double B = blend * load;

        double odShare = 0.0, cleanLeak = 0.0;
        if (L >= 1.0)
            odShare = 1.0;
        else if (L > 0.0)
        {
            const double up = 1.0 / (1.0 - L), down = 1.0 / L, total = up + down + load;
            odShare = up / total;
            cleanLeak = load / total;
        }
        const double od = B * odShare, clean = 1.0 - B + B * cleanLeak;
        odGain.set(od);
        cleanGain.set(clean);
        share = clean / (clean + od);
    }

    // 0 = overdrive only, 1 = clean only.
    double cleanShare() const noexcept { return share; }

    void setDistortion(bool on) noexcept { target = on ? 1.0 : 0.0; }

    inline double process(double clean, double od) noexcept
    {
        if (engaged < target)      engaged = std::min(target, engaged + step);
        else if (engaged > target) engaged = std::max(target, engaged - step);
        return clean + engaged * ((cleanGain.next() - 1.0) * clean + odGain.next() * od);
    }

private:
    Glide odGain, cleanGain;
    double share = 1.0;
    double engaged = 1.0, target = 1.0, step = 1.0;
};

// IC5_C: BASS and TREBLE. Knobs are 0..1, clockwise boosts.
class BassTreble
{
public:
    void prepare(double sampleRate) noexcept { fs = sampleRate; solve(); reset(); }
    void reset() noexcept { stage.reset(); }

    void set(double newBass, double newTreble) noexcept
    {
        bass = newBass;
        treble = newTreble;
        solve();
    }

    inline double process(double x) noexcept { return railClamp(stage.process(x)); }

private:
    void solve() noexcept
    {
        const double pot = 100.0e3;
        const double b = std::max(1.0e-6, std::min(1.0 - 1.0e-6, 1.0 - bass));
        const double t = std::max(1.0e-6, std::min(1.0 - 1.0e-6, 1.0 - treble));

        const Terminal bassIn = node(0), bassOut = node(1), bassWiper = node(2);
        const Terminal trebleIn = node(3), trebleOut = node(4), trebleWiper = node(5);
        const Terminal minus = virtualGround(6), out = opampOutput(6);

        Network<7, 5> net(fs);
        net.resistor(inputVoltage(), bassIn, 10.0e3);
        net.capacitor(bassIn, bassWiper, 22.0e-9);
        net.resistor(bassIn, bassWiper, b * pot);
        net.capacitor(bassOut, bassWiper, 22.0e-9);
        net.resistor(bassOut, bassWiper, (1.0 - b) * pot);
        net.resistor(bassOut, out, 10.0e3);
        net.resistor(bassWiper, minus, 10.0e3);

        net.capacitor(trebleIn, inputVoltage(), 10.0e-9);
        net.resistor(trebleIn, trebleWiper, t * pot);
        net.resistor(trebleOut, trebleWiper, (1.0 - t) * pot);
        net.capacitor(trebleOut, out, 10.0e-9);
        net.resistor(trebleWiper, minus, 4.7e3);

        net.resistor(out, minus, 1.0e6);
        net.capacitor(out, minus, 47.0e-12);
        net.solve(out, stage);
    }

    LinearStage<5> stage;
    double fs = 48000.0, bass = 0.5, treble = 0.5;
};

// IC5_D and IC6_A: one mid band each, the frequency set by the switched capacitor.
// InputCap adds the 2.2 uF coupling capacitor in front of the low-mid stage.
template <bool InputCap>
class MidBand
{
public:
    void prepare(double sampleRate) noexcept { fs = sampleRate; solve(); reset(); }
    void reset() noexcept { stage.reset(); }

    void set(double newGain, double newFarads) noexcept
    {
        gain = newGain;
        farads = newFarads;
        solve();
    }

    inline double process(double x) noexcept { return railClamp(stage.process(x)); }

private:
    enum { kCaps = InputCap ? 3 : 2, kUnknowns = InputCap ? 5 : 4 };

    void solve() noexcept
    {
        const double pot = 100.0e3;
        const double g = std::max(1.0e-6, std::min(1.0 - 1.0e-6, 1.0 - gain));

        const Terminal potIn = node(0), potOut = node(1), wiper = node(2);
        const Terminal minus = virtualGround(3), out = opampOutput(3);
        const Terminal in = InputCap ? node(kUnknowns - 1) : inputVoltage();

        Network<kUnknowns, kCaps> net(fs);
        net.capacitor(potIn, potOut, 10.0 * farads);
        net.capacitor(wiper, minus, farads, 6.8e3);
        if (InputCap)
            net.capacitor(inputVoltage(), in, 2.2e-6);
        net.resistor(in, potIn, 2.2e3);
        net.resistor(potIn, wiper, g * pot);
        net.resistor(potOut, wiper, (1.0 - g) * pot);
        net.resistor(potOut, out, 2.2e3);
        net.resistor(in, minus, 220.0e3);
        net.resistor(out, minus, 220.0e3);
        net.solve(out, stage);
    }

    LinearStage<kCaps> stage;
    double fs = 48000.0, gain = 0.5, farads = 2.2e-9;
};

// MASTER and the output buffer.
class MasterOut
{
public:
    void prepare(double sampleRate) noexcept
    {
        in.set(sampleRate, 2.2e-6, 100.0e3);
        out.set(sampleRate, 2.2e-6, 100.0e3);
        reset();
    }

    void reset() noexcept { in.reset(); out.reset(); gain.finish(); }

    void setMaster(double knob) noexcept
    {
        static const Point taper[4] = {
            { 0.0, 0.0 }, { 0.331781, 0.056905 }, { 0.659183, 0.177468 }, { 1.0, 1.0 },
        };
        gain.set(interpolate(taper, knob));
    }

    inline double process(double x) noexcept { return out.process(railClamp(in.process(x) * gain.next())); }

private:
    CouplingCap in, out;
    Glide gain;
};

} // namespace b7k
