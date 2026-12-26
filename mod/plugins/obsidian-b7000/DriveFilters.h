// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// The linear stages around the clipper, in signal order:
// TrebleAttack (ATTACK switch), DriveStage (DRIVE pot), then after the clipper
// RecoveryFilter (bridged-T) and the two Sallen-Key low-passes.
#pragma once

#include <cmath>

#include "Circuit.h"
#include "JfetStage.h"

namespace b7k {

// The RC ladder between the JFET and the drive op-amp. ATTACK moves the output tap and
// swaps one leg of the ladder. Component values are the original's fitted set.
class TrebleAttack
{
public:
    enum Position { kFlat, kBoost, kCut };

    void prepare(double sampleRate) noexcept
    {
        for (int i = 0; i < 3; ++i)
            solve(sampleRate, i);
        select(position);
        stage.reset();
    }

    void reset() noexcept { stage.reset(); }

    void select(int newPosition) noexcept
    {
        if (newPosition != position)
            stage.s[0] = 0.0;   // the switched leg's capacitor is a different one
        position = newPosition;
        const LinearStage<5>& from = solved[position];
        for (int i = 0; i < 5; ++i)
        {
            for (int j = 0; j < 5; ++j)
                stage.A[i][j] = from.A[i][j];
            stage.B[i] = from.B[i];
            stage.C[i] = from.C[i];
        }
        stage.D = from.D;
    }

    inline double process(double current) noexcept { return stage.process(current); }

private:
    void solve(double sampleRate, int pos) noexcept
    {
        struct Leg { double top, bottom, cap, damping; };
        const double a = 392663.0, b = 420440.0, c = 77481.0, d = 163933.0;
        const Leg legs[3] = {
            { a + b,     c + d,     7.95747e-9,                15372.9 },   // flat
            { a,         b + c + d, 7.95747e-9 + 1.00053e-10,  7055.36 },   // boost
            { a + b + c, d,         7.95747e-9 + 3.19622e-10,  118.022 },   // cut
        };
        const Leg& leg = legs[pos];

        // The JFET's output impedance is part of the ladder.
        const double ro = 200.0e3;
        const double rp = ro * JfetStage::transconductance() * JfetStage::sourceResistor();
        const double cp = JfetStage::sourceResistor() * JfetStage::sourceCap() / rp;

        enum { kDrain, kSource, kMix, kTap, kLadder1, kLadder2, kOut };
        Network<7, 5> net(sampleRate);
        net.inputCurrent(node(kDrain));
        net.capacitor(node(kDrain), node(kLadder1), leg.cap, leg.damping);   // C5, state 0
        net.capacitor(node(kLadder1), node(kLadder2), 1.28153e-8);           // C9
        net.capacitor(node(kLadder2), node(kMix), 1.39228e-9);               // C6
        net.capacitor(node(kTap), node(kOut), 755.764e-12);                  // C7
        net.capacitor(node(kSource), ground(), cp);
        net.resistor(node(kDrain), node(kSource), ro);
        net.resistor(node(kSource), ground(), rp);
        net.resistor(node(kDrain), ground(), 1.0e6);
        net.resistor(node(kDrain), node(kMix), 1.64563e6);                   // R7
        net.resistor(node(kMix), node(kTap), leg.top);
        net.resistor(node(kTap), ground(), leg.bottom);
        net.resistor(node(kLadder1), ground(), 27131.0);                     // R12
        net.resistor(node(kLadder2), ground(), 48500.9);                     // R14
        net.resistor(node(kOut), ground(), 1.0e6);                           // R13
        net.solve(node(kOut), solved[pos]);
    }

    LinearStage<5> stage, solved[3];
    int position = kFlat;
};

// IC2_A: non-inverting gain, 4x to 78x. DRIVE is the resistance to ground.
class DriveStage
{
public:
    void prepare(double sampleRate) noexcept
    {
        g = 47.0e-12 * 2.0 * sampleRate;
        feedback = 1.0 / (1.0 / 330.0e3 + g);
        reset();
    }

    void reset() noexcept { s = 0.0; toGround.finish(); }

    void setDrive(double knob) noexcept
    {
        const double pot = knob >= 1.0 ? 0.0 : 100.0e3 * std::pow(1.0 - knob, 1.98);
        toGround.set(1.0 / (3.3e3 + pot + 1.0e3));
    }

    inline double process(double x) noexcept
    {
        const double across = (x * toGround.next() + s) * feedback;
        s = 2.0 * g * across - s;
        return railClamp(x + across);
    }

private:
    double g = 0.0, feedback = 0.0, s = 0.0;
    Glide toGround;
};

// IC2_B and the bridged-T notch behind the clipper.
class RecoveryFilter
{
public:
    void prepare(double sampleRate) noexcept
    {
        enum { kMid, kOut };
        Network<2, 2> net(sampleRate);
        net.capacitor(node(kMid), ground(), 22.0e-9);
        net.capacitor(inputVoltage(), node(kOut), 680.0e-12);
        net.resistor(inputVoltage(), node(kMid), 100.0e3);
        net.resistor(node(kMid), node(kOut), 33.0e3);
        net.solve(node(kOut), stage);
        reset();
    }

    void reset() noexcept { stage.reset(); }
    inline double process(double x) noexcept { return stage.process(railClamp(x)); }

private:
    LinearStage<2> stage;
};

// Unity-gain Sallen-Key low-pass (IC4_B, IC4_A).
class SallenKey
{
public:
    void prepare(double sampleRate, double r1, double r2, double c1, double c2) noexcept
    {
        enum { kX, kY };
        Network<2, 2> net(sampleRate);
        net.resistor(inputVoltage(), node(kX), r1);
        net.resistor(node(kX), node(kY), r2);
        net.capacitor(node(kX), opampOutput(kY), c1);
        net.capacitor(node(kY), ground(), c2);
        net.solve(node(kY), stage);
        reset();
    }

    void reset() noexcept { stage.reset(); }
    inline double process(double x) noexcept { return railClamp(stage.process(x)); }

private:
    LinearStage<2> stage;
};

} // namespace b7k
