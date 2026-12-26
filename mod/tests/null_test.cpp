// Nulls the port against the original's own circuit code (its PedalChain.h), at 2x and 4x, over 60
// random knob and switch settings, half at a normal level and half far too hot. Both sides use the
// port's oversampling filters, so what is left is the circuit model alone.
//
//   git clone --recursive https://github.com/tehguitarist/Obsidian-B7000 original
//   g++ -O2 -std=c++17 -I original/src/dsp -I original/libs/chowdsp_wdf/include tests/null_test.cpp -o null_test
//   ./null_test        (last run: worst -111 dB)
#include "PedalChain.h"   // the original's
#define PedalChain PortChain
#include "../plugins/obsidian-b7000/PedalChain.h"
#undef PedalChain

#include <cmath>
#include <cstdio>
#include <memory>
#include <random>

struct OriginalOverdrive
{
    ::PedalChain& chain;
    double operator()(double x) { return chain.runOdSample(x); }
};

int main()
{
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> knob(0.0, 1.0);
    double worst = -999.0;

    for (int trial = 0; trial < 60; ++trial)
    {
        const int factor = trial % 2 ? 4 : 2;
        const double level = trial < 30 ? 0.3 : 2.5;

        b7k::Controls c;
        c.master = knob(rng); c.blend = knob(rng);  c.level = knob(rng);  c.drive = knob(rng);
        c.bass = knob(rng);   c.loMids = knob(rng); c.hiMids = knob(rng); c.treble = knob(rng);
        c.attack = rng() % 3; c.grunt = rng() % 3;  c.loMidFreq = rng() % 3; c.hiMidFreq = rng() % 3;

        ::PedalChain::Params p;   // the original's EQ knobs count down
        p.master = c.master;  p.blend = c.blend;        p.level = c.level;        p.drive = c.drive;
        p.lo = 1 - c.bass;    p.loMid = 1 - c.loMids;   p.hiMid = 1 - c.hiMids;   p.hi = 1 - c.treble;
        p.attackIdx = c.attack; p.gruntIdx = c.grunt;   p.loMidFreq = c.loMidFreq; p.hiMidFreq = c.hiMidFreq;

        auto original = std::make_unique<::PedalChain>();
        original->prepare(48000, 48000 * factor);
        original->setFitParams(FitParams {});
        original->applyParams(p);
        original->reset();
        OriginalOverdrive overdrive { *original };
        b7k::Oversampler oversampler;
        oversampler.setFactor(factor);
        b7k::BlockDelay<27, 64> delay;

        auto port = std::make_unique<b7k::PortChain>();
        port->prepare(48000, factor, c);

        double error = 0.0, total = 0.0;
        long k = 0;
        for (int block = 0; block < 1500; ++block)
        {
            float a[64], b[64], clean[64], driven[64];
            for (int n = 0; n < 64; ++n, ++k)
                a[n] = b[n] = (float) (level * (std::sin(k * .0072) + .4 * std::sin(k * .051) + .1 * std::sin(k * .61)));

            port->process(b, 64);

            for (int n = 0; n < 64; ++n)
                a[n] = (float) original->runInputBuffer(a[n]);
            oversampler.process(a, driven, 64, overdrive);
            delay.process(a, clean, 64, oversampler.delay());
            for (int n = 0; n < 64; ++n)
            {
                const double want = original->processPostBlend(clean[n], driven[n]);
                error += (want - b[n]) * (want - b[n]);
                total += want * want;
            }
        }
        worst = std::max(worst, 10.0 * std::log10(error / total));
    }
    std::printf("worst residual %.1f dB\n", worst);
    return worst < -100.0 ? 0 : 1;
}
