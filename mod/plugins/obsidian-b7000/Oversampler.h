// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// 2x and 4x oversampling around the overdrive, with linear-phase half-band filters: flat to
// 18 kHz, images and aliases more than 90 dB down. Linear phase so the clean signal lines up with
// a plain delay when BLEND mixes the two.
#pragma once

#include <cstring>

namespace b7k {

enum { kMaxBlock = 64 };   // base-rate samples per pass

// A fixed delay on a block of samples.
template <int MaxDelay, int MaxSamples>
class BlockDelay
{
public:
    void reset() noexcept { std::memset(buffer, 0, sizeof(buffer)); }

    void process(const float* in, float* out, int samples, int delay) noexcept
    {
        std::memcpy(buffer + MaxDelay, in, sizeof(float) * samples);
        std::memcpy(out, buffer + MaxDelay - delay, sizeof(float) * samples);
        std::memmove(buffer, buffer + samples, sizeof(float) * MaxDelay);
    }

private:
    float buffer[MaxDelay + MaxSamples] = {};
};

// One doubling. A half-band filter is zero at every other tap except the centre, so each
// direction is one short FIR on one sample phase and a pure delay on the other.
// Taps: the number of non-zero side taps; round trip delay = Taps - 1 samples at the lower rate.
template <int Taps, int MaxSamples>
class HalfBand
{
public:
    enum { kDelay = Taps - 1 };

    explicit HalfBand(const float (&half)[Taps / 2]) noexcept
    {
        for (int i = 0; i < Taps / 2; ++i)
            taps[i] = taps[Taps - 1 - i] = half[i];
        reset();
    }

    void reset() noexcept
    {
        std::memset(upHistory, 0, sizeof(upHistory));
        std::memset(downHistory, 0, sizeof(downHistory));
        oddPhase.reset();
    }

    void up(const float* in, float* out, int samples) noexcept
    {
        std::memcpy(upHistory + Taps - 1, in, sizeof(float) * samples);
        for (int n = 0; n < samples; ++n)
        {
            out[2 * n]     = 2.0f * fir(upHistory + n);
            out[2 * n + 1] = upHistory[n + Taps / 2];
        }
        std::memmove(upHistory, upHistory + samples, sizeof(float) * (Taps - 1));
    }

    void down(const float* in, float* out, int samples) noexcept
    {
        float odd[MaxSamples];
        for (int n = 0; n < samples; ++n)
        {
            downHistory[Taps - 1 + n] = in[2 * n];
            odd[n] = in[2 * n + 1];
        }
        oddPhase.process(odd, odd, samples, Taps / 2);
        for (int n = 0; n < samples; ++n)
            out[n] = fir(downHistory + n) + 0.5f * odd[n];
        std::memmove(downHistory, downHistory + samples, sizeof(float) * (Taps - 1));
    }

private:
    inline float fir(const float* x) const noexcept
    {
        float acc = 0.0f;
        for (int i = 0; i < Taps; ++i)
            acc += taps[i] * x[i];
        return acc;
    }

    float taps[Taps];
    float upHistory[Taps - 1 + MaxSamples];
    float downHistory[Taps - 1 + MaxSamples];
    BlockDelay<Taps / 2, MaxSamples> oddPhase;
};

class Oversampler
{
public:
    enum { kMaxFactor = 4, kMaxDelay = 27 };

    Oversampler() noexcept : first(firstTaps()), second(secondTaps()) {}

    void setFactor(int newFactor) noexcept
    {
        factor = newFactor;
        first.reset();
        second.reset();
        align.reset();
    }

    // Round trip, in base-rate samples.
    int delay() const noexcept { return factor == 1 ? 0 : (factor == 2 ? 23 : 27); }

    // Runs `stage(sample)` on every oversampled sample.
    template <class Stage>
    void process(const float* in, float* out, int samples, Stage& stage) noexcept
    {
        if (factor == 1)
        {
            for (int n = 0; n < samples; ++n)
                out[n] = (float) stage((double) in[n]);
            return;
        }

        float x2[kMaxBlock * 2];
        first.up(in, x2, samples);
        if (factor == 2)
        {
            for (int n = 0; n < samples * 2; ++n)
                x2[n] = (float) stage((double) x2[n]);
        }
        else
        {
            float x4[kMaxBlock * 4];
            second.up(x2, x4, samples * 2);
            for (int n = 0; n < samples * 4; ++n)
                x4[n] = (float) stage((double) x4[n]);
            second.down(x4, x2, samples * 2);
            align.process(x2, x2, samples * 2, 1);   // 7 + 1 samples at 2x = 4 whole samples
        }
        first.down(x2, out, samples);
    }

private:
    typedef HalfBand<24, kMaxBlock> First;
    typedef HalfBand<8, kMaxBlock * 2> Second;

    static const float (&firstTaps())[12]
    {
        static const float taps[12] = {
            -5.3630683e-05f, 2.2749936e-04f, -6.6764429e-04f, 1.5978755e-03f, -3.3430229e-03f, 6.3517275e-03f,
            -1.1249936e-02f, 1.8997185e-02f, -3.1377860e-02f, 5.2778597e-02f, -9.9220061e-02f, 3.1595373e-01f,
        };
        return taps;
    }

    static const float (&secondTaps())[4]
    {
        static const float taps[4] = { -2.2674933e-03f, 1.6270081e-02f, -6.6699835e-02f, 3.0268746e-01f };
        return taps;
    }

    First first;
    Second second;
    BlockDelay<1, kMaxBlock * 2> align;
    int factor = 1;
};

} // namespace b7k
