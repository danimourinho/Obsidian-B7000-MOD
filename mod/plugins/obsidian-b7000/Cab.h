// Obsidian B7000 for MOD (AGPL-3.0). Not part of the original pedal.
// The speaker cabinet: plays the sound through an impulse response with no added delay. The first
// 64 taps are a plain FIR; the rest is done in blocks of 64 by FFT, which costs about a tenth of
// one long FIR.
#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <memory>
#include <vector>

namespace b7k {

enum { kCabBlock = 64, kCabBins = kCabBlock + 1, kCabMaxParts = 128 };

// 128-point complex FFT (Stockham radix-2). The inverse is the same call with re and im swapped.
class CabFft
{
public:
    enum { kSize = 2 * kCabBlock };

    CabFft()
    {
        for (int i = 0; i < kSize / 2; ++i)
        {
            const double angle = -2.0 * 3.14159265358979323846 * i / kSize;
            cosine[i] = (float) std::cos(angle);
            sine[i]   = (float) std::sin(angle);
        }
    }

    void run(float* re, float* im) const noexcept
    {
        float re2[kSize], im2[kSize];
        float *xr = re, *xi = im, *yr = re2, *yi = im2;
        for (int half = kSize / 2, stride = 1; half >= 1; half /= 2, stride *= 2)
        {
            for (int p = 0; p < half; ++p)
                butterflies(xr + stride * p, xi + stride * p, yr + stride * 2 * p, yi + stride * 2 * p,
                            stride * half, stride, cosine[p * stride], sine[p * stride]);
            std::swap(xr, yr);
            std::swap(xi, yi);
        }
        // seven passes, so the result is in the scratch arrays
        std::memcpy(re, xr, sizeof(re2));
        std::memcpy(im, xi, sizeof(im2));
    }

private:
    static void butterflies(const float* __restrict xr, const float* __restrict xi, float* __restrict yr,
                            float* __restrict yi, int apart, int count, float c, float s) noexcept
    {
        for (int q = 0; q < count; ++q)
        {
            const float ar = xr[q], ai = xi[q], br = xr[q + apart], bi = xi[q + apart];
            const float dr = ar - br, di = ai - bi;
            yr[q] = ar + br;
            yi[q] = ai + bi;
            yr[q + count] = dr * c - di * s;
            yi[q + count] = dr * s + di * c;
        }
    }

    float cosine[kSize / 2], sine[kSize / 2];
};

// An impulse response, ready to play. Built away from the audio thread.
struct CabKernel
{
    explicit CabKernel(const std::vector<float>& taps)
        : parts(std::min((int) kCabMaxParts, ((int) taps.size() + kCabBlock - 1) / kCabBlock)),
          re(parts * kCabBins), im(parts * kCabBins)
    {
        const CabFft fft;
        for (int n = 0; n < kCabBlock; ++n)
            head[kCabBlock - 1 - n] = n < (int) taps.size() ? taps[n] : 0.0f;
        for (int p = 1; p < parts; ++p)
        {
            float r[CabFft::kSize] = {}, i[CabFft::kSize] = {};
            const int first = p * kCabBlock;
            const int count = std::min((int) kCabBlock, (int) taps.size() - first);
            for (int n = 0; n < count; ++n)
                r[n] = taps[first + n] * (1.0f / CabFft::kSize);
            fft.run(r, i);
            std::copy(r, r + kCabBins, &re[p * kCabBins]);
            std::copy(i, i + kCabBins, &im[p * kCabBins]);
        }
    }

    bool empty() const noexcept { return parts == 0; }

    int parts;                    // 64 taps each; the first is `head`
    float head[kCabBlock];        // reversed
    std::vector<float> re, im;    // spectrum of each later part
    CabKernel* next = nullptr;    // list of kernels waiting to be freed
};

// load() may be called from any one thread at a time while another runs process().
class Cab
{
public:
    Cab() { reset(); }

    ~Cab()
    {
        delete incoming.load();
        freeRetired();
        if (playing != loaded)
            delete playing;
        if (target != loaded && target != playing)
            delete target;
        delete loaded;
    }

    // Hands over a new response; an empty one means no cabinet. Not for the audio thread.
    void load(std::unique_ptr<CabKernel> kernel)
    {
        freeRetired();
        delete incoming.exchange(kernel.release());
    }

    // Audio thread, before the first block: forget the past and start without a fade.
    void start(bool on) noexcept
    {
        finishFade();
        takeIncoming();
        playing = target = wanted(on);
        reset();
    }

    void process(float* x, int samples, bool on) noexcept
    {
        while (samples > 0)
        {
            if (position == 0)
                startBlock(on);
            const int n = std::min(samples, kCabBlock - position);
            if (playing != nullptr || target != nullptr)
                render(x, n);
            else if (loaded != nullptr)
                std::memcpy(input + kCabBlock + position, x, sizeof(float) * n);
            x += n;
            samples -= n;
            position += n;
            if (position == kCabBlock)
                finishBlock();
        }
    }

private:
    enum { kFadeBlocks = 8 };   // 11 ms at 48 kHz

    void reset() noexcept
    {
        std::memset(input, 0, sizeof(input));
        std::memset(pastRe, 0, sizeof(pastRe));
        std::memset(pastIm, 0, sizeof(pastIm));
        position = newest = fade = 0;
    }

    CabKernel* wanted(bool on) const noexcept { return on && loaded != nullptr && ! loaded->empty() ? loaded : nullptr; }

    void startBlock(bool on) noexcept
    {
        if (playing == target)   // not in the middle of a fade
        {
            takeIncoming();
            target = wanted(on);
            fade = 0;
        }
        if (playing != nullptr)
            computeTail(*playing, playingTail);
        if (target != nullptr && target != playing)
            computeTail(*target, targetTail);
    }

    void render(float* x, int samples) noexcept
    {
        float* const in = input + kCabBlock + position;
        std::memcpy(in, x, sizeof(float) * samples);
        for (int n = 0; n < samples; ++n)
        {
            const float* const recent = in + n - (kCabBlock - 1);
            float y = playing != nullptr ? fir(*playing, recent) + playingTail[position + n] : in[n];
            if (playing != target)
            {
                const float z = target != nullptr ? fir(*target, recent) + targetTail[position + n] : in[n];
                y += (z - y) * (float) (fade * kCabBlock + position + n + 1) * (1.0f / (kFadeBlocks * kCabBlock));
            }
            x[n] = y;
        }
    }

    void finishBlock() noexcept
    {
        position = 0;
        if (loaded != nullptr)   // also while switched off, so switching on has a past to play
        {
            newest = (newest + 1) % kCabMaxParts;
            float re[CabFft::kSize], im[CabFft::kSize] = {};
            std::memcpy(re, input, sizeof(re));
            fft.run(re, im);
            std::memcpy(pastRe[newest], re, sizeof(pastRe[0]));
            std::memcpy(pastIm[newest], im, sizeof(pastIm[0]));
            std::memcpy(input, input + kCabBlock, sizeof(float) * kCabBlock);
        }
        if (playing != target && ++fade == kFadeBlocks)
            finishFade();
    }

    void finishFade() noexcept
    {
        CabKernel* const old = playing;
        playing = target;
        if (old != nullptr && old != playing && old != loaded)
            retire(old);
    }

    // Everything from tap 64 on, for the block about to start.
    void computeTail(const CabKernel& kernel, float* tail) noexcept
    {
        float re[CabFft::kSize] = {}, im[CabFft::kSize] = {};
        for (int p = 1; p < kernel.parts; ++p)
        {
            const int past = (newest - (p - 1) + kCabMaxParts) % kCabMaxParts;
            accumulate(pastRe[past], pastIm[past], &kernel.re[p * kCabBins], &kernel.im[p * kCabBins], re, im);
        }
        for (int i = 1; i < kCabBlock; ++i)   // the output is real
        {
            re[CabFft::kSize - i] = re[i];
            im[CabFft::kSize - i] = -im[i];
        }
        fft.run(im, re);   // inverse
        std::memcpy(tail, re + kCabBlock, sizeof(float) * kCabBlock);
    }

    static void accumulate(const float* __restrict ar, const float* __restrict ai, const float* __restrict br,
                           const float* __restrict bi, float* __restrict re, float* __restrict im) noexcept
    {
        for (int i = 0; i < kCabBins; ++i)
        {
            re[i] += ar[i] * br[i] - ai[i] * bi[i];
            im[i] += ar[i] * bi[i] + ai[i] * br[i];
        }
    }

    static float fir(const CabKernel& kernel, const float* recent) noexcept
    {
        float sum = 0.0f;
        for (int k = 0; k < kCabBlock; ++k)
            sum += kernel.head[k] * recent[k];
        return sum;
    }

    // --- handing kernels between threads: nothing is allocated or freed on the audio thread
    void takeIncoming() noexcept
    {
        CabKernel* const kernel = incoming.exchange(nullptr);
        if (kernel == nullptr)
            return;
        CabKernel* const old = loaded;
        loaded = kernel;
        if (old != nullptr && old != playing)
            retire(old);
    }

    void retire(CabKernel* kernel) noexcept
    {
        kernel->next = retired.load();
        while (! retired.compare_exchange_weak(kernel->next, kernel)) {}
    }

    void freeRetired()
    {
        for (CabKernel* kernel = retired.exchange(nullptr); kernel != nullptr;)
        {
            CabKernel* const next = kernel->next;
            delete kernel;
            kernel = next;
        }
    }

    std::atomic<CabKernel*> incoming{nullptr}, retired{nullptr};
    CabKernel* loaded = nullptr;    // the current file
    CabKernel* playing = nullptr;   // what is heard; null is the plain sound
    CabKernel* target = nullptr;    // what it is fading to

    CabFft fft;
    float input[2 * kCabBlock];     // the last block and the one being filled
    float pastRe[kCabMaxParts][kCabBins], pastIm[kCabMaxParts][kCabBins];   // spectra of past input
    float playingTail[kCabBlock] = {}, targetTail[kCabBlock] = {};
    int position = 0, newest = 0, fade = 0;
};

} // namespace b7k
