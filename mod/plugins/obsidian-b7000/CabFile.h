// Obsidian B7000 for MOD (AGPL-3.0). Not part of the original pedal.
// Reads a cabinet impulse response from a WAV file and gets it ready to play: first channel,
// silence before the sound removed, converted to the unit's sample rate, at most 85 ms, and set to
// the same loudness as no cabinet at all. Never called on the audio thread.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>
#include <vector>

#include "Cab.h"
#include "Finite.h"

namespace b7k {

struct WavData
{
    double sampleRate = 0.0;
    std::vector<float> samples;   // first channel
};

class WavReader
{
public:
    // False if the file is missing, damaged or not PCM / float WAV.
    static bool read(const char* path, double maxSeconds, WavData& out)
    {
        const std::unique_ptr<std::FILE, int (*)(std::FILE*)> file(std::fopen(path, "rb"), std::fclose);
        uint8_t riff[12];
        if (! file || std::fread(riff, 1, 12, file.get()) != 12
            || std::memcmp(riff, "RIFF", 4) != 0 || std::memcmp(riff + 8, "WAVE", 4) != 0)
            return false;

        Format format;
        uint8_t head[8];
        while (std::fread(head, 1, 8, file.get()) == 8)
        {
            const uint32_t size = u32(head + 4);
            if (std::memcmp(head, "data", 4) == 0)
                return format.valid() && readSamples(file.get(), size, format, maxSeconds, out);

            uint32_t used = 0;
            if (std::memcmp(head, "fmt ", 4) == 0)
            {
                uint8_t chunk[40] = {};
                used = std::min(size, (uint32_t) sizeof(chunk));
                if (used < 16 || std::fread(chunk, 1, used, file.get()) != used)
                    return false;
                format = Format(chunk);
            }
            const long rest = (long) (size - used) + (long) (size & 1);
            if (size > 0x7ffffff0u || std::fseek(file.get(), rest, SEEK_CUR) != 0)
                return false;
        }
        return false;
    }

private:
    static uint32_t u16(const uint8_t* p) { return p[0] | (uint32_t) p[1] << 8; }
    static uint32_t u32(const uint8_t* p) { return u16(p) | u16(p + 2) << 16; }

    struct Format
    {
        uint32_t kind = 0, channels = 0, rate = 0, frameBytes = 0, bits = 0;

        Format() {}
        explicit Format(const uint8_t* c)
            : kind(u16(c)), channels(u16(c + 2)), rate(u32(c + 4)), frameBytes(u16(c + 12)), bits(u16(c + 14))
        {
            if (kind == 0xfffe)   // "extensible": the real kind is further on
                kind = u16(c + 24);
        }

        bool valid() const
        {
            const bool pcm = kind == 1 && (bits == 16 || bits == 24 || bits == 32);
            const bool real = kind == 3 && (bits == 32 || bits == 64);
            return (pcm || real) && channels > 0 && rate >= 8000 && rate <= 384000 && frameBytes == channels * bits / 8;
        }

        float sample(const uint8_t* p) const
        {
            if (kind == 1)   // left-aligned in 32 bits
            {
                uint32_t v = 0;
                for (uint32_t i = 0; i < bits / 8; ++i)
                    v |= (uint32_t) p[i] << (32 - bits + 8 * i);
                return (float) ((double) (int32_t) v / 2147483648.0);
            }
            if (bits == 32)
            {
                float v;
                std::memcpy(&v, p, 4);
                return v;
            }
            double v;
            std::memcpy(&v, p, 8);
            return (float) v;
        }
    };

    static bool readSamples(std::FILE* file, uint32_t size, const Format& format, double maxSeconds, WavData& out)
    {
        const size_t frames = std::min((size_t) (size / format.frameBytes), (size_t) (maxSeconds * format.rate));
        std::vector<uint8_t> frame(format.frameBytes);
        out.sampleRate = format.rate;
        out.samples.clear();
        out.samples.reserve(frames);
        for (size_t i = 0; i < frames && std::fread(frame.data(), 1, frame.size(), file) == frame.size(); ++i)
        {
            const float v = format.sample(frame.data());
            if (! isFinite(v) || std::fabs(v) > 1.0e6f)
                return false;
            out.samples.push_back(v);
        }
        return ! out.samples.empty();
    }
};

class CabFile
{
public:
    // Always returns a kernel; an empty one if the path is empty or the file can't be used.
    static std::unique_ptr<CabKernel> load(const char* path, double sampleRate)
    {
        WavData wav;
        std::vector<float> taps;
        if (path != nullptr && path[0] != '\0' && WavReader::read(path, kReadSeconds, wav))
        {
            taps = resample(trimStart(wav.samples), wav.sampleRate, sampleRate);
            shorten(taps, sampleRate);
            if (! matchLoudness(taps, sampleRate))
                taps.clear();
        }
        return std::unique_ptr<CabKernel>(new CabKernel(taps));
    }

private:
    static constexpr double kReadSeconds = 1.0, kPlaySeconds = 0.0853, kPi = 3.14159265358979323846;

    // Silence before the sound would only delay it. Quiet means 60 dB below the peak.
    static std::vector<float> trimStart(const std::vector<float>& x)
    {
        float peak = 0.0f;
        for (float v : x)
            peak = std::max(peak, std::fabs(v));
        size_t first = 0;
        while (first < x.size() && std::fabs(x[first]) < 0.001f * peak)
            ++first;
        first -= std::min(first, (size_t) 8);
        return std::vector<float>(x.begin() + first, x.end());
    }

    // Windowed sinc, 32 zero crossings a side.
    static std::vector<float> resample(const std::vector<float>& x, double from, double to)
    {
        if (from == to)
            return x;
        const double step = from / to, cutoff = std::min(1.0, to / from) * 0.97;
        const double reach = 32.0 / cutoff;
        const long length = (long) x.size();
        std::vector<float> y((size_t) std::ceil(std::min(length / from, 1.5 * kPlaySeconds) * to));
        for (size_t n = 0; n < y.size(); ++n)
        {
            const double at = n * step;
            const long first = std::max(0L, (long) std::ceil(at - reach));
            const long last = std::min(length - 1, (long) std::floor(at + reach));
            double sum = 0.0;
            for (long k = first; k <= last; ++k)
            {
                const double d = at - (double) k, a = kPi * cutoff * d;
                const double window = 0.42 + 0.5 * std::cos(kPi * d / reach) + 0.08 * std::cos(2.0 * kPi * d / reach);
                sum += x[k] * window * (std::fabs(a) < 1.0e-9 ? 1.0 : std::sin(a) / a);
            }
            y[n] = (float) (sum * cutoff);
        }
        return y;
    }

    // A longer response is faded out over the last eighth of what is kept.
    static void shorten(std::vector<float>& taps, double sampleRate)
    {
        const size_t most = std::min((size_t) (kCabMaxParts * kCabBlock), (size_t) (kPlaySeconds * sampleRate));
        if (taps.size() <= most)
            return;
        taps.resize(most);
        const size_t fade = most / 8;
        for (size_t i = 0; i < fade; ++i)
            taps[most - 1 - i] *= (float) (0.5 - 0.5 * std::cos(kPi * (i + 0.5) / fade));
    }

    // Unity power for pink noise from 40 Hz to 5 kHz, where a bass lives.
    static bool matchLoudness(std::vector<float>& taps, double sampleRate)
    {
        const int points = 96;
        double power = 0.0;
        for (int i = 0; i < points; ++i)
        {
            const double w = 2.0 * kPi * 40.0 * std::pow(125.0, (i + 0.5) / points) / sampleRate;
            double re = 0.0, im = 0.0;
            for (size_t n = 0; n < taps.size(); ++n)
            {
                re += taps[n] * std::cos(w * n);
                im += taps[n] * std::sin(w * n);
            }
            power += (re * re + im * im) / points;
        }
        if (power < 1.0e-12)
            return false;
        const float gain = (float) (1.0 / std::sqrt(power));
        for (float& tap : taps)
            tap *= gain;
        return true;
    }
};

} // namespace b7k
