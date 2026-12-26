// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// The plugin around the pedal: controls, input and output trims, speaker cabinet, bypass.
#include "DistrhoPlugin.hpp"
#include "extra/Mutex.hpp"
#include "extra/ScopedDenormalDisable.hpp"

#include <cmath>
#include <cstring>

#include "CabFile.h"
#include "Finite.h"
#include "PedalChain.h"

START_NAMESPACE_DISTRHO

namespace {

// Digital full scale in circuit volts, and the gain that brings the pedal's output back.
const double kInputVolts = 0.90;
const double kOutputMakeup = 4.3297;

inline float dbToGain(float db) { return std::pow(10.0f, db * 0.05f); }

// Straight line to a new target over a fixed time, landing exactly on it.
class Ramp
{
public:
    void prepare(double sampleRate, double seconds) { length = std::max(1, (int) (sampleRate * seconds)); }
    void snap(float v) { value = target = v; left = 0; }

    void setTarget(float v)
    {
        if (v == target)
            return;
        target = v;
        left = length;
        step = (target - value) / (float) length;
    }

    float advance(int samples)
    {
        if (left > samples) { value += step * (float) samples; left -= samples; }
        else                { value = target; left = 0; }
        return value;
    }

private:
    float value = 0.0f, target = 0.0f, step = 0.0f;
    int length = 1, left = 0;
};

// A knob eases into its new position: the EQ pots react most near their end stops, so it
// should arrive there slowly.
class KnobGlide
{
public:
    void prepare(double sampleRate, double seconds) { rate = (float) (-1.0 / (sampleRate * seconds)); }
    void snap(float v) { value = target = v; }
    void setTarget(float v) { target = v; }

    float advance(int samples)
    {
        if (value != target)
        {
            value = target + (value - target) * std::exp(rate * (float) samples);
            if (std::fabs(value - target) < 1.0e-4f)
                value = target;
        }
        return value;
    }

private:
    float value = 0.0f, target = 0.0f, rate = 0.0f;
};

struct KnobInfo { const char* name; const char* symbol; };

const KnobInfo kKnobs[8] = {
    { "Master", "master" },   { "Blend", "blend" },     { "Level", "level" },   { "Drive", "drive" },
    { "Bass", "bass" },       { "Lo Mids", "lo_mids" }, { "Hi Mids", "hi_mids" }, { "Treble", "treble" },
};

struct ChoiceInfo { const char* name; const char* symbol; int def; const char* labels[3]; };

const ChoiceInfo kChoices[4] = {
    { "Attack", "attack", 0, { "Flat", "Boost", "Cut" } },
    { "Grunt", "grunt", 0, { "Boost", "Cut", "Flat" } },
    { "Lo Mid Freq", "lo_mid_freq", 2, { "250 Hz", "500 Hz", "1 kHz" } },
    { "Hi Mid Freq", "hi_mid_freq", 2, { "750 Hz", "1.5 kHz", "3 kHz" } },
};

const ChoiceInfo kOversamplingInfo =
    { "Oversampling", "oversampling", 1, { "1x (lightest)", "2x (normal)", "4x (finest)" } };

} // namespace

class ObsidianPlugin : public Plugin
{
public:
    ObsidianPlugin()
        : Plugin(kParameterCount, 0, kStateCount)
    {
        for (int i = 0; i < 8; ++i)
            fParams[kMaster + i] = 5.0f;
        for (int i = 0; i < 4; ++i)
            fParams[kAttack + i] = (float) kChoices[i].def;
        fParams[kDistortion] = 1.0f;
        fParams[kInput] = 0.0f;
        fParams[kOutput] = 0.0f;
        fParams[kOversampling] = 1.0f;
        fParams[kCab] = 1.0f;
        fParams[kBypass] = 0.0f;
    }

protected:
    const char* getLabel()       const override { return "ObsidianB7000"; }
    const char* getDescription() const override
    {
        return "Bass overdrive and preamp, modelled from the circuit. "
               "Unofficial MOD port of Obsidian-B7000 by Leigh Pierce. "
               "Ported by HLG Audio Labs.";
    }
    const char* getMaker()       const override { return DISTRHO_PLUGIN_BRAND; }
    const char* getHomePage()    const override { return "https://github.com/tehguitarist/Obsidian-B7000"; }
    const char* getLicense()     const override { return "AGPL-3.0-only"; }
    uint32_t    getVersion()     const override { return d_version(1, 2, 2); }   // = lv2:minorVersion 4, microVersion 2
    int64_t     getUniqueId()    const override { return d_cconst('O', 'b', '7', 'k'); }

    void initParameter(uint32_t index, Parameter& p) override
    {
        p.hints = kParameterIsAutomatable;
        if (index <= kTreble)
        {
            p.name = kKnobs[index].name;
            p.symbol = kKnobs[index].symbol;
            p.ranges.min = 0.0f; p.ranges.max = 10.0f; p.ranges.def = 5.0f;
        }
        else if (index <= kHiMidFreq)
        {
            initChoice(p, kChoices[index - kAttack]);
        }
        else if (index == kDistortion)
        {
            p.hints |= kParameterIsInteger | kParameterIsBoolean;
            p.name = "Distortion"; p.symbol = "distortion";
            p.ranges.min = 0.0f; p.ranges.max = 1.0f; p.ranges.def = 1.0f;
        }
        else if (index == kInput || index == kOutput)
        {
            p.name = index == kInput ? "Input" : "Output";
            p.symbol = index == kInput ? "input" : "output";
            p.unit = "dB";
            p.ranges.min = -18.0f; p.ranges.max = 18.0f; p.ranges.def = 0.0f;
        }
        else if (index == kOversampling)
        {
            initChoice(p, kOversamplingInfo);
        }
        else if (index == kCab)
        {
            p.hints |= kParameterIsInteger | kParameterIsBoolean;
            p.name = "Cab"; p.symbol = "cab";
            p.ranges.min = 0.0f; p.ranges.max = 1.0f; p.ranges.def = 1.0f;
        }
        else if (index == kBypass)
        {
            p.initDesignation(kParameterDesignationBypass);
        }
    }

    // The cabinet file. The host saves it with the pedalboard, and calls setState() away from the
    // audio thread.
    void initState(uint32_t index, State& state) override
    {
        if (index != kStateCabFile)
            return;
        state.hints = kStateIsFilenamePath;
        state.key = "cab_file";
        state.label = "Cab IR";
        state.description = "Impulse response of a speaker cabinet, as a WAV file";
#ifdef __MOD_DEVICES__
        state.fileTypes = "cabsim";
#endif
    }

    void setState(const char* key, const char* value) override
    {
        if (std::strcmp(key, "cab_file") != 0)
            return;
        const MutexLocker lock(fCabLoading);
        fCabPath = value;
        fCab.load(b7k::CabFile::load(value, getSampleRate()));
    }

    void sampleRateChanged(double sampleRate) override
    {
        const MutexLocker lock(fCabLoading);
        fCab.load(b7k::CabFile::load(fCabPath, sampleRate));
    }

    float getParameterValue(uint32_t i) const override { return i < kParameterCount ? fParams[i] : 0.0f; }
    void  setParameterValue(uint32_t i, float v) override { if (i < kParameterCount) fParams[i] = v; }

    void activate() override { fFirst = true; }

    void run(const float** inputs, float** outputs, uint32_t frames) override
    {
        const ScopedDenormalDisable noDenormals;
        if (fFirst)   // controls arrive with the first run(), so start from them
        {
            fFirst = false;
            start();
        }

        const int order = choice(kOversampling);
        if (order != fOrder)
        {
            fOrder = order;
            fChain.setOversampling(1 << order);
        }
        for (int i = 0; i < 8; ++i)
            fKnobs[i].setTarget(knob(i));
        fInGain.setTarget(inputGain());
        fOutGain.setTarget(outputGain());
        fDryMix.setTarget(dryMix());

        for (uint32_t done = 0; done < frames;)
        {
            const int n = std::min((int) (frames - done), (int) b7k::kMaxBlock);
            processBlock(inputs[0] + done, outputs[0] + done, n);
            done += n;
        }
    }

private:
    static void initChoice(Parameter& p, const ChoiceInfo& info)
    {
        p.hints |= kParameterIsInteger;
        p.name = info.name;
        p.symbol = info.symbol;
        p.ranges.min = 0.0f; p.ranges.max = 2.0f; p.ranges.def = (float) info.def;
        p.enumValues.count = 3;
        p.enumValues.restrictedMode = true;
        ParameterEnumerationValue* const values = new ParameterEnumerationValue[3];
        for (int i = 0; i < 3; ++i)
        {
            values[i].label = info.labels[i];
            values[i].value = (float) i;
        }
        p.enumValues.values = values;
    }

    // Port values, clamped: a host may send anything.
    float knob(int i) const       { return std::max(0.0f, std::min(1.0f, fParams[kMaster + i] * 0.1f)); }
    int   choice(int i) const     { return std::max(0, std::min(2, (int) (fParams[i] + 0.5f))); }
    float trim(int i) const       { return dbToGain(std::max(-18.0f, std::min(18.0f, fParams[i]))); }
    float inputGain() const       { return trim(kInput) * (float) kInputVolts; }
    float outputGain() const      { return trim(kOutput) * (float) (kOutputMakeup / kInputVolts); }
    float dryMix() const          { return fParams[kBypass] > 0.5f ? 1.0f : 0.0f; }

    bool  cabOn() const           { return fParams[kCab] > 0.5f; }

    void start()
    {
        const double sampleRate = getSampleRate();
        for (int i = 0; i < 8; ++i)
        {
            fKnobs[i].prepare(sampleRate, 0.015);
            fKnobs[i].snap(knob(i));
        }
        fInGain.prepare(sampleRate, 0.020);
        fInGain.snap(inputGain());
        fOutGain.prepare(sampleRate, 0.020);
        fOutGain.snap(outputGain());
        fDryMix.prepare(sampleRate, 0.010);
        fDryMix.snap(dryMix());
        fOrder = choice(kOversampling);
        fDryDelay.reset();
        fChain.prepare(sampleRate, 1 << fOrder, controls(0));
        fCab.start(cabOn());
    }

    b7k::Controls controls(int samples)
    {
        b7k::Controls c;
        c.master = fKnobs[kMaster].advance(samples);
        c.blend  = fKnobs[kBlend].advance(samples);
        c.level  = fKnobs[kLevel].advance(samples);
        c.drive  = fKnobs[kDrive].advance(samples);
        c.bass   = fKnobs[kBass].advance(samples);
        c.loMids = fKnobs[kLoMids].advance(samples);
        c.hiMids = fKnobs[kHiMids].advance(samples);
        c.treble = fKnobs[kTreble].advance(samples);
        c.attack     = choice(kAttack);
        c.grunt      = choice(kGrunt);
        c.loMidFreq  = choice(kLoMidFreq);
        c.hiMidFreq  = choice(kHiMidFreq);
        c.distortion = fParams[kDistortion] > 0.5f;
        return c;
    }

    void processBlock(const float* in, float* out, int samples)
    {
        float dry[b7k::kMaxBlock], wet[b7k::kMaxBlock];
        for (int n = 0; n < samples; ++n)
        {
            dry[n] = b7k::isFinite(in[n]) ? in[n] : 0.0f;
            wet[n] = dry[n] * fInGain.advance(1);
        }
        // The dry signal waits for the oversampling filters, so bypass fades without phasing.
        fDryDelay.process(dry, dry, samples, fChain.latency());

        fChain.setControls(controls(samples), samples);
        fChain.process(wet, samples);

        bool healthy = true;
        for (int n = 0; n < samples; ++n)
            healthy = healthy && b7k::isFinite(wet[n]);
        if (! healthy)
        {
            fChain.reset();
            std::memset(wet, 0, sizeof(wet));
        }
        fCab.process(wet, samples, cabOn());

        for (int n = 0; n < samples; ++n)
        {
            const float processed = wet[n] * fOutGain.advance(1);
            const float mix = fDryMix.advance(1);
            out[n] = mix >= 1.0f ? dry[n] : processed + mix * (dry[n] - processed);
        }
    }

    float fParams[kParameterCount];
    b7k::PedalChain fChain;
    b7k::BlockDelay<b7k::Oversampler::kMaxDelay, b7k::kMaxBlock> fDryDelay;
    b7k::Cab fCab;
    Mutex  fCabLoading;   // guards fCabPath and Cab::load(), never taken by the audio thread
    String fCabPath;
    KnobGlide fKnobs[8];
    Ramp fInGain, fOutGain, fDryMix;
    int  fOrder = 1;
    bool fFirst = true;

    DISTRHO_DECLARE_NON_COPYABLE_WITH_LEAK_DETECTOR(ObsidianPlugin)
};

Plugin* createPlugin() { return new ObsidianPlugin(); }

END_NAMESPACE_DISTRHO
