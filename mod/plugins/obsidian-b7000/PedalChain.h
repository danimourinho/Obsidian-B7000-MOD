// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// The whole pedal, one channel, in circuit volts:
//
//   in -> buffer -+-------------------- clean, delayed to match --------------+
//                 |                                                          |
//                 +-> [oversampled: JFET -> ATTACK ladder -> DRIVE -> clipper |
//                      (GRUNT) -> bridged-T -> voicing -> two low-passes] ----+-> LEVEL / BLEND
//
//   -> BASS + TREBLE -> LO MIDS -> HI MIDS -> MASTER -> out
#pragma once

#include <algorithm>

#include "Circuit.h"
#include "Clipper.h"
#include "DriveFilters.h"
#include "JfetStage.h"
#include "OutputStages.h"
#include "Oversampler.h"
#include "Voicing.h"

namespace b7k {

// Knobs are 0..1, clockwise is more. Switches are the plugin's own position numbers.
struct Controls
{
    double master = 0.5, blend = 0.5, level = 0.5, drive = 0.5;
    double bass = 0.5, loMids = 0.5, hiMids = 0.5, treble = 0.5;
    int attack = 0;       // flat, boost, cut
    int grunt = 0;        // boost, cut, flat
    int loMidFreq = 2;    // 250, 500, 1k
    int hiMidFreq = 2;    // 750, 1.5k, 3k
    bool distortion = true;
};

// A switch swaps parts of the circuit, which would click. So the old circuit keeps running
// beside the new one while the output crosses over: 20 ms for a switch, one block for each
// small move of an EQ knob.
class SwitchFade
{
public:
    void start(double samples) noexcept { step = 1.0 / samples; mix = 0.0; }
    void finish() noexcept { mix = 1.0; }
    bool active() const noexcept { return mix < 1.0; }
    void tick() noexcept { mix = std::min(1.0, mix + step); }
    double blend(double before, double after) const noexcept { return before + mix * (after - before); }

private:
    double mix = 1.0, step = 1.0;
};

template <class Stage>
struct Switched
{
    Stage now, before;

    void remember() noexcept { before = now; }

    inline double process(double x, const SwitchFade& fade) noexcept
    {
        const double y = now.process(x);
        return fade.active() ? fade.blend(before.process(x), y) : y;
    }
};

class PedalChain
{
public:
    void prepare(double sampleRate, int oversampling, const Controls& c) noexcept
    {
        baseRate = sampleRate;
        inputBuffer.set(baseRate, 100.0e-9, 1.0e6);
        toneCoupling.set(baseRate, 100.0e-9, 130.0e3);
        levelBlend.prepare(baseRate);
        makeup.now.prepare(baseRate);
        bassTreble.now.prepare(baseRate);
        loMid.now.prepare(baseRate);
        hiMid.now.prepare(baseRate);
        masterOut.prepare(baseRate);

        applyAll(c);
        setOversampling(oversampling);
        reset();
    }

    // 1, 2 or 4. Restarts the overdrive path (a gap of a few milliseconds).
    void setOversampling(int factor) noexcept
    {
        overdriveRate = baseRate * factor;
        jfet.prepare(overdriveRate);
        ladder.now.prepare(overdriveRate);
        drive.prepare(overdriveRate);
        clipper.now.prepare(overdriveRate, factor <= 2);   // the antialiased curve only pays off up to 2x
        setClipperCoupling();
        recovery.prepare(overdriveRate);
        notch.now.prepare(overdriveRate);
        tilt.prepare(overdriveRate);
        lowPass1.prepare(overdriveRate, 10.0e3, 22.0e3, 1.0e-9, 1.0e-9);
        lowPass2.prepare(overdriveRate, 22.0e3, 47.0e3, 2.2e-9, 1.0e-9);
        oversampler.setFactor(factor);
        cleanDelay.reset();
        finishFades();
    }

    int latency() const noexcept { return oversampler.delay(); }

    void reset() noexcept
    {
        inputBuffer.reset();
        jfet.reset();
        ladder.now.reset();
        drive.reset();
        clipper.now.reset();
        clipperCoupling.now.reset();
        recovery.reset();
        notch.now.reset();
        tilt.reset();
        lowPass1.reset();
        lowPass2.reset();
        cleanDelay.reset();
        levelBlend.reset();
        makeup.now.reset();
        toneCoupling.reset();
        bassTreble.now.reset();
        loMid.now.reset();
        hiMid.now.reset();
        masterOut.reset();
        finishFades();
    }

    // Call before each block of `samples`; only what moved is recalculated.
    void setControls(const Controls& c, int samples) noexcept
    {
        if (c.attack != now.attack)
        {
            ladder.remember();
            ladder.now.select(c.attack);
            attackFade.start(kSwitchSeconds * overdriveRate);
        }

        const bool gruntMoved = c.grunt != now.grunt;
        if (gruntMoved)
        {
            clipper.remember();
            clipperCoupling.remember();
            notch.remember();
            makeup.remember();
            clipper.now.setGrunt(c.grunt);
            gruntFade.start(kSwitchSeconds * overdriveRate);
            makeupFade.start(kSwitchSeconds * baseRate);
        }

        const bool driveMoved  = c.drive != now.drive;
        const bool blendMoved  = c.level != now.level || c.blend != now.blend;
        const bool shelfMoved  = c.bass != now.bass || c.treble != now.treble;
        const bool loMidMoved  = c.loMids != now.loMids || c.loMidFreq != now.loMidFreq;
        const bool hiMidMoved  = c.hiMids != now.hiMids || c.hiMidFreq != now.hiMidFreq;
        const bool masterMoved = c.master != now.master;

        if (shelfMoved) startFade(bassTreble, bassTrebleFade, samples, false);
        if (loMidMoved) startFade(loMid, loMidFade, samples, c.loMidFreq != now.loMidFreq);
        if (hiMidMoved) startFade(hiMid, hiMidFade, samples, c.hiMidFreq != now.hiMidFreq);

        now = c;
        levelBlend.setDistortion(c.distortion);
        if (gruntMoved)                             setClipperCoupling();
        if (driveMoved)                             drive.setDrive(c.drive);
        if (blendMoved)                             levelBlend.set(c.level, c.blend);
        if (driveMoved || blendMoved || gruntMoved) setNotch();
        if (blendMoved || gruntMoved)               setMakeup();
        if (shelfMoved)                             bassTreble.now.set(c.bass, c.treble);
        if (loMidMoved)                             setLoMid();
        if (hiMidMoved)                             setHiMid();
        if (masterMoved)                            masterOut.setMaster(c.master);
    }

    // In place, up to kMaxBlock samples.
    void process(float* data, int samples) noexcept
    {
        float overdriven[kMaxBlock];
        for (int n = 0; n < samples; ++n)
            data[n] = (float) inputBuffer.process(data[n]);

        OverdrivePath path = { *this };
        oversampler.process(data, overdriven, samples, path);
        cleanDelay.process(data, data, samples, latency());

        for (int n = 0; n < samples; ++n)
        {
            double x = levelBlend.process(data[n], makeup.process(overdriven[n], makeupFade));
            makeupFade.tick();
            x = toneCoupling.process(x);
            x = railClamp(-2.2 * railClamp(x));   // IC5_A buffer, IC5_B gain
            x = bassTreble.process(x, bassTrebleFade);
            bassTrebleFade.tick();
            x = loMid.process(x, loMidFade);
            loMidFade.tick();
            x = hiMid.process(x, hiMidFade);
            hiMidFade.tick();
            data[n] = (float) masterOut.process(x);
        }
    }

private:
    struct OverdrivePath
    {
        PedalChain& chain;
        inline double operator()(double x) noexcept { return chain.overdrive(x); }
    };

    inline double overdrive(double x) noexcept
    {
        tilt.observe(x);
        x = jfet.process(x);
        x = ladder.process(x, attackFade);
        attackFade.tick();
        x = drive.process(x);
        x = clipper.process(x, gruntFade);
        x = clipperCoupling.process(x, gruntFade);
        x = recovery.process(x);
        x = notch.process(x, gruntFade);
        gruntFade.tick();
        x = tilt.process(x);
        return lowPass2.process(lowPass1.process(x));
    }

    void applyAll(const Controls& c) noexcept
    {
        now = c;
        ladder.now.select(c.attack);
        clipper.now.setGrunt(c.grunt);
        drive.setDrive(c.drive);
        levelBlend.set(c.level, c.blend);
        levelBlend.setDistortion(c.distortion);
        setNotch();
        setMakeup();
        bassTreble.now.set(c.bass, c.treble);
        setLoMid();
        setHiMid();
        masterOut.setMaster(c.master);
    }

    // A knob move during a switch's longer fade joins that fade.
    template <class Stage>
    void startFade(Switched<Stage>& stage, SwitchFade& fade, int samples, bool switched) noexcept
    {
        if (fade.active() && ! switched)
            return;
        stage.remember();
        fade.start(switched ? kSwitchSeconds * baseRate : (double) samples);
    }

    bool gruntCut() const noexcept { return now.grunt == Clipper::kCut; }

    void setClipperCoupling() noexcept
    {
        clipperCoupling.now.set(overdriveRate, gruntCut() ? 2.2e-6 : 5.2e-9, 1.01e6);
    }

    void setNotch() noexcept  { notch.now.set(now.drive, now.grunt, levelBlend.cleanShare()); }
    void setMakeup() noexcept { makeup.now.set(gruntCut(), levelBlend.cleanShare()); }

    void setLoMid() noexcept
    {
        static const double farads[3] = { 6.8e-9, 3.9e-9, 2.2e-9 };
        loMid.now.set(now.loMids, farads[now.loMidFreq]);
    }

    void setHiMid() noexcept
    {
        static const double farads[3] = { 2.7e-9, 1.5e-9, 680.0e-12 };
        hiMid.now.set(now.hiMids, farads[now.hiMidFreq]);
    }

    void finishFades() noexcept
    {
        attackFade.finish();
        gruntFade.finish();
        makeupFade.finish();
        bassTrebleFade.finish();
        loMidFade.finish();
        hiMidFade.finish();
    }

    static constexpr double kSwitchSeconds = 0.020;

    double baseRate = 48000.0, overdriveRate = 96000.0;
    Controls now;

    CouplingCap inputBuffer;
    Oversampler oversampler;
    BlockDelay<Oversampler::kMaxDelay, kMaxBlock> cleanDelay;

    // Overdrive path, at the oversampled rate.
    JfetStage jfet;
    Switched<TrebleAttack> ladder;
    DriveStage drive;
    Switched<Clipper> clipper;
    Switched<CouplingCap> clipperCoupling;
    RecoveryFilter recovery;
    Switched<ToneRestore> notch;
    DriveTilt tilt;
    SallenKey lowPass1, lowPass2;

    // After the blend, at the base rate.
    Switched<DriveMakeup> makeup;
    LevelBlend levelBlend;
    CouplingCap toneCoupling;
    Switched<BassTreble> bassTreble;
    Switched<MidBand<true> > loMid;
    Switched<MidBand<false> > hiMid;
    MasterOut masterOut;

    SwitchFade attackFade, gruntFade, makeupFade, bassTrebleFade, loMidFade, hiMidFade;
};

} // namespace b7k
