// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// IC3: the CD4049UBE inverter with feedback, where the distortion comes from, and the GRUNT
// switch that sets how much bass reaches it. The inverter curve sits inside an RC feedback
// loop, so each sample solves for the inverter's input voltage w.
#pragma once

#include <algorithm>
#include <cmath>

namespace b7k {

class Clipper
{
public:
    enum Grunt { kBoost, kCut, kFlat };

    void prepare(double sampleRate, bool useAntialiasing) noexcept
    {
        fs = sampleRate;
        antialias = useAntialiasing;
        gFeedbackCap = 220.0e-12 * 2.0 * fs;
        gFeedback = 1.0 / 330.0e3 + gFeedbackCap;
        setGrunt(grunt);
        reset();
    }

    void reset() noexcept
    {
        inputState = feedbackState = 0.0;
        wPrev = 0.0;
        rootPrev = 1.0;
    }

    void setGrunt(int position) noexcept
    {
        grunt = position;
        const double base = 3.69e-9;
        const double farads = position == kBoost ? base + 220.0e-9
                            : position == kFlat  ? base + 47.0e-9 : base;
        gInputCap = farads * 2.0 * fs;
        nodeScale = 1.0 / (gInputCap + kInputG);
        gInput = gInputCap * kInputG * nodeScale;
    }

    inline double process(double x) noexcept
    {
        // Kirchhoff at the inverter input: f(w) = drive - sum.w + gFeedback.y(w) = 0.
        const double sum = gInput + gFeedback;
        const double drive = gInput * x - inputState * kInputG * nodeScale - feedbackState;

        double w = wPrev;
        Transfer t = transfer(w);
        double f = drive - sum * w + gFeedback * t.y;

        // f falls at least as fast as sum.w, so the root lies within |f| / sum.
        const double span = std::fabs(f) / sum + 1.0e-12;
        double lo = f >= 0.0 ? w : w - span;
        double hi = f >= 0.0 ? w + span : w;

        // Newton, falling back to bisection if a step would leave the bracket or the steps
        // stop shrinking (which they do when the curve is flat on both sides of the root).
        double step = hi - lo, stepBefore = step;
        for (int i = 0; i < kMaxIterations; ++i)
        {
            double next = w + f / (sum - gFeedback * t.slope);
            if (! (next > lo && next < hi) || std::fabs(next - w) > 0.5 * stepBefore)
                next = 0.5 * (lo + hi);
            stepBefore = step;
            step = std::fabs(next - w);
            w = next;
            t = transfer(w);
            if (step < kTolerance)
                break;
            f = drive - sum * w + gFeedback * t.y;
            (f > 0.0 ? lo : hi) = w;
        }

        // The chip's input protection diodes. Only a very hot signal gets here.
        const double clamped = w > kDiodeHigh ? kDiodeHigh : (w < kDiodeLow ? kDiodeLow : w);
        if (clamped != w)
        {
            w = clamped;
            t = transfer(w);
        }

        const double inner = (gInputCap * x - inputState + w * kInputG) * nodeScale;
        inputState = 2.0 * gInputCap * (x - inner) - inputState;
        feedbackState = 2.0 * gFeedbackCap * (t.y - w) - feedbackState;
        wPrev = w;
        rootPrev = t.root;
        return t.y;
    }

private:
    // The inverter: gain kGain at the middle, flattening to a different level on each side,
    //   y = -kGain.w / root,  root = sqrt(1 + (kGain.w / limit)^2).
    struct Transfer { double y, slope, root; };

    static constexpr double kGain = 24.871, kLimitLow = 0.4377, kLimitHigh = 0.59791;
    static constexpr double kDiodeHigh = 9.6 - 2.657, kDiodeLow = -0.6 - 2.657;
    static constexpr double kInputG = 1.0 / 6.8e3;
    static constexpr double kTolerance = 1.0e-8;   // volts; Newton squares this error once more
    static constexpr int kMaxIterations = 16;

    inline Transfer transfer(double w) const noexcept
    {
        const double k = kGain / (w >= 0.0 ? kLimitLow : kLimitHigh);
        const double k2 = k * k;
        Transfer t;
        t.root = std::sqrt(1.0 + k2 * w * w);

        if (! antialias)
        {
            const double inv = 1.0 / t.root;
            t.y = -kGain * w * inv;
            t.slope = -kGain * inv * inv * inv;
            return t;
        }

        // Antiderivative antialiasing: the curve's average between wPrev and w. Written
        // so that nearly equal numbers are never subtracted, however small the step.
        const double sumW = w + wPrev;
        if (w * wPrev >= 0.0)
        {
            const double sumRoot = t.root + rootPrev;
            const double inv = 1.0 / (t.root * sumRoot);
            const double invSum = inv * t.root;
            t.y = -kGain * sumW * invSum;
            t.slope = -kGain * invSum * (1.0 - sumW * k2 * w * inv);
        }
        else
        {
            const double step = w - wPrev;   // opposite signs: |step| >= |w| and |wPrev|
            if (std::fabs(step) < 1.0e-12)
            {
                t.y = -0.5 * kGain * sumW;
                t.slope = -0.5 * kGain;
                return t;
            }
            t.y = -kGain * (w * w / (t.root + 1.0) - wPrev * wPrev / (rootPrev + 1.0)) / step;
            t.slope = std::min(0.0, (-kGain * w / t.root - t.y) / step);
        }
        return t;
    }

    double fs = 48000.0;
    bool antialias = true;
    int grunt = kBoost;
    double gInputCap = 0.0, nodeScale = 0.0, gInput = 0.0;
    double gFeedbackCap = 0.0, gFeedback = 0.0;
    double inputState = 0.0, feedbackState = 0.0;
    double wPrev = 0.0, rootPrev = 1.0;
};

} // namespace b7k
