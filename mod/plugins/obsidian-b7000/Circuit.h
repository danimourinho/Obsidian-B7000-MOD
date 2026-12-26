// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// Building blocks shared by every stage: a small nodal solver that turns a
// resistor/capacitor/op-amp network into a state-space filter, the RC high-pass
// it reduces to for coupling capacitors, and the op-amp supply-rail clamp.
#pragma once

#include <cmath>
#include <utility>

namespace b7k {

// One linear stage in state-space form, one state per capacitor:
//   y = C.s + D.x,   s' = A.s + B.x
// (Solving the network once per knob move and running only this per sample costs
// about half of multiplying out the full node matrix, with the same result.)
template <int States>
struct LinearStage
{
    double A[States][States] = {};
    double B[States] = {}, C[States] = {}, D = 0.0;
    double s[States] = {};

    void reset() noexcept
    {
        for (int i = 0; i < States; ++i)
            s[i] = 0.0;
    }

    inline double process(double x) noexcept
    {
        double y = D * x;
        double next[States];
        for (int i = 0; i < States; ++i)
        {
            y += C[i] * s[i];
            double acc = B[i] * x;
            for (int j = 0; j < States; ++j)
                acc += A[i][j] * s[j];
            next[i] = acc;
        }
        for (int i = 0; i < States; ++i)
            s[i] = next[i];
        return y;
    }
};

// A terminal of a component. A plain node has an equation (row) and an unknown
// voltage (col). An op-amp's virtual ground has an equation but no unknown; its
// output has an unknown but no equation.
struct Terminal
{
    int row, col;
    bool input;
};

inline Terminal node(int i)                 { Terminal t = { i, i, false };  return t; }
inline Terminal ground()                    { Terminal t = { -1, -1, false }; return t; }
inline Terminal inputVoltage()              { Terminal t = { -1, -1, true };  return t; }
inline Terminal virtualGround(int equation) { Terminal t = { equation, -1, false }; return t; }
inline Terminal opampOutput(int unknown)    { Terminal t = { -1, unknown, false };  return t; }

// Modified nodal analysis. Capacitors use the trapezoidal companion model
// (i = g.v - s, g = 2.C.fs), the same discretisation as the original plugin.
template <int Unknowns, int Caps>
class Network
{
public:
    explicit Network(double sampleRate) noexcept : twoFs(2.0 * sampleRate) {}

    void resistor(Terminal a, Terminal b, double ohms) noexcept { conductance(a, b, 1.0 / ohms); }

    // seriesOhms: a resistor in series with the capacitor, folded in without a node.
    void capacitor(Terminal a, Terminal b, double farads, double seriesOhms = 0.0) noexcept
    {
        Cap& c = caps[used++];
        c.a = a;
        c.b = b;
        c.g = farads * twoFs;
        c.damp = 1.0 / (1.0 + c.g * seriesOhms);
        c.series = seriesOhms;
        conductance(a, b, c.g * c.damp);
    }

    // The stage input is a current flowing into this node, not a voltage.
    void inputCurrent(Terminal a) noexcept { rhs[a.row][Caps] += 1.0; }

    // Solves for the voltage at `output` and writes the coefficients. The state is
    // left alone, so a knob can move while audio runs.
    void solve(Terminal output, LinearStage<Caps>& stage) noexcept
    {
        for (int k = 0; k < Caps; ++k)
        {
            if (caps[k].a.row >= 0) rhs[caps[k].a.row][k] += caps[k].damp;
            if (caps[k].b.row >= 0) rhs[caps[k].b.row][k] -= caps[k].damp;
        }
        if (! eliminate())
            return;   // singular: keep the previous coefficients

        for (int j = 0; j < Caps; ++j)
            stage.C[j] = voltage(output, j);
        stage.D = voltage(output, Caps);

        for (int k = 0; k < Caps; ++k)
        {
            const Cap& c = caps[k];
            for (int j = 0; j <= Caps; ++j)
            {
                const double own = (j == k) ? 1.0 : 0.0;
                const double across = voltage(c.a, j) - voltage(c.b, j);
                const double current = c.g * c.damp * across - c.damp * own;
                const double next = 2.0 * c.g * (across - current * c.series) - own;
                (j < Caps ? stage.A[k][j] : stage.B[k]) = next;
            }
        }
    }

private:
    struct Cap
    {
        Terminal a, b;
        double g, damp, series;
    };

    void conductance(Terminal a, Terminal b, double g) noexcept
    {
        stamp(a, b, g);
        stamp(b, a, g);
    }

    void stamp(Terminal at, Terminal other, double g) noexcept
    {
        if (at.row < 0)
            return;
        if (at.col >= 0)    Y[at.row][at.col] += g;
        if (other.col >= 0) Y[at.row][other.col] -= g;
        if (other.input)    rhs[at.row][Caps] += g;
    }

    // After eliminate(), rhs holds each unknown as a mix of the states and the input.
    double voltage(Terminal t, int j) const noexcept
    {
        if (t.input)
            return j == Caps ? 1.0 : 0.0;
        return t.col >= 0 ? rhs[t.col][j] : 0.0;
    }

    // Gauss-Jordan with partial pivoting.
    bool eliminate() noexcept
    {
        for (int col = 0; col < Unknowns; ++col)
        {
            int pivot = col;
            for (int r = col + 1; r < Unknowns; ++r)
                if (std::fabs(Y[r][col]) > std::fabs(Y[pivot][col]))
                    pivot = r;
            if (std::fabs(Y[pivot][col]) < 1.0e-30)
                return false;
            if (pivot != col)
            {
                std::swap(Y[pivot], Y[col]);
                std::swap(rhs[pivot], rhs[col]);
            }
            const double inv = 1.0 / Y[col][col];
            for (int j = 0; j < Unknowns; ++j) Y[col][j] *= inv;
            for (int j = 0; j <= Caps; ++j)    rhs[col][j] *= inv;
            for (int r = 0; r < Unknowns; ++r)
            {
                const double f = Y[r][col];
                if (r == col || f == 0.0)
                    continue;
                for (int j = 0; j < Unknowns; ++j) Y[r][j] -= f * Y[col][j];
                for (int j = 0; j <= Caps; ++j)    rhs[r][j] -= f * rhs[col][j];
            }
        }
        return true;
    }

    double twoFs;
    double Y[Unknowns][Unknowns] = {};
    double rhs[Unknowns][Caps + 1] = {};   // one column per state, the last for the input
    Cap caps[Caps];
    int used = 0;
};

// Coupling capacitor into a resistance to ground.
class CouplingCap
{
public:
    void set(double sampleRate, double farads, double ohms) noexcept
    {
        g = farads * 2.0 * sampleRate;
        scale = 1.0 / (g + 1.0 / ohms);
    }

    void reset() noexcept { s = 0.0; }

    inline double process(double x) noexcept
    {
        const double y = (g * x - s) * scale;
        s = 2.0 * g * (x - y) - s;
        return y;
    }

private:
    double g = 0.0, scale = 0.0, s = 0.0;
};

// A gain that glides to a new value over 64 samples, so a knob turned quickly doesn't
// step at block edges. Lands exactly on the target.
class Glide
{
public:
    void set(double v) noexcept
    {
        target = v;
        step = (target - value) / kLength;
        left = kLength;
    }

    void finish() noexcept { value = target; left = 0; }

    inline double next() noexcept
    {
        if (left > 0)
            value = --left > 0 ? value + step : target;
        return value;
    }

private:
    enum { kLength = 64 };
    double value = 0.0, target = 0.0, step = 0.0;
    int left = 0;
};

// Op-amp output swing on the pedal's 9 V supply: linear, then a soft knee into the
// rail. Every op-amp stage ends in one.
inline double railClamp(double x) noexcept
{
    const double positive = 2.7, negative = 2.9, knee = 0.35;
    if (x > positive - knee)
    {
        if (x >= positive + knee)
            return positive;
        const double d = x - positive - knee;
        return positive - d * d / (4.0 * knee);
    }
    if (x < knee - negative)
    {
        if (x <= -negative - knee)
            return -negative;
        const double d = x + negative + knee;
        return d * d / (4.0 * knee) - negative;
    }
    return x;
}

} // namespace b7k
