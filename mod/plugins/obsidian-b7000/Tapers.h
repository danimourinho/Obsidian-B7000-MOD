// Obsidian B7000 for MOD. Ported from Obsidian-B7000 by Leigh Pierce (AGPL-3.0).
// Pot tapers and the other fitted lookup curves: straight lines between points.
#pragma once

namespace b7k {

struct Point { double x, y; };

template <int N>
inline double interpolate(const Point (&curve)[N], double x) noexcept
{
    if (x <= curve[0].x)
        return curve[0].y;
    for (int i = 1; i < N; ++i)
        if (x <= curve[i].x)
        {
            const double t = (x - curve[i - 1].x) / (curve[i].x - curve[i - 1].x);
            return curve[i - 1].y + t * (curve[i].y - curve[i - 1].y);
        }
    return curve[N - 1].y;
}

// Five values spread evenly over a knob's travel.
inline double interpolate5(const double (&v)[5], double x) noexcept
{
    const double pos = (x <= 0.0 ? 0.0 : (x >= 1.0 ? 1.0 : x)) * 4.0;
    const int i = pos >= 3.0 ? 3 : (int) pos;
    return v[i] + (pos - i) * (v[i + 1] - v[i]);
}

} // namespace b7k
