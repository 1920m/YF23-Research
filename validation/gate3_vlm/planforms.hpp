#pragma once
// Shared by the Gate 3 report and validation programs: straight-tapered planforms and Richardson extrapolation.
#include <yf23_physics/aero/vlm.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

namespace yf23::validation::gate3 {

struct Extrapolated {
    double order, value, U;  // U = |finest - extrapolated|, the discretisation-error estimate
};
inline Extrapolated richardson(double f1, double f2, double f3) {  // ratio-2 ladder, coarse to fine
    const double d1 = f2 - f1, d2 = f3 - f2, p = std::log2(d1 / d2);
    const double ext = f3 + d2 / (std::pow(2.0, p) - 1.0);
    return {p, ext, std::abs(f3 - ext)};
}

// Straight-tapered planform from LE sweep, TE sweep and root chord, apex at the origin, cosine spanwise stations.
inline aero::Surface tapered(double b, double cr, double tan_le, double tan_te, int nc, int ns) {
    using std::numbers::pi;
    std::vector<aero::Section> sec;
    for (int j = 0; j <= ns; ++j) {
        double y = -0.5 * b * std::cos(pi * j / ns);
        if (2 * j == ns) y = 0.0;
        const double ay = std::abs(y), xle = ay * tan_le, xte = cr + ay * tan_te;
        sec.push_back({Eigen::Vector3d(xle, y, 0.0), std::max(0.0, xte - xle), 0.0});
    }
    return aero::Surface::from_sections("wing", sec, nc, aero::Spacing::uniform);
}

// Flat delta of aspect ratio A, span 1, unswept trailing edge: tan(LE sweep) = 4/A, root chord 2/A, area 1/A.
inline aero::Surface delta(double A, int nc, int ns) { return tapered(1.0, 2.0 / A, 4.0 / A, 0.0, nc, ns); }

}  // namespace yf23::validation::gate3
