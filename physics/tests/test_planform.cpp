// Gate 0 step 0.1: trapezoidal planform. Written before the implementation.
// Reference values: scripts/audit/00_planform.py (SymPy, 30 digits).
#include <yf23_physics/geometry/planform.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using yf23::geometry::TrapezoidalWing;

namespace {
constexpr double deg = std::numbers::pi / 180.0;

// Tolerance: each formula is ~10 double operations, each with relative error <= eps/2
// (eps = 2.2e-16). The worst conditioning is the tip chord c_t = c_r - b*tan(L): the
// subtraction amplifies relative error by (c_r + b t)/c_t ~ 22 for the YF-23, giving
// ~22 * 10 * 1.1e-16 ~ 2.4e-14. 1e-13 is that bound with a ~4x margin.
constexpr double kRel = 1e-13;

TrapezoidalWing yf23_wing() {
    // b = 13.28 m, S = 950 ft^2 exactly (1 ft = 0.3048 m), LE +40 deg, TE -40 deg, apex x = 5.91 m.
    return TrapezoidalWing({13.28, 950.0 * 0.3048 * 0.3048, 40.0 * deg, -40.0 * deg, 5.91});
}
}  // namespace

TEST_CASE("[E] YF-23 reference values match the SymPy audit", "[planform]") {
    const auto w = yf23_wing();
    CHECK_THAT(w.root_chord(),   WithinRel(12.2175468522219585552, kRel));
    CHECK_THAT(w.tip_chord(),    WithinRel(1.07430375018767999900, kRel));
    CHECK_THAT(w.taper_ratio(),  WithinRel(0.0879312159128164490348, kRel));
    CHECK_THAT(w.aspect_ratio(), WithinRel(1.99821686193079988499, kRel));
    CHECK_THAT(w.mac(),          WithinRel(8.20291775903111820552, kRel));
    CHECK_THAT(w.mac_y(),        WithinRel(2.39222432237170965797, kRel));
    CHECK_THAT(w.mac_le_x(),     WithinRel(7.91731454659542017485, kRel));
}

TEST_CASE("[P] area from the chords equals the input area", "[planform]") {
    const auto w = yf23_wing();
    CHECK_THAT((w.root_chord() + w.tip_chord()) * w.span() / 2.0, WithinRel(w.area(), kRel));
}

TEST_CASE("[E] MAC by Gauss-Legendre quadrature equals the closed form", "[planform]") {
    // MAC = (2/S) * integral_0^{b/2} c(y)^2 dy. c^2 is quadratic in y, so 2-point
    // Gauss-Legendre is exact: nodes (b/4)(1 -+ 1/sqrt 3), weights b/4 each.
    const auto w = yf23_wing();
    const double h = w.span() / 4.0;
    const double g = 1.0 / std::sqrt(3.0);
    const double c1 = w.chord_at(h * (1.0 - g));
    const double c2 = w.chord_at(h * (1.0 + g));
    const double mac_quad = 2.0 / w.area() * h * (c1 * c1 + c2 * c2);
    CHECK_THAT(mac_quad, WithinRel(w.mac(), kRel));
    // The chord at the MAC station equals the MAC (true for any trapezoid).
    CHECK_THAT(w.chord_at(w.mac_y()), WithinRel(w.mac(), kRel));
}

TEST_CASE("[P] sweep of the chord-fraction lines", "[planform]") {
    const auto w = yf23_wing();
    // The line at fraction n has tan = tan(L_LE) - n (tan(L_LE) - tan(L_TE)).
    CHECK_THAT(w.tan_sweep_at_fraction(0.0), WithinRel(std::tan(40.0 * deg), kRel));
    CHECK_THAT(w.tan_sweep_at_fraction(1.0), WithinRel(std::tan(-40.0 * deg), kRel));
    // +-40 deg diamond: the half-chord line is unswept. Exact in floating point
    // (t - 0.5*(2t)); allow one ulp of tan(40 deg).
    CHECK_THAT(w.tan_sweep_at_fraction(0.5), WithinAbs(0.0, 2e-16));
}

TEST_CASE("[E] rectangle limit (taper 1)", "[planform]") {
    const TrapezoidalWing w({10.0, 20.0, 0.0, 0.0, 0.0});
    CHECK_THAT(w.root_chord(), WithinRel(2.0, kRel));
    CHECK_THAT(w.taper_ratio(), WithinRel(1.0, kRel));
    CHECK_THAT(w.aspect_ratio(), WithinRel(5.0, kRel));
    CHECK_THAT(w.mac(), WithinRel(2.0, kRel));
    CHECK_THAT(w.mac_y(), WithinRel(2.5, kRel));  // b/4
}

TEST_CASE("[E] pointed-tip limit (taper 0)", "[planform]") {
    // LE 45 deg, TE 0 deg, S = b^2 tan(45)/4 makes the tip chord exactly zero in exact arithmetic.
    const double b = 10.0;
    const double S = b * b * std::tan(45.0 * deg) / 4.0;
    const TrapezoidalWing w({b, S, 45.0 * deg, 0.0, 0.0});
    CHECK_THAT(w.tip_chord(), WithinAbs(0.0, 1e-13 * w.root_chord()));
    CHECK_THAT(w.mac(), WithinRel(2.0 / 3.0 * w.root_chord(), kRel));
    CHECK_THAT(w.mac_y(), WithinRel(b / 6.0, kRel));
}

TEST_CASE("[P] chord law is symmetric and spans root to tip", "[planform]") {
    const auto w = yf23_wing();
    CHECK_THAT(w.chord_at(0.0), WithinRel(w.root_chord(), kRel));
    CHECK_THAT(w.chord_at(w.span() / 2.0), WithinRel(w.tip_chord(), kRel));
    CHECK(w.chord_at(-3.0) == w.chord_at(3.0));
    CHECK_THAT(w.le_x_at(0.0), WithinRel(5.91, kRel));
}

TEST_CASE("[I] invalid inputs fail loudly", "[planform]") {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_AS(TrapezoidalWing({0.0, 50.0, 0.0, 0.0, 0.0}), std::invalid_argument);
    CHECK_THROWS_AS(TrapezoidalWing({10.0, -1.0, 0.0, 0.0, 0.0}), std::invalid_argument);
    CHECK_THROWS_AS(TrapezoidalWing({nan, 50.0, 0.0, 0.0, 0.0}), std::invalid_argument);
    CHECK_THROWS_AS(TrapezoidalWing({10.0, 50.0, 90.0 * deg, 0.0, 0.0}), std::invalid_argument);
    // Area too small for the sweeps -> negative tip chord. YF-23 sweeps need S >= b^2 tan(40)/2 ~ 74 m^2.
    CHECK_THROWS_AS(TrapezoidalWing({13.28, 60.0, 40.0 * deg, -40.0 * deg, 0.0}), std::invalid_argument);
    CHECK_THROWS_AS(yf23_wing().chord_at(7.0), std::out_of_range);  // beyond the tip (b/2 = 6.64 m)
}
