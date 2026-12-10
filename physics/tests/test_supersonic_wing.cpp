// Gate 5 (part 2): linearised supersonic lifting surface (constant-pressure boxes, row marching).
// Exact linear-theory solutions and the corner function are audited in scripts/audit/05b_supersonic_wing.py.
#include <yf23_physics/aero/supersonic_wing.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
namespace ae = yf23::aero;
using Eigen::Vector3d;
using std::numbers::pi;

namespace {
constexpr double kEps = std::numeric_limits<double>::epsilon();

// Complete elliptic integral of the second kind E(k), k^2 = m, by the arithmetic-geometric mean (DLMF 19.8.6).
double ellipE(double m) {
    if (m == 1.0) return 1.0;  // the AGM degenerates at k' = 0
    double a = 1.0, b = std::sqrt(1.0 - m), sum = 1.0 - 0.5 * m, pow2 = 0.5;
    for (int n = 0; n < 30 && std::abs(a - b) > 1e-17; ++n) {
        const double c = 0.5 * (a - b), an = 0.5 * (a + b), bn = std::sqrt(a * b);
        pow2 *= 2.0;
        sum -= pow2 * c * c;
        a = an;
        b = bn;
    }
    return 0.5 * pi * sum / a;
}

ae::SupersonicPlanform rectangle(double b, double c) {
    return {[](double) { return 0.0; }, [c](double) { return c; }, 0.5 * b};
}
// Delta, apex at the origin, chord 1, semi-apex angle eps (tan_eps = half span / chord).
ae::SupersonicPlanform delta(double tan_eps) {
    return {[tan_eps](double y) { return std::abs(y) / tan_eps; }, [](double) { return 1.0; }, tan_eps};
}

struct Rich {
    double p, ext, U;
};
Rich richardson(double f1, double f2, double f3) {
    const double d1 = f2 - f1, d2 = f3 - f2, p = std::log2(d1 / d2);
    const double ext = f3 + d2 / (std::pow(2.0, p) - 1.0);
    return {p, ext, std::abs(f3 - ext)};
}

double cla(const ae::SupersonicPlanform& pl, double M, double S, int ny) {
    return ae::supersonic_lift(pl, M, {S, 1.0, 2 * pl.half_span, Vector3d::Zero()}, {ny}).CL_alpha;
}
}  // namespace

TEST_CASE("[E] supersonic corner function", "[supersonic3d]") {
    // 25-digit values of the closed form (B = 1.3), whose agreement with direct numerical finite-part integration is
    // checked in the audit. A few rounded operations, with cancellation of up to ~10x near Y -> 0: 64 ulp.
    const double B = 1.3;
    CHECK_THAT(ae::supersonic_corner(1.0, 0.3, B), WithinRel(-5.632239150433629431028521, 64 * kEps));
    CHECK_THAT(ae::supersonic_corner(1.0, -0.4, B), WithinRel(0.804286661477623978589849, 64 * kEps));
    CHECK_THAT(ae::supersonic_corner(2.0, 0.9, B), WithinRel(-4.656675503364185936458216, 64 * kEps));
    CHECK_THAT(ae::supersonic_corner(0.5, 0.01, B), WithinRel(-52.05893617705982958626768, 64 * kEps));
    // no influence upstream (X <= 0) or beyond the far Mach line; the whole cone loaded: the 2D value
    CHECK(ae::supersonic_corner(-1.0, 0.3, B) == 0.0);
    CHECK(ae::supersonic_corner(1.0, -1.0, B) == 0.0);
    CHECK(ae::supersonic_corner(1.0, 1.0, B) == -B * pi);
    // continuous across both Mach lines: the gap closes like sqrt(distance) (sqrt(2 * 1e-12 * B) ~ 2e-6)
    CHECK_THAT(ae::supersonic_corner(1.0, 1.0 / B - 1e-12, B), WithinAbs(-B * pi, 1e-5));
    CHECK_THAT(ae::supersonic_corner(1.0, -1.0 / B + 1e-12, B), WithinAbs(0.0, 1e-5));
}

TEST_CASE("[E] away from the tips a rectangular wing carries Ackeret's 2D load 4/B exactly", "[supersonic3d]") {
    // Boxes outside both tip Mach cones see a uniform load ahead: the box sums reproduce the whole-plane integral
    // exactly (audit), so dCp = 4/B to rounding. The upstream sum has up to ~1e4 terms of O(1): 1e-11 relative.
    const double M = 1.6, B = std::sqrt(M * M - 1);
    const auto r = ae::supersonic_lift(rectangle(8.0, 1.0), M, {8.0, 1.0, 8.0, Vector3d::Zero()}, {64});
    for (int i = 0; i < r.nx; ++i) {
        const double xm = r.x0 + (i + 0.5) * r.dx;
        if (xm > 1.0) break;
        CHECK_THAT(r.dcp(i, r.ny / 2), WithinRel(4.0 / B, 1e-11));  // mid-span: tip cones reach y = +-(4 - x/B)
    }
}

TEST_CASE("[C] rectangular wing converges to (4/B)(1 - 1/(2 B A)) at first order", "[supersonic3d]") {
    // Exact in linear theory for B A >= 1 (audit: tip-cone loading). Edges conform to the boxes; the error comes from
    // the tip cones and is first order. Require the observed order within 0.15 of 1 and the extrapolated value within
    // U of the exact one.
    const double M = 1.6, B = std::sqrt(M * M - 1), b = 3.0, A = 3.0;
    const double exact = 4 / B * (1 - 1 / (2 * B * A));
    double f[3];
    for (int k = 0; k < 3; ++k) f[k] = cla(rectangle(b, 1.0), M, b, 48 << k);
    const Rich r = richardson(f[0], f[1], f[2]);
    INFO("CLa " << f[0] << " " << f[1] << " " << f[2] << " -> " << r.ext << " (p " << r.p << ", U " << r.U << "), exact " << exact);
    CHECK(std::abs(r.p - 1.0) < 0.15);
    CHECK(std::abs(r.ext - exact) <= r.U);
}

TEST_CASE("[C] delta wings: supersonic leading edges -> 4/B, subsonic -> 2 pi tan(eps)/E(k)", "[supersonic3d]") {
    // Staircase leading edges give a first-order error. Behind a subsonic leading edge the load has an inverse-
    // square-root edge singularity and the convergence is less regular (observed order 1.1-1.6 on these ladders),
    // so only the extrapolated value within U of the exact one is required there.
    const double M = 1.6, B = std::sqrt(M * M - 1);
    struct Case {
        double tan_eps;
        bool subsonic_le;
    };
    for (const Case& c : {Case{1.0, false}, Case{0.4, true}}) {
        const double m = B * c.tan_eps;
        REQUIRE((m < 1.0) == c.subsonic_le);
        const double exact = c.subsonic_le ? 2 * pi * c.tan_eps / ellipE(1 - m * m) : 4 / B;
        double f[3];
        for (int k = 0; k < 3; ++k) f[k] = cla(delta(c.tan_eps), M, c.tan_eps, 32 << k);
        const Rich r = richardson(f[0], f[1], f[2]);
        INFO("tan eps " << c.tan_eps << ": CLa " << f[0] << " " << f[1] << " " << f[2] << " -> " << r.ext << " (p " << r.p
                        << ", U " << r.U << "), exact " << exact);
        if (!c.subsonic_le) CHECK(std::abs(r.p - 1.0) < 0.15);
        CHECK(std::abs(r.ext - exact) <= r.U);
        CHECK(std::abs(f[2] - exact) < std::abs(f[1] - exact));
    }
    // the elliptic integral used above: E(0) = pi/2, E(1) = 1, E(1/2) = 1.350643881047675502520175 (DLMF/mpmath)
    CHECK_THAT(ellipE(0.0), WithinRel(pi / 2, 4 * kEps));
    CHECK_THAT(ellipE(1.0), WithinRel(1.0, 4 * kEps));
    CHECK_THAT(ellipE(0.5), WithinRel(1.350643881047675502520175, 8 * kEps));
}

TEST_CASE("[C] subsonic trailing edges: a reversed delta keeps its lift slope (reverse-flow theorem)", "[supersonic3d]") {
    // A flat wing has the same CL_alpha in forward and reversed flow (linear theory). A delta flown base first has
    // trailing edges swept behind the Mach lines when m < 1, and must still converge to 2 pi tan(eps)/E(k). No Kutta
    // condition is imposed: the wake carries no load and the marching makes the solution unique.
    const double M = 1.6, B = std::sqrt(M * M - 1), te = 0.4, m = B * te;
    REQUIRE(m < 1.0);
    const double exact = 2 * pi * te / ellipE(1 - m * m);
    const ae::SupersonicPlanform rev{[](double) { return 0.0; }, [te](double y) { return 1.0 - std::abs(y) / te; }, te};
    double f[3];
    for (int k = 0; k < 3; ++k) f[k] = cla(rev, M, te, 32 << k);
    const Rich r = richardson(f[0], f[1], f[2]);
    INFO("CLa " << f[0] << " " << f[1] << " " << f[2] << " -> " << r.ext << " (p " << r.p << ", U " << r.U << "), exact " << exact);
    CHECK(std::abs(r.ext - exact) <= r.U);
    CHECK(std::abs(f[2] - exact) < std::abs(f[1] - exact));
}

TEST_CASE("[C] local loads behind a supersonic leading edge converge to the swept-wing value", "[supersonic3d]") {
    // Between a supersonic leading edge and the apex Mach cone the exact load is the 2D swept-wing value
    // 4 tan(eps)/sqrt(m^2 - 1). Chordwise moving averages over +-0.05 chord converge at first order there (observed
    // RMS 3.1 % -> 1.5 % for ny 64 -> 128): require a ratio of at least 1.6 and under 2 % at ny = 128.
    // (Behind a subsonic edge the raw box loads oscillate at O(1) and only integrals converge: see the report.)
    const double M = 1.6, B = std::sqrt(M * M - 1), te = 1.0, m = B * te, exact = 4 * te / std::sqrt(m * m - 1);
    double rms[2];
    for (int n = 0; n < 2; ++n) {
        const auto r = ae::supersonic_lift(delta(te), M, {te, 1.0, 2 * te, Vector3d::Zero()}, {64 << n});
        const int k = std::max(1, static_cast<int>(std::lround(0.05 / r.dx)));
        double sum2 = 0;
        int count = 0;
        for (int j = 0; j < r.ny; ++j) {
            const double eta = std::abs(-te + (j + 0.5) * r.dy);
            for (int i = k; i + k < r.nx; ++i) {
                const double xi = r.x0 + (i + 0.5) * r.dx;
                if (xi < 0.3 || xi > 0.9 || eta <= 1.02 * xi / B || eta >= 0.98 * xi * te) continue;
                double sum = 0;
                bool whole = true;
                for (int q = i - k; q <= i + k; ++q) {
                    whole = whole && r.dcp(q, j) != 0.0 && eta > (r.x0 + (q + 0.5) * r.dx) / B;
                    sum += r.dcp(q, j);
                }
                if (!whole) continue;
                const double e = sum / ((2 * k + 1) * exact) - 1;
                sum2 += e * e;
                ++count;
            }
        }
        REQUIRE(count > 20);
        rms[n] = std::sqrt(sum2 / count);
    }
    INFO("averaged RMS error " << rms[0] << " -> " << rms[1]);
    CHECK(rms[0] / rms[1] > 1.6);
    CHECK(rms[1] < 0.02);
}

TEST_CASE("[P] marching is stable: the peak load grows only like the leading-edge singularity", "[supersonic3d]") {
    // A subsonic leading edge has dCp ~ 1/sqrt(distance), so the peak box load grows like sqrt(n) (ratio 1.41 per
    // refinement); a supersonic edge has bounded loads. An exponential instability (as with Mach boxes,
    // dx = B dy) would show ratios far above these. Allowance 15 %.
    const double M = 1.6;
    for (auto [tan_eps, bound] : {std::pair{0.4, 1.41 * 1.15}, std::pair{1.0, 1.15}}) {
        const double a = ae::supersonic_lift(delta(tan_eps), M, {tan_eps, 1.0, 2 * tan_eps, Vector3d::Zero()}, {64}).max_abs_dcp;
        const double b = ae::supersonic_lift(delta(tan_eps), M, {tan_eps, 1.0, 2 * tan_eps, Vector3d::Zero()}, {128}).max_abs_dcp;
        INFO("tan eps " << tan_eps << ": max dCp " << a << " -> " << b);
        CHECK(b / a < bound);
    }
}

TEST_CASE("[P] the neutral point of a delta is at 2/3 of the chord (conical loading)", "[supersonic3d]") {
    // Both delta solutions are conical (dCp constant along rays from the apex), so the load centroid is at 2/3 of the
    // root chord exactly; the staircase moves it by O(1/n): 1 % of the chord at 128 boxes.
    for (double tan_eps : {0.4, 1.0}) {
        const auto r = ae::supersonic_lift(delta(tan_eps), 1.6, {tan_eps, 1.0, 2 * tan_eps, Vector3d::Zero()}, {128});
        CHECK_THAT(r.x_np_m, WithinAbs(2.0 / 3.0, 0.01));
    }
}

TEST_CASE("[I] supersonic lifting surface rejects bad input", "[supersonic3d]") {
    const ae::Reference ref{3.0, 1.0, 3.0, Vector3d::Zero()};
    CHECK_THROWS_AS(ae::supersonic_lift(rectangle(3, 1), 0.9, ref, {16}), std::invalid_argument);
    CHECK_THROWS_AS(ae::supersonic_lift(rectangle(3, 1), 1.5, ref, {15}), std::invalid_argument);
    CHECK_THROWS_AS(ae::supersonic_lift(rectangle(3, 1), 1.5, ref, {16, 1.0}), std::invalid_argument);  // Mach boxes
    CHECK_THROWS_AS(ae::supersonic_lift({{}, {}, 1.0}, 1.5, ref, {16}), std::invalid_argument);
}
