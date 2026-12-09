// Gate 3: vortex-lattice method. Formulas and limits audited in scripts/audit/03_vlm.py.
#include <yf23_physics/aero/vlm.hpp>
#include <yf23_physics/data/specs.hpp>
#include <yf23_physics/geometry/yf23_wing.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <numbers>
#include <stdexcept>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
namespace ae = yf23::aero;
using Eigen::Vector3d;
using std::numbers::pi;

namespace {
constexpr double kDeg = pi / 180.0;

// Delta wing (TE unswept), apex at the origin, span 1 m: AR = 4 / tan(Lambda).
ae::Surface delta_surface(double AR, int nc, int ns) {
    const double tanL = 4.0 / AR, cr = 0.5 * tanL;
    std::vector<ae::Section> sec;
    for (int j = 0; j <= ns; ++j) {
        const double y = -0.5 * std::cos(pi * j / ns);
        const double yy = j == ns / 2 ? 0.0 : y;
        sec.push_back({Vector3d(std::abs(yy) * tanL, yy, 0.0), cr - std::abs(yy) * tanL, 0.0});
    }
    return ae::Surface::from_sections("delta", sec, nc, ae::Spacing::uniform);
}

// Lift slope from a small-angle solution. The fixed-wake potential solution gives Gamma proportional to sin(a),
// and in 2D exactly CL = 2 pi sin(a); so divide by sin(a), not a (the difference is a^2/6 = 1.3e-5 at 0.5 deg).
double lift_slope(const ae::VortexLattice& v, const ae::Reference& ref) {
    const double a = 0.5 * kDeg;
    return v.solve({.alpha_rad = a}, ref).CL / std::sin(a);
}

yf23::geometry::TrapezoidalWing yf23_wing() {
    const auto s = yf23::data::Specs::from_file(YF23_DATA_DIR "/yf23/yf23_specs.json");
    return yf23::geometry::TrapezoidalWing(yf23::geometry::yf23_wing_input(s).input);
}
}  // namespace

TEST_CASE("[E] Biot-Savart segment agrees with the 30-digit quadrature", "[vlm]") {
    // Reference: scripts/audit/03_vlm.py (mpmath quad of the Biot-Savart integral). |v| ~ 0.05, a handful of
    // roundings in the closed form: 1e-15 absolute.
    const Vector3d v = ae::segment_velocity({0.4, 0.9, 0.8}, {0.3, -0.2, 0.1}, {1.1, 0.7, -0.4});
    CHECK_THAT(v.x(), WithinAbs(0.049093970937875324183, 1e-15));
    CHECK_THAT(v.y(), WithinAbs(-0.025379086671274535739, 1e-15));
    CHECK_THAT(v.z(), WithinAbs(0.032867997492306364039, 1e-15));
}

TEST_CASE("[E] semi-infinite and infinite vortex lines", "[vlm]") {
    // At the foot of the perpendicular a semi-infinite line induces 1/(4 pi h); two of them make an infinite line,
    // 1/(2 pi h), direction by the right-hand rule. A few roundings: 1e-15 relative.
    const Vector3d A(0.0, 0.0, 0.0), P(0.0, 0.0, 0.7), d = Vector3d::UnitX();
    const Vector3d semi = ae::semi_infinite_velocity(P, A, d);
    CHECK_THAT(semi.y(), WithinRel(-1.0 / (4 * pi * 0.7), 1e-15));
    const Vector3d full = semi - ae::semi_infinite_velocity(P, A, -d);  // (A -> +inf) plus (-inf -> A)
    CHECK_THAT(full.y(), WithinRel(-1.0 / (2 * pi * 0.7), 1e-15));
    CHECK(std::abs(full.x()) + std::abs(full.z()) <= 1e-17);
}

TEST_CASE("[P] segment properties: reversal, collinear and zero-length cases", "[vlm]") {
    const Vector3d A(0.1, 0.2, 0.3), B(0.9, -0.4, 0.5), P(0.3, 0.8, -0.2);
    CHECK((ae::segment_velocity(P, A, B) + ae::segment_velocity(P, B, A)).norm() <= 1e-17);
    CHECK(ae::segment_velocity(0.5 * (A + B), A, B).norm() == 0.0);  // on the segment: regularised to zero
    CHECK(ae::segment_velocity(A + 2.0 * (B - A), A, B).norm() == 0.0);  // on the line's extension
    CHECK(ae::segment_velocity(P, A, A).norm() == 0.0);
}

TEST_CASE("[A] a very long rectangular wing tends to the 2D lift slope 2 pi", "[vlm]") {
    // One spanwise panel of span B = 1e6 c: the 1/4-3/4 rule is exact in 2D for any nc (audit), and the trailing
    // legs at +-B/2 add a downwash of relative size ~c/B = 1e-6. Tolerance 1e-5.
    for (int nc : {1, 4, 10}) {
        const double B = 1e6;
        std::vector<ae::Section> sec{{Vector3d(0, -B / 2, 0), 1.0, 0.0}, {Vector3d(0, B / 2, 0), 1.0, 0.0}};
        const ae::VortexLattice v({ae::Surface::from_sections("plate", sec, nc, ae::Spacing::uniform)});
        const ae::Reference ref{B, 1.0, B, Vector3d(0.25, 0, 0)};
        CHECK_THAT(lift_slope(v, ref), WithinRel(2 * pi, 1e-5));
        // and the aerodynamic centre of the 2D flat plate is at c/4: Cm about c/4 ~ 0
        CHECK(std::abs(v.solve({.alpha_rad = 2 * kDeg}, ref).Cm) <= 1e-5);
    }
}

TEST_CASE("[A] elliptic wing approaches lifting-line theory as AR grows", "[vlm]") {
    // Lifting line (audit) is the AR -> infinity limit: CL_alpha = 2 pi AR/(AR + 2). The lifting-surface correction
    // is itself 1.6 % at AR = 10 and 0.5 % at AR = 20 (Helmbold's formula, used only for this size estimate), so the
    // 2 % allowance (correction + discretisation) applies from AR = 20; at every AR the deviation must shrink.
    double prev = 1.0;
    for (double AR : {10.0, 20.0, 40.0}) {
        const double b = 10.0, S = b * b / AR, c0 = 4 * S / (pi * b);
        const ae::VortexLattice v({ae::elliptic_surface(b, c0, 4, 60)});
        const ae::Reference ref{S, c0, b, Vector3d(0.25 * c0, 0, 0)};
        const double dev = std::abs(lift_slope(v, ref) / (2 * pi * AR / (AR + 2)) - 1.0);
        if (AR >= 20.0) CHECK(dev <= 0.02);
        CHECK(dev < prev);
        prev = dev;
    }
}

TEST_CASE("[C] elliptic wing: Trefftz span efficiency converges to e = 1", "[vlm]") {
    // An elliptic loading gives e = 1 (audit). With n spanwise strips the Trefftz sum has a first-order error (see the
    // Trefftz convergence test: 1.24/n for a sampled elliptic loading, i.e. 2 % at n = 60). So require |e - 1| to
    // shrink as ns doubles, and the order-1 Richardson value 2 e(2n) - e(n) within 0.5 % of 1 (the residual being
    // the lifting-surface departure from elliptic loading plus higher-order terms).
    const double AR = 20.0, b = 10.0, S = b * b / AR, c0 = 4 * S / (pi * b);
    const ae::Reference ref{S, c0, b, Vector3d(0.25 * c0, 0, 0)};
    double e[3], prev = 1.0;
    for (int k = 0; k < 3; ++k) {
        const ae::VortexLattice v({ae::elliptic_surface(b, c0, 4, 30 << k)});
        const auto r = v.solve({.alpha_rad = 2 * kDeg}, ref);
        e[k] = r.CL_trefftz * r.CL_trefftz / (pi * AR * r.CDi_trefftz);
        CHECK(std::abs(e[k] - 1.0) < prev);
        prev = std::abs(e[k] - 1.0);
    }
    CHECK_THAT(2 * e[2] - e[1], WithinAbs(1.0, 0.005));
}

TEST_CASE("[A] slender delta wings approach Jones' CL_alpha = pi AR / 2 and Polhamus Kv -> pi", "[vlm]") {
    // Slender-wing theory is the AR -> 0 limit; the deviation must shrink with AR and be <= 5 % at AR = 0.25.
    // Polhamus: Kv = pi / sin(Lambda) in the slender limit (audit); same 5 % allowance.
    double prev = 1.0;
    for (double AR : {1.0, 0.5, 0.25}) {
        const ae::VortexLattice v({delta_surface(AR, 16, 32)});
        const double cr = 2.0 / AR;
        const ae::Reference ref{0.5 * cr, cr, 1.0, Vector3d(0.5 * cr, 0, 0)};
        const double Kp = lift_slope(v, ref);
        const double dev = std::abs(Kp / (pi * AR / 2) - 1.0);
        CHECK(dev < prev);
        prev = dev;
        if (AR == 0.25) {
            CHECK(dev <= 0.05);
            const auto r = v.solve({.alpha_rad = 1 * kDeg}, ref);
            const auto pol = ae::polhamus(Kp, r.CDi_trefftz / (r.CL_trefftz * r.CL_trefftz), std::atan(4.0 / AR));
            CHECK_THAT(pol.Kv, WithinRel(pi, 0.05));
        }
    }
}

TEST_CASE("[P] symmetry, linearity and superposition", "[vlm]") {
    // Mirror-symmetric YF-23 trapezoid at beta = 0: lateral coefficients vanish to rounding (sums of ~1e3
    // antisymmetric terms: 1e-12 of CL), Gamma is symmetric (LU solve, condition ~1e3: 1e-10 of max Gamma).
    // The fixed-wake system is linear: Gamma scales with sin(alpha) and superposes with body rates (1e-12).
    const auto w = yf23_wing();
    const int nc = 6, ns = 24;
    const ae::VortexLattice v({ae::trapezoid_surface(w, nc, ns)});
    const ae::Reference ref{w.area(), w.mac(), w.span(), Vector3d(w.mac_le_x() + 0.25 * w.mac(), 0, 0)};
    const auto r1 = v.solve({.alpha_rad = 1 * kDeg}, ref);
    const auto r2 = v.solve({.alpha_rad = 2 * kDeg}, ref);
    CHECK(std::abs(r1.CY) <= 1e-12 * r1.CL);
    CHECK(std::abs(r1.Cl) <= 1e-12 * r1.CL);
    CHECK(std::abs(r1.Cn) <= 1e-12 * r1.CL);
    const double gmax = r1.gamma.cwiseAbs().maxCoeff();
    for (int i = 0; i < nc; ++i)
        for (int j = 0; j < ns / 2; ++j)
            CHECK(std::abs(r1.gamma(i * ns + j) - r1.gamma(i * ns + ns - 1 - j)) <= 1e-10 * gmax);
    CHECK((r2.gamma - r1.gamma * (std::sin(2 * kDeg) / std::sin(1 * kDeg))).cwiseAbs().maxCoeff() <= 1e-12 * gmax);
    const auto rq = v.solve({.body_rates_B = Vector3d(0, 0.02, 0)}, ref);
    const auto raq = v.solve({.alpha_rad = 1 * kDeg, .body_rates_B = Vector3d(0, 0.02, 0)}, ref);
    CHECK((raq.gamma - r1.gamma - rq.gamma).cwiseAbs().maxCoeff() <= 1e-12 * gmax);
    // pure roll: antisymmetric loading, no net lift
    const auto rp = v.solve({.body_rates_B = Vector3d(0.05, 0, 0)}, ref);
    CHECK(std::abs(rp.CL) <= 1e-12 * std::abs(rp.Cl));
    CHECK(rp.Cl < 0.0);  // roll damping
}

TEST_CASE("[P] near-field and Trefftz lift agree; moment transfer", "[vlm]") {
    // For a planar wing the spanwise bound circulations telescope to the trailing-edge values, so the near-field
    // lift equals the Trefftz lift up to O(alpha) terms (cos alpha, induced velocities): at 0.1 deg, 1e-5.
    const auto w = yf23_wing();
    const ae::VortexLattice v({ae::trapezoid_surface(w, 6, 24)});
    const Vector3d ref1(w.mac_le_x(), 0, 0), ref2(w.mac_le_x() + 3.0, 0, 0);
    const auto r1 = v.solve({.alpha_rad = 0.1 * kDeg}, {w.area(), w.mac(), w.span(), ref1});
    CHECK_THAT(r1.CL_trefftz, WithinRel(r1.CL, 1e-5));
    // Moment about ref2 = moment about ref1 - (ref2 - ref1) x F (exact identity, rounding only)
    const auto r2 = v.solve({.alpha_rad = 3 * kDeg}, {w.area(), w.mac(), w.span(), ref2});
    const auto r1b = v.solve({.alpha_rad = 3 * kDeg}, {w.area(), w.mac(), w.span(), ref1});
    const Vector3d M2 = r1b.moment_G - (ref2 - ref1).cross(r1b.force_G);
    CHECK((r2.moment_G - M2).norm() <= 1e-12 * r1b.moment_G.norm());
}

TEST_CASE("[C] YF-23 trapezoid: lift slope converges with the mesh", "[vlm]") {
    // Three meshes, refinement ratio 2 in both directions. Unit test (Debug build): require monotone convergence with
    // a ratio (f2 - f1)/(f3 - f2) > 1. No a-priori order is claimed: the leading-edge kink at the centreline limits
    // it. The discretisation-error budget (finest grid within 1 % of the Richardson value) is checked on finer
    // meshes in validation/gate3_vlm (Release build).
    const auto w = yf23_wing();
    const ae::Reference ref{w.area(), w.mac(), w.span(), Vector3d(w.mac_le_x() + 0.25 * w.mac(), 0, 0)};
    double f[3];
    for (int k = 0; k < 3; ++k) {
        const int s = 1 << k;
        f[k] = lift_slope(ae::VortexLattice({ae::trapezoid_surface(w, 2 * s, 8 * s)}), ref);
    }
    const double d1 = f[1] - f[0], d2 = f[2] - f[1];
    CHECK(d1 * d2 > 0.0);
    CHECK(d1 / d2 > 1.0);
}

TEST_CASE("[C] Trefftz integration of an elliptic loading converges to e = 1", "[vlm]") {
    // Piecewise-constant elliptic Gamma on cosine strips, sampled at the strips' y-midpoints: that sample is O(dtheta)
    // off the theta-midpoint, so the error in e is first order in 1/n. Require observed order 1 +- 0.05 (200 -> 400)
    // and the Richardson-extrapolated e within 1e-4 of 1 (CDi -> CL^2/(pi AR), audit).
    double prev = 1.0, dev[3] = {};
    int k = 0;
    for (int n : {100, 200, 400}) {
        const double b = 2.0;
        std::vector<ae::TrefftzStrip> st;
        for (int j = 0; j < n; ++j) {
            const double y0 = -std::cos(pi * j / n), y1 = -std::cos(pi * (j + 1) / n), ym = 0.5 * (y0 + y1);
            st.push_back({Eigen::Vector2d(y0, 0), Eigen::Vector2d(y1, 0), std::sqrt(1 - ym * ym)});
        }
        const auto t = ae::trefftz(st);
        const double S = 1.0, AR = b * b / S;  // V = rho = 1: CL = 2 L/S, CDi = 2 D/S
        const double CL = 2 * t.lift_over_rhoV / S, CDi = 2 * t.drag_over_rho / S;
        dev[k] = CL * CL / (pi * AR * CDi) - 1.0;
        CHECK(std::abs(dev[k]) < prev);
        prev = std::abs(dev[k++]);
    }
    CHECK_THAT(std::log2(dev[1] / dev[2]), WithinAbs(1.0, 0.05));
    CHECK(std::abs(dev[2] - (dev[1] - dev[2])) <= 1e-4);  // Richardson, order 1: e_R - 1 = 2 dev(400) - dev(200)
}

TEST_CASE("[I] vortex lattice rejects bad input", "[vlm]") {
    CHECK_THROWS_AS(ae::Surface("x", 0, 1, {}), std::invalid_argument);
    CHECK_THROWS_AS(ae::Surface("x", 1, 1, std::vector<Vector3d>(3, Vector3d::Zero())), std::invalid_argument);
    CHECK_THROWS_AS(ae::trapezoid_surface(yf23_wing(), 4, 7), std::invalid_argument);  // odd ns
    const ae::VortexLattice v({delta_surface(1.0, 2, 4)});
    CHECK_THROWS_AS(v.solve({}, {0.0, 1.0, 1.0, Vector3d::Zero()}), std::invalid_argument);
    CHECK_THROWS_AS(ae::polhamus(1.0, 0.1, pi / 2), std::invalid_argument);
}
