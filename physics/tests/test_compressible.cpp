// Gate 5 (part 1): gas dynamics, 2D supersonic aerofoils and the Prandtl-Glauert-Goethert vortex lattice.
// Reference values with 25 digits come from scripts/audit/05_compressible.py (mpmath, 30 digits).
#include <yf23_physics/aero/gasdynamics.hpp>
#include <yf23_physics/aero/supersonic2d.hpp>
#include <yf23_physics/aero/vlm.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <Eigen/SVD>

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
namespace ae = yf23::aero;
namespace gas = yf23::aero::gas;
using Eigen::Vector3d;
using std::numbers::pi;

namespace {
constexpr double kDeg = pi / 180.0;
constexpr double kEps = std::numeric_limits<double>::epsilon();

// Straight-tapered wing: root chord cr, tip chord ct, LE sweep tan_le, apex at x = 0; every x (LE position and
// chord) multiplied by sx (sx = 1/beta builds the Goethert analogue directly). Cosine spanwise, uniform chordwise.
ae::Surface wing(double b, double cr, double ct, double tan_le, int nc, int ns, double sx = 1.0) {
    std::vector<ae::Section> sec;
    for (int j = 0; j <= ns; ++j) {
        const double y = j == ns / 2 ? 0.0 : -0.5 * b * std::cos(pi * j / ns), f = std::abs(y) / (0.5 * b);
        sec.push_back({Vector3d(sx * std::abs(y) * tan_le, y, 0.0), sx * (cr + (ct - cr) * f), 0.0});
    }
    return ae::Surface::from_sections("wing", sec, nc, ae::Spacing::uniform);
}

double lift_slope(const ae::VortexLattice& v, const ae::Reference& ref) {
    const double a = 0.5 * kDeg;
    return v.solve({.alpha_rad = a}, ref).CL / std::sin(a);
}

// 2-norm condition number of the vortex-lattice influence matrix (rebuilt from the public kernel).
double condition(const ae::VortexLattice& v) {
    const int N = v.panel_count();
    Eigen::MatrixXd A(N, N);
    for (int m = 0; m < N; ++m)
        for (int k = 0; k < N; ++k)
            A(k, m) = v.ring_velocity(m, v.control_points()[static_cast<size_t>(k)]).dot(v.normals()[static_cast<size_t>(k)]);
    const Eigen::JacobiSVD<Eigen::MatrixXd> svd(A);
    return svd.singularValues()(0) / svd.singularValues()(N - 1);
}

// Observed order of an error that behaves like C h^p: p = log2(e(2h) / e(h)).
double order(double e_2h, double e_h) { return std::log2(e_2h / e_h); }
}  // namespace

// ---------------------------------------------------------------- gas dynamics

TEST_CASE("[E] isentropic ratios and the area-Mach relation", "[gas]") {
    // Closed forms of a few correctly rounded operations: 16 ulp.
    CHECK_THAT(gas::T0_over_T(2.0), WithinRel(1.8, 16 * kEps));
    CHECK_THAT(gas::p0_over_p(2.0), WithinRel(std::pow(1.8, 3.5), 16 * kEps));
    CHECK_THAT(gas::rho0_over_rho(2.0), WithinRel(std::pow(1.8, 2.5), 16 * kEps));
    CHECK_THAT(gas::area_ratio(1.0), WithinRel(1.0, 16 * kEps));
    CHECK_THAT(gas::area_ratio(2.0), WithinRel(1.6875, 16 * kEps));  // (1/2)(1.5)^3
    // Inverse by bisection to adjacent doubles: |dM| <= (a few ulp of A/A*) / |dA/dM|, below 1e-15 at these points
    // (dA/dM = 1.4 at M = 2 and -3.8 at M = 0.37); 1e-14 leaves a factor 10.
    CHECK_THAT(gas::mach_from_area_ratio(1.6875, true), WithinAbs(2.0, 1e-14));
    const double Msub = gas::mach_from_area_ratio(1.6875, false);
    CHECK(Msub < 1.0);
    CHECK_THAT(gas::area_ratio(Msub), WithinRel(1.6875, 16 * kEps));
    CHECK_THAT(gas::mach_angle(2.0), WithinRel(pi / 6, 16 * kEps));
}

TEST_CASE("[E] normal shock at M = 2", "[gas]") {
    // Exact: p2/p1 = 9/2, rho2/rho1 = 8/3, T2/T1 = 27/16, M2 = 1/sqrt(3); p02/p01 from the audit. <= 10 rounded
    // operations each: 16 ulp.
    const gas::ShockJump s = gas::normal_shock(2.0);
    CHECK_THAT(s.p2_p1, WithinRel(4.5, 16 * kEps));
    CHECK_THAT(s.rho2_rho1, WithinRel(8.0 / 3.0, 16 * kEps));
    CHECK_THAT(s.T2_T1, WithinRel(27.0 / 16.0, 16 * kEps));
    CHECK_THAT(s.M2, WithinRel(1.0 / std::sqrt(3.0), 16 * kEps));
    CHECK_THAT(s.p02_p01, WithinRel(0.7208738614847453532783031, 16 * kEps));
}

TEST_CASE("[P] normal shock: M = 1 is no jump; stagnation pressure falls as M1 grows", "[gas]") {
    const gas::ShockJump s = gas::normal_shock(1.0);
    CHECK_THAT(s.p2_p1, WithinRel(1.0, 16 * kEps));
    CHECK_THAT(s.rho2_rho1, WithinRel(1.0, 16 * kEps));
    CHECK_THAT(s.M2, WithinRel(1.0, 16 * kEps));
    CHECK_THAT(s.p02_p01, WithinRel(1.0, 16 * kEps));
    double prev = 1.0;
    for (double M = 1.1; M < 10.0; M += 0.3) {  // entropy rises: p02/p01 < 1 and decreasing
        const double r = gas::normal_shock(M).p02_p01;
        CHECK(r < prev);
        prev = r;
    }
}

TEST_CASE("[E] oblique shocks: wave angles, pressure jumps and detachment angles", "[gas]") {
    struct Row {
        double M, theta_deg, beta_weak_deg, p_weak, beta_strong_deg, p_strong, theta_max_deg;
    };
    const Row rows[] = {
        {2.0, 10.0, 39.31393184481887080618034, 1.706578604000033394947143, 83.70008037574691413337194,
         4.443807205922838383334809, 22.97353176093793782844955},
        {3.0, 20.0, 37.76363414837577037863753, 3.771257463082659851141362, 82.14667102372231773634299,
         10.13729988361032085077436, 34.07343977560598625325664},
        {1.5, 5.0, 47.8892639187175495820755, 1.277980359707706874370864, 83.98937785258077455996509,
         2.429550790295422513466336, 12.11266888583858896599331},
        {5.0, 30.0, 42.34426479801514524854475, 13.06668857901612862420168, 80.64342348488553536212316,
         28.22907617045927997528198, 41.11766309990078344311656},
    };
    for (const Row& r : rows) {
        INFO("M = " << r.M << ", theta = " << r.theta_deg);
        const double th = r.theta_deg * kDeg;
        // The closed form loses digits in chi = (numerator with terms up to ~1e3 at M = 5)/lambda^3 and in acos:
        // about 1e3 eps in beta; tolerance 1e-12 rad (a formula error would show at > 1e-4).
        const double bw = gas::oblique_beta(r.M, th, false), bs = gas::oblique_beta(r.M, th, true);
        CHECK_THAT(bw, WithinAbs(r.beta_weak_deg * kDeg, 1e-12));
        CHECK_THAT(bs, WithinAbs(r.beta_strong_deg * kDeg, 1e-12));
        CHECK_THAT(gas::oblique_shock(r.M, th, false).jump.p2_p1, WithinRel(r.p_weak, 1e-11));
        CHECK_THAT(gas::oblique_shock(r.M, th, true).jump.p2_p1, WithinRel(r.p_strong, 1e-11));
        // theta(beta) is flat at the maximum, so the closed-form beta_max gives theta_max to rounding: 16 ulp.
        CHECK_THAT(gas::oblique_theta_max(r.M), WithinRel(r.theta_max_deg * kDeg, 16 * kEps));
        // round trip through the forward relation (well conditioned): 1e-14 rad
        CHECK_THAT(gas::oblique_theta(r.M, bw), WithinAbs(th, 1e-14));
        CHECK(bw < gas::oblique_beta_max(r.M));
        CHECK(bs > gas::oblique_beta_max(r.M));
    }
    // zero deflection: Mach wave (weak) or normal shock (strong)
    CHECK(gas::oblique_beta(2.0, 0.0, false) == std::asin(0.5));
    CHECK(gas::oblique_beta(2.0, 0.0, true) == pi / 2);
}

TEST_CASE("[E] Prandtl-Meyer function and its inverse", "[gas]") {
    // nu = k atan(w/k) - atan(w) cancels about a factor 3 at M = 2: 64 ulp.
    CHECK_THAT(gas::prandtl_meyer(2.0), WithinRel(26.37976081341645769409971 * kDeg, 64 * kEps));
    CHECK_THAT(gas::prandtl_meyer(3.0), WithinRel(49.75734674434606666106449 * kDeg, 64 * kEps));
    CHECK(gas::prandtl_meyer(1.0) == 0.0);
    CHECK_THAT(gas::prandtl_meyer_max(), WithinRel(0.5 * pi * (std::sqrt(6.0) - 1.0), 16 * kEps));
    CHECK(gas::prandtl_meyer(1e6) < gas::prandtl_meyer_max());
    // inverse by bisection: |dM| <= (ulps of nu) / (dnu/dM), dnu/dM = 0.33 at M = 2 and 0.18 at M = 3: 1e-14
    CHECK_THAT(gas::mach_from_prandtl_meyer(gas::prandtl_meyer(2.0)), WithinAbs(2.0, 1e-14));
    CHECK_THAT(gas::mach_from_prandtl_meyer(gas::prandtl_meyer(3.0)), WithinAbs(3.0, 1e-14));
}

TEST_CASE("[E] critical pressure coefficient", "[gas]") {
    CHECK(gas::cp_critical(1.0) == 0.0);
    for (double M : {0.5, 0.7, 0.8, 0.9}) {
        const double direct = 2.0 / (1.4 * M * M) * (std::pow((2.0 + 0.4 * M * M) / 2.4, 3.5) - 1.0);
        CHECK_THAT(gas::cp_critical(M), WithinRel(direct, 64 * kEps));
    }
}

TEST_CASE("[I] gas dynamics rejects inputs outside the domain", "[gas]") {
    CHECK_THROWS_AS(gas::normal_shock(0.9), std::invalid_argument);
    CHECK_THROWS_AS(gas::oblique_beta(2.0, 25 * kDeg), std::invalid_argument);  // above theta_max = 22.97 deg
    CHECK_THROWS_AS(gas::oblique_beta(2.0, -1 * kDeg), std::invalid_argument);
    CHECK_THROWS_AS(gas::prandtl_meyer(0.5), std::invalid_argument);
    CHECK_THROWS_AS(gas::mach_from_prandtl_meyer(3.0), std::invalid_argument);  // > nu_max = 2.277 rad
    CHECK_THROWS_AS(gas::mach_from_area_ratio(0.5, true), std::invalid_argument);
    CHECK_THROWS_AS(gas::T0_over_T(2.0, 1.0), std::invalid_argument);
}

// ---------------------------------------------------------------- 2D supersonic aerofoils

TEST_CASE("[E] shock-expansion theory on the flat plate and diamond aerofoils", "[supersonic2d]") {
    struct Row {
        ae::Polygon2D sec;
        double M, alpha_deg, cl, cd, cm;
    };
    const Row rows[] = {
        {ae::flat_plate_section(), 3.0, 5.0, 0.1243454997070318412989207, 0.01087882158483139073092629,
         -0.0624102396575795266794489},
        {ae::flat_plate_section(), 2.0, 10.0, 0.4075028519193657113528274, 0.07185374750903045657284287,
         -0.2068946201291299885524129},
        {ae::diamond_section(0.05), 2.0, 0.0, 0.0, 0.005780040354894668201815773, 0.0},
        {ae::diamond_section(0.05), 2.0, 3.0, 0.1215763062691005611472663, 0.01219718714515499918378229,
         -0.05719013782010654644125129},
        {ae::diamond_section(0.04), 1.5, 2.0, 0.1260973177027152606918577, 0.01018299839698586369291976,
         -0.05992756081082715487211143},
    };
    for (const Row& r : rows) {
        INFO("M = " << r.M << ", alpha = " << r.alpha_deg);
        const auto s = ae::supersonic_section(r.sec, r.M, r.alpha_deg * kDeg, ae::SupersonicTheory::shock_expansion);
        // Inherits the oblique-shock closed form's ~1e-12 (above) through p2/p1 ~ 1e-11 relative; cl, cd and cm are
        // O(0.01-0.4), so 1e-11 absolute.
        CHECK_THAT(s.cl, WithinAbs(r.cl, 1e-11));
        CHECK_THAT(s.cd, WithinAbs(r.cd, 1e-11));
        CHECK_THAT(s.cm_le, WithinAbs(r.cm, 1e-11));
    }
}

TEST_CASE("[P] flat plate: the force is normal to the plate and acts at mid-chord", "[supersonic2d]") {
    for (auto th : {ae::SupersonicTheory::linear, ae::SupersonicTheory::second_order, ae::SupersonicTheory::shock_expansion}) {
        for (double a : {2 * kDeg, 8 * kDeg}) {
            const auto s = ae::supersonic_section(ae::flat_plate_section(), 2.5, a, th);
            CHECK_THAT(s.cd, WithinRel(s.cl * std::tan(a), 64 * kEps));
            CHECK_THAT(s.cm_le, WithinRel(-0.5 * s.cl / std::cos(a), 64 * kEps));
        }
    }
}

TEST_CASE("[E] linear theory reproduces Ackeret's closed forms", "[supersonic2d]") {
    const double M = 2.0, B = std::sqrt(3.0), a = 4 * kDeg;
    // flat plate: Cp_lower - Cp_upper = 4 a / B, normal to the plate
    const auto p = ae::supersonic_section(ae::flat_plate_section(), M, a, ae::SupersonicTheory::linear);
    CHECK_THAT(p.cl, WithinRel(4 * a / B * std::cos(a), 64 * kEps));
    CHECK_THAT(p.cd, WithinRel(4 * a / B * std::sin(a), 64 * kEps));
    // diamond at zero incidence, panels at +-atan(t): cd = 4 t atan(t) / B (Ackeret 4 t^2 / B to O(t^4))
    for (double t : {0.02, 0.06}) {
        const auto d = ae::supersonic_section(ae::diamond_section(t), M, 0.0, ae::SupersonicTheory::linear);
        CHECK_THAT(d.cd, WithinRel(4 * t * std::atan(t) / B, 64 * kEps));
        CHECK(std::abs(d.cl) <= 64 * kEps * d.cd);
    }
}

TEST_CASE("[A] linear and second-order theory approach shock-expansion at orders 2 and 3", "[supersonic2d]") {
    // Per-panel Cp on a flat plate at M = 2: linear misses the C2 a^2 term (order 2); Busemann agrees with the
    // isentropic compression to a^2 and the shock adds entropy at a^3 (audit), so its error is order 3. Observed
    // order from a and a/2: the next term is O(a) relative, a few percent here, so +-0.1.
    const double M = 2.0;
    auto cp = [&](ae::SupersonicTheory th, double a, bool lower) {
        const auto s = ae::supersonic_section(ae::flat_plate_section(), M, a, th);
        return lower ? s.cp_lower[0] : s.cp_upper[0];
    };
    for (bool lower : {true, false}) {  // compression (shock) and expansion (Prandtl-Meyer)
        INFO((lower ? "lower (shock)" : "upper (expansion)"));
        double e_lin[2], e_bus[2];
        for (int k = 0; k < 2; ++k) {
            const double a = 0.02 / (1 << k), se = cp(ae::SupersonicTheory::shock_expansion, a, lower);
            e_lin[k] = std::abs(cp(ae::SupersonicTheory::linear, a, lower) - se);
            e_bus[k] = std::abs(cp(ae::SupersonicTheory::second_order, a, lower) - se);
        }
        CHECK(std::abs(order(e_lin[0], e_lin[1]) - 2.0) < 0.1);
        CHECK(std::abs(order(e_bus[0], e_bus[1]) - 3.0) < 0.1);
    }
}

TEST_CASE("[C] polygonal biconvex section converges to the exact linear-theory drag at second order", "[supersonic2d]") {
    // Panel chords of the parabola carry its exact midpoint slope s, and linear theory integrates atan(s) s: the
    // midpoint rule, error O(1/n^2). Exact: cd = ((4t^2 + 1) atan(2t) - 2t) / (t B) (-> 16 t^2 / (3 B) as t -> 0).
    const double M = 2.0, B = std::sqrt(3.0), t = 0.05;
    const double exact = ((4 * t * t + 1) * std::atan(2 * t) - 2 * t) / (t * B);
    CHECK_THAT(exact, WithinRel(16 * t * t / (3 * B), 0.01));  // the thin-aerofoil limit, O(t^2) = 0.25 % here
    double e_prev = 0.0;
    for (int n : {8, 16, 32}) {
        const double cd = ae::supersonic_section(ae::biconvex_section(t, n), M, 0.0, ae::SupersonicTheory::linear).cd;
        const double e = std::abs(cd - exact);
        if (e_prev > 0.0) CHECK(std::abs(order(e_prev, e) - 2.0) < 0.05);
        e_prev = e;
    }
}

TEST_CASE("[I] supersonic sections reject bad input and detached shocks", "[supersonic2d]") {
    CHECK_THROWS_AS(ae::supersonic_section(ae::flat_plate_section(), 0.9, 0.0, ae::SupersonicTheory::linear),
                    std::invalid_argument);
    ae::Polygon2D bad = ae::flat_plate_section();
    bad.upper.back() = Eigen::Vector2d(0.9, 0.0);
    CHECK_THROWS_AS(ae::supersonic_section(bad, 2.0, 0.0, ae::SupersonicTheory::linear), std::invalid_argument);
    // a 30 % diamond turns the flow by 16.7 deg at the nose: above theta_max(M = 1.5) = 12.1 deg
    CHECK_THROWS_AS(ae::supersonic_section(ae::diamond_section(0.6), 1.5, 0.0, ae::SupersonicTheory::shock_expansion),
                    std::invalid_argument);
    CHECK_THROWS_AS(ae::diamond_section(0.0), std::invalid_argument);
    CHECK_THROWS_AS(ae::biconvex_section(0.05, 0), std::invalid_argument);
}

// ---------------------------------------------------------------- Prandtl-Glauert-Goethert vortex lattice

TEST_CASE("[E] Goethert: a wing at Mach M is its x-stretched analogue at Mach 0", "[vlm][compressible]") {
    // A rectangle (b = 4, c = 1) and a swept tapered wing (40 deg LE, taper 0.3) at M = 0.8 (beta = 0.6), each
    // against the incompressible wing with every x divided by beta, built directly (more sweep, lower AR). Same
    // influence matrix to rounding -> same circulation, same lift and Cm(x_ref) = beta Cm'(x_ref / beta) (moment
    // arms scale with beta). For a planar wing and wake every bound segment sees only w perturbations, so the
    // u = u'/beta scaling never enters here; the kernel test below checks it. Tolerance 64 kappa eps relative (the
    // two inputs agree to a few ulp; kappa from the SVD).
    const double M = 0.8, beta = 0.6, b = 4.0, xr = 0.9;
    struct W {
        double cr, ct, tan_le;
    };
    for (const W& g : {W{1.0, 1.0, 0.0}, W{1.6, 0.48, std::tan(40 * kDeg)}}) {
        INFO("tan(LE sweep) = " << g.tan_le);
        const ae::VortexLattice vm({wing(b, g.cr, g.ct, g.tan_le, 4, 12)}, Vector3d::UnitX(), M);
        const ae::VortexLattice v0({wing(b, g.cr, g.ct, g.tan_le, 4, 12, 1.0 / beta)});
        const double tol = 64 * condition(v0) * kEps;
        INFO("kappa = " << condition(v0));
        const ae::Reference rm{b, 1.0, b, Vector3d(xr, 0, 0)}, r0{b, 1.0, b, Vector3d(xr / beta, 0, 0)};
        const double a = 3 * kDeg;
        const auto pm = vm.solve({.alpha_rad = a}, rm), mm = vm.solve({.alpha_rad = -a}, rm);
        const auto p0 = v0.solve({.alpha_rad = a}, r0), m0 = v0.solve({.alpha_rad = -a}, r0);
        CHECK((pm.gamma - p0.gamma).norm() <= tol * p0.gamma.norm());
        for (const auto& [x, y] : {std::pair{pm, p0}, std::pair{mm, m0}}) {
            CHECK_THAT(x.CL, WithinRel(y.CL, tol));
            CHECK_THAT(x.Cm, WithinAbs(beta * y.Cm, tol * std::abs(y.CL)));  // Cm may be near 0: scale by CL
            CHECK_THAT(x.CDi_trefftz, WithinRel(y.CDi_trefftz, tol));  // same Gamma(y): same induced drag
        }
    }
}

TEST_CASE("[P] the compressible ring kernel is irrotational, satisfies linear continuity and keeps circulation",
          "[vlm][compressible]") {
    // Velocity of one trailing-edge ring (with wake legs) at M = 0.8, at points off the vortex lines. Linearised
    // compressible flow: beta^2 du/dx + dv/dy + dw/dz = 0 and curl = 0. A wrong x scaling of u (u' or beta u')
    // breaks both at O(1). 4th-order central differences, h = 1e-3: truncation ~h^4 |f^(5)| ~ 1e-12 and rounding
    // ~eps/h ~ 1e-13 relative to the velocity gradients (~1 here); tolerance 1e-9. Circulation around a bound edge:
    // periodic trapezoid rule on a circle of radius 0.05 (spectrally accurate; 1e-10 with 400 points).
    const double M = 0.8, beta = 0.6;
    std::vector<ae::Section> sec{{Vector3d(0, -1, 0), 1.0, 0.0}, {Vector3d(0, 1, 0), 1.0, 0.0}};
    const ae::VortexLattice v({ae::Surface::from_sections("one", sec, 1, ae::Spacing::uniform)}, Vector3d::UnitX(), M);
    auto vel = [&](const Vector3d& P) { return v.ring_velocity(0, P); };
    auto d = [&](const Vector3d& P, int axis) {  // 4th-order derivative of the velocity along axis
        const double h = 1e-3;
        Vector3d e = Vector3d::Zero();
        e(axis) = h;
        return Vector3d((-vel(P + 2 * e) + 8 * vel(P + e) - 8 * vel(P - e) + vel(P - 2 * e)) / (12 * h));
    };
    for (const Vector3d& P : {Vector3d(0.6, 0.3, 0.2), Vector3d(-0.4, -0.7, -0.3), Vector3d(2.0, 0.5, 0.1)}) {
        INFO("P = " << P.transpose());
        const Vector3d dx = d(P, 0), dy = d(P, 1), dz = d(P, 2);
        const double scale = dx.norm() + dy.norm() + dz.norm();
        CHECK(std::abs(beta * beta * dx.x() + dy.y() + dz.z()) <= 1e-9 * scale);
        CHECK(std::abs(dy.x() - dx.y()) <= 1e-9 * scale);  // curl = 0
        CHECK(std::abs(dz.x() - dx.z()) <= 1e-9 * scale);
        CHECK(std::abs(dz.y() - dy.z()) <= 1e-9 * scale);
    }
    // the bound (front) vortex of the ring lies at x = 1/4 along y: loop in the x-z plane around its midpoint
    const Vector3d c(0.25, 0.0, 0.0);
    const int n = 400;
    const double r = 0.05;
    double circ = 0.0;
    for (int k = 0; k < n; ++k) {
        const double t = 2 * pi * k / n;
        const Vector3d P = c + r * Vector3d(std::cos(t), 0.0, std::sin(t)), dl = r * Vector3d(-std::sin(t), 0.0, std::cos(t));
        circ += vel(P).dot(dl) * (2 * pi / n);
    }
    CHECK_THAT(std::abs(circ), WithinAbs(1.0, 1e-10));
}

TEST_CASE("[A] a very long compressible wing tends to the 2D Prandtl-Glauert slope 2 pi / beta", "[vlm][compressible]") {
    // The x-stretched plate is still a plate, where the 1/4-3/4 rule is exact (Gate 3); legs at +-B/2 add ~c/B.
    const double B = 1e6;
    std::vector<ae::Section> sec{{Vector3d(0, -B / 2, 0), 1.0, 0.0}, {Vector3d(0, B / 2, 0), 1.0, 0.0}};
    for (double M : {0.5, 0.8}) {
        const ae::VortexLattice v({ae::Surface::from_sections("plate", sec, 6, ae::Spacing::uniform)}, Vector3d::UnitX(), M);
        const ae::Reference ref{B, 1.0, B, Vector3d(0.25, 0, 0)};
        CHECK_THAT(lift_slope(v, ref), WithinRel(2 * pi / std::sqrt(1 - M * M), 1e-5));
        CHECK(std::abs(v.solve({.alpha_rad = 2 * kDeg}, ref).Cm) <= 1e-5);  // aerodynamic centre stays at c/4
    }
}

TEST_CASE("[A] compressible elliptic wing approaches lifting-line theory, 2 pi AR / (beta AR + 2)", "[vlm][compressible]") {
    // The analogue is an elliptic wing of AR' = beta AR, so Gate 3's allowance applies at AR' >= 20.
    const double M = 0.8, beta = 0.6;
    double prev = 1.0;
    for (double ARp : {20.0, 40.0}) {
        const double AR = ARp / beta, b = 10.0, S = b * b / AR, c0 = 4 * S / (pi * b);
        const ae::VortexLattice v({ae::elliptic_surface(b, c0, 4, 60)}, Vector3d::UnitX(), M);
        const ae::Reference ref{S, c0, b, Vector3d(0.25 * c0, 0, 0)};
        const double dev = std::abs(lift_slope(v, ref) / (2 * pi * AR / (beta * AR + 2)) - 1.0);
        CHECK(dev <= 0.02);
        CHECK(dev < prev);
        prev = dev;
    }
}

TEST_CASE("[I] the compressible vortex lattice is subsonic only", "[vlm][compressible]") {
    CHECK_THROWS_AS(ae::VortexLattice({wing(4, 1, 1, 0, 2, 4)}, Vector3d::UnitX(), 1.0), std::invalid_argument);
    CHECK_THROWS_AS(ae::VortexLattice({wing(4, 1, 1, 0, 2, 4)}, Vector3d::UnitX(), -0.1), std::invalid_argument);
}
