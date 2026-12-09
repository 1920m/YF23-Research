// Gate 2: rigid-body dynamics against exact solutions. Algebra checked in scripts/audit/02_rigid_body.py
// (SymPy); 30-digit values from mpmath there.
#include <yf23_physics/core/elliptic.hpp>
#include <yf23_physics/core/quaternion.hpp>
#include <yf23_physics/flight/ode.hpp>
#include <yf23_physics/flight/rigid_body.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
namespace fl = yf23::flight;
namespace qt = yf23::quat;
namespace num = yf23::num;
using fl::State13;
using Eigen::Vector3d;

namespace {
// DP5(4) with rtol = atol = 1e-13 on smooth, non-chaotic problems: ~1e3 steps of local error <= 1e-13 and no
// exponential error growth (motion on tori / periodic orbits) -> global error <~ 1e-10 for O(1) quantities.
constexpr double kTight = 1e-13;
constexpr double kExactTol = 1e-10;
const num::Dp54Options kOpts{.rtol = kTight, .atol = kTight};

fl::MassProperties diag_body(double a, double b, double c, double m = 1.0) {
    return fl::MassProperties::make(m, Vector3d(a, b, c).asDiagonal());
}
State13 spinning(const Vector3d& w0) { return fl::pack(Vector3d::Zero(), Vector3d::Zero(), qt::identity(), w0); }

State13 flat(const fl::MassProperties& mp, const State13& x, double t0, double t1, double g = 0.0,
             const fl::Loads& loads = {}) {
    auto f = [&](double, const State13& s) { return fl::flat_earth_derivative(s, mp, loads, g); };
    return num::dp54_integrate(f, t0, x, t1, kOpts);
}

// Landau & Lifshitz sec. 37: I1 < I2 < I3, M^2 > 2E I2, t measured from w2 = 0 with w1, w3 > 0.
Vector3d ll_omega(const Vector3d& I, const Vector3d& w0, double t) {
    const double E2 = I.dot(w0.cwiseProduct(w0));       // 2E
    const double M2 = I.cwiseProduct(w0).squaredNorm();  // |L|^2
    const double I1 = I(0), I2 = I(1), I3 = I(2);
    const double A1 = std::sqrt((E2 * I3 - M2) / (I1 * (I3 - I1)));
    const double A2 = std::sqrt((E2 * I3 - M2) / (I2 * (I3 - I2)));
    const double A3 = std::sqrt((M2 - E2 * I1) / (I3 * (I3 - I1)));
    const double s = std::sqrt((I3 - I2) * (M2 - E2 * I1) / (I1 * I2 * I3));
    const double m = (I2 - I1) * (E2 * I3 - M2) / ((I3 - I2) * (M2 - E2 * I1));
    const auto j = yf23::special::jacobi_sncndn(s * t, m);
    return {A1 * j.cn, A2 * j.sn, A3 * j.dn};
}
}  // namespace

TEST_CASE("[E] torque-free asymmetric body follows the Jacobi elliptic solution", "[rigid_body]") {
    // Case 1, I = (1, 2, 3), w0 = (1, 0, 1): A = (1, 1, 1), s = 1, k^2 = 1/3; mpmath values at t = 0.7 and 10.
    const auto mp = diag_body(1, 2, 3);
    State13 x = spinning({1.0, 0.0, 1.0});
    x = flat(mp, x, 0.0, 0.7);
    CHECK((fl::w_of(x) - Vector3d(0.775800325013108756966371235028, 0.630978490686928898874384142613,
                                  0.931283369744935221423656001379))
              .cwiseAbs()
              .maxCoeff() <= kExactTol);
    x = flat(mp, x, 0.7, 10.0);
    CHECK((fl::w_of(x) - Vector3d(-0.921069998444332242515558387201, 0.38939704411533198020243013872,
                                  0.974400660583082425017336221834))
              .cwiseAbs()
              .maxCoeff() <= kExactTol);

    // Case 2, I = (2, 3, 5), w0 = (0.5, 0, 0.8): general amplitudes; the C++ Jacobi functions over 0..20 s.
    const Vector3d I2(2, 3, 5), w02(0.5, 0.0, 0.8);
    const auto mp2 = diag_body(I2(0), I2(1), I2(2));
    State13 y = spinning(w02);
    double worst = 0.0;
    for (int k = 1; k <= 40; ++k) {
        y = flat(mp2, y, 0.5 * (k - 1), 0.5 * k);
        worst = std::max(worst, (fl::w_of(y) - ll_omega(I2, w02, 0.5 * k)).cwiseAbs().maxCoeff());
    }
    CHECK(worst <= kExactTol);
}

TEST_CASE("[E] symmetric top: transverse rate precesses at (I3 - I1)/I1 w3", "[rigid_body]") {
    // I1 = I2 = 2, I3 = 3, w0 = (0.3, 0, 1): Omega = 0.5 rad/s, w = (0.3 cos 0.5t, 0.3 sin 0.5t, 1).
    const auto mp = diag_body(2, 2, 3);
    State13 x = spinning({0.3, 0.0, 1.0});
    double worst = 0.0;
    for (int k = 1; k <= 20; ++k) {
        x = flat(mp, x, k - 1.0, k);
        const double t = k;
        worst = std::max(worst, (fl::w_of(x) - Vector3d(0.3 * std::cos(0.5 * t), 0.3 * std::sin(0.5 * t), 1.0))
                                    .cwiseAbs()
                                    .maxCoeff());
    }
    CHECK(worst <= kExactTol);
}

TEST_CASE("[A] spin about the intermediate axis is unstable at the linearised rate", "[rigid_body]") {
    // lambda = w2 sqrt((I2 - I1)(I3 - I2)/(I1 I3)) = 1/sqrt(3) for I = (1, 2, 3), w2 = 1. Contamination of the
    // measured rate over [10, 20] s: decaying mode e^(-2 lambda 10) ~ 1e-5; nonlinearity |e|^2 with |e| <= 1e-3
    // at 20 s -> ~1e-6; integration error ~1e-10 / 3e-6. Relative tolerance 1e-3 is a wide margin.
    const auto mp = diag_body(1, 2, 3);
    State13 x = spinning({1e-8, 1.0, 1e-8});
    x = flat(mp, x, 0.0, 10.0);
    const double e10 = std::hypot(fl::w_of(x)(0), fl::w_of(x)(2));
    x = flat(mp, x, 10.0, 20.0);
    const double e20 = std::hypot(fl::w_of(x)(0), fl::w_of(x)(2));
    CHECK_THAT(std::log(e20 / e10) / 10.0, WithinRel(1.0 / std::sqrt(3.0), 1e-3));
}

TEST_CASE("[E] free fall in uniform gravity", "[rigid_body]") {
    const double g = 9.80665, T = 10.0;
    const auto mp = diag_body(1, 2, 3, 1000.0);
    const qt::Quat q0 = qt::from_euler321(0.1, 0.2, 0.3);
    const Vector3d r0(10.0, -20.0, -3000.0), vB0(100.0, 5.0, -3.0);
    const Vector3d vN0 = qt::to_dcm(q0) * vB0;
    const Vector3d r_exact = r0 + vN0 * T + 0.5 * g * T * T * Vector3d::UnitZ();
    auto f = [&](double, const State13& s) { return fl::flat_earth_derivative(s, mp, {}, g); };

    // No rotation: r is quadratic and v_B linear in t, which RK4 integrates exactly. Only rounding remains:
    // 100 steps x a few ulp of |r| ~ 3e3 m -> ~1e-10 m, i.e. ~4e-14 relative. Tolerance 1e-12 relative.
    const State13 x = num::rk4_integrate(f, 0.0, fl::pack(r0, vB0, q0, Vector3d::Zero()), T, 100);
    CHECK((fl::r_of(x) - r_exact).norm() <= 1e-12 * r_exact.norm());

    // Spinning about the principal z axis (w constant): v_B now rotates, the NED path must not change.
    const State13 y = num::dp54_integrate(f, 0.0, fl::pack(r0, vB0, q0, Vector3d(0.0, 0.0, 0.5)), T, kOpts);
    CHECK((fl::r_of(y) - r_exact).norm() <= kExactTol * r_exact.norm());
}

TEST_CASE("[E] constant body rate: q(t) = q0 (x) exp(w t / 2)", "[rigid_body]") {
    const auto mp = diag_body(2, 2, 2);  // isotropic: w x I w = 0, so w stays constant
    const Vector3d w(0.3, -0.4, 1.2);
    const qt::Quat q0 = qt::from_euler321(0.2, -0.1, 0.4);
    State13 x = flat(mp, fl::pack(Vector3d::Zero(), Vector3d::Zero(), q0, w), 0.0, 10.0);
    const qt::Quat q_exact = qt::multiply(q0, qt::from_axis_angle(w.normalized(), w.norm() * 10.0));
    CHECK((qt::to_dcm(fl::q_of(x).normalized()) - qt::to_dcm(q_exact)).cwiseAbs().maxCoeff() <= kExactTol);

    x = flat(mp, fl::pack(Vector3d::Zero(), Vector3d::Zero(), qt::identity(), Vector3d(0, 0, 0.2)), 0.0, 3.0);
    CHECK((qt::to_euler321(fl::q_of(x).normalized()) - Vector3d(0.0, 0.0, 0.6)).cwiseAbs().maxCoeff() <= kExactTol);
}

TEST_CASE("[C] torque-free problem: RK4 is 4th order, DP5 is 5th order", "[rigid_body]") {
    // Error = max |w - w_exact| over t = 0.4, 0.8, ..., 2.0 (case 1). Tolerances on the observed order as in
    // test_numerics.cpp: next term O(h) relative, h <= 0.025 -> |p - 4| <= 0.2, |p - 5| <= 0.3.
    const auto mp = diag_body(1, 2, 3);
    const Vector3d I(1, 2, 3), w0(1.0, 0.0, 1.0);
    auto f = [&](double, const State13& s) { return fl::flat_earth_derivative(s, mp, {}, 0.0); };
    auto err = [&](long n_per_segment, bool dp5) {
        State13 x = spinning(w0);
        double worst = 0.0;
        const double h = 0.4 / static_cast<double>(n_per_segment);
        for (int k = 1; k <= 5; ++k) {
            for (long i = 0; i < n_per_segment; ++i) x = dp5 ? num::dp5_step(f, 0.0, x, h) : num::rk4_step(f, 0.0, x, h);
            worst = std::max(worst, (fl::w_of(x) - ll_omega(I, w0, 0.4 * k)).cwiseAbs().maxCoeff());
        }
        return worst;
    };
    CHECK_THAT(std::log2(err(16, false) / err(32, false)), WithinAbs(4.0, 0.2));
    CHECK_THAT(std::log2(err(4, true) / err(8, true)), WithinAbs(5.0, 0.3));
}

TEST_CASE("[P] invariants drift at the method's order; |q| = 1 exactly with renormalisation", "[rigid_body]") {
    const auto mp = diag_body(1, 2, 3);
    const State13 x0 = spinning({1.0, 0.0, 1.0});
    auto f = [&](double, const State13& s) { return fl::flat_earth_derivative(s, mp, {}, 0.0); };
    const double E0 = fl::rotational_energy(mp, fl::w_of(x0));
    const Vector3d H0 = fl::angular_momentum_B(mp, fl::w_of(x0));  // = H_N at t = 0 (q = identity)

    // RK4 energy drift after 20 s at h = 0.1 and 0.05: observed order >= 3.8 (theory: 4).
    auto dE = [&](long n) {
        return std::abs(fl::rotational_energy(mp, fl::w_of(num::rk4_integrate(f, 0.0, x0, 20.0, n))) - E0);
    };
    CHECK(std::log2(dE(200) / dE(400)) >= 3.8);

    // DP5(4) at 1e-13: energy and the INERTIAL angular momentum C_NB I w (couples attitude and rates).
    const State13 x = num::dp54_integrate(f, 0.0, x0, 20.0, kOpts);
    CHECK_THAT(fl::rotational_energy(mp, fl::w_of(x)), WithinRel(E0, kExactTol));
    const Vector3d HN = qt::to_dcm(fl::q_of(x).normalized()) * fl::angular_momentum_B(mp, fl::w_of(x));
    CHECK((HN - H0).norm() <= kExactTol * H0.norm());

    // |q| drift without renormalisation, constant w (isotropic body): RK4's amplification for a skew generator
    // gives |q|^2 - 1 ~ -n theta^6/72, theta = |w| h / 2 -> global O(h^5). Require order >= 4 (ratio >= 16).
    const auto iso = diag_body(2, 2, 2);
    auto g = [&](double, const State13& s) { return fl::flat_earth_derivative(s, iso, {}, 0.0); };
    const State13 xr = fl::pack(Vector3d::Zero(), Vector3d::Zero(), qt::identity(), Vector3d(0.3, -0.4, 1.2));
    auto dq = [&](long n) { return std::abs(fl::q_of(num::rk4_integrate(g, 0.0, xr, 20.0, n)).norm() - 1.0); };
    CHECK(dq(200) / dq(400) >= 16.0);
    // With renormalisation after every step |q| is 1 to rounding (normalize leaves <= ~2 ulp): 1e-15.
    const State13 xn = num::rk4_integrate(g, 0.0, xr, 20.0, 200, [](State13& s) { fl::normalize_quaternion(s); });
    CHECK_THAT(fl::q_of(xn).norm(), WithinAbs(1.0, 1e-15));
}

TEST_CASE("[E] circular orbit with spherical gravity closes after 2 pi sqrt(r^3/mu)", "[rigid_body][round_earth]") {
    // DP5(4) at rtol 1e-12 over one orbit (~10^2-10^3 steps); the phase error dominates. Tolerance 1e-8 relative
    // (10^4 x rtol), the same allowance as the ECI/ECEF test below.
    const double mu = fl::wgs84::mu_m3_s2, r0 = 7.0e6;
    const double v0 = std::sqrt(mu / r0), T = 2.0 * std::numbers::pi * std::sqrt(r0 * r0 * r0 / mu);
    const auto mp = diag_body(1, 2, 3, 500.0);
    auto f = [&](double, const State13& s) { return fl::eci_derivative(s, mp, {}, mu); };
    const num::Dp54Options opt{.rtol = 1e-12, .atol = 1e-12};
    State13 x = fl::pack(Vector3d(r0, 0, 0), Vector3d(0, v0, 0), qt::identity(), Vector3d(0.01, 0, 0));
    for (int k = 1; k <= 8; ++k) {
        x = num::dp54_integrate(f, T * (k - 1) / 8, x, T * k / 8, opt);
        CHECK_THAT(fl::r_of(x).norm(), WithinRel(r0, 1e-8));
    }
    CHECK((fl::r_of(x) - Vector3d(r0, 0, 0)).norm() <= 1e-8 * r0);
}

TEST_CASE("[P] ECI and rotating-ECEF formulations give the same trajectory", "[rigid_body][round_earth]") {
    // Same body, same body-fixed loads, frames coincident at t = 0. After T the ECEF state must equal the ECI
    // state seen from axes turned by theta = omega T. Both runs at rtol 1e-12: tolerance 1e-8 relative.
    const double mu = fl::wgs84::mu_m3_s2, om = fl::wgs84::omega_rad_s, T = 600.0;
    Eigen::Matrix3d I;
    I << 2e4, 0, -1e3, 0, 1e5, 0, -1e3, 0, 1.1e5;
    const auto mp = fl::MassProperties::make(1e4, I);
    const fl::Loads loads{Vector3d(2e3, 0.0, 300.0), Vector3d(5.0, -3.0, 2.0)};
    const Vector3d W(0, 0, om), rI0(6.4e6, 0.0, 1.0e6), vI0(0.0, 7.6e3, 500.0), w0(0.02, -0.01, 0.03);
    const qt::Quat q0 = qt::from_euler321(0.3, -0.2, 1.0);
    const num::Dp54Options opt{.rtol = 1e-12, .atol = 1e-12};

    auto fI = [&](double, const State13& s) { return fl::eci_derivative(s, mp, loads, mu); };
    auto fE = [&](double, const State13& s) { return fl::ecef_derivative(s, mp, loads, mu, om); };
    const State13 xI = num::dp54_integrate(fI, 0.0, fl::pack(rI0, vI0, q0, w0), T, opt);
    const State13 xE = num::dp54_integrate(fE, 0.0, fl::pack(rI0, Vector3d(vI0 - W.cross(rI0)), q0, w0), T, opt);

    const Eigen::Matrix3d C_EI = qt::to_dcm(qt::from_axis_angle(Vector3d::UnitZ(), -om * T));
    const Vector3d r_expect = C_EI * fl::r_of(xI);
    const Vector3d v_expect = C_EI * (fl::v_of(xI) - W.cross(fl::r_of(xI)));
    CHECK((fl::r_of(xE) - r_expect).norm() <= 1e-8 * r_expect.norm());
    CHECK((fl::v_of(xE) - v_expect).norm() <= 1e-8 * v_expect.norm());
    CHECK((qt::to_dcm(fl::q_of(xE).normalized()) - C_EI * qt::to_dcm(fl::q_of(xI).normalized())).cwiseAbs().maxCoeff() <=
          1e-8);
    CHECK((fl::w_of(xE) - fl::w_of(xI)).norm() <= 1e-8 * fl::w_of(xI).norm());
}

TEST_CASE("[I] invalid mass properties are rejected", "[rigid_body]") {
    const Eigen::Matrix3d I = Vector3d(1, 2, 3).asDiagonal();
    CHECK_THROWS_AS(fl::MassProperties::make(0.0, I), std::invalid_argument);
    CHECK_THROWS_AS(fl::MassProperties::make(std::numeric_limits<double>::quiet_NaN(), I), std::invalid_argument);
    Eigen::Matrix3d A = I;
    A(0, 1) = 0.5;  // not symmetric
    CHECK_THROWS_AS(fl::MassProperties::make(1.0, A), std::invalid_argument);
    CHECK_THROWS_AS(fl::MassProperties::make(1.0, Vector3d(1, -1, 2).asDiagonal()), std::invalid_argument);
    CHECK_THROWS_AS(fl::MassProperties::make(1.0, Vector3d(1, 1, 3).asDiagonal()), std::invalid_argument);  // 3 > 1 + 1
    CHECK_NOTHROW(fl::MassProperties::make(1.0, Vector3d(1, 1, 2).asDiagonal()));  // flat plate: equality allowed
}
