// Gate 2: Jacobi elliptic functions, quaternions, Runge-Kutta integrators.
// 30-digit references: scripts/audit/02_rigid_body.py (mpmath).
#include <yf23_physics/core/elliptic.hpp>
#include <yf23_physics/core/quaternion.hpp>
#include <yf23_physics/flight/ode.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <Eigen/Geometry>

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
namespace sp = yf23::special;
namespace qt = yf23::quat;
namespace num = yf23::num;

TEST_CASE("[R] Jacobi sn, cn, dn agree with mpmath", "[elliptic]") {
    // phi_0 carries an absolute rounding error of about (N + 2) eps max(|u|, 1) from the Landen recursion
    // (N <= 6 levels): 8 * 2.2e-16 * 5 = 9e-15 for |u| <= 5. sn, cn, dn inherit it: tolerance 2e-14.
    struct Ref {
        double u, m, sn, cn, dn;
    };
    constexpr Ref refs[] = {
        {0.3, 0.5, 0.293412733168455387861765774833, 0.955985861827787074250567758975, 0.978240504174361203773215384859},
        {1.7, 0.9, 0.952230542108018659796799687878, 0.305380082318197206388598313488, 0.42887211987841085571004071591},
        {-2.4, 0.25, -0.807561869532980359831921824296, -0.589782864176637135758163219306,
         0.914855702676164883026932469086},
        {5.0, 0.99, 0.985572808289661042044767232351, -0.169252000165525496703622955338,
         0.195856521883828857949470076718},
        {0.8, 0.0, 0.717356090899522761627174610581, 0.696706709347165420920749981642, 1.0},
    };
    for (const auto& r : refs) {
        const auto j = sp::jacobi_sncndn(r.u, r.m);
        CHECK_THAT(j.sn, WithinAbs(r.sn, 2e-14));
        CHECK_THAT(j.cn, WithinAbs(r.cn, 2e-14));
        CHECK_THAT(j.dn, WithinAbs(r.dn, 2e-14));
    }
    // K(1/3) = (4K/s)/4 from the audit (s = 1 for the I = (1, 2, 3) body). One AGM, a few ulp: 1e-15 relative.
    CHECK_THAT(sp::ellipk(1.0 / 3.0), WithinRel(1.7339168852579350250849223256675, 1e-15));
    CHECK_THAT(sp::ellipk(0.0), WithinRel(std::numbers::pi / 2, 1e-16));
}

TEST_CASE("[P] Jacobi identities, quarter period and the m = 0, 1 limits", "[elliptic]") {
    // sn^2 + cn^2 = 1 and dn^2 + m sn^2 = 1 (A&S 16.9.1): a few roundings of O(1) numbers -> 1e-15.
    for (double m : {0.0, 0.1, 0.5, 0.9, 0.999}) {
        for (double u = -6.0; u <= 6.0; u += 0.37) {
            const auto j = sp::jacobi_sncndn(u, m);
            CHECK_THAT(j.sn * j.sn + j.cn * j.cn, WithinAbs(1.0, 1e-15));
            CHECK_THAT(j.dn * j.dn + m * j.sn * j.sn, WithinAbs(1.0, 1e-15));
        }
        if (m < 1.0) {  // sn(K) = 1, cn(K) = 0: K has ~1 ulp error; sn is flat there, cn has slope -sqrt(1 - m)
            const auto j = sp::jacobi_sncndn(sp::ellipk(m), m);
            CHECK_THAT(j.sn, WithinAbs(1.0, 1e-15));
            CHECK_THAT(j.cn, WithinAbs(0.0, 1e-14));
        }
    }
    const auto j0 = sp::jacobi_sncndn(1.1, 0.0);
    CHECK_THAT(j0.sn, WithinAbs(std::sin(1.1), 1e-16));
    CHECK_THAT(j0.dn, WithinAbs(1.0, 0.0));
    const auto j1 = sp::jacobi_sncndn(1.1, 1.0);
    CHECK_THAT(j1.sn, WithinAbs(std::tanh(1.1), 1e-16));
    CHECK_THAT(j1.cn, WithinAbs(1.0 / std::cosh(1.1), 1e-16));
}

TEST_CASE("[I] elliptic functions reject bad input", "[elliptic]") {
    CHECK_THROWS_AS(sp::jacobi_sncndn(1.0, -0.1), std::invalid_argument);
    CHECK_THROWS_AS(sp::jacobi_sncndn(1.0, 1.1), std::invalid_argument);
    CHECK_THROWS_AS(sp::jacobi_sncndn(std::numeric_limits<double>::quiet_NaN(), 0.5), std::invalid_argument);
    CHECK_THROWS_AS(sp::ellipk(1.0), std::invalid_argument);
}

TEST_CASE("[E] quaternion DCM and Euler angles agree with independent rotation matrices", "[quaternion]") {
    // Reference: Eigen::AngleAxis products R_z(psi) R_y(theta) R_x(phi), an independent implementation.
    // Matrix entries are sums of a few O(1) products: 1e-15 (~4 ulp). Euler round trip through atan2/asin
    // with |theta| <= 1.2 (cos theta >= 0.36): 1e-14.
    const Eigen::Vector3d v(0.3, -1.2, 2.5);
    for (const auto& e : {Eigen::Vector3d(0.1, 0.2, 0.3), Eigen::Vector3d(-1.0, 0.7, 2.9),
                          Eigen::Vector3d(3.0, -1.2, -2.0), Eigen::Vector3d(0.0, 0.0, 0.0)}) {
        const Eigen::Matrix3d R = (Eigen::AngleAxisd(e(2), Eigen::Vector3d::UnitZ()) *
                                   Eigen::AngleAxisd(e(1), Eigen::Vector3d::UnitY()) *
                                   Eigen::AngleAxisd(e(0), Eigen::Vector3d::UnitX()))
                                      .toRotationMatrix();
        const qt::Quat q = qt::from_euler321(e(0), e(1), e(2));
        CHECK_THAT(q.norm(), WithinAbs(1.0, 1e-15));
        CHECK((qt::to_dcm(q) - R).cwiseAbs().maxCoeff() <= 1e-15);
        CHECK((qt::to_euler321(q) - e).cwiseAbs().maxCoeff() <= 1e-14);
        qt::Quat vq(0.0, v(0), v(1), v(2));
        const qt::Quat rotated = qt::multiply(qt::multiply(q, vq), qt::conjugate(q));
        CHECK((rotated.tail<3>() - R * v).cwiseAbs().maxCoeff() <= 1e-14);
        CHECK(std::abs(rotated(0)) <= 1e-15);
    }
}

TEST_CASE("[P] quaternion algebra: inverse and composition", "[quaternion]") {
    const qt::Quat p = qt::from_euler321(0.4, -0.3, 1.9), q = qt::from_euler321(-2.2, 0.9, 0.5);
    CHECK((qt::multiply(q, qt::conjugate(q)) - qt::identity()).cwiseAbs().maxCoeff() <= 1e-15);
    CHECK((qt::to_dcm(qt::multiply(p, q)) - qt::to_dcm(p) * qt::to_dcm(q)).cwiseAbs().maxCoeff() <= 1e-15);
    const qt::Quat a = qt::from_axis_angle(Eigen::Vector3d::UnitZ(), 0.7);
    CHECK((qt::to_dcm(a) - Eigen::AngleAxisd(0.7, Eigen::Vector3d::UnitZ()).toRotationMatrix()).cwiseAbs().maxCoeff() <=
          1e-15);
}

namespace {
using V1 = Eigen::Matrix<double, 1, 1>;
// y' = y cos t, y(0) = 1  ->  y = exp(sin t). Non-autonomous, so the stage times c_i are exercised.
auto f_test = [](double t, const V1& y) { return V1(y(0) * std::cos(t)); };
double exact_test(double t) { return std::exp(std::sin(t)); }
}  // namespace

TEST_CASE("[C] RK4 converges at order 4 and DP5 at order 5", "[ode]") {
    // Observed order p = log2(e(h) / e(h/2)) on the finest pair. Asymptotic regime: the next error term is
    // O(h) relative (h <= 0.05 here) -> |p - p_theory| <= 0.1 for RK4 and <= 0.2 for DP5 (finer pair, larger
    // relative contributions of h^6 terms). Errors stay >= 1e-11, far above rounding (~1e-15).
    const double T = 2.0;
    auto err_rk4 = [&](long n) {
        return std::abs(num::rk4_integrate(f_test, 0.0, V1(1.0), T, n)(0) - exact_test(T));
    };
    const double p_rk4 = std::log2(err_rk4(40) / err_rk4(80));
    CHECK_THAT(p_rk4, WithinAbs(4.0, 0.1));
    auto err_dp5 = [&](long n) {
        V1 y(1.0);
        const double h = T / static_cast<double>(n);
        for (long i = 0; i < n; ++i) y = num::dp5_step(f_test, static_cast<double>(i) * h, y, h);
        return std::abs(y(0) - exact_test(T));
    };
    const double p_dp5 = std::log2(err_dp5(20) / err_dp5(40));
    CHECK_THAT(p_dp5, WithinAbs(5.0, 0.2));
}

TEST_CASE("[C] adaptive DP5(4): error proportional to the tolerance", "[ode]") {
    // With local extrapolation the global error scales like tol (h^5 ~ tol per step, h^6 error per step,
    // N ~ tol^(-1/5) steps). Expect error(tol)/error(tol/100) ~ 100: accept [10, 1000]. The problem is neutral
    // (no exponential growth), so the error also stays below 100 tol (empirical bound, not a theorem).
    const double T = 10.0;
    auto err = [&](double tol) {
        num::Dp54Stats st;
        const V1 y = num::dp54_integrate(f_test, 0.0, V1(1.0), T, num::Dp54Options{.rtol = tol, .atol = tol}, &st);
        CHECK(st.accepted > 0);
        return std::abs(y(0) - exact_test(T));
    };
    const double e6 = err(1e-6), e8 = err(1e-8), e10 = err(1e-10);
    CHECK(e6 <= 100 * 1e-6 * std::exp(1.0));
    CHECK(e8 <= 100 * 1e-8 * std::exp(1.0));
    CHECK(e10 <= 100 * 1e-10 * std::exp(1.0));
    CHECK(e6 / e8 >= 10.0);
    CHECK(e6 / e8 <= 1000.0);
    CHECK(e8 / e10 >= 10.0);
    CHECK(e8 / e10 <= 1000.0);
}

TEST_CASE("[I] integrators reject bad input", "[ode]") {
    CHECK_THROWS_AS(num::dp54_integrate(f_test, 1.0, V1(1.0), 0.0), std::invalid_argument);
    CHECK_THROWS_AS(num::dp54_integrate(f_test, 0.0, V1(1.0), 1.0, num::Dp54Options{.rtol = 0.0}), std::invalid_argument);
    CHECK_THROWS_AS(num::rk4_integrate(f_test, 0.0, V1(1.0), 1.0, 0), std::invalid_argument);
}
