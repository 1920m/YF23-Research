#include <yf23_physics/aero/gasdynamics.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

namespace yf23::aero::gas {

namespace {
using std::numbers::pi;

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(std::string("gas dynamics: ") + what);
}
void require_gamma(double g) { require(std::isfinite(g) && g > 1.0, "need gamma > 1"); }

// Bisection on a function that is increasing on [lo, hi] with f(lo) <= 0 <= f(hi), down to adjacent doubles.
template <class F>
double bisect(F f, double lo, double hi) {
    for (int it = 0; it < 2000; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;
        (f(mid) <= 0.0 ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}
}  // namespace

double T0_over_T(double M, double g) {
    require_gamma(g);
    require(std::isfinite(M) && M >= 0.0, "need M >= 0");
    return 1.0 + 0.5 * (g - 1.0) * M * M;
}
double p0_over_p(double M, double g) { return std::pow(T0_over_T(M, g), g / (g - 1.0)); }
double rho0_over_rho(double M, double g) { return std::pow(T0_over_T(M, g), 1.0 / (g - 1.0)); }

double area_ratio(double M, double g) {
    require(M > 0.0, "area ratio needs M > 0");
    return std::pow(2.0 / (g + 1.0) * T0_over_T(M, g), 0.5 * (g + 1.0) / (g - 1.0)) / M;
}

double mach_from_area_ratio(double AA, bool supersonic, double g) {
    require_gamma(g);
    require(std::isfinite(AA) && AA >= 1.0, "need A/A* >= 1");
    if (supersonic) {
        double hi = 2.0;
        while (area_ratio(hi, g) < AA) hi *= 2.0;  // A/A* grows without bound with M
        return bisect([&](double m) { return area_ratio(m, g) - AA; }, 1.0, hi);
    }
    // subsonic branch: A/A* decreases from infinity to 1 on (0, 1]
    return bisect([&](double m) { return AA - area_ratio(m, g); }, std::numeric_limits<double>::min(), 1.0);
}

double mach_angle(double M) {
    require(std::isfinite(M) && M >= 1.0, "Mach angle needs M >= 1");
    return std::asin(1.0 / M);
}

ShockJump normal_shock(double M1, double g) {
    require_gamma(g);
    require(std::isfinite(M1) && M1 >= 1.0, "a shock needs M1 >= 1");
    const double m2 = M1 * M1;
    ShockJump s{};
    s.p2_p1 = 1.0 + 2.0 * g / (g + 1.0) * (m2 - 1.0);
    s.rho2_rho1 = (g + 1.0) * m2 / ((g - 1.0) * m2 + 2.0);
    s.T2_T1 = s.p2_p1 / s.rho2_rho1;
    s.M2 = std::sqrt((1.0 + 0.5 * (g - 1.0) * m2) / (g * m2 - 0.5 * (g - 1.0)));
    s.p02_p01 = std::pow(0.5 * (g + 1.0) * m2 / (1.0 + 0.5 * (g - 1.0) * m2), g / (g - 1.0)) *
                std::pow(2.0 * g * m2 / (g + 1.0) - (g - 1.0) / (g + 1.0), -1.0 / (g - 1.0));
    return s;
}

double oblique_theta(double M1, double beta, double g) {
    require_gamma(g);
    require(std::isfinite(M1) && M1 >= 1.0, "an oblique shock needs M1 >= 1");
    require(beta >= std::asin(1.0 / M1) && beta <= 0.5 * pi, "need Mach angle <= beta <= pi/2");
    const double m2 = M1 * M1, sb = std::sin(beta);
    return std::atan2(2.0 * std::cos(beta) * (m2 * sb * sb - 1.0), sb * (m2 * (g + std::cos(2.0 * beta)) + 2.0));
}

double oblique_beta_max(double M1, double g) {
    require_gamma(g);
    require(std::isfinite(M1) && M1 >= 1.0, "an oblique shock needs M1 >= 1");
    const double m2 = M1 * M1;
    const double s2 =
        ((g + 1.0) * m2 - 4.0 + std::sqrt((g + 1.0) * ((g + 1.0) * m2 * m2 + 8.0 * (g - 1.0) * m2 + 16.0))) / (4.0 * g * m2);
    return std::asin(std::sqrt(std::min(1.0, s2)));
}

double oblique_theta_max(double M1, double g) { return oblique_theta(M1, oblique_beta_max(M1, g), g); }

double oblique_beta(double M1, double theta, bool strong, double g) {
    require_gamma(g);
    require(std::isfinite(M1) && M1 >= 1.0, "an oblique shock needs M1 >= 1");
    require(std::isfinite(theta) && theta >= 0.0, "need a deflection theta >= 0");
    if (theta == 0.0) return strong ? 0.5 * pi : std::asin(1.0 / M1);  // normal shock or Mach wave
    const double tmax = oblique_theta_max(M1, g);
    require(theta <= tmax, "deflection above theta_max: the shock detaches");
    // Closed-form root of the cubic in tan(beta) (audited): weak branch delta = 1, strong delta = 0.
    const double m2 = M1 * M1, t = std::tan(theta), a = 1.0 + 0.5 * (g - 1.0) * m2;
    const double lam2 = (m2 - 1.0) * (m2 - 1.0) - 3.0 * a * (1.0 + 0.5 * (g + 1.0) * m2) * t * t;
    const double lam = std::sqrt(std::max(0.0, lam2));
    const double chi =
        std::clamp(((m2 - 1.0) * (m2 - 1.0) * (m2 - 1.0) - 9.0 * a * (a + 0.25 * (g + 1.0) * m2 * m2) * t * t) / (lam * lam * lam),
                   -1.0, 1.0);
    const double delta = strong ? 0.0 : 1.0;
    return std::atan((m2 - 1.0 + 2.0 * lam * std::cos((4.0 * pi * delta + std::acos(chi)) / 3.0)) / (3.0 * a * t));
}

ObliqueShock oblique_shock(double M1, double theta, bool strong, double g) {
    ObliqueShock s{};
    s.beta = oblique_beta(M1, theta, strong, g);
    s.jump = normal_shock(std::max(1.0, M1 * std::sin(s.beta)), g);
    s.jump.M2 /= std::sin(s.beta - theta);
    return s;
}

double prandtl_meyer(double M, double g) {
    require_gamma(g);
    require(std::isfinite(M) && M >= 1.0, "Prandtl-Meyer needs M >= 1");
    const double k = std::sqrt((g + 1.0) / (g - 1.0)), w = std::sqrt(M * M - 1.0);
    return k * std::atan(w / k) - std::atan(w);
}

double prandtl_meyer_max(double g) {
    require_gamma(g);
    return 0.5 * pi * (std::sqrt((g + 1.0) / (g - 1.0)) - 1.0);
}

double mach_from_prandtl_meyer(double nu, double g) {
    require(std::isfinite(nu) && nu >= 0.0 && nu < prandtl_meyer_max(g), "need 0 <= nu < nu_max");
    double hi = 2.0;
    while (prandtl_meyer(hi, g) < nu) hi *= 2.0;
    return bisect([&](double m) { return prandtl_meyer(m, g) - nu; }, 1.0, hi);
}

double cp_from_pressure_ratio(double p_over_pinf, double M_inf, double g) {
    require_gamma(g);
    require(std::isfinite(M_inf) && M_inf > 0.0, "need M_inf > 0");
    return (p_over_pinf - 1.0) / (0.5 * g * M_inf * M_inf);
}

double cp_critical(double M_inf, double g) {
    return cp_from_pressure_ratio(p0_over_p(M_inf, g) / p0_over_p(1.0, g), M_inf, g);
}

}  // namespace yf23::aero::gas
