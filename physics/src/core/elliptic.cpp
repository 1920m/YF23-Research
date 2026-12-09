#include <yf23_physics/core/elliptic.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace yf23::special {

namespace {
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr int kMaxAgm = 40;  // the AGM converges quadratically: < 6 iterations for m <= 1 - 1e-15
}  // namespace

JacobiSnCnDn jacobi_sncndn(double u, double m) {
    if (!(m >= 0.0 && m <= 1.0) || !std::isfinite(u))
        throw std::invalid_argument("jacobi_sncndn: need m in [0, 1] and finite u");
    if (m == 1.0) {
        const double sech = 1.0 / std::cosh(u);
        return {std::tanh(u), sech, sech};
    }
    // A&S 16.4.2: a0 = 1, b0 = sqrt(1 - m), c0 = sqrt(m); a_n, b_n, c_n by the AGM until c_N is negligible.
    double a[kMaxAgm + 1], c[kMaxAgm + 1];
    a[0] = 1.0;
    c[0] = std::sqrt(m);
    double b = std::sqrt(1.0 - m);
    int n = 0;
    while (c[n] > kEps * a[n]) {
        if (n == kMaxAgm) throw std::runtime_error("jacobi_sncndn: AGM did not converge");
        const double an = a[n];
        a[n + 1] = 0.5 * (an + b);
        c[n + 1] = 0.5 * (an - b);
        b = std::sqrt(an * b);
        ++n;
    }
    // A&S 16.4.3: phi_N = 2^N a_N u, then sin(2 phi_{n-1} - phi_n) = (c_n / a_n) sin(phi_n), down to phi_0.
    double phi = std::ldexp(a[n] * u, n);
    for (int j = n; j > 0; --j) phi = 0.5 * (phi + std::asin(c[j] / a[j] * std::sin(phi)));
    const double sn = std::sin(phi), cn = std::cos(phi);
    // dn^2 = 1 - m sn^2 = (1 - m) + m cn^2: a sum of non-negative terms, no cancellation near sn = 1.
    return {sn, cn, std::sqrt((1.0 - m) + m * cn * cn)};
}

double ellipk(double m) {
    if (!(m >= 0.0 && m < 1.0)) throw std::invalid_argument("ellipk: need m in [0, 1)");
    double a = 1.0, b = std::sqrt(1.0 - m);
    for (int i = 0; i < kMaxAgm && std::abs(a - b) > kEps * a; ++i) {
        const double an = 0.5 * (a + b);
        b = std::sqrt(a * b);
        a = an;
    }
    return std::numbers::pi / (2.0 * a);
}

}  // namespace yf23::special
