#include <yf23_physics/aero/gasdynamics.hpp>
#include <yf23_physics/aero/supersonic2d.hpp>

#include <cmath>
#include <stdexcept>
#include <string>

namespace yf23::aero {

using Eigen::Vector2d;

Polygon2D flat_plate_section() { return {{Vector2d(0, 0), Vector2d(1, 0)}, {Vector2d(0, 0), Vector2d(1, 0)}}; }

Polygon2D diamond_section(double t) {
    if (!(t > 0.0 && t < 1.0)) throw std::invalid_argument("diamond_section: need 0 < t/c < 1");
    return {{Vector2d(0, 0), Vector2d(0.5, 0.5 * t), Vector2d(1, 0)}, {Vector2d(0, 0), Vector2d(0.5, -0.5 * t), Vector2d(1, 0)}};
}

Polygon2D biconvex_section(double t, int n) {
    if (!(t > 0.0 && t < 1.0) || n < 1) throw std::invalid_argument("biconvex_section: need 0 < t/c < 1, n >= 1");
    Polygon2D s;
    for (int k = 0; k <= n; ++k) {
        const double x = static_cast<double>(k) / n, z = 2.0 * t * x * (1.0 - x);
        s.upper.emplace_back(x, z);
        s.lower.emplace_back(x, -z);
    }
    return s;
}

Section2DResult supersonic_section(const Polygon2D& sec, double M, double alpha, SupersonicTheory theory, double g) {
    if (!(std::isfinite(M) && M > 1.0)) throw std::invalid_argument("supersonic_section: need M > 1");
    if (!std::isfinite(alpha)) throw std::invalid_argument("supersonic_section: non-finite alpha");
    for (const auto* pts : {&sec.upper, &sec.lower}) {
        if (pts->size() < 2 || !pts->front().isZero(0.0) || pts->back() != Vector2d(1, 0))
            throw std::invalid_argument("supersonic_section: each surface must run from (0, 0) to (1, 0)");
        for (size_t k = 1; k < pts->size(); ++k)
            if (!((*pts)[k].x() > (*pts)[k - 1].x()) || !(*pts)[k].allFinite())
                throw std::invalid_argument("supersonic_section: x must increase strictly along each surface");
    }
    const double B2 = M * M - 1.0, B = std::sqrt(B2);
    const double C1 = 2.0 / B, C2 = ((g + 1.0) * M * M * M * M - 4.0 * B2) / (2.0 * B2 * B2);
    const double q = 0.5 * g * M * M;

    Section2DResult r;
    Vector2d F = Vector2d::Zero();
    for (int side : {1, -1}) {
        const auto& pts = side == 1 ? sec.upper : sec.lower;
        auto& cps = side == 1 ? r.cp_upper : r.cp_lower;
        double mach = M, p = 1.0, th_prev = 0.0;  // local Mach, p / p_inf and flow direction (compression angle)
        for (size_t k = 0; k + 1 < pts.size(); ++k) {
            const Vector2d d = pts[k + 1] - pts[k];
            const double th = side * (std::atan2(d.y(), d.x()) - alpha);  // compression angle vs the free stream
            double cp = 0.0;
            if (theory == SupersonicTheory::linear) {
                cp = C1 * th;
            } else if (theory == SupersonicTheory::second_order) {
                cp = C1 * th + C2 * th * th;
            } else {
                if (k > 0 && mach < 1.0)
                    throw std::invalid_argument("shock-expansion: subsonic flow behind a shock before the trailing edge");
                const double turn = th - th_prev;
                if (turn > 0.0) {
                    if (turn > gas::oblique_theta_max(mach, g))
                        throw std::invalid_argument("shock-expansion: deflection above theta_max, the shock detaches");
                    const gas::ObliqueShock s = gas::oblique_shock(mach, turn, false, g);
                    p *= s.jump.p2_p1;
                    mach = s.jump.M2;
                } else if (turn < 0.0) {
                    const double nu = gas::prandtl_meyer(mach, g) - turn;
                    if (!(nu < gas::prandtl_meyer_max(g)))
                        throw std::invalid_argument("shock-expansion: expansion beyond nu_max (vacuum)");
                    const double m2 = gas::mach_from_prandtl_meyer(nu, g);
                    p *= gas::p0_over_p(mach, g) / gas::p0_over_p(m2, g);  // isentropic: p0 is constant
                    mach = m2;
                }
                th_prev = th;
                cp = (p - 1.0) / q;
            }
            cps.push_back(cp);
            // force = -Cp n_out ds; n_out ds = (-dz, dx) on the upper surface and (dz, -dx) on the lower one
            const Vector2d n_ds = side == 1 ? Vector2d(-d.y(), d.x()) : Vector2d(d.y(), -d.x());
            const Vector2d f = -cp * n_ds, mid = 0.5 * (pts[k] + pts[k + 1]);
            F += f;
            r.cm_le += -(mid.x() * f.y() - mid.y() * f.x());  // nose up positive
        }
    }
    r.cl = -F.x() * std::sin(alpha) + F.y() * std::cos(alpha);
    r.cd = F.x() * std::cos(alpha) + F.y() * std::sin(alpha);
    return r;
}

}  // namespace yf23::aero
