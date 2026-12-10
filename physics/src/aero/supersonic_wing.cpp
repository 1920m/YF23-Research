#include <yf23_physics/aero/supersonic_wing.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace yf23::aero {

using std::numbers::pi;

double supersonic_corner(double X, double Y, double B) {
    if (!(X > 0.0) || Y <= -X / B) return 0.0;
    if (Y >= X / B) return -B * pi;
    const double r = B * Y / X;  // |r| < 1
    return -X * std::sqrt(1.0 - r * r) / Y - B * std::asin(r) - 0.5 * B * pi;
}

SupersonicPlanform supersonic_planform(const geometry::TrapezoidalWing& w) {
    return {[w](double y) { return w.le_x_at(y); }, [w](double y) { return w.le_x_at(y) + w.chord_at(y); }, 0.5 * w.span()};
}

SupersonicLiftResult supersonic_lift(const SupersonicPlanform& p, double M, const Reference& ref, SupersonicGrid g) {
    if (!(std::isfinite(M) && M > 1.0)) throw std::invalid_argument("supersonic_lift: need Mach > 1");
    if (g.ny < 2 || g.ny % 2 != 0) throw std::invalid_argument("supersonic_lift: ny must be even and >= 2");
    if (!(g.aspect > 0.0 && g.aspect <= 0.5))
        throw std::invalid_argument("supersonic_lift: need 0 < dx/(B dy) <= 0.5 (larger is unstable)");
    if (!(p.half_span > 0.0) || !p.x_le || !p.x_te) throw std::invalid_argument("supersonic_lift: bad planform");
    if (!(ref.area_m2 > 0 && ref.chord_m > 0)) throw std::invalid_argument("supersonic_lift: bad reference");

    const double B = std::sqrt(M * M - 1.0);
    SupersonicLiftResult r;
    r.ny = g.ny;
    r.dy = 2.0 * p.half_span / g.ny;
    r.dx = g.aspect * B * r.dy;
    std::vector<double> yc(static_cast<size_t>(g.ny)), le(yc.size()), te(yc.size());
    double x1 = -1e300;
    r.x0 = std::min(p.x_le(0.0), p.x_le(-p.half_span));
    for (int j = 0; j < g.ny; ++j) {
        yc[static_cast<size_t>(j)] = -p.half_span + (j + 0.5) * r.dy;
        le[static_cast<size_t>(j)] = p.x_le(yc[static_cast<size_t>(j)]);
        te[static_cast<size_t>(j)] = p.x_te(yc[static_cast<size_t>(j)]);
        if (!(te[static_cast<size_t>(j)] >= le[static_cast<size_t>(j)])) throw std::invalid_argument("supersonic_lift: x_te < x_le");
        r.x0 = std::min(r.x0, le[static_cast<size_t>(j)]);
        x1 = std::max(x1, te[static_cast<size_t>(j)]);
    }
    // whole rows between the most forward leading edge and the most aft trailing edge (dx only shrinks: still stable)
    r.nx = std::max(1, static_cast<int>(std::ceil((x1 - r.x0) / r.dx - 1e-9)));
    r.dx = (x1 - r.x0) / r.nx;
    const int nx = r.nx, ny = r.ny;

    // Influence table W(di, dj) of a unit-load box on the centre of the box di rows behind and dj columns across.
    // Zero outside the Mach cone: |dj| <= jmax(di).
    std::vector<int> jmax(static_cast<size_t>(nx));
    for (int di = 0; di < nx; ++di)
        jmax[static_cast<size_t>(di)] = std::min(ny - 1, static_cast<int>(std::ceil(((di + 0.5) * r.dx / B) / r.dy + 0.5)));
    const size_t wcols = static_cast<size_t>(2 * ny - 1);
    std::vector<double> W(static_cast<size_t>(nx) * wcols, 0.0);  // row-major: W[di * wcols + dj + ny - 1]
    for (int di = 0; di < nx; ++di) {
        const double X = (di + 0.5) * r.dx;
        for (int dj = -jmax[static_cast<size_t>(di)]; dj <= jmax[static_cast<size_t>(di)]; ++dj) {
            const double Y = dj * r.dy, h = 0.5 * r.dy;
            W[static_cast<size_t>(di) * wcols + static_cast<size_t>(dj + ny - 1)] = (supersonic_corner(X, Y + h, B) - supersonic_corner(X - r.dx, Y + h, B) -
                                  supersonic_corner(X, Y - h, B) + supersonic_corner(X - r.dx, Y - h, B)) /
                                 (4.0 * pi);
        }
    }
    const double w00 = W[static_cast<size_t>(ny - 1)];  // = -B/4 exactly when dx <= B dy / 2 (no same-row coupling)

    std::vector<double> dcp(static_cast<size_t>(nx) * static_cast<size_t>(ny), 0.0);  // row-major work copy
    double lift = 0.0, moment_x = 0.0;
    for (int i = 0; i < nx; ++i) {
        const double xm = r.x0 + (i + 0.5) * r.dx;
        for (int j = 0; j < ny; ++j) {
            if (xm < le[static_cast<size_t>(j)] || xm > te[static_cast<size_t>(j)]) continue;  // off the wing
            double s = 0.0;  // upwash of the boxes in earlier rows
            for (int di = 1; di <= i; ++di) {
                const int jm = jmax[static_cast<size_t>(di)], lo = std::max(0, j - jm), hi = std::min(ny - 1, j + jm);
                const double* wrow = W.data() + static_cast<size_t>(di) * wcols + static_cast<size_t>(j + ny - 1);
                const double* drow = dcp.data() + static_cast<size_t>(i - di) * static_cast<size_t>(ny);
                for (int jp = lo; jp <= hi; ++jp) s += wrow[-jp] * drow[jp];
            }
            const double d = (-1.0 - s) / w00;  // w/V = -alpha per radian
            dcp[static_cast<size_t>(i) * static_cast<size_t>(ny) + static_cast<size_t>(j)] = d;
            lift += d;
            moment_x += d * xm;
            r.max_abs_dcp = std::max(r.max_abs_dcp, std::abs(d));
        }
    }
    r.dcp = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(dcp.data(), nx, ny);
    const double dA = r.dx * r.dy;
    r.CL_alpha = lift * dA / ref.area_m2;
    r.x_np_m = moment_x / lift;
    r.Cm_alpha = -(moment_x - lift * ref.moment_ref_G.x()) * dA / (ref.area_m2 * ref.chord_m);
    return r;
}

}  // namespace yf23::aero
