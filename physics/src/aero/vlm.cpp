#include <yf23_physics/aero/vlm.hpp>
#include <yf23_physics/core/frames.hpp>

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace yf23::aero {

namespace {
constexpr double kInv4Pi = 0.25 / std::numbers::pi;

double spaced(int k, int n, Spacing s) {  // point k of n intervals on [0, 1]
    const double u = static_cast<double>(k) / n;
    return s == Spacing::uniform ? u : 0.5 * (1.0 - std::cos(std::numbers::pi * u));
}
}  // namespace

Vector3d segment_velocity(const Vector3d& P, const Vector3d& A, const Vector3d& B, double core) {
    const Vector3d r0 = B - A, r1 = P - A, r2 = P - B;
    const double l2 = r0.squaredNorm();
    if (l2 == 0.0) return Vector3d::Zero();
    const Vector3d c = r1.cross(r2);
    const double c2 = c.squaredNorm();       // = |r0|^2 h^2
    if (c2 <= core * core * l2 * l2) return Vector3d::Zero();  // h <= core |r0|
    const double n1 = r1.norm(), n2 = r2.norm();
    return (kInv4Pi * r0.dot(r1 / n1 - r2 / n2) / c2) * c;
}

Vector3d semi_infinite_velocity(const Vector3d& P, const Vector3d& A, const Vector3d& dir, double core) {
    const Vector3d r = P - A;
    const double rn = r.norm();
    const Vector3d c = dir.cross(r);
    const double c2 = c.squaredNorm();  // = h^2 for a unit dir
    if (rn == 0.0 || c2 <= core * core * rn * rn) return Vector3d::Zero();
    return (kInv4Pi * (1.0 + dir.dot(r) / rn) / c2) * c;
}

Surface::Surface(std::string name, int nc, int ns, std::vector<Vector3d> corners)
    : name_(std::move(name)), nc_(nc), ns_(ns), corners_(std::move(corners)) {
    if (nc < 1 || ns < 1) throw std::invalid_argument("Surface: need nc, ns >= 1");
    if (corners_.size() != static_cast<size_t>((nc + 1) * (ns + 1)))
        throw std::invalid_argument("Surface: corner count must be (nc+1)(ns+1)");
    for (const auto& p : corners_)
        if (!p.allFinite()) throw std::invalid_argument("Surface: non-finite corner");
}

Surface Surface::from_sections(std::string name, const std::vector<Section>& sec, int nc, Spacing chordwise) {
    if (sec.size() < 2 || nc < 1) throw std::invalid_argument("Surface::from_sections: need >= 2 sections, nc >= 1");
    const int ns = static_cast<int>(sec.size()) - 1;
    std::vector<Vector3d> pts(static_cast<size_t>((nc + 1) * (ns + 1)));
    for (int j = 0; j <= ns; ++j) {
        const Section& s = sec[static_cast<size_t>(j)];
        if (!(s.chord_m >= 0.0)) throw std::invalid_argument("Surface::from_sections: negative chord");
        const Vector3d along(std::cos(s.incidence_rad), 0.0, -std::sin(s.incidence_rad));  // nose up: TE goes down
        for (int i = 0; i <= nc; ++i) pts[static_cast<size_t>(i * (ns + 1) + j)] = s.le_G + spaced(i, nc, chordwise) * s.chord_m * along;
    }
    return Surface(std::move(name), nc, ns, std::move(pts));
}

Surface trapezoid_surface(const geometry::TrapezoidalWing& w, int nc, int ns, Spacing chordwise, Spacing spanwise) {
    if (ns < 2 || ns % 2 != 0) throw std::invalid_argument("trapezoid_surface: ns must be even and >= 2");
    std::vector<Section> sec;
    const double b2 = 0.5 * w.span();
    for (int j = 0; j <= ns; ++j) {
        double y = -b2 + 2.0 * b2 * spaced(j, ns, spanwise);
        if (j == ns / 2) y = 0.0;
        if (j == 0) y = -b2;
        if (j == ns) y = b2;
        sec.push_back({Vector3d(w.le_x_at(y), y, 0.0), w.chord_at(y), 0.0});
    }
    return Surface::from_sections("wing", sec, nc, chordwise);
}

Surface elliptic_surface(double span, double c0, int nc, int ns) {
    if (!(span > 0.0 && c0 > 0.0) || ns < 2) throw std::invalid_argument("elliptic_surface: bad input");
    std::vector<Section> sec;
    for (int j = 0; j <= ns; ++j) {
        const double th = std::numbers::pi * (1.0 - static_cast<double>(j) / ns);  // y from -b/2 to +b/2
        const double y = 0.5 * span * std::cos(th);
        const double c = c0 * std::abs(std::sin(th));
        sec.push_back({Vector3d(0.25 * (c0 - c), y, 0.0), j == 0 || j == ns ? 0.0 : c, 0.0});
    }
    return Surface::from_sections("elliptic", sec, nc, Spacing::uniform);
}

VortexLattice::VortexLattice(std::vector<Surface> surfaces, Vector3d wake_dir_G, double mach)
    : surfaces_(std::move(surfaces)), wake_(wake_dir_G.normalized()), mach_(mach) {
    if (surfaces_.empty()) throw std::invalid_argument("VortexLattice: no surfaces");
    if (!(mach >= 0.0 && mach < 1.0))
        throw std::invalid_argument("VortexLattice: subsonic linear theory needs 0 <= Mach < 1");
    beta_ = std::sqrt(1.0 - mach * mach);
    for (const auto& s : surfaces_) {
        offset_.push_back(static_cast<int>(cp_.size()));
        const int nc = s.nc(), ns = s.ns();
        // ring corner R(i, j): 1/4 of the way down panel row i; row nc extends 1/4 of the last panel past the TE
        auto R = [&](int i, int j) -> Vector3d {
            if (i < nc) return s.corner(i, j) + 0.25 * (s.corner(i + 1, j) - s.corner(i, j));
            return s.corner(nc, j) + 0.25 * (s.corner(nc, j) - s.corner(nc - 1, j));
        };
        for (int i = 0; i < nc; ++i) {
            for (int j = 0; j < ns; ++j) {
                const Vector3d &p00 = s.corner(i, j), &p01 = s.corner(i, j + 1), &p10 = s.corner(i + 1, j),
                               &p11 = s.corner(i + 1, j + 1);
                const Vector3d nrm = (p11 - p00).cross(p01 - p10);
                const double a2 = nrm.norm();
                if (!(a2 > 0.0)) throw std::invalid_argument("VortexLattice: degenerate panel in " + s.name());
                n_.push_back(nrm / a2);
                area_.push_back(0.5 * a2);
                cp_.push_back(0.5 * (0.25 * (p00 + p01) + 0.75 * (p10 + p11)));
                rings_.push_back({{R(i, j), R(i, j + 1), R(i + 1, j + 1), R(i + 1, j)}, i == nc - 1});
            }
        }
    }
    if (mach_ > 0.0) {  // Goethert space: x -> x / beta
        auto stretch = [this](const Vector3d& p) { return Vector3d(p.x() / beta_, p.y(), p.z()); };
        for (const Ring& r : rings_)
            rings_pg_.push_back({{stretch(r.c[0]), stretch(r.c[1]), stretch(r.c[2]), stretch(r.c[3])}, r.trailing_edge});
        wake_pg_ = stretch(wake_).normalized();
    }
    const int N = panel_count();
    Eigen::MatrixXd A(N, N);
    for (int m = 0; m < N; ++m)
        for (int k = 0; k < N; ++k) A(k, m) = ring_velocity(m, cp_[static_cast<size_t>(k)]).dot(n_[static_cast<size_t>(k)]);
    lu_.compute(A);

    // Bound segments (forces) and Trefftz strips: geometry only.
    for (size_t s = 0; s < surfaces_.size(); ++s) {
        const int nc = surfaces_[s].nc(), ns = surfaces_[s].ns(), o = offset_[s];
        auto idx = [&](int i, int j) { return o + i * ns + j; };
        for (int i = 0; i < nc; ++i) {
            for (int j = 0; j < ns; ++j) {  // spanwise: front edge of ring (i, j), net Gamma(i,j) - Gamma(i-1,j)
                const Ring& r = rings_[static_cast<size_t>(idx(i, j))];
                bound_.push_back({r.c[0], r.c[1], idx(i, j), i > 0 ? idx(i - 1, j) : -1, idx(i, j), -1});
            }
            for (int j = 0; j <= ns; ++j) {  // chordwise grid line j, oriented aft: Gamma(i,j-1) - Gamma(i,j)
                const int left = j > 0 ? idx(i, j - 1) : -1, right = j < ns ? idx(i, j) : -1;
                const Ring& r = rings_[static_cast<size_t>(right >= 0 ? right : left)];
                const Vector3d a = right >= 0 ? r.c[0] : r.c[1], b = right >= 0 ? r.c[3] : r.c[2];
                bound_.push_back({a, b, left, right, left, right});
            }
        }
        for (int j = 0; j < ns; ++j) {
            const Ring& r = rings_[static_cast<size_t>(idx(nc - 1, j))];
            strips_.push_back({Eigen::Vector2d(r.c[3].y(), r.c[3].z()), Eigen::Vector2d(r.c[2].y(), r.c[2].z()), idx(nc - 1, j)});
        }
    }
    const double bytes = 3.0 * static_cast<double>(bound_.size()) * N * sizeof(double);
    if (bytes <= 256.0 * 1024 * 1024) {
        induced_.resize(3 * static_cast<Eigen::Index>(bound_.size()), N);
        for (int m = 0; m < N; ++m)
            for (size_t s = 0; s < bound_.size(); ++s)
                induced_.block<3, 1>(3 * static_cast<Eigen::Index>(s), m) = ring_velocity(m, 0.5 * (bound_[s].a + bound_[s].b));
    }
}

Vector3d VortexLattice::ring_velocity_incompressible(const Ring& r, const Vector3d& wake, const Vector3d& P) {
    Vector3d v = segment_velocity(P, r.c[0], r.c[1]) + segment_velocity(P, r.c[1], r.c[2]) +
                 segment_velocity(P, r.c[3], r.c[0]);
    if (r.trailing_edge)  // back edge replaced by the wake: legs from c[2] and into c[3] at infinity
        v += semi_infinite_velocity(P, r.c[2], wake) - semi_infinite_velocity(P, r.c[3], wake);
    else
        v += segment_velocity(P, r.c[2], r.c[3]);
    return v;
}

Vector3d VortexLattice::ring_velocity(int m, const Vector3d& P) const {
    if (mach_ == 0.0) return ring_velocity_incompressible(rings_[static_cast<size_t>(m)], wake_, P);
    const Vector3d v = ring_velocity_incompressible(rings_pg_[static_cast<size_t>(m)], wake_pg_,
                                                    Vector3d(P.x() / beta_, P.y(), P.z()));
    return Vector3d(v.x() / beta_, v.y(), v.z());  // u = u'/beta, v = v', w = w'
}

Vector3d VortexLattice::onset_G(const Flow& f, const Reference& ref, const Vector3d& P) const {
    // Air velocity relative to the aircraft: V (cos a cos b, -sin b, sin a cos b) in G, minus the body rotation.
    const Vector3d Vinf = f.speed_m_s * Vector3d(std::cos(f.alpha_rad) * std::cos(f.beta_rad), -std::sin(f.beta_rad),
                                                 std::sin(f.alpha_rad) * std::cos(f.beta_rad));
    const Vector3d w_G = frames::C_BG() * f.body_rates_B;  // C_GB = C_BG
    return Vinf - w_G.cross(P - ref.moment_ref_G);
}

Result VortexLattice::solve(const Flow& f, const Reference& ref) const {
    if (!(ref.area_m2 > 0 && ref.chord_m > 0 && ref.span_m > 0 && f.speed_m_s > 0 && f.density_kg_m3 > 0))
        throw std::invalid_argument("VortexLattice::solve: reference values, speed and density must be > 0");
    const int N = panel_count();
    Eigen::VectorXd rhs(N);
    for (int k = 0; k < N; ++k)
        rhs(k) = -onset_G(f, ref, cp_[static_cast<size_t>(k)]).dot(n_[static_cast<size_t>(k)]);
    Result res;
    res.gamma = lu_.solve(rhs);
    res.panel_force_G.assign(static_cast<size_t>(N), Vector3d::Zero());

    Eigen::VectorXd vind;
    if (induced_.size() > 0) vind = induced_ * res.gamma;
    const double rho = f.density_kg_m3;
    auto G = [&](int k) { return k < 0 ? 0.0 : res.gamma(k); };
    for (size_t s = 0; s < bound_.size(); ++s) {
        const BoundSegment& bs = bound_[s];
        const double g = G(bs.plus) - G(bs.minus);
        if (g == 0.0) continue;
        const Vector3d mid = 0.5 * (bs.a + bs.b);
        Vector3d u = onset_G(f, ref, mid);
        if (induced_.size() > 0) {
            u += vind.segment<3>(3 * static_cast<Eigen::Index>(s));
        } else {
            for (int m = 0; m < N; ++m) u += res.gamma(m) * ring_velocity(m, mid);
        }
        const Vector3d dF = rho * g * u.cross(bs.b - bs.a);
        res.force_G += dF;
        res.moment_G += (mid - ref.moment_ref_G).cross(dF);
        if (bs.p1 >= 0 && bs.p2 >= 0) {
            res.panel_force_G[static_cast<size_t>(bs.p1)] += 0.5 * dF;
            res.panel_force_G[static_cast<size_t>(bs.p2)] += 0.5 * dF;
        } else {
            res.panel_force_G[static_cast<size_t>(bs.p1 >= 0 ? bs.p1 : bs.p2)] += dF;
        }
    }
    std::vector<TrefftzStrip> strips;
    for (const auto& st : strips_) strips.push_back({st.left, st.right, res.gamma(st.panel)});
    const double q = 0.5 * rho * f.speed_m_s * f.speed_m_s;
    res.panel_dCp.resize(static_cast<size_t>(N));
    for (int k = 0; k < N; ++k)
        res.panel_dCp[static_cast<size_t>(k)] =
            res.panel_force_G[static_cast<size_t>(k)].dot(n_[static_cast<size_t>(k)]) / (q * area_[static_cast<size_t>(k)]);

    const Vector3d F = frames::C_BG() * res.force_G, M = frames::C_BG() * res.moment_G;
    const double ca = std::cos(f.alpha_rad), sa = std::sin(f.alpha_rad), cb = std::cos(f.beta_rad), sb = std::sin(f.beta_rad);
    const double qS = q * ref.area_m2;
    res.CL = (F.x() * sa - F.z() * ca) / qS;
    res.CD = -(F.x() * ca * cb + F.y() * sb + F.z() * sa * cb) / qS;
    res.CY = F.y() / qS;
    res.Cl = M.x() / (qS * ref.span_m);
    res.Cm = M.y() / (qS * ref.chord_m);
    res.Cn = M.z() / (qS * ref.span_m);
    const TrefftzResult t = trefftz(strips);
    res.CL_trefftz = t.lift_over_rhoV * rho * f.speed_m_s / qS;
    res.CDi_trefftz = t.drag_over_rho * rho / qS;
    return res;
}

TrefftzResult trefftz(const std::vector<TrefftzStrip>& strips) {
    // Trailing vortices along +x: -Gamma at each strip's left point, +Gamma at its right point.
    // 2D velocity of a vortex G along +x at p_k, seen at p: G (-(z - z_k), y - y_k) / (2 pi r^2).
    TrefftzResult out;
    for (const auto& sj : strips) {
        const Eigen::Vector2d mid = 0.5 * (sj.left + sj.right), d = sj.right - sj.left;
        Eigen::Vector2d v = Eigen::Vector2d::Zero();
        for (const auto& sk : strips) {
            for (int e = 0; e < 2; ++e) {
                const Eigen::Vector2d pk = e == 0 ? sk.left : sk.right;
                const double g = e == 0 ? -sk.gamma : sk.gamma;
                const Eigen::Vector2d r = mid - pk;
                const double r2 = r.squaredNorm();
                if (r2 == 0.0) continue;
                v += g / (2.0 * std::numbers::pi * r2) * Eigen::Vector2d(-r.y(), r.x());
            }
        }
        const Eigen::Vector2d n(-d.y(), d.x());  // x_hat x (0, dy, dz) = (0, -dz, dy): |n| = |d|
        out.lift_over_rhoV += sj.gamma * d.x();
        out.drag_over_rho += -0.5 * sj.gamma * v.dot(n);
    }
    return out;
}

double Polhamus::CL_potential(double a) const { return Kp * std::sin(a) * std::cos(a) * std::cos(a); }
double Polhamus::CL(double a) const {
    return CL_potential(a) + Kv * std::sin(a) * std::sin(a) * std::cos(a);
}
Polhamus polhamus(double Kp, double Ki, double le_sweep_rad) {
    if (!(std::abs(le_sweep_rad) < 0.5 * std::numbers::pi)) throw std::invalid_argument("polhamus: sweep must be in (-90, 90) deg");
    return {Kp, Ki, (Kp - Kp * Kp * Ki) / std::cos(le_sweep_rad)};
}

}  // namespace yf23::aero
