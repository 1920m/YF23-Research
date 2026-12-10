#include <yf23_physics/aero/panel.hpp>
#include <yf23_physics/aero/vlm.hpp>  // trefftz()

#include <Eigen/QR>

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>
#include <utility>

namespace yf23::aero::panel {

namespace {
constexpr double kPi = std::numbers::pi;

// Signed solid angle of triangle (a, b, c) seen from P, positive when P is on the side its normal (b-a)x(c-a)
// points to (Van Oosterom & Strackee 1983).
double triangle_solid_angle(const Vector3d& P, const Vector3d& a, const Vector3d& b, const Vector3d& c) {
    const Vector3d A = a - P, B = b - P, C = c - P;
    const double la = A.norm(), lb = B.norm(), lc = C.norm();
    const double num = A.dot(B.cross(C));
    const double den = la * lb * lc + A.dot(B) * lc + A.dot(C) * lb + B.dot(C) * la;
    return -2.0 * std::atan2(num, den);
}
}  // namespace

Influence polygon_influence(const Vector3d& P, const Vector3d* v, int nv, const Vector3d& n) {
    double omega = 0.0;
    for (int k = 1; k + 1 < nv; ++k) omega += triangle_solid_angle(P, v[0], v[k], v[k + 1]);
    const double z = (P - v[0]).dot(n);
    double src = 0.0;
    for (int k = 0; k < nv; ++k) {
        const Vector3d& a = v[k];
        const Vector3d& b = v[(k + 1) % nv];
        const Vector3d e = b - a;
        const double d = e.norm();
        if (d == 0.0) continue;
        const double ra = (P - a).norm(), rb = (P - b).norm();
        const double s = (a - P).dot((e / d).cross(n));  // in-plane distance to the edge line (> 0 inside)
        const double den = ra + rb - d;                   // -> 0 only on the edge itself
        if (s != 0.0 && den > 0.0) src += s * std::log((ra + rb + d) / den);
    }
    return {omega, src - z * omega};
}

double naca00_half_thickness(double x, double t) {
    if (!(x >= 0.0 && x <= 1.0) || !(t > 0.0)) throw std::invalid_argument("naca00_half_thickness: bad input");
    return 5.0 * t * (0.2969 * std::sqrt(x) + x * (-0.1260 + x * (-0.3516 + x * (0.2843 - 0.1036 * x))));
}

Mesh Mesh::wing(const WingSpec& w, int nc, int ns, int n_cap) {
    if (!(w.span > 0 && w.root_chord > 0 && w.tip_chord > 0 && w.t_over_c > 0 && w.t_over_c < 0.5) || nc < 2 || ns < 2 ||
        ns % 2 != 0)
        throw std::invalid_argument("Mesh::wing: bad input (n_span must be even: the root kink is a station)");
    // Section loop at station j: vertex m = 0 trailing edge, 1..nc-1 lower surface (chord station k = nc - m),
    // nc leading edge, nc+1..2nc-1 upper surface (k = m - nc). Chord stations xi_k = (1 - cos(pi k/nc))/2.
    const int L = 2 * nc;
    Mesh m;
    for (int j = 0; j <= ns; ++j) {
        double y = -0.5 * w.span * std::cos(kPi * j / ns);
        if (2 * j == ns) y = 0.0;
        const double ay = std::abs(y), c = w.root_chord + (w.tip_chord - w.root_chord) * ay / (0.5 * w.span);
        const double xle = ay * w.tan_le_sweep;
        for (int v = 0; v < L; ++v) {
            const int k = v == 0 ? nc : (v < nc ? nc - v : v - nc);
            const double xi = 0.5 * (1.0 - std::cos(kPi * k / nc));
            const double zt = (k == 0 || k == nc) ? 0.0 : c * naca00_half_thickness(xi, w.t_over_c);
            m.vertices.emplace_back(xle + c * xi, y, v > nc ? zt : -zt);
        }
    }
    auto vid = [&](int j, int v) { return j * L + ((v % L) + L) % L; };
    // Side panels (j, v) -> (j, v+1) -> (j+1, v+1) -> (j+1, v): normal = (loop tangent) x (+y) points out.
    for (int j = 0; j < ns; ++j)
        for (int v = 0; v < L; ++v) m.panels.push_back({vid(j, v), vid(j, v + 1), vid(j + 1, v + 1), vid(j + 1, v)});
    // Flat tip caps: n_cap rows between the lower (row 0) and upper (row n_cap) point of each chord station k, rows
    // clustered towards both tip edges (where the flow turns round a sharp 90-degree edge); triangles at LE and TE.
    if (n_cap <= 0) n_cap = std::max(1, nc / 8);
    auto lower = [&](int j, int k) { return vid(j, k == 0 ? nc : (k == nc ? 0 : nc - k)); };
    auto upper = [&](int j, int k) { return vid(j, k == 0 ? nc : (k == nc ? 0 : nc + k)); };
    for (int side = 0; side < 2; ++side) {
        const int j = side == 0 ? 0 : ns;  // left tip (normal -y), right tip (+y)
        const int first = static_cast<int>(m.vertices.size());  // interior cap vertices, (k = 1..nc-1) x (r = 1..n_cap-1)
        for (int k = 1; k < nc; ++k) {
            const Vector3d lo = m.vertices[static_cast<size_t>(lower(j, k))], up = m.vertices[static_cast<size_t>(upper(j, k))];
            for (int r = 1; r < n_cap; ++r) m.vertices.push_back(lo + 0.5 * (1.0 - std::cos(kPi * r / n_cap)) * (up - lo));
        }
        auto cap = [&](int k, int r) {
            if (k == 0 || k == nc || r == 0) return lower(j, k);
            if (r == n_cap) return upper(j, k);
            return first + (k - 1) * (n_cap - 1) + (r - 1);
        };
        for (int k = 0; k < nc; ++k)
            for (int r = 0; r < n_cap; ++r) {
                std::array<int, 4> q = {cap(k, r), cap(k, r + 1), cap(k + 1, r + 1), cap(k + 1, r)};  // CCW about +y
                if (side == 0) q = {q[0], q[3], q[2], q[1]};
                // drop the repeated vertex at the leading edge (k = 0) or trailing edge (k + 1 = nc): a triangle
                std::array<int, 4> p = {-1, -1, -1, -1};
                int n = 0;
                for (const int v : q)
                    if (std::find(p.begin(), p.begin() + n, v) == p.begin() + n) p[static_cast<size_t>(n++)] = v;
                m.panels.push_back(p);
            }
    }
    for (int j = 0; j < ns; ++j) m.wake.push_back({j * L + L - 1, j * L, vid(j, 0), vid(j + 1, 0)});
    return m;
}

Mesh Mesh::spheroid(double a, double b, int nt, int np) {
    if (!(a > 0 && b > 0) || nt < 2 || np < 3) throw std::invalid_argument("Mesh::spheroid: bad input");
    // point(theta, phi) = (a cos theta, b sin theta cos phi, b sin theta sin phi): theta = 0 at +x.
    // d/dtheta x d/dphi points outward, so (theta, phi) -> (theta+, phi) -> (theta+, phi+) -> (theta, phi+) is CCW.
    Mesh m;
    m.vertices.emplace_back(a, 0.0, 0.0);  // pole at +x: index 0
    for (int i = 1; i < nt; ++i) {
        const double th = kPi * i / nt;
        for (int j = 0; j < np; ++j) {
            const double ph = 2.0 * kPi * j / np;
            m.vertices.emplace_back(a * std::cos(th), b * std::sin(th) * std::cos(ph), b * std::sin(th) * std::sin(ph));
        }
    }
    m.vertices.emplace_back(-a, 0.0, 0.0);  // pole at -x: last
    const int south = static_cast<int>(m.vertices.size()) - 1;
    auto ring = [&](int i, int j) { return 1 + (i - 1) * np + ((j % np) + np) % np; };  // vertex on ring i (1..nt-1)
    for (int i = 0; i < nt; ++i) {
        for (int j = 0; j < np; ++j) {
            if (i == 0)
                m.panels.push_back({0, ring(1, j), ring(1, j + 1), -1});
            else if (i == nt - 1)
                m.panels.push_back({ring(i, j), south, ring(i, j + 1), -1});
            else
                m.panels.push_back({ring(i, j), ring(i + 1, j), ring(i + 1, j + 1), ring(i, j + 1)});
        }
    }
    return m;
}

PanelMethod::PanelMethod(Mesh mesh, Vector3d wake_dir, double wake_length) : mesh_(std::move(mesh)) {
    const int N = static_cast<int>(mesh_.panels.size());
    if (N < 4) throw std::invalid_argument("PanelMethod: need at least 4 panels");
    const int NV = static_cast<int>(mesh_.vertices.size());
    for (const auto& p : mesh_.panels) {
        const int nv = p[3] < 0 ? 3 : 4;
        for (int k = 0; k < nv; ++k)
            if (p[static_cast<size_t>(k)] < 0 || p[static_cast<size_t>(k)] >= NV)
                throw std::invalid_argument("PanelMethod: vertex index out of range");
        nv_.push_back(nv);
    }
    for (int i = 0; i < N; ++i) {
        const auto& p = mesh_.panels[static_cast<size_t>(i)];
        const int nv = nv_[static_cast<size_t>(i)];
        std::array<Vector3d, 4> v;
        for (int k = 0; k < nv; ++k) v[static_cast<size_t>(k)] = mesh_.vertices[static_cast<size_t>(p[static_cast<size_t>(k)])];
        Vector3d n = nv == 3 ? Vector3d((v[1] - v[0]).cross(v[2] - v[0])) : Vector3d((v[2] - v[0]).cross(v[3] - v[1]));
        if (!(n.norm() > 0.0)) throw std::invalid_argument("PanelMethod: degenerate panel");
        n.normalize();
        Vector3d c = Vector3d::Zero();
        for (int k = 0; k < nv; ++k) c += v[static_cast<size_t>(k)];
        c /= nv;
        for (int k = 0; k < nv; ++k) v[static_cast<size_t>(k)] -= (v[static_cast<size_t>(k)] - c).dot(n) * n;  // mean plane
        // area and area centroid by a fan from vertex 0
        double A = 0.0;
        Vector3d cen = Vector3d::Zero();
        for (int k = 1; k + 1 < nv; ++k) {
            const double a = 0.5 * (v[static_cast<size_t>(k)] - v[0]).cross(v[static_cast<size_t>(k + 1)] - v[0]).dot(n);
            A += a;
            cen += a * (v[0] + v[static_cast<size_t>(k)] + v[static_cast<size_t>(k + 1)]) / 3.0;
        }
        if (!(A > 0.0)) throw std::invalid_argument("PanelMethod: panel not counter-clockwise about its normal");
        flat_.push_back(v);
        normal_.push_back(n);
        area_.push_back(A);
        centroid_.push_back(cen / A);
        const Vector3d t1 = (v[1] - v[0]).normalized();
        t1_.push_back(t1);
        t2_.push_back(n.cross(t1));
    }

    // Edge neighbours. Closed: every edge shared by exactly 2 panels. Consistently oriented: they traverse it in
    // opposite directions. Outward: enclosed volume (1/3) sum c.n A > 0 (divergence theorem).
    std::map<std::pair<int, int>, std::vector<std::pair<int, bool>>> edges;
    for (int i = 0; i < N; ++i) {
        const auto& p = mesh_.panels[static_cast<size_t>(i)];
        const int nv = nv_[static_cast<size_t>(i)];
        for (int k = 0; k < nv; ++k) {
            const int a = p[static_cast<size_t>(k)], b = p[static_cast<size_t>((k + 1) % nv)];
            edges[{std::min(a, b), std::max(a, b)}].push_back({i, a < b});
        }
    }
    // Trailing edges: mu jumps across them (by mu_wake), so they are not used for the surface gradient.
    std::set<std::pair<int, int>> te_edges;
    for (const auto& w : mesh_.wake) {
        if (w.upper < 0 || w.upper >= N || w.lower < 0 || w.lower >= N || w.v0 < 0 || w.v0 >= NV || w.v1 < 0 ||
            w.v1 >= NV || w.v0 == w.v1)
            throw std::invalid_argument("PanelMethod: wake strip index out of range");
        const std::pair<int, int> e{std::min(w.v0, w.v1), std::max(w.v0, w.v1)};
        const auto it = edges.find(e);
        if (it == edges.end() || it->second.size() != 2 ||
            !((it->second[0].first == w.upper && it->second[1].first == w.lower) ||
              (it->second[0].first == w.lower && it->second[1].first == w.upper)))
            throw std::invalid_argument("PanelMethod: wake strip edge is not shared by its upper and lower panels");
        te_edges.insert(e);
    }
    neighbours_.resize(static_cast<size_t>(N));
    for (const auto& [e, ps] : edges) {
        if (ps.size() != 2) throw std::invalid_argument("PanelMethod: mesh is not closed (edge not shared by 2 panels)");
        if (ps[0].second == ps[1].second) throw std::invalid_argument("PanelMethod: inconsistent panel orientation");
        if (te_edges.count(e)) continue;
        neighbours_[static_cast<size_t>(ps[0].first)].push_back(ps[1].first);
        neighbours_[static_cast<size_t>(ps[1].first)].push_back(ps[0].first);
    }
    double volume = 0.0;
    for (int i = 0; i < N; ++i)
        volume += centroid_[static_cast<size_t>(i)].dot(normal_[static_cast<size_t>(i)]) * area_[static_cast<size_t>(i)] / 3.0;
    if (!(volume > 0.0)) throw std::invalid_argument("PanelMethod: normals point into the body");
    // Least-squares tangential gradient: mu_k - mu_i = g . (c_k - c_i), g = (g1, g2) in the panel's (t1, t2) basis.
    for (int i = 0; i < N; ++i) {
        const auto& nb = neighbours_[static_cast<size_t>(i)];
        Eigen::Matrix<double, Eigen::Dynamic, 2> M(static_cast<Eigen::Index>(nb.size()), 2);
        for (size_t r = 0; r < nb.size(); ++r) {
            const Vector3d d = centroid_[static_cast<size_t>(nb[r])] - centroid_[static_cast<size_t>(i)];
            M(static_cast<Eigen::Index>(r), 0) = d.dot(t1_[static_cast<size_t>(i)]);
            M(static_cast<Eigen::Index>(r), 1) = d.dot(t2_[static_cast<size_t>(i)]);
        }
        const Eigen::Matrix2d MtM = M.transpose() * M;
        lsq_.push_back(MtM.inverse() * M.transpose());
    }

    // Influence matrices
    D_.resize(N, N);
    S_.resize(N, N);
    const double inv4pi = 0.25 / kPi;
    for (int j = 0; j < N; ++j) {
        const auto& v = flat_[static_cast<size_t>(j)];
        for (int i = 0; i < N; ++i) {
            const Influence f = polygon_influence(centroid_[static_cast<size_t>(i)], v.data(), nv_[static_cast<size_t>(j)],
                                                  normal_[static_cast<size_t>(j)]);
            D_(i, j) = i == j ? -0.5 : inv4pi * f.omega;  // control point just inside its own panel
            S_(i, j) = inv4pi * f.source;
        }
    }

    // Wake (Kutta condition): strip k is a flat panel from its trailing edge along wake_dir, normal towards the upper
    // panel, strength mu_w = mu_upper - mu_lower: its influence W_ik is added to column upper and subtracted from lower.
    if (!mesh_.wake.empty()) {
        if (!(wake_dir.norm() > 0.0)) throw std::invalid_argument("PanelMethod: zero wake direction");
        wake_dir_ = wake_dir.normalized();
        if (!(wake_length > 0.0)) {  // default: 1000 x the body size (far end's starting vortex ~ 1e-6 effect)
            Vector3d lo = mesh_.vertices[0], hi = lo;
            for (const auto& v : mesh_.vertices) lo = lo.cwiseMin(v), hi = hi.cwiseMax(v);
            wake_length = 1000.0 * (hi - lo).norm();
        }
        wake_length_ = wake_length;
        for (const auto& w : mesh_.wake) {
            const Vector3d a = mesh_.vertices[static_cast<size_t>(w.v0)], b = mesh_.vertices[static_cast<size_t>(w.v1)];
            const Vector3d dl = wake_length_ * wake_dir_;
            Vector3d n = (b - a).cross(wake_dir_);
            if (!(n.norm() > 0.0)) throw std::invalid_argument("PanelMethod: trailing edge parallel to the wake");
            n.normalize();
            std::array<Vector3d, 4> q = {a, b, Vector3d(b + dl), Vector3d(a + dl)};  // CCW about n
            if (n.dot(normal_[static_cast<size_t>(w.upper)] - normal_[static_cast<size_t>(w.lower)]) < 0.0) {
                n = -n;
                q = {a, Vector3d(a + dl), Vector3d(b + dl), b};
            }
            for (int i = 0; i < N; ++i) {
                const double W = inv4pi * polygon_influence(centroid_[static_cast<size_t>(i)], q.data(), 4, n).omega;
                D_(i, w.upper) += W;
                D_(i, w.lower) -= W;
            }
            wake_up_.push_back(n);
        }
    }
    lu_.compute(D_);
}

Solution PanelMethod::solve(const Vector3d& V) const {
    const int N = size();
    const double V2 = V.squaredNorm();
    if (!(V2 > 0.0)) throw std::invalid_argument("PanelMethod::solve: zero onset velocity");
    Solution s;
    s.sigma.resize(N);
    for (int i = 0; i < N; ++i) s.sigma(i) = -normal_[static_cast<size_t>(i)].dot(V);
    s.mu = lu_.solve(S_ * s.sigma);
    for (int i = 0; i < N; ++i) {
        const auto& nb = neighbours_[static_cast<size_t>(i)];
        Eigen::VectorXd dmu(static_cast<Eigen::Index>(nb.size()));
        for (size_t r = 0; r < nb.size(); ++r) dmu(static_cast<Eigen::Index>(r)) = s.mu(nb[r]) - s.mu(i);
        const Eigen::Vector2d g = lsq_[static_cast<size_t>(i)] * dmu;
        const Vector3d& n = normal_[static_cast<size_t>(i)];
        const Vector3d vel = V - V.dot(n) * n + g(0) * t1_[static_cast<size_t>(i)] + g(1) * t2_[static_cast<size_t>(i)];
        s.velocity.push_back(vel);
        s.cp.push_back(1.0 - vel.squaredNorm() / V2);
        s.force_over_q -= s.cp.back() * area_[static_cast<size_t>(i)] * n;
    }
    const int K = static_cast<int>(mesh_.wake.size());
    s.mu_wake.resize(K);
    if (K > 0) {
        // Trefftz plane normal to the wake: basis e1 (spanwise, from y) and e2 = wake x e1 ("up"). A doublet sheet of
        // strength mu with normal n is a vortex ring of circulation mu turning clockwise about n, so a strip whose
        // normal points along +e2 sheds -mu at its smaller-e1 edge and +mu at the other, the convention of trefftz().
        const Vector3d e1 = (Vector3d::UnitY() - Vector3d::UnitY().dot(wake_dir_) * wake_dir_).normalized();
        const Vector3d e2 = wake_dir_.cross(e1);
        std::vector<TrefftzStrip> strips;
        for (int k = 0; k < K; ++k) {
            const auto& w = mesh_.wake[static_cast<size_t>(k)];
            s.mu_wake(k) = s.mu(w.upper) - s.mu(w.lower);
            const Vector3d a = mesh_.vertices[static_cast<size_t>(w.v0)], b = mesh_.vertices[static_cast<size_t>(w.v1)];
            Eigen::Vector2d pa(a.dot(e1), a.dot(e2)), pb(b.dot(e1), b.dot(e2));
            if (pa.x() > pb.x()) std::swap(pa, pb);
            const double sgn = wake_up_[static_cast<size_t>(k)].dot(e2) >= 0.0 ? 1.0 : -1.0;
            strips.push_back({pa, pb, sgn * s.mu_wake(k)});
        }
        const TrefftzResult t = trefftz(strips);
        const double Vn = std::sqrt(V2);
        s.trefftz_lift_over_q = 2.0 * t.lift_over_rhoV / Vn;
        s.trefftz_drag_over_q = 2.0 * t.drag_over_rho / V2;
    }
    return s;
}

}  // namespace yf23::aero::panel
