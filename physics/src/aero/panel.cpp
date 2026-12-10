#include <yf23_physics/aero/panel.hpp>

#include <Eigen/QR>

#include <cmath>
#include <map>
#include <numbers>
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

PanelMethod::PanelMethod(Mesh mesh) : mesh_(std::move(mesh)) {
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
    neighbours_.resize(static_cast<size_t>(N));
    for (const auto& [e, ps] : edges) {
        if (ps.size() != 2) throw std::invalid_argument("PanelMethod: mesh is not closed (edge not shared by 2 panels)");
        if (ps[0].second == ps[1].second) throw std::invalid_argument("PanelMethod: inconsistent panel orientation");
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
    return s;
}

}  // namespace yf23::aero::panel
