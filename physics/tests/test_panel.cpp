// Gate 4: 3D panel method. Formulas and exact solutions audited in scripts/audit/04_panel.py.
#include <yf23_physics/aero/panel.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

using Catch::Matchers::WithinAbs;
namespace pn = yf23::aero::panel;
using Eigen::Vector3d;
using std::numbers::pi;

namespace {
struct Errors {
    double mu, cp;
};

// Prolate spheroid a >= b in axial flow V = x_hat (a = b: sphere). Exact (audit): mu = k x on the surface,
// Cp = 1 - (1 + k)^2 (1 - n_x^2), k = alpha0/(2 - alpha0); sphere k = 1/2. Compared at the exact surface point with
// the same x as the panel centroid. mu: max norm (smooth everywhere). Cp: area-weighted RMS, because at the two
// stagnation points Cp falls from 1 across one small pole triangle, so a max norm there measures where we compare,
// not the method.
Errors body_errors(double a, double b, int nt, int np) {
    double k = 0.5;
    if (a > b) {
        const double e = std::sqrt(1 - b * b / (a * a));
        const double alpha0 = 2 * (1 - e * e) / (e * e * e) * (std::atanh(e) - e);
        k = alpha0 / (2 - alpha0);
    }
    const pn::PanelMethod pm(pn::Mesh::spheroid(a, b, nt, np));
    const auto s = pm.solve(Vector3d::UnitX());
    Errors err{0, 0};
    double area = 0;
    for (int i = 0; i < pm.size(); ++i) {
        const double x = std::clamp(pm.centroids()[static_cast<size_t>(i)].x(), -a, a);
        const double th = std::acos(x / a);
        const double nx = (std::cos(th) / a) / std::hypot(std::cos(th) / a, std::sin(th) / b);
        err.mu = std::max(err.mu, std::abs(s.mu(i) - k * x) / (k * a));
        const double d = s.cp[static_cast<size_t>(i)] - (1 - (1 + k) * (1 + k) * (1 - nx * nx));
        err.cp += pm.areas()[static_cast<size_t>(i)] * d * d;
        area += pm.areas()[static_cast<size_t>(i)];
    }
    err.cp = std::sqrt(err.cp / area);
    return err;
}
}  // namespace

TEST_CASE("[E] panel influence agrees with the 30-digit quadrature", "[panel]") {
    // Tilted planar trapezoid of the audit. Values O(1), a few dozen roundings, conditioning O(1): 1e-14 absolute.
    const Vector3d e1(0.8, 0.6, 0.0);
    const Vector3d e2 = Vector3d(0.3, -0.4, 0.866).cross(e1).normalized();
    const Vector3d n = e1.cross(e2), a0(0.2, -0.1, 0.4);
    const double st[4][2] = {{0, 0}, {1.3, 0}, {1.0, 0.9}, {0.2, 0.7}};
    Vector3d v[4];
    for (int k = 0; k < 4; ++k) v[k] = a0 + st[k][0] * e1 + st[k][1] * e2;
    struct Ref {
        double s, t, h, omega, source;
    };
    const Ref refs[] = {{0.6, 0.4, 0.5, 1.86408134938445374, 1.3640004676540447},
                        {0.5, 0.5, -0.3, -2.86458561332599427, 1.77636684463808166},
                        {2.0, -0.5, 0.4, 0.0875971501649320353, 0.520226798490524924},
                        {-3.0, 4.0, -2.5, -0.0113314466829172472, 0.147667054144128467},
                        {0.6, 0.4, 0.0, std::nan(""), 3.20420586199128732},   // in the plane, inside
                        {1.8, 0.3, 0.0, 0.0, 0.775576129682321263}};          // in the plane, outside
    for (const auto& r : refs) {
        const Vector3d P = a0 + r.s * e1 + r.t * e2 + r.h * n;
        const auto f = pn::polygon_influence(P, v, 4, n);
        if (!std::isnan(r.omega)) CHECK_THAT(f.omega, WithinAbs(r.omega, 1e-14));
        CHECK_THAT(f.source, WithinAbs(r.source, 1e-14));
    }
}

TEST_CASE("[E] solid angles of a closed surface: -4 pi inside, 0 outside", "[panel]") {
    // Gauss: exact for any closed polyhedron. 6 panels x 2 triangles of atan2: 1e-14.
    pn::Mesh cube;
    for (int x : {-1, 1})
        for (int y : {-1, 1})
            for (int z : {-1, 1}) cube.vertices.emplace_back(x, y, z);
    auto id = [](int x, int y, int z) { return (x > 0 ? 4 : 0) + (y > 0 ? 2 : 0) + (z > 0 ? 1 : 0); };
    cube.panels = {{id(1, -1, -1), id(1, 1, -1), id(1, 1, 1), id(1, -1, 1)},
                   {id(-1, -1, -1), id(-1, -1, 1), id(-1, 1, 1), id(-1, 1, -1)},
                   {id(-1, 1, -1), id(-1, 1, 1), id(1, 1, 1), id(1, 1, -1)},
                   {id(-1, -1, -1), id(1, -1, -1), id(1, -1, 1), id(-1, -1, 1)},
                   {id(-1, -1, 1), id(1, -1, 1), id(1, 1, 1), id(-1, 1, 1)},
                   {id(-1, -1, -1), id(-1, 1, -1), id(1, 1, -1), id(1, -1, -1)}};
    const pn::PanelMethod pm(cube);
    for (const auto& [P, target] : {std::pair{Vector3d(0.3, -0.2, 0.55), -4 * pi}, std::pair{Vector3d(2.5, 0.4, -1.7), 0.0}}) {
        double tot = 0;
        for (const auto& p : cube.panels) {
            const Vector3d v[4] = {cube.vertices[p[0]], cube.vertices[p[1]], cube.vertices[p[2]], cube.vertices[p[3]]};
            tot += pn::polygon_influence(P, v, 4, (v[2] - v[0]).cross(v[3] - v[1]).normalized()).omega;
        }
        CHECK_THAT(tot, WithinAbs(target, 1e-14));
    }
    // ... so every row of the doublet matrix of a closed body sums to -1 (control points inside)
    for (int i = 0; i < pm.size(); ++i) CHECK_THAT(pm.doublet_matrix().row(i).sum(), WithinAbs(-1.0, 1e-14));
}

TEST_CASE("[P] sphere mesh: planar panels, closed, rows of D sum to -1", "[panel]") {
    // Surface-of-revolution quads are exactly planar (two parallel chords), so the polyhedron is closed and the
    // row-sum identity holds to rounding: sums of ~300 terms of size 1/N, 1e-12.
    const pn::PanelMethod pm(pn::Mesh::spheroid(1.0, 1.0, 12, 24));
    double area = 0;
    for (double A : pm.areas()) area += A;
    CHECK(area < 4 * pi);  // inscribed polyhedron
    for (int i = 0; i < pm.size(); ++i) CHECK_THAT(pm.doublet_matrix().row(i).sum(), WithinAbs(-1.0, 1e-12));
}

TEST_CASE("[C] sphere: doublet strength and Cp converge to the exact solution", "[panel]") {
    // Low-order method: constant strengths and a least-squares gradient on an inscribed polyhedron, so first order
    // in h is the a-priori expectation (second order where the mesh is smooth and symmetric). Require errors to fall
    // monotonically with an observed order >= 0.9 on the last refinement.
    Errors e[3];
    for (int k = 0; k < 3; ++k) e[k] = body_errors(1.0, 1.0, 6 << k, 12 << k);
    for (int k = 0; k < 2; ++k) {
        CHECK(e[k + 1].mu < e[k].mu);
        CHECK(e[k + 1].cp < e[k].cp);
    }
    CHECK(std::log2(e[1].mu / e[2].mu) >= 0.9);
    CHECK(std::log2(e[1].cp / e[2].cp) >= 0.9);
}

TEST_CASE("[C] prolate spheroid 4:1: doublet strength and Cp converge to Lamb's solution", "[panel]") {
    Errors e[3];
    for (int k = 0; k < 3; ++k) e[k] = body_errors(2.0, 0.5, 6 << k, 12 << k);
    for (int k = 0; k < 2; ++k) {
        CHECK(e[k + 1].mu < e[k].mu);
        CHECK(e[k + 1].cp < e[k].cp);
    }
    CHECK(std::log2(e[1].mu / e[2].mu) >= 0.9);
    CHECK(std::log2(e[1].cp / e[2].cp) >= 0.9);
}

TEST_CASE("[P] d'Alembert: net force on a closed body vanishes", "[panel]") {
    // (a) Spheroid meshes are centrally symmetric (r -> -r) and the potential solution is odd, so sum cp n A = 0 to
    // rounding for any onset direction (O(N) terms of size 1/N: 1e-13).
    const pn::PanelMethod sph(pn::Mesh::spheroid(2.0, 0.5, 12, 24));
    CHECK(sph.solve(Vector3d(1.0, 0.3, -0.2)).force_over_q.norm() <= 1e-13);
    // (b) An egg (radius scaled by 1 + 0.3 x) has no fore-aft symmetry: the discrete axial force is a discretisation
    // error and must fall with refinement (observed order >= 0.9, as for Cp). Transverse forces cancel by symmetry.
    double f[3];
    for (int k = 0; k < 3; ++k) {
        auto m = pn::Mesh::spheroid(1.0, 1.0, 6 << k, 12 << k);
        for (auto& v : m.vertices) {
            v.y() *= 1.0 + 0.3 * v.x();
            v.z() *= 1.0 + 0.3 * v.x();
        }
        f[k] = std::abs(pn::PanelMethod(m).solve(Vector3d::UnitX()).force_over_q.x()) / pi;
    }
    CHECK(f[1] < f[0]);
    CHECK(f[2] < f[1]);
    CHECK(std::log2(f[1] / f[2]) >= 0.9);
}

TEST_CASE("[P] the solution is linear in the onset velocity", "[panel]") {
    // Same LU, linear right-hand side: mu(V1 + V2) = mu(V1) + mu(V2) to rounding (condition of D ~ 10: 1e-13).
    const pn::PanelMethod pm(pn::Mesh::spheroid(1.5, 0.7, 8, 16));
    const Vector3d V1(1.0, 0.2, -0.1), V2(-0.3, 0.8, 0.4);
    const auto s1 = pm.solve(V1), s2 = pm.solve(V2), s12 = pm.solve(V1 + V2);
    CHECK((s12.mu - s1.mu - s2.mu).cwiseAbs().maxCoeff() <= 1e-13 * s12.mu.cwiseAbs().maxCoeff());
}

TEST_CASE("[I] panel method rejects bad meshes", "[panel]") {
    CHECK_THROWS_AS(pn::Mesh::spheroid(1.0, 0.0, 8, 16), std::invalid_argument);
    auto open = pn::Mesh::spheroid(1.0, 1.0, 6, 8);
    open.panels.pop_back();
    CHECK_THROWS_AS(pn::PanelMethod(open), std::invalid_argument);
    auto bad = pn::Mesh::spheroid(1.0, 1.0, 6, 8);
    bad.panels[3][1] = 10000;
    CHECK_THROWS_AS(pn::PanelMethod(bad), std::invalid_argument);
    auto flipped = pn::Mesh::spheroid(1.0, 1.0, 6, 8);
    std::swap(flipped.panels[10][1], flipped.panels[10][3]);  // one panel reversed: its edges run the wrong way
    CHECK_THROWS_AS(pn::PanelMethod(flipped), std::invalid_argument);
    auto inside_out = pn::Mesh::spheroid(1.0, 1.0, 6, 8);
    for (auto& p : inside_out.panels) std::swap(p[1], p[p[3] < 0 ? 2 : 3]);  // all reversed: consistent but inward
    CHECK_THROWS_AS(pn::PanelMethod(inside_out), std::invalid_argument);
    const pn::PanelMethod pm(pn::Mesh::spheroid(1.0, 1.0, 6, 8));
    CHECK_THROWS_AS(pm.solve(Vector3d::Zero()), std::invalid_argument);
}

