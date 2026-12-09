// Gate 0 step 0.3: mesh loading and measurement; geometry <-> flight frame.
#include <yf23_physics/core/frames.hpp>
#include <yf23_physics/geometry/mesh.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <Eigen/Geometry>

#include <cmath>
#include <numbers>
#include <stdexcept>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using namespace yf23;

namespace {
// UV sphere of radius r: n_lat bands, 2 n_lat segments, consistently outward-oriented.
geometry::TriangleMesh uv_sphere(double r, int n_lat) {
    geometry::TriangleMesh m;
    const int n_lon = 2 * n_lat;
    const double pi = std::numbers::pi;
    m.vertices.emplace_back(0, 0, r);  // north pole
    for (int i = 1; i < n_lat; ++i)
        for (int j = 0; j < n_lon; ++j) {
            const double th = pi * i / n_lat, ph = 2 * pi * j / n_lon;
            m.vertices.emplace_back(r * std::sin(th) * std::cos(ph), r * std::sin(th) * std::sin(ph), r * std::cos(th));
        }
    m.vertices.emplace_back(0, 0, -r);  // south pole
    const auto ring = [&](int i, int j) { return static_cast<std::uint32_t>(1 + (i - 1) * n_lon + (j % n_lon)); };
    const auto south = static_cast<std::uint32_t>(m.vertices.size() - 1);
    for (int j = 0; j < n_lon; ++j) {
        m.triangles.push_back({0u, ring(1, j), ring(1, j + 1)});
        for (int i = 1; i < n_lat - 1; ++i) {
            m.triangles.push_back({ring(i, j), ring(i + 1, j), ring(i + 1, j + 1)});
            m.triangles.push_back({ring(i, j), ring(i + 1, j + 1), ring(i, j + 1)});
        }
        m.triangles.push_back({ring(n_lat - 1, j), south, ring(n_lat - 1, j + 1)});
    }
    return m;
}
}  // namespace

TEST_CASE("[E] cube GLB with a node transform: volume, area, centroid, closed", "[mesh]") {
    // Coordinates 0, 1, 2, 3 are exact in float and double, so every sum is exact: tolerance 1e-12.
    const auto m = geometry::load_glb(YF23_TEST_DATA_DIR "/cube_translated.glb");
    CHECK(m.triangles.size() == 12);
    REQUIRE(m.parts.size() == 1);
    CHECK(m.parts[0].name == "cube");
    CHECK(m.parts[0].count == 12);
    CHECK(geometry::extract_part(m, m.parts[0]).triangles.size() == 12);
    const auto p = geometry::measure(m);
    CHECK_THAT(p.volume_m3, WithinAbs(1.0, 1e-12));
    CHECK_THAT(p.area_m2, WithinAbs(6.0, 1e-12));
    CHECK_THAT(p.centroid.x(), WithinAbs(2.5, 1e-12));  // +2 m node translation applied
    CHECK_THAT(p.centroid.y(), WithinAbs(0.5, 1e-12));
    CHECK_THAT(p.min.x(), WithinAbs(2.0, 1e-12));
    CHECK_THAT(p.max.z(), WithinAbs(1.0, 1e-12));
    CHECK(p.closed);
}

TEST_CASE("[P] volume sign, origin independence and open-edge detection", "[mesh]") {
    auto m = geometry::load_glb(YF23_TEST_DATA_DIR "/cube_translated.glb");
    for (auto& v : m.vertices) v += Eigen::Vector3d(10.0, -7.0, 3.0);  // closed: volume must not change
    CHECK_THAT(geometry::measure(m).volume_m3, WithinAbs(1.0, 1e-12));
    auto flipped = m;
    for (auto& t : flipped.triangles) std::swap(t[1], t[2]);
    CHECK_THAT(geometry::measure(flipped).volume_m3, WithinAbs(-1.0, 1e-12));
    auto open = m;
    open.triangles.resize(10);  // drop one face (2 triangles): its 4 boundary edges become open
    const auto p = geometry::measure(open);
    CHECK_FALSE(p.closed);
    CHECK(p.open_edges == 4);
}

TEST_CASE("[C] sphere volume and area converge at second order", "[mesh]") {
    // Inscribed polyhedron: errors shrink like h^2. Observed order from 3 refinements must be 2 +- 0.1.
    const double r = 1.0, V = 4.0 / 3.0 * std::numbers::pi, A = 4.0 * std::numbers::pi;
    double eV[3], eA[3];
    const int n[3] = {16, 32, 64};
    for (int k = 0; k < 3; ++k) {
        const auto p = geometry::measure(uv_sphere(r, n[k]));
        CHECK(p.closed);
        eV[k] = V - p.volume_m3;
        eA[k] = A - p.area_m2;
    }
    for (int k = 0; k < 2; ++k) {
        CHECK_THAT(std::log2(eV[k] / eV[k + 1]), WithinAbs(2.0, 0.1));
        CHECK_THAT(std::log2(eA[k] / eA[k + 1]), WithinAbs(2.0, 0.1));
    }
}

TEST_CASE("[I] missing mesh file fails loudly", "[mesh]") {
    CHECK_THROWS_AS(geometry::load_glb("no/such/file.glb"), std::runtime_error);
}

TEST_CASE("[P] geometry <-> flight body frame", "[frames]") {
    const Eigen::Matrix3d C = frames::C_BG();
    CHECK_THAT(C.determinant(), WithinAbs(1.0, 0.0));                 // proper rotation, exact
    CHECK((C * C.transpose() - Eigen::Matrix3d::Identity()).norm() == 0.0);
    CHECK((C * C - Eigen::Matrix3d::Identity()).norm() == 0.0);      // its own inverse
    // Nose tip with the CG 10 m aft of it: the nose is 10 m FORWARD in the body frame.
    const Eigen::Vector3d cg(10.0, 0.0, 0.5);
    const Eigen::Vector3d nose_B = frames::position_G_to_B(Eigen::Vector3d::Zero(), cg);
    CHECK(nose_B.isApprox(Eigen::Vector3d(10.0, 0.0, 0.5)));          // z: CG 0.5 m up -> nose 0.5 m below = +z_B
    // Round trip.
    const Eigen::Vector3d r(3.3, -1.2, 0.7);
    CHECK((frames::position_B_to_G(frames::position_G_to_B(r, cg), cg) - r).norm() < 1e-15);
    // A moment about the CG computed in G, then converted, equals the one computed in B.
    const Eigen::Vector3d F_G(1.0, 2.0, -3.0);
    const Eigen::Vector3d M_G = (r - cg).cross(F_G);
    const Eigen::Vector3d M_B = frames::position_G_to_B(r, cg).cross(frames::vector_G_to_B(F_G));
    CHECK((frames::vector_G_to_B(M_G) - M_B).norm() < 1e-14);
}
