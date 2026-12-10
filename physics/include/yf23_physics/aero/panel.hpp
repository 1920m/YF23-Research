#pragma once
// Gate 4: 3D low-order panel method (constant-strength sources and doublets, Dirichlet / Morino formulation;
// Katz & Plotkin, Low-Speed Aerodynamics, 2nd ed., ch. 9-12; formulas audited in scripts/audit/04_panel.py).
//  Green's third identity for the perturbation potential, n pointing into the fluid:
//    phi(P) = -(1/4pi) int sigma/r dS + (1/4pi) int mu d(1/r)/dn_Q dS,   mu = phi_out - phi_in, sigma = jump in dphi/dn.
//  Dirichlet choice phi_in = 0: sigma = -n . V_inf is known, mu = phi_out on the surface, and at a control point just
//  inside every panel  sum_j D_ij mu_j = sum_j S_ij sigma_j  with D_ij = Omega_ij/(4 pi) (D_ii = -1/2) and
//  S_ij = (1/4pi) int_j dS/r. Surface velocity = tangential V_inf + grad mu (least squares over edge neighbours).
// Model limits (REGISTER R-029): inviscid, incompressible, attached flow; flat panels (non-planar quads are projected
// onto their mean plane); constant strength per panel (first-order surface velocity).
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/LU>

#include <array>
#include <vector>

namespace yf23::aero::panel {

using Eigen::Vector3d;

// Influence of a planar polygon (3 or 4 vertices, counter-clockwise about its unit normal n) at P, unit strength:
//   omega  = signed solid angle (positive on the +n side) = int n.(P - Q)/|P - Q|^3 dS
//   source = int dS/|P - Q|  (closed form: sum_k s_k ln((r_k + r_k+1 + d_k)/(r_k + r_k+1 - d_k)) - z omega)
struct Influence {
    double omega, source;
};
Influence polygon_influence(const Vector3d& P, const Vector3d* verts, int n_verts, const Vector3d& normal);

// Closed surface mesh: shared vertices, panels as 3 or 4 vertex indices (4th = -1 for a triangle), counter-clockwise
// seen from the fluid (outward normal).
struct Mesh {
    std::vector<Vector3d> vertices;
    std::vector<std::array<int, 4>> panels;

    // Body of revolution about the x axis, uniform in the parametric angle theta (0 at the nose, +x... see .cpp) and in
    // the azimuth phi: n_theta bands (triangles at both poles) x n_phi panels; panel index = band * n_phi + j.
    // Ellipsoid of revolution with semi-axes a (along x) and b; a = b gives a sphere.
    static Mesh spheroid(double a, double b, int n_theta, int n_phi);
};

struct Solution {
    Eigen::VectorXd mu, sigma;          // doublet (= surface perturbation potential) and source strength per panel
    std::vector<Vector3d> velocity;     // total surface velocity at each control point (tangential)
    std::vector<double> cp;             // 1 - |V|^2 / |V_inf|^2
    Vector3d force_over_q = Vector3d::Zero();  // -sum cp n A (m^2); zero for a closed body in potential flow
};

class PanelMethod {
public:
    // Builds planar panels, both influence matrices (O(N^2)) and the LU factorisation of D (O(N^3)).
    explicit PanelMethod(Mesh mesh);
    Solution solve(const Vector3d& V_inf) const;

    int size() const { return static_cast<int>(centroid_.size()); }
    const std::vector<Vector3d>& centroids() const { return centroid_; }
    const std::vector<Vector3d>& normals() const { return normal_; }
    const std::vector<double>& areas() const { return area_; }
    const Eigen::MatrixXd& doublet_matrix() const { return D_; }
    const Mesh& mesh() const { return mesh_; }

private:
    Mesh mesh_;
    std::vector<std::array<Vector3d, 4>> flat_;  // panel vertices projected onto the mean plane
    std::vector<int> nv_;
    std::vector<Vector3d> centroid_, normal_, t1_, t2_;
    std::vector<double> area_;
    std::vector<std::vector<int>> neighbours_;   // panels sharing an edge
    std::vector<Eigen::Matrix<double, 2, Eigen::Dynamic>> lsq_;  // least-squares gradient operator per panel
    Eigen::MatrixXd D_, S_;
    Eigen::PartialPivLU<Eigen::MatrixXd> lu_;
};

}  // namespace yf23::aero::panel
