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

// A sharp trailing-edge segment that sheds wake: the edge (v0, v1) shared by the upper and lower trailing-edge
// panels. Kutta condition (Morino): the wake strip behind it carries mu_w = mu_upper - mu_lower, the jump in
// potential across the wake, constant downstream (steady flow, no roll-up).
struct WakeStrip {
    int upper, lower, v0, v1;
};

// Symmetric NACA 4-digit section 00tt with the closed-trailing-edge coefficient (-0.1036):
// z_t/c = 5 t (0.2969 sqrt(x) - 0.1260 x - 0.3516 x^2 + 0.2843 x^3 - 0.1036 x^4), x = x/c in [0, 1].
double naca00_half_thickness(double x_over_c, double t_over_c);

// Straight-tapered wing in frame G (x aft, y right, z up), both halves, root leading edge at the origin.
struct WingSpec {
    double span, root_chord, tip_chord, tan_le_sweep, t_over_c;
};

// Closed surface mesh: shared vertices, panels as 3 or 4 vertex indices (4th = -1 for a triangle), counter-clockwise
// seen from the fluid (outward normal).
struct Mesh {
    std::vector<Vector3d> vertices;
    std::vector<std::array<int, 4>> panels;
    std::vector<WakeStrip> wake;  // empty for a non-lifting body

    // Body of revolution about the x axis, uniform in the parametric angle theta (0 at the nose, +x... see .cpp) and in
    // the azimuth phi: n_theta bands (triangles at both poles) x n_phi panels; panel index = band * n_phi + j.
    // Ellipsoid of revolution with semi-axes a (along x) and b; a = b gives a sphere.
    static Mesh spheroid(double a, double b, int n_theta, int n_phi);

    // Wing with NACA 00tt sections and flat tip caps. n_chord panels per surface (cosine spacing, clustered at the
    // leading and trailing edges), n_span spanwise strips (cosine spacing, clustered at the tips). Panel index of strip j,
    // loop segment m = j * 2 n_chord + m, with m = 0 the lower trailing-edge panel, running forward along the lower
    // surface, round the leading edge and aft along the upper surface to m = 2 n_chord - 1; then the tip caps, each
    // n_chord x n_cap panels (n_cap rows across the thickness; 0 = max(1, n_chord / 8), so they refine with the mesh).
    // One wake strip per spanwise strip.
    static Mesh wing(const WingSpec& spec, int n_chord, int n_span, int n_cap = 0);
};

struct Solution {
    Eigen::VectorXd mu, sigma;          // doublet (= surface perturbation potential) and source strength per panel
    Eigen::VectorXd mu_wake;            // wake doublet per wake strip = mu_upper - mu_lower (circulation, m^2/s)
    std::vector<Vector3d> velocity;     // total surface velocity at each control point (tangential)
    std::vector<double> cp;             // 1 - |V|^2 / |V_inf|^2
    Vector3d force_over_q = Vector3d::Zero();  // -sum cp n A (m^2); zero for a closed body in potential flow
    // Trefftz plane (far wake, normal to the wake direction): L/q and D_i/q in m^2 from the wake circulation;
    // lift along the wake-frame "up" (G: z for a wake along x). Zero without a wake.
    double trefftz_lift_over_q = 0.0, trefftz_drag_over_q = 0.0;
};

class PanelMethod {
public:
    // Builds planar panels, both influence matrices (O(N^2)) and the LU factorisation of D (O(N^3)). Wake strips (if
    // the mesh has any) are flat panels from each trailing-edge segment along wake_dir to wake_length; their influence
    // is folded into the columns of the upper (+) and lower (-) trailing-edge panels, so the unknowns stay N.
    explicit PanelMethod(Mesh mesh, Vector3d wake_dir = Vector3d::UnitX(), double wake_length = 0.0);
    Solution solve(const Vector3d& V_inf) const;

    int size() const { return static_cast<int>(centroid_.size()); }
    const std::vector<Vector3d>& centroids() const { return centroid_; }
    const std::vector<Vector3d>& normals() const { return normal_; }
    const std::vector<double>& areas() const { return area_; }
    const Eigen::MatrixXd& doublet_matrix() const { return D_; }
    const Mesh& mesh() const { return mesh_; }
    double wake_length() const { return wake_length_; }

private:
    Mesh mesh_;
    Vector3d wake_dir_;
    double wake_length_ = 0.0;
    std::vector<std::array<Vector3d, 4>> flat_;  // panel vertices projected onto the mean plane
    std::vector<int> nv_;
    std::vector<Vector3d> centroid_, normal_, t1_, t2_;
    std::vector<double> area_;
    std::vector<std::vector<int>> neighbours_;   // panels sharing an edge (not across a trailing edge)
    std::vector<Vector3d> wake_up_;              // unit normal of each wake strip (towards its upper panel)
    std::vector<Eigen::Matrix<double, 2, Eigen::Dynamic>> lsq_;  // least-squares gradient operator per panel
    Eigen::MatrixXd D_, S_;                      // D includes the wake (Kutta) columns
    Eigen::PartialPivLU<Eigen::MatrixXd> lu_;
};

}  // namespace yf23::aero::panel
