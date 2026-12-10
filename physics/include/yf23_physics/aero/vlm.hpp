#pragma once
// Gate 3: steady vortex-lattice method with vortex rings (Katz & Plotkin, Low-Speed Aerodynamics, 2nd ed.,
// sec. 12.3; formulas audited in scripts/audit/03_vlm.py).
//  - Geometry in frame G (x aft, y right, z up, metres). Each panel carries a vortex ring whose front edge lies on
//    the panel's 1/4-chord line and whose back edge lies on the next panel's 1/4-chord line; the control point is at
//    the panel's 3/4 chord (the 1/4-3/4 rule: exact 2 pi lift slope for a 2D flat plate).
//  - The wake is fixed and planar: each trailing-edge ring continues as two semi-infinite legs along wake_dir.
//  - Boundary condition (V_onset + v_induced) . n = 0 at every control point -> dense system A Gamma = -V . n.
//  - Forces: Kutta-Joukowski, dF = rho (V_onset + v_induced) x (Gamma_net l), on every bound segment (spanwise and
//    chordwise); induced drag also from the Trefftz plane.
// Model limits (REGISTER R-026): inviscid, thin surface (no thickness), attached flow with a fixed planar wake;
// vortex lift only through the Polhamus analogy below. Subsonic compressibility (Gate 5) by the Prandtl-Glauert-
// Goethert transformation: linear theory, so only while the local flow stays subsonic (M below critical).
//  - Compressible linear potential: beta^2 phi_xx + phi_yy + phi_zz = 0, beta = sqrt(1 - M^2), x along the free
//    stream (taken as +x_G: small incidence and sideslip). phi(x, y, z) = phi'(x/beta, y, z) with phi' harmonic
//    (audit), so a vortex segment's velocity is the incompressible one evaluated with every x coordinate divided by
//    beta, followed by u = u'/beta, v = v', w = w'. Same circulation, same Kutta-Joukowski force rho V x Gamma l.
#include <yf23_physics/geometry/planform.hpp>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/LU>

#include <string>
#include <vector>

namespace yf23::aero {

using Eigen::Vector3d;

// Velocity induced at P by a straight vortex segment A -> B of unit circulation (right-hand rule).
// Returns zero within `core` x |B - A| of the segment's line, and for a zero-length segment.
Vector3d segment_velocity(const Vector3d& P, const Vector3d& A, const Vector3d& B, double core = 1e-10);

// Unit-circulation semi-infinite vortex from A to infinity along the unit vector dir.
// v = (dir x r)/|dir x r|^2 (1 + dir.r/|r|)/(4 pi), r = P - A. Zero within core x |r| of the line.
Vector3d semi_infinite_velocity(const Vector3d& P, const Vector3d& A, const Vector3d& dir, double core = 1e-10);

enum class Spacing { uniform, cosine };

// One spanwise station: leading-edge point, chord (along +x_G before incidence) and incidence (nose up, about y).
struct Section {
    Vector3d le_G;
    double chord_m;
    double incidence_rad = 0.0;
};

// A lifting surface: structured grid of panel corners, nc chordwise x ns spanwise panels; i = 0 at the leading
// edge, j increasing with the order of the sections (for a wing: toward +y, so normals point up, +z_G).
class Surface {
public:
    Surface(std::string name, int nc, int ns, std::vector<Vector3d> corners);  // (nc+1)(ns+1), index i*(ns+1)+j
    // Consecutive sections bound one spanwise panel column; chordwise points by `chordwise` spacing.
    static Surface from_sections(std::string name, const std::vector<Section>& sections, int nc, Spacing chordwise);

    const Vector3d& corner(int i, int j) const { return corners_[static_cast<size_t>(i * (ns_ + 1) + j)]; }
    int nc() const { return nc_; }
    int ns() const { return ns_; }
    const std::string& name() const { return name_; }

private:
    std::string name_;
    int nc_, ns_;
    std::vector<Vector3d> corners_;
};

// Whole trapezoidal wing (both halves through the centreline) in frame G at z = 0. Spanwise stations by `spanwise`
// spacing over [-b/2, b/2]; ns must be even so that y = 0 (the leading-edge kink) is a station.
Surface trapezoid_surface(const geometry::TrapezoidalWing& w, int nc, int ns, Spacing chordwise = Spacing::uniform,
                          Spacing spanwise = Spacing::cosine);

// Elliptic wing with a straight, unswept quarter-chord line at x = c0/4; cosine spanwise stations.
Surface elliptic_surface(double span_m, double root_chord_m, int nc, int ns);

struct Flow {
    double alpha_rad = 0.0;
    double beta_rad = 0.0;
    double speed_m_s = 1.0;
    double density_kg_m3 = 1.0;
    Vector3d body_rates_B = Vector3d::Zero();  // p, q, r in the flight body frame B (rad/s)
};

struct Reference {
    double area_m2, chord_m, span_m;
    Vector3d moment_ref_G;  // moment reference (normally the CG) in frame G
};

struct Result {
    Eigen::VectorXd gamma;  // ring circulation per panel (m^2/s), surfaces in order, row-major i*ns + j
    Vector3d force_G = Vector3d::Zero(), moment_G = Vector3d::Zero();
    // Coefficients: lift and drag in wind axes, side force and moments in body axes B (Cl roll, Cm pitch, Cn yaw).
    double CL = 0, CD = 0, CY = 0, Cl = 0, Cm = 0, Cn = 0;
    double CL_trefftz = 0, CDi_trefftz = 0;  // far field: lift and induced drag
    std::vector<Vector3d> panel_force_G;     // per panel (for pressure plots and loads)
    std::vector<double> panel_dCp;           // lower - upper pressure coefficient, (dF . n)/(q A)
};

class VortexLattice {
public:
    // Builds the geometry and factorises the influence matrix once (it depends only on geometry and wake).
    // mach in [0, 1): free-stream Mach number for the Prandtl-Glauert-Goethert kernel (0 = incompressible).
    explicit VortexLattice(std::vector<Surface> surfaces, Vector3d wake_dir_G = Vector3d::UnitX(), double mach = 0.0);

    Result solve(const Flow& flow, const Reference& ref) const;

    int panel_count() const { return static_cast<int>(cp_.size()); }
    double mach() const { return mach_; }
    const std::vector<Vector3d>& control_points() const { return cp_; }
    const std::vector<Vector3d>& normals() const { return n_; }
    const std::vector<double>& areas() const { return area_; }
    const std::vector<Surface>& surfaces() const { return surfaces_; }
    // Velocity induced at P by panel m's ring (and its wake legs) for unit circulation.
    Vector3d ring_velocity(int m, const Vector3d& P) const;

private:
    struct Ring {
        Vector3d c[4];  // R(i,j), R(i,j+1), R(i+1,j+1), R(i+1,j)
        bool trailing_edge;
    };
    // A bound vortex segment a -> b carrying Gamma[plus] - Gamma[minus] (-1 = none); its force goes to panels
    // p1 and p2 (half each when both exist).
    struct BoundSegment {
        Vector3d a, b;
        int plus, minus, p1, p2;
    };
    struct StripRef {
        Eigen::Vector2d left, right;
        int panel;
    };
    Vector3d onset_G(const Flow& flow, const Reference& ref, const Vector3d& P) const;
    static Vector3d ring_velocity_incompressible(const Ring& r, const Vector3d& wake, const Vector3d& P);

    std::vector<Surface> surfaces_;
    Vector3d wake_;
    double mach_ = 0.0, beta_ = 1.0;
    std::vector<Ring> rings_pg_;  // rings with x / beta (Goethert space), used when mach > 0
    Vector3d wake_pg_;
    std::vector<Ring> rings_;
    std::vector<Vector3d> cp_, n_;
    std::vector<double> area_;
    std::vector<int> offset_;  // first panel index of each surface
    std::vector<BoundSegment> bound_;
    std::vector<StripRef> strips_;
    Eigen::PartialPivLU<Eigen::MatrixXd> lu_;
    // Induced velocity at every bound-segment midpoint per unit Gamma (3 rows per segment). Geometry only, so it is
    // built once; skipped (computed per solve) when it would exceed 256 MB.
    Eigen::MatrixXd induced_;
};

// Trefftz plane: trailing vortex sheet as strips between points (y, z), each with the circulation of its
// trailing-edge panel. Returns L/(rho V) = sum Gamma dy and D/rho = -1/2 sum Gamma (v . n) |ds|.
struct TrefftzStrip {
    Eigen::Vector2d left, right;  // (y, z)
    double gamma;
};
struct TrefftzResult {
    double lift_over_rhoV = 0.0, drag_over_rho = 0.0;
};
TrefftzResult trefftz(const std::vector<TrefftzStrip>& strips);

// Polhamus leading-edge-suction analogy (NASA TN D-3767): CL = Kp sin a cos^2 a + Kv sin^2 a cos a,
// Kv = (Kp - Kp^2 Ki)/cos(Lambda_LE), Kp = dCL/da and Ki = CDi/CL^2 from the potential solution.
struct Polhamus {
    double Kp, Ki, Kv;
    double CL(double alpha_rad) const;
    double CL_potential(double alpha_rad) const;
};
Polhamus polhamus(double Kp, double Ki, double le_sweep_rad);

}  // namespace yf23::aero
