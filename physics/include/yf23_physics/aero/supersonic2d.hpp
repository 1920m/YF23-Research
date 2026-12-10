#pragma once
// Gate 5: two-dimensional supersonic aerofoils with sharp leading edges, three theories of increasing order
// (audited in scripts/audit/05_compressible.py):
//  - linear (Ackeret):       Cp = 2 theta / B,             B = sqrt(M^2 - 1)
//  - second order (Busemann): Cp = C1 theta + C2 theta^2, C2 = ((g+1) M^4 - 4 B^2) / (2 B^4)
//  - shock-expansion: an oblique shock or a Prandtl-Meyer expansion at every corner, marching from the leading edge.
//    Exact for the inviscid flow while the waves reflected where expansions meet the bow shock miss the surface
//    (true for the flat plate; the reflections are weak for thin convex sections).
// theta is the local compression angle of each straight panel relative to the free stream (positive = the surface
// turns into the flow). Each theory gives a constant Cp per panel; forces come from the exact panel geometry.
// Sections lie in aerofoil axes (x aft along the chord, z up); chord 1, leading edge (0, 0), trailing edge (1, 0).
#include <Eigen/Core>

#include <vector>

namespace yf23::aero {

struct Polygon2D {
    std::vector<Eigen::Vector2d> upper, lower;  // from the leading edge to the trailing edge, x strictly increasing
};
Polygon2D flat_plate_section();
Polygon2D diamond_section(double t_over_c);                  // symmetric double wedge, thickest at mid-chord
Polygon2D biconvex_section(double t_over_c, int n_per_side);  // parabolic arcs z = +-2 t x (1 - x), n chords each

enum class SupersonicTheory { linear, second_order, shock_expansion };

struct Section2DResult {
    double cl = 0, cd = 0, cm_le = 0;           // per unit chord; cm about the leading edge, nose up positive
    std::vector<double> cp_upper, cp_lower;     // per panel, in the order of the vertices
};

// alpha: angle of attack, the free stream comes from (cos a, sin a) relative to the chord. Throws if M <= 1, if the
// section is malformed, or (shock-expansion) if a shock detaches, a flow turns subsonic before the trailing edge, or
// an expansion passes nu_max.
Section2DResult supersonic_section(const Polygon2D& section, double mach, double alpha_rad, SupersonicTheory theory,
                                   double g = 1.4);

}  // namespace yf23::aero
