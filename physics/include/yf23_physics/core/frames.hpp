#pragma once
// Geometry frame G (x aft, y right, z up, origin nose tip) <-> flight body frame B
// (x forward, y right, z down, origin CG). docs/CONVENTIONS.md section 2.
#include <Eigen/Core>

namespace yf23::frames {

// C_BG = R_y(pi) = diag(-1, 1, -1): turns G components into B components. Its own inverse.
inline Eigen::Matrix3d C_BG() { return Eigen::Vector3d(-1.0, 1.0, -1.0).asDiagonal(); }

// Positions: r_B = C_BG (r_G - r_cg_G).
inline Eigen::Vector3d position_G_to_B(const Eigen::Vector3d& r_G, const Eigen::Vector3d& r_cg_G) {
    return C_BG() * (r_G - r_cg_G);
}
inline Eigen::Vector3d position_B_to_G(const Eigen::Vector3d& r_B, const Eigen::Vector3d& r_cg_G) {
    return C_BG() * r_B + r_cg_G;
}

// Free vectors (velocity, force, moment about the CG): no origin shift.
inline Eigen::Vector3d vector_G_to_B(const Eigen::Vector3d& v_G) { return C_BG() * v_G; }

}  // namespace yf23::frames
