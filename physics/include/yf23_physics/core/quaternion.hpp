#pragma once
// Attitude quaternions: Hamilton convention, scalar first, q = (q0, q1, q2, q3) = (cos(a/2), n sin(a/2)).
// q_AB turns B components into A components: (0, v_A) = q_AB (x) (0, v_B) (x) conj(q_AB), i.e. v_A = C_AB(q_AB) v_B.
// Kinematics: dq_AB/dt = 1/2 q_AB (x) (0, w), w = angular velocity of B relative to A, in B components.
// Euler angles: 3-2-1 sequence (yaw psi, pitch theta, roll phi), C_AB = R_z(psi) R_y(theta) R_x(phi).
// docs/CONVENTIONS.md; Stevens, Lewis & Johnson, Aircraft Control and Simulation (3rd ed.), sec. 1.8.
#include <Eigen/Core>
#include <Eigen/Geometry>

#include <algorithm>
#include <cmath>

namespace yf23::quat {

using Quat = Eigen::Vector4d;

inline Quat identity() { return Quat(1.0, 0.0, 0.0, 0.0); }

inline Quat multiply(const Quat& p, const Quat& q) {
    const Eigen::Vector3d pv = p.tail<3>(), qv = q.tail<3>();
    Quat r;
    r(0) = p(0) * q(0) - pv.dot(qv);
    r.tail<3>() = p(0) * qv + q(0) * pv + pv.cross(qv);
    return r;
}

inline Quat conjugate(const Quat& q) { return Quat(q(0), -q(1), -q(2), -q(3)); }

// Rotation by angle (rad) about a unit axis.
inline Quat from_axis_angle(const Eigen::Vector3d& unit_axis, double angle) {
    Quat q;
    q(0) = std::cos(0.5 * angle);
    q.tail<3>() = std::sin(0.5 * angle) * unit_axis;
    return q;
}

// C_AB for a unit quaternion q_AB (Stevens, Lewis & Johnson eq. 1.8-16 transposed to the A <- B direction).
inline Eigen::Matrix3d to_dcm(const Quat& q) {
    const double q0 = q(0), q1 = q(1), q2 = q(2), q3 = q(3);
    Eigen::Matrix3d C;
    C << 1 - 2 * (q2 * q2 + q3 * q3), 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2),
        2 * (q1 * q2 + q0 * q3), 1 - 2 * (q1 * q1 + q3 * q3), 2 * (q2 * q3 - q0 * q1),
        2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), 1 - 2 * (q1 * q1 + q2 * q2);
    return C;
}

// dq/dt = 1/2 q (x) (0, w).
inline Quat derivative(const Quat& q, const Eigen::Vector3d& w) {
    Quat wq;
    wq(0) = 0.0;
    wq.tail<3>() = w;
    return 0.5 * multiply(q, wq);
}

// q_AB from 3-2-1 Euler angles (roll phi, pitch theta, yaw psi), rad.
inline Quat from_euler321(double phi, double theta, double psi) {
    const double cf = std::cos(0.5 * phi), sf = std::sin(0.5 * phi);
    const double ct = std::cos(0.5 * theta), st = std::sin(0.5 * theta);
    const double cp = std::cos(0.5 * psi), sp = std::sin(0.5 * psi);
    return Quat(cf * ct * cp + sf * st * sp, sf * ct * cp - cf * st * sp, cf * st * cp + sf * ct * sp,
                cf * ct * sp - sf * st * cp);
}

// (phi, theta, psi) from a unit q_AB; theta in [-pi/2, pi/2], phi and psi in (-pi, pi]. Singular at theta = +-pi/2.
inline Eigen::Vector3d to_euler321(const Quat& q) {
    const double q0 = q(0), q1 = q(1), q2 = q(2), q3 = q(3);
    const double phi = std::atan2(2 * (q0 * q1 + q2 * q3), 1 - 2 * (q1 * q1 + q2 * q2));
    const double theta = std::asin(std::clamp(2 * (q0 * q2 - q1 * q3), -1.0, 1.0));
    const double psi = std::atan2(2 * (q0 * q3 + q1 * q2), 1 - 2 * (q2 * q2 + q3 * q3));
    return {phi, theta, psi};
}

}  // namespace yf23::quat
