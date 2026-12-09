#pragma once
// Gate 2: rigid-body equations of motion (6-DOF) in three settings (Stevens, Lewis & Johnson, ch. 1):
//   flat Earth   NED treated as inertial, uniform gravity                         (piloted sim, short times)
//   ECI          round Earth, inertial axes, spherical gravity                      (orbits, reference)
//   ECEF         round rotating Earth, Earth-fixed axes: Coriolis + centrifugal terms
// State (13): r (3), v (3), q (4, Hamilton scalar-first, see core/quaternion.hpp), w (3, body axes).
// Euler's equation I dw/dt = M - w x (I w) uses w relative to inertial space in every setting.
// Not modelled (REGISTER R-025): J2 / ellipsoidal gravity, gravity-gradient torque, rotating parts (engine
// angular momentum), mass change. Gate 10 adds what the flight model needs.
#include <yf23_physics/core/quaternion.hpp>

#include <Eigen/Core>

namespace yf23::flight {

using State13 = Eigen::Matrix<double, 13, 1>;

struct MassProperties {
    double mass_kg = 0.0;
    Eigen::Matrix3d inertia_B = Eigen::Matrix3d::Zero();  // tensor about the CG in body axes, kg m^2
    Eigen::Matrix3d inertia_inv_B = Eigen::Matrix3d::Zero();

    // Throws std::invalid_argument unless mass > 0 and I is symmetric, positive definite and satisfies the
    // triangle inequality of principal moments (I1 <= I2 + I3, ...), which every real body does.
    static MassProperties make(double mass_kg, const Eigen::Matrix3d& inertia_B);
};

// Forces and moments other than gravity, in body axes, moments about the CG.
struct Loads {
    Eigen::Vector3d force_B = Eigen::Vector3d::Zero();
    Eigen::Vector3d moment_B = Eigen::Vector3d::Zero();
};

namespace wgs84 {
inline constexpr double mu_m3_s2 = 3.986004418e14;     // GM, NIMA TR8350.2 (WGS 84), class A
inline constexpr double omega_rad_s = 7.292115e-5;     // Earth rotation rate, same source
}  // namespace wgs84

// Packing helpers.
inline Eigen::Vector3d r_of(const State13& x) { return x.segment<3>(0); }
inline Eigen::Vector3d v_of(const State13& x) { return x.segment<3>(3); }
inline quat::Quat q_of(const State13& x) { return x.segment<4>(6); }
inline Eigen::Vector3d w_of(const State13& x) { return x.segment<3>(10); }
State13 pack(const Eigen::Vector3d& r, const Eigen::Vector3d& v, const quat::Quat& q, const Eigen::Vector3d& w);
void normalize_quaternion(State13& x);

// Euler's equation: dw/dt = I^-1 (M - w x I w).
Eigen::Vector3d angular_acceleration(const MassProperties& mp, const Eigen::Vector3d& w_B, const Eigen::Vector3d& M_B);

// g = -mu r / |r|^3.
Eigen::Vector3d spherical_gravity(const Eigen::Vector3d& r, double mu);

// Flat Earth. r: position in NED (m); v: CG velocity in body axes (m/s); q = q_NB; w: body rate (rad/s).
//   dr/dt = C_NB v,  dv/dt = F/m + C_BN (0, 0, g) - w x v.
State13 flat_earth_derivative(const State13& x, const MassProperties& mp, const Loads& loads, double g_m_s2);

// Round Earth, ECI. r, v in ECI; q = q_IB; w = body rate relative to inertial space.
//   dr/dt = v,  dv/dt = C_IB F/m + g(r).
State13 eci_derivative(const State13& x, const MassProperties& mp, const Loads& loads, double mu);

// Round rotating Earth, ECEF (Earth spins about its z axis at omega). r in ECEF; v = velocity relative to the
// Earth, ECEF axes; q = q_EB; w = body rate relative to INERTIAL space.
//   dv/dt = C_EB F/m + g(r) - 2 W x v - W x (W x r),  dq/dt = 1/2 q (x) (0, w - C_BE W),  W = (0, 0, omega).
State13 ecef_derivative(const State13& x, const MassProperties& mp, const Loads& loads, double mu, double omega);

// Invariants of torque-free motion: T = 1/2 w.I w and H_B = I w.
double rotational_energy(const MassProperties& mp, const Eigen::Vector3d& w_B);
Eigen::Vector3d angular_momentum_B(const MassProperties& mp, const Eigen::Vector3d& w_B);

}  // namespace yf23::flight
