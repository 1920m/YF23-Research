#include <yf23_physics/flight/rigid_body.hpp>

#include <Eigen/Eigenvalues>

#include <cmath>
#include <stdexcept>

namespace yf23::flight {

MassProperties MassProperties::make(double mass_kg, const Eigen::Matrix3d& I) {
    if (!(mass_kg > 0.0) || !std::isfinite(mass_kg)) throw std::invalid_argument("MassProperties: mass must be > 0");
    if (!I.allFinite()) throw std::invalid_argument("MassProperties: inertia not finite");
    const double scale = I.cwiseAbs().maxCoeff();
    if (!((I - I.transpose()).cwiseAbs().maxCoeff() <= 1e-12 * scale))
        throw std::invalid_argument("MassProperties: inertia tensor not symmetric");
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> es(I);
    const Eigen::Vector3d p = es.eigenvalues();  // ascending
    if (!(p(0) > 0.0)) throw std::invalid_argument("MassProperties: inertia tensor not positive definite");
    if (p(2) > (p(0) + p(1)) * (1.0 + 1e-12))
        throw std::invalid_argument("MassProperties: principal moments violate the triangle inequality");
    MassProperties mp;
    mp.mass_kg = mass_kg;
    mp.inertia_B = I;
    mp.inertia_inv_B = I.inverse();
    return mp;
}

State13 pack(const Eigen::Vector3d& r, const Eigen::Vector3d& v, const quat::Quat& q, const Eigen::Vector3d& w) {
    State13 x;
    x << r, v, q, w;
    return x;
}

void normalize_quaternion(State13& x) { x.segment<4>(6).normalize(); }

Eigen::Vector3d angular_acceleration(const MassProperties& mp, const Eigen::Vector3d& w, const Eigen::Vector3d& M) {
    return mp.inertia_inv_B * (M - w.cross(mp.inertia_B * w));
}

Eigen::Vector3d spherical_gravity(const Eigen::Vector3d& r, double mu) {
    const double rn = r.norm();
    return -mu / (rn * rn * rn) * r;
}

namespace {
// Direction cosines from the (possibly slightly non-unit) state quaternion.
Eigen::Matrix3d dcm(const State13& x) { return quat::to_dcm(q_of(x).normalized()); }
}  // namespace

State13 flat_earth_derivative(const State13& x, const MassProperties& mp, const Loads& loads, double g) {
    const Eigen::Matrix3d C_NB = dcm(x);
    const Eigen::Vector3d v = v_of(x), w = w_of(x);
    State13 d;
    d.segment<3>(0) = C_NB * v;
    d.segment<3>(3) = loads.force_B / mp.mass_kg + C_NB.transpose() * Eigen::Vector3d(0.0, 0.0, g) - w.cross(v);
    d.segment<4>(6) = quat::derivative(q_of(x), w);
    d.segment<3>(10) = angular_acceleration(mp, w, loads.moment_B);
    return d;
}

State13 eci_derivative(const State13& x, const MassProperties& mp, const Loads& loads, double mu) {
    const Eigen::Vector3d w = w_of(x);
    State13 d;
    d.segment<3>(0) = v_of(x);
    d.segment<3>(3) = dcm(x) * loads.force_B / mp.mass_kg + spherical_gravity(r_of(x), mu);
    d.segment<4>(6) = quat::derivative(q_of(x), w);
    d.segment<3>(10) = angular_acceleration(mp, w, loads.moment_B);
    return d;
}

State13 ecef_derivative(const State13& x, const MassProperties& mp, const Loads& loads, double mu, double omega) {
    const Eigen::Matrix3d C_EB = dcm(x);
    const Eigen::Vector3d r = r_of(x), v = v_of(x), w = w_of(x);
    const Eigen::Vector3d W(0.0, 0.0, omega);
    State13 d;
    d.segment<3>(0) = v;
    d.segment<3>(3) = C_EB * loads.force_B / mp.mass_kg + spherical_gravity(r, mu) - 2.0 * W.cross(v) -
                      W.cross(W.cross(r));
    d.segment<4>(6) = quat::derivative(q_of(x), Eigen::Vector3d(w - C_EB.transpose() * W));
    d.segment<3>(10) = angular_acceleration(mp, w, loads.moment_B);
    return d;
}

double rotational_energy(const MassProperties& mp, const Eigen::Vector3d& w) { return 0.5 * w.dot(mp.inertia_B * w); }

Eigen::Vector3d angular_momentum_B(const MassProperties& mp, const Eigen::Vector3d& w) { return mp.inertia_B * w; }

}  // namespace yf23::flight
