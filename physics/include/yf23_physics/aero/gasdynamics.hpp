#pragma once
// Gate 5: one-dimensional and two-dimensional gas dynamics of a calorically perfect gas (ratio of specific heats g,
// 1.4 for air). Formulas audited in scripts/audit/05_compressible.py; standard texts: Anderson, Modern Compressible
// Flow, ch. 3-4; Liepmann & Roshko, Elements of Gasdynamics, ch. 2-4.
// All angles in radians. Functions throw std::invalid_argument outside their domain (for example M < 1 for a shock,
// or a wedge angle above the detachment angle, where no attached oblique shock exists).

namespace yf23::aero::gas {

inline constexpr double kGammaAir = 1.4;

// Isentropic flow: stagnation-to-static ratios and the area ratio A/A* (A* = sonic throat area).
double T0_over_T(double M, double g = kGammaAir);    // 1 + (g-1)/2 M^2
double p0_over_p(double M, double g = kGammaAir);    // (T0/T)^(g/(g-1))
double rho0_over_rho(double M, double g = kGammaAir);  // (T0/T)^(1/(g-1))
double area_ratio(double M, double g = kGammaAir);   // (1/M) (2/(g+1) T0/T)^((g+1)/(2(g-1))), minimum 1 at M = 1
double mach_from_area_ratio(double A_over_Astar, bool supersonic, double g = kGammaAir);
double mach_angle(double M);                         // asin(1/M), M >= 1

// Normal shock (Rankine-Hugoniot) for upstream Mach M1 >= 1.
struct ShockJump {
    double M2, p2_p1, rho2_rho1, T2_T1, p02_p01;
};
ShockJump normal_shock(double M1, double g = kGammaAir);

// Oblique shock: flow deflection theta for wave angle beta: tan(theta) = 2 cot(beta)(M^2 sin^2 beta - 1)/(M^2(g +
// cos 2 beta) + 2). beta_max (closed form) gives the largest deflection theta_max; above it the shock detaches.
double oblique_theta(double M1, double beta, double g = kGammaAir);
double oblique_beta_max(double M1, double g = kGammaAir);
double oblique_theta_max(double M1, double g = kGammaAir);
// Wave angle for a deflection 0 <= theta <= theta_max: the closed-form root of the cubic in tan(beta) (Thompson
// 1950), weak or strong branch.
double oblique_beta(double M1, double theta, bool strong = false, double g = kGammaAir);
struct ObliqueShock {
    double beta;
    ShockJump jump;  // M2 is the full downstream Mach number (normal part / sin(beta - theta))
};
ObliqueShock oblique_shock(double M1, double theta, bool strong = false, double g = kGammaAir);

// Prandtl-Meyer function nu(M) (nu(1) = 0) and its inverse on [0, nu_max).
double prandtl_meyer(double M, double g = kGammaAir);
double prandtl_meyer_max(double g = kGammaAir);  // (pi/2)(sqrt((g+1)/(g-1)) - 1)
double mach_from_prandtl_meyer(double nu, double g = kGammaAir);

// Pressure coefficient from a static pressure ratio p/p_inf at free-stream Mach M_inf: (p/p_inf - 1)/(g/2 M_inf^2).
double cp_from_pressure_ratio(double p_over_pinf, double M_inf, double g = kGammaAir);
// Critical pressure coefficient: the Cp at which the local flow reaches M = 1 (isentropic from the free stream).
double cp_critical(double M_inf, double g = kGammaAir);

}  // namespace yf23::aero::gas
