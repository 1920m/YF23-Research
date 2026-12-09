#pragma once
// U.S. Standard Atmosphere 1976, -5 km to 86 km geometric (Gate 1). NOAA-S/T 76-1562.
// Derivation and 30-digit reference values: scripts/audit/01_atmosphere.py.
// Limit (REGISTER R-023): above 80 km the standard's kinetic temperature T = T_M (M/M0) with
// M/M0 < 1 (down to ~0.99958 at 86 km); here T = T_M everywhere. P, rho and a use T_M and are exact.

namespace yf23::atmo {

struct AtmosphereState {
    double geometric_altitude_m;      // Z
    double geopotential_altitude_m;   // H = r0 Z / (r0 + Z)
    double temperature_K;             // kinetic T (= T_M, see R-023 above 80 km)
    double molecular_temperature_K;   // T_M
    double pressure_Pa;
    double density_kg_m3;
    double speed_of_sound_m_s;        // sqrt(gamma R* T_M / M0)
    double dynamic_viscosity_Pa_s;    // Sutherland: beta T^1.5 / (T + S)
    double kinematic_viscosity_m2_s;  // mu / rho
    double gravity_m_s2;              // g0 (r0 / (r0 + Z))^2
};

namespace ussa1976 {
// Adopted constants of the 1976 standard (R* is the 1976 value, not today's CODATA one).
inline constexpr double g0 = 9.80665;          // m/s^2
inline constexpr double R_star = 8314.32;      // J/(kmol K)
inline constexpr double M0 = 28.9644;          // kg/kmol
inline constexpr double r0 = 6356766.0;        // m, effective Earth radius for geopotential
inline constexpr double gamma = 1.4;
inline constexpr double beta = 1.458e-6;       // kg/(m s K^0.5), Sutherland
inline constexpr double S = 110.4;             // K, Sutherland
inline constexpr double P0 = 101325.0;         // Pa
inline constexpr double T0 = 288.15;           // K
inline constexpr double Z_min_m = -5000.0;
inline constexpr double Z_max_m = 86000.0;

double geopotential_from_geometric(double Z_m);
double geometric_from_geopotential(double H_m);

// Throw std::out_of_range outside [-5 km, 86 km] geometric (or the geopotential equivalent),
// std::invalid_argument for NaN.
AtmosphereState at_geometric(double Z_m);
AtmosphereState at_geopotential(double H_m);

// Off-standard day at a given pressure altitude: P as in the standard at H_p, T = T_std(H_p) + dT,
// rho from the gas law. The usual "ISA + dT" convention for performance work (Gate 13 scenarios).
AtmosphereState at_pressure_altitude_with_offset(double H_p_m, double dT_K);
}  // namespace ussa1976

}  // namespace yf23::atmo
