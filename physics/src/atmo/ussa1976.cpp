#include <yf23_physics/atmo/ussa1976.hpp>

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace yf23::atmo::ussa1976 {
namespace {

constexpr std::array<double, 8> kHb{0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0, 84852.0};  // m'
constexpr std::array<double, 7> kLb{-0.0065, 0.0, 0.001, 0.0028, 0.0, -0.0028, -0.002};                  // K/m'
constexpr double kK = g0 * M0 / R_star;  // g0 M0 / R*  [K/m']

struct Bases {
    std::array<double, 8> T{}, P{};
};

// Base temperatures and pressures, integrated upward from sea level with the same layer formulas.
const Bases& bases() {
    static const Bases b = [] {
        Bases r;
        r.T[0] = T0;
        r.P[0] = P0;
        for (std::size_t i = 0; i < 7; ++i) {
            const double dH = kHb[i + 1] - kHb[i];
            r.T[i + 1] = r.T[i] + kLb[i] * dH;
            r.P[i + 1] = kLb[i] == 0.0 ? r.P[i] * std::exp(-kK * dH / r.T[i])
                                       : r.P[i] * std::pow(r.T[i] / r.T[i + 1], kK / kLb[i]);
        }
        return r;
    }();
    return b;
}

AtmosphereState state_at(double H, double Z) {
    const auto& b = bases();
    std::size_t i = 0;
    while (i < 6 && H >= kHb[i + 1]) ++i;
    const double TM = b.T[i] + kLb[i] * (H - kHb[i]);
    // Gradient layer: P = P_b (T_b/T_M)^(k/L);  isothermal layer: P = P_b exp(-k (H - H_b)/T_b).
    const double P = kLb[i] == 0.0 ? b.P[i] * std::exp(-kK * (H - kHb[i]) / b.T[i])
                                   : b.P[i] * std::pow(b.T[i] / TM, kK / kLb[i]);
    AtmosphereState s{};
    s.geometric_altitude_m = Z;
    s.geopotential_altitude_m = H;
    s.molecular_temperature_K = TM;
    s.temperature_K = TM;  // R-023
    s.pressure_Pa = P;
    s.density_kg_m3 = P * M0 / (R_star * TM);
    s.speed_of_sound_m_s = std::sqrt(gamma * R_star * TM / M0);
    s.dynamic_viscosity_Pa_s = beta * TM * std::sqrt(TM) / (TM + S);
    s.kinematic_viscosity_m2_s = s.dynamic_viscosity_Pa_s / s.density_kg_m3;
    const double q = r0 / (r0 + Z);
    s.gravity_m_s2 = g0 * q * q;
    return s;
}

void check_finite(double x, const char* what) {
    if (std::isnan(x)) throw std::invalid_argument(std::string("ussa1976: NaN ") + what);
}

}  // namespace

double geopotential_from_geometric(double Z_m) { return r0 * Z_m / (r0 + Z_m); }
double geometric_from_geopotential(double H_m) { return r0 * H_m / (r0 - H_m); }

AtmosphereState at_geometric(double Z_m) {
    check_finite(Z_m, "altitude");
    if (Z_m < Z_min_m || Z_m > Z_max_m) throw std::out_of_range("ussa1976: geometric altitude outside [-5 km, 86 km]");
    return state_at(geopotential_from_geometric(Z_m), Z_m);
}

AtmosphereState at_geopotential(double H_m) {
    check_finite(H_m, "altitude");
    const double Z = geometric_from_geopotential(H_m);
    if (Z < Z_min_m || Z > Z_max_m) throw std::out_of_range("ussa1976: altitude outside [-5 km, 86 km] geometric");
    return state_at(H_m, Z);
}

AtmosphereState at_pressure_altitude_with_offset(double H_p_m, double dT_K) {
    check_finite(dT_K, "temperature offset");
    AtmosphereState s = at_geopotential(H_p_m);
    const double T = s.molecular_temperature_K + dT_K;
    if (!(T > 0.0)) throw std::invalid_argument("ussa1976: offset makes the temperature non-positive");
    s.molecular_temperature_K = s.temperature_K = T;
    s.density_kg_m3 = s.pressure_Pa * M0 / (R_star * T);
    s.speed_of_sound_m_s = std::sqrt(gamma * R_star * T / M0);
    s.dynamic_viscosity_Pa_s = beta * T * std::sqrt(T) / (T + S);
    s.kinematic_viscosity_m2_s = s.dynamic_viscosity_Pa_s / s.density_kg_m3;
    return s;
}

}  // namespace yf23::atmo::ussa1976
