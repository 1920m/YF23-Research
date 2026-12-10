// Gate 1: U.S. Standard Atmosphere 1976. Reference values: scripts/audit/01_atmosphere.py (SymPy, 30 digits).
#include <yf23_physics/atmo/ussa1976.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
namespace us = yf23::atmo::ussa1976;

namespace {
// Pressure goes through up to 7 layers of pow/exp. Each layer amplifies relative rounding by at most its
// exponent |g0 M0/(R* L)| <= 34.2 (L = 1 K/km) plus a few ulp: <= 7 * 34.2 * 4 * 1.1e-16 ~ 1.1e-13.
// 1e-12 keeps a ~10x margin. T, a, mu involve no pow chain: 1e-14.
constexpr double kRelP = 1e-12;
constexpr double kRelT = 1e-14;

struct Ref { double Z, T, P, rho, a, mu; };
// From the SymPy audit (rounded to 21 significant digits).
constexpr Ref kRefs[] = {
    {-5000, 320.675583436165627008, 177761.500481459384921, 1.93112157026122771688, 358.986456427217614082, 1.94224020388048564790e-5},
    {0, 288.15, 101325.0, 1.22499915588771213383, 340.294107786935328727, 1.78938027807758291215e-5},
    {5000, 255.675543221803505505, 54048.2861457614007861, 0.736428420779974014956, 320.545519670403540455, 1.62824813536220703599e-5},
    {11000, 216.773512704455534327, 22699.9607392333526309, 0.364801564186560121636, 295.153695325581700628, 1.42229181224441240441e-5},
    {20000, 216.65, 5529.31189229915628695, 0.0889099150888865213867, 295.069597353904263287, 1.42161307964133579276e-5},
    {32000, 228.489718656153629668, 889.064417201742417532, 0.0135551512223804552529, 303.024992269591134508, 1.48593264874517974943e-5},
    {47000, 269.684130853625819557, 115.851113765293485046, 0.00149652033495598783972, 329.209844235293511967, 1.69887284367189872300e-5},
    {51000, 270.65, 70.4580090283888869700, 0.000906901533867305301009, 329.798847070988522968, 1.70367835254270374974e-5},
    {71000, 216.845910678764597218, 4.47956324619816779585, 7.19651503550256377560e-5, 295.202978896988555422, 1.42268957965171847786e-5},
    {80000, 198.638576250868836928, 1.05247354505453968003, 1.84580320368580876321e-5, 282.538030990190420743, 1.32080961038937206980e-5},
    {86000, 186.945908310188512201, 0.373380461831057876570, 6.95782378133247723805e-6, 274.096253534950537429, 1.25334174106518994456e-5},
};
}  // namespace

TEST_CASE("[E] model values match the 30-digit SymPy evaluation", "[atmo]") {
    for (const auto& r : kRefs) {
        INFO("Z = " << r.Z << " m");
        const auto s = us::at_geometric(r.Z);
        CHECK_THAT(s.molecular_temperature_K, WithinRel(r.T, kRelT));
        CHECK_THAT(s.pressure_Pa, WithinRel(r.P, kRelP));
        CHECK_THAT(s.density_kg_m3, WithinRel(r.rho, kRelP));
        CHECK_THAT(s.speed_of_sound_m_s, WithinRel(r.a, kRelT));
        CHECK_THAT(s.dynamic_viscosity_Pa_s, WithinRel(r.mu, kRelT));
    }
}

TEST_CASE("[R] layer base pressures and sea-level values match the published 1976 table", "[atmo]") {
    // Published values as reproduced on Wikipedia "U.S. Standard Atmosphere" (oldid 1390431815), 6 significant
    // digits; tolerance = half a unit in the last printed digit. Primary-document rows: the next test case.
    const struct { double H, P, half_ulp; } pub[] = {
        {11000, 22632.1, 0.05}, {20000, 5474.89, 0.005}, {32000, 868.019, 0.0005},
        {47000, 110.906, 0.0005}, {51000, 66.9389, 0.00005}, {71000, 3.95642, 0.000005},
    };
    for (const auto& p : pub) {
        INFO("H_b = " << p.H << " m'");
        CHECK_THAT(us::at_geopotential(p.H).pressure_Pa, WithinAbs(p.P, p.half_ulp));
    }
    const auto s0 = us::at_geometric(0.0);
    CHECK_THAT(s0.density_kg_m3, WithinAbs(1.2250, 0.00005));
    CHECK_THAT(s0.temperature_K, WithinAbs(288.15, 1e-12));
    CHECK_THAT(s0.pressure_Pa, WithinAbs(101325.0, 1e-9));
}

TEST_CASE("[R] rows of the primary 1976 document, Table I, in every layer", "[atmo]") {
    // NOAA-S/T 76-1562 Table I (NTRS 19770009539, PDF pp. 65-82), transcribed as printed (all 97 rows:
    // data/reference/gate1_atmosphere/ussa1976/table1_rows.json, checked by validation gate1_table_check).
    // Tolerance 1.5 units in the last printed digit: the table rounds T and rho but truncates P (deviations in
    // [0, 1) ulp), and its 1976 numerics differ from exact by up to 1.2 ulp (rho at 85.5 km); see table_check.cpp.
    const struct { bool geopotential; double alt, T, T_ulp, P_mb, P_ulp, rho, rho_ulp; } rows[] = {
        {true, -5000, 320.650, 1e-3, 1.7768e3, 1e-1, 1.9305, 1e-4},
        {true, 3000, 268.650, 1e-3, 7.0108e2, 1e-2, 9.0912e-1, 1e-5},
        {true, 11000, 216.650, 1e-3, 2.2632e2, 1e-2, 3.6392e-1, 1e-5},
        {true, 19000, 216.650, 1e-3, 6.4100e1, 1e-3, 1.0307e-1, 1e-5},
        {true, 27000, 223.650, 1e-3, 1.8474e1, 1e-3, 2.8777e-2, 1e-6},
        {true, 38200, 246.010, 1e-3, 3.5543, 1e-4, 5.0332e-3, 1e-7},
        {true, 50000, 270.650, 1e-3, 7.5944e-1, 1e-5, 9.7752e-4, 1e-8},
        {true, 61000, 242.650, 1e-3, 1.7660e-1, 1e-5, 2.5355e-4, 1e-8},
        {true, 78000, 200.650, 1e-3, 1.2501e-2, 1e-6, 2.1705e-5, 1e-9},
        {false, -900, 294.001, 1e-3, 1.1261e3, 1e-1, 1.3344, 1e-4},
        {false, 7000, 242.700, 1e-3, 4.1105e2, 1e-2, 5.9002e-1, 1e-5},
        {false, 85500, 187.920, 1e-3, 4.0802e-3, 1e-7, 7.5641e-6, 1e-10},
    };
    for (const auto& r : rows) {
        INFO((r.geopotential ? "H = " : "Z = ") << r.alt << " m");
        const auto s = r.geopotential ? us::at_geopotential(r.alt) : us::at_geometric(r.alt);
        CHECK_THAT(s.molecular_temperature_K, WithinAbs(r.T, 1.5 * r.T_ulp));
        CHECK_THAT(s.pressure_Pa / 100.0, WithinAbs(r.P_mb, 1.5 * r.P_ulp));
        CHECK_THAT(s.density_kg_m3, WithinAbs(r.rho, 1.5 * r.rho_ulp));
    }
}

TEST_CASE("[P] hydrostatic balance dP/dH = -rho g0", "[atmo]") {
    // Central difference with h = 1 m'. Truncation ~ (h^2/6) (g0 M0/(R* T))^2 ~ 4e-9 relative; rounding
    // ~ eps / (h * 1.6e-4 /m) ~ 7e-13. Tolerance 1e-7 relative (25x margin). Points avoid layer bases
    // (P'' jumps there).
    for (double H = 700.0; H < 84000.0; H += 1500.0) {  // 700 + 1500 n never hits a base
        INFO("H = " << H);
        const double h = 1.0;
        const double dPdH = (us::at_geopotential(H + h).pressure_Pa - us::at_geopotential(H - h).pressure_Pa) / (2 * h);
        const auto s = us::at_geopotential(H);
        CHECK_THAT(dPdH, WithinRel(-s.density_kg_m3 * us::g0, 1e-7));
    }
}

TEST_CASE("[P] temperature and pressure are continuous at every layer base", "[atmo]") {
    // 1 mm either side: the change is |dP/dH| * 2 mm ~ 3e-7 relative at most; T changes <= 6.5e-6 K.
    for (double Hb : {11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0}) {
        INFO("H_b = " << Hb);
        const auto lo = us::at_geopotential(Hb - 1e-3), hi = us::at_geopotential(Hb + 1e-3);
        CHECK_THAT(hi.pressure_Pa, WithinRel(lo.pressure_Pa, 1e-6));
        CHECK_THAT(hi.temperature_K, WithinAbs(lo.temperature_K, 1e-5));
    }
}

TEST_CASE("[P] gas law, geopotential round trip and gravity", "[atmo]") {
    for (double Z = -5000.0; Z <= 86000.0; Z += 7000.0) {
        INFO("Z = " << Z);
        const auto s = us::at_geometric(Z);
        CHECK_THAT(s.pressure_Pa, WithinRel(s.density_kg_m3 * us::R_star * s.molecular_temperature_K / us::M0, 1e-15));
        CHECK_THAT(us::geometric_from_geopotential(us::geopotential_from_geometric(Z)), WithinAbs(Z, 1e-9));
        // g = g0 dH/dZ (central difference, h = 1 m: truncation ~ h^2 * 3/r0^2 ~ 1e-13).
        const double dHdZ = (us::geopotential_from_geometric(Z + 1) - us::geopotential_from_geometric(Z - 1)) / 2;
        CHECK_THAT(s.gravity_m_s2, WithinRel(us::g0 * dHdZ, 1e-9));
    }
}

TEST_CASE("[P] off-standard day: dT = 0 is the standard, density scales with 1/T", "[atmo]") {
    const auto s = us::at_geopotential(6000.0);
    const auto same = us::at_pressure_altitude_with_offset(6000.0, 0.0);
    CHECK(same.density_kg_m3 == s.density_kg_m3);
    const auto hot = us::at_pressure_altitude_with_offset(6000.0, 15.0);
    CHECK(hot.pressure_Pa == s.pressure_Pa);
    CHECK_THAT(hot.density_kg_m3 / s.density_kg_m3, WithinRel(s.temperature_K / (s.temperature_K + 15.0), 1e-15));
}

TEST_CASE("[I] invalid altitudes fail loudly", "[atmo]") {
    CHECK_THROWS_AS(us::at_geometric(-5001.0), std::out_of_range);
    CHECK_THROWS_AS(us::at_geometric(86001.0), std::out_of_range);
    CHECK_THROWS_AS(us::at_geometric(std::numeric_limits<double>::quiet_NaN()), std::invalid_argument);
    CHECK_THROWS_AS(us::at_pressure_altitude_with_offset(1000.0, -400.0), std::invalid_argument);
}
