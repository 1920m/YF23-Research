// Gate 5 (part 2): linearised supersonic lifting surface.
//   gate5_supersonic_wing_report [repo_root] -> validation/gate5_compressible/results/supersonic_wing.json
// 1. Verification against exact linear theory (audited): rectangle A = 3 at M 1.6, deltas with supersonic and
//    subsonic leading edges; ladders of spanwise box counts, Richardson extrapolation, error vs exact.
// 2. YF-23 trapezoid (wing alone, flat): CL_alpha and neutral point for M = 1.2 ... 2.5 with Richardson on
//    ny = 64, 128, 256; the box loading at M 1.2 (subsonic leading edge) and 1.6 (supersonic) for figures.
// Build with the core-rel preset.
#include "../common/run_meta.hpp"
#include "../gate3_vlm/planforms.hpp"

#include <yf23_physics/aero/supersonic_wing.hpp>
#include <yf23_physics/data/specs.hpp>
#include <yf23_physics/geometry/yf23_wing.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <numbers>

namespace fs = std::filesystem;
namespace ae = yf23::aero;
using Eigen::Vector3d;
using std::numbers::pi;
using yf23::validation::gate3::Extrapolated;
using yf23::validation::gate3::richardson;

namespace {
double ellipE(double m) {  // complete elliptic integral of the second kind, parameter m = k^2 < 1 (AGM)
    double a = 1.0, b = std::sqrt(1.0 - m), sum = 1.0 - 0.5 * m, pow2 = 0.5;
    for (int n = 0; n < 40 && std::abs(a - b) > 1e-17; ++n) {
        const double c = 0.5 * (a - b), an = 0.5 * (a + b), bn = std::sqrt(a * b);
        pow2 *= 2.0;
        sum -= pow2 * c * c;
        a = an;
        b = bn;
    }
    return 0.5 * pi * sum / a;
}
// Richardson on a ratio-2 ladder when it is in the asymptotic range (monotone, 0.5 <= p <= 3); otherwise the
// finest value with U = 3 max|increment| (Roache's factor of safety 3 for an unconfirmed order), flagged.
// The scheme is formally first order (staircase edges): an observed p > 1 comes from partial cancellation of the
// staircase errors, so U is never taken below the last increment |f3 - f2| (the first-order error estimate).
struct Est {
    double order, value, U;
    bool asymptotic;
};
Est estimate(double f1, double f2, double f3) {
    const double d1 = f2 - f1, d2 = f3 - f2;
    if (d1 * d2 > 0.0) {
        const Extrapolated r = richardson(f1, f2, f3);
        if (r.order >= 0.5 && r.order <= 3.0) return {r.order, r.value, std::max(r.U, std::abs(d2)), true};
    }
    return {d1 * d2 > 0.0 ? std::log2(d1 / d2) : std::nan(""), f3, 3.0 * std::max(std::abs(d1), std::abs(d2)), false};
}
nlohmann::json ex(const Est& x) {
    return {{"order", std::isnan(x.order) ? nlohmann::json() : nlohmann::json(x.order)}, {"value", x.value}, {"U", x.U},
            {"asymptotic", x.asymptotic}};
}
nlohmann::json ex(const Extrapolated& x) { return {{"order", x.order}, {"value", x.value}, {"U", x.U}}; }
nlohmann::json loads(const ae::SupersonicLiftResult& r) {
    nlohmann::json j{{"nx", r.nx}, {"ny", r.ny}, {"x0", r.x0}, {"dx", r.dx}, {"dy", r.dy}};
    for (int i = 0; i < r.nx; ++i) {
        std::vector<double> row(static_cast<size_t>(r.ny));
        for (int k = 0; k < r.ny; ++k) {  // 6 significant digits: these maps are for figures only
            char buf[32];
            std::snprintf(buf, sizeof buf, "%.6g", r.dcp(i, k));
            row[static_cast<size_t>(k)] = std::strtod(buf, nullptr);
        }
        j["dcp_per_rad"].push_back(row);
    }
    return j;
}
}  // namespace

int main(int argc, char** argv) {
    const fs::path root = argc > 1 ? fs::path(argv[1]) : fs::current_path();
    nlohmann::json out;
    out["meta"] = yf23::validation::run_meta("yf23_physics aero::supersonic_lift (constant-pressure boxes, row marching, "
                                             "dx/(B dy) <= 0.5)");

    // ---------------------------------------------------------------- 1. exact linear-theory cases
    struct Case {
        std::string name;
        ae::SupersonicPlanform p;
        double S, exact;
    };
    const double M = 1.6, B = std::sqrt(M * M - 1);
    std::vector<Case> cases;
    cases.push_back({"rectangle_A3", {[](double) { return 0.0; }, [](double) { return 1.0; }, 1.5}, 3.0,
                     4 / B * (1 - 1 / (2 * B * 3.0))});
    for (double te : {1.0, 0.4, 0.95 / B}) {  // m = B tan(eps) = 1.25, 0.50 and 0.95 (nearly sonic edge)
        const double m = B * te;
        cases.push_back({m > 1 ? "delta_supersonic_le" : m < 0.9 ? "delta_subsonic_le" : "delta_nearly_sonic_le",
                         {[te](double y) { return std::abs(y) / te; }, [](double) { return 1.0; }, te}, te,
                         m < 1 ? 2 * pi * te / ellipE(1 - m * m) : 4 / B});
    }
    // Reverse-flow theorem (a flat wing has the same lift slope in forward and reversed flow): a delta flown base
    // first has an unswept supersonic leading edge and swept trailing edges, subsonic when m < 1, with the same CL_alpha.
    for (double te : {1.0, 0.4}) {
        const double m = B * te;
        cases.push_back({m < 1 ? "reversed_delta_subsonic_te" : "reversed_delta_supersonic_te",
                         {[](double) { return 0.0; }, [te](double y) { return 1.0 - std::abs(y) / te; }, te}, te,
                         m < 1 ? 2 * pi * te / ellipE(1 - m * m) : 4 / B});
    }
    for (const auto& c : cases) {
        double f[4];
        for (int k = 0; k < 4; ++k) {
            const int ny = 32 << k;
            f[k] = ae::supersonic_lift(c.p, M, {c.S, 1.0, 2 * c.p.half_span, Vector3d::Zero()}, {ny}).CL_alpha;
            out["verification"][c.name]["ladder"].push_back({{"ny", ny}, {"CL_alpha", f[k]}, {"error", f[k] - c.exact}});
        }
        const Extrapolated r = richardson(f[1], f[2], f[3]);
        out["verification"][c.name]["exact"] = c.exact;
        out["verification"][c.name]["extrapolated"] = ex(r);
        out["verification"][c.name]["M"] = M;
        std::printf("%-20s exact %.6f  finest %.6f  extrapolated %.6f (p %.2f, U %.1e, |ext - exact| %.1e)\n", c.name.c_str(),
                    c.exact, f[3], r.value, r.order, r.U, std::abs(r.value - c.exact));
    }

    // ---------------------------------------------------------------- 1b. local loads on deltas
    // Exact linear-theory loads (per radian): subsonic LE, dCp = 4 tan(eps)/(E(k) sqrt(1 - t^2)), t = eta/(xi tan eps);
    // supersonic LE, between the edge and the apex Mach cone (2D swept-wing region), dCp = 4 tan(eps)/sqrt(m^2 - 1).
    // Raw box values and chordwise moving averages over +-0.05 of the root chord, relative errors over interior boxes.
    // Finding: behind a subsonic edge the raw box loads carry an O(1) chordwise oscillation that does not shrink
    // under refinement (the inverse-square-root edge load is resolved only to O(1) by the first box of each
    // staircase column); integrated loads and chordwise averages converge. Smaller boxes or box-averaged
    // boundary conditions do not remove it (prototype). A pointwise load needs a different edge treatment.
    for (double te : {0.4, 1.0}) {
        const double m = B * te, E = m < 1 ? ellipE(1 - m * m) : 0.0;
        const std::string name = m < 1 ? "local_load_subsonic_le" : "local_load_supersonic_le";
        std::printf("%s (M %.1f, tan eps %.1f, m %.2f): relative error of dCp, raw boxes | moving average +-0.05 c\n",
                    name.c_str(), M, te, m);
        for (int ny : {64, 128, 256}) {
            const auto r = ae::supersonic_lift({[te](double y) { return std::abs(y) / te; }, [](double) { return 1.0; }, te},
                                               M, {te, 1.0, 2 * te, Vector3d::Zero()}, {ny});
            const int k = std::max(1, static_cast<int>(std::lround(0.05 / r.dx)));
            double rms_raw = 0, rms_avg = 0, max_raw = 0, max_avg = 0;
            int count = 0;
            for (int j = 0; j < r.ny; ++j) {
                const double eta = -te + (j + 0.5) * r.dy;
                for (int i = k; i + k < r.nx; ++i) {
                    const double xi = r.x0 + (i + 0.5) * r.dx, t = std::abs(eta) / (xi * te);
                    bool use;
                    if (m < 1) use = xi >= 0.3 && xi <= 0.9 && t <= 0.8;
                    else use = xi >= 0.3 && xi <= 0.9 && std::abs(eta) > 1.02 * xi / B && t < 0.98;  // band 0.80-1.0 xi
                    if (!use) continue;
                    double sum = 0, sum_ex = 0;
                    bool whole = true;
                    for (int q = i - k; q <= i + k; ++q) {
                        const double xq = r.x0 + (q + 0.5) * r.dx, tq = std::abs(eta) / (xq * te);
                        if (r.dcp(q, j) == 0.0 || (m > 1 && std::abs(eta) <= xq / B)) whole = false;
                        sum += r.dcp(q, j);
                        sum_ex += m < 1 ? 4 * te / (E * std::sqrt(1 - tq * tq)) : 4 * te / std::sqrt(m * m - 1);
                    }
                    if (!whole) continue;
                    const double ex = m < 1 ? 4 * te / (E * std::sqrt(1 - t * t)) : 4 * te / std::sqrt(m * m - 1);
                    const double er = r.dcp(i, j) / ex - 1, ea = sum / sum_ex - 1;
                    rms_raw += er * er;
                    rms_avg += ea * ea;
                    max_raw = std::max(max_raw, std::abs(er));
                    max_avg = std::max(max_avg, std::abs(ea));
                    ++count;
                }
            }
            rms_raw = std::sqrt(rms_raw / count);
            rms_avg = std::sqrt(rms_avg / count);
            out["verification"][name].push_back({{"ny", ny}, {"boxes", count}, {"rms_raw", rms_raw}, {"max_raw", max_raw},
                                                 {"rms_avg", rms_avg}, {"max_avg", max_avg}, {"half_window_rows", k}});
            std::printf("  ny %4d (%6d boxes): raw rms %.2e max %.2e | averaged rms %.2e max %.2e\n", ny, count, rms_raw,
                        max_raw, rms_avg, max_avg);
        }
    }

    // ---------------------------------------------------------------- 2. YF-23 trapezoid
    const auto specs = yf23::data::Specs::from_file((root / "data/yf23/yf23_specs.json").string());
    const yf23::geometry::TrapezoidalWing w(yf23::geometry::yf23_wing_input(specs).input);
    const ae::Reference ref{w.area(), w.mac(), w.span(), Vector3d(w.mac_le_x() + 0.25 * w.mac(), 0, 0)};
    const ae::SupersonicPlanform pl = ae::supersonic_planform(w);
    const double tan_le = w.tan_sweep_at_fraction(0.0), tan_te = w.tan_sweep_at_fraction(1.0);
    auto& yf = out["yf23_trapezoid"];
    nlohmann::json load_maps;  // written compactly to a separate file
    yf["reference"] = {{"S_m2", w.area()}, {"mac_m", w.mac()}, {"b_m", w.span()}, {"x_ref_m", ref.moment_ref_G.x()},
                       {"le_sweep_deg", std::atan(tan_le) * 180 / pi}, {"te_sweep_deg", std::atan(tan_te) * 180 / pi},
                       {"le_sonic_mach", std::sqrt(1 + tan_le * tan_le)}};
    for (double Mm : {1.2, 1.25, 1.3, 1.35, 1.4, 1.5, 1.6, 1.8, 2.0, 2.5}) {
        const double Bm = std::sqrt(Mm * Mm - 1);
        double CLa[3], xnp[3], peak[3];
        nlohmann::json ladder;
        for (int k = 0; k < 3; ++k) {
            const int ny = 64 << k;
            const auto t0 = std::chrono::steady_clock::now();
            const auto r = ae::supersonic_lift(pl, Mm, ref, {ny});
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            CLa[k] = r.CL_alpha;
            xnp[k] = r.x_np_m;
            peak[k] = r.max_abs_dcp;
            ladder.push_back({{"ny", ny}, {"nx", r.nx}, {"CL_alpha", r.CL_alpha}, {"x_np_m", r.x_np_m},
                              {"max_abs_dcp", r.max_abs_dcp}, {"seconds", sec}});
            if (k == 1 && (Mm == 1.2 || Mm == 1.6)) load_maps[Mm == 1.2 ? "M1.2" : "M1.6"] = loads(r);
        }
        const Est c = estimate(CLa[0], CLa[1], CLa[2]), x = estimate(xnp[0], xnp[1], xnp[2]);
        yf["mach"].push_back({{"M", Mm}, {"B", Bm}, {"le_normal_mach", Mm / std::sqrt(1 + tan_le * tan_le)},
                              {"m_le", Bm / tan_le}, {"ladder", ladder}, {"CL_alpha", ex(c)}, {"x_np_m", ex(x)},
                              {"ackeret_2d", 4 / Bm}});
        std::printf("M %.2f (m_LE %.2f): CLa %.4f +- %.4f (p %.2f%s)  x_np %.4f +- %.4f m (p %.2f%s)  peak growth %.2f, %.2f\n",
                    Mm, Bm / tan_le, c.value, c.U, c.order, c.asymptotic ? "" : ", non-asymptotic", x.value, x.U, x.order,
                    x.asymptotic ? "" : ", non-asymptotic", peak[1] / peak[0], peak[2] / peak[1]);
    }
    const fs::path res = root / "validation/gate5_compressible/results";
    fs::create_directories(res);
    std::ofstream(res / "supersonic_wing.json") << out.dump(1) << '\n';
    std::ofstream(res / "supersonic_wing_loads.json") << load_maps.dump() << '\n';
    std::printf("wrote %s and supersonic_wing_loads.json\n", (res / "supersonic_wing.json").string().c_str());
}
