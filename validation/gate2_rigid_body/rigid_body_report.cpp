// Gate 2 outputs.
//   gate2_rigid_body_report [repo_root]                 convergence study -> results/convergence.json
//   gate2_rigid_body_report torque_free I1 I2 I3 w1 w2 w3 T n out.json
//       torque-free body rates and attitude q_NB at n+1 equally spaced times in [0, T] (DP5(4), rtol 1e-13).
#include "../common/run_meta.hpp"

#include <yf23_physics/core/elliptic.hpp>
#include <yf23_physics/core/quaternion.hpp>
#include <yf23_physics/flight/ode.hpp>
#include <yf23_physics/flight/rigid_body.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <string>

namespace fs = std::filesystem;
namespace fl = yf23::flight;
namespace num = yf23::num;
namespace qt = yf23::quat;
using Eigen::Vector3d;
using fl::State13;

namespace {
State13 spinning(const Vector3d& w0) { return fl::pack(Vector3d::Zero(), Vector3d::Zero(), qt::identity(), w0); }

int torque_free(int argc, char** argv) {
    if (argc != 11) {
        std::fprintf(stderr, "usage: torque_free I1 I2 I3 w1 w2 w3 T n out.json\n");
        return 2;
    }
    const Vector3d I(std::atof(argv[2]), std::atof(argv[3]), std::atof(argv[4]));
    const Vector3d w0(std::atof(argv[5]), std::atof(argv[6]), std::atof(argv[7]));
    const double T = std::atof(argv[8]);
    const int n = std::atoi(argv[9]);
    const auto mp = fl::MassProperties::make(1.0, I.asDiagonal());
    auto f = [&](double, const State13& s) { return fl::flat_earth_derivative(s, mp, {}, 0.0); };
    const num::Dp54Options opt{.rtol = 1e-13, .atol = 1e-13};
    nlohmann::json out;
    out["meta"] = yf23::validation::run_meta("yf23_physics flight::flat_earth_derivative, DP5(4) rtol = atol = 1e-13");
    State13 x = spinning(w0);
    out["t"].push_back(0.0);
    out["w"].push_back({w0(0), w0(1), w0(2)});
    out["q"].push_back({1.0, 0.0, 0.0, 0.0});
    for (int k = 1; k <= n; ++k) {
        x = num::dp54_integrate(f, T * (k - 1) / n, x, T * k / n, opt);
        out["t"].push_back(T * k / n);
        out["w"].push_back({fl::w_of(x)(0), fl::w_of(x)(1), fl::w_of(x)(2)});
        const qt::Quat q = fl::q_of(x).normalized();
        out["q"].push_back({q(0), q(1), q(2), q(3)});
    }
    std::ofstream(argv[10]) << out.dump() << '\n';
    return 0;
}

// Landau & Lifshitz sec. 37 for the case-1 body I = (1, 2, 3), w0 = (1, 0, 1): w = (cn t, sn t, dn t | 1/3).
Vector3d exact_case1(double t) {
    const auto j = yf23::special::jacobi_sncndn(t, 1.0 / 3.0);
    return {j.cn, j.sn, j.dn};
}
}  // namespace

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "torque_free") return torque_free(argc, argv);
    const fs::path root = argc > 1 ? fs::path(argv[1]) : fs::current_path();
    nlohmann::json out;
    out["meta"] = yf23::validation::run_meta("Gate 2 convergence study: torque-free body I = (1, 2, 3), w0 = (1, 0, 1)");
    out["meta"]["reference"] = "Landau & Lifshitz sec. 37 Jacobi solution (core/elliptic), audited in scripts/audit/02";

    const auto mp = fl::MassProperties::make(1.0, Vector3d(1, 2, 3).asDiagonal());
    auto f = [&](double, const State13& s) { return fl::flat_earth_derivative(s, mp, {}, 0.0); };
    const double T = 10.0;
    for (const char* method : {"RK4", "DP5"}) {
        for (int n = 25; n <= 6400; n *= 2) {
            State13 x = spinning({1, 0, 1});
            const double h = T / n;
            double worst = 0.0;
            for (int i = 0; i < n; ++i) {
                x = std::string(method) == "RK4" ? num::rk4_step(f, i * h, x, h) : num::dp5_step(f, i * h, x, h);
                worst = std::max(worst, (fl::w_of(x) - exact_case1((i + 1) * h)).cwiseAbs().maxCoeff());
            }
            const double dE = std::abs(fl::rotational_energy(mp, fl::w_of(x)) - 2.0);  // E0 = (1 + 3)/2
            out["fixed_step"][method].push_back({{"h", h}, {"max_error_w", worst}, {"energy_error", dE}});
        }
    }
    for (double tol = 1e-4; tol >= 1e-13; tol /= 10) {
        num::Dp54Stats st;
        const State13 x = num::dp54_integrate(f, 0.0, spinning({1, 0, 1}), T, {.rtol = tol, .atol = tol}, &st);
        out["adaptive_dp54"].push_back({{"tol", tol},
                                        {"error_w_at_T", (fl::w_of(x) - exact_case1(T)).cwiseAbs().maxCoeff()},
                                        {"accepted", st.accepted},
                                        {"rejected", st.rejected},
                                        {"evaluations", st.evaluations}});
    }
    // Circular orbit closure vs tolerance (ECI, spherical gravity, r = 7000 km).
    const double mu = fl::wgs84::mu_m3_s2, r0 = 7.0e6, v0 = std::sqrt(mu / r0);
    const double P = 2.0 * std::numbers::pi * std::sqrt(r0 * r0 * r0 / mu);
    auto g = [&](double, const State13& s) { return fl::eci_derivative(s, mp, {}, mu); };
    for (double tol = 1e-6; tol >= 1e-13; tol /= 10) {
        num::Dp54Stats st;
        const State13 x = num::dp54_integrate(
            g, 0.0, fl::pack(Vector3d(r0, 0, 0), Vector3d(0, v0, 0), qt::identity(), Vector3d::Zero()), P,
            {.rtol = tol, .atol = tol}, &st);
        out["orbit_closure"].push_back({{"tol", tol},
                                        {"closure_error_rel", (fl::r_of(x) - Vector3d(r0, 0, 0)).norm() / r0},
                                        {"accepted", st.accepted}});
    }
    out["orbit_period_s"] = P;
    const fs::path res = root / "validation/gate2_rigid_body/results";
    fs::create_directories(res);
    std::ofstream(res / "convergence.json") << out.dump(1) << '\n';
    std::printf("wrote %s\n", (res / "convergence.json").string().c_str());
    return 0;
}
