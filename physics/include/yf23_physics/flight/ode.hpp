#pragma once
// Gate 2: explicit Runge-Kutta integrators for y' = f(t, y), y an Eigen column vector.
//  RK4:   classical 4th order, fixed step.
//  DP5(4): Dormand & Prince (1980) embedded pair, adaptive. The 5th-order solution is propagated (local
//          extrapolation), the 4th-order one only estimates the error. Coefficients: Hairer, Norsett & Wanner,
//          Solving ODEs I (2nd ed.), Table II.5.2; step control and initial step: sec. II.4.
// Both conserve nothing exactly: invariants (energy, |L|, |q|) drift at the method's order (tests [P]).
#include <Eigen/Core>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace yf23::num {

template <class Vec, class F>
Vec rk4_step(F& f, double t, const Vec& y, double h) {
    const Vec k1 = f(t, y);
    const Vec k2 = f(t + 0.5 * h, Vec(y + (0.5 * h) * k1));
    const Vec k3 = f(t + 0.5 * h, Vec(y + (0.5 * h) * k2));
    const Vec k4 = f(t + h, Vec(y + h * k3));
    return y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}

struct NoProjection {
    template <class Vec>
    void operator()(Vec&) const {}
};

// n fixed RK4 steps from t0 to t1; project(y) after each step (e.g. quaternion renormalisation).
template <class Vec, class F, class Project = NoProjection>
Vec rk4_integrate(F&& f, double t0, Vec y, double t1, long n_steps, Project project = {}) {
    if (n_steps < 1 || !(t1 >= t0)) throw std::invalid_argument("rk4_integrate: need n_steps >= 1 and t1 >= t0");
    const double h = (t1 - t0) / static_cast<double>(n_steps);
    for (long i = 0; i < n_steps; ++i) {
        y = rk4_step(f, t0 + static_cast<double>(i) * h, y, h);
        project(y);
    }
    return y;
}

namespace dp54 {
inline constexpr double c2 = 1.0 / 5, c3 = 3.0 / 10, c4 = 4.0 / 5, c5 = 8.0 / 9;
inline constexpr double a21 = 1.0 / 5;
inline constexpr double a31 = 3.0 / 40, a32 = 9.0 / 40;
inline constexpr double a41 = 44.0 / 45, a42 = -56.0 / 15, a43 = 32.0 / 9;
inline constexpr double a51 = 19372.0 / 6561, a52 = -25360.0 / 2187, a53 = 64448.0 / 6561, a54 = -212.0 / 729;
inline constexpr double a61 = 9017.0 / 3168, a62 = -355.0 / 33, a63 = 46732.0 / 5247, a64 = 49.0 / 176,
                        a65 = -5103.0 / 18656;
// 5th-order weights (= row 7 of A: FSAL, the last stage is f at the new point)
inline constexpr double b1 = 35.0 / 384, b3 = 500.0 / 1113, b4 = 125.0 / 192, b5 = -2187.0 / 6784, b6 = 11.0 / 84;
// error weights e = b(5th) - b(4th)
inline constexpr double e1 = 71.0 / 57600, e3 = -71.0 / 16695, e4 = 71.0 / 1920, e5 = -17253.0 / 339200,
                        e6 = 22.0 / 525, e7 = -1.0 / 40;

template <class Vec>
struct Attempt {
    Vec y5, err, k7;
};

template <class Vec, class F>
Attempt<Vec> attempt(F& f, double t, const Vec& y, const Vec& k1, double h) {
    const Vec k2 = f(t + c2 * h, Vec(y + h * (a21 * k1)));
    const Vec k3 = f(t + c3 * h, Vec(y + h * (a31 * k1 + a32 * k2)));
    const Vec k4 = f(t + c4 * h, Vec(y + h * (a41 * k1 + a42 * k2 + a43 * k3)));
    const Vec k5 = f(t + c5 * h, Vec(y + h * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4)));
    const Vec k6 = f(t + h, Vec(y + h * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5)));
    Attempt<Vec> s;
    s.y5 = y + h * (b1 * k1 + b3 * k3 + b4 * k4 + b5 * k5 + b6 * k6);
    s.k7 = f(t + h, s.y5);
    s.err = h * (e1 * k1 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6 + e7 * s.k7);
    return s;
}

// RMS of err_i / (atol + rtol max(|y0_i|, |y1_i|)): <= 1 means the step is accepted.
template <class Vec>
double error_norm(const Vec& err, const Vec& y0, const Vec& y1, double rtol, double atol) {
    double s = 0.0;
    for (Eigen::Index i = 0; i < err.size(); ++i) {
        const double e = err(i) / (atol + rtol * std::max(std::abs(y0(i)), std::abs(y1(i))));
        s += e * e;
    }
    return std::sqrt(s / static_cast<double>(err.size()));
}
}  // namespace dp54

// One fixed DP5 step (the 5th-order solution): used for the [C] order test.
template <class Vec, class F>
Vec dp5_step(F& f, double t, const Vec& y, double h) {
    return dp54::attempt(f, t, y, Vec(f(t, y)), h).y5;
}

struct Dp54Options {
    double rtol = 1e-10;
    double atol = 1e-12;
    double h_initial = 0.0;  // 0: automatic (Hairer et al. II.4)
    long max_steps = 10'000'000;
};
struct Dp54Stats {
    long accepted = 0, rejected = 0, evaluations = 0;
};

// Adaptive DP5(4) from t0 to exactly t1. project(y) after each accepted step (then f is re-evaluated, FSAL lost).
template <class Vec, class F, class Project = NoProjection>
Vec dp54_integrate(F&& f, double t0, Vec y, double t1, const Dp54Options& opt = {}, Dp54Stats* stats = nullptr,
                   Project project = {}) {
    if (!(t1 >= t0) || !(opt.rtol > 0.0) || !(opt.atol > 0.0))
        throw std::invalid_argument("dp54_integrate: need t1 >= t0, rtol > 0, atol > 0");
    Dp54Stats st;
    if (t1 == t0) {
        if (stats) *stats = st;
        return y;
    }
    constexpr double kEps = std::numeric_limits<double>::epsilon();
    Vec k1 = f(t0, y);
    ++st.evaluations;

    double h = opt.h_initial;
    if (!(h > 0.0)) {  // initial step: Hairer, Norsett & Wanner II.4
        auto norm = [&](const Vec& v) {
            double s = 0.0;
            for (Eigen::Index i = 0; i < v.size(); ++i) {
                const double e = v(i) / (opt.atol + opt.rtol * std::abs(y(i)));
                s += e * e;
            }
            return std::sqrt(s / static_cast<double>(v.size()));
        };
        const double d0 = norm(y), d1 = norm(k1);
        double h0 = (d0 < 1e-5 || d1 < 1e-5) ? 1e-6 : 0.01 * d0 / d1;
        h0 = std::min(h0, t1 - t0);
        const Vec f1 = f(t0 + h0, Vec(y + h0 * k1));
        ++st.evaluations;
        const double d2 = norm(Vec(f1 - k1)) / h0;
        const double dm = std::max(d1, d2);
        const double h1 = dm <= 1e-15 ? std::max(1e-6, h0 * 1e-3) : std::pow(0.01 / dm, 0.2);
        h = std::min({100.0 * h0, h1, t1 - t0});
    }

    double t = t0;
    bool last_rejected = false;
    while (t < t1) {
        if (st.accepted + st.rejected >= opt.max_steps) throw std::runtime_error("dp54_integrate: max_steps reached");
        const bool final_step = t + h >= t1;
        if (final_step) h = t1 - t;
        auto s = dp54::attempt(f, t, y, k1, h);
        st.evaluations += 6;
        const double en = dp54::error_norm(s.err, y, s.y5, opt.rtol, opt.atol);
        if (en <= 1.0) {
            t = final_step ? t1 : t + h;
            y = s.y5;
            if constexpr (std::is_same_v<Project, NoProjection>) {
                k1 = s.k7;
            } else {
                project(y);
                k1 = f(t, y);
                ++st.evaluations;
            }
            ++st.accepted;
            double fac = en == 0.0 ? 5.0 : std::clamp(0.9 * std::pow(en, -0.2), 0.2, 5.0);
            if (last_rejected) fac = std::min(fac, 1.0);
            h *= fac;
            last_rejected = false;
        } else {
            ++st.rejected;
            h *= std::max(0.2, 0.9 * std::pow(en, -0.2));
            last_rejected = true;
            if (h <= 16.0 * kEps * std::max(1.0, std::abs(t))) throw std::runtime_error("dp54_integrate: step underflow");
        }
    }
    if (stats) *stats = st;
    return y;
}

}  // namespace yf23::num
