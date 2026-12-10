"""Gate 5 audit (part 2): linearised supersonic lifting-surface theory for a planar wing in z = 0.

Free stream V along +x, B = sqrt(M^2 - 1). Lifting pressure dCp = Cp_lower - Cp_upper. Kernel (finite part, over
the forward Mach cone x - xi >= B |y - eta|):
    w(x, y) / V = (1 / (4 pi)) FP-integral  dCp(xi, eta) (x - xi) / ((y - eta)^2 sqrt((x - xi)^2 - B^2 (y - eta)^2))
The xi-integral of the kernel is sqrt((x - xi_0)^2 - B^2 s^2) (s = y - eta), so a uniform load gives
FP-integral sqrt(X^2 - B^2 s^2)/s^2 ds with antiderivative F(s) = -sqrt(X^2 - B^2 s^2)/s - B asin(B s/X).
Checks:
1. F' is the integrand; whole-plane uniform load gives w/V = -B dCp/4, i.e. Ackeret's dCp = 4 alpha/B for w = -V alpha.
2. Corner function C(X, Y) (uniform unit load on xi >= 0, eta >= 0, seen from (X, Y)):
     0 if X <= 0 or Y <= -X/B;  -B pi if Y >= X/B;  -sqrt(X^2 - B^2 Y^2)/Y - B asin(B Y/X) - B pi/2 otherwise,
   agrees with direct numerical finite-part integration.
3. Rectangular-wing tip (streamwise tip, supersonic LE): dCp = (4 alpha/B)(2/pi) asin(sqrt(B d/xi)) inside the tip
   Mach cone (d = distance from the tip) gives w = -V alpha on the wing (kernel, numerical finite part); its average
   over the cone is half the 2D value, so CL_alpha = (4/B)(1 - 1/(2 B A)) for B A >= 1.
4. Delta wing with subsonic leading edges (m = B tan(eps) < 1, eps = semi-apex angle):
   dCp = 4 alpha tan(eps) / (E(k) sqrt(1 - (eta/(xi tan eps))^2)), k^2 = 1 - m^2, gives w = -V alpha on the wing,
   and CL_alpha = 2 pi tan(eps) / E(k) (-> pi A/2 as m -> 0 and -> 4/B as m -> 1).
Exit code 0 = all checks passed. Takes a few minutes (20-digit nested quadrature).
"""
import sys

import mpmath as mp
import sympy as sp

mp.mp.dps = 25
fails = []


def check(name, expr):
    ok = sp.simplify(expr) == 0
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        fails.append(name)


# Loading checks are limited by the nested quadrature, not by the working precision: after the s^2 ln|s| term is
# subtracted, the regularised finite-part integrand still contains s ln|s| terms (mixed chordwise/spanwise load
# gradients) and the square-root edges of the loads, on which Gauss-Legendre converges only algebraically. Observed
# residuals: 3e-6 next to the tip-cone Mach line, 1e-9 on the delta. A wrong closed form would be off at O(1).
QUAD_TOL = mp.mpf("1e-5")


def check_num(name, a, b, tol):
    ok = abs(a - b) <= tol
    print(("PASS " if ok else "FAIL ") + f"{name}: {mp.nstr(a, 15)} vs {mp.nstr(b, 15)}", flush=True)
    if not ok:
        fails.append(name)


# 1. antiderivative and the 2D limit
X, B, s = sp.symbols("X B s", positive=True)
F = -sp.sqrt(X**2 - B**2 * s**2) / s - B * sp.asin(B * s / X)
check("F'(s) = sqrt(X^2 - B^2 s^2)/s^2", sp.diff(F, s) - sp.sqrt(X**2 - B**2 * s**2) / s**2)
full = sp.limit(F, s, X / B, "-") - sp.limit(F.subs(s, -s), s, X / B, "-")  # F(X/B) - F(-X/B), F odd-symmetric part
check("whole-plane uniform load: FP integral = -B pi", sp.simplify(full + B * sp.pi))


def fp_integral(G, a, b, y, c_log=0, delta=mp.mpf("0.05")):
    """Hadamard finite part of int_a^b G(eta)/(eta - y)^2 d eta, a < y < b, where near y
    G = g0 + g1 s + c_log s^2 ln|s| + (smooth) s^2 + ..., s = eta - y. The s^2 ln|s| term comes from a chordwise
    load gradient: with t = x - xi the inner integral contains -(a^2/2) ln a, a = B|s|, so c_log = (B^2/2) dCp_xi.
    It is even in s, so the central difference for g1 is unaffected; it is subtracted analytically."""
    g0, g1 = G(y), mp.diff(G, y)
    lg = lambda e: c_log * (e - y) ** 2 * mp.log(abs(e - y)) if e != y else mp.mpf(0)
    reg = lambda e: (G(e) - g0 - g1 * (e - y) - lg(e)) / (e - y) ** 2
    lo, hi = max(a, y - delta), min(b, y + delta)
    near = mp.quad(reg, [lo, y], method="gauss-legendre") + mp.quad(reg, [y, hi], method="gauss-legendre")
    far = mp.mpf(0)
    if lo > a:
        far += mp.quad(lambda e: G(e) / (e - y) ** 2, [a, lo])
    if hi < b:
        far += mp.quad(lambda e: G(e) / (e - y) ** 2, [hi, b])
    # finite parts of the subtracted terms over [lo, hi]
    sing = g0 * (-1 / (hi - y) + 1 / (lo - y)) + g1 * mp.log(abs((hi - y) / (lo - y)))
    L = lambda t: t * mp.log(abs(t)) - t  # antiderivative of ln|s|
    sing += c_log * (L(hi - y) - L(lo - y))
    return near + far + sing


# 2. corner function against numerical finite part
Bn = mp.mpf("1.3")


def corner(Xc, Yc):
    if Xc <= 0 or Yc <= -Xc / Bn:
        return mp.mpf(0)
    if Yc >= Xc / Bn:
        return -Bn * mp.pi
    return -mp.sqrt(Xc**2 - Bn**2 * Yc**2) / Yc - Bn * mp.asin(Bn * Yc / Xc) - Bn * mp.pi / 2


for Xc, Yc in ((mp.mpf(1), mp.mpf("0.3")), (mp.mpf(1), mp.mpf("-0.4")), (mp.mpf(2), mp.mpf("0.9"))):
    # G(eta) = xi-integral of the kernel over the corner (xi >= 0) = sqrt(X^2 - B^2 s^2), s = y - eta, for eta >= 0
    G = lambda e: mp.sqrt(max(mp.mpf(0), Xc**2 - Bn**2 * (Yc - e) ** 2)) if e >= 0 else mp.mpf(0)
    a, b = max(mp.mpf(0), Yc - Xc / Bn), Yc + Xc / Bn
    if Yc > 0:
        num = fp_integral(G, a, b, Yc)
    else:  # no singularity inside the support
        num = mp.quad(lambda e: G(e) / (Yc - e) ** 2, [a, b])
    check_num(f"corner function C({mp.nstr(Xc, 3)}, {mp.nstr(Yc, 3)})", num, corner(Xc, Yc), mp.mpf("1e-14"))


def w_over_V(load, x, y, eta_lo, eta_hi, xi_lo, breaks_eta=(), breaks_xi=None):
    """(1/4 pi) FP-integral of the kernel for a loading load(xi, eta), zero ahead of xi_lo(eta) and outside
    [eta_lo, eta_hi]; integration splits at breaks."""
    def G(e):
        top = x - Bn * abs(y - e)
        lo = xi_lo(e)
        if top <= lo:
            return mp.mpf(0)
        pts = [lo] + [p for p in (breaks_xi(e) if breaks_xi else []) if lo < p < top] + [top]
        def f(q):
            arg = (x - q) ** 2 - Bn**2 * (y - e) ** 2
            return load(q, e) * (x - q) / mp.sqrt(arg) if arg > 0 else mp.mpf(0)  # the cone edge: measure zero
        return mp.quad(f, pts)

    a, b = eta_lo, eta_hi
    pts = sorted({a, b, *[p for p in breaks_eta if a < p < b]})
    total = mp.mpf(0)
    c_log = Bn**2 / 2 * mp.diff(lambda q: load(q, y), x)  # (B^2/2) d(dCp)/d(xi) at the control point
    for lo, hi in zip(pts[:-1], pts[1:]):  # y lies in one interval; use the finite part there
        if lo < y < hi:
            total += fp_integral(G, lo, hi, y, c_log)
        else:
            total += mp.quad(lambda e: G(e) / (y - e) ** 2, [lo, hi])
    return total / (4 * mp.pi)


# 3. rectangular-wing tip: wing eta <= 0, leading edge xi = 0, alpha = 1
print("\nrectangular tip (B = 1.3, alpha = 1): w/V should be -1 on the wing")
tip = lambda q, e: (4 / Bn) * (2 / mp.pi) * mp.asin(mp.sqrt(min(mp.mpf(1), Bn * (-e) / q))) if (e <= 0 and q > 0) else mp.mpf(0)
for x, y in ((mp.mpf(1), mp.mpf("-0.3")), (mp.mpf(1), mp.mpf("-0.65"))):
    w = w_over_V(tip, x, y, y - x / Bn, mp.mpf(0), lambda e: mp.mpf(0), breaks_xi=lambda e: [Bn * (-e)])
    check_num(f"tip loading at ({mp.nstr(x, 3)}, {mp.nstr(y, 3)})", w, mp.mpf(-1), QUAD_TOL)
avg = mp.quad(lambda t: (2 / mp.pi) * mp.asin(mp.sqrt(t)), [0, 1])
check_num("tip cone carries half the 2D load on average", avg, mp.mpf("0.5"), mp.mpf("1e-25"))

# 4. delta wing with subsonic leading edges: apex at the origin, tan(eps) = 0.5, B = 1.3 -> m = 0.65
te = mp.mpf("0.5")
m = Bn * te
Ek = mp.ellipe(1 - m**2)  # mpmath's ellipe takes the parameter k^2
print(f"\nsubsonic-LE delta (B = 1.3, tan eps = 0.5, m = {mp.nstr(m, 3)}): w/V should be -1 on the wing")


def delta_load(q, e):
    r = e / (q * te)
    return 4 * te / (Ek * mp.sqrt(1 - r**2)) if (q > 0 and abs(r) < 1) else mp.mpf(0)


for x, y in ((mp.mpf(1), mp.mpf("0.2")), (mp.mpf(1), mp.mpf("-0.35"))):
    lo = -(x - Bn * y) / (1 / te + Bn) if y >= 0 else -(x + Bn * abs(y)) / (1 / te - Bn) if 1 / te > Bn else None
    # support of G: |eta|/tan(eps) <= x - B |y - eta|, solved on each side of 0 and of y
    cand = [(x + Bn * y) / (1 / te + Bn), -(x - Bn * y) / (1 / te + Bn), (x - Bn * y) / (1 / te - Bn), -(x + Bn * y) / (1 / te - Bn)]
    inside = lambda e: abs(e) / te <= x - Bn * abs(y - e) + mp.mpf("1e-25")
    ends = sorted(c for c in cand if inside(c))
    w = w_over_V(delta_load, x, y, ends[0], ends[-1], lambda e: abs(e) / te, breaks_eta=(mp.mpf(0),))
    check_num(f"delta loading at ({mp.nstr(x, 3)}, {mp.nstr(y, 3)})", w, mp.mpf(-1), QUAD_TOL)

ee, kk2 = sp.symbols("epsilon k2", positive=True)
# CL: integrate the loading over the wing (area c^2 tan eps), c = 1: int_0^1 int pi x tan(eps) ... -> 2 pi tan(eps)/E
xs, u = sp.symbols("x u", positive=True)
Esym = sp.Symbol("E", positive=True)
lift = sp.integrate(sp.integrate(4 * sp.tan(ee) / (Esym * sp.sqrt(1 - u**2)) * xs * sp.tan(ee), (u, -1, 1)), (xs, 0, 1))
check("delta CL_alpha = 2 pi tan(eps)/E(k)", sp.simplify(lift / sp.tan(ee) - 2 * sp.pi * sp.tan(ee) / Esym))
check_num("delta limits: m -> 0 gives E = 1 (slender, pi A/2)", mp.ellipe(1), 1, mp.mpf("1e-28"))
check_num("delta limits: m -> 1 gives 2 pi tan(eps)/(pi/2) = 4 tan(eps) = 4/B", 2 * mp.pi / mp.ellipe(0), 4, mp.mpf("1e-28"))
print(f"  reference: CL_alpha(B = 1.3, tan eps = 0.5) = {mp.nstr(2 * mp.pi * te / Ek, 25)}")

print(f"\n{len(fails)} failure(s)" if fails else "\nall checks passed")
sys.exit(1 if fails else 0)
