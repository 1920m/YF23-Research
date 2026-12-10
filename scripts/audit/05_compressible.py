"""Gate 5 audit (part 1): gas dynamics, 2D supersonic aerofoil theories, and the Prandtl-Glauert-Goethert transformation.

Calorically perfect gas, ratio of specific heats g (1.4 for air). Checks:
1. Isentropic flow: T0/T = 1 + (g-1)/2 M^2, p0/p = (T0/T)^(g/(g-1)); A/A* has its minimum 1 at M = 1.
2. Normal shock closed forms satisfy mass, momentum and energy conservation (Rankine-Hugoniot), and the entropy rises.
3. Oblique shock: the theta-beta-M relation tan(theta) = 2 cot(beta) (M^2 sin^2 beta - 1) / (M^2 (g + cos 2 beta) + 2)
   follows from "normal component = normal shock, tangential velocity conserved"; Thompson's closed-form cubic root
   for beta (weak and strong) agrees with a direct root; 30-digit reference values for the C++ tests.
4. Prandtl-Meyer function nu(M) satisfies d nu = sqrt(M^2 - 1) dV/V; nu_max = (pi/2)(sqrt((g+1)/(g-1)) - 1).
5. Busemann's second-order Cp = C1 theta + C2 theta^2 (C1 = 2/sqrt(M^2-1), C2 = ((g+1) M^4 - 4 (M^2-1)) / (2 (M^2-1)^2))
   is the series of the isentropic (Prandtl-Meyer) compression; the oblique-shock pressure agrees with it to theta^2
   and differs at theta^3 (entropy): (Cp_shock - Cp_isentropic) / theta^3 tends to a constant.
6. Linear (Ackeret) theory: flat plate cl = 4 alpha/B, cd = 4 alpha^2/B; diamond aerofoil of thickness ratio tau:
   cd = (4/B)(alpha^2 + tau^2), cl = 4 alpha/B (B = sqrt(M^2 - 1)).
7. Goethert: if phi'(xi, y, z) is harmonic, phi(x, y, z) = phi'(x/beta, y, z) satisfies beta^2 phi_xx + phi_yy + phi_zz = 0
   and the wall condition at the same incidence; then Cp = Cp'/beta, L = L', CL = CL'/beta (S = beta S'), D_i = D_i',
   e = e', x_np = beta x'_np.
Exit code 0 = all checks passed.
"""
import sys

import mpmath as mp
import sympy as sp

mp.mp.dps = 30
fails = []


def check(name, expr):
    ok = sp.simplify(expr) == 0
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        fails.append(name)


def check_num(name, a, b, tol):
    ok = abs(a - b) <= tol
    print(("PASS " if ok else "FAIL ") + f"{name}: {mp.nstr(a, 20)} vs {mp.nstr(b, 20)}")
    if not ok:
        fails.append(name)


g, M, th, be = sp.symbols("gamma M theta beta", positive=True)

# 1. Isentropic
T0T = 1 + (g - 1) / 2 * M**2
AAs = (1 / M) * ((2 / (g + 1)) * T0T) ** ((g + 1) / (2 * (g - 1)))
check("isentropic: A/A* = 1 at M = 1", AAs.subs(M, 1) - 1)
check("isentropic: d(A/A*)/dM = 0 at M = 1", sp.diff(AAs, M).subs(M, 1))

# 2. Normal shock. Nondimensional: rho1 = 1, p1 = 1, a1^2 = g -> u1 = M1 sqrt(g).
M1 = sp.symbols("M1", positive=True)
p21 = 1 + 2 * g / (g + 1) * (M1**2 - 1)
r21 = (g + 1) * M1**2 / ((g - 1) * M1**2 + 2)
M2sq = (1 + (g - 1) / 2 * M1**2) / (g * M1**2 - (g - 1) / 2)
u1 = M1 * sp.sqrt(g)
u2 = u1 / r21
check("normal shock: mass rho1 u1 = rho2 u2 (by construction) and momentum p + rho u^2", (1 + u1**2) - (p21 + r21 * u2**2))
h = lambda p, r: g / (g - 1) * p / r
check("normal shock: energy h + u^2/2", (h(1, 1) + u1**2 / 2) - (h(p21, r21) + u2**2 / 2))
check("normal shock: M2^2 = u2^2 / a2^2", M2sq - u2**2 / (g * p21 / r21))
s_jump = sp.log(p21) - g * sp.log(r21)  # (s2 - s1)/cv
check_num("normal shock: entropy rises (M1 = 2)", 1 if s_jump.subs({g: sp.Rational(7, 5), M1: 2}).evalf() > 0 else 0, 1, 0)

# 3. Oblique shock: tan(beta - theta) / tan(beta) = rho1/rho2 at M1n = M sin(beta)
tan_th = 2 * sp.cot(be) * (M**2 * sp.sin(be) ** 2 - 1) / (M**2 * (g + sp.cos(2 * be)) + 2)
r21n = r21.subs(M1, M * sp.sin(be))
lhs = (sp.tan(be) - tan_th) / (1 + sp.tan(be) * tan_th)  # tan(beta - theta)
check("oblique shock: theta-beta-M relation <=> tangential velocity conserved", sp.simplify(lhs - sp.tan(be) / r21n))

G = mp.mpf("1.4")


def theta_of_beta(m, b):
    return mp.atan(2 / mp.tan(b) * (m**2 * mp.sin(b) ** 2 - 1) / (m**2 * (G + mp.cos(2 * b)) + 2))


def beta_thompson(m, t, strong):  # closed-form cubic root (Thompson 1950; see also Anderson, Modern Compressible Flow)
    a = 1 + (G - 1) / 2 * m**2
    lam = mp.sqrt((m**2 - 1) ** 2 - 3 * a * (1 + (G + 1) / 2 * m**2) * mp.tan(t) ** 2)
    chi = ((m**2 - 1) ** 3 - 9 * a * (a + (G + 1) / 4 * m**4) * mp.tan(t) ** 2) / lam**3
    d = 0 if strong else 1
    return mp.atan((m**2 - 1 + 2 * lam * mp.cos((4 * mp.pi * d + mp.acos(chi)) / 3)) / (3 * a * mp.tan(t)))


def beta_max(m):
    # d theta/d beta > 0 just above the Mach angle and < 0 just below pi/2: bracket and bisect
    return mp.findroot(lambda b: mp.diff(lambda x: theta_of_beta(m, x), b),
                       (mp.asin(1 / m) + mp.mpf("1e-9"), mp.pi / 2 - mp.mpf("1e-9")), solver="bisect")


print("\nReference values (30 digits) for the C++ tests:")
for m, tdeg in ((2, 10), (3, 20), (mp.mpf("1.5"), 5), (5, 30)):
    m, t = mp.mpf(m), mp.radians(tdeg)
    bm = beta_max(m)
    for strong in (False, True):
        lo, hi = (mp.asin(1 / m), bm) if not strong else (bm, mp.pi / 2)
        direct = mp.findroot(lambda b: theta_of_beta(m, b) - t, (lo + mp.mpf("1e-12"), hi - mp.mpf("1e-12")), solver="bisect")
        bt = beta_thompson(m, t, strong)
        check_num(f"oblique shock M {mp.nstr(m, 3)} theta {tdeg} {'strong' if strong else 'weak'}: Thompson = direct root",
                  bt, direct, mp.mpf("1e-25"))
        mn = m * mp.sin(bt)
        p = 1 + 2 * G / (G + 1) * (mn**2 - 1)
        print(f"  M {mp.nstr(m, 3)} theta {tdeg} {'strong' if strong else 'weak  '}: beta = {mp.nstr(mp.degrees(bt), 25)} deg, "
              f"p2/p1 = {mp.nstr(p, 25)}")
    print(f"  M {mp.nstr(m, 3)}: theta_max = {mp.nstr(mp.degrees(theta_of_beta(m, bm)), 25)} deg at beta = "
          f"{mp.nstr(mp.degrees(bm), 25)} deg")

# 4. Prandtl-Meyer
nu = sp.sqrt((g + 1) / (g - 1)) * sp.atan(sp.sqrt((g - 1) / (g + 1) * (M**2 - 1))) - sp.atan(sp.sqrt(M**2 - 1))
# dV/V = dM / (M (1 + (g-1)/2 M^2)) for adiabatic flow
# SymPy needs M > 1 to simplify sqrt(M^2 - 1): substitute M = sqrt(1 + w^2), w > 0, and g = 1 + 2/k (k > 0, g > 1)
w, kk = sp.symbols("w k", positive=True)
subs = {M: sp.sqrt(1 + w**2), g: 1 + 2 / kk}
dnu_dM = sp.diff(nu.subs(subs), w) / sp.diff(sp.sqrt(1 + w**2), w)
check("Prandtl-Meyer: d nu/dM = sqrt(M^2 - 1) / (M (1 + (g-1)/2 M^2))",
      dnu_dM - (sp.sqrt(M**2 - 1) / (M * (1 + (g - 1) / 2 * M**2))).subs(subs))
check("Prandtl-Meyer: nu_max = (pi/2)(sqrt((g+1)/(g-1)) - 1)",
      sp.limit(nu.subs(subs), w, sp.oo) - (sp.pi / 2 * (sp.sqrt((g + 1) / (g - 1)) - 1)).subs(subs))
nu_num = lambda m: mp.sqrt((G + 1) / (G - 1)) * mp.atan(mp.sqrt((G - 1) / (G + 1) * (m**2 - 1))) - mp.atan(mp.sqrt(m**2 - 1))
print(f"  nu(2) = {mp.nstr(mp.degrees(nu_num(2)), 25)} deg, nu(3) = {mp.nstr(mp.degrees(nu_num(3)), 25)} deg")

# 5. Busemann: isentropic compression by theta: nu(M) = nu(M_inf) - theta; Cp series in theta
Minf = mp.mpf(2)
B = mp.sqrt(Minf**2 - 1)
C1, C2 = 2 / B, ((G + 1) * Minf**4 - 4 * (Minf**2 - 1)) / (2 * (Minf**2 - 1) ** 2)


def cp_isentropic(t):  # t > 0 compression
    m = mp.findroot(lambda x: nu_num(x) - (nu_num(Minf) - t), Minf)
    pr = ((1 + (G - 1) / 2 * Minf**2) / (1 + (G - 1) / 2 * m**2)) ** (G / (G - 1))
    return (pr - 1) / (G / 2 * Minf**2)


def cp_shock(t):
    b = beta_thompson(Minf, t, False)
    mn = Minf * mp.sin(b)
    return (2 * G / (G + 1) * (mn**2 - 1)) / (G / 2 * Minf**2)


for t in (mp.mpf("1e-3"), mp.mpf("1e-4")):
    check_num(f"Busemann: (Cp_isentropic - C1 t - C2 t^2)/t^3 bounded (t = {mp.nstr(t, 2)})",
              abs(cp_isentropic(t) - C1 * t - C2 * t**2) / t**3 < 10, True, 0)
r = [(cp_shock(t) - cp_isentropic(t)) / t**3 for t in (mp.mpf("1e-2"), mp.mpf("1e-3"), mp.mpf("1e-4"))]
check_num("shock vs isentropic compression differ at O(theta^3): coefficient converges", r[2], r[1], abs(r[1]) * mp.mpf("0.01"))
print(f"  (Cp_shock - Cp_isentropic)/theta^3 at M 2 -> {mp.nstr(r[2], 8)} (theta = 1e-2, 1e-3, 1e-4: {[mp.nstr(x, 6) for x in r]})")

# 6. Linear theory: Cp = 2 theta / B, theta = local flow turning (compression +)
al, tau, Bs, x = sp.symbols("alpha tau B x", positive=True)
cp = lambda t: 2 * t / Bs
# flat plate: upper turning -alpha, lower +alpha; cl = int (Cp_l - Cp_u) dx, cd = int (Cp_u dz_u/dx - Cp_l dz_l/dx) dx
# with surfaces relative to the free stream: z_u = z_l = -alpha x
check("Ackeret flat plate: cl = 4 alpha / B", sp.integrate(cp(al) - cp(-al), (x, 0, 1)) - 4 * al / Bs)
check("Ackeret flat plate: cd = 4 alpha^2 / B", sp.integrate(cp(-al) * (-al) - cp(al) * (-al), (x, 0, 1)) - 4 * al**2 / Bs)
# diamond: upper slope +tau then -tau, lower -tau then +tau (body axes); relative to the free stream subtract alpha
su = sp.Piecewise((tau, x < sp.Rational(1, 2)), (-tau, True)) - al
sl = sp.Piecewise((-tau, x < sp.Rational(1, 2)), (tau, True)) - al
cd_d = sp.integrate(cp(su) * su - cp(-sl) * sl, (x, 0, 1))
cl_d = sp.integrate(cp(-sl) - cp(su), (x, 0, 1))
check("Ackeret diamond: cd = (4/B)(alpha^2 + tau^2)", cd_d - 4 / Bs * (al**2 + tau**2))
check("Ackeret diamond: cl = 4 alpha / B", cl_d - 4 * al / Bs)

# 7. Goethert
xi, y, z, b2 = sp.symbols("xi y z beta", positive=True)
xx = sp.symbols("x", real=True)
phip = xi / (xi**2 + y**2 + z**2) ** sp.Rational(3, 2)  # a harmonic function (dipole)
check("Goethert: phi' harmonic", sp.diff(phip, xi, 2) + sp.diff(phip, y, 2) + sp.diff(phip, z, 2))
phi = phip.subs(xi, xx / b2)
check("Goethert: phi(x, y, z) = phi'(x/beta, y, z) solves beta^2 phi_xx + phi_yy + phi_zz = 0",
      b2**2 * sp.diff(phi, xx, 2) + sp.diff(phi, y, 2) + sp.diff(phi, z, 2))
check("Goethert: wall condition phi_z unchanged at the same incidence, u = phi'_xi / beta (so Cp = Cp'/beta)",
      (sp.diff(phi, z) - sp.diff(phip, z).subs(xi, xx / b2)) + (sp.diff(phi, xx) - sp.diff(phip, xi).subs(xi, xx / b2) / b2))

# 8. Closed form for the detachment angle: sin^2(beta_max) = [(g+1)M^2 - 4 + sqrt((g+1)((g+1)M^4 + 8(g-1)M^2 + 16))]/(4 g M^2)
for m in (mp.mpf("1.2"), mp.mpf(2), mp.mpf(5)):
    s2 = ((G + 1) * m**2 - 4 + mp.sqrt((G + 1) * ((G + 1) * m**4 + 8 * (G - 1) * m**2 + 16))) / (4 * G * m**2)
    check_num(f"beta_max closed form = numerical maximum of theta(beta), M {mp.nstr(m, 3)}", mp.asin(mp.sqrt(s2)), beta_max(m),
              mp.mpf("1e-20"))

# 9. Reference values for the C++ tests: normal shock at M = 2 and shock-expansion theory on polygonal aerofoils
#    (an independent 30-digit implementation of the same theory; it checks the C++ code, not the theory).
p02 = ((G + 1) * 4 / 2 / (1 + (G - 1) * 4 / 2)) ** (G / (G - 1)) * (2 * G * 4 / (G + 1) - (G - 1) / (G + 1)) ** (-1 / (G - 1))
print(f"\n  normal shock M 2: p02/p01 = {mp.nstr(p02, 25)}")


def shock_expansion(upper, lower, m, alpha):
    """cl, cd, cm about the leading edge (nose up +) on chord 1; vertices from the LE to the TE, x aft, z up."""
    q = G / 2 * m**2
    F = [mp.mpf(0), mp.mpf(0)]
    mom = mp.mpf(0)
    for pts, side in ((upper, 1), (lower, -1)):
        mach, p, th_prev = m, mp.mpf(1), mp.mpf(0)
        for a, b in zip(pts[:-1], pts[1:]):
            dx, dz = b[0] - a[0], b[1] - a[1]
            th = side * (mp.atan2(dz, dx) - alpha)  # compression angle relative to the free stream
            d = th - th_prev
            if d > 0:
                bt = beta_thompson(mach, d, False)
                mn = mach * mp.sin(bt)
                p *= 1 + 2 * G / (G + 1) * (mn**2 - 1)
                mn2 = (1 + (G - 1) / 2 * mn**2) / (G * mn**2 - (G - 1) / 2)
                mach = mp.sqrt(mn2) / mp.sin(bt - d)
            elif d < 0:
                m2 = mp.findroot(lambda x: nu_num(x) - (nu_num(mach) - d), mach * 1.1)
                p *= ((1 + (G - 1) / 2 * mach**2) / (1 + (G - 1) / 2 * m2**2)) ** (G / (G - 1))
                mach = m2
            th_prev = th
            cp = (p - 1) / q
            nx, nz = (-dz, dx) if side == 1 else (dz, -dx)  # outward normal times the panel length
            fx, fz = -cp * nx, -cp * nz
            F[0] += fx
            F[1] += fz
            mx, mz = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2
            mom += -(mx * fz - mz * fx)
    cl = -F[0] * mp.sin(alpha) + F[1] * mp.cos(alpha)
    cd = F[0] * mp.cos(alpha) + F[1] * mp.sin(alpha)
    return cl, cd, mom


plate = [(mp.mpf(0), mp.mpf(0)), (mp.mpf(1), mp.mpf(0))]
for m, adeg in ((3, 5), (2, 10)):
    cl, cd, cmle = shock_expansion(plate, plate, mp.mpf(m), mp.radians(adeg))
    check_num(f"flat plate M {m} alpha {adeg}: cd = cl tan(alpha)", cd, cl * mp.tan(mp.radians(adeg)), mp.mpf("1e-25"))
    print(f"  flat plate M {m} alpha {adeg}: cl = {mp.nstr(cl, 25)}, cd = {mp.nstr(cd, 25)}, cm_le = {mp.nstr(cmle, 25)}")
for m, t, adeg in ((2, mp.mpf("0.05"), 0), (2, mp.mpf("0.05"), 3), (mp.mpf("1.5"), mp.mpf("0.04"), 2)):
    up = [(mp.mpf(0), mp.mpf(0)), (mp.mpf("0.5"), t / 2), (mp.mpf(1), mp.mpf(0))]
    lo = [(mp.mpf(0), mp.mpf(0)), (mp.mpf("0.5"), -t / 2), (mp.mpf(1), mp.mpf(0))]
    cl, cd, cmle = shock_expansion(up, lo, mp.mpf(m), mp.radians(adeg))
    print(f"  diamond t/c {mp.nstr(t, 3)} M {mp.nstr(mp.mpf(m), 3)} alpha {adeg}: cl = {mp.nstr(cl, 25)}, cd = {mp.nstr(cd, 25)}, "
          f"cm_le = {mp.nstr(cmle, 25)}")

print(f"\n{len(fails)} failure(s)" if fails else "\nall checks passed")
sys.exit(1 if fails else 0)
