"""Gate 3 audit: vortex-lattice building blocks, checked with SymPy and mpmath.

1. Biot-Savart for a straight segment: the closed form (Katz & Plotkin eq. 2.68 / 10.115 form)
     v = G/(4 pi) (r1 x r2)/|r1 x r2|^2 * r0 . (r1/|r1| - r2/|r2|)
   equals the integral G/(4 pi) int dl x (P - s)/|P - s|^3 (symbolic for the canonical geometry, 30-digit
   quadrature for a general one).
2. Semi-infinite segment = limit of (1) as the far end -> infinity:  v = G/(4 pi) (d x r)/|d x r|^2 (1 + d.r/|r|).
   Infinite line: G/(2 pi h).
3. 2D lumped vortex (vortex at 1/4 chord, control point at 3/4): flat-plate lift slope exactly 2 pi, for one panel
   symbolically and for N panels to 30 digits.
4. Lifting line, elliptic loading: downwash Gamma0/(2b) uniform, CL_alpha = 2 pi AR/(AR + 2), CDi = CL^2/(pi AR).
5. Polhamus suction analogy, slender delta: Kp = pi AR/2, Ki = 1/(pi AR), AR = 4 cot(Lambda) gives
   Kv = (Kp - Kp^2 Ki)/cos(Lambda) = pi/sin(Lambda) -> pi.
Exit code 0 = all checks passed.
"""
import sys

import mpmath as mp
import sympy as sp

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


# ---- 1. finite segment, canonical geometry: segment on the x axis from 0 to L, point (x0, 0, h) ----------
t, L, x0, h, G = sp.symbols("t L x0 h Gamma", positive=True)
# dl x (P - s) with dl = (dt, 0, 0), P - s = (x0 - t, 0, h): only the y component survives, = -h dt
vy_integral = G / (4 * sp.pi) * sp.integrate(-h / ((x0 - t) ** 2 + h**2) ** sp.Rational(3, 2), (t, 0, L))
r1 = sp.Matrix([x0, 0, h])
r2 = sp.Matrix([x0 - L, 0, h])
r0 = sp.Matrix([L, 0, 0])
c = r1.cross(r2)
v_closed = G / (4 * sp.pi) * c / c.dot(c) * r0.dot(r1 / sp.sqrt(r1.dot(r1)) - r2 / sp.sqrt(r2.dot(r2)))
check("segment: closed form = Biot-Savart integral (y component)", v_closed[1] - vy_integral)
check("segment: closed form has no x, z components here", v_closed[0] ** 2 + v_closed[2] ** 2)

# general geometry, 30-digit quadrature
mp.mp.dps = 30
A = mp.matrix([0.3, -0.2, 0.1])
B = mp.matrix([1.1, 0.7, -0.4])
P = mp.matrix([0.4, 0.9, 0.8])


def cross(a, b):
    return mp.matrix([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


def closed(P, A, B):
    q1, q2, q0 = P - A, P - B, B - A
    cc = cross(q1, q2)
    k = (q0.T * (q1 / mp.norm(q1) - q2 / mp.norm(q2)))[0] / (cc.T * cc)[0]
    return cc * k / (4 * mp.pi)


def quad(P, A, B):
    def comp(i):
        def f(s):
            pt = A + (B - A) * s
            rr = P - pt
            return cross(B - A, rr)[i] / mp.norm(rr) ** 3
        return mp.quad(f, [0, 1]) / (4 * mp.pi)
    return mp.matrix([comp(0), comp(1), comp(2)])


vc, vq = closed(P, A, B), quad(P, A, B)
for i in range(3):
    check_num(f"segment: general geometry, component {i}", vc[i], vq[i], mp.mpf("1e-25"))

# ---- 2. semi-infinite and infinite limits ------------------------------------------------------------------
semi = sp.limit(v_closed[1], L, sp.oo)
# formula: d = x, r = P - A = (x0, 0, h): d x r = (0*h - 0*0, 0*x0 - 1*h, 0) = (0, -h, 0)
semi_formula = G / (4 * sp.pi) * (-h) / h**2 * (1 + x0 / sp.sqrt(x0**2 + h**2))
check("semi-infinite: limit of the finite segment", semi - semi_formula)
xs = sp.symbols("xs", real=True)
full = sp.limit(sp.limit(G / (4 * sp.pi) * (-h) / h**2 * ((xs) / sp.sqrt(xs**2 + h**2) - (xs - L) / sp.sqrt((xs - L) ** 2 + h**2)), L, sp.oo), xs, sp.oo)
check("infinite line: |v| = Gamma/(2 pi h)", sp.Abs(full) - G / (2 * sp.pi * h))

# ---- 3. 2D lumped vortex ------------------------------------------------------------------------------------
cc_, V, al, Gm = sp.symbols("c V alpha Gamma_v", positive=True)
# vortex at c/4, control point at 3c/4: downwash Gamma/(2 pi (c/2)) must cancel V alpha (small angle)
sol = sp.solve(sp.Eq(Gm / (2 * sp.pi * (cc_ / 2)), V * al), Gm)[0]
CL = 2 * sol / (V * cc_)  # L' = rho V Gamma, CL = L'/(q c)
check("2D lumped vortex: CL = 2 pi alpha", CL - 2 * sp.pi * al)
for N in (2, 7, 25):
    dx = mp.mpf(1) / N
    xv = [(i + mp.mpf("0.25")) * dx for i in range(N)]
    xcp = [(i + mp.mpf("0.75")) * dx for i in range(N)]
    Amat = mp.matrix(N, N)
    for i in range(N):
        for j in range(N):
            Amat[i, j] = 1 / (2 * mp.pi * (xcp[i] - xv[j]))
    g = mp.lu_solve(Amat, mp.matrix([1] * N))
    check_num(f"2D discrete vortex, N = {N}: CL/alpha", 2 * sum(g), 2 * mp.pi, mp.mpf("1e-25"))

# ---- 4. lifting line, elliptic loading -----------------------------------------------------------------------
b, G0, y, AR, CLs = sp.symbols("b Gamma0 y AR C_L", positive=True)
gam = G0 * sp.sqrt(1 - (2 * y / b) ** 2)
# downwash at y0 = 0 from the trailing sheet: w = 1/(4 pi) PV int (dGamma/dy)/(y0 - y) dy, = Gamma0/(2b) everywhere
y0 = 0
w0 = sp.integrate(sp.diff(gam, y) / (y0 - y), (y, -b / 2, b / 2)) / (4 * sp.pi)
check("lifting line: elliptic downwash = Gamma0/(2b)", sp.simplify(w0 + G0 / (2 * b)) * sp.simplify(w0 - G0 / (2 * b)))
Sref = sp.symbols("S", positive=True)
lift = sp.integrate(gam, (y, -b / 2, b / 2))  # L/(rho V)
CL_of_G0 = 2 * lift / (V * Sref)
alpha_i = (G0 / (2 * b)) / V
CLa = sp.solve(sp.Eq(CLs, 2 * sp.pi * (al - alpha_i.subs(G0, sp.solve(sp.Eq(CL_of_G0, CLs), G0)[0]))), CLs)[0] / al
check("lifting line: CL_alpha = 2 pi AR/(AR + 2)", CLa.subs(Sref, b**2 / AR) - 2 * sp.pi * AR / (AR + 2))
Di = sp.integrate(gam * G0 / (2 * b), (y, -b / 2, b / 2))  # D/(rho), Kutta-Joukowski with uniform downwash
CDi = 2 * Di / (V**2 * Sref)
G0_of_CL = sp.solve(sp.Eq(CL_of_G0, CLs), G0)[0]
check("lifting line: CDi = CL^2/(pi AR)", (CDi.subs(G0, G0_of_CL) - CLs**2 / (sp.pi * AR)).subs(Sref, b**2 / AR))

# ---- 5. Polhamus slender-delta limit ---------------------------------------------------------------------------
Lam = sp.symbols("Lambda", positive=True)
ARd = 4 / sp.tan(Lam)
Kp, Ki = sp.pi * ARd / 2, 1 / (sp.pi * ARd)
Kv = (Kp - Kp**2 * Ki) / sp.cos(Lam)
check("Polhamus: Kv = pi / sin(Lambda) for a slender delta", Kv - sp.pi / sp.sin(Lam))
check("Polhamus: Kv -> pi as Lambda -> 90 deg", sp.limit(Kv, Lam, sp.pi / 2) - sp.pi)

sys.exit(1 if fails else 0)
