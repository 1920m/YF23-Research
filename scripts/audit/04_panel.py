"""Gate 4 audit: constant-strength source and doublet panels, and the exact body solutions used as test targets.

Conventions (frame-free): planar polygon a_0..a_{n-1}, counter-clockwise about its unit normal n (n points into the
fluid); P a field point, z = (P - a_0).n, r_k = |P - a_k|, d_k = |a_{k+1} - a_k|.
1. Doublet panel: (1/4 pi) int n.(P - Q)/|P - Q|^3 dS = Omega/(4 pi), Omega the solid angle, signed positive on the
   +n side, = sum over fan triangles of -2 atan2(A.(B x C), |A||B||C| + (A.B)|C| + (A.C)|B| + (B.C)|A|)
   with A, B, C = vertices - P (Van Oosterom & Strackee 1983). Checked against 30-digit quadrature.
2. Source panel: int dS/|P - Q| = sum_k s_k ln((r_k + r_{k+1} + d_k)/(r_k + r_{k+1} - d_k)) - z Omega, with
   s_k = (a_k - P).u_k, u_k = t_k x n the in-plane outward edge normal. Checked against quadrature above, below and
   outside the panel, and in the panel's plane (where the quadrature is done in polar form: sum_k h_k (asinh)).
3. Closed surface (cube of 6 panels): sum of Omega = -4 pi inside, 0 outside (Gauss).
4. Sphere in uniform flow: Phi = V (r + a^3/(2 r^2)) cos(theta) is harmonic, dPhi/dr = 0 at r = a, surface
   Cp = 1 - (9/4) sin^2(theta); Dirichlet doublet strength = perturbation potential on the surface = (V a/2) cos(theta).
5. Prolate spheroid (semi-axes a > b) in axial flow: exterior perturbation phi = C x I(lambda), I = int_lambda^inf
   ds/((a^2 + s)^(3/2) (b^2 + s)) (Lamb, Hydrodynamics sec. 114, ellipsoidal harmonic). Checked numerically: harmonic,
   zero normal velocity on the surface, and on the surface phi = k V x with k = alpha0/(2 - alpha0),
   alpha0 = 2 (1 - e^2)/e^3 (atanh(e) - e); so the surface speed is (1 + k) V |x_t| and the sphere limit gives k = 1/2.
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
    print(("PASS " if ok else "FAIL ") + f"{name}: {mp.nstr(a, 18)} vs {mp.nstr(b, 18)}")
    if not ok:
        fails.append(name)


V3 = lambda *x: mp.matrix([mp.mpf(v) for v in x])
dot = lambda a, b: a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
cross = lambda a, b: mp.matrix([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])
norm = lambda a: mp.sqrt(dot(a, a))


def solid_angle(P, verts):
    om = mp.mpf(0)
    for k in range(1, len(verts) - 1):
        A, B, C = verts[0] - P, verts[k] - P, verts[k + 1] - P
        a, b, c = norm(A), norm(B), norm(C)
        om += -2 * mp.atan2(dot(A, cross(B, C)), a * b * c + dot(A, B) * c + dot(A, C) * b + dot(B, C) * a)
    return om


def source_integral(P, verts, n):
    z = dot(P - verts[0], n)
    tot = mp.mpf(0)
    for k in range(len(verts)):
        a, b = verts[k], verts[(k + 1) % len(verts)]
        d = norm(b - a)
        u = cross((b - a) / d, n)
        rk, rk1 = norm(P - a), norm(P - b)
        tot += dot(a - P, u) * mp.log((rk + rk1 + d) / (rk + rk1 - d))
    return tot - z * solid_angle(P, verts)


# A planar, non-rectangular quad tilted in 3D: a0 + s e1 + t e2 with (s, t) on a trapezoid.
e1 = V3(0.8, 0.6, 0.0)
e2 = cross(V3(0.3, -0.4, 0.866), e1)
e2 = e2 / norm(e2)
e1 = e1 / norm(e1)
n = cross(e1, e2)
a0 = V3(0.2, -0.1, 0.4)
st = [(0, 0), (1.3, 0), (1.0, 0.9), (0.2, 0.7)]  # CCW about n
verts = [a0 + mp.mpf(s) * e1 + mp.mpf(t) * e2 for s, t in st]


def bilinear(u, v):
    p00, p10, p11, p01 = verts
    return (1 - u) * (1 - v) * p00 + u * (1 - v) * p10 + u * v * p11 + (1 - u) * v * p01


def quad_over_panel(f):
    def g(u, v):
        Q = bilinear(u, v)
        J = norm(cross(bilinear(u + 0, v) * 0 + (verts[1] - verts[0]) * (1 - v) + (verts[2] - verts[3]) * v,
                       (verts[3] - verts[0]) * (1 - u) + (verts[2] - verts[1]) * u))
        return f(Q) * J
    return mp.quad(g, [0, 1], [0, 1])


mp.mp.dps = 20  # quadrature at 20 digits, compared at 1e-14
for label, (s, t, h) in {"above, inside": (0.6, 0.4, 0.5), "below, inside": (0.5, 0.5, -0.3),
                         "above, outside": (2.0, -0.5, 0.4), "far below": (-3.0, 4.0, -2.5)}.items():
    P = a0 + mp.mpf(s) * e1 + mp.mpf(t) * e2 + mp.mpf(h) * n
    om_q = quad_over_panel(lambda Q: dot(n, P - Q) / norm(P - Q) ** 3)
    check_num(f"doublet (solid angle), {label}", solid_angle(P, verts), om_q, mp.mpf("1e-14"))
    src_q = quad_over_panel(lambda Q: 1 / norm(P - Q))
    check_num(f"source integral, {label}", source_integral(P, verts, n), src_q, mp.mpf("1e-14"))

# In the panel's plane (z = 0): polar form around P's projection, sum over edges of
# h_k (asinh(t2/h_k) - asinh(t1/h_k)) with h_k the signed edge distance and t the along-edge coordinates.
mp.mp.dps = 30
for label, (s, t) in {"in plane, centroid-like": (0.6, 0.4), "in plane, outside": (1.8, 0.3)}.items():
    P = a0 + mp.mpf(s) * e1 + mp.mpf(t) * e2
    ref = mp.mpf(0)
    for k in range(4):
        a, b = verts[k], verts[(k + 1) % 4]
        tdir = (b - a) / norm(b - a)
        u = cross(tdir, n)
        hk = dot(a - P, u)
        t1, t2 = dot(a - P, tdir), dot(b - P, tdir)
        ref += hk * (mp.asinh(t2 / abs(hk)) - mp.asinh(t1 / abs(hk))) * mp.sign(hk) * mp.sign(hk)
    check_num(f"source integral, {label} (polar form)", source_integral(P, verts, n), ref, mp.mpf("1e-25"))
    check_num(f"doublet, {label}: solid angle 0 in the plane outside, any value is +-2 pi limit inside",
              abs(solid_angle(P + mp.mpf("1e-25") * n, verts)) if label.endswith("outside") else
              solid_angle(P + mp.mpf("1e-25") * n, verts), 0 if label.endswith("outside") else 2 * mp.pi,
              mp.mpf("1e-20"))

# 3. cube [-1, 1]^3 with outward normals: sum of solid angles -4 pi inside, 0 outside
c = [V3(x, y, z) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]
idx = lambda x, y, z: (4 if x > 0 else 0) + (2 if y > 0 else 0) + (1 if z > 0 else 0)
faces = [[idx(1, -1, -1), idx(1, 1, -1), idx(1, 1, 1), idx(1, -1, 1)],    # +x
         [idx(-1, -1, -1), idx(-1, -1, 1), idx(-1, 1, 1), idx(-1, 1, -1)],  # -x
         [idx(-1, 1, -1), idx(-1, 1, 1), idx(1, 1, 1), idx(1, 1, -1)],     # +y
         [idx(-1, -1, -1), idx(1, -1, -1), idx(1, -1, 1), idx(-1, -1, 1)],  # -y
         [idx(-1, -1, 1), idx(1, -1, 1), idx(1, 1, 1), idx(-1, 1, 1)],     # +z
         [idx(-1, -1, -1), idx(-1, 1, -1), idx(1, 1, -1), idx(1, -1, -1)]]  # -z
for label, P, target in (("inside", V3(0.3, -0.2, 0.55), -4 * mp.pi), ("outside", V3(2.5, 0.4, -1.7), 0)):
    tot = sum(solid_angle(P, [c[i] for i in f]) for f in faces)
    check_num(f"closed cube: sum of solid angles {label}", tot, target, mp.mpf("1e-25"))

# 4. sphere
r, th, a, V = sp.symbols("r theta a V", positive=True)
Phi = V * (r + a**3 / (2 * r**2)) * sp.cos(th)
lap = sp.diff(r**2 * sp.diff(Phi, r), r) / r**2 + sp.diff(sp.sin(th) * sp.diff(Phi, th), th) / (r**2 * sp.sin(th))
check("sphere: potential is harmonic", lap)
check("sphere: no normal velocity at r = a", sp.diff(Phi, r).subs(r, a))
u_th = (sp.diff(Phi, th) / r).subs(r, a)
check("sphere: Cp = 1 - (9/4) sin^2(theta)", 1 - u_th**2 / V**2 - (1 - sp.Rational(9, 4) * sp.sin(th) ** 2))
check("sphere: doublet strength = perturbation potential on the surface = (V a/2) cos(theta)",
      (Phi - V * r * sp.cos(th)).subs(r, a) - V * a * sp.cos(th) / 2)

# 5. prolate spheroid, numerically at 30 digits
mp.mp.dps = 30
A_, B_, Vn = mp.mpf(2), mp.mpf("0.5"), mp.mpf(1)
e = mp.sqrt(1 - B_**2 / A_**2)
alpha0 = 2 * (1 - e**2) / e**3 * (mp.atanh(e) - e)
k = alpha0 / (2 - alpha0)
I = lambda lam: mp.quad(lambda s: 1 / ((A_**2 + s) ** mp.mpf(1.5) * (B_**2 + s)), [lam, mp.inf])
check_num("spheroid: closed-form alpha0 = a b^2 I(0) (Lamb's integral)", alpha0, A_ * B_**2 * I(0), mp.mpf("1e-25"))


def lam_of(x, y, z):  # confocal coordinate: x^2/(a^2+l) + (y^2+z^2)/(b^2+l) = 1, largest root
    return mp.findroot(lambda l: x**2 / (A_**2 + l) + (y**2 + z**2) / (B_**2 + l) - 1, (mp.mpf(0), mp.mpf(50)),
                       solver="anderson") if x**2 / A_**2 + (y**2 + z**2) / B_**2 > 1 + mp.mpf("1e-28") else mp.mpf(0)


Cc = k * Vn / I(0)  # so that on the surface phi = C x I(0) = k V x
phi = lambda x, y, z: Cc * x * I(lam_of(x, y, z))
Ptot = lambda x, y, z: Vn * x + phi(x, y, z)
mp.mp.dps = 30
X0 = (mp.mpf("1.3"), mp.mpf("0.9"), mp.mpf("0.4"))
lap = sum(mp.diff(lambda t, i=i: Ptot(*[X0[j] + (t if j == i else 0) for j in range(3)]), 0, 2) for i in range(3))
check_num("spheroid: exterior potential is harmonic (Laplacian at an exterior point)", lap, 0, mp.mpf("1e-12"))
# Normal velocity on the surface: one-sided second-order difference from the fluid side only (the normal derivative
# jumps across the surface by the source strength, so a central difference would be wrong).
for th0 in (mp.mpf("0.7"), mp.mpf("2.2")):
    xs, ys = A_ * mp.cos(th0), B_ * mp.sin(th0)  # surface point in the x-y plane
    nx, ny = xs / A_**2, ys / B_**2
    nn = mp.sqrt(nx**2 + ny**2)
    nx, ny = nx / nn, ny / nn
    h = mp.mpf("1e-9")
    f = [Ptot(xs + j * h * nx, ys + j * h * ny, 0) for j in range(3)]
    dn = (-3 * f[0] + 4 * f[1] - f[2]) / (2 * h)
    check_num(f"spheroid: zero normal velocity on the surface at theta = {th0}", dn, 0, mp.mpf("1e-14"))
# Lambda = 0 on the surface, so there phi = C x I(0) = k V x: the Dirichlet doublet strength is k V x.
xs1 = A_ * mp.cos(mp.mpf("1.2"))
check_num("spheroid: surface perturbation potential = k V x", phi(xs1, B_ * mp.sin(mp.mpf("1.2")), 0), k * Vn * xs1,
          mp.mpf("1e-20"))
ee = sp.symbols("e", positive=True)
alpha_sym = 2 * (1 - ee**2) / ee**3 * (sp.atanh(ee) - ee)
check("spheroid -> sphere: alpha0 -> 2/3, k -> 1/2", sp.limit(alpha_sym, ee, 0) - sp.Rational(2, 3))

# --- Part 2: lifting wing ---
# NACA 00tt with the closed-trailing-edge coefficient: z_t(1) = 0, and the exact section area (mesh volume test).
xs_, tt = sp.symbols("x t", positive=True)
zt = 5 * tt * (sp.Rational(2969, 10000) * sp.sqrt(xs_) - sp.Rational(1260, 10000) * xs_ - sp.Rational(3516, 10000) * xs_**2
               + sp.Rational(2843, 10000) * xs_**3 - sp.Rational(1036, 10000) * xs_**4)
check("NACA 00tt: closed trailing edge, z_t(1) = 0", zt.subs(xs_, 1))
check("NACA 00tt: section area = 40853/60000 t c^2 (= 0.680883 t c^2)", sp.integrate(2 * zt, (xs_, 0, 1)) - sp.Rational(40853, 60000) * tt)
# Wake sign: a doublet sheet mu with normal n equals a vortex ring of circulation mu turning CLOCKWISE about n.
# On the axis of a disk (normal +z): doublet w = d/dz [mu Omega / 4 pi], Omega = 2 pi (1 - z / sqrt(z^2 + R^2));
# Biot-Savart for a ring turning counter-clockwise about +z with circulation G gives w = G R^2 / (2 (z^2 + R^2)^3/2).
zz, RR, mu_, GG, ph = sp.symbols("z R mu G phi", positive=True)
w_doublet = sp.diff(mu_ * 2 * sp.pi * (1 - zz / sp.sqrt(zz**2 + RR**2)) / (4 * sp.pi), zz)
dl = sp.Matrix([-RR * sp.sin(ph), RR * sp.cos(ph), 0])
rr = sp.Matrix([0, 0, zz]) - sp.Matrix([RR * sp.cos(ph), RR * sp.sin(ph), 0])
w_ring = GG / (4 * sp.pi) * sp.integrate(sp.simplify(dl.cross(rr)[2] / (RR**2 + zz**2) ** sp.Rational(3, 2)), (ph, 0, 2 * sp.pi))
check("doublet sheet mu = vortex ring of circulation -mu counter-clockwise (i.e. +mu clockwise) about its normal",
      w_doublet - w_ring.subs(GG, -mu_))
# So a wake strip (normal up, strength mu_w = mu_upper - mu_lower) carries +mu_w along +y on its trailing-edge side:
# Kutta-Joukowski rho V x Gamma = rho U mu_w (x_hat x y_hat) = up, i.e. lift > 0 for mu_w > 0, and it sheds -mu_w at its
# smaller-y edge and +mu_w at the other (the trefftz() convention).

print(f"\n{len(fails)} failure(s)" if fails else "\nall checks passed")
sys.exit(1 if fails else 0)
