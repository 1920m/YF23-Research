"""Gate 0 step 0.1: independent symbolic audit of the trapezoidal-planform formulas.

Derives each formula from the chord law c(y) with SymPy (not copied from a book or
from the C++ code), checks the closed forms the C++ code uses, and prints
30-digit YF-23 reference values for the Catch2 tests.

Run:  .venv\\Scripts\\python.exe scripts\\audit\\00_planform.py
"""
import sympy as sp

y, n = sp.symbols("y n", real=True)
b, S, cr = sp.symbols("b S c_r", positive=True)
tl, tt = sp.symbols("t_LE t_TE", real=True)   # tan(LE sweep), tan(TE sweep); TE sweep < 0 = swept forward
lam = sp.symbols("lambda", nonnegative=True)
x_apex = sp.symbols("x_apex", real=True)

ok = True
def check(name, expr):
    global ok
    good = sp.simplify(expr) == 0
    ok &= good
    print(f"  [{'PASS' if good else 'FAIL'}] {name}")

# Chord law: leading edge x = x_apex + y*tl, trailing edge x = x_apex + c_r + y*tt  (y = 0 .. b/2)
c = cr - y * (tl - tt)

print("Derivations from c(y) = c_r - y (tan L_LE - tan L_TE):")
area = 2 * sp.integrate(c, (y, 0, b / 2))
cr_of_S = sp.solve(sp.Eq(area, S), cr)[0]
check("c_r = S/b + b (t_LE - t_TE)/4", cr_of_S - (S / b + b * (tl - tt) / 4))
check("symmetric +-L: c_r = S/b + (b/2) tan L", cr_of_S.subs(tt, -tl) - (S / b + b * tl / 2))

ct = c.subs(y, b / 2)
lam_expr = ct / cr
check("area = (c_r + c_t) b / 2", area - (cr + ct) * b / 2)
check("AR = b^2/S = 2b / (c_r (1 + lambda))", b**2 / area - 2 * b / (cr * (1 + lam_expr)))

mac = 2 / area * sp.integrate(c**2, (y, 0, b / 2))
mac_closed = sp.Rational(2, 3) * cr * (1 + lam + lam**2) / (1 + lam)
check("MAC = (2/3) c_r (1 + l + l^2)/(1 + l)", mac - mac_closed.subs(lam, lam_expr))

ybar = 2 / area * sp.integrate(y * c, (y, 0, b / 2))
ybar_closed = b / 6 * (1 + 2 * lam) / (1 + lam)
check("y_MAC = (b/6)(1 + 2 l)/(1 + l)", ybar - ybar_closed.subs(lam, lam_expr))
check("chord at y_MAC equals the MAC", c.subs(y, ybar) - mac)

slope_n = sp.diff(y * tl + n * c, y)                     # line at chord fraction n
check("tan L_n = t_LE - n (t_LE - t_TE)", slope_n - (tl - n * (tl - tt)))
check("symmetric +-L: half-chord line unswept", slope_n.subs({tt: -tl, n: sp.Rational(1, 2)}))

print("Limits:")
check("rectangle (l=1): MAC = c_r", mac_closed.subs(lam, 1) - cr)
check("rectangle (l=1): y_MAC = b/4", ybar_closed.subs(lam, 1) - b / 4)
check("pointed tip (l=0): MAC = (2/3) c_r", mac_closed.subs(lam, 0) - sp.Rational(2, 3) * cr)
check("pointed tip (l=0): y_MAC = b/6", ybar_closed.subs(lam, 0) - b / 6)

# YF-23 numbers, 30 significant digits. 950 ft^2 with 1 ft = 0.3048 m exactly.
D = 30
deg = sp.pi / 180
vals = {b: sp.Rational("13.28"), S: 950 * sp.Rational("0.3048")**2,
        tl: sp.tan(40 * deg), tt: sp.tan(-40 * deg), x_apex: sp.Rational("5.91")}
cr_v = cr_of_S.subs(vals)
sub = dict(vals); sub[cr] = cr_v
out = {
    "area_m2": S.subs(vals),
    "root_chord_m": cr_v,
    "tip_chord_m": ct.subs(sub),
    "taper_ratio": lam_expr.subs(sub),
    "aspect_ratio": (b**2 / S).subs(vals),
    "mac_m": mac.subs(sub),
    "mac_y_m": ybar.subs(sub),
    "mac_le_x_m": (x_apex + ybar * tl).subs(sub),
}
print("YF-23 reference values (b = 13.28 m, S = 950 ft^2, LE +40 deg, TE -40 deg, apex x = 5.91 m):")
for k, v in out.items():
    print(f"  {k:14s} = {sp.N(v, D)}")
print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
raise SystemExit(0 if ok else 1)
