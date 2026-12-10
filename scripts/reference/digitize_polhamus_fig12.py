"""Digitize the wind-tunnel points of Polhamus, NASA TN D-3767 (1966), Figure 12 (page 14 of the NTRS PDF).

Steps
1. Calibration, per panel: the labelled grid lines (every 5 deg; every 0.2 in CL) are located at many points along
   their length, and an affine map  x = a0 + a1*alpha + a2*y,  y = b0 + b1*CL + b2*x  is fitted by least squares
   (a2, b2 absorb a small rotation of the scan). The fit residuals give the calibration uncertainty.
2. Points: each marker's rough (alpha, CL) was read by eye from a calibrated overlay; its centre is refined by
   maximizing the outline contrast (circle, or square for Ref. 12 at A = 1). Two markers that overlap another
   marker were read by hand on an enlarged pixel grid instead (flagged, with a larger uncertainty).
3. Uncertainty per point = calibration RMS residual + centring (1 px fitted, 3 px hand-read), in data units.

Usage: python -I digitize_polhamus_fig12.py PAGE14_300DPI.png OUT.json
(page 14 rendered at 300 dpi, e.g. PyMuPDF: fitz.open(pdf)[13].get_pixmap(dpi=300).save(png)).
"""
import json
import sys

import matplotlib.image as mpimg
import numpy as np

# Initial guess of each plot frame on the 300-dpi render: columns of alpha = 0, 25 deg; rows of CL = 0, CL = top.
FRAMES = {
    0.5: dict(l=327, r=1108, b=935, t=319, top=0.8, refs={"o": "Ref. 12 (Tosti, NACA TN 1468)"}),
    0.7: dict(l=322, r=1104, b=1701, t=1083, top=0.8, refs={"o": "Ref. 11 (Fink 1956)"}),
    1.0: dict(l=320, r=1096, b=2618, t=1853, top=1.0, refs={"o": "Ref. 13 (Peckham, R&M 3186)", "s": "Ref. 12 (Tosti, NACA TN 1468)"}),
    1.5: dict(l=1403, r=2186, b=1390, t=317, top=1.4, refs={"o": "Ref. 4 (Bartlett & Vidal 1955)"}),
    2.0: dict(l=1403, r=2179, b=2614, t=1538, top=1.4, refs={"o": "Ref. 4 (Bartlett & Vidal 1955)"}),
}
# Rough positions read by eye (alpha deg, CL, marker 'o' circle / 's' square).
ROUGH = {
    0.5: [(4.1, .077, "o"), (10.1, .228, "o"), (15.0, .378, "o"), (20.0, .577, "o"), (25.0, .702, "o")],
    0.7: [(3.0, .067, "o"), (5.0, .117, "o"), (8.0, .213, "o"), (10.0, .290, "o"), (12.0, .364, "o"),
          (15.0, .481, "o"), (18.0, .585, "o"), (20.0, .686, "o"), (23.0, .783, "o")],
    1.0: [(1.0, .018, "o"), (2.1, .038, "o"), (3.1, .065, "o"), (4.1, .093, "o"), (5.1, .125, "o"), (6.2, .163, "o"),
          (7.2, .190, "o"), (8.2, .230, "o"), (10.2, .305, "o"), (12.5, .382, "o"), (14.4, .462, "o"),
          (16.5, .553, "o"), (18.5, .640, "o"), (20.6, .733, "o"),
          (4.1, .103, "s"), (10.0, .296, "s"), (15.1, .485, "s"), (20.1, .705, "s"), (25.0, .918, "s")],
    1.5: [(0.9, .033, "o"), (1.9, .060, "o"), (2.9, .090, "o"), (6.0, .215, "o"), (9.0, .342, "o"), (12.1, .481, "o"),
          (15.1, .630, "o"), (18.1, .780, "o"), (21.1, .957, "o"), (24.4, 1.078, "o")],
    2.0: [(2.0, .065, "o"), (3.0, .095, "o"), (6.1, .242, "o"), (9.0, .384, "o"), (12.2, .552, "o"), (15.6, .713, "o"),
          (18.5, .880, "o"), (21.5, .982, "o"), (24.6, 1.092, "o")],
}
# Markers overlapping another marker (A = 1, near 10 deg): centre read by hand on the 300-dpi pixel grid.
HAND = {(1.0, 10.2, "o"): (636.5, 2381.0), (1.0, 10.0, "s"): (633.0, 2393.0)}
# A = 1 near 4 deg: circle and square touch; the fitted centres agree with a hand reading to ~1 px, kept but flagged.
TOUCHING = {(1.0, 4.1, "o"), (1.0, 4.1, "s")}


class Calibration:
    """Affine map between data (alpha deg, CL) and pixels (x, y), fitted to the grid lines of one panel."""

    def __init__(self, f):
        self.a = np.array([f["l"], (f["r"] - f["l"]) / 25.0, 0.0])
        self.b = np.array([f["b"], -(f["b"] - f["t"]) / f["top"], 0.0])
        self.top = f["top"]
        self.resid = {}

    def to_px(self, alpha, cl):
        # x - a2 y = a0 + a1 alpha ; -b2 x + y = b0 + b1 cl
        M = np.array([[1.0, -self.a[2]], [-self.b[2], 1.0]])
        return np.linalg.solve(M, [self.a[0] + self.a[1] * alpha, self.b[0] + self.b[1] * cl])

    def to_data(self, x, y):
        return (x - self.a[0] - self.a[2] * y) / self.a[1], (y - self.b[0] - self.b[2] * x) / self.b[1]

    def fit(self, dark, iterations=3, seg=40, half=5):
        H, W = dark.shape
        for _ in range(iterations):
            vx, vy, va = [], [], []  # vertical lines: measured x at row y for known alpha
            for a in range(0, 26, 5):
                y0, y1 = self.to_px(a, self.top)[1], self.to_px(a, 0.0)[1]
                for yc in np.arange(y0 + seg, y1 - seg / 2, seg):
                    xp = self.to_px(a, self.to_data(0, yc)[1])[0]  # predicted x of this line at row yc
                    cols = np.arange(int(round(xp)) - half, int(round(xp)) + half + 1)
                    rows = slice(int(yc - seg / 2), int(yc + seg / 2))
                    prof = dark[rows, np.clip(cols, 0, W - 1)].mean(axis=0)
                    if prof.max() > 0.9:  # a continuous line in this segment (not a gap, text or marker)
                        k = prof > 0.5 * prof.max()
                        vx.append((cols[k] * prof[k]).sum() / prof[k].sum()); vy.append(yc); va.append(a)
            hx, hy, hc = [], [], []
            for k in range(0, int(round(self.top / 0.2)) + 1):
                cl = 0.2 * k
                x0, x1 = self.to_px(0.0, cl)[0], self.to_px(25.0, cl)[0]
                for xc in np.arange(x0 + seg, x1 - seg / 2, seg):
                    yp = self.to_px(self.to_data(xc, 0)[0], cl)[1]
                    rows = np.arange(int(round(yp)) - half, int(round(yp)) + half + 1)
                    cols = slice(int(xc - seg / 2), int(xc + seg / 2))
                    prof = dark[np.clip(rows, 0, H - 1), cols].mean(axis=1)
                    if prof.max() > 0.9:
                        m = prof > 0.5 * prof.max()
                        hy.append((rows[m] * prof[m]).sum() / prof[m].sum()); hx.append(xc); hc.append(cl)
            va, vx, vy = map(np.array, (va, vx, vy))
            hc, hx, hy = map(np.array, (hc, hx, hy))
            self.a = np.linalg.lstsq(np.c_[np.ones_like(va), va, vy], vx, rcond=None)[0]
            self.b = np.linalg.lstsq(np.c_[np.ones_like(hc), hc, hx], hy, rcond=None)[0]
        rx = vx - np.c_[np.ones_like(va), va, vy] @ self.a
        ry = hy - np.c_[np.ones_like(hc), hc, hx] @ self.b
        self.resid = {"n_vertical": int(len(rx)), "n_horizontal": int(len(ry)),
                      "rms_x_px": float(np.sqrt(np.mean(rx ** 2))), "max_x_px": float(np.abs(rx).max()),
                      "rms_y_px": float(np.sqrt(np.mean(ry ** 2))), "max_y_px": float(np.abs(ry).max()),
                      "rotation_deg": float(np.degrees(np.arctan(self.a[2]))),
                      "skew_deg": float(np.degrees(np.arctan(self.b[2])))}
        return self


def outline(shape, r, n=96):
    """Sample points on a circle of radius r or a square of half-side r."""
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    if shape == "o":
        return r * np.cos(t), r * np.sin(t)
    s = np.linspace(-r, r, n // 4, endpoint=False)
    return (np.concatenate([s, np.full_like(s, r), -s, np.full_like(s, -r)]),
            np.concatenate([np.full_like(s, -r), s, np.full_like(s, r), -s]))


def _sample(dark, x, y, ox, oy):
    H, W = dark.shape
    xs = np.clip(np.round(x + ox).astype(int), 0, W - 1)
    ys = np.clip(np.round(y + oy).astype(int), 0, H - 1)
    return dark[ys, xs]


def refine(dark, x0, y0, shape, search=12):
    """Marker centre: maximize outline contrast = mean darkness on the outline minus the mean darkness of the
    outlines 3 px inside and 3 px outside. A straight line crossing the marker darkens all three about equally, so
    grid lines and the theory curve largely cancel. Searched on a 0.5 px grid; near-ties (within 0.02) averaged."""
    cands = []
    steps = np.arange(-search, search + 0.25, 0.5)
    for r in np.arange(6.0, 11.01, 0.5):
        on, inn, out = outline(shape, r), outline(shape, r - 3.0), outline(shape, r + 3.0)
        for dy in steps:
            for dx in steps:
                x, y = x0 + dx, y0 + dy
                sc = (_sample(dark, x, y, *on).mean()
                      - 0.5 * (_sample(dark, x, y, *inn).mean() + _sample(dark, x, y, *out).mean()))
                cands.append((sc, x, y, r))
    cands = np.array(cands)
    top = cands[:, 0].max()
    sel = cands[cands[:, 0] >= top - 0.02]
    return float(top), float(sel[:, 1].mean()), float(sel[:, 2].mean()), float(sel[:, 3].mean())


def theory_lines(dark, cal, Kp0, Kv0, exclude_px, alphas=(20.0, 24.0), half_deg=0.4, window_px=12):
    """Polhamus's own constants from his plotted theory lines, read locally near the given angles (where the lines
    are steep and Kp, Kv matter most). In each column within +-half_deg of an angle, take the line-like dark runs
    (<= 5 px tall) within +-window_px of the start curve; each run gives an implied constant: dashed line (eq. 5)
    Kp = CL/(sin a cos^2 a); solid line (eq. 15, same Kp) Kv = (CL - Kp sin a cos^2 a)/(cos a sin^2 a). The median
    over columns is robust to grid lines and stray marks. Returns per-angle medians, their spread and the columns."""
    H, W = dark.shape

    def runs_near(x, yp):
        rows = np.arange(int(yp) - window_px, int(yp) + window_px + 1)
        col = dark[np.clip(rows, 0, H - 1), x] > 0.5
        out, start = [], None
        for i, v in enumerate(col):
            if v and start is None:
                start = i
            if (not v or i == len(col) - 1) and start is not None:
                end = i if not v else i + 1
                if end - start <= 5:
                    out.append((rows[start] + rows[end - 1]) / 2.0)
                start = None
        return out

    def implied(fun_y, fun_k, a0):
        vals, cols = [], []
        x0, x1 = cal.to_px(a0 - half_deg, 0.0)[0], cal.to_px(a0 + half_deg, 0.0)[0]
        for x in range(int(x0), int(x1) + 1):
            ad = cal.to_data(x, cal.to_px(a0, 0.0)[1])[0]
            yp = cal.to_px(ad, fun_y(np.radians(ad)))[1]
            if not np.isfinite(yp):
                continue
            if any(np.hypot(x - mx, yp - my) < 14 for mx, my in exclude_px):
                continue
            rs = runs_near(x, yp)
            if rs:
                yc = min(rs, key=lambda r: abs(r - yp))
                ad, cl = cal.to_data(x, yc)
                vals.append(fun_k(np.radians(ad), cl)); cols.append([int(x), float(yc)])
        v = np.array(vals)
        med = float(np.median(v)) if len(v) >= 5 else float("nan")  # too few columns: line absent (e.g. off the plot)
        mad = float(1.4826 * np.median(np.abs(v - med))) if len(v) else float("nan")
        return {"alpha_deg": a0, "median": med, "robust_sd": mad, "n_columns": int(len(v)), "columns_px": cols}

    out = {"dashed_Kp": [], "solid_Kv": []}
    for a0 in alphas:
        out["dashed_Kp"].append(implied(lambda a: Kp0 * np.sin(a) * np.cos(a) ** 2,
                                        lambda a, cl: cl / (np.sin(a) * np.cos(a) ** 2), a0))
    Kp = float(np.nanmedian([r["median"] for r in out["dashed_Kp"]]))
    for a0 in alphas:
        out["solid_Kv"].append(implied(lambda a: Kp * np.sin(a) * np.cos(a) ** 2 + Kv0 * np.cos(a) * np.sin(a) ** 2,
                                       lambda a, cl: (cl - Kp * np.sin(a) * np.cos(a) ** 2) / (np.cos(a) * np.sin(a) ** 2), a0))
    out["Kp"] = Kp
    out["Kv"] = float(np.nanmedian([r["median"] for r in out["solid_Kv"]]))
    # how consistently the drawn line follows one constant: half the spread between the angles
    out["u_Kp_angles"] = float(0.5 * (np.nanmax([r["median"] for r in out["dashed_Kp"]]) - np.nanmin([r["median"] for r in out["dashed_Kp"]])))
    out["u_Kv_angles"] = float(0.5 * (np.nanmax([r["median"] for r in out["solid_Kv"]]) - np.nanmin([r["median"] for r in out["solid_Kv"]])))
    return out


def main(png, out_json):
    img = mpimg.imread(png)
    g = img[..., :3].mean(axis=2) if img.ndim == 3 else img
    dark = (g < 0.55).astype(float)
    result = {
        "source": "E. C. Polhamus, 'A concept of the vortex lift of sharp-edge delta wings based on a leading-edge-suction "
                  "analogy', NASA TN D-3767, Dec. 1966, Figure 12 (NTRS 19670003842, PDF page 14).",
        "what": "Total lift coefficient CL vs angle of attack for sharp-edge flat delta wings at low speed, measured in "
                "wind tunnels (refs. 4, 11, 12, 13 of TN D-3767) as re-plotted by Polhamus; digitized from the scan.",
        "method": "affine calibration fitted to the labelled grid lines; marker centres refined by outline contrast on "
                  "the 300-dpi render (PyMuPDF 1.28 / MuPDF 1.29); overlapping markers read by hand.",
        "uncertainty": "u = calibration RMS residual + centring (1 px fitted, 3 px hand-read or touching), per axis. "
                       "Digitization only: the experiments' own errors are not stated in TN D-3767.",
        "wings": [],
    }
    for A, f in FRAMES.items():
        cal = Calibration(f).fit(dark)
        px_deg, px_cl = cal.a[1], -cal.b[1]
        pts = []
        for a, cl, shape in ROUGH[A]:
            key = (A, a, shape)
            if key in HAND:
                x, y = HAND[key]
                how, centring_px, size = "hand", 3.0, None
            else:
                x0, y0 = cal.to_px(a, cl)
                _, x, y, size = refine(dark, x0, y0, shape)
                how, centring_px = ("fit, touching another marker", 3.0) if key in TOUCHING else ("fit", 1.0)
            aa, cc = cal.to_data(x, y)
            ua = (cal.resid["rms_x_px"] + centring_px) / px_deg
            uc = (cal.resid["rms_y_px"] + centring_px) / px_cl
            pts.append({"alpha_deg": round(float(aa), 3), "CL": round(float(cc), 4),
                        "u_alpha_deg": round(float(ua), 3), "u_CL": round(float(uc), 4),
                        "source_ref": f["refs"][shape], "marker": "circle" if shape == "o" else "square",
                        "centre": how, "px": [round(float(x), 1), round(float(y), 1)],
                        **({"marker_size_px": round(size, 1)} if size else {})})
        pts.sort(key=lambda p: (p["source_ref"], p["alpha_deg"]))
        # Polhamus's own theory lines: start from rough values read by eye on the overlays; the reading must not
        # depend on the start (rerun from -1.5 % and +1.5 %, about the eye-reading error; spread added to u).
        Kp_eye = {0.5: 0.73, 0.7: 0.99, 1.0: 1.33, 1.5: 1.80, 2.0: 2.20}[A]
        marks = [tuple(p["px"]) for p in pts]
        runs = [theory_lines(dark, cal, f * Kp_eye, f * 3.2, marks) for f in (0.985, 1.0, 1.015)]
        theory = runs[1]
        theory["start_spread_Kp"] = float(np.nanmax([r["Kp"] for r in runs]) - np.nanmin([r["Kp"] for r in runs]))
        theory["start_spread_Kv"] = float(np.nanmax([r["Kv"] for r in runs]) - np.nanmin([r["Kv"] for r in runs]))
        # floor from the calibration: (rms + 1 px) in CL at 20 deg, plus Kp's error carried into Kv (dKv/dKp ~ -3)
        a20 = np.radians(20.0)
        dcl = (cal.resid["rms_y_px"] + 1.0) / (-cal.b[1])
        u_Kp_cal = dcl / (np.sin(a20) * np.cos(a20) ** 2)
        theory["u_Kp"] = float(max(theory["u_Kp_angles"], 0.5 * theory["start_spread_Kp"], u_Kp_cal))
        u_Kv_cal = dcl / (np.cos(a20) * np.sin(a20) ** 2) + 3.0 * theory["u_Kp"]
        theory["u_Kv"] = float(max(theory["u_Kv_angles"], 0.5 * theory["start_spread_Kv"], u_Kv_cal))
        result["wings"].append({"aspect_ratio": A, "le_sweep_deg": round(float(np.degrees(np.arctan(4.0 / A))), 3),
                                "calibration": {"px_per_deg": float(px_deg), "px_per_CL": float(px_cl), **cal.resid},
                                "polhamus_theory_fit": theory, "points": pts})
        r = cal.resid
        print(f"A = {A}: {len(pts)} points; calibration from {r['n_vertical']} + {r['n_horizontal']} grid samples, "
              f"rms {r['rms_x_px']:.2f}/{r['rms_y_px']:.2f} px, max {r['max_x_px']:.1f}/{r['max_y_px']:.1f} px, "
              f"rotation {r['rotation_deg']:+.3f} deg, skew {r['skew_deg']:+.3f} deg")
        print(f"    Polhamus theory lines: Kp {theory['Kp']:.4f} "
              + " ".join(f"[{r['alpha_deg']:.0f} deg: {r['median']:.4f} sd {r['robust_sd']:.4f} n {r['n_columns']}]" for r in theory["dashed_Kp"])
              + f"  Kv {theory['Kv']:.4f} "
              + " ".join(f"[{r['alpha_deg']:.0f} deg: {r['median']:.4f} sd {r['robust_sd']:.4f} n {r['n_columns']}]" for r in theory["solid_Kv"])
              + f"  start spread {theory['start_spread_Kp']:.4f} / {theory['start_spread_Kv']:.4f}"
              + f"  =>  Kp {theory['Kp']:.3f} +- {theory['u_Kp']:.3f}, Kv {theory['Kv']:.3f} +- {theory['u_Kv']:.3f}")
        for p in pts:
            print(f"    a {p['alpha_deg']:7.3f} +- {p['u_alpha_deg']:.3f}   CL {p['CL']:.4f} +- {p['u_CL']:.4f}"
                  f"   {p['marker']:6s} {p['centre']}")
    def no_nan(o):  # strict JSON: a missing reading is null, never NaN
        if isinstance(o, float) and not np.isfinite(o):
            return None
        if isinstance(o, dict):
            return {k: no_nan(v) for k, v in o.items()}
        if isinstance(o, list):
            return [no_nan(v) for v in o]
        return o

    with open(out_json, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(no_nan(result), fh, indent=1, allow_nan=False)
    print("wrote", out_json)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
