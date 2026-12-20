"""Resonances in spectra: peak / dip finding with position, prominence, width and quality factor, and refinement of
one resonance by repeated finer wavelength sweeps around it.

Width is the full width at half prominence (half way between the extremum and the higher of its two bases), the
usual definition for peaks on a background; for a Lorentzian on a flat background it is the Lorentzian FWHM and
Q = lambda / FWHM. Asymmetric (Fano) lines get the same definition. The web page has the same finder
(web/ui/resonance.js) for spectra already on screen.
"""
import numpy as np


def _cross(x, yy, i, j_end, step, level):
    """Wavelength where yy falls below `level` walking from the extremum i towards j_end (linear interpolation)."""
    j = i
    while j != j_end:
        k = j + step
        if yy[k] < level:
            t = (yy[j] - level) / (yy[j] - yy[k])
            return x[j] + t * (x[k] - x[j])
        j = k
    return None


def find_peaks(x, y, sign=1, min_prom=0.01, max_n=8):
    """Peaks (sign = +1) or dips (sign = -1) of y(x), most prominent first.
    Returns [{lam, value, prom, fwhm, Q, n_in}] (fwhm / Q None when a half-prominence crossing is outside the data;
    n_in = samples inside the width, under ~4 means the sweep does not resolve the line)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x)
    x, y = x[o], y[o]
    yy = sign * y
    n, out = len(x), []
    for i in range(1, n - 1):
        if not (yy[i] > yy[i - 1] and yy[i] >= yy[i + 1]):
            continue
        # bases: the lowest point on each side before the curve rises above this extremum
        j, lb = i, yy[i]
        while j > 0 and yy[j - 1] <= yy[i]:
            j -= 1
            lb = min(lb, yy[j])
        jl = j
        j, rb = i, yy[i]
        while j < n - 1 and yy[j + 1] <= yy[i]:
            j += 1
            rb = min(rb, yy[j])
        jr = j
        prom = yy[i] - max(lb, rb)
        if prom < min_prom:
            continue
        # position: vertex of the parabola through the three samples
        c = np.polyfit(x[i - 1:i + 2] - x[i], yy[i - 1:i + 2], 2)
        xp = x[i] - c[1] / (2 * c[0]) if c[0] < 0 else x[i]
        xp = min(max(xp, x[i - 1]), x[i + 1])
        top = max(yy[i], np.polyval(c, xp - x[i]))
        level = yy[i] - prom / 2
        a, b = _cross(x, yy, i, jl, -1, level), _cross(x, yy, i, jr, 1, level)
        fwhm = b - a if a is not None and b is not None else None
        out.append({'lam': float(xp), 'value': float(sign * top), 'prom': float(prom), 'fwhm': fwhm and float(fwhm),
                    'Q': float(xp / fwhm) if fwhm else None,
                    'n_in': int(((x >= a) & (x <= b)).sum()) if fwhm else 0, 'sign': sign})
    out.sort(key=lambda p: -p['prom'])
    return out[:max_n]


def refine(evaluate, lam0, w, sign=1, lam_min=None, lam_max=None, rounds=8, n=15, cancelled=lambda: False, seed=None):
    """Zooms in on the resonance near lam0: sweeps n wavelengths over lam0 +- w, finds the extremum nearest lam0,
    and repeats over +- 3 widths of it until the line holds at least 8 samples and its width and height stay within
    1% from one round to the next (the top must be sampled before the height is right). evaluate(lams) -> values.
    All samples are kept, so the bases (background) come from the wider early sweeps; seed = (lams, values) of the
    spectrum the line was found in gives the bases of a line wider than the window."""
    lo = -np.inf if lam_min is None else lam_min
    hi = np.inf if lam_max is None else lam_max
    pts, pk, it = {}, None, 0
    if seed is not None:
        pts.update({round(float(a), 6): float(b) for a, b in zip(*seed)})
    start, w0 = lam0, w           # the window never grows past the first one: another, stronger line must not win
    for it in range(1, rounds + 1):
        grid = np.linspace(max(lo, lam0 - w), min(hi, lam0 + w), n)
        new = [float(v) for v in grid if round(float(v), 6) not in pts]
        for v, yv in zip(new, evaluate(new)):
            pts[round(v, 6)] = float(yv)
        if cancelled():
            break
        x = np.array(sorted(pts))
        y = np.array([pts[k] for k in x])
        near = [p for p in find_peaks(x, y, sign, min_prom=0.0, max_n=10 ** 6) if abs(p['lam'] - lam0) <= w and abs(p['lam'] - start) <= w0]
        if not near:
            break
        # the most prominent of those inside the window (a noise wiggle next to the line must not win)
        prev, pk = pk, max(near, key=lambda p: p['prom'])
        if (pk['fwhm'] and pk['n_in'] >= 8 and prev and prev['fwhm'] and abs(pk['fwhm'] / prev['fwhm'] - 1) < 0.01
                and abs(pk['prom'] / prev['prom'] - 1) < 0.01):
            break
        lam0 = pk['lam']
        w = min(w0, 3 * pk['fwhm'] if pk['fwhm'] else w / 2)
    x = np.array(sorted(pts))
    return {'peak': pk, 'lams': x.tolist(), 'values': [pts[k] for k in x], 'rounds': it}


def value(row, qty='A', pol='avg'):
    """One number of a spectrum row (analysis.quick output): R, T, R0 or absorption A = 1 - R - T, per polarization."""
    ix = {'s': [0], 'p': [1]}.get(pol, [0, 1])
    R, T = np.asarray(row['R'])[ix], np.asarray(row['T'])[ix]
    v = {'R': R, 'T': T, 'R0': np.asarray(row['R0'])[ix], 'A': 1 - R - T}[qty]
    return float(v.mean())
