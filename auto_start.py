# -*- coding: utf-8 -*-
"""
auto_start.py

Automatic starting values for hyperfine fits, without any user guesses.

1. Find the peaks in the binned spectrum.
2. Line positions are linear in (centroid, A_l, A_u, B_l, B_u). Assign the
   strongest observed peaks to predicted lines in every possible way; each
   assignment gives one exact set of values, scored against all peaks
   (assignment_search). A known A_u/A_l ratio removes one unknown.
   When there are too few clear peaks for that, a grid search over A and B is
   used instead (pattern_search).
3. Fit the best candidates with SATLAS2 in stages (first only centroid, widths and
   scale; then A and B), and rank the fits by chi-square.

Returning several ranked solutions, not one, lets the user see when a spectrum is
ambiguous. Nothing here imports tkinter.

Isomers: fit the strongest state first, then call second_state(). It searches the
spectrum with the first state's fitted lines subtracted (auto_fit with other_state),
and also starts from copies of the first state with A and the centroid nudged, which
finds a second state whose lines almost all overlap the first. Every start is refined
by a joint fit of both states, and the joint fits are ranked by chi-square.
"""

import itertools
import math
from dataclasses import dataclass, field

import numpy as np
from scipy.signal import find_peaks, peak_widths

import hfs_fitting

PARAMS = ("Al", "Au", "Bl", "Bu")


# ---------------------------------------------------------------- angular momentum

def _fact(x):
    return math.factorial(int(round(x)))


def _triangle(a, b, c):
    return abs(a - b) <= c <= a + b and abs((a + b + c) - round(a + b + c)) < 1e-9


def _delta(a, b, c):
    return math.sqrt(_fact(a + b - c) * _fact(a - b + c) * _fact(-a + b + c) / _fact(a + b + c + 1))


def wigner_6j(j1, j2, j3, j4, j5, j6):
    """Wigner 6j symbol {j1 j2 j3; j4 j5 j6} from the Racah formula."""
    if not (_triangle(j1, j2, j3) and _triangle(j1, j5, j6) and _triangle(j4, j2, j6) and _triangle(j4, j5, j3)):
        return 0.0
    a = [j1 + j2 + j3, j1 + j5 + j6, j4 + j2 + j6, j4 + j5 + j3]
    b = [j1 + j2 + j4 + j5, j2 + j3 + j5 + j6, j3 + j1 + j6 + j4]
    total = 0.0
    for t in range(int(round(max(a))), int(round(min(b))) + 1):
        den = 1
        for ai in a:
            den *= _fact(t - ai)
        for bi in b:
            den *= _fact(bi - t)
        total += (-1) ** t * _fact(t + 1) / den
    return _delta(j1, j2, j3) * _delta(j1, j5, j6) * _delta(j4, j2, j6) * _delta(j4, j5, j3) * total


def _f_values(I, J):
    values, F = [], abs(I - J)
    while F <= I + J + 1e-9:
        values.append(F)
        F += 1
    return values


def _level_coefficients(I, J, F):
    """Coefficients of A and B in the hyperfine energy of level F."""
    K = F * (F + 1) - I * (I + 1) - J * (J + 1)
    a = K / 2
    if I < 1 or J < 1:
        b = 0.0
    else:
        b = (0.75 * K * (K + 1) - I * (I + 1) * J * (J + 1)) / (2 * I * (2 * I - 1) * J * (2 * J - 1))
    return a, b


@dataclass
class LinePattern:
    """Allowed lines for I, J_l -> J_u.

    position = centroid + coef @ (Al, Au, Bl, Bu); strength = Racah intensity (max 1).
    """
    F: list
    coef: np.ndarray       # (n_lines, 4)
    strength: np.ndarray   # (n_lines,)


def line_pattern(I, J_l, J_u):
    F, coef, strength = [], [], []
    for Fl in _f_values(I, J_l):
        for Fu in _f_values(I, J_u):
            if abs(Fu - Fl) > 1 or (Fu == 0 and Fl == 0):
                continue
            s = (2 * Fl + 1) * (2 * Fu + 1) * wigner_6j(Fu, Fl, 1, J_l, J_u, I) ** 2
            if s <= 1e-12:
                continue
            al, bl = _level_coefficients(I, J_l, Fl)
            au, bu = _level_coefficients(I, J_u, Fu)
            F.append((Fl, Fu))
            coef.append((-al, au, -bl, bu))
            strength.append(s)
    if not F:
        raise ValueError(f"No allowed lines for I={I}, J={J_l}->{J_u}")
    strength = np.array(strength)
    return LinePattern(F, np.array(coef), strength / strength.max())


# ---------------------------------------------------------------- peak finding

def estimate_fwhm(x, y, yerr):
    """Typical peak FWHM (in x units) from the clear peaks, or None."""
    noise = float(np.median(yerr))
    idx, _ = find_peaks(y, prominence=max(4 * noise, 0.05 * (np.max(y) - np.median(y))))
    if idx.size == 0:
        return None
    widths = peak_widths(y, idx, rel_height=0.5)[0] * float(np.median(np.diff(x)))
    return float(np.median(widths))


def _quick_chi2(V, pattern, x, y, yerr, fwhm, chunk=500):
    """Chi-square of a Gaussian-line model with Racah strengths, best linear scale and background."""
    sig = fwhm / 2.355
    wgt = 1.0 / np.maximum(yerr, 1e-12) ** 2
    out = np.empty(len(V))
    for s0 in range(0, len(V), chunk):
        v = V[s0:s0 + chunk]
        pos = v[:, 4:5] + v[:, :4] @ pattern.coef.T                             # (n, lines)
        g = (pattern.strength[None, None, :] *
             np.exp(-0.5 * ((x[None, :, None] - pos[:, None, :]) / sig) ** 2)).sum(-1)  # (n, x)
        # weighted least squares for y = a*g + b, per candidate
        Sw, Sg, Sgg = wgt.sum(), (wgt * g).sum(1), (wgt * g * g).sum(1)
        Sy, Sgy = (wgt * y).sum(), (wgt * g * y).sum(1)
        det = Sw * Sgg - Sg ** 2
        a = np.where(det > 0, (Sw * Sgy - Sg * Sy) / np.where(det > 0, det, 1), 0)
        a = np.maximum(a, 0)
        b = (Sy - a * Sg) / Sw
        out[s0:s0 + chunk] = (wgt * (y[None, :] - a[:, None] * g - b[:, None]) ** 2).sum(1)
    return out


def find_spectrum_peaks(x, y, yerr, max_peaks=8):
    """Peaks clearly above noise, strongest first. Returns (positions, relative heights)."""
    noise = float(np.median(yerr))
    prominence = max(4 * noise, 0.05 * (np.max(y) - np.median(y)))
    idx, props = find_peaks(y, prominence=prominence)
    if idx.size == 0:
        raise RuntimeError("No clear peaks found in the spectrum")
    order = np.argsort(props["prominences"])[::-1][:max_peaks]
    heights = props["prominences"][order]
    return x[idx][order], heights / heights.max()


# ---------------------------------------------------------------- pattern search

@dataclass
class Candidate:
    score: float
    values: dict           # Al, Au, Bl, Bu, centroid


def _score_grid(G, pattern, peaks, heights, x_range, sigma, n_align):
    """Score every (grid point, centroid) pair. G: (n, 4) values of Al, Au, Bl, Bu."""
    d = G @ pattern.coef.T                                             # (n, lines): shift from centroid
    C = (peaks[None, :n_align, None] - d[:, None, :]).reshape(len(G), -1)
    pos = C[:, :, None] + d[:, None, :]                                # (n, cands, lines)
    match = np.exp(-0.5 * ((peaks[None, None, :, None] - pos[:, :, None, :]) / sigma) ** 2)
    explained_obs = (heights[None, None, :] * match.max(-1)).sum(-1)   # observed peaks that a line explains
    inside = (pos > x_range[0]) & (pos < x_range[1])
    w = pattern.strength[None, None, :]
    missing = (w * (1 - match.max(2)) * inside).sum(-1)                # predicted lines with no peak
    outside = (w * ~inside).sum(-1)                                    # lines outside the scan
    return explained_obs - 0.5 * missing - 2.0 * outside, C


def _score_solutions(V, pattern, peaks, heights, x_range, sigma):
    """Score full solutions V: (n, 5) columns Al, Au, Bl, Bu, centroid."""
    pos = V[:, 4:5] + V[:, :4] @ pattern.coef.T                        # (n, lines)
    match = np.exp(-0.5 * ((peaks[None, :, None] - pos[:, None, :]) / sigma) ** 2)  # (n, peaks, lines)
    explained_obs = (heights[None, :] * match.max(-1)).sum(-1)
    inside = (pos > x_range[0]) & (pos < x_range[1])
    w = pattern.strength[None, :]
    missing = (w * (1 - match.max(1)) * inside).sum(-1)
    outside = (w * ~inside).sum(-1)
    # Lines outside the scan are allowed (scans are often cut), so they cost little.
    return explained_obs - 0.5 * missing - 0.3 * outside


def assignment_search(x, y, yerr, I, J_l, J_u, fixed=None, top=8, fwhm=None, max_peaks=None, chunk=200000,
                      A_ratio=None, exclude=None):
    """Exact solutions from assigning observed peaks to predicted lines.

    Line positions are linear in (centroid, Al, Au, Bl, Bu). Assigning k observed peaks
    to k different lines, with k the number of free parameters, gives one exact solution
    per assignment. Every assignment of the strongest peaks is tried (vectorised) and the
    solutions are scored against all peaks. There is no grid, so no resolution to miss.
    """
    fixed = fixed or {}
    x = np.asarray(x, float)
    pattern = line_pattern(I, J_l, J_u)
    span = float(np.ptp(x))
    step = float(np.median(np.diff(np.sort(x))))
    fwhm = fwhm or estimate_fwhm(x, y, yerr) or max(span / 100, 3 * step)
    sigma = 1.5 * fwhm / 2.355
    peaks, heights = find_spectrum_peaks(x, y, yerr, max_peaks=20)
    if exclude is not None and len(exclude):
        # Ignore peaks sitting on lines already explained by another state.
        keep = np.min(np.abs(peaks[:, None] - np.asarray(exclude)[None, :]), axis=1) > 1.5 * fwhm
        if not keep.any():
            raise RuntimeError("No peaks left after removing the other state's lines")
        peaks, heights = peaks[keep], heights[keep] / heights[keep].max()
    peaks, heights = peaks[:8], heights[:8]
    coef = pattern.coef.copy()
    if A_ratio is not None:
        # A_u = A_ratio * A_l: one unknown instead of two.
        coef[:, 0] += A_ratio * coef[:, 1]
        coef[:, 1] = 0.0
    free = [k for k, name in enumerate(PARAMS)
            if name not in fixed and np.ptp(coef[:, k]) > 1e-9]
    fixed_vec = np.array([float(fixed.get(name, 0.0)) for name in PARAMS])
    k = len(free) + 1
    n_lines = len(pattern.F)
    if len(peaks) < k or n_lines < k:
        raise RuntimeError(f"{len(peaks)} clear peaks for {k} unknowns: fix some parameters (for example A_u/A_l) and try again")
    n_use = min(len(peaks), max_peaks or k + 2)
    perms = np.array(list(itertools.permutations(range(n_lines), k)))       # (P, k)
    rows = np.concatenate([np.ones((n_lines, 1)), coef[:, free]], 1)          # (lines, k)
    shift_fixed = coef @ fixed_vec                                    # (lines,)
    x_range = (x.min(), x.max())
    found = []
    for subset in itertools.combinations(range(n_use), k):
        p_sub = peaks[list(subset)]
        for s0 in range(0, len(perms), chunk):
            pm = perms[s0:s0 + chunk]
            M = rows[pm]                                                      # (P, k, k)
            rhs = p_sub[None, :] - shift_fixed[pm]                            # (P, k)
            det = np.linalg.det(M)
            ok = np.abs(det) > 1e-9
            if not ok.any():
                continue
            theta = np.linalg.solve(M[ok], rhs[ok][..., None])[..., 0]        # (n, k): centroid, free...
            V = np.tile(np.append(fixed_vec, 0.0), (len(theta), 1))
            V[:, 4] = theta[:, 0]
            V[:, free] = theta[:, 1:]
            if A_ratio is not None:
                V[:, 1] = A_ratio * V[:, 0]
            sane = np.all(np.abs(V[:, :4]) < 10 * span, axis=1)
            if not sane.any():
                continue
            V = V[sane]
            sc = _score_solutions(V, pattern, peaks, heights, x_range, sigma)
            best = np.argsort(sc)[::-1][:400]
            found += [(float(sc[i]), V[i]) for i in best]
    found.sort(key=lambda r: -r[0])
    # Re-rank the most promising pattern matches by a quick chi-square against the data.
    shortlist = found[:3000]
    by_chi2 = []
    if shortlist:
        V = np.array([v for _, v in shortlist])
        chi = _quick_chi2(V, pattern, x, np.asarray(y, float), np.asarray(yerr, float), fwhm)
        by_chi2 = [(-float(c), v) for c, (_, v) in sorted(zip(chi, shortlist), key=lambda t: t[0])]

    def distinct(ranked, out, limit):
        added = 0
        for score, v in ranked:
            vals = dict(zip(PARAMS, map(float, v[:4])), centroid=float(v[4]))
            if all(abs(vals["centroid"] - o.values["centroid"]) > fwhm / 2
                   or max(abs(vals[p] - o.values[p]) for p in PARAMS) > fwhm / 4 for o in out):
                out.append(Candidate(score, vals))
                added += 1
            if added >= limit:
                break

    # Two rankings, because each misses cases the other catches: the pattern score is
    # robust to odd line shapes, the quick chi-square to lines outside the scan or blended.
    out = []
    distinct(found, out, top)
    distinct(by_chi2, out, top)
    return out, pattern, (peaks, heights)


def _axis(coef_column, span, n, fixed):
    if fixed is not None:
        return np.array([float(fixed)])
    r = np.ptp(coef_column)
    if r < 1e-9:
        return np.array([0.0])
    return np.linspace(-span / r, span / r, n)


def pattern_search(x, y, yerr, I, J_l, J_u, fixed=None, n_coarse=(61, 11), top=8, fwhm=None,
                   n_align=2, chunk=3000):
    """Grid search for (Al, Au, Bl, Bu, centroid). `fixed` pins any of Al, Au, Bl, Bu to a value."""
    fixed = fixed or {}
    x = np.asarray(x, float)
    peaks, heights = find_spectrum_peaks(x, y, yerr)
    pattern = line_pattern(I, J_l, J_u)
    span = float(np.ptp(x))
    step = float(np.median(np.diff(np.sort(x))))
    fwhm = fwhm or max(span / 100, 3 * step)
    sigma = 1.5 * fwhm / 2.355
    n_a, n_b = n_coarse
    axes = [_axis(pattern.coef[:, k], span, n_a if k < 2 else n_b, fixed.get(name))
            for k, name in enumerate(PARAMS)]
    x_range = (x.min(), x.max())

    def best_of(G, keep):
        found = []
        for s in range(0, len(G), chunk):
            g = G[s:s + chunk]
            sc, C = _score_grid(g, pattern, peaks, heights, x_range, sigma, n_align)
            flat = np.argsort(sc, axis=None)[::-1][:keep]
            gi, ci = np.unravel_index(flat, sc.shape)
            found += [(sc[a, b], g[a], C[a, b]) for a, b in zip(gi, ci)]
        found.sort(key=lambda r: -r[0])
        return found

    G = np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 4)
    coarse = best_of(G, 40)

    # Refine around the best coarse points on a 5x finer local grid.
    steps = [(a[1] - a[0]) if len(a) > 1 else 0.0 for a in axes]
    refined = []
    seen = 0
    for score, g, c in coarse:
        if seen >= 3 * top:
            break
        seen += 1
        local = [np.array([g[k]]) if steps[k] == 0 else g[k] + np.linspace(-steps[k], steps[k], 11)
                 for k in range(4)]
        L = np.stack(np.meshgrid(*local, indexing="ij"), -1).reshape(-1, 4)
        refined += best_of(L, 3)
    refined.sort(key=lambda r: -r[0])

    out = []
    for score, g, c in refined:
        vals = dict(zip(PARAMS, map(float, g)), centroid=float(c))
        if all(abs(vals["centroid"] - o.values["centroid"]) > fwhm / 2
               or max(abs(vals[p] - o.values[p]) for p in ("Al", "Au")) > fwhm / 4 for o in out):
            out.append(Candidate(float(score), vals))
        if len(out) >= top:
            break
    return out, pattern, (peaks, heights)


MIN_SCAN_POINTS = 20  # fewer distinct frequencies than this cannot hold a hyperfine pattern


# ---------------------------------------------------------------- staged fits

@dataclass
class Solution:
    redchi: float
    chisqr: float
    values: dict
    uncertainties: dict
    uncertainties_ok: bool
    intensities: str
    start: dict = field(default_factory=dict)
    shape: dict = field(default_factory=dict)  # fitted line-shape parameters, e.g. {"Saturation": 2.1}
    other: dict = field(default_factory=dict)  # second_state(): the first state's values in the joint fit
    scale: float = 0.0       # fitted scale, line width (Gaussian + Lorentzian FWHM) and background
    fwhm: float = 0.0
    background: float = 0.0


def _params_dict(I, J_l, J_u, values, scale, fwhm, intensities, shape=None):
    return dict(I=I, J_l=J_l, J_u=J_u, A_l=values["Al"], A_u=values["Au"], B_l=values["Bl"], B_u=values["Bu"],
                df=values["centroid"], scale=scale, FWHMg=fwhm, FWHMl=fwhm / 5, intensities=intensities,
                saturation=(shape or {}).get("Saturation", 1.0))


def _bound(model, x):
    model.params["centroid"].min = float(np.min(x))
    model.params["centroid"].max = float(np.max(x))


def staged_fit(x, y, yerr, I, J_l, J_u, values, fixed=None, intensities="racah", fwhm=None, A_ratio=None):
    """Fit from one candidate: stage 1 keeps A and B fixed, stage 2 frees them (unless in `fixed`).

    intensities: 'racah' or 'saturation' (see hfs_fitting.build_hfs). 'free' is allowed but
    makes candidates hard to tell apart, because free amplitudes can absorb a wrong assignment.
    """
    fixed = fixed or {}
    span = float(np.ptp(x))
    fwhm = fwhm or max(span / 100, 3 * float(np.median(np.diff(np.sort(x)))))
    background = float(np.percentile(y, 20))
    scale = float(max(np.max(y) - background, 1e-6))
    vals = dict(values)
    shape = {}
    for stage in (1, 2):
        model = hfs_fitting.build_hfs(_params_dict(I, J_l, J_u, vals, scale, fwhm, intensities, shape), 1)
        fix = {p: True for p in PARAMS} if stage == 1 else {p: (p in fixed) for p in PARAMS}
        hfs_fitting.apply_constraints(model, 1, fix=fix, A_ratio=None if stage == 1 else A_ratio)
        _bound(model, x)
        fitter, source, report = hfs_fitting.fit_spectrum(x, y, yerr, [model], background)
        p = model.params
        vals = {k: float(p[k].value) for k in (*PARAMS, "centroid")}
        scale = float(p["scale"].value)
        fwhm = float(max(p["FWHMG"].value + p["FWHML"].value, 1.0))
        background = float(source.models[-1][1].params["p0"].value)
        shape = {k: float(p[k].value) for k in ("Saturation",) if k in p}
    unc = {k: float(getattr(p[k], "unc", np.nan) or np.nan) for k in (*PARAMS, "centroid")}
    return Solution(float(fitter.result.redchi), float(fitter.result.chisqr), vals, unc,
                    hfs_fitting.uncertainties_estimated(report), intensities, dict(values), shape,
                    scale=scale, fwhm=fwhm, background=background)


def auto_fit(x, y, yerr, I, J_l, J_u, fixed=None, n_solutions=5, progress=None, A_ratio=None, exclude=None,
             intensities="racah", other_state=None):
    """Search for starting values and fit the best candidates.

    Fits use Racah intensities (or 'saturation', one extra parameter), which makes the line
    pattern decide between candidates (with free amplitudes, very different solutions can fit
    equally well). If the measured intensities lean towards saturation, a mirror solution can
    fit better than the right one; a known A_ratio (A_u/A_l, e.g. from a reference isotope)
    rules those out.

    other_state: for a second state (an isomer) in the same spectrum, the first state's
    fitted lines at x, without background. They are subtracted first, so the search and
    the fits see only what the first state does not explain.

    Returns solutions sorted by chi-square, best first, with duplicates removed.
    """
    x, y, yerr = (np.asarray(a, float) for a in (x, y, yerr))
    if other_state is not None:
        other_state = np.asarray(other_state, float)
        if other_state.shape != y.shape:
            raise ValueError("other_state must hold one value per data point")
        y = y - other_state
    n_freq = len(np.unique(np.round(x, 3)))
    if n_freq < MIN_SCAN_POINTS:
        raise RuntimeError(f"The file holds only {n_freq} distinct frequenc{'y' if n_freq == 1 else 'ies'}, "
                           f"so it is not a frequency scan and has no hyperfine pattern to fit")
    if progress:
        progress("Searching line patterns...")
    try:
        candidates, pattern, _ = assignment_search(x, y, yerr, I, J_l, J_u, fixed=fixed, A_ratio=A_ratio,
                                                   exclude=exclude)
    except RuntimeError:
        if exclude is not None and len(exclude):
            raise  # the grid search cannot leave out another state's lines
        # Too few clear peaks for an exact assignment: fall back to the grid search,
        # keeping a known A_u/A_l ratio.
        candidates, pattern, _ = pattern_search(x, y, yerr, I, J_l, J_u, fixed=fixed)
        if A_ratio is not None:
            for cand in candidates:
                cand.values["Au"] = A_ratio * cand.values["Al"]
    solutions = []
    for i, cand in enumerate(candidates):
        if progress:
            progress(f"Fitting candidate {i + 1}/{len(candidates)}...")
        try:
            solutions.append(staged_fit(x, y, yerr, I, J_l, J_u, cand.values, fixed=fixed, intensities=intensities,
                                        A_ratio=A_ratio))
        except Exception:
            continue
    if not solutions:
        raise RuntimeError("None of the candidate fits converged")
    solutions.sort(key=lambda s: s.chisqr)
    unique = []
    for s in solutions:
        if all(abs(s.values["centroid"] - u.values["centroid"]) > 1.0
               or abs(s.values["Au"] - u.values["Au"]) > 1.0 for u in unique):
            unique.append(s)
    return unique[:n_solutions]



# ---------------------------------------------------------------- second state (isomer)

OVERLAP_A_FACTORS = (0.94, 0.97, 1.03, 1.06)
OVERLAP_SHIFTS_FWHM = (-1.5, -0.75, 0.75, 1.5)


def second_state(x, y, yerr, first, I, J_l, J_u, fixed=None, A_ratio=None, intensities="racah",
                 first_fixed=None, first_A_ratio=None, n_solutions=5, progress=None):
    """Starting values for a second state (e.g. an isomer) next to an already fitted first state.

    first: build_hfs parameter dict of the first state, holding its fitted values.
    Starts come from two places:
      - auto_fit on the spectrum with the first state's lines subtracted, which works when
        the second state has peaks of its own (even if some overlap);
      - copies of the first state with A scaled by a few percent and the centroid moved by
        about one line width, which works when nearly every line overlaps (same spin,
        similar moments, small isomer shift), where subtraction leaves almost nothing.
    Each start is refined by a joint fit of both states. Returns Solutions for the second
    state ranked by the joint chi-square; Solution.other holds the first state's values.
    """
    x, y, yerr = (np.asarray(a, float) for a in (x, y, yerr))
    first = dict(first)
    background = float(np.percentile(y, 20))
    m1 = hfs_fitting.build_hfs(first, 1)
    hfs_fitting.apply_constraints(m1, 1, fix={p: True for p in PARAMS})
    starts = []
    try:
        subtracted = auto_fit(x, y, yerr, I, J_l, J_u, fixed=fixed, A_ratio=A_ratio, intensities=intensities,
                              other_state=m1.f(x), n_solutions=3, progress=progress)
        starts += [(s.values, s.shape) for s in subtracted]
    except RuntimeError:
        pass  # nothing clear left after subtraction: rely on the overlap starts
    fwhm = float(first["FWHMg"]) + float(first["FWHMl"])
    v1 = dict(Al=first["A_l"], Au=first["A_u"], Bl=first["B_l"], Bu=first["B_u"], centroid=first["df"])
    for fa in OVERLAP_A_FACTORS:
        for sh in OVERLAP_SHIFTS_FWHM:
            v = {p: float(v1[p]) * fa * float(first["I"]) / max(I, 0.5) if p in ("Al", "Au") else float(v1[p])
                 for p in PARAMS}
            v.update({p: float(val) for p, val in (fixed or {}).items()})
            if A_ratio is not None and "Au" not in (fixed or {}):
                v["Au"] = A_ratio * v["Al"]
            v["centroid"] = float(v1["centroid"]) + sh * fwhm
            starts.append((v, {}))
    first_scale = float(first["scale"])
    solutions = []
    for i, (v, shape) in enumerate(starts):
        if progress:
            progress(f"Joint fit {i + 1}/{len(starts)}...")
        m1 = hfs_fitting.build_hfs(first, 1)
        hfs_fitting.apply_constraints(m1, 1, fix={p: (p in (first_fixed or {})) for p in PARAMS},
                                      A_ratio=first_A_ratio)
        p2 = _params_dict(I, J_l, J_u, v, first_scale / 3, fwhm, intensities, shape)
        p2.update(FWHMg=first["FWHMg"], FWHMl=first["FWHMl"])
        m2 = hfs_fitting.build_hfs(p2, 2)
        hfs_fitting.apply_constraints(m2, 2, fix={p: (p in (fixed or {})) for p in PARAMS}, A_ratio=A_ratio)
        _bound(m2, x)
        try:
            fitter, _, report = hfs_fitting.fit_spectrum(x, y, yerr, [m1, m2], background)
        except Exception:
            continue
        q = m2.params
        vals = {k: float(q[k].value) for k in (*PARAMS, "centroid")}
        unc = {k: float(getattr(q[k], "unc", np.nan) or np.nan) for k in (*PARAMS, "centroid")}
        other = {k: float(m1.params[k].value) for k in (*PARAMS, "centroid")}
        solutions.append(Solution(float(fitter.result.redchi), float(fitter.result.chisqr), vals, unc,
                                  hfs_fitting.uncertainties_estimated(report), intensities, dict(v),
                                  {k: float(q[k].value) for k in ("Saturation",) if k in q}, other))
    if not solutions:
        raise RuntimeError("None of the joint fits converged")
    solutions.sort(key=lambda s: s.chisqr)
    unique = []
    for s in solutions:
        if all(abs(s.values["centroid"] - u.values["centroid"]) > 1.0
               or abs(s.values["Al"] - u.values["Al"]) > 1.0 for u in unique):
            unique.append(s)
    return unique[:n_solutions]
