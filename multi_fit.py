"""Fits that use more than one scan or more than one spin.

- ``fit_together``: one fit of several scans of the same state. A and B (and optionally
  the centroid and the line widths) are shared; every scan keeps its own scale and
  background, since the laser power and the beam vary from scan to scan.
- ``fit_each``: the same model fitted to each scan on its own, for a table of results.
- ``spin_scan``: Auto start for each candidate nuclear spin, ranked by AIC.

The functions take plain arrays and dicts, so any interface can call them.
"""
import contextlib
import io
import os
from dataclasses import dataclass

import numpy as np
import pandas as pd
import satlas2

import auto_start
import hfs_fitting

REQUIRED_COLUMNS = ("x", "y", "yerr", "bunches")
COUPLINGS = ("Al", "Au", "Bl", "Bu")
WIDTHS = ("FWHMG", "FWHML")


@dataclass
class Scan:
    """One binned scan: x in MHz, raw counts and bunches per bin."""
    name: str
    x: np.ndarray
    counts: np.ndarray
    yerr_counts: np.ndarray
    bunches: np.ndarray

    @property
    def used(self):
        """Bins that hold a measurement (at least one bunch)."""
        return self.bunches > 0

    @property
    def is_frequency_scan(self):
        """False for a file with too few distinct frequencies, such as a voltage scan."""
        return len(np.unique(np.round(self.x[self.used], 3))) >= auto_start.MIN_SCAN_POINTS

    def spectrum(self):
        """x, counts per bunch and its uncertainty, for the bins with bunches."""
        u = self.used
        return self.x[u], self.counts[u] / self.bunches[u], self.yerr_counts[u] / self.bunches[u]


def read_scan(path):
    """Read a binned scan CSV (``;`` or ``,`` separated) with columns x, y, yerr and bunches."""
    for sep in (";", ","):
        try:
            df = pd.read_csv(path, sep=sep)
        except Exception:
            continue
        if all(c in df.columns for c in REQUIRED_COLUMNS):
            name = os.path.splitext(os.path.basename(path))[0]
            return Scan(name, df["x"].to_numpy(float), df["y"].to_numpy(float), df["yerr"].to_numpy(float),
                        df["bunches"].to_numpy(float))
    raise ValueError(f"{os.path.basename(path)}: needs the columns {', '.join(REQUIRED_COLUMNS)}")


def _source_name(i):
    # The first scan keeps the usual source name, so ratio expressions such as
    # A_u = r * Fit___HFS_fit1___Al still point at a real parameter.
    return hfs_fitting.SOURCE_NAME if i == 0 else f"{hfs_fitting.SOURCE_NAME}{i + 1}"


def _model(params, scan_x, fix, A_ratio, B_ratio):
    model = hfs_fitting.build_hfs(params, 1)
    hfs_fitting.apply_constraints(model, 1, fix=fix, A_ratio=A_ratio, B_ratio=B_ratio)
    hfs_fitting.set_bounds(model, scan_x)
    return model


def _value(param):
    return float(param.value), (None if param.stderr is None else float(param.stderr))


def fit_together(scans, params, fix=None, A_ratio=None, B_ratio=None, likelihood="chi2",
                 share_centroid=False, share_widths=True, background=None, quiet=True):
    """Fit several scans of one state at once, with shared hyperfine constants.

    params: GUI-style starting values (see hfs_fitting.build_hfs), used for every scan.
    Returns (fitter, table): the SATLAS2 fitter and a DataFrame with one row per scan
    (its own centroid, scale and background) plus the shared values and statistics.
    """
    if len(scans) < 2:
        raise ValueError("A simultaneous fit needs at least two scans")
    not_scans = [s.name for s in scans if not s.is_frequency_scan]
    if not_scans:
        raise ValueError(f"Not frequency scans (too few distinct frequencies): {', '.join(not_scans)}")
    shared = [p for p in COUPLINGS]
    if share_centroid:
        shared.append("centroid")
    if share_widths:
        shared.extend(WIDTHS)

    fitter_sources, counts, bunches = [], [], []
    for i, scan in enumerate(scans):
        x, y, yerr = scan.spectrum()
        if len(x) == 0:
            raise ValueError(f"Scan {scan.name} has no bins with bunches")
        bkg = float(np.percentile(y, 20)) if background is None else float(background)
        source = satlas2.Source(x, y, yerr, name=_source_name(i))
        source.addModel(_model(params, x, fix, A_ratio, B_ratio))
        source.addModel(satlas2.Polynomial([bkg], name=hfs_fitting.BACKGROUND_NAME))
        fitter_sources.append(source)
        counts.append(scan.counts[scan.used])
        bunches.append(scan.bunches[scan.used])

    if likelihood == "poisson":
        fitter = hfs_fitting.PoissonFitter(np.concatenate(counts), np.concatenate(bunches))
    elif likelihood == "chi2":
        fitter = satlas2.Fitter()
    else:
        raise ValueError(f"Unknown likelihood {likelihood!r}; use one of {hfs_fitting.LIKELIHOODS}")
    for source in fitter_sources:
        fitter.addSource(source)
    fitter.shareModelParams(shared)
    out = io.StringIO()
    with contextlib.redirect_stdout(out) if quiet else contextlib.nullcontext():
        fitter.fit(scale_covar=likelihood == "chi2")
    fitter.likelihood = likelihood
    fitter.error_scale = 1.0
    if likelihood == "poisson":
        hfs_fitting._inflate_poisson_errors(fitter)

    stats = hfs_fitting.fit_statistics(fitter)
    p = fitter.result.params
    model = hfs_fitting.model_name(1)
    rows = []
    for i, scan in enumerate(scans):
        src = _source_name(i)
        row = {"scan": scan.name}
        for name in ("centroid",) + COUPLINGS + WIDTHS + ("scale",):
            row[name], row[f"{name}_err"] = _value(p[f"{src}___{model}___{name}"])
        row["background"], row["background_err"] = _value(p[f"{src}___{hfs_fitting.BACKGROUND_NAME}___p0"])
        rows.append(row)
    table = pd.DataFrame(rows)
    table["shared"] = ", ".join(shared)
    table["redchi"] = stats["redchi"]
    table["aic"] = stats["aic"]
    table["statistics"] = likelihood
    return fitter, table


def fit_each(scans, params, fix=None, A_ratio=None, B_ratio=None, likelihood="chi2", progress=None):
    """Fit every scan on its own with the same model and starting values.

    Returns a DataFrame with one row per scan. A scan that fails gets its error in 'note'
    instead of stopping the others.
    """
    rows = []
    for i, scan in enumerate(scans):
        if progress:
            progress(f"Fitting {scan.name} ({i + 1}/{len(scans)})...")
        row = {"scan": scan.name}
        if not scan.is_frequency_scan:
            row["note"] = "skipped: not a frequency scan (too few distinct frequencies)"
            rows.append(row)
            continue
        try:
            x, y, yerr = scan.spectrum()
            model = _model(params, x, fix, A_ratio, B_ratio)
            fitter, source, report = hfs_fitting.fit_spectrum(
                x, y, yerr, [model], float(np.percentile(y, 20)), likelihood=likelihood,
                counts=scan.counts[scan.used], bunches=scan.bunches[scan.used])
            for name in ("centroid",) + COUPLINGS + WIDTHS + ("scale",):
                row[name], row[f"{name}_err"] = float(model.params[name].value), model.params[name].unc
            row["background"] = hfs_fitting.fitted_background(source)
            stats = hfs_fitting.fit_statistics(fitter)
            row["redchi"], row["aic"] = stats["redchi"], stats["aic"]
            row["note"] = "; ".join(hfs_fitting.fit_diagnostics(fitter, report))
        except Exception as e:  # one bad scan must not stop the batch
            row["note"] = f"failed: {e}"
        rows.append(row)
    table = pd.DataFrame(rows)
    table["statistics"] = likelihood
    return table


def weighted_mean(values, errors):
    """Weighted mean and its uncertainty, scaled up by sqrt(chi2/ndf) when the values scatter more
    than their errors allow. Values without a usable error are ignored."""
    v = np.asarray(values, float)
    e = np.asarray([np.nan if x is None else x for x in errors], float)
    ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
    v, e = v[ok], e[ok]
    if len(v) == 0:
        return np.nan, np.nan, 0
    w = 1 / e**2
    mean = float(np.sum(w * v) / np.sum(w))
    err = float(np.sqrt(1 / np.sum(w)))
    if len(v) > 1:
        red = float(np.sum(w * (v - mean) ** 2) / (len(v) - 1))
        err *= max(1.0, np.sqrt(red))
    return mean, err, len(v)


# ---------------------------------------------------------------- spin helper

def candidate_spins(mass=None, low=0.0, high=10.0):
    """Spins to try: half-integers for an odd mass number, integers for an even one, all if unknown."""
    spins = np.arange(low, high + 0.25, 0.5)
    if mass:
        half = int(mass) % 2 == 1
        spins = [s for s in spins if (s % 1 == 0.5) == half]
    return [float(s) for s in spins]


def parse_spins(text, mass=None):
    """Spins from '0.5-9.5' (a range, in steps of 1/2 matching the mass number's parity) or '1, 2, 5'."""
    text = text.strip()
    if "-" in text.lstrip("-") and "," not in text:
        low, high = (float(t) for t in text.split("-", 1))
        spins = candidate_spins(mass, low, high)
    else:
        spins = [float(t) for t in text.replace(";", ",").split(",") if t.strip()]
    if not spins or any(s < 0 or (2 * s) % 1 for s in spins):
        raise ValueError("Spins must be zero or positive multiples of 1/2.")
    return spins


@dataclass
class SpinResult:
    I: float
    chisqr: float
    nvarys: int
    aic: float
    delta_aic: float
    values: dict
    note: str = ""


def spin_scan(x, y, yerr, J_l, J_u, spins, A_ratio=None, intensities="racah", counts=None, bunches=None,
              progress=None):
    """Run Auto start for each spin and rank the best fit of each by AIC (lower is better).

    All fits use the same data, so AIC = statistic + 2k compares them directly: the spin
    changes the number of lines and their intensities, and a spin with extra freedom must
    lower the statistic by more than 2 per parameter to win. A difference below about 2
    does not decide; above 10 it is clear.

    With the raw counts and bunches, each spin's best Auto start is refitted with the Poisson
    likelihood and ranked by its deviance. That separates spins better at low counts, where
    the chi-square is dominated by nearly empty bins.
    """
    x, y, yerr = (np.asarray(a, float) for a in (x, y, yerr))
    poisson = counts is not None and bunches is not None
    results = []
    for i, I in enumerate(spins):
        if progress:
            progress(f"Spin I = {I:g} ({i + 1}/{len(spins)})...")
        try:
            best = auto_start.auto_fit(x, y, yerr, I, J_l, J_u, A_ratio=A_ratio, intensities=intensities,
                                       n_solutions=1)[0]
            values, chisqr = dict(best.values), float(best.chisqr)
            nfree = best.chisqr / best.redchi if best.redchi else len(x)
            k = int(round(len(x) - nfree))
            if poisson:
                params = auto_start._params_dict(I, J_l, J_u, values, best.scale, best.fwhm, intensities, best.shape)
                model = _model(params, x, None, A_ratio, None)
                fitter, _, _ = hfs_fitting.fit_spectrum(x, y, yerr, [model], best.background, likelihood="poisson",
                                                        counts=counts, bunches=bunches)
                values = {name: float(model.params[name].value) for name in (*COUPLINGS, "centroid")}
                chisqr, k = float(fitter.result.chisqr), int(fitter.result.nvarys)
        except Exception as e:
            results.append(SpinResult(I, np.inf, 0, np.inf, np.inf, {}, f"no fit: {e}"))
            continue
        results.append(SpinResult(I, chisqr, k, chisqr + 2 * k, 0.0, values))
    finite = [r.aic for r in results if np.isfinite(r.aic)]
    if not finite:
        raise RuntimeError("No spin gave a fit")
    lowest = min(finite)
    for r in results:
        r.delta_aic = r.aic - lowest
    results.sort(key=lambda r: r.aic)
    return results
