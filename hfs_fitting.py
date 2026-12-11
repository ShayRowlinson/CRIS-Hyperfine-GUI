# -*- coding: utf-8 -*-
"""
hfs_fitting.py

GUI-independent hyperfine fitting engine built on SATLAS2.

The Fitting tab and the regression tests both use these functions, so what the
tests check is exactly what the GUI runs. Nothing in this module imports tkinter.

Uses the current SATLAS2 API (satlas2.HFS + satlas2.Source + satlas2.Fitter)
instead of the deprecated satlas2.interface.HFSModel.
"""

import contextlib
import io

import numpy as np
import satlas2

SOURCE_NAME = "Fit"
BACKGROUND_NAME = "bkg"


def model_name(fit_num):
    """Unique SATLAS2 model name for fit 1, 2, ...

    The deprecated interface named every model ``HFModel__<I>``, so two fits
    with the same spin got the same name and their parameters clashed.
    """
    return f"HFS_fit{fit_num}"


def full_param_name(fit_num, param, source_name=SOURCE_NAME):
    """Full SATLAS2 parameter name, as used in lmfit expressions."""
    return f"{source_name}___{model_name(fit_num)}___{param}"


INTENSITY_MODES = ("racah", "saturation", "free")
PEAK_SHAPES = ("voigt", "skewvoigt")
SATURATION_MAX = 30.0


def intensity_mode(params):
    """'racah', 'saturation' or 'free' from a parameter dict (older dicts only have 'racah')."""
    mode = params.get("intensities")
    if mode is None:
        mode = "racah" if params.get("racah", False) else "free"
    if mode not in INTENSITY_MODES:
        raise ValueError(f"Unknown intensity model {mode!r}; use one of {INTENSITY_MODES}")
    return mode


def build_hfs(params, fit_num=1):
    """Create a satlas2.HFS model from a GUI-style parameter dict.

    ``params`` uses the keys produced by ``Fitting._collect_fit_params``:
    I, J_l, J_u, A_l, A_u, B_l, B_u, df, scale, FWHMg, FWHMl, racah.

    Optional line-shape keys:
      intensities: 'racah' (Racah intensities), 'saturation' (Racah intensities
          bent towards the saturated limit by one free parameter, SATLAS2's
          saturation model) or 'free' (one free amplitude per line).
          Defaults to 'racah' if params['racah'] is true, else 'free'.
      saturation: starting value of the saturation parameter (default 1).
      peak: 'voigt' (default) or 'skewvoigt' (asymmetric tail).
      skew: starting skew for 'skewvoigt' (default 0; negative = tail to low frequency).
      sidepeaks: number of side peaks per line (default 0, none).
      sidepeak_offset, sidepeak_poisson: their offset in MHz and Poisson factor.
    """
    mode = intensity_mode(params)
    peak = params.get("peak", "voigt")
    if peak not in PEAK_SHAPES:
        raise ValueError(f"Unknown peak shape {peak!r}; use one of {PEAK_SHAPES}")
    extra = {}
    if peak == "skewvoigt":
        extra["peak_kwargs"] = {"skew": {"value": float(params.get("skew", 0.0)), "min": -20, "max": 20}}
    if int(params.get("sidepeaks", 0) or 0) > 0:
        extra.update(N=int(params["sidepeaks"]), offset=float(params.get("sidepeak_offset", -30.0)),
                     poisson=float(params.get("sidepeak_poisson", 0.2)))
    model = satlas2.HFS(
        I=params["I"],
        J=[params["J_l"], params["J_u"]],
        A=[params["A_l"], params["A_u"]],
        B=[params["B_l"], params["B_u"]],
        C=[0, 0],
        df=params["df"],
        fwhmg=params["FWHMg"],
        fwhml=params["FWHMl"],
        scale=params["scale"],
        racah=mode == "racah",
        use_saturation=mode == "saturation",
        saturation=float(params.get("saturation", 1.0)) if mode == "saturation" else 0.0,
        peak=peak,
        name=model_name(fit_num),
        **extra,
    )
    if mode == "saturation":
        # Above about 30 the lines are fully saturated and the spectrum stops changing. Without
        # this bound the fit can drift along that flat direction and the uncertainties fail.
        model.params["Saturation"].max = SATURATION_MAX
    model._spins = (float(params["I"]), (float(params["J_l"]), float(params["J_u"])))
    return model


def unused_couplings(hfs):
    """Names of A, B, C parameters that have no effect for this model's I and J."""
    return getattr(hfs, "_unused_couplings", None) or _unused_from_spins(hfs)


def _unused_from_spins(hfs):
    I, (J_l, J_u) = hfs._spins
    unused = set()
    for level, J in (("l", J_l), ("u", J_u)):
        if I < 1.5 or J < 1.5:
            unused.add("C" + level)
        if I < 1 or J < 1:
            unused.add("B" + level)
        if I == 0 or J == 0:
            unused.add("A" + level)
    hfs._unused_couplings = unused
    return unused


def apply_constraints(hfs, fit_num, fix=None, A_ratio=None, B_ratio=None):
    """Set which parameters vary and link A_u/A_l and B_u/B_l ratios.

    fix: dict with optional bool keys 'Al', 'Au', 'Bl', 'Bu' (True = fixed).
    A_ratio, B_ratio: if given, A_u = A_ratio * A_l (same for B).
    """
    fix = fix or {}
    vary = {
        # Without Racah intensities every line has its own amplitude, so a free scale
        # would be degenerate with them (SATLAS2 fixes it; keep it that way).
        "scale": bool(getattr(hfs, "use_racah", True) or getattr(hfs, "use_saturation", False)),
        "centroid": True,
        "Al": not fix.get("Al", False),
        "Au": not fix.get("Au", False),
        "Bl": not fix.get("Bl", False),
        "Bu": not fix.get("Bu", False),
        "Cl": False,
        "Cu": False,
    }
    for name, value in vary.items():
        if name in hfs.params:
            # SATLAS2 fixes couplings that cannot affect the spectrum (e.g. B for J = 1/2).
            # Never free those again: a parameter with no effect makes the uncertainties fail.
            if name in ("Al", "Au", "Bl", "Bu", "Cl", "Cu") and name in unused_couplings(hfs):
                value = False
            hfs.params[name].vary = value

    for upper, lower, ratio in (("Au", "Al", A_ratio), ("Bu", "Bl", B_ratio)):
        if ratio is None:
            continue
        # If the lower value is fixed at zero the ratio means nothing: just fix the upper one.
        if hfs.params[lower].value == 0 and not vary[lower]:
            hfs.params[upper].vary = False
        else:
            hfs.params[upper].expr = f"{ratio}*{full_param_name(fit_num, lower)}"
            hfs.params[upper].vary = False
    return hfs


def evaluate(x_data, models, background, x_eval):
    """Evaluate the sum of models plus a constant background, without fitting."""
    source = satlas2.Source(x_data, np.ones_like(x_data), np.ones_like(x_data), name=SOURCE_NAME)
    for m in models:
        source.addModel(m)
    source.addModel(satlas2.Polynomial([background], name=BACKGROUND_NAME))
    return source.evaluate(x_eval)


LIKELIHOODS = ("chi2", "poisson")


class PoissonFitter(satlas2.Fitter):
    """A SATLAS2 fitter that maximises the Poisson likelihood of the raw counts.

    The spectrum is still given to SATLAS2 as counts per bunch, so the models and their
    parameters keep their usual meaning. Each residual is the signed Poisson deviance
    residual of one bin,

        r = sign(mu - n) * sqrt(2 * (mu - n + n * ln(n / mu))),  with mu = model * bunches,

    so the sum of squares that least squares minimises is -2 ln L plus a constant (the
    Cash statistic). Its minimum is the maximum-likelihood fit, and the curvature gives
    the uncertainties (see _inflate_poisson_errors for when they are scaled). Bins with
    few or no counts are weighted correctly, which a chi-square with sqrt(n) errors is not.
    """

    def __init__(self, counts, bunches):
        super().__init__()
        self.counts = np.asarray(counts, dtype=float)
        self.bunches = np.asarray(bunches, dtype=float)

    def resid(self):
        n = self.counts
        mu = np.clip(self.f() * self.bunches, 1e-12, None)
        with np.errstate(divide="ignore", invalid="ignore"):
            log_term = np.where(n > 0, n * np.log(n / mu), 0.0)
        deviance = np.clip(2.0 * (mu - n + log_term), 0.0, None)
        return np.sign(mu - n) * np.sqrt(deviance)


def _inflate_poisson_errors(fitter):
    """Scale Poisson uncertainties up by sqrt(deviance / ndf) when that is above 1.

    Counting statistics alone then do not explain the scatter (the line shape is not quite
    right, or the scans that were combined do not agree), and the bare likelihood errors
    would be too small. They are never scaled down: a deviance below the degrees of freedom
    is normal for bins with few counts.
    """
    r = fitter.result
    if not r.nfree or not np.isfinite(r.redchi) or r.redchi <= 1.0:
        return
    factor = float(np.sqrt(r.redchi))
    for p in r.params.values():
        if p.stderr is not None:
            p.stderr *= factor
    if getattr(r, "covar", None) is not None:
        r.covar = r.covar * factor**2
    fitter.error_scale = factor
    fitter.updateInfo()


def fit_spectrum(x, y, yerr, models, background, quiet=True, likelihood="chi2", counts=None, bunches=None):
    """Fit one or more HFS models plus a constant background to a spectrum.

    ``likelihood`` is 'chi2' (least squares with the yerr given) or 'poisson' (maximum
    likelihood for counts, see PoissonFitter), which needs the raw ``counts`` and the
    number of ``bunches`` in each bin; ``y`` must then be counts / bunches.

    Returns (fitter, source, report). ``report`` is SATLAS2's text report.
    The models are updated in place with the fitted values and uncertainties.
    """
    if likelihood not in LIKELIHOODS:
        raise ValueError(f"Unknown likelihood {likelihood!r}; use one of {LIKELIHOODS}")
    source = satlas2.Source(x, y, yerr, name=SOURCE_NAME)
    for m in models:
        source.addModel(m)
    source.addModel(satlas2.Polynomial([background], name=BACKGROUND_NAME))
    if likelihood == "poisson":
        if counts is None or bunches is None:
            raise ValueError("A Poisson fit needs the raw counts and the bunches of each bin.")
        if np.any(np.asarray(bunches) <= 0):
            raise ValueError("A Poisson fit needs at least one bunch in every bin.")
        fitter = PoissonFitter(counts, bunches)
    else:
        fitter = satlas2.Fitter()
    fitter.addSource(source)
    out = io.StringIO()
    with contextlib.redirect_stdout(out) if quiet else contextlib.nullcontext():
        # Poisson uncertainties are absolute: never scale them by the reduced statistic
        fitter.fit(scale_covar=likelihood == "chi2")
    fitter.likelihood = likelihood
    fitter.error_scale = 1.0
    if likelihood == "poisson":
        _inflate_poisson_errors(fitter)
    report = fitter.reportFit()
    return fitter, source, report


def fitted_background(source):
    """The constant background of a source after fitting."""
    return float(dict(source.models)[BACKGROUND_NAME].params["p0"].value)


def uncertainties_estimated(report):
    """False when SATLAS2 says the uncertainties could not be estimated."""
    return "uncertainties could not be estimated" not in report


def fit_statistics(fitter):
    """Fit statistic, reduced statistic, AIC, BIC and degrees of freedom of the last fit.

    For a chi-square fit the statistic is chi-square. For a Poisson fit it is the Poisson
    deviance (the Cash statistic), which also comes out near the degrees of freedom for a
    good fit, and AIC and BIC are the likelihood ones: deviance + 2k and deviance + k ln n.
    """
    r = fitter.result
    stats = {"chisqr": float(r.chisqr), "redchi": float(r.redchi), "aic": float(r.aic),
             "bic": float(r.bic), "nfree": int(r.nfree), "nvarys": int(r.nvarys),
             "likelihood": getattr(fitter, "likelihood", "chi2"),
             "error_scale": float(getattr(fitter, "error_scale", 1.0))}
    if stats["likelihood"] == "poisson":
        k, n = int(r.nvarys), int(r.ndata)
        stats["aic"] = stats["chisqr"] + 2 * k
        stats["bic"] = stats["chisqr"] + k * float(np.log(n))
    return stats


def set_bounds(hfs, x):
    """Physical limits that keep a fit from wandering off: the centroid stays within the
    scanned range and each width below half of it."""
    x = np.asarray(x, float)
    lo, hi = float(np.min(x)), float(np.max(x))
    span = hi - lo
    p = hfs.params
    p["centroid"].min, p["centroid"].max = lo, hi
    p["centroid"].value = float(np.clip(p["centroid"].value, lo, hi))
    for name in ("FWHMG", "FWHML"):
        if name in p:
            p[name].max = max(span / 2, 2 * float(p[name].value))


# Friendly names for the diagnostics
_LABELS = {"centroid": "centroid", "Al": "A_l", "Au": "A_u", "Bl": "B_l", "Bu": "B_u", "FWHMG": "Gaussian FWHM",
           "FWHML": "Lorentzian FWHM", "scale": "scale", "Saturation": "saturation", "p0": "background"}


def _label(full_name):
    parts = full_name.split("___")
    model, param = (parts[-2], parts[-1]) if len(parts) >= 2 else ("", full_name)
    fit = f"fit {model[-1]} " if model.startswith("HFS_fit") else ""
    return fit + _LABELS.get(param, param)


def fit_diagnostics(fitter, report=None, max_correlation=0.98):
    """Plain-language warnings about the last fit (an empty list when nothing looks wrong).

    Checks that the minimiser converged, that uncertainties were estimated, that no
    parameter ended on one of its limits (e.g. a scale of 0 means a state has vanished),
    and that no two parameters are so correlated that the data cannot tell them apart.
    """
    r = fitter.result
    notes = []
    if not r.success:
        notes.append(f"The fit did not converge: {r.message}")
    no_errors = (report is not None and not uncertainties_estimated(report)) \
        or "estimate error-bars" in str(getattr(r, "message", "")) or not getattr(r, "errorbars", True)
    if no_errors:
        notes.append("Uncertainties could not be estimated. Usually the starting values are too far off "
                     "or a parameter has no effect on the spectrum; try Auto start or fix that parameter.")
    for name, p in r.params.items():
        if not p.vary:
            continue
        param = name.split("___")[-1]
        for limit, word in ((p.min, "lower"), (p.max, "upper")):
            if not (np.isfinite(limit) and abs(p.value - limit) <= 1e-6 * max(1.0, abs(limit))):
                continue
            if param == "Saturation" and word == "lower":
                continue  # saturation 0 is just the Racah intensities: nothing wrong
            hint = {("scale", "lower"): " (that state has no peaks left)",
                    ("Saturation", "upper"): " (the lines are fully saturated)",
                    ("centroid", "lower"): " (the edge of the scan)", ("centroid", "upper"): " (the edge of the scan)",
                    }.get((param, word), "")
            if param.startswith("Amp") and word == "lower":
                hint = " (that line has no intensity)"
            notes.append(f"{_label(name)} ended at its {word} limit ({limit:g}){hint}.")
    seen = set()
    for name, p in r.params.items():
        for other, c in (p.correl or {}).items():
            pair = tuple(sorted((name, other)))
            if abs(c) >= max_correlation and pair not in seen:
                seen.add(pair)
                notes.append(f"{_label(pair[0])} and {_label(pair[1])} are {abs(c):.1%} correlated: "
                             "the data cannot tell them apart well; consider fixing or linking one.")
    return notes


# Line-shape variants compared by compare_lineshapes: (label, overrides of the parameter dict).
DEFAULT_VARIANTS = (
    ("Racah, Voigt", {"intensities": "racah", "peak": "voigt", "sidepeaks": 0}),
    ("Saturation, Voigt", {"intensities": "saturation", "peak": "voigt", "sidepeaks": 0}),
    ("Free amplitudes, Voigt", {"intensities": "free", "peak": "voigt", "sidepeaks": 0}),
    ("Saturation, skewed Voigt", {"intensities": "saturation", "peak": "skewvoigt", "sidepeaks": 0}),
    ("Saturation, Voigt + side peak", {"intensities": "saturation", "peak": "voigt", "sidepeaks": 1}),
)


def compare_lineshapes(x, y, yerr, params, fit_num=1, fix=None, A_ratio=None, B_ratio=None,
                       variants=DEFAULT_VARIANTS):
    """Fit the same starting values with several intensity models and peak shapes.

    Returns a list of dicts (label, chisqr, redchi, aic, bic, nvarys, delta_aic, values, ok, error),
    sorted by AIC. A model with an AIC lower by more than about 10 is strongly preferred; a
    difference below 2 means the data can't tell the models apart, so keep the simpler one.
    """
    rows = []
    for label, override in variants:
        p = {**params, **override}
        try:
            hfs = build_hfs(p, fit_num)
            apply_constraints(hfs, fit_num, fix=fix, A_ratio=A_ratio, B_ratio=B_ratio)
            fitter, _, report = fit_spectrum(x, y, yerr, [hfs], p.get("background", 0.0))
            stats = fit_statistics(fitter)
            values = {k: float(hfs.params[k].value) for k in ("centroid", "Al", "Au", "Bl", "Bu")}
            for extra in ("Saturation", "skew", "Offset", "Poisson"):
                if extra in hfs.params:
                    values[extra] = float(hfs.params[extra].value)
            rows.append({"label": label, **stats, "values": values,
                         "ok": uncertainties_estimated(report), "error": None})
        except Exception as e:  # one failing variant should not stop the comparison
            rows.append({"label": label, "chisqr": np.inf, "redchi": np.inf, "aic": np.inf, "bic": np.inf,
                         "nvarys": 0, "values": {}, "ok": False, "error": str(e)})
    rows.sort(key=lambda r: r["aic"])
    best = rows[0]["aic"]
    for r in rows:
        r["delta_aic"] = r["aic"] - best
    return rows
