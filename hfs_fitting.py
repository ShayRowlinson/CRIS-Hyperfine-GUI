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


def build_hfs(params, fit_num=1):
    """Create a satlas2.HFS model from a GUI-style parameter dict.

    ``params`` uses the keys produced by ``Fitting._collect_fit_params``:
    I, J_l, J_u, A_l, A_u, B_l, B_u, df, scale, FWHMg, FWHMl, racah.
    """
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
        racah=bool(params.get("racah", False)),
        name=model_name(fit_num),
    )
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
        "scale": bool(getattr(hfs, "use_racah", True)),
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


def fit_spectrum(x, y, yerr, models, background, quiet=True):
    """Fit one or more HFS models plus a constant background to a spectrum.

    Returns (fitter, source, report). ``report`` is SATLAS2's text report.
    The models are updated in place with the fitted values and uncertainties.
    """
    source = satlas2.Source(x, y, yerr, name=SOURCE_NAME)
    for m in models:
        source.addModel(m)
    source.addModel(satlas2.Polynomial([background], name=BACKGROUND_NAME))
    fitter = satlas2.Fitter()
    fitter.addSource(source)
    out = io.StringIO()
    with contextlib.redirect_stdout(out) if quiet else contextlib.nullcontext():
        fitter.fit()
    report = fitter.reportFit()
    return fitter, source, report


def uncertainties_estimated(report):
    """False when SATLAS2 says the uncertainties could not be estimated."""
    return "uncertainties could not be estimated" not in report
