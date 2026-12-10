"""Fit bounds and diagnostics (hfs_fitting), and the Binning tab's overview histograms."""
import numpy as np
import pandas as pd
import pytest

import binning_pipeline as bp
import hfs_fitting

PARAMS = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=242.0, A_u=131.0, B_l=450.0, B_u=0.0, df=100.0, scale=8.0,
              FWHMg=60.0, FWHMl=15.0, intensities="racah")


def spectrum(seed=0, with_peaks=True):
    rng = np.random.default_rng(seed)
    x = np.arange(-3000.0, 3000.0, 10.0)
    rate = (hfs_fitting.build_hfs(PARAMS, 1).f(x) if with_peaks else 0 * x) + 0.05
    counts = rng.poisson(rate * 400)
    return x, counts / 400, np.sqrt(np.maximum(counts, 1)) / 400


def fit(x, y, yerr, **changes):
    model = hfs_fitting.build_hfs({**PARAMS, **changes}, 1)
    hfs_fitting.apply_constraints(model, 1, fix={"Bu": True})
    hfs_fitting.set_bounds(model, x)
    fitter, _, report = hfs_fitting.fit_spectrum(x, y, yerr, [model], 0.05)
    return model, hfs_fitting.fit_diagnostics(fitter, report)


def test_good_fit_has_no_warnings():
    model, notes = fit(*spectrum(), A_l=240.0, df=90.0)
    assert notes == []
    assert model.params["Al"].value == pytest.approx(242.0, abs=1)


def test_noise_only_spectrum_is_flagged():
    _, notes = fit(*spectrum(with_peaks=False))
    assert notes  # e.g. a width collapsed to its lower limit


class _Result:
    def __init__(self, params, success=True, message="Fit succeeded."):
        self.params, self.success, self.message, self.errorbars = params, success, message, True


def _fitter(**specs):
    import lmfit
    params = lmfit.Parameters()
    for name, (value, lo, hi) in specs.items():
        params.add(name, value=value, min=lo, max=hi)
    return type("F", (), {"result": _Result(params)})()


def test_parameter_at_limit_is_explained():
    notes = hfs_fitting.fit_diagnostics(_fitter(Fit___HFS_fit2___scale=(0.0, 0.0, np.inf),
                                                Fit___HFS_fit1___Al=(240.0, -np.inf, np.inf)))
    assert notes == ["fit 2 scale ended at its lower limit (0) (that state has no peaks left)."]


def test_saturation_at_zero_is_not_a_warning():
    assert hfs_fitting.fit_diagnostics(_fitter(Fit___HFS_fit1___Saturation=(0.0, 0.0, 30.0))) == []


def test_strong_correlation_is_reported():
    f = _fitter(Fit___HFS_fit1___Al=(240.0, -np.inf, np.inf), Fit___HFS_fit1___Au=(130.0, -np.inf, np.inf))
    f.result.params["Fit___HFS_fit1___Al"].correl = {"Fit___HFS_fit1___Au": 0.995}
    f.result.params["Fit___HFS_fit1___Au"].correl = {"Fit___HFS_fit1___Al": 0.995}
    notes = hfs_fitting.fit_diagnostics(f)
    assert len(notes) == 1 and "fit 1 A_l and fit 1 A_u are 99.5% correlated" in notes[0]


def test_bounds_keep_centroid_and_widths_sensible():
    x, _, _ = spectrum()
    model = hfs_fitting.build_hfs({**PARAMS, "df": 9999.0}, 1)
    hfs_fitting.set_bounds(model, x)
    p = model.params
    assert (p["centroid"].min, p["centroid"].max) == (x.min(), x.max())
    assert p["centroid"].value == x.max()
    assert p["FWHMG"].max == pytest.approx(np.ptp(x) / 2)


def test_event_histograms():
    class D:
        _wn_channel = "wavenumber_1"
        _transition_wavenumber = 40000.0
    rng = np.random.default_rng(1)
    n = 5000
    data = pd.DataFrame({"wavenumber_1": 40000.0 + rng.normal(0, 0.01, n), "delta_t": rng.normal(17, 1, n)})
    data.loc[:99, "delta_t"] = -0.005  # empty bunches are left out
    h = bp.event_histograms(data, D)
    assert h["h2d"].shape == (75, 100)
    assert h["h2d"].sum() == h["tof_counts"].sum() == n - 100
    assert h["freq_edges"][0] < 0 < h["freq_edges"][-1]     # MHz relative to the transition


def test_event_histograms_without_events():
    class D:
        _wn_channel = "wavenumber_1"
        _transition_wavenumber = 40000.0
    h = bp.event_histograms(pd.DataFrame({"wavenumber_1": [], "delta_t": []}), D)
    assert h["h2d"].size == 0 and len(h["tof_counts"]) == 0
