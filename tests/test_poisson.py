"""Poisson likelihood fits (hfs_fitting.fit_spectrum(likelihood="poisson"))."""
import numpy as np
import pytest

import hfs_fitting

X = np.arange(-3000.0, 3000.0, 20.0)
A_RATIO = 131.41 / 242.5
TRUE = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=241.6, A_u=A_RATIO * 241.6, B_l=447.3, B_u=0.0, df=114.3,
            FWHMg=60.0, FWHMl=10.0, racah=True)
BUNCHES = 1000.0
BACKGROUND = 0.2 / BUNCHES   # 0.2 counts per bin


def _scale_for_peak(peak_counts):
    rate = hfs_fitting.evaluate(X, [hfs_fitting.build_hfs(dict(TRUE, scale=1.0), 1)], 0.0, X)
    return peak_counts / rate.max() / BUNCHES


def simulate(peak_counts, seed, extra_scatter=0.0):
    """Counts with Poisson noise; extra_scatter adds a random rate change per bin (fractional sd)."""
    rng = np.random.default_rng(seed)
    params = dict(TRUE, scale=_scale_for_peak(peak_counts))
    rate = hfs_fitting.evaluate(X, [hfs_fitting.build_hfs(params, 1)], BACKGROUND, X)
    if extra_scatter:
        rate = rate * rng.gamma(1 / extra_scatter**2, extra_scatter**2, size=rate.shape)
    bunches = np.full_like(X, BUNCHES)
    counts = rng.poisson(rate * bunches).astype(float)
    return counts, bunches, params


def fit(counts, bunches, params, likelihood="poisson"):
    model = hfs_fitting.build_hfs(params, 1)
    hfs_fitting.apply_constraints(model, 1, A_ratio=A_RATIO)
    hfs_fitting.set_bounds(model, X)
    y = counts / bunches
    yerr = np.sqrt(np.maximum(counts, 1)) / bunches
    fitter, source, _ = hfs_fitting.fit_spectrum(X, y, yerr, [model], BACKGROUND, likelihood=likelihood,
                                                 counts=counts, bunches=bunches)
    return fitter, source, model


def test_poisson_fit_recovers_a_low_count_spectrum():
    counts, bunches, params = simulate(10, seed=1)
    fitter, _, model = fit(counts, bunches, params)
    p = model.params
    for name, truth in (("Al", 241.6), ("Bl", 447.3), ("centroid", 114.3)):
        assert abs(p[name].value - truth) < 4 * p[name].unc
    stats = hfs_fitting.fit_statistics(fitter)
    assert stats["likelihood"] == "poisson"
    assert stats["redchi"] < 1.5
    assert stats["aic"] == pytest.approx(stats["chisqr"] + 2 * stats["nvarys"])


def test_statistic_is_the_poisson_deviance():
    counts, bunches, params = simulate(10, seed=2)
    fitter, source, _ = fit(counts, bunches, params)
    mu = source.f() * bunches
    n = counts
    with np.errstate(divide="ignore", invalid="ignore"):
        dev = 2 * np.sum(mu - n + np.where(n > 0, n * np.log(n / mu), 0.0))
    assert fitter.result.chisqr == pytest.approx(dev, rel=1e-6)


def test_poisson_uncertainties_cover_the_truth():
    """Over repeated low-count spectra the spread of A_l matches the quoted uncertainty."""
    pulls = []
    for seed in range(25):
        counts, bunches, params = simulate(10, seed=100 + seed)
        _, _, model = fit(counts, bunches, params)
        pulls.append((model.params["Al"].value - 241.6) / model.params["Al"].unc)
    assert 0.6 < np.std(pulls) < 1.5


def test_extra_scatter_scales_the_errors_up():
    counts, bunches, params = simulate(300, seed=4, extra_scatter=0.3)
    fitter, _, _ = fit(counts, bunches, params)
    stats = hfs_fitting.fit_statistics(fitter)
    assert stats["redchi"] > 1.5
    assert stats["error_scale"] == pytest.approx(np.sqrt(stats["redchi"]))


def test_errors_are_not_scaled_down_for_sparse_bins():
    counts, bunches, params = simulate(3, seed=5)
    fitter, _, _ = fit(counts, bunches, params)
    assert hfs_fitting.fit_statistics(fitter)["error_scale"] == 1.0


def test_poisson_needs_counts_and_bunches():
    counts, bunches, params = simulate(10, seed=6)
    model = hfs_fitting.build_hfs(params, 1)
    with pytest.raises(ValueError, match="raw counts"):
        hfs_fitting.fit_spectrum(X, counts / bunches, np.ones_like(X), [model], BACKGROUND, likelihood="poisson")
    bunches[0] = 0
    with pytest.raises(ValueError, match="bunch"):
        hfs_fitting.fit_spectrum(X, counts, np.ones_like(X), [model], BACKGROUND, likelihood="poisson",
                                 counts=counts, bunches=bunches)
    with pytest.raises(ValueError, match="Unknown likelihood"):
        hfs_fitting.fit_spectrum(X, counts, np.ones_like(X), [model], BACKGROUND, likelihood="gauss")
