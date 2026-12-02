"""Fitting tests on simulated spectra. These need no experimental data, so they run in CI."""
import numpy as np
import pytest

import hfs_fitting

# In-115, 246.8 nm line (5p 2P3/2 -> 2S1/2), I = 9/2. Values close to the scan 3596 fit.
TRUE = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=243.3, A_u=268.4, B_l=433.0, B_u=0.0,
            df=-189.4, scale=10.0, FWHMg=62.0, FWHMl=12.0, racah=False)
BACKGROUND = 0.1


def simulate(seed=1, bunches=200):
    rng = np.random.default_rng(seed)
    x = np.arange(-2040.0, 1920.0, 10.0)
    model = hfs_fitting.build_hfs(TRUE, 1)
    rate = hfs_fitting.evaluate(x, [model], BACKGROUND, x)
    counts = rng.poisson(rate * bunches)
    y = counts / bunches
    yerr = np.sqrt(np.maximum(counts, 1)) / bunches
    return x, y, yerr


def start_params(**changes):
    p = dict(TRUE)
    p.update(A_l=240.0, A_u=265.0, B_l=450.0, df=-180.0, FWHMg=50.0, FWHMl=20.0)
    p.update(changes)
    return p


def test_fit_recovers_true_values():
    x, y, yerr = simulate()
    model = hfs_fitting.build_hfs(start_params(), 1)
    hfs_fitting.apply_constraints(model, 1, fix={"Bu": True})
    fitter, _, report = hfs_fitting.fit_spectrum(x, y, yerr, [model], 0.05)
    assert hfs_fitting.uncertainties_estimated(report)
    p = model.params
    for key, true in (("Al", TRUE["A_l"]), ("Au", TRUE["A_u"]), ("Bl", TRUE["B_l"]), ("centroid", TRUE["df"])):
        assert abs(p[key].value - true) < 5 * p[key].unc + 1e-9, (key, p[key].value, p[key].unc)
    assert fitter.result.redchi < 2.0


def test_model_names_unique_for_same_spin():
    """Two fits with the same I used to share a SATLAS2 model name and clash."""
    a = hfs_fitting.build_hfs(TRUE, 1)
    b = hfs_fitting.build_hfs(TRUE, 2)
    assert a.name != b.name


def test_two_same_spin_models_keep_separate_parameters():
    x, y, yerr = simulate()
    m1 = hfs_fitting.build_hfs(start_params(), 1)
    m2 = hfs_fitting.build_hfs(start_params(df=600.0, scale=0.5), 2)
    for i, m in ((1, m1), (2, m2)):
        hfs_fitting.apply_constraints(m, i, fix={"Bu": True})
    hfs_fitting.fit_spectrum(x, y, yerr, [m1, m2], 0.05)
    assert m1.params["centroid"].value != pytest.approx(m2.params["centroid"].value)


def test_ratio_constraint_is_applied():
    x, y, yerr = simulate()
    model = hfs_fitting.build_hfs(start_params(), 1)
    ratio = TRUE["A_u"] / TRUE["A_l"]
    hfs_fitting.apply_constraints(model, 1, fix={"Bu": True}, A_ratio=ratio)
    hfs_fitting.fit_spectrum(x, y, yerr, [model], 0.05)
    p = model.params
    assert p["Au"].value == pytest.approx(ratio * p["Al"].value, rel=1e-6)
