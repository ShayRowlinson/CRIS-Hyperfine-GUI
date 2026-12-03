"""Automatic starting values (auto_start.py)."""
import glob
import os

import numpy as np
import pytest

import auto_start
import hfs_fitting

IN115 = dict(I=4.5, J_l=1.5, J_u=0.5)


def simulate(I, J_l, J_u, values, seed=0, bunches=300, fwhm=60.0):
    rng = np.random.default_rng(seed)
    x = np.arange(-3000.0, 3000.0, 10.0)
    p = dict(I=I, J_l=J_l, J_u=J_u, A_l=values["Al"], A_u=values["Au"], B_l=values["Bl"], B_u=values["Bu"],
             df=values["centroid"], scale=8.0, FWHMg=fwhm, FWHMl=10.0, racah=True)
    rate = hfs_fitting.evaluate(x, [hfs_fitting.build_hfs(p, 1)], 0.1, x)
    counts = rng.poisson(rate * bunches)
    return x, counts / bunches, np.sqrt(np.maximum(counts, 1)) / bunches


@pytest.mark.parametrize("I,J_l,J_u", [(4.5, 1.5, 0.5), (2.5, 1.5, 2.5), (0.5, 0.5, 1.5), (8, 1.5, 2.5)])
def test_line_pattern_matches_satlas2(I, J_l, J_u):
    vals = np.array([241.6, 129.9, 447.3, -60.0])
    model = hfs_fitting.build_hfs(dict(I=I, J_l=J_l, J_u=J_u, A_l=vals[0], A_u=vals[1], B_l=vals[2], B_u=vals[3],
                                       df=114.3, scale=1, FWHMg=50, FWHMl=10, racah=True), 1)
    pattern = auto_start.line_pattern(I, J_l, J_u)
    unused = hfs_fitting.unused_couplings(model)
    v = np.array([0.0 if name in unused else val for name, val in zip(auto_start.PARAMS, vals)])
    for name in unused:
        model.params[name].value = 0.0
    np.testing.assert_allclose(np.sort(114.3 + pattern.coef @ v), np.sort(model._positions()), atol=1e-9)
    racah = model.racah_amplitudes / model.racah_amplitudes.max()
    np.testing.assert_allclose(np.sort(pattern.strength), np.sort(racah), atol=1e-9)


@pytest.mark.parametrize("seed,values", [
    (1, dict(Al=241.6, Au=129.9, Bl=447.3, Bu=0.0, centroid=114.3)),
    (2, dict(Al=-150.0, Au=300.0, Bl=-200.0, Bu=0.0, centroid=-400.0)),
    (3, dict(Al=320.0, Au=-80.0, Bl=100.0, Bu=0.0, centroid=250.0)),
])
def test_auto_fit_recovers_in115_like_spectra(seed, values):
    x, y, yerr = simulate(4.5, 1.5, 0.5, values, seed)
    best = auto_start.auto_fit(x, y, yerr, **IN115)[0]
    for key in ("Al", "Au", "centroid"):
        assert best.values[key] == pytest.approx(values[key], abs=5), key
    assert best.uncertainties_ok


def test_fixed_parameter_is_kept():
    values = dict(Al=241.6, Au=129.9, Bl=447.3, Bu=0.0, centroid=114.3)
    x, y, yerr = simulate(4.5, 1.5, 0.5, values, 4)
    best = auto_start.auto_fit(x, y, yerr, **IN115, fixed={"Bl": 447.3})[0]
    assert best.values["Bl"] == 447.3
    assert best.values["Au"] == pytest.approx(129.9, abs=3)


def test_ratio_constraint_in_search():
    values = dict(Al=241.6, Au=129.9, Bl=447.3, Bu=0.0, centroid=114.3)
    x, y, yerr = simulate(4.5, 1.5, 0.5, values, 5)
    ratio = values["Au"] / values["Al"]
    best = auto_start.auto_fit(x, y, yerr, **IN115, A_ratio=ratio)[0]
    assert best.values["Au"] == pytest.approx(ratio * best.values["Al"], rel=1e-6)


def test_unused_coupling_stays_fixed():
    """B_u has no effect for J_u = 1/2. Freeing it used to break the uncertainty estimate."""
    model = hfs_fitting.build_hfs(dict(I=4.5, J_l=1.5, J_u=0.5, A_l=240, A_u=130, B_l=450, B_u=0, df=0,
                                       scale=1, FWHMg=50, FWHMl=10, racah=True), 1)
    hfs_fitting.apply_constraints(model, 1, fix={})
    assert model.params["Bu"].vary is False
    assert model.params["Bl"].vary is True


def test_flat_spectrum_raises_clear_error():
    x = np.arange(-1000.0, 1000.0, 10.0)
    y = np.full_like(x, 0.1)
    with pytest.raises(RuntimeError, match="No clear peaks"):
        auto_start.auto_fit(x, y, np.full_like(x, 0.02), **IN115)


# ---------------------------------------------------------------- real In data (optional)

DATA = os.environ.get("CRIS_TEST_DATA")
real = pytest.mark.skipif(not DATA, reason="set CRIS_TEST_DATA to run tests on real In scans")

# Literature/this-work values from the In campaign table (MHz): A(5p 2P3/2), A(9s 2S1/2), B(5p 2P3/2)
TABLE = {111: (241.1, 130.4, 439.1), 113: (241.9, 130.9, 436.9), 115: (242.5, 131.41, 450.2)}


def _load(path):
    import pandas as pd
    d = pd.read_csv(path, sep=";")
    d = d[d["bunches"] > 0]
    return d["x"].to_numpy(), (d["y"] / d["bunches"]).to_numpy(), (d["yerr"] / d["bunches"]).to_numpy()


@real
def test_scan_3596_finds_published_values_without_starting_values():
    best = auto_start.auto_fit(*_load(os.path.join(DATA, "3596.csv")), **IN115)[0]
    Al, Au, Bl = TABLE[115]
    assert best.values["Al"] == pytest.approx(Al, abs=2)
    assert best.values["Au"] == pytest.approx(Au, abs=3)
    assert best.values["Bl"] == pytest.approx(Bl, abs=10)
    assert best.uncertainties_ok


@real
@pytest.mark.parametrize("isotope", [111, 113])
def test_other_isotopes_246p8nm(isotope):
    files = [f for f in glob.glob(os.path.join(DATA, "In_binned_data", "data", str(isotope), "*.csv"))
             if int(os.path.basename(f)[:-4]) <= 3683]
    if not files:
        pytest.skip(f"no In-{isotope} scans in CRIS_TEST_DATA")
    Al, Au, _ = TABLE[isotope]
    for f in files:
        best = auto_start.auto_fit(*_load(f), **IN115)[0]
        assert best.values["Al"] == pytest.approx(Al, abs=3), f
        assert best.values["Au"] == pytest.approx(Au, abs=3), f


def test_scale_fixed_without_racah():
    """Free amplitudes plus a free scale are degenerate and make the uncertainties blow up."""
    params = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=240, A_u=130, B_l=440, B_u=0,
                  df=0, scale=1, FWHMg=50, FWHMl=10, racah=False)
    hfs = hfs_fitting.apply_constraints(hfs_fitting.build_hfs(params), 1)
    assert not hfs.params["scale"].vary
    params["racah"] = True
    hfs = hfs_fitting.apply_constraints(hfs_fitting.build_hfs(params), 1)
    assert hfs.params["scale"].vary


def test_single_frequency_file_is_not_a_scan():
    """Files such as In-115 runs 3633-3660 hold one frequency point: say so instead of searching."""
    x = np.full(5, -1336.0)
    with pytest.raises(RuntimeError, match="not a frequency scan"):
        auto_start.auto_fit(x, np.ones(5), np.ones(5) * 0.1, 4.5, 1.5, 0.5)
