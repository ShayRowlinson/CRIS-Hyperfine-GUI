"""Intensity models, peak shapes and the line-shape comparison (hfs_fitting)."""
import glob
import os

import numpy as np
import pytest

import auto_start
import hfs_fitting

BASE = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=242.5, A_u=131.41, B_l=450.0, B_u=0.0, df=110.0,
            scale=8.0, FWHMg=55.0, FWHMl=15.0, background=0.1)
IN115_RATIO = 131.41 / 242.5


def simulate(params, seed=0, bunches=300):
    rng = np.random.default_rng(seed)
    x = np.arange(-2000.0, 2000.0, 10.0)
    rate = hfs_fitting.evaluate(x, [hfs_fitting.build_hfs(params, 1)], params["background"], x)
    counts = rng.poisson(rate * bunches)
    return x, counts / bunches, np.sqrt(np.maximum(counts, 1)) / bunches


@pytest.mark.parametrize("mode", hfs_fitting.INTENSITY_MODES)
def test_intensity_modes_build(mode):
    hfs = hfs_fitting.build_hfs({**BASE, "intensities": mode}, 1)
    hfs_fitting.apply_constraints(hfs, 1)
    amps_vary = [p.vary for k, p in hfs.params.items() if k.startswith("Amp")]
    assert all(amps_vary) == (mode == "free")
    assert hfs.params["scale"].vary == (mode != "free")
    assert ("Saturation" in hfs.params) == (mode == "saturation")


def test_old_racah_flag_still_works():
    assert hfs_fitting.intensity_mode({"racah": True}) == "racah"
    assert hfs_fitting.intensity_mode({"racah": False}) == "free"
    with pytest.raises(ValueError):
        hfs_fitting.intensity_mode({"intensities": "nonsense"})


def test_saturation_is_bounded():
    hfs = hfs_fitting.build_hfs({**BASE, "intensities": "saturation", "saturation": 1.0}, 1)
    assert hfs.params["Saturation"].max == hfs_fitting.SATURATION_MAX


def test_skew_and_side_peaks_add_parameters():
    hfs = hfs_fitting.build_hfs({**BASE, "peak": "skewvoigt", "skew": -0.5, "sidepeaks": 1}, 1)
    for name in ("skew", "Offset", "Poisson"):
        assert name in hfs.params


@pytest.mark.parametrize("start", [0.3, 1.0, 10.0])
def test_saturation_recovered_from_any_start(start):
    truth = {**BASE, "intensities": "saturation", "saturation": 5.0}
    x, y, yerr = simulate(truth, seed=1)
    hfs = hfs_fitting.build_hfs({**BASE, "intensities": "saturation", "saturation": start}, 1)
    hfs_fitting.apply_constraints(hfs, 1)
    _, _, report = hfs_fitting.fit_spectrum(x, y, yerr, [hfs], 0.1)
    assert hfs_fitting.uncertainties_estimated(report)
    assert hfs.params["Saturation"].value == pytest.approx(5.0, rel=0.3)
    assert hfs.params["Al"].value == pytest.approx(242.5, abs=1)


def test_comparison_prefers_the_true_model():
    x, y, yerr = simulate({**BASE, "intensities": "saturation", "saturation": 5.0}, seed=2)
    rows = hfs_fitting.compare_lineshapes(x, y, yerr, {**BASE, "racah": True})
    by_label = {r["label"]: r for r in rows}
    assert rows[0]["delta_aic"] == 0
    # Saturated data: the saturation model beats Racah intensities by a wide margin.
    assert by_label["Racah, Voigt"]["aic"] - by_label["Saturation, Voigt"]["aic"] > 50
    # Extra shape parameters it doesn't need give no real gain.
    assert by_label["Saturation, Voigt"]["delta_aic"] < 10


def test_comparison_survives_a_failing_variant():
    x, y, yerr = simulate({**BASE, "racah": True}, seed=3)
    variants = hfs_fitting.DEFAULT_VARIANTS[:1] + (("broken", {"peak": "nonsense"}),)
    rows = hfs_fitting.compare_lineshapes(x, y, yerr, {**BASE, "racah": True}, variants=variants)
    assert rows[-1]["label"] == "broken" and rows[-1]["error"]
    assert np.isfinite(rows[0]["aic"])


def test_auto_fit_with_saturation_reports_it():
    x, y, yerr = simulate({**BASE, "intensities": "saturation", "saturation": 5.0}, seed=4)
    best = auto_start.auto_fit(x, y, yerr, 4.5, 1.5, 0.5, intensities="saturation", A_ratio=IN115_RATIO)[0]
    assert best.intensities == "saturation"
    assert "Saturation" in best.shape
    assert best.values["Al"] == pytest.approx(242.5, abs=2)
    assert best.values["Au"] == pytest.approx(IN115_RATIO * best.values["Al"], rel=1e-6)


# ---------------------------------------------------------------- real scans

DATA = os.environ.get("CRIS_TEST_DATA")
real = pytest.mark.skipif(not DATA, reason="set CRIS_TEST_DATA to run tests on real In scans")


def _load(path):
    import pandas as pd
    d = pd.read_csv(path, sep=";")
    d = d[d["bunches"] > 0]
    return d["x"].to_numpy(), (d["y"] / d["bunches"]).to_numpy(), (d["yerr"] / d["bunches"]).to_numpy()


@real
@pytest.mark.parametrize("scan", [3569, 3574, 3579, 3603, 3663])
def test_ratio_lock_removes_mirror_solution(scan):
    """On these In-115 scans a mirror solution (A_l about -206) beats the right one with free A_u/A_l."""
    path = os.path.join(DATA, "In_binned_data", "data", "115", f"{scan}.csv")
    if not os.path.exists(path):
        pytest.skip(f"scan {scan} not in CRIS_TEST_DATA")
    best = auto_start.auto_fit(*_load(path), 4.5, 1.5, 0.5, A_ratio=IN115_RATIO)[0]
    assert best.values["Al"] == pytest.approx(242.5, abs=3)
    assert best.values["Bl"] == pytest.approx(450, abs=25)


@real
def test_saturation_improves_scan_3596():
    x, y, yerr = _load(os.path.join(DATA, "3596.csv"))
    params = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=241.6, A_u=129.9, B_l=447, B_u=0, df=114, scale=5,
                  FWHMg=55, FWHMl=12, background=0.09)
    rows = {r["label"]: r for r in hfs_fitting.compare_lineshapes(x, y, yerr, params)}
    assert rows["Saturation, Voigt"]["redchi"] < 0.7 * rows["Racah, Voigt"]["redchi"]
    assert all(r["ok"] for r in rows.values())
