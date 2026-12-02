"""Regression tests on real CRIS data (In-115, scan 3596).

The data is not stored in this public repository. Point CRIS_TEST_DATA at a folder
containing `scan_3596/` (raw *_ds.csv files) and `3596.csv` (reference binned file)
to run these; otherwise they are skipped.
"""
import os

import numpy as np
import pandas as pd
import pytest

DATA = os.environ.get("CRIS_TEST_DATA")
pytestmark = pytest.mark.skipif(
    not DATA or not os.path.isdir(os.path.join(DATA or "", "scan_3596")),
    reason="set CRIS_TEST_DATA to a folder with scan_3596/ and 3596.csv",
)

TRANSITION = 40506.421  # cm^-1, In 246.8 nm line, as used for the reference file
EXACT_MASS = 114.903878


def make_job(**config_changes):
    import binning_pipeline as bp
    cfg = bp.ExperimentConfig(transition_wavenumber=TRANSITION, harmonic=3, bin_size_MHz=10,
                              tof_auto=True, noise_mode="legacy")
    for key, value in config_changes.items():
        setattr(cfg, key, value)
    return bp.ScanJob(os.path.join(DATA, "scan_3596"), "In", 115, EXACT_MASS, cfg)


@pytest.fixture(scope="module")
def binned():
    """Binned with the version 3.0 noise cut, the way the reference file was made."""
    import binning_pipeline as bp
    b, _, D, provenance = bp.bin_scans([make_job()])
    return D, b.reset_index(drop=True), provenance


@pytest.fixture(scope="module")
def reference():
    return pd.read_csv(os.path.join(DATA, "3596.csv"), sep=";")


def test_auto_tof_gate(binned):
    D, _, _ = binned
    assert D.tof_gate == pytest.approx((15.65, 19.55), abs=1e-6)


def test_binning_matches_reference(binned, reference):
    _, b, _ = binned
    assert len(b) == len(reference) == 396
    np.testing.assert_array_equal(b["y"].to_numpy(), reference["y"].to_numpy())
    np.testing.assert_allclose(b["x"].to_numpy(), reference["x"].to_numpy(), atol=0.01)
    np.testing.assert_allclose(b["yerr"].to_numpy(), reference["yerr"].to_numpy(), rtol=1e-9)
    # One bunch can land in a neighbouring bin through rounding at a bin edge.
    assert b["bunches"].sum() == reference["bunches"].sum()
    assert np.abs(b["bunches"].to_numpy() - reference["bunches"].to_numpy()).max() <= 1


def test_veto_mode_on_quiet_scan(binned):
    """Scan 3596 has 13 noise counts and none coincide with signal, so veto and legacy agree on counts."""
    import binning_pipeline as bp
    b, _, _, prov = bp.bin_scans([make_job(noise_mode="veto")])
    _, ref, ref_prov = binned
    assert prov["total_counts"] == ref_prov["total_counts"] == 76864


def test_combining_scan_with_itself_doubles_counts_and_bunches(binned):
    """Bunch numbers are made unique per scan, so the same scan twice gives twice the exposure."""
    import binning_pipeline as bp
    _, single, prov1 = binned
    b, _, _, prov2 = bp.bin_scans([make_job(), make_job()])
    assert prov2["total_counts"] == 2 * prov1["total_counts"]
    assert prov2["total_bunches"] == 2 * prov1["total_bunches"]


def test_export_writes_settings(binned, tmp_path):
    import json
    import binning_pipeline as bp
    _, b, prov = binned
    settings = bp.export_binned(b, prov, str(tmp_path / "3596.csv"))
    saved = json.load(open(settings))
    assert saved["config"]["transition_wavenumber"] == TRANSITION
    assert saved["scans"][0]["tof_gate_us"] == pytest.approx([15.65, 19.55])


def test_fit_from_good_start(reference):
    import hfs_fitting
    x = reference["x"].to_numpy()
    y = (reference["y"] / reference["bunches"]).to_numpy()
    yerr = (reference["yerr"] / reference["bunches"]).to_numpy()
    start = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=241.6, A_u=300.0, B_l=449.5, B_u=0.0,
                 df=-200.0, scale=10.0, FWHMg=40.0, FWHMl=40.0, racah=False)
    model = hfs_fitting.build_hfs(start, 1)
    hfs_fitting.apply_constraints(model, 1, fix={"Bu": True})
    _, _, report = hfs_fitting.fit_spectrum(x, y, yerr, [model], 0.1)
    p = model.params
    assert hfs_fitting.uncertainties_estimated(report)
    assert p["Al"].value == pytest.approx(243.3, abs=1.5)
    assert p["Au"].value == pytest.approx(268.4, abs=3)
    assert p["Bl"].value == pytest.approx(433, abs=15)
    assert p["centroid"].value == pytest.approx(-189.4, abs=5)
