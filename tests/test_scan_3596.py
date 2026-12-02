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


@pytest.fixture(scope="module")
def binned():
    from Dopplershift_analysis import Dopplershift_data
    folder = os.path.join(DATA, "scan_3596") + os.sep
    D = Dopplershift_data(mass=115, scan=1, voltage_scanning=False, wn_channel="wavenumber_1",
                          exact_mass=EXACT_MASS, data_folder=folder, save_data_path=folder, save_fig_path=folder)
    D._exact_mass = EXACT_MASS
    D._transition_wavenumber = TRANSITION
    D.bin_size_MHz = 10
    data = D.extract_raw_data(devices_to_read=D._devices, path=folder)
    data = D.AdvCutNoise(data, threshold=0.15)
    data = D.gate_tof(data, manual=False)
    data = D.filter_scatter(data, filename="iscool2", method="avg", ISCOOL_voltage_multiplier=10001.645)
    data = D.calibrate_CRIS_voltagemeter(data, calibration_factor=1.005030)
    data = D.gate_wavenumber(data, wavenumber=D._wn_channel)
    return D, D.bin_wm_data(data, freq_multiplier=3).reset_index(drop=True)


@pytest.fixture(scope="module")
def reference():
    return pd.read_csv(os.path.join(DATA, "3596.csv"), sep=";")


def test_auto_tof_gate(binned):
    D, _ = binned
    assert D.tof_gate == pytest.approx((15.65, 19.55), abs=1e-6)


def test_binning_matches_reference(binned, reference):
    _, b = binned
    assert len(b) == len(reference) == 396
    np.testing.assert_array_equal(b["y"].to_numpy(), reference["y"].to_numpy())
    np.testing.assert_allclose(b["x"].to_numpy(), reference["x"].to_numpy(), atol=0.01)
    np.testing.assert_allclose(b["yerr"].to_numpy(), reference["yerr"].to_numpy(), rtol=1e-9)
    # One bunch can land in a neighbouring bin through rounding at a bin edge.
    assert b["bunches"].sum() == reference["bunches"].sum()
    assert np.abs(b["bunches"].to_numpy() - reference["bunches"].to_numpy()).max() <= 1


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
