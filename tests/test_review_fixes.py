"""Tests for the fixes from the code review (moments, wavemeter correction, ISCOOL, binning)."""
import os

import numpy as np
import pandas as pd
import pytest
from uncertainties import ufloat

import binning_pipeline as bp
from Dopplershift_analysis import CM_TO_MHZ, Dopplershift_data


# --- Moments ---------------------------------------------------------------

def _in115_reference():
    # In-115 values with B_u = 0 (J = 1/2 upper state), as in References/In_115.csv
    ref = dict(A_l_ref=ufloat(242.5, 0.5), A_u_ref=ufloat(131.4, 0.5),
               B_l_ref=ufloat(450.0, 5.0), B_u_ref=ufloat(0.0, 0.0))
    return ref, ufloat(5.5408, 0.0002), ufloat(0.77, 0.01)


def test_moments_with_zero_reference_constant():
    from moments import compute_moments
    ref, mu_ref, Q_ref = _in115_reference()
    scan = dict(A_l=ufloat(242.5, 0.5), A_u=ufloat(131.4, 0.5), B_l=ufloat(450.0, 5.0), B_u=ufloat(0.0, 0.0))
    m = compute_moments(4.5, 4.5, mu_ref, Q_ref, ref, scan)
    assert m["Q_u"] is None                      # B_u_ref = 0: cannot be worked out
    assert m["mu_l"].n == pytest.approx(5.5408)  # the others still are
    assert m["mu_u"].n == pytest.approx(5.5408)
    assert m["Q_l"].n == pytest.approx(0.77)


def test_moments_scale_with_spin_and_A():
    from moments import compute_moments
    ref, mu_ref, Q_ref = _in115_reference()
    scan = dict(A_l=ufloat(121.25, 0.1), A_u=ufloat(65.7, 0.1), B_l=ufloat(900.0, 5.0), B_u=ufloat(0.0, 0.0))
    m = compute_moments(1.0, 4.5, mu_ref, Q_ref, ref, scan)
    assert m["mu_l"].n == pytest.approx(5.5408 * 0.5 / 4.5)
    assert m["Q_l"].n == pytest.approx(2 * 0.77)


def test_moments_without_spin_give_no_mu():
    from moments import compute_moments
    ref, mu_ref, Q_ref = _in115_reference()
    scan = dict(A_l=ufloat(1, 0), A_u=ufloat(1, 0), B_l=ufloat(1, 0), B_u=ufloat(0, 0))
    m = compute_moments(None, 4.5, mu_ref, Q_ref, ref, scan)
    assert m["mu_l"] is None and m["mu_u"] is None
    assert m["Q_l"] is not None


# --- Wavemeter reference correction ---------------------------------------

def _wm_frame(ref_values, spec=10000.0):
    n = len(ref_values)
    return pd.DataFrame({"wavenumber_1": np.full(n, spec), "wavenumber_2": np.asarray(ref_values, float)})


def test_correction_off_by_default():
    data = _wm_frame([12816.47046] * 5)
    out, summary = bp.apply_reference_correction(data, bp.ExperimentConfig())
    assert summary is None
    assert (out["wavenumber_1"] == 10000.0).all()


def test_correction_subtracts_mean_reference_offset():
    cfg = bp.ExperimentConfig(wavemeter_correction=True)
    drift = np.array([0.0, 1e-4, 2e-4, 3e-4])         # cm^-1, up to 9 MHz
    data = _wm_frame(cfg.reference_wavenumber + drift)
    out, summary = bp.apply_reference_correction(data, cfg)
    np.testing.assert_allclose(out["wavenumber_1"], 10000.0 - 1.5e-4, rtol=0, atol=1e-9)
    assert summary["mean_correction_MHz"] == pytest.approx(1.5e-4 * CM_TO_MHZ, abs=1e-3)
    assert (data["wavenumber_1"] == 10000.0).all()     # the input is not changed


def test_correction_refuses_wrong_reference_line():
    cfg = bp.ExperimentConfig(wavemeter_correction=True)   # D2 value
    data = _wm_frame([12578.84885] * 5)                     # but the channel reads D1
    with pytest.raises(ValueError, match="from the reference wavenumber"):
        bp.apply_reference_correction(data, cfg)


def test_correction_refuses_lost_lock():
    cfg = bp.ExperimentConfig(wavemeter_correction=True)
    data = _wm_frame([cfg.reference_wavenumber] * 4 + [cfg.reference_wavenumber + 0.002])  # 60 MHz jump
    with pytest.raises(ValueError, match="lost its lock"):
        bp.apply_reference_correction(data, cfg)


def test_correction_channels_must_differ():
    with pytest.raises(ValueError):
        bp.ExperimentConfig(wavemeter_correction=True, reference_channel="wavenumber_1").validate()


def test_correction_settings_round_trip(tmp_path):
    cfg = bp.ExperimentConfig(wavemeter_correction=True, reference_wavenumber=12578.84851)
    path = tmp_path / "c.toml"
    bp.save_config(cfg, str(path))
    assert bp.load_config(str(path)) == cfg


def test_shipped_configs_load():
    folder = os.path.join(os.path.dirname(__file__), "..", "configs")
    for name in os.listdir(folder):
        if name.endswith(".toml"):
            assert bp.load_config(os.path.join(folder, name)).wavemeter_correction is False


# --- Dopplershift_data ----------------------------------------------------

def test_creating_D_writes_no_folders(tmp_path):
    D = Dopplershift_data(mass=115, scan=1, voltage_scanning=False, wn_channel="wavenumber_1",
                          exact_mass=114.9, data_folder=str(tmp_path), save_data_path=str(tmp_path),
                          save_fig_path=str(tmp_path))
    assert os.listdir(tmp_path) == []
    D.save_data(pd.DataFrame({"x": [1]}))
    assert os.path.isfile(os.path.join(tmp_path, "115", "1.csv"))


def test_loaded_devices_not_shared(tmp_path):
    kw = dict(mass=115, voltage_scanning=False, wn_channel="wavenumber_1", exact_mass=114.9,
              data_folder=str(tmp_path), save_data_path=str(tmp_path), save_fig_path=str(tmp_path))
    a, b = Dopplershift_data(scan=1, **kw), Dopplershift_data(scan=2, **kw)
    a._loaded_devices["cec_voltage"] = True
    assert "cec_voltage" not in b._loaded_devices


def test_missing_wavenumber_channel_is_a_clear_error(tmp_path):
    D = Dopplershift_data(mass=115, scan=1, voltage_scanning=False, wn_channel="wavenumber_3",
                          exact_mass=114.9, data_folder=str(tmp_path), save_data_path=str(tmp_path),
                          save_fig_path=str(tmp_path))
    data = pd.DataFrame({"wavenumber_1": [1.0], "voltage": [0.0]})
    with pytest.raises(ValueError, match="wavenumber_3"):
        D.gate_wavenumber(data, "wavenumber_3")
    with pytest.raises(ValueError, match="wavenumber_3"):
        D.dopplershift_wn(data, 3)


def test_bin_width_is_exact():
    assert Dopplershift_data.mhz_to_cm * CM_TO_MHZ == pytest.approx(1.0, rel=1e-12)


# --- ISCOOL filter ----------------------------------------------------------

def _write_iscool(folder, mass, scan, t, v):
    d = folder / str(mass) / f"scan_{scan}"
    d.mkdir(parents=True)
    pd.DataFrame({"t": t, "o": 0.0, "v": v}).to_csv(d / "iscool2_ds.csv", sep=";", header=False, index=False)


def test_iscool_spline_holds_end_values(tmp_path):
    from interpolate_ISCOOL import filter_ISCOOL
    _write_iscool(tmp_path, 115, 1, [100.0, 110.0], [3.0, 3.2])
    _write_iscool(tmp_path, 115, 2, [120.0, 130.0], [3.1, 3.1])
    (tmp_path / "not_a_mass").mkdir()
    f = filter_ISCOOL(str(tmp_path), [1, 999], filename="iscool2", ISCOOL_voltage_multiplier=10.0)
    assert f(105.0) == pytest.approx(31.0)
    assert f(50.0) == pytest.approx(30.0)    # before the first reading: first value, not a line
    assert f(1e6) == pytest.approx(31.0)     # after the last reading: last value


def test_iscool_no_files_is_a_clear_error(tmp_path):
    from interpolate_ISCOOL import get_array_iscool
    (tmp_path / "115").mkdir()
    with pytest.raises(FileNotFoundError):
        get_array_iscool(str(tmp_path), [1, 999], "iscool2")


# --- Auto start fallback ----------------------------------------------------

def test_auto_start_fallback_keeps_A_ratio(monkeypatch):
    import auto_start

    def no_assignment(*a, **k):
        raise RuntimeError("too few peaks")
    seen = []

    def record(x, y, yerr, I, J_l, J_u, values, **k):
        seen.append(dict(values))
        raise RuntimeError("stop here")
    monkeypatch.setattr(auto_start, "assignment_search", no_assignment)
    monkeypatch.setattr(auto_start, "staged_fit", record)
    x = np.linspace(-3000, 3000, 300)
    y = np.exp(-0.5 * (x / 30) ** 2) + np.exp(-0.5 * ((x - 900) / 30) ** 2) + 0.01
    with pytest.raises(RuntimeError, match="None of the candidate fits converged"):
        auto_start.auto_fit(x, y, np.full_like(x, 0.05), 4.5, 1.5, 0.5, A_ratio=0.5419)
    assert seen
    for values in seen:
        assert values["Au"] == pytest.approx(0.5419 * values["Al"])


def test_auto_start_no_grid_fallback_when_excluding_lines(monkeypatch):
    import auto_start

    def no_assignment(*a, **k):
        raise RuntimeError("No peaks left after removing the other state's lines")
    monkeypatch.setattr(auto_start, "assignment_search", no_assignment)
    monkeypatch.setattr(auto_start, "pattern_search", lambda *a, **k: pytest.fail("grid search used"))
    x = np.linspace(-3000, 3000, 300)
    with pytest.raises(RuntimeError, match="No peaks left"):
        auto_start.auto_fit(x, np.ones_like(x), np.ones_like(x), 4.5, 1.5, 0.5, exclude=[0.0])


def test_parse_spins():
    from fitting_v3 import parse_spins
    assert parse_spins("0.5-2.5", 115) == [0.5, 1.5, 2.5]
    assert parse_spins("0-2", 112) == [0.0, 1.0, 2.0]
    assert parse_spins("1, 2.5; 4") == [1.0, 2.5, 4.0]
    with pytest.raises(ValueError):
        parse_spins("1.3")
