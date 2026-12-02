"""Unit tests for binning steps, on small synthetic inputs."""
import numpy as np
import pandas as pd
import pytest

from Dopplershift_analysis import Dopplershift_data


def make_D():
    return Dopplershift_data(mass=115, scan=1, voltage_scanning=False, wn_channel="wavenumber_1",
                             exact_mass=114.903878, data_folder=".", save_data_path=".", save_fig_path=".")


def test_auto_tof_gate_brackets_peak():
    D = make_D()
    centers = np.arange(0.05, 30, 0.1)
    counts = (1000 * np.exp(-0.5 * ((centers - 17.8) / 0.8) ** 2)).astype(int) + 2
    lower, upper = D.auto_tof_gate(centers, counts)
    assert 15.0 < lower < 16.5
    assert 19.0 < upper < 20.6


def test_auto_tof_gate_rejects_narrow_spike():
    D = make_D()
    centers = np.arange(0.05, 30, 0.1)
    counts = np.zeros_like(centers, dtype=int)
    counts[50] = 1000  # single 0.1 us spike, like laser Q-switch noise
    with pytest.raises(RuntimeError):
        D.auto_tof_gate(centers, counts)


def test_manual_tof_gate_sets_gate_and_cuts():
    D = make_D()
    data = pd.DataFrame({"delta_t": [5.0, 12.0, 25.0, -0.005], "channel": [1, 1, 1, -1]})
    out = D.gate_tof(data, manual=[10, 13])
    assert D.tof_gate == (10.0, 13.0)
    assert (out["delta_t"] == 12.0).sum() == 1
    assert ((out["delta_t"] > 0) & ((out["delta_t"] < 10) | (out["delta_t"] > 13))).sum() == 0


def _noise_toy_data():
    # Bunch 100: signal at 12.00 coincides with noise at 12.05; signal at 17.00 does not.
    # Bunch 200: one clean signal count.
    # Bunch 300: signal at 17.00 and a noise count at 5.00 that does not coincide.
    ts = [100.0, 100.0, 100.0, 200.0, 300.0, 300.0]
    return pd.DataFrame({
        "timestamp_copy": ts,
        "bunch_no": [1, 1, 1, 2, 3, 3],
        "channel": [1, 1, 3, 1, 1, 3],          # 1 = signal, 3 = noise
        "delta_t": [12.00, 17.00, 12.05, 12.00, 17.00, 5.00],
    }, index=pd.Index(ts, name="timestamp"))


def _signal(out, D):
    s = out[out["channel"] == D._signal_ch]
    return sorted(zip(s["timestamp_copy"], s["delta_t"]))


def test_noise_veto_removes_only_coincident_count():
    D = make_D()
    out = D.AdvCutNoise(_noise_toy_data(), threshold=0.15)  # default mode is 'veto'
    assert _signal(out, D) == [(100.0, 17.00), (200.0, 12.00), (300.0, 17.00)]
    # Every bunch is still present, so exposure (bunch count) is unchanged.
    assert sorted(out["bunch_no"].unique()) == [1, 2, 3]


def test_noise_bunch_mode_drops_bunch_with_coincidence():
    D = make_D()
    out = D.AdvCutNoise(_noise_toy_data(), threshold=0.15, mode="bunch")
    assert _signal(out, D) == [(200.0, 12.00), (300.0, 17.00)]
    assert sorted(out["bunch_no"].unique()) == [2, 3]


def test_noise_legacy_mode_matches_version_3_0():
    """Version 3.0 dropped any bunch holding both a signal and a noise count, unless every
    row was within the window of a noise count (bunches 100 and 300 here)."""
    D = make_D()
    out = D.AdvCutNoise(_noise_toy_data(), threshold=0.15, mode="legacy")
    assert _signal(out, D) == [(200.0, 12.00)]
    assert sorted(out["bunch_no"].unique()) == [2]


def test_noise_mode_validation():
    D = make_D()
    with pytest.raises(ValueError):
        D.AdvCutNoise(_noise_toy_data(), threshold=0.15, mode="nonsense")
