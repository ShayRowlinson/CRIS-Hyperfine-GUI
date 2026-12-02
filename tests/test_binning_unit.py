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
    ts = [100.0, 100.0, 100.0, 200.0]
    return pd.DataFrame({
        "timestamp_copy": ts,
        "channel": [1, 1, 3, 1],          # 1 = signal, 3 = noise
        "delta_t": [12.00, 17.00, 12.05, 12.00],
    }, index=pd.Index(ts, name="timestamp"))


def test_adv_cut_noise_current_behaviour():
    """Pins the behaviour of the code as it ran under pandas 2.

    When a signal count in a bunch coincides with a noise count, the whole bunch is
    dropped (the label-based .loc on the duplicated timestamp index hits every row of
    that bunch). Under pandas 3 the old chained assignment silently skipped the
    flagging, so results changed with the pandas version; this test guards against that.
    """
    D = make_D()
    out = D.AdvCutNoise(_noise_toy_data(), threshold=0.15)
    assert out.index.tolist() == [200.0]
    assert out["delta_t"].tolist() == [12.00]


@pytest.mark.xfail(strict=True, reason="Docstring intent: drop only the coinciding count, keep the rest "
                                      "of the bunch. Not yet implemented; needs a physics decision.")
def test_adv_cut_noise_intended_behaviour():
    D = make_D()
    out = D.AdvCutNoise(_noise_toy_data(), threshold=0.15)
    signal = out[out["channel"] == D._signal_ch]
    assert sorted(signal["delta_t"].tolist()) == [12.00, 17.00]
