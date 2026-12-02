"""Tests for binning_pipeline: config files and scan combination rules."""
import os

import pytest

import binning_pipeline as bp

CONFIG_DIR = os.path.join(os.path.dirname(__file__), "..", "configs")


@pytest.mark.parametrize("name", sorted(f for f in os.listdir(CONFIG_DIR) if f.endswith(".toml")))
def test_shipped_configs_load(name):
    cfg = bp.load_config(os.path.join(CONFIG_DIR, name))
    assert cfg.transition_wavenumber > 0


def test_config_round_trip(tmp_path):
    cfg = bp.ExperimentConfig(name="Test", transition_wavenumber=40506.421, harmonic=3,
                              noise_mode="bunch", tof_auto=False, tof_lower=10.0, tof_upper=13.0)
    path = tmp_path / "test.toml"
    bp.save_config(cfg, path)
    assert bp.load_config(path) == cfg


def test_config_rejects_unknown_keys(tmp_path):
    path = tmp_path / "bad.toml"
    path.write_text("transition_wavenumber = 1.0\nharmonc = 3\n")
    with pytest.raises(ValueError, match="harmonc"):
        bp.load_config(path)


def test_config_rejects_bad_noise_mode():
    with pytest.raises(ValueError):
        bp.ExperimentConfig(noise_mode="maybe").validate()


def test_incompatible_scans_are_refused():
    a = bp.ScanJob("a", "In", 115, 114.9, bp.ExperimentConfig(harmonic=3))
    b = bp.ScanJob("b", "In", 115, 114.9, bp.ExperimentConfig(harmonic=4))
    with pytest.raises(ValueError, match="harmonic"):
        bp.check_compatible([a, b])
