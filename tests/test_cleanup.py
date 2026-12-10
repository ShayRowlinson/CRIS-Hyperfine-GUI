"""Tests for the cleanup: data paths, raw-data reading errors, shipped data files."""
import os

import pandas as pd
import pytest

import binning_pipeline as bp
import paths
from Dopplershift_analysis import Dopplershift_data


def test_data_folder_defaults_to_program_folder(monkeypatch):
    monkeypatch.delenv("CRIS_DATA_DIR", raising=False)
    assert paths.elements_dir() == os.path.join(paths.APP_DIR, "Elements")
    assert paths.results_dir(" in ", " 115 ") == os.path.join(paths.APP_DIR, "In_Results", "115")


def test_data_folder_can_be_moved(monkeypatch, tmp_path):
    monkeypatch.setenv("CRIS_DATA_DIR", str(tmp_path))
    assert paths.references_dir() == os.path.join(str(tmp_path), "References")
    assert paths.results_dir("Sb") == os.path.join(str(tmp_path), "Sb_Results")


def test_shipped_example_files_load():
    assert bp.exact_mass_from_elements("Sb", 123, paths.elements_dir()) > 122
    ref = pd.read_csv(os.path.join(paths.references_dir(), "Sb_123.csv"))
    assert {"A_l", "A_u", "B_l", "B_u", "mu", "Q", "I"} <= set(ref.columns)


def _D(tmp_path):
    return Dopplershift_data(mass=115, scan=1, voltage_scanning=False, wn_channel="wavenumber_1",
                             exact_mass=114.9, data_folder=str(tmp_path), save_data_path=str(tmp_path),
                             save_fig_path=str(tmp_path))


def test_empty_scan_folder_is_a_clear_error(tmp_path):
    with pytest.raises(FileNotFoundError, match="No CRIS data files"):
        _D(tmp_path).extract_raw_data(Dopplershift_data._devices, str(tmp_path) + os.sep)


def test_missing_optional_devices_are_quiet(tmp_path, capsys):
    D = _D(tmp_path)
    (tmp_path / "tagger_ds.csv").write_text("1.0;0;1;1;1;1;100\n2.0;0;2;1;1;1;200\n")
    (tmp_path / "wavemeter_ds.csv").write_text("1.5;0;13512.28;12578.85;0;0;0\n")
    data = D.extract_raw_data(Dopplershift_data._devices, str(tmp_path) + os.sep)
    assert capsys.readouterr().out == ""
    assert D._loaded_devices["tagger"] and not D._loaded_devices["diodes"]
    assert (data["wavenumber_1"] == 13512.28).all()      # filled in for every tagger row
    assert list(data["delta_t"]) == [0.05, 0.1]          # converted to microseconds


def test_unknown_iscool_filter(tmp_path):
    with pytest.raises(ValueError, match="Unknown ISCOOL filter"):
        _D(tmp_path).filter_scatter(pd.DataFrame({"iscool_voltage": [1.0]}), "iscool2", "median", 1.0)
