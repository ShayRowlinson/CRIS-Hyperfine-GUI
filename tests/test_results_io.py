"""Results files (results_io.py)."""
import pandas as pd
import pytest

import results_io


@pytest.fixture
def data(tmp_path, monkeypatch):
    monkeypatch.setenv("CRIS_DATA_DIR", str(tmp_path))
    (tmp_path / "Elements").mkdir()
    (tmp_path / "Elements" / "In.csv").write_text("Mass,ExactMass,A_l,A_u,B_l,B_u,I,centroid\n"
                                                  "113,112.9,241.2,130.6,443.4,,9/2,-600\n")
    (tmp_path / "References").mkdir()
    (tmp_path / "References" / "In_115.csv").write_text(
        "﻿A_l,A_l_err,A_u,A_u_err,B_l,B_l_err,B_u,mu,mu_err,Q,Q_err,I\n241.6,0.1,130.9,0.2,449.6,0.5,0,"
        "5.5408,0.0002,0.81,0.05,4.5\n", encoding="utf-8")
    return tmp_path


def _row(scan, centroid, err=0.5):
    return dict(scan=scan, I="", A_l=240.0, A_l_err=0.2, A_u=130.0, A_u_err=0.1, B_l=445.0, B_l_err=2.0,
                B_u=0.0, B_u_err="", centroid=centroid, centroid_err=err)


def test_save_and_replace_fits(data):
    results_io.save_fit_row("In", 113, _row("101", 10.0))
    results_io.save_fit_row("In", 113, _row("102", 12.0))
    with pytest.raises(FileExistsError):
        results_io.save_fit_row("In", 113, _row("101", 99.0))
    results_io.save_fit_row("In", 113, _row("101", 11.0), overwrite=True)
    df = results_io.load_saved_parameters("In", 113)
    assert sorted(df["scan"]) == ["101", "102"]
    assert float(df[df["scan"] == "101"]["centroid"].iloc[0]) == 11.0


def test_centroid_summary(data):
    for scan, c in (("3", 14.0), ("1", 10.0), ("2", 12.0)):
        results_io.save_fit_row("In", 113, _row(scan, c))
    s = results_io.centroid_summary("In", 113)
    assert list(s.scans) == [1, 2, 3]
    assert s.mean == pytest.approx(12.0)
    assert s.weighted
    assert s.mean_error > 0.5 / 3 ** 0.5      # scaled up: the scans scatter more than their errors


def test_scan_constants_take_the_spin_from_the_isotope_table(data):
    results_io.save_fit_row("In", 113, _row("5", 1.0))
    constants, spin = results_io.scan_constants("In", 113, "5")
    assert spin == 4.5
    assert constants["A_l"].n == 240.0 and constants["A_l"].s == pytest.approx(0.2)
    assert constants["B_u"] == 0.0           # exact zero stays a plain number


def test_reference_and_moments(data):
    from moments import compute_moments
    ref = results_io.load_reference("In", 115)
    assert ref["I_ref"] == 4.5 and ref["mu_ref"].n == pytest.approx(5.5408)
    results_io.save_fit_row("In", 113, _row("5", 1.0))
    constants, spin = results_io.scan_constants("In", 113, "5")
    m = compute_moments(spin, ref["I_ref"], ref["mu_ref"], ref["Q_ref"],
                        {k: ref[k] for k in ("A_l_ref", "A_u_ref", "B_l_ref", "B_u_ref")}, constants)
    assert m["Q_u"] is None
    path = results_io.save_moments("In", 113, "5", spin, m)
    results_io.save_moments("In", 113, "5", spin, m)            # replaced, not added
    assert len(pd.read_csv(path)) == 1
    table, skipped = results_io.moments_by_isotope("In")
    assert list(table["mass"]) == [113] and not skipped
    assert table["mu_l"].iloc[0] == pytest.approx(m["mu_l"].n)


def test_parse_spin_and_uvalue():
    assert results_io.parse_spin("9/2") == 4.5
    assert results_io.parse_spin("") is None
    assert results_io.uvalue("", "") == 0.0
    with pytest.raises(ValueError):
        results_io.uvalue("abc")
