"""Fits of several scans and the spin helper (multi_fit.py)."""
import numpy as np
import pytest

import hfs_fitting
import multi_fit

X = np.arange(-3000.0, 3000.0, 20.0)
R = 131.41 / 242.5
TRUE = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=241.6, A_u=R * 241.6, B_l=447.3, B_u=0.0, FWHMg=60.0, FWHMl=10.0,
            racah=True)
START = dict(TRUE, A_l=235.0, A_u=R * 235.0, B_l=430.0, df=110.0, scale=0.01)


def simulate(seed, centroid, scale, I=4.5):
    rng = np.random.default_rng(seed)
    p = dict(TRUE, I=I, df=centroid, scale=scale)
    rate = hfs_fitting.evaluate(X, [hfs_fitting.build_hfs(p, 1)], 2e-4, X)
    bunches = np.full_like(X, 1000.0)
    counts = rng.poisson(rate * bunches).astype(float)
    return multi_fit.Scan(f"s{seed}", X, counts, np.sqrt(np.maximum(counts, 1)), bunches)


SCANS = [simulate(1, 100.0, 0.01), simulate(2, 130.0, 0.02), simulate(3, 90.0, 0.005)]


@pytest.mark.parametrize("likelihood", ["chi2", "poisson"])
def test_fit_together_shares_a_and_b(likelihood):
    _, table = multi_fit.fit_together(SCANS, START, A_ratio=R, likelihood=likelihood)
    assert len(table) == 3
    assert table["Al"].nunique() == 1 and table["Bl"].nunique() == 1      # shared
    first = table.iloc[0]
    assert abs(first["Al"] - 241.6) < 4 * first["Al_err"]
    assert abs(first["Bl"] - 447.3) < 4 * first["Bl_err"]
    for (_, row), truth in zip(table.iterrows(), (100.0, 130.0, 90.0)):  # own centroids
        assert abs(row["centroid"] - truth) < 4 * row["centroid_err"]
    assert table["statistics"].iloc[0] == likelihood


def test_fit_together_beats_single_scans():
    _, together = multi_fit.fit_together(SCANS, START, A_ratio=R, likelihood="poisson")
    each = multi_fit.fit_each(SCANS, START, A_ratio=R, likelihood="poisson")
    assert together["Al_err"].iloc[0] < each["Al_err"].min()


def test_shared_centroid():
    _, table = multi_fit.fit_together(SCANS[:2], START, A_ratio=R, share_centroid=True)
    assert table["centroid"].nunique() == 1


def test_fit_each_keeps_going_after_a_bad_scan():
    empty = multi_fit.Scan("empty", X, np.zeros_like(X), np.ones_like(X), np.zeros_like(X))
    table = multi_fit.fit_each([SCANS[0], empty, SCANS[1]], START, A_ratio=R)
    assert list(table["scan"]) == ["s1", "empty", "s2"]
    assert table["note"].iloc[1].startswith("skipped")
    assert abs(table["Al"].iloc[2] - 241.6) < 5


def test_weighted_mean():
    mean, err, n = multi_fit.weighted_mean([1.0, 3.0], [1.0, 1.0])
    assert mean == pytest.approx(2.0) and n == 2
    assert err == pytest.approx(np.sqrt(0.5) * np.sqrt(2.0))   # scaled up for the scatter
    mean, err, n = multi_fit.weighted_mean([1.0, 1.0, 5.0], [0.1, 0.1, None])
    assert (mean, n) == (pytest.approx(1.0), 2)


def test_read_scan(tmp_path):
    path = tmp_path / "1234.csv"
    path.write_text("x;xerr;y;yerr;bunches\n1;0;3;2;10\n2;0;0;1.8;0\n")
    scan = multi_fit.read_scan(str(path))
    assert scan.name == "1234"
    x, y, _ = scan.spectrum()
    assert list(x) == [1.0] and list(y) == [0.3]          # the bin without bunches is left out
    (tmp_path / "bad.csv").write_text("a,b\n1,2\n")
    with pytest.raises(ValueError, match="needs the columns"):
        multi_fit.read_scan(str(tmp_path / "bad.csv"))


def test_candidate_spins():
    assert multi_fit.candidate_spins(115, 0.5, 4.5) == [0.5, 1.5, 2.5, 3.5, 4.5]
    assert multi_fit.candidate_spins(112, 0, 3) == [0.0, 1.0, 2.0, 3.0]
    assert len(multi_fit.candidate_spins(None, 0, 2)) == 5


def test_spin_scan_finds_a_clear_spin():
    """I = 1/2 has fewer lines than I = 9/2 for J = 3/2 -> 1/2, so it must lose clearly."""
    scan = simulate(7, 100.0, 0.05)
    x, y, yerr = scan.spectrum()
    results = multi_fit.spin_scan(x, y, yerr, 1.5, 0.5, [0.5, 1.5, 4.5], A_ratio=R,
                                  counts=scan.counts, bunches=scan.bunches)
    assert results[0].I == 4.5
    assert results[0].delta_aic == 0
    assert {r.I: r.delta_aic for r in results}[0.5] > 10


def test_parse_spins():
    assert multi_fit.parse_spins("0.5-2.5", 115) == [0.5, 1.5, 2.5]
    assert multi_fit.parse_spins("0-2", 112) == [0.0, 1.0, 2.0]
    assert multi_fit.parse_spins("1, 2.5; 4") == [1.0, 2.5, 4.0]
    with pytest.raises(ValueError):
        multi_fit.parse_spins("1.3")
