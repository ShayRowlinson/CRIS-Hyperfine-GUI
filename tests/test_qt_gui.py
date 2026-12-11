"""The PySide6 interface (cris_gui), run without a screen."""
import os
import time

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6")
try:
    from PySide6.QtWidgets import QApplication  # noqa: E402
except ImportError as e:  # Qt's system libraries are missing
    pytest.skip(f"Qt cannot start here: {e}", allow_module_level=True)

import hfs_fitting  # noqa: E402

X = np.arange(-3000.0, 3000.0, 20.0)
TRUE = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=242.0, A_u=131.0, B_l=450.0, B_u=0.0, df=100.0, scale=0.02,
            FWHMg=60.0, FWHMl=15.0, intensities="racah")


@pytest.fixture(scope="module")
def window(tmp_path_factory):
    from PySide6.QtCore import QSettings
    folder = tmp_path_factory.mktemp("qt")
    QSettings.setPath(QSettings.IniFormat, QSettings.UserScope, str(folder))
    os.environ["CRIS_DATA_DIR"] = str(folder)
    from cris_gui.app import MainWindow, make_app
    app = make_app([])
    w = MainWindow(theme_name="light")
    w.show()
    app.processEvents()
    yield w
    w.close()


def scan_csv(path, seed=0, shift=0.0):
    rng = np.random.default_rng(seed)
    rate = hfs_fitting.build_hfs(dict(TRUE, df=100.0 + shift), 1).f(X) + 2e-4
    counts = rng.poisson(rate * 1000)
    with open(path, "w") as f:
        f.write("x;xerr;y;yerr;bunches\n")
        for x, n in zip(X, counts):
            f.write(f"{x};0;{n};{np.sqrt(max(n, 1))};1000\n")
    return str(path)


def wait(page):
    app = QApplication.instance()
    for _ in range(3000):
        app.processEvents()
        if not page.runner.busy:
            app.processEvents()
            return
        time.sleep(0.01)
    raise AssertionError("background job did not finish")


def test_window_has_four_pages_and_switches_theme(window):
    assert set(window.pages) == {"binning", "fitting", "centroid", "moments"}
    window.show_page("moments")
    assert window.stack.currentWidget() is window.pages["moments"]
    window.toggle_theme()
    assert window.theme.name == "dark"
    window.toggle_theme()
    assert window.theme.name == "light"


def test_open_auto_start_fit_and_save(window, tmp_path):
    page = window.pages["fitting"]
    page.element.setText("In")
    page.mass.setText("115")
    page.open_scan(scan_csv(tmp_path / "1234.csv"))
    assert page.session.scan.name == "1234"
    page.I.setValue(4.5)
    page.J_l.setValue(1.5)
    page.J_u.setValue(0.5)
    page.auto_start()
    wait(page)
    assert page.rows["A_l"].value() == pytest.approx(242.0, abs=5)
    page.statistics.set_value("Poisson")
    page.fit()
    wait(page)
    result = page.session.fits[1].result
    assert result is not None and result.stats["likelihood"] == "poisson"
    assert result.values["Al"][0] == pytest.approx(242.0, abs=2)
    assert page.values_table.rowCount() > 4
    assert page.rows["A_l"].value() == pytest.approx(result.values["Al"][0], abs=0.01)   # back in the slider
    path = page.save_result("1234", overwrite=True)
    assert os.path.exists(path)

    centroids = window.pages["centroid"]
    centroids.load("In", "115")
    assert centroids.summary is not None and len(centroids.summary.scans) == 1


def test_ratio_lock_follows_a_lower(window):
    page = window.pages["fitting"]
    page.rows["A_l"].set_value(200.0)
    page.rows["A_u"].set_value(100.0)
    page.lock_A.setChecked(True)
    page.rows["A_l"].set_value(300.0)
    assert page.rows["A_u"].value() == pytest.approx(150.0)
    assert page.session.fits[1].A_u == pytest.approx(150.0)
    page.lock_A.setChecked(False)


def test_fit_two_scans_together(window, tmp_path):
    page = window.pages["fitting"]
    paths = [scan_csv(tmp_path / f"{n}.csv", seed=n, shift=10 * n) for n in (1, 2)]
    page.several_scans(paths, "together")
    wait(page)
    assert "Simultaneous fit" in page.notes.toPlainText()


def test_binned_scan_goes_to_fitting(window):
    import pandas as pd
    binning = window.pages["binning"]
    counts = np.arange(30.0)
    binning.binned = pd.DataFrame({"x": np.linspace(-500, 500, 30), "xerr": 0.0, "y": counts,
                                   "yerr": np.sqrt(counts + 1), "bunches": 100.0})
    binning.provenance = {"scans": [{"scan_folder": "/data/scan_9999"}]}
    binning.element.setText("In")
    binning.mass.setText("113")
    binning.send_to_fitting()
    assert window.stack.currentWidget() is window.pages["fitting"]
    assert window.pages["fitting"].session.scan.name == "scan_9999"
    assert window.pages["fitting"].mass.text() == "113"


def test_parse_spins():
    from cris_gui.pages.fitting import parse_spins
    assert parse_spins("0.5-2.5", 115) == [0.5, 1.5, 2.5]
    assert parse_spins("1, 2") == [1.0, 2.0]
    with pytest.raises(ValueError):
        parse_spins("0.3")
