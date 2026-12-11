"""GUI start-up checks. Skipped where tkinter or a display is not available."""
import os

import pytest

tk = pytest.importorskip("tkinter")


_display = {}


def _need_display():
    # The GUI modules select the TkAgg backend, which needs a display.
    # Checked once: creating Tk again and again can fail on Windows CI.
    if "ok" not in _display:
        try:
            root = tk.Tk()
            root.destroy()
            _display["ok"] = True
        except tk.TclError:
            _display["ok"] = False
    if not _display["ok"]:
        pytest.skip("no display")


def test_wheel_steps():
    _need_display()
    from main_v3 import wheel_steps
    assert wheel_steps(120, "win32") == 1
    assert wheel_steps(-240, "win32") == -2
    assert wheel_steps(1, "aqua") == 1       # Tk 8.6 on macOS: small numbers per notch
    assert wheel_steps(-3, "aqua") == -3
    assert wheel_steps(120, "aqua") == 1     # newer Tk on macOS: multiples of 120
    assert wheel_steps(30, "win32") == 0.25  # touchpad: adds up over several events


@pytest.fixture(scope="module")
def app(tmp_path_factory):
    """One main window for all tests: creating Tk twice in a process can fail on Windows CI."""
    _need_display()
    folder = tmp_path_factory.mktemp("start")
    old = os.getcwd()
    os.chdir(folder)  # paths must not depend on the folder the GUI starts from
    try:
        import main_v3
        window = main_v3.MainGUI()
        window.update()
        window.start_folder = str(folder)
        yield window
        window.destroy()
    finally:
        os.chdir(old)


def test_main_window_starts(app):
    assert set(app.notebook.tabs())
    assert os.listdir(app.start_folder) == []   # starting the GUI writes nothing


def test_background_is_shared_between_fits(app):
    f = app.fitting_tab
    f.background_vars[1].set(0.25)
    assert f.background_vars[2].get() == 0.25


def test_fit_peaks_runs_in_background(app):
    import time

    import numpy as np
    import pandas as pd

    import hfs_fitting
    f = app.fitting_tab
    x = np.arange(-3000.0, 3000.0, 10.0)
    p = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=242.0, A_u=131.0, B_l=450.0, B_u=0.0, df=100.0, scale=8.0,
             FWHMg=60.0, FWHMl=15.0, intensities="racah")
    y = hfs_fitting.build_hfs(p, 1).f(x) + 0.05
    f.data = pd.DataFrame({"x": x, "xerr": 0.0, "y": y * 400, "yerr": np.sqrt(y * 400) + 1, "bunches": 400})
    f.I_vars[1].set(4.5)
    f.Jl_var.set(1.5)
    f.Ju_var.set(0.5)
    f.intensity_mode[1].set("Racah")
    for name, var in (("A_l", 240.0), ("A_u", 130.0), ("B_l", 440.0), ("B_u", 0.0)):
        getattr(f, f"{name}_vars")[1].set(var)
    f.df_vars[1].set(90.0)
    f.FWHMg_vars[1].set(60.0)
    f.FWHMl_vars[1].set(15.0)
    f.fit1_active.set(True)
    f.fit2_active.set(False)
    f._fit_peaks()
    assert f._busy and str(f._busy_buttons[1]["state"]) == "disabled"   # window free while it fits
    for _ in range(600):
        app.update()
        if not f._busy:
            break
        time.sleep(0.02)
    assert not f._busy and str(f._busy_buttons[1]["state"]) == "normal"
    assert f.A_l_vars[1].get() == pytest.approx(242.0, abs=1)          # fitted value back in the slider
    assert f.fits[1]["diagnostics"] == []


def test_fit_peaks_poisson(app):
    """Poisson statistics from the Fitting tab, with a bin that has no bunches."""
    import time

    import numpy as np
    import pandas as pd

    import hfs_fitting
    f = app.fitting_tab
    rng = np.random.default_rng(3)
    x = np.arange(-3000.0, 3000.0, 20.0)
    p = dict(I=4.5, J_l=1.5, J_u=0.5, A_l=242.0, A_u=131.0, B_l=450.0, B_u=0.0, df=100.0, scale=0.01,
             FWHMg=60.0, FWHMl=15.0, intensities="racah")
    bunches = np.full_like(x, 1000.0)
    bunches[5] = 0
    counts = rng.poisson((hfs_fitting.build_hfs(p, 1).f(x) + 2e-4) * bunches).astype(float)
    f.data = pd.DataFrame({"x": x, "xerr": 0.0, "y": counts, "yerr": np.sqrt(counts) + 1, "bunches": bunches})
    f.statistics_var.set("Poisson")
    f.background_vars[1].set(2e-4)
    f.scale_vars[1].set(0.01)
    for name, var in (("A_l", 240.0), ("A_u", 130.0), ("B_l", 440.0), ("B_u", 0.0)):
        getattr(f, f"{name}_vars")[1].set(var)
    f.df_vars[1].set(90.0)
    f.fit1_active.set(True)
    f.fit2_active.set(False)
    try:
        f._fit_peaks()
        for _ in range(600):
            app.update()
            if not f._busy:
                break
            time.sleep(0.02)
    finally:
        f.statistics_var.set("Chi-square")
    assert not f._busy
    assert f.fits[1]["fit_stats"]["likelihood"] == "poisson"
    assert f.A_l_vars[1].get() == pytest.approx(242.0, abs=5)
    assert len(f.model_at_data) == len(x)          # residuals still cover every bin
    assert "deviance/ndf" in f.fit_results_box.get("1.0", "end")
