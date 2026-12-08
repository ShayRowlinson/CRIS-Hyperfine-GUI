"""GUI start-up checks. Skipped where tkinter or a display is not available."""
import os

import pytest

tk = pytest.importorskip("tkinter")


def _need_display():
    # The GUI modules select the TkAgg backend, which needs a display.
    try:
        root = tk.Tk()
        root.destroy()
    except tk.TclError:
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


@pytest.fixture
def app(tmp_path, monkeypatch):
    _need_display()
    monkeypatch.chdir(tmp_path)  # paths must not depend on the folder the GUI starts from
    import main_v3
    window = main_v3.MainGUI()
    window.update()
    yield window
    window.destroy()


def test_main_window_starts(app, tmp_path):
    assert set(app.notebook.tabs())
    assert os.listdir(tmp_path) == []   # starting the GUI writes nothing


def test_background_is_shared_between_fits(app):
    f = app.fitting_tab
    f.background_vars[1].set(0.25)
    assert f.background_vars[2].get() == 0.25
