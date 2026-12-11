"""Reusable building blocks: cards, page headers, segmented controls, parameter rows,
plot canvases, icons and a background task runner."""
import traceback

import matplotlib
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from PySide6.QtCore import QByteArray, QObject, QRectF, QRunnable, QSize, Qt, QThreadPool, QTimer, Signal  # noqa: E402
from PySide6.QtGui import QIcon, QPainter, QPixmap  # noqa: E402
from PySide6.QtSvg import QSvgRenderer  # noqa: E402
from PySide6.QtWidgets import (  # noqa: E402
    QButtonGroup, QCheckBox, QDoubleSpinBox, QFrame, QHBoxLayout, QLabel,
    QPushButton, QSizePolicy, QSlider, QVBoxLayout, QWidget,
)

# ---------------------------------------------------------------- icons (24 px line icons)

_ICONS = {
    "binning": '<path d="M3 3v18h18"/><path d="M7 16v-5"/><path d="M11 16V8"/><path d="M15 16v-3"/><path d="M19 16V6"/>',
    "fitting": '<path d="M3 17c2 0 2.5-10 4.5-10S10 17 12 17s2.5-6 4.5-6S19 17 21 17"/>',
    "centroid": '<circle cx="12" cy="12" r="8"/><circle cx="12" cy="12" r="3"/><path d="M12 2v3M12 19v3M2 12h3M19 12h3"/>',
    "moments": '<circle cx="12" cy="12" r="1.5"/><ellipse cx="12" cy="12" rx="9" ry="3.6"/>'
               '<ellipse cx="12" cy="12" rx="9" ry="3.6" transform="rotate(60 12 12)"/>'
               '<ellipse cx="12" cy="12" rx="9" ry="3.6" transform="rotate(120 12 12)"/>',
    "moon": '<path d="M20 14.5A8 8 0 1 1 9.5 4a6.5 6.5 0 0 0 10.5 10.5z"/>',
    "sun": '<circle cx="12" cy="12" r="4"/><path d="M12 2v2M12 20v2M4.9 4.9l1.4 1.4M17.7 17.7l1.4 1.4M2 12h2M20 12h2'
           'M4.9 19.1l1.4-1.4M17.7 6.3l1.4-1.4"/>',
    "open": '<path d="M3 7a2 2 0 0 1 2-2h4l2 2h8a2 2 0 0 1 2 2v8a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2z"/>',
    "wand": '<path d="M15 4V2M15 10V8M11 6h2M17 6h2"/><path d="M3 21l12-12"/><path d="M19 13v2M18 14h2"/>',
    "play": '<path d="M7 4l13 8-13 8z"/>',
    "more": '<circle cx="5" cy="12" r="1"/><circle cx="12" cy="12" r="1"/><circle cx="19" cy="12" r="1"/>',
    "save": '<path d="M5 3h11l5 5v11a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2V5a2 2 0 0 1 2-2z"/><path d="M7 3v5h8"/>'
            '<path d="M7 21v-7h10v7"/>',
    "lock": '<rect x="5" y="11" width="14" height="10" rx="2"/><path d="M8 11V7a4 4 0 0 1 8 0v4"/>',
    "unlock": '<rect x="5" y="11" width="14" height="10" rx="2"/><path d="M8 11V7a4 4 0 0 1 7.5-2"/>',
    "plus": '<path d="M12 5v14M5 12h14"/>',
    "minus": '<path d="M5 12h14"/>',
    "export": '<path d="M12 15V3"/><path d="M7 8l5-5 5 5"/><path d="M5 15v4a2 2 0 0 0 2 2h10a2 2 0 0 0 2-2v-4"/>',
    "send": '<path d="M4 12h14"/><path d="M13 6l6 6-6 6"/>',
    "home": '<path d="M3 11l9-8 9 8"/><path d="M5 10v10h14V10"/>',
    "move": '<path d="M12 2v20M2 12h20"/><path d="M9 5l3-3 3 3M9 19l3 3 3-3M5 9l-3 3 3 3M19 9l3 3-3 3"/>',
    "zoom": '<circle cx="11" cy="11" r="7"/><path d="M21 21l-5-5"/><path d="M11 8v6M8 11h6"/>',
    "image": '<rect x="3" y="4" width="18" height="16" rx="2"/><circle cx="9" cy="10" r="2"/>'
             '<path d="M21 16l-5-5-9 9"/>',
    "eye": '<path d="M2 12s3.5-7 10-7 10 7 10 7-3.5 7-10 7S2 12 2 12z"/><circle cx="12" cy="12" r="3"/>',
}


def icon(name, color="#64748b", size=20):
    """A QIcon from the built-in line icons, drawn in one colour."""
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" fill="none" stroke="{color}" '
           f'stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round">{_ICONS[name]}</svg>')
    renderer = QSvgRenderer(QByteArray(svg.encode()))
    pixmap = QPixmap(size * 2, size * 2)
    pixmap.fill(Qt.transparent)
    painter = QPainter(pixmap)
    renderer.render(painter, QRectF(0, 0, size * 2, size * 2))
    painter.end()
    pixmap.setDevicePixelRatio(2)
    return QIcon(pixmap)


# ---------------------------------------------------------------- layout pieces

class Card(QFrame):
    """A rounded white panel with an optional title, hint and actions on the right."""

    def __init__(self, title=None, hint=None, parent=None, padding=16):
        super().__init__(parent)
        self.setObjectName("Card")
        self.outer = QVBoxLayout(self)
        self.outer.setContentsMargins(padding, padding - 2, padding, padding)
        self.outer.setSpacing(10)
        self.header = None
        if title:
            self.header = QHBoxLayout()
            self.header.setSpacing(8)
            heading = QVBoxLayout()
            heading.setSpacing(1)
            self.title_label = QLabel(title)
            self.title_label.setObjectName("CardTitle")
            heading.addWidget(self.title_label)
            if hint:
                hint_label = QLabel(hint)
                hint_label.setObjectName("CardHint")
                hint_label.setWordWrap(True)
                heading.addWidget(hint_label)
            self.header.addLayout(heading, 1)
            self.outer.addLayout(self.header)
        self.body = QVBoxLayout()
        self.body.setSpacing(8)
        self.outer.addLayout(self.body, 1)

    def add_action(self, widget):
        if self.header is not None:
            self.header.addWidget(widget, 0, Qt.AlignTop)

    def add(self, widget_or_layout, stretch=0):
        if isinstance(widget_or_layout, QWidget):
            self.body.addWidget(widget_or_layout, stretch)
        else:
            self.body.addLayout(widget_or_layout, stretch)
        return widget_or_layout


class PageHeader(QWidget):
    def __init__(self, title, subtitle, parent=None):
        super().__init__(parent)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        text = QVBoxLayout()
        text.setSpacing(2)
        t = QLabel(title)
        t.setObjectName("PageTitle")
        s = QLabel(subtitle)
        s.setObjectName("PageSubtitle")
        text.addWidget(t)
        text.addWidget(s)
        layout.addLayout(text, 1)
        self.actions = QHBoxLayout()
        self.actions.setSpacing(8)
        layout.addLayout(self.actions)


def button(text, kind=None, icon_name=None, tooltip=None, icon_color=None):
    b = QPushButton(text)
    if kind:
        b.setProperty("kind", kind)
    if icon_name:
        b.setIcon(icon(icon_name, icon_color or ("#ffffff" if kind == "primary" else "#64748b"), 18))
        b.setIconSize(QSize(16, 16))
    if tooltip:
        b.setToolTip(tooltip)
    b.setCursor(Qt.PointingHandCursor)
    return b


def muted(text, wrap=True):
    label = QLabel(text)
    label.setProperty("muted", True)
    label.setWordWrap(wrap)
    return label


class Segmented(QWidget):
    """A row of mutually exclusive buttons, like a macOS segmented control."""
    changed = Signal(str)

    def __init__(self, options, parent=None):
        super().__init__(parent)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.group = QButtonGroup(self)
        self.group.setExclusive(True)
        self.buttons = {}
        for i, option in enumerate(options):
            b = QPushButton(option)
            b.setCheckable(True)
            b.setProperty("segment", True)
            b.setProperty("first", i == 0)
            b.setProperty("last", i == len(options) - 1)
            b.setCursor(Qt.PointingHandCursor)
            self.group.addButton(b)
            layout.addWidget(b)
            self.buttons[option] = b
            b.toggled.connect(lambda on, o=option: on and self.changed.emit(o))
        self.buttons[options[0]].setChecked(True)

    def value(self):
        return next(o for o, b in self.buttons.items() if b.isChecked())

    def set_value(self, option):
        self.buttons[option].setChecked(True)


class Metric(QWidget):
    """A big number with a small caption, e.g. on result cards."""

    def __init__(self, caption, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.caption = QLabel(caption)
        self.caption.setProperty("role", "metric-label")
        self.value = QLabel("–")
        self.value.setProperty("role", "metric")
        self.value.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.detail = QLabel("")
        self.detail.setProperty("muted", True)
        layout.addWidget(self.caption)
        layout.addWidget(self.value)
        layout.addWidget(self.detail)

    def set(self, value, detail=""):
        self.value.setText(value)
        self.detail.setText(detail)


class ParamRow(QWidget):
    """Label, slider, number box and an optional 'fixed' lock, all kept in step.

    The slider gives coarse control over [lo, hi]; the number box takes any value and
    stretches the slider range to include it.
    """
    valueChanged = Signal(float)

    STEPS = 1000

    def __init__(self, label, lo=-2000.0, hi=2000.0, decimals=3, lockable=False, unit="", parent=None):
        super().__init__(parent)
        self.lo, self.hi = float(lo), float(hi)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(8)
        self.label = QLabel(label)
        self.label.setMinimumWidth(96)
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(0, self.STEPS)
        self.slider.setMinimumWidth(90)
        self.spin = QDoubleSpinBox()
        self.spin.setRange(-1e9, 1e9)
        self.spin.setDecimals(decimals)
        self.spin.setKeyboardTracking(False)
        self.spin.setMinimumWidth(92)
        self.spin.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        if unit:
            self.spin.setSuffix(f" {unit}")
        self.spin.setButtonSymbols(QDoubleSpinBox.NoButtons)
        layout.addWidget(self.label)
        layout.addWidget(self.slider, 1)
        layout.addWidget(self.spin)
        self.lock = None
        if lockable:
            self.lock = QCheckBox()
            self.lock.setToolTip("Fixed: keep this value during the fit")
            layout.addWidget(self.lock)
        else:
            spacer = QWidget()
            spacer.setFixedWidth(24)
            layout.addWidget(spacer)
        self._syncing = False
        self.slider.valueChanged.connect(self._from_slider)
        self.spin.valueChanged.connect(self._from_spin)

    def _from_slider(self, step):
        if self._syncing:
            return
        value = self.lo + (self.hi - self.lo) * step / self.STEPS
        self._syncing = True
        self.spin.setValue(value)
        self._syncing = False
        self.valueChanged.emit(self.spin.value())

    def _from_spin(self, value):
        if self._syncing:
            return
        self._place_slider(value)
        self.valueChanged.emit(value)

    def _place_slider(self, value):
        if value < self.lo or value > self.hi:
            span = max(self.hi - self.lo, abs(value) or 1.0)
            self.lo, self.hi = min(self.lo, value - 0.1 * span), max(self.hi, value + 0.1 * span)
        self._syncing = True
        self.slider.setValue(round((value - self.lo) / (self.hi - self.lo) * self.STEPS))
        self._syncing = False

    def set_range(self, lo, hi):
        self.lo, self.hi = float(lo), float(hi)
        self._place_slider(self.value())

    def value(self):
        return float(self.spin.value())

    def set_value(self, value, emit=True):
        self._syncing = True
        self.spin.setValue(float(value))
        self._syncing = False
        self._place_slider(float(value))
        if emit:
            self.valueChanged.emit(float(value))

    def locked(self):
        return bool(self.lock and self.lock.isChecked())

    def setEnabled(self, enabled):  # noqa: N802 (Qt naming)
        self.slider.setEnabled(enabled)
        self.spin.setEnabled(enabled)


class PlotCanvas(QWidget):
    """A Matplotlib figure with a slim navigation toolbar."""

    def __init__(self, parent=None, toolbar=True, height=4.0):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        self.figure = Figure(figsize=(7, height), dpi=100, layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.canvas.setStyleSheet("background: transparent;")
        layout.addWidget(self.canvas, 1)
        self.toolbar = None
        self.tool_buttons = {}
        if toolbar:
            # Matplotlib's toolbar does the work; it stays hidden behind a row of small buttons
            # that match the rest of the interface.
            self.toolbar = NavigationToolbar2QT(self.canvas, self)
            self.toolbar.hide()
            row = QHBoxLayout()
            row.setContentsMargins(0, 0, 0, 0)
            row.setSpacing(2)
            for key, icon_name, tip, action in (("home", "home", "Reset the view", self.toolbar.home),
                                                ("pan", "move", "Pan: drag to move, right-drag to stretch",
                                                 self.toolbar.pan),
                                                ("zoom", "zoom", "Zoom: drag a rectangle", self.toolbar.zoom),
                                                ("save", "image", "Save the plot as an image",
                                                 self.toolbar.save_figure)):
                b = QPushButton()
                b.setProperty("kind", "ghost")
                b.setToolTip(tip)
                b.setFixedSize(30, 28)
                b.setCursor(Qt.PointingHandCursor)
                b.setCheckable(key in ("pan", "zoom"))
                b.clicked.connect(lambda _=False, a=action, k=key: self._tool(a, k))
                row.addWidget(b)
                self.tool_buttons[key] = (b, icon_name)
            row.addStretch(1)
            layout.addLayout(row)
            self.set_icon_color("#64748b")

    def _tool(self, action, key):
        action()
        mode = str(self.toolbar.mode)
        for k in ("pan", "zoom"):
            self.tool_buttons[k][0].setChecked((k == "pan" and "pan" in mode) or (k == "zoom" and "zoom" in mode))

    def set_icon_color(self, color):
        for b, name in self.tool_buttons.values():
            b.setIcon(icon(name, color, 18))
            b.setIconSize(QSize(16, 16))

    def restyle(self):
        """Pick up the current Matplotlib style (after a theme change)."""
        import matplotlib as mpl
        self.figure.set_facecolor(mpl.rcParams["figure.facecolor"])
        self.set_icon_color(mpl.rcParams["axes.labelcolor"])

    def draw(self):
        self.canvas.draw_idle()


def empty_plot(ax, message):
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.text(0.5, 0.5, message, ha="center", va="center", transform=ax.transAxes,
            color=matplotlib.rcParams["axes.labelcolor"], fontsize=10)


# ---------------------------------------------------------------- background tasks

class _Signals(QObject):
    progress = Signal(str)
    finished = Signal(object)
    failed = Signal(str, str)


class _Task(QRunnable):
    def __init__(self, job):
        super().__init__()
        self.job = job
        self.signals = _Signals()

    def run(self):
        try:
            result = self.job(self.signals.progress.emit)
        except Exception as e:  # reported on the GUI thread
            self.signals.failed.emit(str(e), traceback.format_exc())
            return
        self.signals.finished.emit(result)


class TaskRunner(QObject):
    """Runs one job at a time in a worker thread. Signals arrive on the GUI thread."""
    busyChanged = Signal(bool)
    progress = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.pool = QThreadPool.globalInstance()
        self.busy = False
        self._task = None

    def run(self, job, on_done, on_error):
        """job(progress) runs in the worker; on_done(result) or on_error(message) on the GUI thread."""
        if self.busy:
            return False
        self.busy = True
        self.busyChanged.emit(True)
        task = _Task(job)
        task.setAutoDelete(False)
        task.signals.progress.connect(self.progress)

        def done(result):
            self._finish()
            on_done(result)

        def failed(message, details):
            self._finish()
            on_error(message)

        task.signals.finished.connect(done)
        task.signals.failed.connect(failed)
        self._task = task  # keep the signals alive until the job ends
        self.pool.start(task)
        return True

    def _finish(self):
        self.busy = False
        self.busyChanged.emit(False)

    def wait(self, msecs=-1):
        return self.pool.waitForDone(msecs)


class Debouncer(QObject):
    """Calls func once, delay ms after the last trigger()."""

    def __init__(self, func, delay=120, parent=None):
        super().__init__(parent)
        self.timer = QTimer(self)
        self.timer.setSingleShot(True)
        self.timer.setInterval(delay)
        self.timer.timeout.connect(func)

    def trigger(self):
        self.timer.start()
