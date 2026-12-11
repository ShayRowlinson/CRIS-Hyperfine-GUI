"""Main window: a sidebar with the four pages, a status bar, and a light/dark theme."""
import os
import sys

# The analysis modules live in the program folder, one level up.
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from PySide6.QtCore import QSettings, QSize, Qt  # noqa: E402
from PySide6.QtGui import QFont, QGuiApplication  # noqa: E402
from PySide6.QtWidgets import (  # noqa: E402
    QApplication, QButtonGroup, QFrame, QHBoxLayout, QLabel, QMainWindow, QProgressBar, QPushButton,
    QStackedWidget, QVBoxLayout, QWidget,
)

from cris_gui import theme as themes  # noqa: E402
from cris_gui.pages.binning import BinningPage  # noqa: E402
from cris_gui.pages.centroids import CentroidsPage  # noqa: E402
from cris_gui.pages.fitting import FittingPage  # noqa: E402
from cris_gui.pages.moments import MomentsPage  # noqa: E402
from cris_gui.widgets import icon  # noqa: E402

APP_NAME = "CRIS Hyperfine"
VERSION = "4.0 preview"
PAGES = (("binning", "Binning", BinningPage), ("fitting", "Fitting", FittingPage),
         ("centroid", "Centroids", CentroidsPage), ("moments", "Moments", MomentsPage))


class MainWindow(QMainWindow):
    def __init__(self, theme_name=None):
        super().__init__()
        self.settings = QSettings("CRIS", "HyperfineGUI")
        name = theme_name or self.settings.value("theme", "light")
        self.theme = themes.DARK if name == "dark" else themes.LIGHT
        themes.apply_matplotlib(self.theme)
        self.setWindowTitle(APP_NAME)
        self.setMinimumSize(QSize(1180, 760))

        central = QWidget()
        layout = QHBoxLayout(central)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.setCentralWidget(central)

        # ---- sidebar
        sidebar = QFrame()
        sidebar.setObjectName("Sidebar")
        sidebar.setFixedWidth(220)
        sl = QVBoxLayout(sidebar)
        sl.setContentsMargins(14, 22, 14, 16)
        sl.setSpacing(4)
        title = QLabel(APP_NAME)
        title.setObjectName("AppTitle")
        subtitle = QLabel(f"Hyperfine analysis for CRIS\nVersion {VERSION}")
        subtitle.setObjectName("AppSubtitle")
        subtitle.setWordWrap(True)
        sl.addWidget(title)
        sl.addWidget(subtitle)
        sl.addSpacing(22)
        self.nav = QButtonGroup(self)
        self.nav.setExclusive(True)
        self.nav_buttons = {}
        self.stack = QStackedWidget()
        self.stack.setObjectName("Content")
        self.pages = {}
        for i, (key, label, cls) in enumerate(PAGES):
            b = QPushButton(f"  {label}")
            b.setObjectName("NavButton")
            b.setCheckable(True)
            b.setCursor(Qt.PointingHandCursor)
            b.setIconSize(QSize(18, 18))
            b.clicked.connect(lambda _=False, k=key: self.show_page(k))
            self.nav.addButton(b)
            self.nav_buttons[key] = b
            sl.addWidget(b)
            page = cls(self.theme)
            page.status.connect(self.show_status)
            if hasattr(page, "runner"):
                page.runner.busyChanged.connect(self._busy_changed)
            self.pages[key] = page
            self.stack.addWidget(page)
        sl.addStretch(1)
        footer = QWidget()
        footer.setObjectName("SidebarFooter")
        fl = QVBoxLayout(footer)
        fl.setContentsMargins(0, 0, 0, 0)
        self.theme_button = QPushButton()
        self.theme_button.setCursor(Qt.PointingHandCursor)
        self.theme_button.clicked.connect(self.toggle_theme)
        fl.addWidget(self.theme_button)
        sl.addWidget(footer)
        layout.addWidget(sidebar)

        content = QWidget()
        content.setObjectName("Content")
        cl = QVBoxLayout(content)
        cl.setContentsMargins(0, 0, 0, 0)
        cl.setSpacing(0)
        self.progress = QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(3)
        self.progress.setVisible(False)
        cl.addWidget(self.progress)
        cl.addWidget(self.stack, 1)
        layout.addWidget(content, 1)

        self.statusBar().showMessage("Ready")
        self.pages["binning"].sendToFitting.connect(self._send_to_fitting)
        self._busy = 0
        self.apply_theme(self.theme)
        geometry = self.settings.value("geometry")
        if geometry is not None:
            self.restoreGeometry(geometry)
        else:
            self.resize(1440, 900)
        self.show_page(self.settings.value("page", "fitting"))

    # ------------------------------------------------------------ navigation
    def show_page(self, key):
        if key not in self.pages:
            key = "fitting"
        self.stack.setCurrentWidget(self.pages[key])
        self.nav_buttons[key].setChecked(True)
        self.settings.setValue("page", key)

    def _send_to_fitting(self, scan, element, mass):
        self.pages["fitting"].set_scan(scan, element, mass)
        self.show_page("fitting")
        self.show_status(f"{scan.name} sent to Fitting")

    def show_status(self, text):
        self.statusBar().showMessage(text, 0)

    def _busy_changed(self, busy):
        self._busy = max(0, self._busy + (1 if busy else -1))
        self.progress.setVisible(self._busy > 0)

    # ------------------------------------------------------------ theme
    def apply_theme(self, theme):
        self.theme = theme
        themes.apply_matplotlib(theme)
        QApplication.instance().setStyleSheet(themes.style_sheet(theme))
        icons = {"binning": "binning", "fitting": "fitting", "centroid": "centroid", "moments": "moments"}
        for key, b in self.nav_buttons.items():
            b.setIcon(icon(icons[key], theme.sidebar_text, 18))
        dark = theme.name == "dark"
        self.theme_button.setText("  Light theme" if dark else "  Dark theme")
        self.theme_button.setIcon(icon("sun" if dark else "moon", theme.sidebar_text, 16))
        for page in self.pages.values():
            page.restyle(theme)

    def toggle_theme(self):
        new = themes.LIGHT if self.theme.name == "dark" else themes.DARK
        self.settings.setValue("theme", new.name)
        self.apply_theme(new)

    def closeEvent(self, event):  # noqa: N802 (Qt naming)
        self.settings.setValue("geometry", self.saveGeometry())
        super().closeEvent(event)


def make_app(argv=None):
    QGuiApplication.setHighDpiScaleFactorRoundingPolicy(Qt.HighDpiScaleFactorRoundingPolicy.PassThrough)
    app = QApplication.instance() or QApplication(argv if argv is not None else sys.argv)
    app.setApplicationName(APP_NAME)
    app.setOrganizationName("CRIS")
    font = QFont()
    font.setFamilies(["Inter", "Segoe UI", "SF Pro Text", "Helvetica Neue", "Arial"])
    font.setPointSizeF(10)
    app.setFont(font)
    app.setStyle("Fusion")
    return app


def main():
    app = make_app()
    window = MainWindow()
    window.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
