"""Fitting page: open a binned scan, set up one or two hyperfine fits, fit and save."""
import html
import os

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox, QFileDialog, QFormLayout, QGridLayout,
    QHBoxLayout, QHeaderView, QInputDialog, QLabel, QLineEdit, QListWidget, QMenu, QMessageBox, QRadioButton,
    QScrollArea, QSpinBox, QSplitter, QTableWidget, QTableWidgetItem, QTextBrowser, QToolButton, QVBoxLayout,
    QWidget,
)

import hfs_fitting
import multi_fit
import results_io
from cris_gui.fit_session import INTENSITIES, PEAKS, STATISTICS, FitSession
from cris_gui.widgets import (
    Card, Debouncer, PageHeader, ParamRow, PlotCanvas, Segmented, TaskRunner, button, empty_plot, icon, muted,
)

PARAM_LABELS = {"Al": "A_l", "Au": "A_u", "Bl": "B_l", "Bu": "B_u", "centroid": "Centroid", "scale": "Scale",
                "FWHMG": "FWHM Gauss", "FWHML": "FWHM Lorentz", "Saturation": "Saturation", "skew": "Skew",
                "Offset": "Side-peak offset", "Poisson": "Side-peak weight"}


def spin_text(value):
    return f"{int(round(2 * value))}/2" if value % 1 else f"{value:g}"


class FittingPage(QWidget):
    status = Signal(str)

    def __init__(self, theme, parent=None):
        super().__init__(parent)
        self.theme = theme
        self.session = FitSession()
        self.current = 1
        self.runner = TaskRunner(self)
        self.runner.busyChanged.connect(self._busy)
        self.runner.progress.connect(self.status)
        self._loading = False
        self.estimate_debounce = Debouncer(self.redraw, 120, self)
        self._build()
        self._show_fit(1)
        self.redraw()

    # ================================================================ layout
    def _build(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(28, 24, 28, 20)
        root.setSpacing(16)

        self.header = PageHeader("Fitting", "Open a binned scan to start.")
        self.statistics = Segmented(list(STATISTICS))
        self.statistics.setToolTip("Chi-square uses the yerr column. Poisson fits the raw counts in each bin, "
                                   "which is right at any number of counts.")
        self.statistics.changed.connect(self._statistics_changed)
        self.open_button = button("Open scan", icon_name="open")
        self.open_button.clicked.connect(self.open_scan)
        self.auto_button = button("Auto start", icon_name="wand",
                                  tooltip="Find starting values from I and J alone")
        self.auto_button.clicked.connect(self.auto_start)
        self.fit_button = button("Fit", kind="primary", icon_name="play",
                                 tooltip="Fit the active fits together, on one shared background")
        self.fit_button.clicked.connect(self.fit)
        self.more_button = QToolButton()
        self.more_button.setText("More")
        self.more_button.setIcon(icon("more", self.theme.muted))
        self.more_button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.more_button.setPopupMode(QToolButton.InstantPopup)
        self.more_button.setCursor(Qt.PointingHandCursor)
        menu = QMenu(self)
        menu.addAction("Compare line shapes", self.compare_lineshapes)
        menu.addAction("Fit several scans...", self.several_scans)
        menu.addAction("Find spin...", self.find_spin)
        menu.addSeparator()
        menu.addAction("Values from isotope table", self.import_values)
        menu.addAction("Save result...", self.save_result)
        menu.addAction("Clear fit", self.clear_fit)
        self.more_button.setMenu(menu)
        self.menu = menu
        for w in (QLabel("Statistics"), self.statistics, self.open_button, self.auto_button, self.more_button,
                  self.fit_button):
            self.header.actions.addWidget(w)
        root.addWidget(self.header)

        splitter = QSplitter(Qt.Horizontal)
        splitter.setChildrenCollapsible(False)
        root.addWidget(splitter, 1)

        # ---- left: plot and results
        left = QSplitter(Qt.Vertical)
        left.setChildrenCollapsible(False)
        plot_card = Card()
        self.plot = PlotCanvas(height=4.2)
        plot_card.add(self.plot, 1)
        left.addWidget(plot_card)

        results = QWidget()
        rl = QHBoxLayout(results)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.setSpacing(16)
        values_card = Card("Fit result", "Values of the selected fit, with 1σ uncertainties.")
        self.stats_label = QLabel("")
        self.stats_label.setProperty("role", "chip")
        self.stats_label.hide()
        values_card.add_action(self.stats_label)
        self.values_table = QTableWidget(0, 3)
        self.values_table.setHorizontalHeaderLabels(["Parameter", "Value", "± 1σ"])
        self.values_table.verticalHeader().hide()
        self.values_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.values_table.setSelectionMode(QTableWidget.NoSelection)
        self.values_table.setShowGrid(False)
        self.values_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.values_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self.values_table.horizontalHeader().setSectionResizeMode(2, QHeaderView.ResizeToContents)
        values_card.add(self.values_table, 1)
        self.notes_card = Card("Notes", "Warnings, Auto start candidates and comparisons.")
        self.notes = QTextBrowser()
        self.notes.setOpenExternalLinks(False)
        self.notes_card.add(self.notes, 1)
        rl.addWidget(values_card, 1)
        rl.addWidget(self.notes_card, 1)
        left.addWidget(results)
        left.setStretchFactor(0, 3)
        left.setStretchFactor(1, 2)
        left.setSizes([520, 300])
        splitter.addWidget(left)

        # ---- right: controls
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        scroll.setMinimumWidth(430)
        scroll.setMaximumWidth(500)
        panel = QWidget()
        pl = QVBoxLayout(panel)
        pl.setContentsMargins(0, 0, 6, 0)
        pl.setSpacing(16)
        scroll.setWidget(panel)
        splitter.addWidget(scroll)
        splitter.setStretchFactor(0, 1)

        iso = Card("Isotope and transition")
        grid = QGridLayout()
        grid.setHorizontalSpacing(10)
        grid.setVerticalSpacing(8)
        self.element = QLineEdit()
        self.element.setPlaceholderText("In")
        self.mass = QLineEdit()
        self.mass.setPlaceholderText("115")
        self.J_l = self._spin_box(0.5, 20, 0.5, 1)
        self.J_u = self._spin_box(0.5, 20, 0.5, 1)
        self.J_l.setValue(self.session.J_l)
        self.J_u.setValue(self.session.J_u)
        for col, (label, w) in enumerate((("Element", self.element), ("Mass", self.mass))):
            grid.addWidget(muted(label, False), 0, 2 * col)
            grid.addWidget(w, 0, 2 * col + 1)
        for col, (label, w) in enumerate((("J lower", self.J_l), ("J upper", self.J_u))):
            w.setToolTip("Electronic angular momentum of the lower or upper state")
            grid.addWidget(muted(label, False), 1, 2 * col)
            grid.addWidget(w, 1, 2 * col + 1)
        iso.add(grid)
        self.element.textChanged.connect(lambda t: setattr(self.session, "element", t.strip()))
        self.mass.textChanged.connect(lambda t: setattr(self.session, "mass", t.strip()))
        self.J_l.valueChanged.connect(lambda v: self._set_session("J_l", v))
        self.J_u.valueChanged.connect(lambda v: self._set_session("J_u", v))
        pl.addWidget(iso)

        fits = Card("Fits")
        top = QHBoxLayout()
        self.fit_selector = Segmented(["Fit 1", "Fit 2"])
        self.fit_selector.changed.connect(lambda name: self._show_fit(int(name[-1])))
        top.addWidget(self.fit_selector)
        top.addStretch(1)
        self.active = QCheckBox("Active")
        self.active.setToolTip("Include this fit when you press Fit")
        self.show_estimate = QCheckBox("Show estimate")
        self.show_estimate.setToolTip("Draw the current values on the plot while you move the sliders")
        top.addWidget(self.active)
        top.addWidget(self.show_estimate)
        fits.add(top)
        spin_row = QHBoxLayout()
        spin_row.addWidget(muted("Nuclear spin I", wrap=False))
        self.I = self._spin_box(0, 20, 0.5, 1)
        spin_row.addWidget(self.I)
        spin_row.addStretch(1)
        fits.add(spin_row)
        self.active.toggled.connect(lambda on: self._set_fit("active", on))
        self.show_estimate.toggled.connect(self._estimate_toggled)
        self.I.valueChanged.connect(lambda v: self._set_fit("I", v, redraw=True))
        pl.addWidget(fits)

        params = Card("Parameters", "Tick the box at the right to keep a value fixed.")
        self.rows = {}
        for name, label, lo, hi, lockable in (("A_l", "A lower", -2000, 2000, True),
                                              ("A_u", "A upper", -2000, 2000, True),
                                              ("B_l", "B lower", -2000, 2000, True),
                                              ("B_u", "B upper", -2000, 2000, True),
                                              ("centroid", "Centroid", -3000, 3000, False),
                                              ("scale", "Scale", 0, 20, False),
                                              ("FWHM_G", "FWHM Gauss", 0, 500, False),
                                              ("FWHM_L", "FWHM Lorentz", 0, 500, False)):
            unit = "" if name == "scale" else "MHz"
            row = ParamRow(label, lo, hi, decimals=4 if name == "scale" else 2, lockable=lockable, unit=unit)
            row.valueChanged.connect(lambda v, n=name: self._param_changed(n, v))
            if row.lock is not None:
                row.lock.toggled.connect(lambda on, n=name: self._fixed_changed(n, on))
            self.rows[name] = row
            params.add(row)
        locks = QHBoxLayout()
        self.lock_A = QCheckBox("Lock A_u/A_l")
        self.lock_A.setToolTip("Keep the current ratio A_u/A_l (eg. from a reference isotope). "
                               "This also rules out mirror solutions in Auto start.")
        self.lock_B = QCheckBox("Lock B_u/B_l")
        self.lock_A.toggled.connect(lambda on: self._ratio_lock("A", on))
        self.lock_B.toggled.connect(lambda on: self._ratio_lock("B", on))
        locks.addWidget(self.lock_A)
        locks.addWidget(self.lock_B)
        locks.addStretch(1)
        params.add(locks)
        self.background = ParamRow("Background", 0, 0.01, decimals=6)
        self.background.setToolTip("Constant background in counts per bunch, shared by both fits")
        self.background.valueChanged.connect(self._background_changed)
        params.add(self.background)
        pl.addWidget(params)

        shape = Card("Line shape")
        form = QFormLayout()
        form.setHorizontalSpacing(12)
        form.setVerticalSpacing(8)
        self.intensities = QComboBox()
        self.intensities.addItems(list(INTENSITIES))
        self.intensities.setToolTip("Racah: intensities from angular momentum coupling. Saturation: bent towards "
                                    "the saturated limit by one parameter. Free: one amplitude per line.")
        self.peak = QComboBox()
        self.peak.addItems(list(PEAKS))
        self.sidepeaks = QSpinBox()
        self.sidepeaks.setRange(0, 3)
        self.intensities.currentTextChanged.connect(lambda t: self._set_fit("intensities", t, redraw=True))
        self.peak.currentTextChanged.connect(lambda t: self._set_fit("peak", t, redraw=True))
        self.sidepeaks.valueChanged.connect(lambda v: self._set_fit("sidepeaks", v, redraw=True))
        form.addRow(muted("Intensities", wrap=False), self.intensities)
        form.addRow(muted("Peak", wrap=False), self.peak)
        form.addRow(muted("Side peaks", wrap=False), self.sidepeaks)
        shape.add(form)
        pl.addWidget(shape)
        pl.addStretch(1)

        self.action_buttons = [self.open_button, self.auto_button, self.fit_button, self.more_button]

    def _spin_box(self, lo, hi, step, decimals):
        box = QDoubleSpinBox()
        box.setRange(lo, hi)
        box.setSingleStep(step)
        box.setDecimals(decimals)
        box.setButtonSymbols(QDoubleSpinBox.UpDownArrows)
        return box

    # ================================================================ state <-> widgets
    def _set_session(self, name, value):
        setattr(self.session, name, value)
        self.estimate_debounce.trigger()

    def _set_fit(self, name, value, redraw=False):
        if self._loading:
            return
        setattr(self.session.fits[self.current], name, value)
        if redraw:
            self.estimate_debounce.trigger()

    def _show_fit(self, fit):
        """Load the widgets from a fit's spec."""
        self.current = fit
        f = self.session.fits[fit]
        self._loading = True
        try:
            self.active.setChecked(f.active)
            self.show_estimate.setChecked(f.show_estimate)
            self.I.setValue(f.I)
            for name, row in self.rows.items():
                row.set_value(getattr(f, name), emit=False)
                if row.lock is not None:
                    row.lock.setChecked(name in f.fixed)
            self.lock_A.setChecked(f.A_ratio is not None)
            self.lock_B.setChecked(f.B_ratio is not None)
            self.intensities.setCurrentText(f.intensities)
            self.peak.setCurrentText(f.peak)
            self.sidepeaks.setValue(f.sidepeaks)
            self.background.set_value(self.session.background, emit=False)
        finally:
            self._loading = False
        self._show_result()

    def _sync_session_widgets(self):
        """After the session changed (fit, Auto start): show its values."""
        self.J_l.setValue(self.session.J_l)
        self.J_u.setValue(self.session.J_u)
        self._show_fit(self.current)

    def _param_changed(self, name, value):
        if self._loading:
            return
        f = self.session.fits[self.current]
        setattr(f, name, value)
        # keep a locked ratio
        self._loading = True
        try:
            for upper, lower, ratio in (("A_u", "A_l", f.A_ratio), ("B_u", "B_l", f.B_ratio)):
                if ratio is None:
                    continue
                if name == lower:
                    setattr(f, upper, ratio * value)
                    self.rows[upper].set_value(ratio * value, emit=False)
                elif name == upper and ratio:
                    setattr(f, lower, value / ratio)
                    self.rows[lower].set_value(value / ratio, emit=False)
        finally:
            self._loading = False
        self.estimate_debounce.trigger()

    def _fixed_changed(self, name, on):
        if self._loading:
            return
        fixed = self.session.fits[self.current].fixed
        fixed.add(name) if on else fixed.discard(name)

    def _ratio_lock(self, which, on):
        if self._loading:
            return
        f = self.session.fits[self.current]
        lower, upper = (f.A_l, f.A_u) if which == "A" else (f.B_l, f.B_u)
        ratio = upper / lower if on and lower else None
        if on and ratio is None:
            self.status.emit(f"Set {which}_l to a non-zero value before locking the ratio.")
            (self.lock_A if which == "A" else self.lock_B).setChecked(False)
            return
        setattr(f, f"{which}_ratio", ratio)

    def _background_changed(self, value):
        if self._loading:
            return
        self.session.background = value
        self.estimate_debounce.trigger()

    def _estimate_toggled(self, on):
        if self._loading:
            return
        self.session.fits[self.current].show_estimate = on
        self.redraw()

    def _statistics_changed(self, name):
        self.session.statistics = name

    # ================================================================ plotting
    def redraw(self):
        fig = self.plot.figure
        fig.clear()
        s = self.session
        x, y, yerr = s.spectrum()
        if not len(x):
            empty_plot(fig.add_subplot(), "Open a binned scan (CSV with x, y, yerr and bunches)")
            self.plot.draw()
            return
        has_fit = s.model_at_data is not None and len(s.model_at_data) == len(x)
        if has_fit:
            ax, res = fig.subplots(2, 1, sharex=True, height_ratios=[3, 1])
        else:
            ax, res = fig.add_subplot(), None
        t = self.theme
        ax.errorbar(x, y, yerr=yerr, fmt="o", ms=2.6, color=t.data, ecolor=t.data, elinewidth=0.7, alpha=0.85,
                    label="Data", zorder=2)
        for n in (1, 2):
            f = s.fits[n]
            color = t.fit_colors[n - 1]
            if f.result is not None:
                ax.plot(f.result.curve_x, f.result.curve_y, color=color, lw=1.9, label=f"Fit {n}", zorder=3)
            if f.show_estimate:
                try:
                    gx, gy = s.estimate(n)
                except Exception:
                    gx = None
                if gx is not None:
                    ax.plot(gx, gy, color=color, lw=1.4, ls=(0, (4, 3)), alpha=0.9, label=f"Estimate {n}", zorder=3)
        ax.set_ylabel("Counts per bunch")
        title = os.path.basename(s.path) if s.path else "Spectrum"
        ax.set_title(title, loc="left")
        ax.legend(loc="upper right", ncols=3)
        if res is not None:
            residuals = y - s.model_at_data
            res.axhline(0, color=t.muted, lw=0.9)
            res.errorbar(x, residuals, yerr=yerr, fmt="o", ms=2, color=t.data, ecolor=t.data, elinewidth=0.6,
                         alpha=0.8)
            res.set_ylabel("Residual")
            res.set_xlabel("Frequency / MHz")
        else:
            ax.set_xlabel("Frequency / MHz")
        self.plot.draw()

    def restyle(self, theme):
        self.theme = theme
        self.more_button.setIcon(icon("more", theme.muted))
        self.plot.restyle()
        self.redraw()

    # ================================================================ results
    def _show_result(self):
        f = self.session.fits[self.current]
        r = f.result
        self.values_table.setRowCount(0)
        if r is None:
            self.stats_label.hide()
            return
        name = "deviance/ndf" if r.stats.get("likelihood") == "poisson" else "χ²/ndf"
        self.stats_label.setText(f"{name} {r.stats['redchi']:.2f}  ·  AIC {r.stats['aic']:.1f}")
        self.stats_label.show()
        for key, (value, err, free) in r.values.items():
            label = PARAM_LABELS.get(key, key)
            row = self.values_table.rowCount()
            self.values_table.insertRow(row)
            items = [QTableWidgetItem(label), QTableWidgetItem(f"{value:.6g}"),
                     QTableWidgetItem(f"{err:.3g}" if (free and err is not None) else ("fixed" if not free else "–"))]
            for col, item in enumerate(items):
                if col:
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.values_table.setItem(row, col, item)

    def _notes(self, title, lines=(), warnings=(), table=None):
        t = self.theme
        parts = [f"<div style='font-weight:600; margin-bottom:6px'>{html.escape(title)}</div>"]
        for w in warnings:
            parts.append(f"<div style='background:{t.warning_soft}; color:{t.warning}; padding:6px 8px; "
                         f"border-radius:6px; margin:4px 0'>{html.escape(w)}</div>")
        if table:
            head, rows = table
            cells = "".join(f"<th align='right' style='color:{t.muted}; padding:2px 8px'>{html.escape(h)}</th>"
                            for h in head)
            body = "".join("<tr>" + "".join(f"<td align='right' style='padding:2px 8px'>{html.escape(str(c))}</td>"
                                            for c in r) + "</tr>" for r in rows)
            parts.append(f"<table cellspacing='0'>{'<tr>' + cells + '</tr>'}{body}</table>")
        for line in lines:
            parts.append(f"<div style='color:{t.muted}; margin-top:6px'>{html.escape(line)}</div>")
        self.notes.setHtml("".join(parts))

    # ================================================================ actions
    def _busy(self, busy):
        for b in self.action_buttons:
            b.setEnabled(not busy)

    def _error(self, title, message):
        self.status.emit(f"{title}: {message}")
        QMessageBox.warning(self, title, message)

    def open_scan(self, path=None):
        if not path:
            path, _ = QFileDialog.getOpenFileName(self, "Open binned scan", "", "CSV files (*.csv)")
            if not path:
                return
        try:
            scan = self.session.load(path)
        except Exception as e:
            self._error("Could not open scan", str(e))
            return
        self._scan_opened(scan)

    def set_scan(self, scan, element="", mass=""):
        """Take a scan from the Binning page."""
        self.session.set_scan(scan, None)
        x, y, _ = self.session.spectrum()
        if len(y):
            self.session.background = float(max(np.percentile(y, 20), 0.0))
        if element:
            self.element.setText(element)
        if mass:
            self.mass.setText(str(mass))
        self._scan_opened(scan)

    def _scan_opened(self, scan):
        x, y, _ = self.session.spectrum()
        counts = int(scan.counts[scan.used].sum())
        self.header.findChild(QLabel, "PageSubtitle").setText(
            f"{scan.name}  ·  {len(x)} bins  ·  {counts:,} counts  ·  {x.min():.0f} to {x.max():.0f} MHz")
        ymax = float(np.nanmax(y)) if len(y) else 0.01
        self.background.set_range(0, max(ymax, 1e-4))
        self.rows["centroid"].set_range(float(x.min()), float(x.max()))
        self.rows["scale"].set_range(0, max(ymax * 2, 1e-3))
        self._show_fit(self.current)
        self._notes("Scan opened", [f"{scan.name}: {counts:,} counts in {len(x)} bins."])
        self.status.emit(f"Opened {scan.name}")
        self.redraw()

    def fit(self):
        try:
            fits, models, job = self.session.prepare_fit()
        except Exception as e:
            self._error("Cannot fit", str(e))
            return
        self.status.emit(f"Fitting {' and '.join(f'fit {n}' for n in fits)} ({self.session.statistics})...")

        def done(outcome):
            diagnostics = self.session.apply_fit(fits, models, outcome)
            for n in fits:
                self.session.fits[n].show_estimate = False
            self._show_fit(self.current)
            self.redraw()
            stats = self.session.fits[fits[0]].result.stats
            name = "deviance/ndf" if stats.get("likelihood") == "poisson" else "χ²/ndf"
            lines = [f"{name} = {stats['redchi']:.2f}, AIC = {stats['aic']:.1f}, BIC = {stats['bic']:.1f}."]
            if stats.get("error_scale", 1.0) > 1:
                lines.append(f"Uncertainties scaled up by {stats['error_scale']:.2f} for scatter beyond "
                             "counting statistics.")
            lines.append("The fitted values are now in the sliders, so the next fit starts from them.")
            self._notes("Fit finished" if not diagnostics else "Fit finished: check these", lines, diagnostics)
            self.status.emit("Fit finished" + (f" with {len(diagnostics)} warning(s)" if diagnostics else ""))

        self.runner.run(job, done, lambda m: self._error("Fit failed", m))

    def auto_start(self):
        fit = self.current
        try:
            other, job = self.session.prepare_auto_start(fit)
        except Exception as e:
            self._error("Cannot run Auto start", str(e))
            return
        f = self.session.fits[fit]
        what = f"I = {spin_text(f.I)}, J = {spin_text(self.session.J_l)} → {spin_text(self.session.J_u)}"
        self._notes(f"Auto start for fit {fit} ({what})...",
                    [f"Second state next to fit {other}: its lines are subtracted first."] if other else [])

        def done(solutions):
            best = solutions[0]
            self.session.apply_solution(fit, best, other)
            self._show_fit(fit)
            f.show_estimate = True
            self._show_fit(fit)
            self.redraw()
            rows = [(i, f"{s.redchi:.2f}", f"{s.values['Al']:.1f}", f"{s.values['Au']:.1f}",
                     f"{s.values['Bl']:.1f}", f"{s.values['centroid']:.1f}") for i, s in enumerate(solutions, 1)]
            warnings = []
            if len(solutions) > 1 and solutions[1].chisqr - best.chisqr < 25:
                warnings.append("Solution 2 fits almost as well. Check both before trusting the result.")
            lines = ["Solution 1 is loaded and drawn as the estimate. Press Fit to refine."]
            if f.A_ratio is None:
                lines.append("If A_u/A_l is known, set A_l and A_u, lock the ratio and run Auto start again "
                             "to rule out mirror solutions.")
            if other:
                lines.append(f"χ²/ndf is for the joint fit with fit {other}. Make both fits active and press Fit.")
            self._notes(f"Auto start for fit {fit}", lines, warnings,
                        (["#", "χ²/ndf", "A_l", "A_u", "B_l", "centroid"], rows))
            self.status.emit("Auto start finished")

        self.runner.run(job, done, lambda m: self._error("Auto start failed", m))

    def compare_lineshapes(self):
        fit = self.current
        if self.session.scan is None:
            self._error("Cannot compare", "Open a scan first.")
            return
        try:
            self.session.check_spins(fit)
        except ValueError as e:
            self._error("Cannot compare", str(e))
            return
        params = self.session.params(fit)
        fix, A_ratio, B_ratio = self.session.constraints(fit)
        x, y, yerr = self.session.spectrum()
        self.status.emit("Comparing line shapes...")

        def job(progress):
            return hfs_fitting.compare_lineshapes(x, y, yerr, params, fit, fix=fix, A_ratio=A_ratio, B_ratio=B_ratio)

        def done(results):
            rows = []
            for r in results:
                if r["error"]:
                    rows.append((r["label"], "failed", "", "", ""))
                    continue
                v = r["values"]
                rows.append((r["label"], f"{r['redchi']:.2f}", f"{r['delta_aic']:.1f}", f"{v['Al']:.1f}",
                             f"{v['Au']:.1f}"))
            self._notes("Line shapes, best first", ["ΔAIC above 10 is clearly worse; below 2 there is no real "
                                                    "difference, so prefer the simpler model."], [],
                        (["Model", "χ²/ndf", "ΔAIC", "A_l", "A_u"], rows))
            self.status.emit("Comparison finished")

        self.runner.run(job, done, lambda m: self._error("Comparison failed", m))

    def several_scans(self, paths_=None, mode=None, share_centroid=False, share_widths=True):
        fit = self.current
        try:
            self.session.check_spins(fit)
        except ValueError as e:
            self._error("Cannot fit several scans", str(e))
            return
        if paths_ is None:
            dialog = SeveralScansDialog(self)
            if dialog.exec() != QDialog.Accepted:
                return
            paths_, mode, share_centroid, share_widths = dialog.values()
        try:
            scans = [multi_fit.read_scan(p) for p in paths_]
        except ValueError as e:
            self._error("Could not read a scan", str(e))
            return
        params = self.session.params(fit)
        fix, A_ratio, B_ratio = self.session.constraints(fit)
        likelihood = STATISTICS[self.session.statistics]
        self.status.emit(f"Fitting {len(scans)} scans...")

        def job(progress):
            if mode == "together":
                return multi_fit.fit_together(scans, params, fix=fix, A_ratio=A_ratio, B_ratio=B_ratio,
                                              likelihood=likelihood, share_centroid=share_centroid,
                                              share_widths=share_widths)[1]
            return multi_fit.fit_each(scans, params, fix=fix, A_ratio=A_ratio, B_ratio=B_ratio,
                                      likelihood=likelihood, progress=progress)

        def done(table):
            def pm(row, name):
                err = row.get(f"{name}_err")
                ok = err is not None and not (isinstance(err, float) and np.isnan(err))
                value = row.get(name, np.nan)
                return f"{value:.1f}" + (f" ± {err:.1f}" if ok else "")

            rows = [(r["scan"], pm(r, "centroid"), pm(r, "Al"), pm(r, "Bl"), f"{r.get('redchi', np.nan):.2f}")
                    for _, r in table.iterrows()]
            warnings = [f"{r['scan']}: {r['note']}" for _, r in table.iterrows()
                        if isinstance(r.get("note"), str) and r.get("note")]
            lines = []
            if mode == "together":
                first = table.iloc[0]
                self.session.load_values(fit, {"A_l": first["Al"], "A_u": first["Au"], "B_l": first["Bl"],
                                               "B_u": first["Bu"]})
                self._show_fit(fit)
                lines.append(f"Shared: {first['shared']}. The shared values are loaded into fit {fit}.")
            else:
                for name in ("Al", "Bl", "centroid"):
                    mean, err, n = multi_fit.weighted_mean(table[name], table[f"{name}_err"])
                    if n:
                        lines.append(f"Weighted mean {PARAM_LABELS[name]}: {mean:.2f} ± {err:.2f} ({n} scans)")
            saved = self._save_table(table, "Several_Scans.csv")
            if saved:
                lines.append(f"Table saved to {saved}")
            self._notes("Simultaneous fit" if mode == "together" else "Scan by scan", lines, warnings[:6],
                        (["Scan", "Centroid", "A_l", "B_l", "stat/ndf"], rows))
            self.status.emit("Several scans fitted")

        self.runner.run(job, done, lambda m: self._error("Fitting several scans failed", m))

    def _save_table(self, table, filename):
        s = self.session
        if not s.element or not s.mass:
            return None
        import pandas as pd

        import paths
        folder = paths.results_dir(s.element, s.mass)
        os.makedirs(folder, exist_ok=True)
        path = os.path.join(folder, filename)
        table = table.assign(saved=pd.Timestamp.now().isoformat(timespec="seconds"))
        if os.path.exists(path):
            table = pd.concat([pd.read_csv(path), table], ignore_index=True)
        table.to_csv(path, index=False)
        return path

    def find_spin(self, text=None):
        s = self.session
        if s.scan is None:
            self._error("Cannot find spin", "Open a scan first.")
            return
        if text is None:
            default = "0.5-9.5" if not s.mass.isdigit() or int(s.mass) % 2 else "0-10"
            text, ok = QInputDialog.getText(self, "Find spin", "Spins to try (a range like 0.5-9.5, or a list "
                                                               "like 1, 2, 5):", text=default)
            if not ok or not text:
                return
        try:
            spins = parse_spins(text, int(s.mass) if s.mass.isdigit() else None)
        except ValueError as e:
            self._error("Find spin", str(e))
            return
        fit = self.current
        f = s.fits[fit]
        x, y, yerr = s.spectrum()
        poisson = STATISTICS[s.statistics] == "poisson"
        counts, bunches = s.scan.counts[s.scan.used], s.scan.bunches[s.scan.used]
        intensities = "saturation" if f.intensities == "Saturation" else "racah"
        J_l, J_u, A_ratio = s.J_l, s.J_u, f.A_ratio

        def job(progress):
            return multi_fit.spin_scan(x, y, yerr, J_l, J_u, spins, A_ratio=A_ratio, intensities=intensities,
                                       counts=counts if poisson else None, bunches=bunches if poisson else None,
                                       progress=progress)

        def done(results):
            best = results[0]
            f.I = best.I
            v = best.values
            s.load_values(fit, {"A_l": v["Al"], "A_u": v["Au"], "B_l": v["Bl"], "B_u": v["Bu"],
                                "centroid": v["centroid"]})
            f.show_estimate = True
            self._show_fit(fit)
            self.redraw()
            rows = [(spin_text(r.I), "–" if r.note else f"{r.delta_aic:.1f}",
                     f"{r.values['Al']:.1f}" if r.values else "", f"{r.values['Bl']:.1f}" if r.values else "",
                     r.note[:40]) for r in results]
            close = [spin_text(r.I) for r in results[1:] if r.delta_aic < 2]
            warnings = [f"Within ΔAIC 2 of the best, so this scan cannot tell them apart: {', '.join(close)}."] \
                if close else []
            self._notes("Spins, best first", [f"I = {spin_text(best.I)} and its values are loaded. Press Fit to "
                                              "refine."], warnings, (["I", "ΔAIC", "A_l", "B_l", ""], rows))
            self.status.emit(f"Best spin I = {spin_text(best.I)}")

        self.status.emit(f"Trying {len(spins)} spins...")
        self.runner.run(job, done, lambda m: self._error("Find spin failed", m))

    def import_values(self):
        s = self.session
        if not s.element or not s.mass:
            self._error("Isotope needed", "Enter the element and mass first.")
            return
        try:
            row = results_io.isotope_row(s.element, s.mass)
        except Exception as e:
            self._error("No values", str(e))
            return
        f = s.fits[self.current]
        found = []
        for column, name in (("A_l", "A_l"), ("A_u", "A_u"), ("B_l", "B_l"), ("B_u", "B_u"), ("centroid", "centroid")):
            if row.get(column) is not None:
                setattr(f, name, float(row[column]))
                found.append(column)
        spin = results_io.parse_spin(row.get("I"))
        if spin is not None:
            f.I = spin
            found.append("I")
        self._show_fit(self.current)
        self.estimate_debounce.trigger()
        self._notes(f"Values for {s.element}-{s.mass}", [f"Loaded: {', '.join(found) or 'nothing'}."])

    def save_result(self, scan_number=None, overwrite=None):
        s = self.session
        fit = self.current
        if s.fits[fit].result is None:
            self._error("Nothing to save", f"Fit {fit} has no result yet.")
            return
        if not s.element or not s.mass:
            self._error("Isotope needed", "Enter the element and mass first.")
            return
        if scan_number is None:
            guess = s.scan.name if s.scan is not None and s.scan.name.isdigit() else ""
            scan_number, ok = QInputDialog.getText(self, "Save result", "Scan number:", text=guess)
            if not ok or not scan_number.strip():
                return
        scan_number = scan_number.strip()
        row = s.result_row(fit, scan_number)
        try:
            path = results_io.save_fit_row(s.element, s.mass, row, overwrite=bool(overwrite))
        except FileExistsError:
            if overwrite is None and QMessageBox.question(
                    self, "Replace?", f"Scan {scan_number} is already saved. Replace it?") == QMessageBox.Yes:
                path = results_io.save_fit_row(s.element, s.mass, row, overwrite=True)
            else:
                return
        self.status.emit(f"Saved scan {scan_number} to {path}")
        self._notes("Result saved", [path])
        return path

    def clear_fit(self):
        self.session.clear_results(self.current)
        self._show_fit(self.current)
        self.redraw()


def parse_spins(text, mass=None):
    """Spins from '0.5-9.5' (steps of 1/2 matching the mass number's parity) or '1, 2, 5'."""
    text = text.strip()
    if "-" in text.lstrip("-") and "," not in text:
        low, high = (float(t) for t in text.split("-", 1))
        spins = multi_fit.candidate_spins(mass, low, high)
    else:
        spins = [float(t) for t in text.replace(";", ",").split(",") if t.strip()]
    if not spins or any(s < 0 or (2 * s) % 1 for s in spins):
        raise ValueError("Spins must be zero or positive multiples of 1/2.")
    return spins


class SeveralScansDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Fit several scans")
        self.setMinimumWidth(520)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(20, 18, 20, 18)
        layout.setSpacing(12)
        title = QLabel("Fit several scans")
        title.setObjectName("CardTitle")
        layout.addWidget(title)
        layout.addWidget(muted("Uses the selected fit's values, fixes, ratio locks and the chosen statistics."))
        self.files = QListWidget()
        self.files.setMinimumHeight(140)
        layout.addWidget(self.files)
        row = QHBoxLayout()
        add = button("Add scans", icon_name="plus")
        remove = button("Remove", kind="ghost", icon_name="minus")
        add.clicked.connect(self._add)
        remove.clicked.connect(lambda: [self.files.takeItem(self.files.row(i)) for i in self.files.selectedItems()])
        row.addWidget(add)
        row.addWidget(remove)
        row.addStretch(1)
        layout.addLayout(row)
        self.together = QRadioButton("Together: one fit with shared A and B, each scan with its own scale and "
                                     "background")
        self.each = QRadioButton("Each on its own, with a table and weighted means")
        self.together.setChecked(True)
        self.share_centroid = QCheckBox("Share the centroid too")
        self.share_widths = QCheckBox("Share the line widths")
        self.share_widths.setChecked(True)
        layout.addWidget(self.together)
        for w in (self.share_centroid, self.share_widths):
            indent = QHBoxLayout()
            indent.addSpacing(24)
            indent.addWidget(w)
            layout.addLayout(indent)
        layout.addWidget(self.each)
        self.together.toggled.connect(lambda on: [w.setEnabled(on) for w in (self.share_centroid, self.share_widths)])
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.button(QDialogButtonBox.Ok).setText("Fit")
        buttons.button(QDialogButtonBox.Ok).setProperty("kind", "primary")
        buttons.accepted.connect(self._accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _add(self):
        paths_, _ = QFileDialog.getOpenFileNames(self, "Select binned scans", "", "CSV files (*.csv)")
        for p in paths_:
            self.files.addItem(p)

    def _accept(self):
        if self.files.count() == 0 or (self.together.isChecked() and self.files.count() < 2):
            QMessageBox.information(self, "Scans needed", "Add at least two scans to fit together, or one to "
                                                          "fit on its own.")
            return
        self.accept()

    def values(self):
        paths_ = [self.files.item(i).text() for i in range(self.files.count())]
        return (paths_, "together" if self.together.isChecked() else "each", self.share_centroid.isChecked(),
                self.share_widths.isChecked())
