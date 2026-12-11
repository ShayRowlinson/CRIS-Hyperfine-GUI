"""Moments page: magnetic dipole and electric quadrupole moments from a reference isotope."""
import numpy as np
from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox, QGridLayout, QHBoxLayout, QLabel, QLineEdit, QVBoxLayout, QWidget,
)

import results_io
from results_io import nominal, std_dev
from cris_gui.widgets import Card, Metric, PageHeader, PlotCanvas, button, empty_plot, muted
from moments import compute_moments


def fmt_u(u):
    if u is None:
        return "–"
    return f"{nominal(u):.6g}" + (f" ± {std_dev(u):.2g}" if std_dev(u) else "")


class MomentsPage(QWidget):
    status = Signal(str)

    def __init__(self, theme, parent=None):
        super().__init__(parent)
        self.theme = theme
        self.reference = None
        self.constants = None
        self.spin = None
        self.moments = None
        self.table = None
        self._build()
        self.redraw()

    def _build(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(28, 24, 28, 20)
        root.setSpacing(16)
        header = PageHeader("Moments", "μ = A·I·μ_ref / (A_ref·I_ref) and Q = B·Q_ref / B_ref, "
                                       "from a reference isotope.")
        root.addWidget(header)

        row = QHBoxLayout()
        row.setSpacing(16)

        ref = Card("Reference isotope", "From References/<Element>_<Mass>.csv")
        g = QGridLayout()
        g.setHorizontalSpacing(10)
        g.setVerticalSpacing(8)
        self.ref_element = QLineEdit()
        self.ref_element.setPlaceholderText("In")
        self.ref_mass = QLineEdit()
        self.ref_mass.setPlaceholderText("115")
        load_ref = button("Load")
        load_ref.clicked.connect(self.load_reference)
        g.addWidget(muted("Element", False), 0, 0)
        g.addWidget(self.ref_element, 0, 1)
        g.addWidget(muted("Mass", False), 0, 2)
        g.addWidget(self.ref_mass, 0, 3)
        g.addWidget(load_ref, 0, 4)
        ref.add(g)
        self.ref_text = QLabel("")
        self.ref_text.setProperty("muted", True)
        self.ref_text.setWordWrap(True)
        ref.add(self.ref_text)
        row.addWidget(ref, 1)

        target = Card("Fitted scan", "From <Element>_Results/<Mass>/Saved_Parameters.csv")
        g2 = QGridLayout()
        g2.setHorizontalSpacing(10)
        g2.setVerticalSpacing(8)
        self.element = QLineEdit()
        self.element.setPlaceholderText("In")
        self.mass = QLineEdit()
        self.mass.setPlaceholderText("113")
        self.scan = QComboBox()
        self.scan.setMinimumWidth(100)
        self.scan.setEditable(True)
        refresh = button("List scans", kind="ghost")
        refresh.clicked.connect(self.list_scans)
        load = button("Load")
        load.clicked.connect(self.load_scan)
        g2.addWidget(muted("Element", False), 0, 0)
        g2.addWidget(self.element, 0, 1)
        g2.addWidget(muted("Mass", False), 0, 2)
        g2.addWidget(self.mass, 0, 3)
        g2.addWidget(muted("Scan", False), 1, 0)
        g2.addWidget(self.scan, 1, 1, 1, 2)
        g2.addWidget(refresh, 1, 3)
        g2.addWidget(load, 1, 4)
        target.add(g2)
        self.scan_text = QLabel("")
        self.scan_text.setProperty("muted", True)
        self.scan_text.setWordWrap(True)
        target.add(self.scan_text)
        row.addWidget(target, 1)
        root.addLayout(row)

        results = Card("Moments")
        self.save_button = button("Save", kind="primary", icon_name="save")
        self.save_button.setEnabled(False)
        self.save_button.clicked.connect(self.save)
        results.add_action(self.save_button)
        metrics = QHBoxLayout()
        metrics.setSpacing(24)
        self.metrics = {key: Metric(label) for key, label in (("mu_l", "μ lower / μN"), ("mu_u", "μ upper / μN"),
                                                              ("Q_l", "Q lower / b"), ("Q_u", "Q upper / b"))}
        for m in self.metrics.values():
            metrics.addWidget(m, 1)
        results.add(metrics)
        root.addWidget(results)

        plot_card = Card("Across isotopes", "Weighted mean of the saved moments of each mass.")
        prow = QHBoxLayout()
        self.plot_element = QLineEdit()
        self.plot_element.setPlaceholderText("Element")
        self.plot_element.setFixedWidth(100)
        plot_button = button("Plot")
        plot_button.clicked.connect(self.plot_isotopes)
        plot_card.add_action(self.plot_element)
        plot_card.add_action(plot_button)
        self.plot = PlotCanvas(height=3.4)
        plot_card.add(prow)
        plot_card.add(self.plot, 1)
        root.addWidget(plot_card, 1)

    # ================================================================ actions
    def load_reference(self):
        try:
            self.reference = results_io.load_reference(self.ref_element.text(), self.ref_mass.text())
        except Exception as e:
            self.reference = None
            self.ref_text.setText(str(e))
            self.status.emit(str(e))
            return
        r = self.reference
        self.ref_text.setText(f"I = {r['I_ref']:g}   μ = {fmt_u(r['mu_ref'])} μN   Q = {fmt_u(r['Q_ref'])} b\n"
                              f"A_l = {fmt_u(r['A_l_ref'])}   A_u = {fmt_u(r['A_u_ref'])}\n"
                              f"B_l = {fmt_u(r['B_l_ref'])}   B_u = {fmt_u(r['B_u_ref'])}")
        self.calculate()

    def list_scans(self):
        try:
            df = results_io.load_saved_parameters(self.element.text().strip(), self.mass.text().strip())
        except Exception as e:
            self.status.emit(str(e))
            return
        self.scan.clear()
        self.scan.addItems([str(s) for s in df["scan"]])
        self.status.emit(f"{len(df)} saved fits")

    def load_scan(self):
        element, mass, scan = self.element.text().strip(), self.mass.text().strip(), self.scan.currentText().strip()
        try:
            self.constants, self.spin = results_io.scan_constants(element, mass, scan)
        except Exception as e:
            self.constants = None
            self.scan_text.setText(str(e))
            self.status.emit(str(e))
            return
        c = self.constants
        spin = "unknown" if self.spin is None else f"{self.spin:g}"
        self.scan_text.setText(f"I = {spin}\nA_l = {fmt_u(c['A_l'])}   A_u = {fmt_u(c['A_u'])}\n"
                               f"B_l = {fmt_u(c['B_l'])}   B_u = {fmt_u(c['B_u'])}")
        self.calculate()

    def calculate(self):
        if self.reference is None or self.constants is None:
            return
        r = self.reference
        self.moments = compute_moments(self.spin, r["I_ref"], r["mu_ref"], r["Q_ref"],
                                       {k: r[k] for k in ("A_l_ref", "A_u_ref", "B_l_ref", "B_u_ref")},
                                       self.constants)
        for key, metric in self.metrics.items():
            m = self.moments[key]
            if m is None:
                metric.set("n/a", "reference constant is zero")
            else:
                metric.set(f"{nominal(m):.5g}", f"± {std_dev(m):.2g}" if std_dev(m) else "exact")
        self.save_button.setEnabled(True)

    def save(self):
        if self.moments is None:
            return
        try:
            path = results_io.save_moments(self.element.text().strip(), self.mass.text().strip(),
                                           self.scan.currentText().strip(), self.spin, self.moments)
        except Exception as e:
            self.status.emit(f"Could not save: {e}")
            return
        self.status.emit(f"Saved to {path}")

    def plot_isotopes(self):
        element = self.plot_element.text().strip() or self.element.text().strip()
        try:
            self.table, skipped = results_io.moments_by_isotope(element)
        except Exception as e:
            self.table = None
            self.redraw(str(e))
            return
        if skipped:
            self.status.emit(f"Skipped {len(skipped)} unreadable file(s)")
        self.redraw(f"No saved moments for {element}", element)

    def redraw(self, message="Save moments for a few isotopes, then plot them here", element=""):
        fig = self.plot.figure
        fig.clear()
        df = self.table
        if df is None or df.empty:
            empty_plot(fig.add_subplot(), message)
            self.plot.draw()
            return
        t = self.theme
        ax_mu, ax_q = fig.subplots(1, 2)
        c1, c2 = t.fit_colors
        for ax, keys, ylabel in ((ax_mu, ("mu_l", "mu_u"), "μ / μN"), (ax_q, ("Q_l", "Q_u"), "Q / b")):
            for key, color, offset in ((keys[0], c1, -0.08), (keys[1], c2, 0.08)):
                ok = np.isfinite(df[key].to_numpy(float))
                if ok.any():
                    ax.errorbar(df["mass"][ok] + offset, df[key][ok], yerr=df[f"{key}_err"][ok], fmt="o", ms=5,
                                color=color, ecolor=color, elinewidth=1, label=key.replace("_", " "))
            ax.set_xlabel("Mass number")
            ax.set_ylabel(ylabel)
            ax.legend()
        ax_mu.set_title(f"{element} magnetic moments", loc="left")
        ax_q.set_title(f"{element} quadrupole moments", loc="left")
        self.plot.draw()

    def restyle(self, theme):
        self.theme = theme
        self.plot.restyle()
        self.redraw()
