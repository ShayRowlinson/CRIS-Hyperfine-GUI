"""Centroids page: the fitted centroid of every saved scan of an isotope, with its weighted mean."""
import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QHBoxLayout, QHeaderView, QLineEdit, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget,
)

import results_io
from cris_gui.widgets import Card, Metric, PageHeader, PlotCanvas, button, empty_plot, muted


class CentroidsPage(QWidget):
    status = Signal(str)

    def __init__(self, theme, parent=None):
        super().__init__(parent)
        self.theme = theme
        self.summary = None
        self.label = ""
        self._build()
        self.redraw()

    def _build(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(28, 24, 28, 20)
        root.setSpacing(16)
        header = PageHeader("Centroids", "Centroid of each saved fit, to spot drifts between scans.")
        self.element = QLineEdit()
        self.element.setPlaceholderText("Element")
        self.element.setFixedWidth(90)
        self.mass = QLineEdit()
        self.mass.setPlaceholderText("Mass")
        self.mass.setFixedWidth(80)
        load = button("Load", kind="primary")
        load.clicked.connect(self.load)
        self.mass.returnPressed.connect(self.load)
        for w in (self.element, self.mass, load):
            header.actions.addWidget(w)
        root.addWidget(header)

        metrics = QHBoxLayout()
        metrics.setSpacing(16)
        self.m_mean = Metric("Weighted mean")
        self.m_spread = Metric("Scan-to-scan spread")
        self.m_n = Metric("Scans")
        for m in (self.m_mean, self.m_spread, self.m_n):
            card = Card(padding=14)
            card.add(m)
            metrics.addWidget(card, 1)
        root.addLayout(metrics)

        body = QHBoxLayout()
        body.setSpacing(16)
        plot_card = Card()
        self.plot = PlotCanvas(height=4.5)
        plot_card.add(self.plot, 1)
        body.addWidget(plot_card, 3)
        table_card = Card("Saved fits")
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["Scan", "Centroid / MHz", "± 1σ"])
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.table.setShowGrid(False)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        table_card.add(self.table, 1)
        table_card.add(muted("From <Element>_Results/<Mass>/Saved_Parameters.csv"))
        body.addWidget(table_card, 2)
        root.addLayout(body, 1)

    def load(self, element=None, mass=None):
        element = element or self.element.text().strip()
        mass = mass or self.mass.text().strip()
        if not element or not mass:
            self.status.emit("Enter the element and mass.")
            return
        try:
            self.summary = results_io.centroid_summary(element, mass)
        except Exception as e:
            self.summary = None
            self.status.emit(str(e))
            self.m_mean.set("–")
            self.m_spread.set("–")
            self.m_n.set("–")
            self.table.setRowCount(0)
            self.redraw(str(e))
            return
        self.label = f"{element.capitalize()}-{mass}"
        s = self.summary
        self.m_mean.set(f"{s.mean:.2f} MHz", f"± {s.mean_error:.2f} MHz" + ("" if s.weighted else " (unweighted)"))
        self.m_spread.set(f"{s.spread:.2f} MHz", "weighted standard deviation" if s.weighted else "standard deviation")
        self.m_n.set(str(len(s.scans)), f"scans {s.scans.min()} to {s.scans.max()}")
        self.table.setRowCount(len(s.scans))
        for i, (scan, c, e) in enumerate(zip(s.scans, s.centroids, s.errors)):
            for col, text in enumerate((str(scan), f"{c:.3f}", "" if not np.isfinite(e) else f"{e:.3f}")):
                item = QTableWidgetItem(text)
                item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.table.setItem(i, col, item)
        self.status.emit(f"Loaded {len(s.scans)} saved fits for {self.label}")
        self.redraw()

    def redraw(self, message="Enter an element and mass and press Load"):
        fig = self.plot.figure
        fig.clear()
        ax = fig.add_subplot()
        s = self.summary
        if s is None:
            empty_plot(ax, message)
            self.plot.draw()
            return
        t = self.theme
        accent = t.fit_colors[0]
        ax.axhspan(s.mean - s.spread, s.mean + s.spread, color=accent, alpha=0.10, lw=0, label="±1σ spread")
        ax.axhline(s.mean, color=accent, lw=1.6, label=f"Mean {s.mean:.2f} MHz")
        err = np.where(np.isfinite(s.errors), s.errors, 0)
        ax.errorbar(s.scans, s.centroids, yerr=err, fmt="o", ms=4, color=t.data, ecolor=t.data, elinewidth=0.9)
        ax.set_xlabel("Scan number")
        ax.set_ylabel("Centroid / MHz")
        ax.set_title(f"{self.label}: centroid by scan", loc="left")
        ax.legend(loc="best")
        self.plot.draw()

    def restyle(self, theme):
        self.theme = theme
        self.plot.restyle()
        self.redraw()
