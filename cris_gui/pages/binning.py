"""Binning page: Doppler-correct and bin raw CRIS scans, look at them and export or send to Fitting."""
import os
from dataclasses import replace

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QGridLayout, QHBoxLayout, QLabel, QLineEdit, QListWidget,
    QMessageBox, QScrollArea, QSpinBox, QSplitter, QVBoxLayout, QWidget,
)

import binning_pipeline as bp
import multi_fit
import paths
from cris_gui.widgets import Card, PageHeader, PlotCanvas, Segmented, TaskRunner, button, empty_plot, muted

NOISE_MODES = {"Veto coincident count": "veto", "Drop whole bunch": "bunch", "Legacy (v3.0)": "legacy"}


class BinningPage(QWidget):
    status = Signal(str)
    sendToFitting = Signal(object, str, str)   # scan, element, mass

    def __init__(self, theme, parent=None):
        super().__init__(parent)
        self.theme = theme
        self.config = bp.ExperimentConfig()
        self.queue = []
        self.binned = None
        self.provenance = None
        self.hists = None
        self.runner = TaskRunner(self)
        self.runner.busyChanged.connect(self._busy)
        self.runner.progress.connect(self.status)
        self._build()
        self._fields_from_config(self.config)
        self.redraw()

    # ================================================================ layout
    def _build(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(28, 24, 28, 20)
        root.setSpacing(16)
        self.header = PageHeader("Binning", "Doppler-correct the raw scans, gate on time of flight and bin in "
                                            "frequency.")
        self.export_button = button("Export CSV", icon_name="export")
        self.export_button.clicked.connect(self.export_csv)
        self.send_button = button("Send to Fitting", kind="primary", icon_name="send")
        self.send_button.clicked.connect(self.send_to_fitting)
        for b in (self.export_button, self.send_button):
            b.setEnabled(False)
            self.header.actions.addWidget(b)
        root.addWidget(self.header)

        splitter = QSplitter(Qt.Horizontal)
        splitter.setChildrenCollapsible(False)
        root.addWidget(splitter, 1)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        scroll.setMinimumWidth(400)
        scroll.setMaximumWidth(470)
        panel = QWidget()
        pl = QVBoxLayout(panel)
        pl.setContentsMargins(0, 0, 6, 0)
        pl.setSpacing(16)
        scroll.setWidget(panel)
        splitter.addWidget(scroll)

        scan = Card("Scan")
        folder_row = QHBoxLayout()
        self.folder = QLineEdit()
        self.folder.setPlaceholderText("Folder with the scan's .csv files")
        browse = button("Browse", icon_name="open")
        browse.clicked.connect(self.browse)
        folder_row.addWidget(self.folder, 1)
        folder_row.addWidget(browse)
        scan.add(folder_row)
        grid = QGridLayout()
        grid.setHorizontalSpacing(10)
        grid.setVerticalSpacing(8)
        self.element = QLineEdit()
        self.element.setPlaceholderText("In")
        self.mass = QLineEdit()
        self.mass.setPlaceholderText("115")
        grid.addWidget(muted("Element", False), 0, 0)
        grid.addWidget(self.element, 0, 1)
        grid.addWidget(muted("Mass", False), 0, 2)
        grid.addWidget(self.mass, 0, 3)
        scan.add(grid)
        pl.addWidget(scan)

        exp = Card("Experiment", "Settings that belong to the transition and set-up. Save them as a config.")
        g = QGridLayout()
        g.setHorizontalSpacing(10)
        g.setVerticalSpacing(8)
        self.config_name = QLabel("")
        self.config_name.setProperty("role", "chip")
        exp.add_action(self.config_name)
        self.transition = QLineEdit()
        self.harmonic = QSpinBox()
        self.harmonic.setRange(1, 8)
        self.bin_size = QDoubleSpinBox()
        self.bin_size.setRange(0.1, 10000)
        self.bin_size.setSuffix(" MHz")
        g.addWidget(muted("Transition (cm⁻¹)", False), 0, 0)
        g.addWidget(self.transition, 0, 1, 1, 3)
        g.addWidget(muted("Harmonic", False), 1, 0)
        g.addWidget(self.harmonic, 1, 1)
        g.addWidget(muted("Bin size", False), 1, 2)
        g.addWidget(self.bin_size, 1, 3)
        exp.add(g)
        cfg_row = QHBoxLayout()
        load = button("Load config", kind="ghost")
        save = button("Save config", kind="ghost")
        load.clicked.connect(self.load_config)
        save.clicked.connect(self.save_config)
        cfg_row.addWidget(load)
        cfg_row.addWidget(save)
        cfg_row.addStretch(1)
        exp.add(cfg_row)
        pl.addWidget(exp)

        gates = Card("Gates")
        g2 = QGridLayout()
        g2.setHorizontalSpacing(10)
        g2.setVerticalSpacing(8)
        self.tof_auto = QCheckBox("Automatic TOF gate")
        self.tof_lower = QDoubleSpinBox()
        self.tof_upper = QDoubleSpinBox()
        for box in (self.tof_lower, self.tof_upper):
            box.setRange(0, 1000)
            box.setDecimals(2)
            box.setSuffix(" μs")
        self.tof_auto.toggled.connect(lambda on: [b.setEnabled(not on) for b in (self.tof_lower, self.tof_upper)])
        g2.addWidget(self.tof_auto, 0, 0, 1, 4)
        g2.addWidget(muted("From", False), 1, 0)
        g2.addWidget(self.tof_lower, 1, 1)
        g2.addWidget(muted("to", False), 1, 2)
        g2.addWidget(self.tof_upper, 1, 3)
        self.noise_mode = QComboBox()
        self.noise_mode.addItems(list(NOISE_MODES))
        self.noise_window = QDoubleSpinBox()
        self.noise_window.setRange(0, 100)
        self.noise_window.setDecimals(3)
        self.noise_window.setSuffix(" μs")
        g2.addWidget(muted("Noise cut", False), 2, 0)
        g2.addWidget(self.noise_mode, 2, 1, 1, 3)
        g2.addWidget(muted("Window", False), 3, 0)
        g2.addWidget(self.noise_window, 3, 1)
        gates.add(g2)
        pl.addWidget(gates)

        queue = Card("Queue", "Scans added here are combined as raw data and binned together.")
        self.queue_list = QListWidget()
        self.queue_list.setMinimumHeight(110)
        queue.add(self.queue_list)
        qrow = QHBoxLayout()
        add = button("Add scan", icon_name="plus")
        remove = button("Remove", kind="ghost", icon_name="minus")
        add.clicked.connect(self.add_to_queue)
        remove.clicked.connect(self.remove_from_queue)
        qrow.addWidget(add)
        qrow.addWidget(remove)
        qrow.addStretch(1)
        queue.add(qrow)
        pl.addWidget(queue)

        actions = QHBoxLayout()
        self.bin_one = button("Bin this scan", icon_name="play")
        self.bin_all = button("Bin queue", kind="primary", icon_name="play")
        self.bin_one.clicked.connect(self.bin_current)
        self.bin_all.clicked.connect(self.bin_queue)
        actions.addWidget(self.bin_one, 1)
        actions.addWidget(self.bin_all, 1)
        pl.addLayout(actions)
        pl.addStretch(1)

        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.setSpacing(16)
        plot_card = Card()
        top = QHBoxLayout()
        self.view = Segmented(["Spectrum", "Spectrum and TOF"])
        self.view.changed.connect(lambda _: self.redraw())
        self.summary = muted("", wrap=False)
        top.addWidget(self.summary, 1)
        top.addWidget(self.view)
        plot_card.add(top)
        self.plot = PlotCanvas(height=5)
        plot_card.add(self.plot, 1)
        rl.addWidget(plot_card, 1)
        splitter.addWidget(right)
        splitter.setStretchFactor(1, 1)

        self.run_buttons = [self.bin_one, self.bin_all]

    # ================================================================ config
    def _fields_from_config(self, cfg):
        self.config = cfg
        self.config_name.setText(cfg.name)
        self.transition.setText(repr(cfg.transition_wavenumber))
        self.harmonic.setValue(cfg.harmonic)
        self.bin_size.setValue(cfg.bin_size_MHz)
        self.tof_auto.setChecked(cfg.tof_auto)
        self.tof_lower.setValue(cfg.tof_lower)
        self.tof_upper.setValue(cfg.tof_upper)
        for b in (self.tof_lower, self.tof_upper):
            b.setEnabled(not cfg.tof_auto)
        self.noise_mode.setCurrentText({v: k for k, v in NOISE_MODES.items()}[cfg.noise_mode])
        self.noise_window.setValue(cfg.noise_threshold)

    def config_from_fields(self):
        return replace(self.config, transition_wavenumber=float(self.transition.text()),
                       harmonic=self.harmonic.value(), bin_size_MHz=self.bin_size.value(),
                       tof_auto=self.tof_auto.isChecked(), tof_lower=self.tof_lower.value(),
                       tof_upper=self.tof_upper.value(), noise_mode=NOISE_MODES[self.noise_mode.currentText()],
                       noise_threshold=self.noise_window.value()).validate()

    def load_config(self):
        path, _ = QFileDialog.getOpenFileName(self, "Load experiment config", paths.CONFIGS_DIR,
                                              "Experiment config (*.toml)")
        if not path:
            return
        try:
            self._fields_from_config(bp.load_config(path))
            self.status.emit(f"Loaded {os.path.basename(path)}")
        except Exception as e:
            QMessageBox.warning(self, "Config error", f"Could not load {os.path.basename(path)}:\n{e}")

    def save_config(self):
        try:
            cfg = self.config_from_fields()
        except Exception as e:
            QMessageBox.warning(self, "Check the settings", str(e))
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save experiment config", paths.CONFIGS_DIR,
                                              "Experiment config (*.toml)")
        if path:
            if not path.endswith(".toml"):
                path += ".toml"
            bp.save_config(replace(cfg, name=os.path.splitext(os.path.basename(path))[0]), path)
            self.config_name.setText(os.path.splitext(os.path.basename(path))[0])
            self.status.emit(f"Saved {os.path.basename(path)}")

    # ================================================================ queue
    def browse(self):
        path = QFileDialog.getExistingDirectory(self, "Select scan folder")
        if path:
            self.folder.setText(path)

    def job_from_fields(self):
        folder = self.folder.text().strip()
        if not folder:
            raise ValueError("Choose a scan folder.")
        element, mass = self.element.text().strip(), self.mass.text().strip()
        if not element or not mass:
            raise ValueError("Enter the element and mass number.")
        exact = bp.exact_mass_from_elements(element, mass, paths.elements_dir())
        return bp.ScanJob(scan_folder=folder, element=element, mass_number=int(mass), exact_mass=exact,
                          config=self.config_from_fields())

    def add_to_queue(self):
        try:
            job = self.job_from_fields()
        except Exception as e:
            QMessageBox.warning(self, "Check the settings", str(e))
            return
        self.queue.append(job)
        cfg = job.config
        tof = "auto TOF" if cfg.tof_auto else f"TOF {cfg.tof_lower:g}–{cfg.tof_upper:g} μs"
        self.queue_list.addItem(f"{os.path.basename(os.path.normpath(job.scan_folder))}   ·   "
                                f"{job.element}-{job.mass_number}   ·   {tof}   ·   {cfg.noise_mode}")

    def remove_from_queue(self):
        row = self.queue_list.currentRow()
        if row >= 0:
            self.queue_list.takeItem(row)
            del self.queue[row]

    # ================================================================ binning
    def _busy(self, busy):
        for b in self.run_buttons:
            b.setEnabled(not busy)

    def bin_current(self):
        try:
            job = self.job_from_fields()
        except Exception as e:
            QMessageBox.warning(self, "Check the settings", str(e))
            return
        self._run([job])

    def bin_queue(self):
        if not self.queue:
            self.status.emit("The queue is empty. Add scans first.")
            return
        self._run(list(self.queue))

    def _run(self, jobs):
        def job(progress):
            binned, data, D, provenance = bp.bin_scans(jobs, status=progress)
            return binned, bp.event_histograms(data, D), provenance

        self.status.emit("Binning...")
        self.runner.run(job, self._done, self._failed)

    def _failed(self, message):
        self.status.emit(f"Binning failed: {message}")
        QMessageBox.warning(self, "Binning failed", message)

    def _done(self, result):
        self.binned, self.hists, self.provenance = result
        p = self.provenance
        n = len(p["scans"])
        gates = ", ".join(f"{s['tof_gate_us'][0]:.2f}–{s['tof_gate_us'][1]:.2f} μs" for s in p["scans"])
        self.summary.setText(f"{'%d scans combined' % n if n > 1 else 'One scan'}  ·  {p['total_counts']:,} counts"
                             f"  ·  {p['n_bins']} bins  ·  TOF {gates}")
        self.status.emit("Binning finished")
        for b in (self.export_button, self.send_button):
            b.setEnabled(True)
        self.redraw()

    def export_csv(self):
        if self.binned is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export binned data", "", "CSV files (*.csv)")
        if not path:
            return
        try:
            settings = bp.export_binned(self.binned, self.provenance or {}, path)
            self.status.emit(f"Exported {os.path.basename(path)} and {os.path.basename(settings)}")
        except Exception as e:
            QMessageBox.warning(self, "Export failed", str(e))

    def binned_scan(self):
        b = self.binned
        names = [os.path.basename(os.path.normpath(s.get("scan_folder", ""))) for s in self.provenance["scans"]]
        name = "+".join(n for n in names if n) or "binned"
        return multi_fit.Scan(name, b["x"].to_numpy(float), b["y"].to_numpy(float), b["yerr"].to_numpy(float),
                              b["bunches"].to_numpy(float))

    def send_to_fitting(self):
        if self.binned is None:
            return
        self.sendToFitting.emit(self.binned_scan(), self.element.text().strip(), self.mass.text().strip())

    # ================================================================ plot
    def redraw(self):
        fig = self.plot.figure
        fig.clear()
        t = self.theme
        if self.binned is None or self.binned.empty:
            empty_plot(fig.add_subplot(), "Bin a scan to see its spectrum")
            self.plot.draw()
            return
        b = self.binned
        x = b["x"].to_numpy(float)
        y = (b["y"] / b["bunches"]).to_numpy(float)
        yerr = (b["yerr"] / b["bunches"]).to_numpy(float)
        if self.view.value() == "Spectrum" or self.hists is None:
            ax = fig.add_subplot()
            ax.errorbar(x, y, yerr=yerr, fmt="o", ms=2.6, color=t.data, ecolor=t.data, elinewidth=0.7, alpha=0.85)
            ax.set_xlabel("Frequency / MHz")
            ax.set_ylabel("Counts per bunch")
            ax.set_title("Hyperfine spectrum", loc="left")
            self.plot.draw()
            return
        h = self.hists
        gs = fig.add_gridspec(2, 3, width_ratios=[1, 4, 0.12], height_ratios=[1, 3])
        top = fig.add_subplot(gs[0, 1])
        main = fig.add_subplot(gs[1, 1], sharex=top)
        left = fig.add_subplot(gs[1, 0], sharey=main)
        cax = fig.add_subplot(gs[1, 2])
        top.errorbar(x, y, yerr=yerr, fmt="o", ms=2, color=t.data, ecolor=t.data, elinewidth=0.6, alpha=0.85)
        top.set_ylabel("Per bunch")
        top.tick_params(labelbottom=False)
        top.set_title("Spectrum and time of flight", loc="left")
        cmap = "magma" if t.name == "dark" else "Blues"
        if h["h2d"].size:
            img = main.pcolormesh(h["freq_edges"], h["tof_edges"], np.ma.masked_less(h["h2d"].T, 1), cmap=cmap)
            fig.colorbar(img, cax=cax).set_label("Counts")
        main.grid(False)
        main.set_xlabel("Frequency / MHz")
        main.tick_params(labelleft=False)
        if len(h["tof_counts"]):
            edges = h["tof_profile_edges"]
            left.hist(edges[:-1], bins=edges, weights=h["tof_counts"], orientation="horizontal",
                      color=t.fit_colors[0], alpha=0.75)
        left.invert_xaxis()
        left.grid(False)
        left.set_ylabel("TOF / μs")
        left.set_xlabel("Counts")
        self.plot.draw()

    def restyle(self, theme):
        self.theme = theme
        self.plot.restyle()
        self.redraw()
