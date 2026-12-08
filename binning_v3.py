# -*- coding: utf-8 -*-
"""
Created on Mon Jul 7 12:22:47 2025

binning_v3.py

Version 3

Performs binning and file combining capabilities (and associated plots) of the interactive GUI.
User can export data single scans or combined scans formatted ready for fitting and analysis.
User adds queue list of scans which are combined as raw data and processed together.
Toggle to show TOF histogram or just the hyperfine spectra.

Author: Shay Rowlinson
"""


import os
import tkinter as tk
from tkinter import ttk, filedialog, StringVar, messagebox
import threading
import queue
import pandas as pd
import matplotlib
from matplotlib.figure import Figure
from matplotlib.gridspec import GridSpec
matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from dataclasses import replace
import binning_pipeline as bp
from Dopplershift_analysis import CM_TO_MHZ

NOISE_MODE_LABELS = {
    "Veto coincident count": "veto",
    "Drop whole bunch": "bunch",
    "Legacy (v3.0)": "legacy",
}

class Binning(ttk.Frame):
    """
    Dopplershift and bins CRIS scan data.
    User can add scans to a queue, then bin all as one dataset.
    """
    def __init__(self, parent):
        """
        Initialises the binning frame and widgets.
        """
        super().__init__(parent)
        self.grid_columnconfigure(0, weight=1)
        self.binned_data = None
        self.scan_queue = []
        self.provenance = None
        self.config = bp.ExperimentConfig()
        # The binning thread never touches Tk: it puts callables here and the GUI thread runs them.
        self._ui_queue = queue.Queue()
        self._build_gui()
        self.after(100, self._poll_ui_queue)
        self._fields_from_config(self.config)

    def _build_gui(self):
        """
        Builds the layout for the Binning tab.
        """
        header = ttk.Label(
            self, text="CRIS scan binning for hyperfine analysis",
            font=("Segoe UI", 18, "bold")
        )
        header.grid(row=0, column=0, pady=(5, 8), sticky="ew")
        self._build_param_frame()
        self.status_var = tk.StringVar(value="Ready.")
        status = ttk.Label(self, textvariable=self.status_var, font=("Segoe UI", 10, "italic"), anchor='w', foreground="#555")
        status.grid(row=2, column=0, sticky="ew", pady=(2, 8))
        self._build_plot_frame()
        self._build_bottom_controls()

    def _build_param_frame(self):
        """
        Creates and places all input widgets for user parameters in a labeled frame.
        """
        param_frame = ttk.LabelFrame(self, text="Parameters", padding=(16,10))
        param_frame.grid(row=1, column=0, sticky="ew", padx=6, pady=4)
        for i in range(8): param_frame.columnconfigure(i, weight=1)

        ttk.Label(param_frame, text="Scan folder:").grid(row=0, column=0, sticky='e', pady=3)
        self.folder_var = StringVar()
        folder_entry = ttk.Entry(param_frame, textvariable=self.folder_var, width=20, state='readonly')
        folder_entry.grid(row=0, column=1, columnspan=5, sticky='ew', padx=(0,6), pady=3)
        browse_btn = ttk.Button(param_frame, text="Browse...", command=self.browse_scan_folder)
        browse_btn.grid(row=0, column=6, padx=(0,6))

        ttk.Label(param_frame, text="Element symbol:").grid(row=1, column=0, sticky='e', pady=3)
        self.element_var = StringVar()
        element_entry = ttk.Entry(param_frame, textvariable=self.element_var, width=6)
        element_entry.grid(row=1, column=1, sticky='w', pady=3)

        ttk.Label(param_frame, text="Mass number:").grid(row=1, column=2, sticky='e', pady=3)
        self.massnumber_var = StringVar()
        massnumber_entry = ttk.Entry(param_frame, textvariable=self.massnumber_var, width=7)
        massnumber_entry.grid(row=1, column=3, sticky='w', pady=3)

        ttk.Label(param_frame, text="Harmonic:").grid(row=2, column=2, sticky='e', pady=3)
        self.harmonic_var = StringVar(value="4")
        harmonic_entry = ttk.Entry(param_frame, textvariable=self.harmonic_var, width=8)
        harmonic_entry.grid(row=2, column=3, sticky='w', pady=3)

        ttk.Label(param_frame, text="TOF gate (μs):").grid(row=2, column=4, sticky='e', pady=3)
        self.tof_lower_var = StringVar(value="0")
        self.tof_upper_var = StringVar(value="30")
        tof_lower_entry = ttk.Entry(param_frame, textvariable=self.tof_lower_var, width=7)
        tof_upper_entry = ttk.Entry(param_frame, textvariable=self.tof_upper_var, width=7)
        tof_lower_entry.grid(row=2, column=5, sticky='w', padx=(0,1), pady=3)
        ttk.Label(param_frame, text="–").grid(row=2, column=6, sticky='w')
        tof_upper_entry.grid(row=2, column=7, sticky='w', pady=3)

        ttk.Label(param_frame, text="Transition (cm⁻¹):").grid(row=1, column=4, sticky='e', pady=3)
        self.transition_var = StringVar()
        transition_entry = ttk.Entry(param_frame, textvariable=self.transition_var, width=12)
        transition_entry.grid(row=1, column=5, columnspan=2, sticky='w', pady=3)

        self.tof_auto_var = tk.BooleanVar(value=True)
        tof_auto_check = ttk.Checkbutton(
            param_frame, text="Auto TOF gate", variable=self.tof_auto_var,
            command=self._on_tof_auto_toggled
        )
        tof_auto_check.grid(row=3, column=4, columnspan=2, sticky='w', pady=3)
        self._tof_entries = (tof_lower_entry, tof_upper_entry)

        ttk.Label(param_frame, text="Bin size (MHz):").grid(row=3, column=0, sticky='e', pady=3)
        self.bin_size_var = StringVar(value="30")
        bin_size_entry = ttk.Entry(param_frame, textvariable=self.bin_size_var, width=10)
        bin_size_entry.grid(row=3, column=1, sticky='w', pady=3)
        
        bin_selected_btn = ttk.Button(param_frame, text="Bin Current Scan", command=self.bin_current_scan)
        self._run_buttons = [bin_selected_btn]
        bin_selected_btn.grid(row=0, column=7, padx=(16,0), sticky="ew")
        
        self.show_spectra_only = tk.BooleanVar(value=False)
        spectra_mode_check = ttk.Checkbutton(
            param_frame, text="Show Only Spectra", variable=self.show_spectra_only,
            command=self._redraw_plot_mode
        )
        spectra_mode_check.grid(row=3, column=7, sticky='e', padx=(6, 4), pady=(2, 0))

        ttk.Label(param_frame, text="Noise cut:").grid(row=4, column=0, sticky='e', pady=3)
        self.noise_mode_var = StringVar()
        noise_combo = ttk.Combobox(param_frame, textvariable=self.noise_mode_var, state='readonly',
                                   values=list(NOISE_MODE_LABELS), width=22)
        noise_combo.grid(row=4, column=1, sticky='w', pady=3)
        ttk.Label(param_frame, text="Window (μs):").grid(row=4, column=2, sticky='e', pady=3)
        self.noise_threshold_var = StringVar()
        ttk.Entry(param_frame, textvariable=self.noise_threshold_var, width=8).grid(row=4, column=3, sticky='w', pady=3)

        ttk.Label(param_frame, text="Experiment:").grid(row=4, column=4, sticky='e', pady=3)
        self.config_name_var = StringVar()
        ttk.Label(param_frame, textvariable=self.config_name_var).grid(row=4, column=5, sticky='w', pady=3)
        ttk.Button(param_frame, text="Load config...", command=self.load_config).grid(row=4, column=6, sticky='ew', padx=(0, 6))
        ttk.Button(param_frame, text="Save config...", command=self.save_config).grid(row=4, column=7, sticky='ew', padx=(16, 0))

    def _fields_from_config(self, cfg):
        """
        Fill the parameter fields from an ExperimentConfig.
        """
        self.config = cfg
        self.config_name_var.set(cfg.name)
        self.transition_var.set(repr(cfg.transition_wavenumber))
        self.harmonic_var.set(str(cfg.harmonic))
        self.bin_size_var.set(f"{cfg.bin_size_MHz:g}")
        self.tof_auto_var.set(cfg.tof_auto)
        self.tof_lower_var.set(f"{cfg.tof_lower:g}")
        self.tof_upper_var.set(f"{cfg.tof_upper:g}")
        label = {v: k for k, v in NOISE_MODE_LABELS.items()}[cfg.noise_mode]
        self.noise_mode_var.set(label)
        self.noise_threshold_var.set(f"{cfg.noise_threshold:g}")
        self._on_tof_auto_toggled()

    def _config_from_fields(self):
        """
        ExperimentConfig from the current fields; settings without a field come from the loaded config.
        """
        return replace(
            self.config,
            transition_wavenumber=float(self.transition_var.get()),
            harmonic=int(self.harmonic_var.get()),
            bin_size_MHz=float(self.bin_size_var.get()),
            tof_auto=bool(self.tof_auto_var.get()),
            tof_lower=float(self.tof_lower_var.get()),
            tof_upper=float(self.tof_upper_var.get()),
            noise_mode=NOISE_MODE_LABELS[self.noise_mode_var.get()],
            noise_threshold=float(self.noise_threshold_var.get()),
        ).validate()

    def load_config(self):
        path = filedialog.askopenfilename(
            title="Load experiment config", initialdir=os.path.join(os.path.dirname(os.path.abspath(__file__)), "configs"),
            filetypes=[("Experiment config", "*.toml")])
        if not path:
            return
        try:
            self._fields_from_config(bp.load_config(path))
            self.set_status(f"Loaded experiment config: {os.path.basename(path)}")
        except Exception as e:
            messagebox.showerror("Config error", f"Could not load {os.path.basename(path)}:\n{e}")

    def save_config(self):
        try:
            cfg = self._config_from_fields()
        except Exception as e:
            messagebox.showerror("Parameter error", str(e))
            return
        path = filedialog.asksaveasfilename(
            title="Save experiment config", defaultextension=".toml",
            initialdir=os.path.join(os.path.dirname(os.path.abspath(__file__)), "configs"),
            filetypes=[("Experiment config", "*.toml")])
        if path:
            bp.save_config(replace(cfg, name=os.path.splitext(os.path.basename(path))[0]), path)
            self.set_status(f"Saved experiment config: {os.path.basename(path)}")

    def _on_tof_auto_toggled(self):
        """
        Grey out the manual TOF gate fields while the automatic gate is on.
        """
        state = 'disabled' if self.tof_auto_var.get() else 'normal'
        for entry in self._tof_entries:
            entry.config(state=state)

    def _build_plot_frame(self):
        """
        Creates canvas for both figure set ups.
        """
        plot_frame = ttk.LabelFrame(self, text="Results", padding=(6,4))
        plot_frame.grid(row=3, column=0, sticky="nsew", padx=6, pady=2)
        plot_frame.columnconfigure(0, weight=1)
        plot_frame.rowconfigure(0, weight=1)
        self.fig = Figure(figsize=(3.45,4))
        self.canvas = FigureCanvasTkAgg(self.fig, master=plot_frame)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.toolbar = NavigationToolbar2Tk(self.canvas, plot_frame)
        self.toolbar.update()
        self.toolbar.pack(side="bottom", fill="x")

    def _build_bottom_controls(self):
        """
        Controls for multiscan/export
        """
        bottom_frame = ttk.Frame(self)
        bottom_frame.grid(row=4, column=0, sticky="ew", padx=8, pady=6)
        bottom_frame.columnconfigure(1, weight=1)

        # Add scans to queue
        add_btn = ttk.Button(bottom_frame, text="Add Scan", command=self.add_scan_to_queue)
        add_btn.grid(row=0, column=0, sticky="w", padx=(0, 8))

        # Listbox for queued scan
        lb_frame = ttk.Frame(bottom_frame)
        lb_frame.grid(row=0, column=1, padx=(0, 8), sticky="ew")
        self.scan_listbox = tk.Listbox(lb_frame, height=4, width=60)
        self.scan_listbox.pack(side="left", fill="both", expand=True)
        lb_scroll = ttk.Scrollbar(lb_frame, orient="vertical", command=self.scan_listbox.yview)
        lb_scroll.pack(side="right", fill="y")
        self.scan_listbox.config(yscrollcommand=lb_scroll.set)

        # Remove scans
        remove_btn = ttk.Button(bottom_frame, text="Remove Selected", command=self.remove_selected_scan)
        remove_btn.grid(row=0, column=2, sticky="w", padx=(0, 8))

        # Bin all scan
        binall_btn = ttk.Button(bottom_frame, text="Bin All", command=self.run_binning_thread)
        binall_btn.grid(row=0, column=3, sticky="w", padx=(0, 8))
        self._run_buttons.append(binall_btn)

        # Export CSVs
        self.export_button = ttk.Button(
            bottom_frame, text="Export data as CSV",
            command=self.export_csv, state="disabled"
        )
        self.export_button.grid(row=0, column=4, padx=(0,0))

    def browse_scan_folder(self):
        """
        Select scan location
        """
        path = filedialog.askdirectory(title="Select scan folder")
        if path:
            self.folder_var.set(path)

    def get_exact_mass(self, element, mass_number):
        """
        Find the exact mass from elements CSV for dopplershifting
        """
        elements_folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Elements")
        return bp.exact_mass_from_elements(element, mass_number, elements_folder)

    def _job_from_fields(self):
        """
        Build a ScanJob from the parameter fields. Raises ValueError with a readable message.
        """
        scan_folder = self.folder_var.get()
        if not scan_folder:
            raise ValueError("No scan folder selected.")
        element = self.element_var.get().strip()
        mass_number = self.massnumber_var.get().strip()
        if not element or not mass_number:
            raise ValueError("Element symbol and mass number must be provided.")
        exact_mass = self.get_exact_mass(element, mass_number)
        return bp.ScanJob(scan_folder=scan_folder, element=element, mass_number=int(mass_number),
                          exact_mass=exact_mass, config=self._config_from_fields())

    def add_scan_to_queue(self):
        try:
            job = self._job_from_fields()
        except Exception as e:
            messagebox.showerror("Parameter error", str(e))
            return
        self.scan_queue.append(job)
        cfg = job.config
        tof_text = "auto" if cfg.tof_auto else f"{cfg.tof_lower:g}-{cfg.tof_upper:g}μs"
        display = (f"{os.path.basename(os.path.normpath(job.scan_folder))} | {job.element}-{job.mass_number} | "
                   f"TOF: {tof_text} | noise: {cfg.noise_mode}")
        self.scan_listbox.insert(tk.END, display)
        self.set_status(f"Added scan: {display}")

    def remove_selected_scan(self):
        selection = self.scan_listbox.curselection()
        if not selection:
            return
        idx = selection[0]
        self.scan_listbox.delete(idx)
        del self.scan_queue[idx]
        self.set_status("Removed scan from queue.")

    def export_csv(self):
        if self.binned_data is None:
            messagebox.showwarning("No Data", "No binned data to export.")
            return
        save_path = filedialog.asksaveasfilename(defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if not save_path:
            return
        try:
            settings_path = bp.export_binned(self.binned_data, self.provenance or {}, save_path)
            messagebox.showinfo("Export Successful",
                                f"Binned data saved to:\n{save_path}\n\nSettings saved to:\n{settings_path}")
        except Exception as e:
            messagebox.showerror("Save Failed", f"Failed to save file:\n{e}")

    def _poll_ui_queue(self):
        """
        Run GUI updates queued by the binning thread.
        """
        try:
            while True:
                func, args = self._ui_queue.get_nowait()
                func(*args)
        except queue.Empty:
            pass
        self.after(100, self._poll_ui_queue)

    def _from_worker(self, func, *args):
        """
        Schedule func(*args) on the GUI thread; works from any thread.
        """
        if threading.current_thread() is threading.main_thread():
            func(*args)
        else:
            self._ui_queue.put((func, args))

    def set_status(self, msg):
        """
        Update the GUI status message. Safe to call from the binning thread.
        """
        if threading.current_thread() is threading.main_thread():
            self.status_var.set(msg)
            self.update_idletasks()
        else:
            self._ui_queue.put((self.status_var.set, (msg,)))

    def set_running_state(self, running=True):
        """
        Enable or disable the bin and export buttons depending on whether a process is running.
        """
        self._running = running
        state = 'disabled' if running else 'normal'
        for button in getattr(self, "_run_buttons", []):
            button.config(state=state)
        self.export_button.config(state=state if running else ('normal' if self.binned_data is not None else 'disabled'))

    def run_binning_thread(self):
        """
        Start binning in a background thread so the GUI doesn't freeze.
        """
        if getattr(self, "_running", False):
            return
        if not self.scan_queue:
            self.set_status("No scans in queue to bin.")
            return
        self.set_running_state(True)
        self.set_status("Running binning on all queued scans...")
        threading.Thread(target=self._binning_worker, args=(list(self.scan_queue),), daemon=True).start()

    def bin_current_scan(self):
        """
        Bin only the scan currently selected in the folder field, in the background.
        """
        if getattr(self, "_running", False):
            return
        try:
            job = self._job_from_fields()
        except Exception as e:
            messagebox.showerror("Parameter error", str(e))
            return
        self.set_running_state(True)
        self.set_status(f"Binning {os.path.basename(os.path.normpath(job.scan_folder))}...")
        threading.Thread(target=self._binning_worker, args=([job],), daemon=True).start()

    def run_binning(self):
        """
        Bin all queued scans in the calling thread (kept for scripts and tests).
        """
        if not self.scan_queue:
            self.set_status("No scans in queue to bin.")
            return
        self._binning_worker(list(self.scan_queue))

    def _binning_worker(self, jobs):
        """
        Runs the pipeline, then hands results back to the GUI thread.
        """
        try:
            binned, data, D, provenance = bp.bin_scans(jobs, status=self.set_status)
        except Exception as e:
            self._from_worker(self._binning_failed, e)
            return
        self._from_worker(self._binning_done, binned, data, D, provenance)

    def _binning_failed(self, error):
        self.set_status(f"Error during binning: {error}")
        self.set_running_state(False)
        messagebox.showerror("Binning Error", f"Could not bin:\n{error}")

    def _binning_done(self, binned, data, D, provenance):
        self.binned_data = binned
        self.provenance = provenance
        gates = ", ".join(f"{s['tof_gate_us'][0]:.2f}-{s['tof_gate_us'][1]:.2f} μs" for s in provenance["scans"])
        n = len(provenance["scans"])
        what = f"{n} scans combined" if n > 1 else "single scan"
        self.set_status(f"Binned {what}: {provenance['total_counts']} counts in {provenance['n_bins']} bins "
                        f"(TOF gate {gates}). Data may now be exported.")
        self.set_running_state(False)
        self.plot_results(data, D)

    def plot_results(self, data, D):
        """
        Plot either the hyperfine spectra or the full 3D histogram layout
        """
        import matplotlib.pyplot as plt
        import numpy as np
    
        # Store for redrawing
        self.last_data = data
        self.last_D = D
    
        self.fig.clf()
    
        if hasattr(self, "show_spectra_only") and self.show_spectra_only.get():
            # --- Only plot the top hyperfine spectrum ---
            ax_top = self.fig.subplots()
    
            if self.binned_data is not None and not self.binned_data.empty:
                ax_top.errorbar(
                    self.binned_data['x'],
                    self.binned_data['y'] / self.binned_data['bunches'],
                    xerr=self.binned_data['xerr'],
                    yerr=self.binned_data['yerr'] / self.binned_data['bunches'],
                    fmt='o', markersize=2, capsize=2,
                    color='red', ecolor='k'
                )
    
            ax_top.set_ylabel("Counts per bunch", fontsize=8)
            ax_top.set_title("Hyperfine Spectrum", fontsize=13)
            ax_top.grid(True, linestyle='--', alpha=0.25)
            ax_top.set_xlabel("Relative Frequency / MHz", fontsize=12)
            ax_top.tick_params(axis='both', labelsize=9)
    
            self.fig.tight_layout()
            self.canvas.draw()
            return
    
        # Defalt: full 3 plot layout
        gs = GridSpec(
            4, 5,
            figure=self.fig,
            width_ratios=[1, 4, 4, 4, 0.25],
            hspace=0.25,
            wspace=0.25
        )
        ax_main = self.fig.add_subplot(gs[1:, 1:4])
        ax_top = self.fig.add_subplot(gs[0, 1:4], sharex=ax_main)
        ax_left = self.fig.add_subplot(gs[1:, 0], sharey=ax_main)
        cax = self.fig.add_subplot(gs[1:, 4])
    
        plt.setp(ax_top.get_xticklabels(), visible=False)
        plt.setp(ax_left.get_yticklabels(), visible=False)
    
        wn = D._wn_channel  # holds the Doppler-shifted wavenumber after binning
        if 'delta_t' in data.columns and wn in data.columns:
            valid = (data['delta_t'] > 1) & (data[wn].notna())
            freq = data.loc[valid, wn] * CM_TO_MHZ
            transition_frequency = D._transition_wavenumber * CM_TO_MHZ
            rel_freq = freq - transition_frequency
            time = data.loc[valid, 'delta_t']
        else:
            rel_freq = np.array([])
            time = np.array([])
    
        h, xedges, yedges, img = ax_main.hist2d(
            rel_freq, time, bins=[75, 100], cmap='Blues', cmin=1
        )
        cb = self.fig.colorbar(img, cax=cax)
        cb.set_label("Counts", fontsize=11)
        cb.ax.tick_params(labelsize=9)
    
        ax_main.set_xlabel("Relative Frequency / MHz", fontsize=12)
        ax_main.set_ylabel("TOF (μs)", fontsize=13)
    
        if self.binned_data is not None and not self.binned_data.empty:
            ax_top.errorbar(
                self.binned_data['x'],
                self.binned_data['y'] / self.binned_data['bunches'],
                xerr=self.binned_data['xerr'],
                yerr=self.binned_data['yerr'] / self.binned_data['bunches'],
                fmt='.', markersize=2, capsize=2,
                color='k', ecolor='white'
            )
        ax_top.set_ylabel("Counts per bunch", fontsize=8)
        ax_top.set_title("Hyperfine Spectrum", fontsize=13)
        ax_top.grid(True, linestyle='--', alpha=0.25)
        ax_top.tick_params(axis='x', labelbottom=False, which='both')
        ax_top.tick_params(axis='y', labelsize=9)
    
        if time is not None and len(time) > 0:
            ax_left.hist(
                time[time > 0],
                bins=50,
                orientation='horizontal',
                color='cornflowerblue',
                edgecolor='navy',
                alpha=0.85,
                linewidth=1.0
            )
        ax_left.set_xlabel("Counts", fontsize=11)
        ax_left.set_ylabel("Time / μs", fontsize=11)
        ax_left.invert_xaxis()
        ax_left.tick_params(axis='y', labelleft=False, which='both')
        ax_left.tick_params(axis='x', labelsize=9)
    
        ax_top.tick_params(axis='x', which='both', bottom=False, top=False, labelbottom=False)
        ax_left.tick_params(axis='y', which='both', left=False, right=False, labelleft=False)
        ax_main.tick_params(axis='both', labelsize=10)
    
        self.fig.tight_layout()
        self.canvas.draw()

        
    def _redraw_plot_mode(self):
        """
        Redraw the plot if the plot mode has changed.
        """
        if hasattr(self, "last_data") and hasattr(self, "last_D"):
            self.plot_results(self.last_data, self.last_D)
