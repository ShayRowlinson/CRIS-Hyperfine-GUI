# -*- coding: utf-8 -*-
"""
Created on Mon Jul 7 12:21:57 2025

fitting_v3.py

Version 3

Performs hyperfine structure fitting capabilities of the interactive GUI.
User imports scan data in format exported from binning tab, and inputs starting parameters.
Program exports saved results to /{Elemental Symbol}_Results/{Mass Number}
Now with ismoeric fitting capability. Exports parameters of the currently selected fit.
With Auto start for starting values, a choice of intensity model and peak shape,
and a line-shape comparison by AIC.

Author: Shay Rowlinson
"""

import os
from tkinter import ttk, filedialog, messagebox, simpledialog, DoubleVar, BooleanVar, StringVar
import tkinter as tk
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
import hfs_fitting
from matplotlib.figure import Figure
import threading
import queue
import auto_start
import multi_fit
import paths

DEFAULT_J_L = 1.5
INTENSITY_CHOICES = ("Racah", "Saturation", "Free")
PEAK_CHOICES = {"Voigt": "voigt", "Skewed Voigt": "skewvoigt"}
# Fit statistic for Fit Peaks. Poisson maximises the likelihood of the raw counts in each bin,
# which is right for any number of counts; chi-square uses the yerr column of the scan.
STATISTICS_CHOICES = {"Chi-square": "chi2", "Poisson": "poisson"}
DEFAULT_J_U = 1.5

def parse_spins(text, mass=None):
    """Spins from '0.5-9.5' (a range, in steps of 1/2 matching the mass number's parity) or '1, 2, 5'."""
    text = text.strip()
    if "-" in text.lstrip("-") and "," not in text:
        low, high = (float(t) for t in text.split("-", 1))
        spins = multi_fit.candidate_spins(mass, low, high)
    else:
        spins = [float(t) for t in text.replace(";", ",").split(",") if t.strip()]
    if not spins or any(s < 0 or (2 * s) % 1 for s in spins):
        raise ValueError("Spins must be zero or positive multiples of 1/2.")
    return spins


class Fitting(ttk.Frame):
    """
    Fitting tab for hyperfine structure scan fitting in CRIS data, with isomeric (two-fit) support.
    User can import scan, set parameters for Fit 1 and Fit 2, and view/fit both overlays on same plot.
    """
    def __init__(self, parent):
        """
        Initialise fitting frame and widgets.
        """
        super().__init__(parent)
        self.filepath = None
        self.data = None

        # Fit tracking: each fit stores its state
        self.selected_fit = 1  # Which fit is selected for editing 
        self.fits = {
            1: {
                "active": False,
                "estimate_visible": False,
                "fit_curve": None,
                "estimate_curve": None,
                "fit_x": None,
                "last_fit_hfs": None,
                "fit_result": None
            },
            2: {
                "active": False,
                "estimate_visible": False,
                "fit_curve": None,
                "estimate_curve": None,
                "fit_x": None,
                "last_fit_hfs": None,
                "fit_result": None
            }
        }

        # Variables for parameters (per fit)
        self.I_vars = {1: DoubleVar(), 2: DoubleVar()}
        self.A_l_vars = {1: DoubleVar(value=0), 2: DoubleVar(value=0)}
        self.A_u_vars = {1: DoubleVar(value=0), 2: DoubleVar(value=0)}
        self.B_l_vars = {1: DoubleVar(value=0), 2: DoubleVar(value=0)}
        self.B_u_vars = {1: DoubleVar(value=0), 2: DoubleVar(value=0)}
        
        # Fixing variables
        self.A_l_fix = {1: BooleanVar(), 2: BooleanVar()}
        self.A_u_fix = {1: BooleanVar(), 2: BooleanVar()}
        self.B_l_fix = {1: BooleanVar(), 2: BooleanVar()}
        self.B_u_fix = {1: BooleanVar(), 2: BooleanVar()}
        
        # Ratio variables - detached from individual fixes
        self.Au_Al_fix = {1: BooleanVar(), 2: BooleanVar()}
        self.Bu_Bl_fix = {1: BooleanVar(), 2: BooleanVar()}
        
        self.df_vars = {1: DoubleVar(value=0), 2: DoubleVar(value=0)}
        self.scale_vars = {1: DoubleVar(value=10), 2: DoubleVar(value=10)}
        self.FWHMg_vars = {1: DoubleVar(value=100), 2: DoubleVar(value=100)}
        self.FWHMl_vars = {1: DoubleVar(value=100), 2: DoubleVar(value=100)}
        # Line shape (per fit). Intensities: Racah, Saturation (Racah bent towards the saturated
        # limit by one parameter) or Free (one amplitude per line, the behaviour of version 3.0).
        self.intensity_mode = {1: StringVar(value="Free"), 2: StringVar(value="Free")}
        self.peak_shape = {1: StringVar(value="Voigt"), 2: StringVar(value="Voigt")}
        self.sidepeaks = {1: tk.IntVar(value=0), 2: tk.IntVar(value=0)}
        # One constant background is fitted for the whole spectrum, so both fits share it.
        shared_background = DoubleVar(value=0.0005)
        self.background_vars = {1: shared_background, 2: shared_background}
        self._background_max = 0.01  # slider range, set from the data when a scan is imported
        self.model_at_data = None    # full fitted model at the data points, for residuals
        self.A_ratio = {1: None, 2: None}
        self.B_ratio = {1: None, 2: None}
        self._updating_A = False
        self._updating_B = False

        # Shared variables
        self.element_var = StringVar()
        self.massnumber_var = StringVar()
        self.Jl_var = DoubleVar(value=DEFAULT_J_L)
        self.Ju_var = DoubleVar(value=DEFAULT_J_U)
        self.fit1_active = BooleanVar(value=False)
        self.fit2_active = BooleanVar(value=False)
        self.statistics_var = StringVar(value="Chi-square")

        self._build_gui()
        self._add_param_traces()

    def _build_gui(self):
        """
        Build the full GUI: fit selection, plot, parameter frame, buttons, etc.
        """
        # Top fit selection controls 
        control_frame = ttk.Frame(self)
        control_frame.grid(row=0, column=0, sticky="ew", padx=2, pady=(10, 0), columnspan=2)

        # Fit radiobuttons
        self.fit_select_var = tk.IntVar(value=1)
        ttk.Radiobutton(control_frame, text="Fit 1", variable=self.fit_select_var, value=1, command=lambda: self._on_fit_toggle(1)).grid(row=0, column=0, padx=(0,6))
        ttk.Radiobutton(control_frame, text="Fit 2", variable=self.fit_select_var, value=2, command=lambda: self._on_fit_toggle(2)).grid(row=0, column=2, padx=(0,10))
        # Active checkboxes
        ttk.Checkbutton(control_frame, text="Active", variable=self.fit1_active, command=lambda: self._on_active_toggle(1)).grid(row=0, column=1, padx=(0,12))
        ttk.Checkbutton(control_frame, text="Active", variable=self.fit2_active, command=lambda: self._on_active_toggle(2)).grid(row=0, column=3, padx=(0,12))
        # Show Estimate
        ttk.Button(control_frame, text="Show Estimate (Fit 1)", command=lambda: self._on_show_estimate(1)).grid(row=0, column=4, padx=(6,0))
        ttk.Button(control_frame, text="Show Estimate (Fit 2)", command=lambda: self._on_show_estimate(2)).grid(row=0, column=5, padx=(6,0))
        ttk.Label(control_frame, text="Statistics:").grid(row=0, column=6, padx=(16, 4))
        ttk.Combobox(control_frame, textvariable=self.statistics_var, values=tuple(STATISTICS_CHOICES),
                     state="readonly", width=11).grid(row=0, column=7)

        # --- Parameter inputs ---
        param_frame = ttk.LabelFrame(self, text="Spin and isotope parameters", padding=(10, 6))
        param_frame.grid(row=1, column=0, sticky="ew", padx=2)
        ttk.Label(param_frame, text="Element symbol:").grid(row=0, column=0, sticky='e', pady=3)
        ttk.Entry(param_frame, textvariable=self.element_var, width=6).grid(row=0, column=1, sticky='w', pady=3)
        ttk.Label(param_frame, text="Mass number:").grid(row=0, column=2, sticky='e', pady=3)
        ttk.Entry(param_frame, textvariable=self.massnumber_var, width=7).grid(row=0, column=3, sticky='w', pady=3)
        ttk.Label(param_frame, text="J_l").grid(row=1, column=0, sticky="e")
        ttk.Entry(param_frame, textvariable=self.Jl_var, width=5).grid(row=1, column=1, sticky="w")
        ttk.Label(param_frame, text="J_u").grid(row=1, column=2, sticky="e")
        ttk.Entry(param_frame, textvariable=self.Ju_var, width=5).grid(row=1, column=3, sticky="w")
        ttk.Label(param_frame, text="I (selected fit)").grid(row=2, column=0, sticky="e")
        self.I_entry = ttk.Entry(param_frame, textvariable=self.I_vars[self.selected_fit], width=5)
        self.I_entry.grid(row=2, column=1, sticky="w")

        # --- Main plot ---
        plot_frame = ttk.LabelFrame(self, text="Scan Fit", padding=(6,4))
        plot_frame.grid(row=2, column=0, sticky="nsew", pady=8)
        self.fig = Figure(figsize=(6,2.5))
        self.ax = self.fig.subplots()
        self.canvas = FigureCanvasTkAgg(self.fig, master=plot_frame)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.toolbar = NavigationToolbar2Tk(self.canvas, plot_frame)
        self.toolbar.update()
        self.toolbar.pack(side="bottom", fill="x")

        # --- Fit parameter control ---
        self.fitparam_frame = ttk.LabelFrame(self, text="Fit parameters (selected fit)", padding=(10, 6))
        self.fitparam_frame.grid(row=1, column=1, rowspan=2, sticky="ns", padx=(8,2), pady=(0,8))
        self._render_param_widgets()

        # --- Fitted parameter display area ---
        self.fit_results_label = ttk.Label(self.fitparam_frame, text="Fit results (selected fit):", font=('Segoe UI', 10, 'bold'))
        self.fit_results_label.grid(row=12, column=0, columnspan=4, sticky="w", pady=(10,0))
        self.fit_results_box = tk.Text(self.fitparam_frame, height=10, width=44, font=("Consolas", 9), state='disabled', background="#f7f7ff")
        self.fit_results_box.grid(row=13, column=0, columnspan=5, sticky="ew", pady=(0,6))

        # --- Buttons ---
        button_frame = ttk.Frame(self)
        button_frame.grid(row=3, column=0, columnspan=2, sticky="ew", pady=(8,2))
        # Buttons that start or change a fit are disabled while one runs in the background.
        self._busy_buttons = []
        for col, (text, command, padx) in enumerate((
                ("Import scan(s)", self._import_scan, 5), ("Fit Peaks", self._fit_peaks, 5),
                ("Import parameters", self._import_parameters, 10), ("Save fit parameters", self._save_fit_parameters, 5),
                ("Expand Plot", self._expand_plot, 5), ("Auto start", self._auto_start, 5),
                ("Compare line shapes", self._compare_lineshapes, 5), ("Several scans...", self._several_scans, 5),
                ("Find spin", self._find_spin, 5), ("Clear Fit", self._clear_selected_fit, 5))):
            button = ttk.Button(button_frame, text=text, command=command)
            button.grid(row=0, column=col, padx=padx)
            if text != "Expand Plot":
                self._busy_buttons.append(button)
        self._busy = False

    def _render_param_widgets(self):
        """
        Clears and re-renders the parameter controls for the currently selected fit.
        """
        for child in self.fitparam_frame.winfo_children():
            info = child.grid_info()
            if info.get("row") not in (12, 13):
                child.destroy()
        fit = self.selected_fit  # 1 or 2
        
        self._add_param_slider(self.fitparam_frame, 0, "A_l", self.A_l_vars[fit], self.A_l_fix[fit])
        self._add_param_slider(self.fitparam_frame, 1, "A_u", self.A_u_vars[fit], self.A_u_fix[fit])
        # Fix unlinked checkbox
        ttk.Checkbutton(self.fitparam_frame, text="A_u/A_l Fix", variable=self.Au_Al_fix[fit]).grid(row=1, column=4)
        
        self._add_param_slider(self.fitparam_frame, 2, "B_l", self.B_l_vars[fit], self.B_l_fix[fit])
        self._add_param_slider(self.fitparam_frame, 3, "B_u", self.B_u_vars[fit], self.B_u_fix[fit])
        ttk.Checkbutton(self.fitparam_frame, text="B_u/B_l Fix", variable=self.Bu_Bl_fix[fit]).grid(row=3, column=4)
        
        self._add_param_slider(self.fitparam_frame, 4, "df (MHz)", self.df_vars[fit])
        self._add_param_slider(self.fitparam_frame, 5, "scale", self.scale_vars[fit], from_=0, to=20)
        self._add_param_slider(self.fitparam_frame, 6, "FWHM_g", self.FWHMg_vars[fit], from_=0, to=5000)
        self._add_param_slider(self.fitparam_frame, 7, "FWHM_l", self.FWHMl_vars[fit], from_=0, to=5000)
        self._add_param_slider(self.fitparam_frame, 9, "Background", self.background_vars[fit], from_=0, to=self._background_max)
        ttk.Label(self.fitparam_frame, text="Intensities").grid(row=10, column=0, sticky="e")
        ttk.Combobox(self.fitparam_frame, textvariable=self.intensity_mode[fit], values=INTENSITY_CHOICES,
                     state="readonly", width=10).grid(row=10, column=1, columnspan=2, sticky="w")
        ttk.Label(self.fitparam_frame, text="Peak").grid(row=11, column=0, sticky="e")
        ttk.Combobox(self.fitparam_frame, textvariable=self.peak_shape[fit], values=tuple(PEAK_CHOICES),
                     state="readonly", width=12).grid(row=11, column=1, columnspan=2, sticky="w")
        ttk.Label(self.fitparam_frame, text="Side peaks").grid(row=11, column=3, sticky="e")
        ttk.Spinbox(self.fitparam_frame, from_=0, to=3, textvariable=self.sidepeaks[fit], width=3).grid(row=11, column=4, sticky="w")

    def _add_param_slider(self, parent, row, label, var, fix_var=None, from_=-2000, to=2000):
        """Helper to add a label, slider, entry and (optionally) fix checkbox for a fit parameter."""
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="e")
        slider = ttk.Scale(parent, from_=from_, to=to, variable=var, orient="horizontal", length=80)
        slider.grid(row=row, column=1, sticky="ew")
        entry = ttk.Entry(parent, textvariable=var, width=7)
        entry.grid(row=row, column=2, sticky="w")
        if fix_var is not None:
            ttk.Checkbutton(parent, text="Fix", variable=fix_var).grid(row=row, column=3, padx=2)

    def _add_param_traces(self):
        """
        Sets up traces for parameter sliders and fix ratio logic for both fits.
        """
        for fit in (1,2):
            self.A_l_vars[fit].trace_add("write", lambda *args, fit=fit: self._on_A_var_changed("A_l", fit))
            self.A_u_vars[fit].trace_add("write", lambda *args, fit=fit: self._on_A_var_changed("A_u", fit))
            self.Au_Al_fix[fit].trace_add("write", lambda *args, fit=fit: self._on_A_ratio_fix_toggled(fit))
            
            self.B_l_vars[fit].trace_add("write", lambda *args, fit=fit: self._on_B_var_changed("B_l", fit))
            self.B_u_vars[fit].trace_add("write", lambda *args, fit=fit: self._on_B_var_changed("B_u", fit))
            self.Bu_Bl_fix[fit].trace_add("write", lambda *args, fit=fit: self._on_B_ratio_fix_toggled(fit))
            
            for var in [
                self.df_vars[fit], self.scale_vars[fit], self.FWHMg_vars[fit], self.FWHMl_vars[fit],
                self.background_vars[fit],
                self.intensity_mode[fit], self.peak_shape[fit], self.sidepeaks[fit]
            ]:
                var.trace_add("write", lambda *args, fit=fit: self._slider_update_estimate(fit))

    def _on_fit_toggle(self, fit_num):
        self.selected_fit = fit_num
        self.I_entry.config(textvariable=self.I_vars[fit_num])
        self._render_param_widgets()
        self._update_fit_results_box()

    def _on_active_toggle(self, fit_num):
        self.fits[fit_num]["active"] = not self.fits[fit_num]["active"]

    def _on_show_estimate(self, fit_num):
        self.fits[fit_num]["estimate_visible"] = not self.fits[fit_num]["estimate_visible"]
        self._update_estimate(fit_num)

    def _update_estimate(self, fit_num):
        if self.data is None or not self.fits[fit_num]["estimate_visible"]:
            self.fits[fit_num]["estimate_curve"] = None
            self._plot_data()
            return
        x_data, _, _ = self._spectrum()
        params = self._collect_fit_params(fit_num)
        
        hfs = hfs_fitting.build_hfs(params, fit_num)
        fit_x = np.linspace(x_data.min(), x_data.max(), 500)
        estimate_curve = hfs_fitting.evaluate(x_data, [hfs], params["background"], fit_x)
        self.fits[fit_num]["estimate_curve"] = estimate_curve
        self.fits[fit_num]["fit_x"] = fit_x
        self._plot_data()

    ESTIMATE_DELAY_MS = 120  # redraw the estimate once a slider has been still this long

    def _slider_update_estimate(self, fit_num):
        """Slider moved: redraw the estimate shortly after it stops, not on every tick."""
        if not self.fits[fit_num]["estimate_visible"]:
            return
        pending = getattr(self, "_estimate_after", {})
        if pending.get(fit_num):
            self.after_cancel(pending[fit_num])
        pending[fit_num] = self.after(self.ESTIMATE_DELAY_MS, self._delayed_estimate, fit_num)
        self._estimate_after = pending

    def _delayed_estimate(self, fit_num):
        self._estimate_after[fit_num] = None
        try:
            self._update_estimate(fit_num)
        except (tk.TclError, ValueError):
            pass  # a half-typed number in an entry box: wait for the next change

    def _import_scan(self):
        path = filedialog.askopenfilename(title="Select binned scan CSV", filetypes=[("CSV", "*.csv")])
        if not path:
            return
        self.filepath = path
    
        df = None
        for sep in [";", ","]:
            try:
                temp = pd.read_csv(self.filepath, sep=sep)
                if all(col in temp.columns for col in ["x", "y", "yerr", "bunches"]):
                    df = temp
                    break
            except Exception:
                continue
    
        if df is None:
            messagebox.showerror("CSV Error", "Could not read CSV file with required columns ('x', 'y', 'yerr', 'bunches').\nCheck delimiter and headers.")
            self.data = None
            return
    
        self.data = df
        y = (df['y'] / df['bunches']).to_numpy(dtype=float)
        y_max = float(np.nanmax(y[np.isfinite(y)])) if np.isfinite(y).any() else 0.0
        self._background_max = y_max if y_max > 0 else 0.01
        self._render_param_widgets()
        self.model_at_data = None
        for fit_num in (1,2):
            self.fits[fit_num]["fit_curve"] = None
            self.fits[fit_num]["estimate_curve"] = None
            self.fits[fit_num]["fit_x"] = None
            # a fit of the previous scan must not be saved, or subtracted by Auto start, for this one
            self.fits[fit_num]["last_fit_hfs"] = None
            self.fits[fit_num]["fit_stats"] = None
            self.fits[fit_num]["diagnostics"] = None
        self._update_fit_results_box()
        self._plot_data()
        for fit_num in (1,2):
            if self.fits[fit_num]["estimate_visible"]:
                self._update_estimate(fit_num)

    def _plot_data(self):
        self.fig.clf()
        self.ax = self.fig.subplots()
        if self.data is None:
            self.ax.set_title("No scan loaded.")
            self.canvas.draw()
            return
        x, y, yerr = self._spectrum()
        self.ax.errorbar(x, y, yerr=yerr, fmt='o', color='red', markersize=2, ecolor='k', capsize=2, label='Data')
        
        colors = {1: 'green', 2: 'purple'}
        fit_labels = {1: 'Fit 1', 2: 'Fit 2'}
        estimate_labels = {1: 'Estimate 1', 2: 'Estimate 2'}
        for fit_num in (1,2):
            if self.fits[fit_num]["estimate_visible"] and self.fits[fit_num]["estimate_curve"] is not None and self.fits[fit_num]["fit_x"] is not None:
                self.ax.plot(self.fits[fit_num]["fit_x"], self.fits[fit_num]["estimate_curve"], color=colors[fit_num], linestyle='--', label=estimate_labels[fit_num])
            if self.fits[fit_num]["fit_curve"] is not None and self.fits[fit_num]["fit_x"] is not None:
                self.ax.plot(self.fits[fit_num]["fit_x"], self.fits[fit_num]["fit_curve"], color=colors[fit_num], label=fit_labels[fit_num])
        self.ax.set_ylabel('Counts per bunch')
        self.ax.legend()
        self.ax.set_title(os.path.basename(self.filepath) if self.filepath else "Scan")
        self.ax.set_xlabel("Frequency offset / MHz")
        self.ax.grid(True)
        self.fig.tight_layout()
        self.canvas.draw()

    def _fit_peaks(self):
        """
        Runs SATLAS2 fitting for all fits currently set as active.
        """
        if self.data is None:
            messagebox.showerror("No scan loaded", "Please import a scan CSV first.")
            return
        fits_to_run = []
        if self.fit1_active.get():
            fits_to_run.append(1)
        if self.fit2_active.get():
            fits_to_run.append(2)
        if not fits_to_run:
            messagebox.showinfo("No fit active", "Please activate at least one fit.")
            return
        
        x, y, yerr = self._spectrum()
        likelihood = STATISTICS_CHOICES.get(self.statistics_var.get(), "chi2")
        counts = self.data['y'].to_numpy(dtype=float)
        bunches = self.data['bunches'].to_numpy(dtype=float)
        # bins without bunches hold no measurement (and no rate)
        used = bunches > 0

        active_models = {}
        for fit_num in fits_to_run:
            params = self._collect_fit_params(fit_num)
            hfs = hfs_fitting.build_hfs(params, fit_num)
            fix, A_ratio, B_ratio = self._fit_inputs(fit_num)
            hfs_fitting.apply_constraints(hfs, fit_num, fix=fix, A_ratio=A_ratio, B_ratio=B_ratio)
            active_models[fit_num] = hfs

        for hfs in active_models.values():
            hfs_fitting.set_bounds(hfs, x)
        repr_bkg = self.background_vars[fits_to_run[0]].get()
        names = " and ".join(str(n) for n in fits_to_run)
        self._show_auto_text(f"Fitting fit {names}...\n")

        def job(progress):
            return hfs_fitting.fit_spectrum(x[used], y[used], yerr[used], list(active_models.values()), repr_bkg,
                                            likelihood=likelihood, counts=counts[used], bunches=bunches[used])

        self._run_in_background(job, lambda result: self._fit_done(fits_to_run, active_models, x, *result),
                                "Fitting error")

    def _fit_done(self, fits_to_run, active_models, x, f, datasource, report):
        """Show a finished fit (runs on the GUI thread)."""
        fit_x = np.linspace(np.min(x), np.max(x), 500)
        background = hfs_fitting.fitted_background(datasource)
        # residuals use the full model (all fits + background) at the data points
        self.model_at_data = datasource.evaluate(x)

        stats = hfs_fitting.fit_statistics(f)
        for fit_num in fits_to_run:
            hfs = active_models[fit_num]
            self.fits[fit_num]["last_fit_hfs"] = hfs
            self.fits[fit_num]["fit_stats"] = stats
            # each fit is drawn on its own, on top of the shared background
            self.fits[fit_num]["fit_curve"] = hfs.f(fit_x) + background
            self.fits[fit_num]["fit_x"] = fit_x
            self.fits[fit_num]["estimate_visible"] = False
            self.fits[fit_num]["estimate_curve"] = None
        for fit_num in fits_to_run:
            self._load_fitted_values(fit_num, active_models[fit_num], background)

        diagnostics = hfs_fitting.fit_diagnostics(f, report)
        for fit_num in fits_to_run:
            self.fits[fit_num]["diagnostics"] = diagnostics
        self._plot_data()
        self._update_fit_results_box()
        if diagnostics:
            messagebox.showwarning("Check this fit", "\n\n".join(diagnostics))

    def _collect_fit_params(self, fit_num):
        """Collects all fit parameter values from GUI for fit_num (1 or 2)."""
        return {
            "A_l": self.A_l_vars[fit_num].get(),
            "A_u": self.A_u_vars[fit_num].get(),
            "B_l": self.B_l_vars[fit_num].get(),
            "B_u": self.B_u_vars[fit_num].get(),
            "df": self.df_vars[fit_num].get(),
            "scale": self.scale_vars[fit_num].get(),
            "FWHMg": self.FWHMg_vars[fit_num].get(),
            "FWHMl": self.FWHMl_vars[fit_num].get(),
            "I": self.I_vars[fit_num].get(),
            "J_l": self.Jl_var.get(),
            "J_u": self.Ju_var.get(),
            "intensities": self.intensity_mode[fit_num].get().lower(),
            "racah": self.intensity_mode[fit_num].get() == "Racah",
            "peak": PEAK_CHOICES[self.peak_shape[fit_num].get()],
            "sidepeaks": self._sidepeak_count(fit_num),
            "background": self.background_vars[fit_num].get(),
        }

    def _import_parameters(self):
        """Import parameters from Elements CSV."""
        element = self.element_var.get().strip()
        mass_number = self.massnumber_var.get().strip()
        if not element or not mass_number:
            messagebox.showerror("Error", "Please provide both element symbol and mass number.")
            return
    
        csv_path = os.path.join(paths.elements_dir(), f"{element.capitalize()}.csv")
        if not os.path.exists(csv_path):
            messagebox.showerror("Error", f"No data file found for {element} at {csv_path}")
            return
    
        try:
            df = pd.read_csv(csv_path)
            match = df[df['Mass'] == int(mass_number)]
            if match.empty:
                messagebox.showerror("Error", f"No isotope with mass {mass_number} found for {element}")
                return
    
            fit = self.selected_fit
            found_params = []
            missing_params = []

            def get_value(col):
                if col not in match:
                    missing_params.append(col)
                    return 0.0
                val = match[col].values[0]
                if pd.isna(val):
                    missing_params.append(col)
                    return 0.0
                else:
                    found_params.append(col)
                    return float(val)
    
            self.A_l_vars[fit].set(get_value('A_l'))
            self.A_u_vars[fit].set(get_value('A_u'))
            self.B_l_vars[fit].set(get_value('B_l'))
            self.B_u_vars[fit].set(get_value('B_u'))
            
            if 'I' in match:
                I_val = match['I'].values[0]
                if pd.isna(I_val):
                    missing_params.append('I')
                    self.I_vars[fit].set(0.0)
                else:
                    found_params.append('I')
                    self.I_vars[fit].set(float(I_val))
            
            if 'centroid' in match:
                centroid_val = match['centroid'].values[0]
                if pd.isna(centroid_val):
                    missing_params.append('centroid')
                    self.df_vars[fit].set(0.0)
                else:
                    found_params.append('centroid')
                    self.df_vars[fit].set(float(centroid_val))

            msg = f"Parameters imported for {element}-{mass_number} (fit {fit}):\n"
            if found_params:
                msg += "\nFound: " + ", ".join(found_params)
            if missing_params:
                msg += "\nMissing (set to 0): " + ", ".join(missing_params)
            messagebox.showinfo("Parameter Import Summary", msg)
    
        except Exception as e:
            messagebox.showerror("Error", f"Failed to import parameters: {e}")

    def _save_fit_parameters(self):
        """Saves fit parameters and uncertainties for the currently selected fit."""
        import csv
        fit = self.selected_fit
        if not self.fits[fit]["last_fit_hfs"]:
            messagebox.showerror("No fit", "No fit has been performed yet for this fit. Fit data before saving parameters.")
            return
        element = self.element_var.get().strip()
        mass = self.massnumber_var.get().strip()
        if not element or not mass:
            messagebox.showerror("Error", "Element and mass number required in parameter fields.")
            return
        scan_number = simpledialog.askstring("Scan Number", "Enter scan number for this fit (e.g. 1234):")
        if not scan_number:
            messagebox.showerror("Cancelled", "Scan number is required to save parameters.")
            return
        try:
            int(scan_number)
        except ValueError:
            messagebox.showerror("Invalid input", "Scan number must be an integer.")
            return
        
        save_dir = paths.results_dir(element, mass)
        os.makedirs(save_dir, exist_ok=True)
        save_path = os.path.join(save_dir, "Saved_Parameters.csv")
        
        fit_params = self.fits[fit]["last_fit_hfs"].params
        centroid_param = fit_params["centroid"]
        
        def safe_unc(param):
            return getattr(param, "unc", "")

        param_dict = {
            "scan": scan_number,
            "I": self.I_vars[fit].get(),
            "A_l": fit_params["Al"].value,
            "A_l_err": safe_unc(fit_params["Al"]),
            "A_u": fit_params["Au"].value,
            "A_u_err": safe_unc(fit_params["Au"]),
            "B_l": fit_params["Bl"].value,
            "B_l_err": safe_unc(fit_params["Bl"]),
            "B_u": fit_params["Bu"].value,
            "B_u_err": safe_unc(fit_params["Bu"]),
            "centroid": centroid_param.value,
            "centroid_err": safe_unc(centroid_param),
            # How the spectrum was modelled, so results from different line shapes can be told apart.
            "intensities": self.intensity_mode[fit].get(),
            "peak": self.peak_shape[fit].get(),
            "sidepeaks": self._sidepeak_count(fit),
            "redchi": (self.fits[fit].get("fit_stats") or {}).get("redchi", ""),
            "aic": (self.fits[fit].get("fit_stats") or {}).get("aic", ""),
            "statistics": (self.fits[fit].get("fit_stats") or {}).get("likelihood", ""),
        }
        columns = [
            "scan", "I", "A_l", "A_l_err", "A_u", "A_u_err",
            "B_l", "B_l_err", "B_u", "B_u_err", "centroid", "centroid_err",
            "intensities", "peak", "sidepeaks", "redchi", "aic", "statistics"
        ]
        new_row = [param_dict[c] for c in columns]
        file_exists = os.path.exists(save_path)
        if file_exists:
            df = pd.read_csv(save_path, dtype=str)
            existing = df[df['scan'] == str(scan_number)]
            if not existing.empty:
                if not messagebox.askyesno("Overwrite?", f"Scan {scan_number} already saved. Overwrite?"):
                    messagebox.showinfo("Aborted", "Save cancelled. Existing scan not overwritten.")
                    return
            df = df[df['scan'] != str(scan_number)]
            df = pd.concat([df, pd.DataFrame([dict(zip(columns, new_row))])], ignore_index=True)
            df.to_csv(save_path, index=False)
            messagebox.showinfo("Success", f"Fit parameters (with uncertainties) saved in:\n{save_path}")
        else:
            with open(save_path, 'a', newline='') as csvfile:
                writer = csv.writer(csvfile)
                writer.writerow(columns)
                writer.writerow(new_row)
            messagebox.showinfo("Success", f"Fit parameters (with uncertainties) saved to:\n{save_path}")

    def _load_fitted_values(self, fit_num, hfs, background):
        """Put the fitted values back into the sliders, so the next fit starts from them."""
        p = hfs.params
        for name, var in (("Al", self.A_l_vars), ("Au", self.A_u_vars), ("Bl", self.B_l_vars),
                          ("Bu", self.B_u_vars), ("centroid", self.df_vars), ("scale", self.scale_vars),
                          ("FWHMG", self.FWHMg_vars), ("FWHML", self.FWHMl_vars)):
            if name in p:
                var[fit_num].set(round(float(p[name].value), 4))
        self.background_vars[fit_num].set(float(f"{background:.6g}"))
        if self.fits[fit_num]["estimate_visible"]:
            self._update_estimate(fit_num)

    def _expand_plot(self):
        """Opens a new top-level window with a larger version of the current plot."""
        if self.data is None:
            messagebox.showerror("No scan loaded", "Import a scan first.")
            return
        top = tk.Toplevel(self)
        top.title("Expanded Plot")
        fig = Figure(figsize=(8,4.25))
        any_fit = any(self.fits[fit_num]["fit_curve"] is not None for fit_num in (1,2))
        axs = fig.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [3, 1]}) if any_fit else [fig.subplots()]
        ax_main = axs[0]
        x, y, yerr = self._spectrum()
        ax_main.errorbar(x, y, yerr=yerr, fmt='o', color='red', markersize=2, ecolor='k', capsize=2, label='Data')
        colors = {1: 'green', 2: 'purple'}
        for fit_num in (1,2):
            if self.fits[fit_num]["fit_curve"] is not None:
                ax_main.plot(self.fits[fit_num]["fit_x"], self.fits[fit_num]["fit_curve"], color=colors[fit_num], label=f'Fit {fit_num}')
        ax_main.legend()
        ax_main.grid(True)
        if len(axs) > 1 and getattr(self, "model_at_data", None) is not None and len(self.model_at_data) == len(x):
            residuals = y - self.model_at_data
            axs[1].set_ylabel("Data - model")
            axs[1].errorbar(x, residuals, yerr=yerr, fmt='o', markersize=1, color='red', ecolor='black', capsize=2)
            axs[1].axhline(0, color='grey', lw=1, linestyle='--')
            axs[1].grid(True)
        fig.tight_layout()
        canvas = FigureCanvasTkAgg(fig, master=top)
        canvas.draw()
        canvas.get_tk_widget().pack(fill='both', expand=False)
        NavigationToolbar2Tk(canvas, top).update()

    def _on_A_ratio_fix_toggled(self, fit_num):
        if self.Au_Al_fix[fit_num].get():
            Al = self.A_l_vars[fit_num].get()
            Au = self.A_u_vars[fit_num].get()
            self.A_ratio[fit_num] = Au / Al if Al != 0 else None
        else:
            self.A_ratio[fit_num] = None

    def _on_B_ratio_fix_toggled(self, fit_num):
        if self.Bu_Bl_fix[fit_num].get():
            Bl = self.B_l_vars[fit_num].get()
            Bu = self.B_u_vars[fit_num].get()
            self.B_ratio[fit_num] = Bu / Bl if Bl != 0 else None
        else:
            self.B_ratio[fit_num] = None

    def _on_A_var_changed(self, changed, fit_num):
        if self.Au_Al_fix[fit_num].get() and self.A_ratio[fit_num] is not None and not self._updating_A:
            try:
                self._updating_A = True
                if changed == "A_l": self.A_u_vars[fit_num].set(self.A_l_vars[fit_num].get() * self.A_ratio[fit_num])
                elif changed == "A_u" and self.A_ratio[fit_num] != 0: self.A_l_vars[fit_num].set(self.A_u_vars[fit_num].get() / self.A_ratio[fit_num])
            finally: self._updating_A = False
        self._slider_update_estimate(fit_num)

    def _on_B_var_changed(self, changed, fit_num):
        if self.Bu_Bl_fix[fit_num].get() and self.B_ratio[fit_num] is not None and not self._updating_B:
            try:
                self._updating_B = True
                if changed == "B_l": self.B_u_vars[fit_num].set(self.B_l_vars[fit_num].get() * self.B_ratio[fit_num])
                elif changed == "B_u" and self.B_ratio[fit_num] != 0: self.B_l_vars[fit_num].set(self.B_u_vars[fit_num].get() / self.B_ratio[fit_num])
            finally: self._updating_B = False
        self._slider_update_estimate(fit_num)
        
    def _clear_selected_fit(self):
        self.fits[self.selected_fit]["fit_curve"] = None
        self.fits[self.selected_fit]["last_fit_hfs"] = None
        self.fits[self.selected_fit]["fit_stats"] = None
        self.fits[self.selected_fit]["diagnostics"] = None
        self.model_at_data = None
        self._update_fit_results_box()
        self._plot_data()

    def _update_fit_results_box(self):
        fit = self.selected_fit
        hfs = self.fits[fit]["last_fit_hfs"]
        self.fit_results_box.config(state='normal')
        self.fit_results_box.delete(1.0, tk.END)
        if hfs:
            self.fit_results_box.insert(tk.END, "---- Fit Results (fit {}) ----\n".format(fit))
            stats = self.fits[fit].get("fit_stats")
            if stats:
                poisson = stats.get("likelihood") == "poisson"
                name = "deviance/ndf" if poisson else "chi2/ndf"
                self.fit_results_box.insert(
                    tk.END, f"{name} {stats['redchi']:.2f}   AIC {stats['aic']:.1f}   BIC {stats['bic']:.1f}\n")
                if poisson:
                    scale = stats.get("error_scale", 1.0)
                    note = (f"Poisson fit; errors scaled by {scale:.2f} for the extra scatter"
                            if scale > 1.0 else "Poisson fit; counting-statistics errors")
                    self.fit_results_box.insert(tk.END, note + "\n")
            for k, p in hfs.params.items():
                if k.startswith("Amp") and not p.vary:
                    continue  # amplitudes fixed by Racah or saturation add nothing to read
                unc = getattr(p, "unc", None)
                free = p.vary or bool(p.expr)
                unc_text = f" +/- {unc:.3g}" if free and isinstance(unc, (int, float)) and np.isfinite(unc) else ""
                self.fit_results_box.insert(tk.END, f"{k:12s}: {p.value:.5g}{unc_text}\n")
            for note in self.fits[fit].get("diagnostics") or []:
                self.fit_results_box.insert(tk.END, f"! {note}\n")
        else:
            self.fit_results_box.insert(tk.END, "No fit result for selected fit yet.")
        self.fit_results_box.config(state='disabled')
            
    def _spectrum(self):
        """x (MHz), counts per bunch and its uncertainty, from the imported scan."""
        x = self.data['x'].to_numpy(dtype=float)
        y = (self.data['y'] / self.data['bunches']).to_numpy(dtype=float)
        yerr = (self.data['yerr'] / self.data['bunches']).to_numpy(dtype=float)
        return x, y, yerr

    def _sidepeak_count(self, fit_num):
        try:
            return max(0, int(self.sidepeaks[fit_num].get()))
        except (tk.TclError, ValueError):
            return 0

    def _fit_inputs(self, fit_num):
        """Fixes and ratio locks of a fit, as hfs_fitting.apply_constraints takes them."""
        fix = {
            'Al': bool(self.A_l_fix[fit_num].get()),
            'Au': bool(self.A_u_fix[fit_num].get()),
            'Bl': bool(self.B_l_fix[fit_num].get()),
            'Bu': bool(self.B_u_fix[fit_num].get()),
        }
        A_ratio = self.A_ratio[fit_num] if self.Au_Al_fix[fit_num].get() else None
        B_ratio = self.B_ratio[fit_num] if self.Bu_Bl_fix[fit_num].get() else None
        return fix, A_ratio, B_ratio

    def _compare_lineshapes(self):
        """Fit the selected fit with several intensity models and peak shapes, ranked by AIC."""
        if self.data is None:
            messagebox.showerror("No scan loaded", "Please import a scan CSV first.")
            return
        fit = self.selected_fit
        params = self._collect_fit_params(fit)
        fix, A_ratio, B_ratio = self._fit_inputs(fit)
        x, y, yerr = self._spectrum()
        self._show_auto_text(f"Comparing line shapes for fit {fit} from the current values...\n")

        def job(progress):
            return hfs_fitting.compare_lineshapes(x, y, yerr, params, fit, fix=fix, A_ratio=A_ratio, B_ratio=B_ratio)

        self._run_in_background(job, self._show_comparison, "Comparison failed")

    def _show_comparison(self, payload):
        lines = ["---- Line shapes, best first (lower AIC is better) ----",
                 "model                          chi2/ndf  dAIC  A_l     A_u"]
        for r in payload:
            if r["error"]:
                lines.append(f"{r['label']:30s} failed: {r['error'][:40]}")
                continue
            v = r["values"]
            flag = "" if r["ok"] else "  (no uncertainties)"
            lines.append(f"{r['label']:30s} {r['redchi']:7.2f} {r['delta_aic']:6.1f} "
                         f"{v['Al']:7.1f} {v['Au']:7.1f}{flag}")
        lines.append("dAIC > 10: clearly worse. dAIC < 2: no real difference, so prefer the simpler model.")
        lines.append("Set Intensities, Peak and Side peaks to the model you want, then press 'Fit Peaks'.")
        self._show_auto_text("\n".join(lines) + "\n")

    def _auto_start(self):
        """Find starting values automatically for the selected fit, from I and J only, in the background."""
        if self.data is None:
            messagebox.showerror("No scan loaded", "Please import a scan CSV first.")
            return
        fit = self.selected_fit
        I = self.I_vars[fit].get()
        J_l, J_u = self.Jl_var.get(), self.Ju_var.get()
        if I < 0 or J_l <= 0 or J_u <= 0:
            messagebox.showerror("Spins needed", "Set I and both J values before running Auto start.")
            return
        # Parameters ticked as fixed keep their current values during the search and the fit.
        fixed = {}
        for name, fix_var, value_var in (("Al", self.A_l_fix, self.A_l_vars), ("Au", self.A_u_fix, self.A_u_vars),
                                          ("Bl", self.B_l_fix, self.B_l_vars), ("Bu", self.B_u_fix, self.B_u_vars)):
            if fix_var[fit].get():
                fixed[name] = value_var[fit].get()
        # A locked A_u/A_l ratio (e.g. from a reference isotope) removes mirror solutions.
        A_ratio = self.A_ratio[fit] if self.Au_Al_fix[fit].get() else None
        intensities = "saturation" if self.intensity_mode[fit].get() == "Saturation" else "racah"
        x, y, yerr = self._spectrum()
        # Isomer: if the other fit already has a result, its lines are subtracted first,
        # so the search only sees the peaks it leaves unexplained.
        other = 2 if fit == 1 else 1
        has_other = self.fits[other]["last_fit_hfs"] is not None
        if has_other:
            # the sliders hold the other fit's fitted values (they are written back after a fit)
            first = self._collect_fit_params(other)
            first_fixed = {name: True for name, fix_var in (("Al", self.A_l_fix), ("Au", self.A_u_fix),
                                                             ("Bl", self.B_l_fix), ("Bu", self.B_u_fix))
                           if fix_var[other].get()}
            first_A_ratio = self.A_ratio[other] if self.Au_Al_fix[other].get() else None
        self._auto_other = other if has_other else None
        ratio_text = f", A_u/A_l = {A_ratio:.4f}" if A_ratio else ""
        self._show_auto_text(f"Auto start for fit {fit} (I = {I:g}, J = {J_l:g} -> {J_u:g}{ratio_text})...\n")
        if has_other:
            self._show_auto_text(f"Second state (e.g. an isomer) next to fit {other}: searching with fit {other}'s "
                                 f"lines subtracted, and from shifted copies of fit {other} for overlapping lines. "
                                 "Each start is a joint fit of both states.\n", append=True)

        def job(progress):
            if has_other:
                return auto_start.second_state(x, y, yerr, first, I, J_l, J_u, fixed=fixed, A_ratio=A_ratio,
                                               intensities=intensities, first_fixed=first_fixed,
                                               first_A_ratio=first_A_ratio, progress=progress)
            return auto_start.auto_fit(x, y, yerr, I, J_l, J_u, fixed=fixed, A_ratio=A_ratio,
                                       intensities=intensities, progress=progress)

        self._run_in_background(job, lambda solutions: self._apply_auto_solutions(fit, solutions),
                                "Auto start failed")

    # ---------------------------------------------------------------- several scans, spin

    def _fit_model_inputs(self, fit):
        """Starting values, fixes and ratio locks of a fit, plus the chosen statistics."""
        params = self._collect_fit_params(fit)
        fix, A_ratio, B_ratio = self._fit_inputs(fit)
        likelihood = STATISTICS_CHOICES.get(self.statistics_var.get(), "chi2")
        return params, fix, A_ratio, B_ratio, likelihood

    def _several_scans(self):
        """Fit the selected fit's model to several scans, one by one or together."""
        fit = self.selected_fit
        if self.I_vars[fit].get() < 0 or self.Jl_var.get() <= 0 or self.Ju_var.get() <= 0:
            messagebox.showerror("Spins needed", "Set I and both J values first.")
            return
        paths_ = filedialog.askopenfilenames(title="Select binned scan CSVs", filetypes=[("CSV", "*.csv")])
        if not paths_:
            return
        try:
            scans = [multi_fit.read_scan(p) for p in paths_]
        except ValueError as e:
            messagebox.showerror("CSV Error", str(e))
            return

        dialog = tk.Toplevel(self)
        dialog.title("Fit several scans")
        dialog.transient(self.winfo_toplevel())
        mode = StringVar(value="together" if len(scans) > 1 else "each")
        share_centroid, share_widths = BooleanVar(value=False), BooleanVar(value=True)
        frame = ttk.Frame(dialog, padding=12)
        frame.pack(fill="both", expand=True)
        ttk.Label(frame, text=f"{len(scans)} scan(s), starting from fit {fit}'s values "
                              f"({self.statistics_var.get()} statistics).").pack(anchor="w")
        ttk.Radiobutton(frame, text="Together: one fit with shared A and B, own scale and background",
                        variable=mode, value="together",
                        state="normal" if len(scans) > 1 else "disabled").pack(anchor="w", pady=(8, 0))
        ttk.Checkbutton(frame, text="Share the centroid too", variable=share_centroid).pack(anchor="w", padx=20)
        ttk.Checkbutton(frame, text="Share the line widths", variable=share_widths).pack(anchor="w", padx=20)
        ttk.Radiobutton(frame, text="Each on its own, with a table and weighted means",
                        variable=mode, value="each").pack(anchor="w", pady=(6, 0))

        def run():
            dialog.destroy()
            self._run_several(fit, scans, mode.get(), share_centroid.get(), share_widths.get())

        buttons = ttk.Frame(frame)
        buttons.pack(anchor="e", pady=(10, 0))
        ttk.Button(buttons, text="Cancel", command=dialog.destroy).pack(side="right")
        ttk.Button(buttons, text="Fit", command=run).pack(side="right", padx=6)

    def _run_several(self, fit, scans, mode, share_centroid, share_widths):
        params, fix, A_ratio, B_ratio, likelihood = self._fit_model_inputs(fit)
        self._show_auto_text(f"Fitting {len(scans)} scans ({'together' if mode == 'together' else 'one by one'})...\n")

        def job(progress):
            if mode == "together":
                return multi_fit.fit_together(scans, params, fix=fix, A_ratio=A_ratio, B_ratio=B_ratio,
                                              likelihood=likelihood, share_centroid=share_centroid,
                                              share_widths=share_widths)[1]
            return multi_fit.fit_each(scans, params, fix=fix, A_ratio=A_ratio, B_ratio=B_ratio,
                                      likelihood=likelihood, progress=progress)

        self._run_in_background(job, lambda table: self._several_done(fit, mode, table), "Fitting several scans")

    def _several_done(self, fit, mode, table):
        lines = [f"---- {'Simultaneous fit' if mode == 'together' else 'Scan by scan'} ----",
                 "scan          centroid        A_l            B_l        stat/ndf"]

        def pm(row, name):
            err = row.get(f"{name}_err")
            err = "" if err is None or pd.isna(err) else f"({err:.1f})"
            return f"{row.get(name, float('nan')):8.1f}{err:<7s}"

        for _, row in table.iterrows():
            lines.append(f"{str(row['scan'])[:12]:12s} {pm(row, 'centroid')} {pm(row, 'Al')} {pm(row, 'Bl')} "
                         f"{row.get('redchi', float('nan')):6.2f}")
            note = row.get("note")
            if isinstance(note, str) and note:
                lines.append(f"   ! {note}")
        if mode == "together":
            first = table.iloc[0]
            lines.append(f"Shared: {first['shared']}. Shared values loaded into fit {fit}.")
            for name, var in (("Al", self.A_l_vars), ("Au", self.A_u_vars), ("Bl", self.B_l_vars),
                              ("Bu", self.B_u_vars)):
                var[fit].set(round(float(first[name]), 4))
        else:
            for name in ("Al", "Bl", "centroid"):
                if name in table:
                    mean, err, n = multi_fit.weighted_mean(table[name], table[f"{name}_err"])
                    if n:
                        lines.append(f"Weighted mean {name}: {mean:.2f} +/- {err:.2f} ({n} scans)")
        saved = self._save_table(table, "Several_Scans.csv")
        if saved:
            lines.append(f"Table saved to {saved}")
        self._show_auto_text("\n".join(lines) + "\n")

    def _save_table(self, table, filename):
        """Append a results table to the element/mass results folder, if both are set."""
        element, mass = self.element_var.get().strip(), self.massnumber_var.get().strip()
        if not element or not mass:
            return None
        folder = paths.results_dir(element, mass)
        os.makedirs(folder, exist_ok=True)
        path = os.path.join(folder, filename)
        table = table.assign(saved=pd.Timestamp.now().isoformat(timespec="seconds"))
        if os.path.exists(path):
            table = pd.concat([pd.read_csv(path), table], ignore_index=True)
        table.to_csv(path, index=False)
        return path

    def _find_spin(self):
        """Run Auto start for each candidate spin and rank them by AIC."""
        if self.data is None:
            messagebox.showerror("No scan loaded", "Please import a scan CSV first.")
            return
        J_l, J_u = self.Jl_var.get(), self.Ju_var.get()
        if J_l <= 0 or J_u <= 0:
            messagebox.showerror("Spins needed", "Set both J values first.")
            return
        mass = self.massnumber_var.get().strip()
        default = "0.5-9.5" if not mass.isdigit() or int(mass) % 2 else "0-10"
        text = simpledialog.askstring("Find spin", "Spins to try (range like 0.5-9.5, or a list like 1, 2, 5):",
                                         initialvalue=default, parent=self)
        if not text:
            return
        try:
            spins = parse_spins(text, int(mass) if mass.isdigit() else None)
        except ValueError as e:
            messagebox.showerror("Find spin", str(e))
            return
        fit = self.selected_fit
        _, _, A_ratio, _, likelihood = self._fit_model_inputs(fit)
        intensities = "saturation" if self.intensity_mode[fit].get() == "Saturation" else "racah"
        x, y, yerr = self._spectrum()
        counts = self.data['y'].to_numpy(dtype=float)
        bunches = self.data['bunches'].to_numpy(dtype=float)
        used = bunches > 0
        poisson = likelihood == "poisson"
        self._show_auto_text(f"Trying {len(spins)} spins: {', '.join(f'{s:g}' for s in spins)}\n")

        def job(progress):
            return multi_fit.spin_scan(x[used], y[used], yerr[used], J_l, J_u, spins, A_ratio=A_ratio,
                                       intensities=intensities, counts=counts[used] if poisson else None,
                                       bunches=bunches[used] if poisson else None, progress=progress)

        self._run_in_background(job, lambda results: self._spin_done(fit, results), "Find spin")

    def _spin_done(self, fit, results):
        lines = ["---- Spin ranking (lower AIC is better) ----", "   I    dAIC       A_l       B_l  centroid"]
        for r in results:
            if r.note:
                lines.append(f"{r.I:4g}    {r.note}")
                continue
            v = r.values
            lines.append(f"{r.I:4g} {r.delta_aic:7.1f} {v['Al']:9.1f} {v['Bl']:9.1f} {v['centroid']:9.1f}")
        close = [r for r in results[1:] if r.delta_aic < 2]
        if close:
            lines.append("Spins within 2 of the best cannot be told apart by this scan: "
                         + ", ".join(f"{r.I:g}" for r in close) + ".")
        best = results[0]
        self.I_vars[fit].set(best.I)
        for name, var in (("Al", self.A_l_vars), ("Au", self.A_u_vars), ("Bl", self.B_l_vars),
                          ("Bu", self.B_u_vars), ("centroid", self.df_vars)):
            var[fit].set(round(best.values[name], 3))
        lines.append(f"I = {best.I:g} and its values loaded into fit {fit}. Press 'Fit Peaks' to refine.")
        self._show_auto_text("\n".join(lines) + "\n")
        if self.fits[fit]["estimate_visible"]:
            self._update_estimate(fit)

    # ---------------------------------------------------------------- background jobs

    def _set_busy(self, busy):
        self._busy = busy
        for button in self._busy_buttons:
            button.config(state="disabled" if busy else "normal")
        self.winfo_toplevel().config(cursor="watch" if busy else "")

    def _run_in_background(self, job, on_done, error_title):
        """
        Run job(progress) in a worker thread while the window stays responsive.
        progress(text) messages and the result come back through a queue that the GUI
        thread polls (Tk must only be touched from the GUI thread); on_done(result)
        then runs on the GUI thread. Only one job runs at a time.
        """
        if self._busy:
            return
        jobs = queue.Queue()

        def worker():
            try:
                jobs.put(("done", job(lambda text: jobs.put(("progress", text)))))
            except Exception as e:  # shown to the user below
                jobs.put(("error", e))

        def poll():
            try:
                while True:
                    kind, payload = jobs.get_nowait()
                    if kind == "progress":
                        self._show_auto_text(payload + "\n", append=True)
                        continue
                    self._set_busy(False)
                    if kind == "error":
                        self._show_auto_text(f"{error_title}: {payload}\n", append=True)
                        messagebox.showerror(error_title, f"{error_title}:\n{payload}")
                    else:
                        on_done(payload)
                    return
            except queue.Empty:
                self.after(100, poll)

        self._set_busy(True)
        threading.Thread(target=worker, daemon=True).start()
        self.after(100, poll)

    def _show_auto_text(self, text, append=False):
        self.fit_results_box.config(state='normal')
        if not append:
            self.fit_results_box.delete(1.0, tk.END)
        self.fit_results_box.insert(tk.END, text)
        self.fit_results_box.see(tk.END)
        self.fit_results_box.config(state='disabled')

    def _apply_auto_solutions(self, fit, solutions):
        """Put the best solution into the sliders and list the alternatives."""
        best = solutions[0]
        v = best.values
        self.A_l_vars[fit].set(round(v["Al"], 3))
        self.A_u_vars[fit].set(round(v["Au"], 3))
        self.B_l_vars[fit].set(round(v["Bl"], 3))
        self.B_u_vars[fit].set(round(v["Bu"], 3))
        self.df_vars[fit].set(round(v["centroid"], 3))
        other = getattr(self, "_auto_other", None)
        if other is not None and best.other:
            # the joint fit also refined the first state
            o = best.other
            for name, var in (("Al", self.A_l_vars), ("Au", self.A_u_vars), ("Bl", self.B_l_vars),
                              ("Bu", self.B_u_vars), ("centroid", self.df_vars)):
                var[other].set(round(o[name], 3))
        lines = [f"---- Auto start ({best.intensities} intensities) ----",
                 " #   chi2/ndf     A_l     A_u      B_l     B_u  centroid"]
        for i, s in enumerate(solutions, 1):
            sv = s.values
            lines.append(f"{i:2d} {s.redchi:9.2f} {sv['Al']:7.1f} {sv['Au']:7.1f} {sv['Bl']:8.1f} {sv['Bu']:7.1f} {sv['centroid']:8.1f}")
        if len(solutions) > 1 and solutions[1].chisqr - best.chisqr < 25:
            lines.append("Warning: solution 2 fits almost as well. Check both before trusting the result.")
        if not self.Au_Al_fix[fit].get():
            lines.append("Tip: if A_u/A_l is known (e.g. from a reference isotope), set A_l and A_u, "
                         "tick 'A_u/A_l Fix' and run Auto start again to rule out mirror solutions.")
        if other is not None:
            lines.append("chi2/ndf is for the joint fit of both states.")
            lines.append(f"Solution 1 loaded into fit {fit}. Tick 'Active' for fits {min(fit, other)} and "
                         f"{max(fit, other)} and press 'Fit Peaks' to fit both states together.")
        else:
            lines.append("Solution 1 loaded into the fit. Press 'Fit Peaks' to refine.")
        if other is None and fit == 1:
            lines.append("Isomer in the spectrum? Fit the strongest state first, then run Auto start "
                         "on the other fit: the first state's lines are subtracted.")
        self._show_auto_text("\n".join(lines) + "\n")
        if self.fits[fit]["estimate_visible"]:
            self._update_estimate(fit)
