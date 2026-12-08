# -*- coding: utf-8 -*-
"""
Created on Mon Jul 7 12:20:31 2025

main_v3.py

Version 3

launcher of the interactive GUI for CRIS scan binning and hyperfine analysis.
Requires binning_v3.py, fitting_v3.py, centroid_plot_v3.py, extract_moments_v3.py and Dopplershift_analysis.py, interpolate_ISCOOL.py
V3 with scan combining, isomeric fitting, ML estimation, moments plots and various QoL updates.

Author: Shay Rowlinson
"""

import tkinter as tk
from tkinter import ttk
from binning_v3 import Binning
from fitting_v3 import Fitting
from centroid_plot_v3 import CentroidPlot
from extract_moments_v3 import Moments

class MainGUI(tk.Tk):
    """
    Main GUI launcher for CRIS Analysis with tab interface.
    Tabs:
    Binning, Fitting, Centroid plot and Nuclear moment extraction.
    """
    def __init__(self):
        """
        Initialise main window
        """
        super().__init__()
        self.title("Graphical interface for CRIS scan binning and hyperfine analysis")
        self.geometry("1920x1080")

        # Canvas and scrollbars
        self.canvas = tk.Canvas(self, borderwidth=0)
        self.vscroll = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.hscroll = ttk.Scrollbar(self, orient="horizontal", command=self.canvas.xview)
        self.canvas.configure(yscrollcommand=self.vscroll.set, xscrollcommand=self.hscroll.set)
        self.vscroll.pack(side="right", fill="y")
        self.hscroll.pack(side="bottom", fill="x")
        self.canvas.pack(side="left", fill="both", expand=True)

        # Add frame inside canvas
        self.frame = ttk.Frame(self.canvas)
        self.frame.bind("<Configure>", lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self.canvas.create_window((0,0), window=self.frame, anchor="nw")

        # inside frame
        self.notebook = ttk.Notebook(self.frame)
        self.notebook.pack(fill='both', expand=True)
        self.binning_tab = Binning(self.notebook)
        self.fitting_tab = Fitting(self.notebook)
        self.centroid_tab = CentroidPlot(self.notebook)
        self.moments_tab = Moments(self.notebook)
        self.notebook.add(self.binning_tab, text="Binning")
        self.notebook.add(self.fitting_tab, text="Fitting")
        self.notebook.add(self.centroid_tab, text="Centroid Plot")
        self.notebook.add(self.moments_tab, text="Extract Moments")
        self._wheel_rest = 0.0
        self.canvas.bind_all("<MouseWheel>", self._on_mousewheel)
        # Linux (X11) sends buttons 4 and 5 instead of <MouseWheel>
        self.canvas.bind_all("<Button-4>", lambda e: self.canvas.yview_scroll(-1, "units"))
        self.canvas.bind_all("<Button-5>", lambda e: self.canvas.yview_scroll(1, "units"))

    def _on_mousewheel(self, event):
        """
        Scroll vertically with mousewheel
        """
        steps = wheel_steps(event.delta, self.tk.call("tk", "windowingsystem"))
        # Touchpads send many small deltas: keep the fraction until it adds up to a step.
        self._wheel_rest += steps
        whole = int(self._wheel_rest)
        if whole:
            self._wheel_rest -= whole
            self.canvas.yview_scroll(-whole, "units")


def wheel_steps(delta, windowing_system):
    """
    Scroll steps for one <MouseWheel> event (positive = up).
    Windows sends multiples of 120 per notch. macOS (aqua) with Tk 8.6 sends small
    numbers (1, 2, 3...) per notch, so dividing by 120 there gave 0 and no scrolling.
    """
    if windowing_system == "aqua" and abs(delta) < 120:
        return float(delta)
    return delta / 120.0


if __name__ == "__main__":
    MainGUI().mainloop()