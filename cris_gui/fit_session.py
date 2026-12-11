"""State and actions of the Fitting page, without any Qt, so they can be tested directly.

A session holds one loaded scan and two fits (for example a ground state and an isomer)
that share J, the background and the fit statistics.
"""
from dataclasses import dataclass, field

import numpy as np

import auto_start
import hfs_fitting
import multi_fit

COUPLINGS = ("A_l", "A_u", "B_l", "B_u")
# names used by the sliders -> SATLAS2 parameter names
SATLAS_NAMES = {"A_l": "Al", "A_u": "Au", "B_l": "Bl", "B_u": "Bu", "centroid": "centroid",
                "scale": "scale", "FWHM_G": "FWHMG", "FWHM_L": "FWHML"}
INTENSITIES = {"Racah": "racah", "Saturation": "saturation", "Free": "free"}
PEAKS = {"Voigt": "voigt", "Skewed Voigt": "skewvoigt"}
STATISTICS = {"Chi-square": "chi2", "Poisson": "poisson"}


@dataclass
class FitResult:
    values: dict            # SATLAS2 parameter name -> (value, uncertainty or None, free)
    stats: dict
    diagnostics: list
    curve_x: np.ndarray
    curve_y: np.ndarray     # this fit's lines plus the shared background
    model: object           # the fitted satlas2.HFS


@dataclass
class FitSpec:
    I: float = 0.0
    A_l: float = 0.0
    A_u: float = 0.0
    B_l: float = 0.0
    B_u: float = 0.0
    centroid: float = 0.0
    scale: float = 1.0
    FWHM_G: float = 60.0
    FWHM_L: float = 10.0
    intensities: str = "Racah"
    peak: str = "Voigt"
    sidepeaks: int = 0
    fixed: set = field(default_factory=set)       # names in COUPLINGS kept fixed
    A_ratio: float = None                          # A_u = A_ratio * A_l when set
    B_ratio: float = None
    active: bool = True
    show_estimate: bool = False
    result: FitResult = None


class FitSession:
    def __init__(self):
        self.scan = None                 # multi_fit.Scan
        self.path = None
        self.J_l = 1.5
        self.J_u = 0.5
        self.element = ""
        self.mass = ""
        self.background = 0.0005
        self.statistics = "Chi-square"
        self.fits = {1: FitSpec(active=True), 2: FitSpec(active=False)}
        self.model_at_data = None        # full fitted model at the data points (residuals)

    # ------------------------------------------------------------ data
    def load(self, path):
        self.scan = multi_fit.read_scan(path)
        self.path = path
        self.clear_results()
        x, y, _ = self.spectrum()
        if len(y):
            self.background = float(max(np.percentile(y, 20), 0.0))
        return self.scan

    def set_scan(self, scan, path=None):
        self.scan, self.path = scan, path
        self.clear_results()

    def spectrum(self):
        """x, counts per bunch and uncertainty for bins with bunches."""
        if self.scan is None:
            return np.array([]), np.array([]), np.array([])
        return self.scan.spectrum()

    def clear_results(self, fit=None):
        for n in ([fit] if fit else (1, 2)):
            self.fits[n].result = None
        self.model_at_data = None

    # ------------------------------------------------------------ models
    def params(self, fit):
        f = self.fits[fit]
        mode = INTENSITIES[f.intensities]
        return dict(I=f.I, J_l=self.J_l, J_u=self.J_u, A_l=f.A_l, A_u=f.A_u, B_l=f.B_l, B_u=f.B_u,
                    df=f.centroid, scale=f.scale, FWHMg=f.FWHM_G, FWHMl=f.FWHM_L, intensities=mode,
                    racah=mode == "racah", peak=PEAKS[f.peak], sidepeaks=int(f.sidepeaks),
                    background=self.background)

    def constraints(self, fit):
        f = self.fits[fit]
        fix = {SATLAS_NAMES[name]: name in f.fixed for name in COUPLINGS}
        return fix, f.A_ratio, f.B_ratio

    def check_spins(self, fit):
        if self.fits[fit].I < 0 or self.J_l <= 0 or self.J_u <= 0:
            raise ValueError("Set I and both J values first.")

    def build_model(self, fit):
        self.check_spins(fit)
        model = hfs_fitting.build_hfs(self.params(fit), fit)
        fix, A_ratio, B_ratio = self.constraints(fit)
        hfs_fitting.apply_constraints(model, fit, fix=fix, A_ratio=A_ratio, B_ratio=B_ratio)
        return model

    def estimate(self, fit, n=600):
        """Curve of the current slider values (this fit plus the background)."""
        x, _, _ = self.spectrum()
        if not len(x):
            return None, None
        model = hfs_fitting.build_hfs(self.params(fit), fit)
        grid = np.linspace(x.min(), x.max(), n)
        return grid, hfs_fitting.evaluate(x, [model], self.background, grid)

    # ------------------------------------------------------------ Fit Peaks
    def prepare_fit(self):
        """Models for the active fits. Returns (fits, job) where job() runs the fit (in any thread)."""
        if self.scan is None:
            raise ValueError("Open a scan first.")
        fits = [n for n in (1, 2) if self.fits[n].active]
        if not fits:
            raise ValueError("Make at least one fit active.")
        x, y, yerr = self.spectrum()
        models = {}
        for n in fits:
            models[n] = self.build_model(n)
            hfs_fitting.set_bounds(models[n], x)
        likelihood = STATISTICS[self.statistics]
        counts = self.scan.counts[self.scan.used]
        bunches = self.scan.bunches[self.scan.used]
        background = self.background

        def job(progress=None):
            fitter, source, report = hfs_fitting.fit_spectrum(
                x, y, yerr, list(models.values()), background, likelihood=likelihood,
                counts=counts, bunches=bunches)
            return fitter, source, report

        return fits, models, job

    def apply_fit(self, fits, models, outcome):
        """Store a finished fit and copy the fitted values back into the fit specs."""
        fitter, source, report = outcome
        x, _, _ = self.spectrum()
        grid = np.linspace(x.min(), x.max(), 600)
        background = hfs_fitting.fitted_background(source)
        self.background = float(background)
        self.model_at_data = source.evaluate(x)
        stats = hfs_fitting.fit_statistics(fitter)
        diagnostics = hfs_fitting.fit_diagnostics(fitter, report)
        for n in fits:
            model = models[n]
            values = {}
            for name, p in model.params.items():
                if name.startswith("Amp") and not p.vary:
                    continue
                unc = getattr(p, "unc", None)
                values[name] = (float(p.value), None if unc is None or not np.isfinite(unc) else float(unc),
                                bool(p.vary or p.expr))
            self.fits[n].result = FitResult(values, stats, diagnostics, grid, model.f(grid) + background, model)
            self.load_values(n, {k: model.params[v].value for k, v in SATLAS_NAMES.items() if v in model.params})
        return diagnostics

    def load_values(self, fit, values):
        f = self.fits[fit]
        for name, value in values.items():
            if value is not None:
                setattr(f, name, float(value))

    # ------------------------------------------------------------ Auto start
    def prepare_auto_start(self, fit):
        """Returns job(progress) -> solutions for Auto start of one fit; uses the other fit's
        result as a first state when it has one (an isomer search)."""
        if self.scan is None:
            raise ValueError("Open a scan first.")
        self.check_spins(fit)
        f = self.fits[fit]
        x, y, yerr = self.spectrum()
        fixed = {SATLAS_NAMES[n]: getattr(f, n) for n in COUPLINGS if n in f.fixed}
        intensities = "saturation" if f.intensities == "Saturation" else "racah"
        other = 2 if fit == 1 else 1
        first = None
        if self.fits[other].result is not None:
            o = self.fits[other]
            first = self.params(other)
            first_fixed = {SATLAS_NAMES[n]: True for n in COUPLINGS if n in o.fixed}
            first_ratio = o.A_ratio
        I, J_l, J_u, A_ratio = f.I, self.J_l, self.J_u, f.A_ratio

        def job(progress=None):
            if first is not None:
                return auto_start.second_state(x, y, yerr, first, I, J_l, J_u, fixed=fixed, A_ratio=A_ratio,
                                               intensities=intensities, first_fixed=first_fixed,
                                               first_A_ratio=first_ratio, progress=progress)
            return auto_start.auto_fit(x, y, yerr, I, J_l, J_u, fixed=fixed, A_ratio=A_ratio,
                                       intensities=intensities, progress=progress)

        return (other if first is not None else None), job

    def apply_solution(self, fit, solution, other=None):
        v = solution.values
        self.load_values(fit, {"A_l": v["Al"], "A_u": v["Au"], "B_l": v["Bl"], "B_u": v["Bu"],
                               "centroid": v["centroid"]})
        if solution.scale:
            self.load_values(fit, {"scale": solution.scale})
        if solution.background:
            self.background = float(solution.background)
        if other is not None and solution.other:
            o = solution.other
            self.load_values(other, {"A_l": o["Al"], "A_u": o["Au"], "B_l": o["Bl"], "B_u": o["Bu"],
                                     "centroid": o["centroid"]})

    # ------------------------------------------------------------ saving
    def result_row(self, fit, scan_number):
        f = self.fits[fit]
        r = f.result
        if r is None:
            raise ValueError(f"Fit {fit} has no result yet.")

        def val(name):
            return r.values.get(name, (float("nan"), None, False))

        row = {"scan": str(scan_number), "I": f.I}
        for label, name in (("A_l", "Al"), ("A_u", "Au"), ("B_l", "Bl"), ("B_u", "Bu"), ("centroid", "centroid")):
            value, err, _ = val(name)
            row[label], row[f"{label}_err"] = value, "" if err is None else err
        row.update(intensities=f.intensities, peak=f.peak, sidepeaks=f.sidepeaks,
                   redchi=r.stats.get("redchi", ""), aic=r.stats.get("aic", ""),
                   statistics=r.stats.get("likelihood", ""))
        return row
