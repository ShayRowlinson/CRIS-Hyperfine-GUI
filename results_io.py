"""Reading and writing the results files, with no interface code.

Files (see paths.py for where they live):
    <Element>_Results/<Mass>/Saved_Parameters.csv   one fitted scan per row
    <Element>_Results/<Mass>/Saved_moments.csv      moments worked out per scan
    References/<Element>_<Mass>.csv                 reference isotope (I, mu, Q, A, B)
    Elements/<Element>.csv                          isotope table (Mass, I, A, B, centroid, ...)
"""
import os
from dataclasses import dataclass

import numpy as np
import pandas as pd
from uncertainties import ufloat

import paths

SAVED_PARAMETERS = "Saved_Parameters.csv"
SAVED_MOMENTS = "Saved_moments.csv"
PARAMETER_COLUMNS = ["scan", "I", "A_l", "A_l_err", "A_u", "A_u_err", "B_l", "B_l_err", "B_u", "B_u_err",
                     "centroid", "centroid_err", "intensities", "peak", "sidepeaks", "redchi", "aic", "statistics"]
MOMENT_COLUMNS = ["scan", "I", "mu_l", "mu_l_err", "mu_u", "mu_u_err", "Q_l", "Q_l_err", "Q_u", "Q_u_err"]


def parse_spin(value):
    """A spin from 4.5, '9/2' or '4.5'; None if empty or not a number."""
    if value is None:
        return None
    if isinstance(value, (int, float, np.floating)):
        return None if np.isnan(value) else float(value)
    text = str(value).strip()
    try:
        if "/" in text:
            num, den = text.split("/")
            return float(num) / float(den)
        return float(text)
    except ValueError:
        return None


def uvalue(value, error=0.0):
    """ufloat (or a plain float when exact) from CSV cells. Empty counts as 0 (eg. B = 0 for J = 1/2), and so does an empty,
    negative or NaN error. Text that is not a number raises ValueError."""
    def number(x, what):
        if x is None or (isinstance(x, str) and x.strip().lower() in ("", "nan")):
            return 0.0
        try:
            return float(x)
        except (TypeError, ValueError):
            raise ValueError(f"{what} '{x}' is not a number") from None
    v = number(value, "Value")
    e = number(error, "Uncertainty")
    v, e = (0.0 if v != v else v), (0.0 if (e != e or e < 0) else e)
    # an exact value stays a plain number (a ufloat with no uncertainty only raises warnings)
    return ufloat(v, e) if e > 0 else v


def nominal(x):
    return float(getattr(x, "n", x))


def std_dev(x):
    return float(getattr(x, "s", 0.0))


# ---------------------------------------------------------------- isotope table

def isotope_row(element, mass):
    """The Elements/<Element>.csv row for a mass number, as a dict."""
    path = os.path.join(paths.elements_dir(), f"{element.strip().capitalize()}.csv")
    if not os.path.exists(path):
        raise FileNotFoundError(f"No isotope table for {element}: {path}")
    df = pd.read_csv(path)
    match = df[df["Mass"] == int(mass)]
    if match.empty:
        raise ValueError(f"Mass {mass} is not in {os.path.basename(path)}")
    return {k: (None if pd.isna(v) else v) for k, v in match.iloc[0].items()}


# ---------------------------------------------------------------- saved fits

def saved_parameters_path(element, mass):
    return os.path.join(paths.results_dir(element, mass), SAVED_PARAMETERS)


def load_saved_parameters(element, mass):
    path = saved_parameters_path(element, mass)
    if not os.path.exists(path):
        raise FileNotFoundError(f"No saved fits for {element}-{mass} ({path})")
    df = pd.read_csv(path, dtype={"scan": str})
    if "scan" not in df.columns:
        raise ValueError(f"{path} has no 'scan' column")
    return df


def save_fit_row(element, mass, row, overwrite=False):
    """Add one fit to Saved_Parameters.csv. Returns the path.

    A scan that is already saved raises FileExistsError unless overwrite is True.
    """
    folder = paths.results_dir(element, mass)
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, SAVED_PARAMETERS)
    new = pd.DataFrame([{c: row.get(c, "") for c in PARAMETER_COLUMNS}])
    if os.path.exists(path):
        df = pd.read_csv(path, dtype=str)
        if (df["scan"] == str(row["scan"])).any():
            if not overwrite:
                raise FileExistsError(f"Scan {row['scan']} is already saved")
            df = df[df["scan"] != str(row["scan"])]
        new = pd.concat([df, new.astype(str)], ignore_index=True)
    new.to_csv(path, index=False)
    return path


@dataclass
class CentroidSummary:
    scans: np.ndarray
    centroids: np.ndarray
    errors: np.ndarray          # NaN where there is none
    mean: float
    spread: float               # weighted standard deviation of the scans
    mean_error: float           # uncertainty of the weighted mean (scaled up for scatter)
    weighted: bool


def centroid_summary(element, mass):
    df = load_saved_parameters(element, mass)
    if "centroid" not in df.columns:
        raise ValueError("The saved fits have no centroid column")
    df = df.dropna(subset=["scan", "centroid"]).copy()
    df["scan_int"] = pd.to_numeric(df["scan"], errors="coerce")
    df = df.dropna(subset=["scan_int"]).sort_values("scan_int")
    if df.empty:
        raise ValueError("No saved fits with a scan number and centroid")
    y = df["centroid"].astype(float).to_numpy()
    err = (pd.to_numeric(df["centroid_err"], errors="coerce").to_numpy() if "centroid_err" in df.columns
           else np.full_like(y, np.nan))
    ok = np.isfinite(y) & np.isfinite(err) & (err > 0)
    if ok.any():
        w = 1 / err[ok] ** 2
        mean = float(np.average(y[ok], weights=w))
        spread = float(np.sqrt(np.average((y[ok] - mean) ** 2, weights=w)))
        mean_error = float(np.sqrt(1 / w.sum()))
        if ok.sum() > 1:
            red = float(np.sum(w * (y[ok] - mean) ** 2) / (ok.sum() - 1))
            mean_error *= max(1.0, np.sqrt(red))
        weighted = True
    else:
        mean = float(np.mean(y))
        spread = float(np.std(y, ddof=1)) if len(y) > 1 else 0.0
        mean_error = spread / np.sqrt(len(y)) if len(y) > 1 else float("nan")
        weighted = False
    return CentroidSummary(df["scan_int"].to_numpy(int), y, err, mean, spread, mean_error, weighted)


# ---------------------------------------------------------------- moments

def load_reference(element, mass):
    """Reference isotope: dict with I_ref, mu_ref, Q_ref and A/B_l/u_ref (ufloats)."""
    path = os.path.join(paths.references_dir(), f"{element.strip()}_{str(mass).strip()}.csv")
    if not os.path.exists(path):
        raise FileNotFoundError(f"No reference file {path}")
    df = pd.read_csv(path, encoding="utf-8-sig")
    missing = [c for c in ("I", "mu", "Q", "A_l", "A_u", "B_l", "B_u") if c not in df.columns]
    if missing:
        raise ValueError(f"{os.path.basename(path)} is missing {', '.join(missing)}")
    row = df.iloc[0]
    ref = {"I_ref": parse_spin(row["I"]),
           "mu_ref": uvalue(row["mu"], row.get("mu_err", 0)),
           "Q_ref": uvalue(row["Q"], row.get("Q_err", 0))}
    for name in ("A_l", "A_u", "B_l", "B_u"):
        ref[f"{name}_ref"] = uvalue(row[name], row.get(f"{name}_err", 0))
    return ref


def scan_constants(element, mass, scan):
    """Fitted A and B (ufloats) and the spin of one saved scan. The spin falls back to the isotope table."""
    df = load_saved_parameters(element, mass)
    match = df[df["scan"].astype(str) == str(scan)]
    if match.empty:
        raise ValueError(f"Scan {scan} is not in the saved fits for {element}-{mass}")
    row = match.iloc[0]
    constants = {name: uvalue(row.get(name, 0), row.get(f"{name}_err", 0)) for name in ("A_l", "A_u", "B_l", "B_u")}
    spin = parse_spin(row.get("I"))
    if spin is None:
        try:
            spin = parse_spin(isotope_row(element, mass).get("I"))
        except (OSError, ValueError):
            spin = None
    return constants, spin


def save_moments(element, mass, scan, I, moments):
    """Write (or replace) one scan's moments in Saved_moments.csv. Returns the path."""
    folder = paths.results_dir(element, mass)
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, SAVED_MOMENTS)
    row = {"scan": str(scan), "I": "" if I is None else f"{I:g}"}
    for key in ("mu_l", "mu_u", "Q_l", "Q_u"):
        m = moments.get(key)
        row[key] = "" if m is None else f"{nominal(m):.12g}"
        row[f"{key}_err"] = "" if m is None else f"{std_dev(m):.12g}"
    new = pd.DataFrame([row], columns=MOMENT_COLUMNS)
    if os.path.exists(path):
        df = pd.read_csv(path, dtype=str)
        new = pd.concat([df[df["scan"] != str(scan)], new], ignore_index=True)
    new.to_csv(path, index=False)
    return path


def _weighted_mean(values, errors):
    v = pd.to_numeric(values, errors="coerce").to_numpy(float)
    e = pd.to_numeric(errors, errors="coerce").to_numpy(float)
    ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
    if not ok.any():
        return np.nan, np.nan
    w = 1 / e[ok] ** 2
    return float(np.sum(w * v[ok]) / w.sum()), float(np.sqrt(1 / w.sum()))


def moments_by_isotope(element):
    """Weighted mean of each moment over the saved scans of every mass of an element.

    Returns (table, skipped): a DataFrame with one row per mass, and a list of files that
    could not be read.
    """
    folder = paths.results_dir(element)
    if not os.path.isdir(folder):
        raise FileNotFoundError(f"No results folder for {element}")
    rows, skipped = [], []
    for sub in sorted((s for s in os.listdir(folder) if s.isdigit()), key=int):
        path = os.path.join(folder, sub, SAVED_MOMENTS)
        if not os.path.exists(path):
            continue
        try:
            df = pd.read_csv(path)
            row = {"mass": int(sub), "scans": len(df)}
            for key in ("mu_l", "mu_u", "Q_l", "Q_u"):
                row[key], row[f"{key}_err"] = _weighted_mean(df[key], df[f"{key}_err"])
            rows.append(row)
        except (OSError, ValueError, KeyError) as e:
            skipped.append(f"{path}: {e}")
    return pd.DataFrame(rows), skipped
