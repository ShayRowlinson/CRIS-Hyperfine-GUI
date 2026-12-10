# -*- coding: utf-8 -*-
"""
binning_pipeline.py

GUI-independent binning pipeline: raw CRIS scan folder(s) -> binned spectrum.

The Binning tab and the tests both call these functions. Nothing here imports tkinter.
Experiment constants (transition, harmonic, calibrations, noise cut) live in a
small TOML config file instead of being hard-coded; see `configs/`.
"""

import datetime
import json
import os
import sys
from dataclasses import asdict, dataclass, field, fields

import numpy as np
import pandas as pd

from Dopplershift_analysis import CM_TO_MHZ, Dopplershift_data

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib

PIPELINE_VERSION = "3.1-dev"
# Bunch numbers of scan k are shifted by k * BUNCH_OFFSET when scans are combined,
# so bunches from different scans can never be counted as one.
BUNCH_OFFSET = 10**12
NOISE_MODES = ("veto", "bunch", "legacy")

# Reference lasers on the wavemeter (vacuum wavenumbers, cm^-1).
# 87Rb D2 5s 2S1/2 F=2 -> 5p 2P3/2 F'=3 is 384.228115203 THz (Steck, Rubidium 87 D Line Data).
RB87_D2_F2_F3 = 12816.47036


@dataclass
class ExperimentConfig:
    """Constants that belong to an experiment (element, transition, setup), not to one scan."""
    name: str = "Sb 217.6 nm"
    transition_wavenumber: float = 45945.340   # cm^-1, in the atom frame
    harmonic: int = 4                          # frequency multiplier from wavemeter to laser
    wavenumber_channel: str = "wavenumber_1"
    iscool_multiplier: float = 10001.645       # ISCOOL voltage divider factor
    cec_calibration: float = 1.005030          # CEC voltmeter calibration factor
    noise_threshold: float = 0.15              # us, signal/noise coincidence window
    noise_mode: str = "veto"                   # 'veto', 'bunch' or 'legacy'
    bin_size_MHz: float = 30.0
    tof_auto: bool = True
    tof_lower: float = 0.0                     # us, used when tof_auto is False
    tof_upper: float = 30.0
    # Wavemeter reference correction. The reference laser (eg. a diode locked to a
    # rubidium line) is read on reference_channel. Its mean offset from
    # reference_wavenumber over the scan is subtracted from the spectroscopy channel
    # before the harmonic is applied. (One value per scan: correcting reading by
    # reading only adds the wavemeter's reading noise, and made the fits worse.)
    wavemeter_correction: bool = False
    reference_channel: str = "wavenumber_2"
    reference_wavenumber: float = RB87_D2_F2_F3          # cm^-1
    reference_max_offset_MHz: float = 300.0   # larger offsets mean the wrong reference value or channel
    reference_max_spread_MHz: float = 20.0    # larger spread within a scan means the lock was lost

    def validate(self):
        if self.noise_mode not in NOISE_MODES:
            raise ValueError(f"noise_mode must be one of {NOISE_MODES}, not '{self.noise_mode}'")
        if self.harmonic < 1:
            raise ValueError("harmonic must be 1 or more")
        if self.bin_size_MHz <= 0:
            raise ValueError("bin size must be positive")
        if not self.tof_auto and self.tof_upper <= self.tof_lower:
            raise ValueError("TOF gate upper edge must be above the lower edge")
        if self.wavemeter_correction and self.reference_channel == self.wavenumber_channel:
            raise ValueError("The reference channel must differ from the spectroscopy channel")
        return self


def load_config(path):
    """Read an ExperimentConfig from a TOML file. Unknown keys are an error, missing keys use defaults."""
    with open(path, "rb") as fh:
        raw = tomllib.load(fh)
    known = {f.name for f in fields(ExperimentConfig)}
    unknown = set(raw) - known
    if unknown:
        raise ValueError(f"Unknown keys in {os.path.basename(path)}: {', '.join(sorted(unknown))}")
    return ExperimentConfig(**raw).validate()


def save_config(config, path):
    """Write an ExperimentConfig as a flat TOML file."""
    lines = ["# CRIS-Hyperfine-GUI experiment configuration"]
    for key, value in asdict(config).items():
        if isinstance(value, bool):
            text = "true" if value else "false"
        elif isinstance(value, str):
            text = json.dumps(value)
        else:
            text = repr(value)
        lines.append(f"{key} = {text}")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


@dataclass
class ScanJob:
    """One scan folder to bin, with the isotope it belongs to."""
    scan_folder: str
    element: str
    mass_number: int
    exact_mass: float
    config: ExperimentConfig = field(default_factory=ExperimentConfig)


def exact_mass_from_elements(element, mass_number, elements_folder):
    """Look up the exact mass in Elements/<Element>.csv."""
    csv_path = os.path.join(elements_folder, f"{element.capitalize()}.csv")
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"No data file found for {element} at {csv_path}")
    df = pd.read_csv(csv_path)
    match = df[df["Mass"] == int(mass_number)]
    if match.empty:
        raise ValueError(f"No isotope with mass {mass_number} found for {element}")
    return float(match["ExactMass"].values[0])


def _make_D(job, scan_index=1):
    cfg = job.config
    folder = job.scan_folder if job.scan_folder.endswith(os.sep) else job.scan_folder + os.sep
    D = Dopplershift_data(
        mass=int(job.mass_number), scan=scan_index, voltage_scanning=False,
        wn_channel=cfg.wavenumber_channel, exact_mass=job.exact_mass,
        data_folder=folder, save_data_path=folder, save_fig_path=folder,
    )
    D._exact_mass = job.exact_mass
    D._PATH = folder
    D._transition_wavenumber = cfg.transition_wavenumber
    D.bin_size_voltage = 4.0
    D.bin_size_MHz = cfg.bin_size_MHz
    return D


def process_scan(job, scan_index=1):
    """Read, clean, gate and calibrate one scan. Returns (data, D, info)."""
    cfg = job.config.validate()
    D = _make_D(job, scan_index)
    data = D.extract_raw_data(devices_to_read=D._devices, path=D._PATH)
    data, correction = apply_reference_correction(data, cfg)
    n_raw_signal = int((data["channel"] == D._signal_ch).sum())
    data = D.AdvCutNoise(data, threshold=cfg.noise_threshold, mode=cfg.noise_mode)
    data = D.gate_tof(data, manual=False if cfg.tof_auto else [cfg.tof_lower, cfg.tof_upper])
    data = D.filter_scatter(data, filename="iscool2", method="avg", ISCOOL_voltage_multiplier=cfg.iscool_multiplier)
    data = D.calibrate_CRIS_voltagemeter(data, calibration_factor=cfg.cec_calibration)
    data = D.gate_wavenumber(data, wavenumber=cfg.wavenumber_channel)
    info = {
        "scan_folder": os.path.abspath(job.scan_folder),
        "element": job.element,
        "mass_number": int(job.mass_number),
        "exact_mass": job.exact_mass,
        "tof_gate_us": [round(D.tof_gate[0], 6), round(D.tof_gate[1], 6)],
        "raw_signal_counts": n_raw_signal,
        "signal_counts_after_cuts": int((data["delta_t"] > 0).sum()),
        "bunches_after_cuts": int(data["bunch_no"].nunique()),
    }
    if correction is not None:
        info["wavemeter_correction"] = correction
    return data, D, info


def apply_reference_correction(data, cfg):
    """Correct the spectroscopy channel for wavemeter drift using the reference laser.

    correction = mean over the scan of (reference reading - known reference
    wavenumber), subtracted from cfg.wavenumber_channel. Returns (data, summary), with
    summary None when the correction is switched off. Raises ValueError when the
    reference is missing, far from its known value, or jumps within the scan.
    """
    if not cfg.wavemeter_correction:
        return data, None
    ref, spec = cfg.reference_channel, cfg.wavenumber_channel
    for ch in (ref, spec):
        if ch not in data.columns:
            raise ValueError(f"Wavemeter channel '{ch}' is not in this scan")
    reading = data[ref].to_numpy(dtype=float)
    good = np.isfinite(reading) & (reading > 0)
    if not good.any():
        raise ValueError(f"The reference channel '{ref}' has no readings in this scan")
    offset = reading[good] - cfg.reference_wavenumber
    mean_MHz = float(np.mean(offset)) * CM_TO_MHZ
    spread_MHz = float(np.ptp(offset)) * CM_TO_MHZ
    if abs(mean_MHz) > cfg.reference_max_offset_MHz:
        raise ValueError(
            f"The reference channel '{ref}' reads {np.mean(reading[good]):.5f} cm-1, "
            f"{mean_MHz:.0f} MHz from the reference wavenumber {cfg.reference_wavenumber:.5f} cm-1. "
            "Check the reference wavenumber and channel in the experiment settings.")
    if spread_MHz > cfg.reference_max_spread_MHz:
        raise ValueError(
            f"The reference laser moved by {spread_MHz:.1f} MHz during this scan "
            f"(limit {cfg.reference_max_spread_MHz:g} MHz), so it probably lost its lock. "
            "Check this scan before binning it with the correction.")
    data = data.copy()
    data[spec] = data[spec].to_numpy(dtype=float) - float(np.mean(offset))
    summary = {
        "reference_channel": ref,
        "reference_wavenumber": cfg.reference_wavenumber,
        "mean_correction_MHz": round(mean_MHz, 3),
        "spread_MHz": round(spread_MHz, 3),
    }
    return data, summary


def check_compatible(jobs):
    """Scans binned together must share the settings that define the frequency axis."""
    keys = ("transition_wavenumber", "harmonic", "wavenumber_channel", "bin_size_MHz")
    first = jobs[0].config
    for job in jobs[1:]:
        for key in keys:
            if getattr(job.config, key) != getattr(first, key):
                raise ValueError(
                    f"Cannot combine scans with different {key}: "
                    f"{getattr(first, key)} ({os.path.basename(jobs[0].scan_folder)}) vs "
                    f"{getattr(job.config, key)} ({os.path.basename(job.scan_folder)})")


def bin_scans(jobs, status=None):
    """Bin one or more scans as one dataset.

    Returns (binned, combined_data, D_template, provenance).
    """
    if not jobs:
        raise ValueError("No scans to bin")
    check_compatible(jobs)
    all_data, infos, D_template = [], [], None
    for idx, job in enumerate(jobs):
        if status:
            status(f"Processing {os.path.basename(os.path.normpath(job.scan_folder))} ({idx + 1}/{len(jobs)})...")
        data, D, info = process_scan(job, scan_index=idx + 1)
        if len(jobs) > 1:
            data["bunch_no"] = data["bunch_no"] + idx * BUNCH_OFFSET
        all_data.append(data)
        infos.append(info)
        if D_template is None:
            D_template = D
    combined = pd.concat(all_data, ignore_index=True) if len(all_data) > 1 else all_data[0]
    if status:
        status("Binning combined data..." if len(jobs) > 1 else "Binning...")
    binned = D_template.bin_wm_data(combined, freq_multiplier=jobs[0].config.harmonic)
    provenance = {
        "program": "CRIS-Hyperfine-GUI",
        "pipeline_version": PIPELINE_VERSION,
        "created": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "config": asdict(jobs[0].config),
        "scans": infos,
        "n_bins": int(len(binned)),
        "total_counts": int(binned["y"].sum()),
        "total_bunches": int(binned["bunches"].sum()),
    }
    return binned, combined, D_template, provenance


def export_binned(binned, provenance, path):
    """Write the binned CSV (';'-separated, as before) and a <name>.settings.json next to it."""
    binned.to_csv(path, sep=";")
    settings_path = os.path.splitext(path)[0] + ".settings.json"
    with open(settings_path, "w", encoding="utf-8") as fh:
        json.dump(provenance, fh, indent=2, default=lambda o: o.item() if isinstance(o, np.generic) else str(o))
    return settings_path


def event_histograms(data, D, freq_bins=75, tof_bins=100, tof_profile_bins=50):
    """Histograms for the Binning tab's overview plot, from the event data after binning.

    Returns a dict with the 2D (frequency, TOF) histogram of signal counts and the TOF
    profile. Done here, in the worker thread, so the GUI only has to draw small arrays
    however many events there are.
    """
    wn = D._wn_channel  # holds the Doppler-shifted wavenumber after binning
    if "delta_t" in data.columns and wn in data.columns:
        valid = (data["delta_t"] > 1) & data[wn].notna()
        rel_freq = (data.loc[valid, wn].to_numpy(float) - D._transition_wavenumber) * CM_TO_MHZ
        tof = data.loc[valid, "delta_t"].to_numpy(float)
    else:
        rel_freq = tof = np.array([])
    if len(tof) == 0:
        return {"h2d": np.zeros((0, 0)), "freq_edges": np.array([]), "tof_edges": np.array([]),
                "tof_counts": np.array([]), "tof_profile_edges": np.array([])}
    h2d, freq_edges, tof_edges = np.histogram2d(rel_freq, tof, bins=[freq_bins, tof_bins])
    tof_counts, profile_edges = np.histogram(tof, bins=tof_profile_bins)
    return {"h2d": h2d, "freq_edges": freq_edges, "tof_edges": tof_edges,
            "tof_counts": tof_counts, "tof_profile_edges": profile_edges}
