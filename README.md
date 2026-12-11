# CRIS-Hyperfine-GUI

A graphical program for analysing collinear resonance ionisation spectroscopy (CRIS) data:

1. **Binning**: turn raw scan files into a Doppler-corrected spectrum, counts per frequency bin.
2. **Fitting**: fit the hyperfine structure with [SATLAS2](https://github.com/IKS-Nuclear-Spectroscopy/satlas2), with automatic starting values.
3. **Centroid plot**: follow the fitted centroid from scan to scan.
4. **Extract moments**: magnetic dipole (μ) and electric quadrupole (Q) moments from a reference isotope.

It runs on Windows 11 and macOS (and Linux) with Python 3.10 to 3.13.

![The new interface: Fitting page](docs/screenshots/fitting.png)

Contents: [New interface](#new-interface-preview) · [Installation](#installation) · [Quick start](#quick-start) · [Data folder](#data-folder) ·
[Binning](#binning) · [Fitting](#fitting) · [Centroid plot](#centroid-plot) · [Moments](#extract-moments) ·
[Tests](#tests-and-development) · [Contact](#contact)

---

## Installation

Use a fresh environment so the tested versions are installed. SATLAS2 0.4.0 does not work with SciPy 1.15 or
newer, and `requirements.txt` holds SciPy below that.

### With pip (no conda needed)

Install Python 3.12 from [python.org](https://www.python.org/downloads/) first. On Windows, tick "Add python.exe to
PATH" in the installer. Then, in a terminal opened in the program folder:

**Windows (PowerShell or Command Prompt)**

    py -3.12 -m venv .venv
    .venv\Scripts\python -m pip install -r requirements.txt
    .venv\Scripts\python main_v3.py

**macOS**

    python3.12 -m venv .venv
    .venv/bin/python -m pip install -r requirements.txt
    .venv/bin/python main_v3.py

Calling the environment's Python directly, as above, means you never need to "activate" it. To start the program
later, run only the last line.

### With conda

    conda env create -f environment.yml
    conda activate cris-hfs
    python main_v3.py

On Windows, run these in the **Anaconda Prompt** (Start menu), not PowerShell: PowerShell does not know the
`conda` command unless conda was set up for it.

### If it does not start

- `ModuleNotFoundError: No module named 'satlas2'` (or numpy, scipy): the program was started with a different
  Python from the one the packages were installed into. Start it with the environment's Python as shown above.
- `ValueError: lb and ub must be non-empty` while fitting: SciPy is 1.15 or newer. Reinstall with
  `pip install -r requirements.txt`.

The window is laid out for a 1080p screen. On larger screens the figures can be made bigger in the tab files.

---

## New interface (preview)

Version 4 brings a new interface built with PySide6 (Qt). It covers the same four steps, with the same analysis code
underneath, and runs alongside the original window until it has been tested on real beam time:

```
python -m cris_gui        # or: python main_qt.py
```

- **Sidebar** with Binning, Fitting, Centroids and Moments, and a light or dark theme (remembered between sessions).
- **Binning**: settings and the scan queue on the left, the spectrum (or spectrum with time of flight) on the right.
  "Send to Fitting" opens the binned spectrum in the Fitting page directly, without exporting a CSV first.
- **Fitting**: the plot with residuals, the fitted values with uncertainties, and a Notes panel for warnings, Auto
  start candidates and comparisons. Each parameter has a slider, a number box and a "fixed" tick box. Fit, Auto
  start, Compare line shapes, Fit several scans and Find spin all run in the background, with a progress line at
  the top of the window.
- **Centroids**: weighted mean, scan-to-scan spread and a table next to the plot.
- **Moments**: the reference and the fitted scan side by side, the four moments, and the plot across isotopes.

Everything is saved to the same files as before, so the two interfaces can be used on the same data folder.

| Dark theme | Centroids |
|---|---|
| ![Fitting in the dark theme](docs/screenshots/fitting-dark.png) | ![Centroids](docs/screenshots/centroids.png) |

The screenshots use a simulated In-115-like spectrum and made-up saved fits.

## Quick start

1. **Binning tab**:
   - Press "Load config..." and pick the experiment, for example `configs/In_246p8nm.toml`.
   - Set the element and mass number.
   - "Browse..." to a raw scan folder, press "Bin Current Scan", then "Export data as CSV".
2. **Fitting tab**:
   - "Import scan(s)" the exported CSV.
   - Set I, J_l and J_u, tick "Active" for Fit 1, and press **Auto start**.
   - Press **Fit Peaks**, then "Save fit parameters".
3. **Extract Moments tab**:
   - Load a reference isotope and the saved scan. μ and Q are worked out.

---

## Data folder

The program keeps its tables and results in one data folder:

    Elements/<Element>.csv            isotope table, e.g. Elements/Sb.csv
    References/<Element>_<Mass>.csv   reference isotope for moments, e.g. References/Sb_123.csv
    <Element>_Results/<Mass>/         saved fits, moments (written by the program)

By default this is the program folder. To keep it elsewhere, for example on a shared drive, set the environment
variable `CRIS_DATA_DIR` to that folder. It does not matter which folder the program is started from.

**Elements/<Element>.csv** has the columns

    Mass, ExactMass, A_l, A_u, B_l, B_u, I, centroid

Only `Mass` and `ExactMass` are needed for binning. `I` is used by the moments tab, and the rest can be typed into
the fitting tab instead. See `Elements/Sb.csv`.

**References/<Element>_<Mass>.csv** has one row with the columns

    A_l, A_u, B_l, B_u, mu, Q, I

and optionally `A_l_err`, `mu_err`, `Q_err` and so on. Write `mu`, not μ. Leave B empty (or 0) for a J = 1/2 state.
See `References/Sb_123.csv`.

Raw scan data is not stored in this repository.

---

## Binning

### Scan folders

Select the folder of one scan, the folder that holds `tagger_ds.csv` and `wavemeter_ds.csv`. The program reads
whichever of these files are there:

    tagger_ds, wavemeter_ds, iscool2_ds, cec_voltage_ds, diodes_ds, powermeter_1_ds, powermeter_3_ds, wavemeter_pdl_ds

`tagger_ds.csv` and `wavemeter_ds.csv` are required. The file names are set in `Dopplershift_analysis.py`. Binning
only reads the scan folder; it never writes into it.

To combine scans, "Add Scan" for each one and press "Bin All". Bunch numbers are made unique per scan. Scans with a
different transition, harmonic, wavemeter channel or bin size cannot be combined.

### Experiment configs

Experiment constants live in small TOML files in `configs/`:

- transition wavenumber
- harmonic
- wavemeter channel
- ISCOOL divider
- CEC calibration
- noise cut
- bin size
- TOF gate
- wavemeter reference correction

"Load config..." fills the fields, and "Save config..." stores your own. The configs included are:

- `configs/In_246p8nm.toml`: the In 246.8 nm line.
- `configs/Sb_217nm.toml`: the values that were hard-coded up to version 3.0.

### Noise cut

The noise channel is used as a veto, with a window set in μs.

- **Veto coincident count** (default): removes only a signal count that falls within the window of a noise count in
  the same bunch. The bunch still counts towards the number of bunches.
- **Drop whole bunch**: removes every bunch that has a coincident signal count.
- **Legacy (v3.0)**: exactly what version 3.0 did. It drops any bunch holding both a signal and a noise count, even
  when they do not coincide. Use it to reproduce older results.

### TOF gate

"Auto TOF gate" is on by default. It gates on the main time-of-flight peak, between the points where the counts drop
below 5 % of the peak height. Untick it to type a manual gate. The gate used is shown in the status line.

### Wavemeter reference correction

The wavemeter also reads a reference laser (a diode locked to a rubidium line) on another channel. With
`wavemeter_correction = true` in the config:

- The scan's mean offset of that reading from `reference_wavenumber` is subtracted from the spectroscopy channel,
  before the harmonic is applied.
- A scan is refused if the reference is more than `reference_max_offset_MHz` from its known value (wrong line or
  channel), or moves by more than `reference_max_spread_MHz` during the scan (lost lock).

It is **off** by default. In the In 246.8 nm campaign the reference reads the ⁸⁷Rb D1 line, F=2→F'=1
(12578.84851 cm⁻¹), and the In config is set to that.

### Export

"Export data as CSV" writes the binned spectrum with the columns `x, xerr, y, yerr, bunches`:

- `x` is the frequency relative to the transition, in MHz.
- `y` is the number of counts.

A `.settings.json` file is written next to it. It records every setting, the TOF gate and any wavemeter correction of
each scan, and the counts and bunches, so the spectrum can always be reproduced.

---

## Fitting

The fit is to counts per bunch (`y / bunches`) against `x`. Any CSV with the columns `x, xerr, y, yerr, bunches` can
be imported; column names matter, their order does not. For data already normalised per bunch, set `bunches` to 1.

There are two fits (Fit 1 and Fit 2), for example a ground state and an isomer. Tick "Active" for each fit to
include. Both are fitted together on one shared constant background. After a fit:

- each fit is drawn separately;
- the fitted values go back into the sliders;
- "Expand Plot" shows the residuals;
- the results box lists any problems found: no convergence, no uncertainties, a parameter stuck at a limit (a
  scale of 0 means that state has vanished), or two parameters so correlated that the data cannot separate them.
  They are also shown in a pop-up.

Fit Peaks, Auto start and Compare line shapes run in the background: the window stays usable, and the buttons that
start or change a fit are greyed out until the job finishes. The centroid is kept inside the scanned range and the
widths below half of it.

### Statistics: chi-square or Poisson

"Statistics" at the top of the tab picks how Fit Peaks weighs the data.

- **Chi-square** (the default) uses the `yerr` column. With the usual errors this undervalues bins with few counts,
  and the uncertainties are scaled by sqrt(chi²/ndf). Many empty bins push chi²/ndf well below 1, which then
  shrinks the uncertainties.
- **Poisson** fits the raw counts (`y`) in each bin with the Poisson likelihood, using `bunches` for the exposure.
  It is right for any number of counts, including empty bins. The results box shows the Poisson deviance per
  degree of freedom, which should be near 1 for a good fit (somewhat below 1 when most bins are nearly empty).
  When it is above 1, counting statistics alone do not explain the scatter, and the uncertainties are scaled up by
  its square root. They are never scaled down. Bins with no bunches are left out. `y` must be raw counts, not
  already divided by bunches.

In simulated In-115-like spectra (0.2 background counts per bin, 3 to 300 counts in the tallest bin), the Poisson
uncertainties matched the real spread of the fitted values from about 10 counts up. The chi-square uncertainties
were 2 to 3 times too small, and more at 3 counts, because of the shrinking above. The fitted values themselves
agreed, with Poisson slightly more precise at low counts.

### Auto start

Auto start finds starting values for the selected fit from I and the two J values alone, so A, B and the centroid
do not need to be guessed.

1. Import a binned scan and set I, J_l and J_u.
2. Tick Fix next to any A or B you already know. Fixed values are kept.
3. Press **Auto start**. It finds the peaks, tries every way of assigning them to hyperfine lines, and fits the most
   promising assignments with SATLAS2 (Racah intensities). This takes about 1 s for a typical In scan, and up to
   about 20 s for large spins such as I = 8.
4. The best solution is loaded into the sliders, and up to five alternatives are listed with their reduced
   chi-square. If solution 2 fits almost as well, a warning is shown: check both before trusting the result.
5. Press **Fit Peaks** to refine.

If A_u/A_l is known (along an isotope chain it is almost the same for every isotope), enter A_l and A_u of a known
isotope, tick **A_u/A_l Fix**, then press Auto start. This rules out "mirror" solutions with a different A_u/A_l,
which can fit nearly as well when the line intensities differ from the Racah values. On the In-115 scans of the
246.8 nm campaign, it finds the right solution for all 43 complete scans with the ratio locked, against 38 without.

#### Two states (an isomer)

When a spectrum holds two states, for example a ground state and an isomer:

1. Select the fit for the **strongest** state, set its I, run Auto start and press Fit Peaks with only that fit
   Active.
2. Select the other fit, set its I and press Auto start. It tries two kinds of start and refines each with a joint
   fit of both states:
   - a search with the first fit's lines subtracted, for a second state with peaks of its own (some of them may
     overlap the first state's);
   - copies of the first state with A changed by a few percent and the centroid moved by about a line width, for a
     second state whose lines nearly all overlap the first (same spin, similar moments, small isomer shift).
   Both fits' sliders are loaded from the best joint fit, and the chi2/ndf listed is for the joint fit.
3. Tick Active for both fits and press Fit Peaks to fit the two states together.

Start with the strongest state: a weak state is found from fewer counts, so its alternatives are often close.
Check them against the spectrum, and lock A_u/A_l where it is known. Importing a new scan or pressing Clear Fit
removes a fit's result, so a fit of another scan is never subtracted.

### Several scans

"Several scans..." fits the selected fit's model, with its current values, fixes and ratio locks, to the scans you
pick. It uses the Statistics setting.

- **Together**: one simultaneous fit. A and B are shared by all scans (and optionally the centroid and the line
  widths), while each scan keeps its own scale and background, since laser power and beam vary from scan to scan.
  The shared values go back into the sliders. This gives the best A and B from scans that are each too weak alone.
- **Each on its own**: one fit per scan, from the same starting values, listed with any warnings. A scan that fails
  does not stop the others. The weighted means of A_l, B_l and the centroid are shown, with their errors scaled
  up by sqrt(chi²/ndf) when the scans disagree.

Files that are not frequency scans (fewer than 20 distinct frequencies, such as voltage scans) are skipped. When
the element and mass are set, the table is appended to `<Element>_Results/<Mass>/Several_Scans.csv`.

### Find spin

"Find spin" runs Auto start on the loaded scan for each spin you list ("0.5-9.5" tries every half-integer, matching
the mass number's parity, or give a list such as "1, 2, 5"). The best fit for each spin is ranked by AIC. With
Poisson statistics each one is refitted with the Poisson likelihood first, which separates spins better at low
counts. The best spin and its values are loaded into the fit.

A ΔAIC below 2 means the scan cannot tell those spins apart. Above 10 is clear. For J = 3/2 → 1/2, every spin from
3/2 up gives six lines, so only the line intensities and spacings separate them, and that needs good statistics.

### Intensities and line shape

Each fit has three line-shape settings:

- **Intensities**:
  - Racah: relative line intensities fixed by angular-momentum coupling.
  - Saturation: Racah intensities bent towards the saturated limit by one fitted parameter. This suits the high
    laser powers used in CRIS.
  - Free: one amplitude per line, as in version 3.0.
- **Peak**: Voigt, or Skewed Voigt for an asymmetric tail.
- **Side peaks**: 0 to 3 extra copies of every line at a fitted offset, with Poisson weights.

"Compare line shapes" fits the selected fit with five combinations and ranks them by AIC (lower is better). A
difference above about 10 is clear. Below 2, the data cannot tell the models apart, so keep the simpler one.

"Save fit parameters" appends the result to `<Element>_Results/<Mass>/Saved_Parameters.csv`. It records the values,
uncertainties, the model used, chi²/ndf (the deviance/ndf for a Poisson fit), AIC and the statistics used.

### Troubleshooting

- *Show Estimate or Fit Peaks does nothing*: check I, J_l and J_u first.
- *"Uncertainties could not be estimated"*: the starting values are probably too far from the result. Try Auto start.
- *Auto start says the file is "not a frequency scan"*: the file has too few distinct frequencies, for example a
  single-step file.

---

## Centroid plot

Enter the element and mass and press "Load & Plot". The program plots the fitted centroid of every saved scan of
that isotope against scan number, from `Saved_Parameters.csv`, so drifts during a campaign are easy to see.

---

## Extract moments

1. Under "Reference Isotope", enter the element and mass and press "Load Reference". This reads
   `References/<Element>_<Mass>.csv`.
2. Under "Target Scan", enter the element, mass and scan number and press "Load Scan". This reads the saved fit,
   and the spin from `Elements/<Element>.csv` if the fit has none.
3. The moments are worked out from

       μ = A · I · μ_ref / (A_ref · I_ref)        Q = B · Q_ref / B_ref

   for the lower and upper state. A moment whose reference constant is zero (for example B_u of a J = 1/2 state)
   shows "n/a"; the others are still given.
4. "Export moments" saves them to `<Element>_Results/<Mass>/Saved_moments.csv`. "Moments vs Isotope" plots the
   weighted mean of every isotope.

---

## Tests and development

    pip install -r requirements-dev.txt
    ruff check .
    pytest

- Tests on simulated spectra and unit tests always run.
- Tests that open the window are skipped where there is no display.
- Regression tests on real data (In-115, scan 3596) run only when the environment variable `CRIS_TEST_DATA` points
  to a folder holding `scan_3596/` and `3596.csv`. That data is not stored in this public repository.

The tests and the linter run on Windows, macOS and Linux with Python 3.10 and 3.12 for every pull request
(`.github/workflows/tests.yml`).

Code layout:

| File | Contents |
|---|---|
| `main_v3.py` | main window; start the program with this |
| `binning_v3.py`, `binning_pipeline.py` | Binning tab, and the binning steps without any GUI code |
| `Dopplershift_analysis.py`, `interpolate_ISCOOL.py` | reading raw data, noise cut, TOF gate, Doppler correction, ISCOOL filters |
| `fitting_v3.py`, `hfs_fitting.py`, `auto_start.py` | Fitting tab, SATLAS2 model set-up, automatic starting values |
| `centroid_plot_v3.py` | Centroid plot tab |
| `extract_moments_v3.py`, `moments.py` | Moments tab, and the moment calculation |
| `paths.py` | where the data folder is |
| `configs/` | experiment configs |

---

## Contact

For any questions, contact Shay Rowlinson: shayrowlinson@gmail.com or shay.rowlinson@manchester.ac.uk
