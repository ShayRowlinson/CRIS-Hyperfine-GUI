# CRIS-Hyperfine-GUI
Package for quick binning of CRIS data and analysis of hyperfine structure, centroid shifts between scans and extraction of nuclear magnetic dipole and electric quadrupole moments.

Version 2 now with scan combination and isomeric fitting.
Version 3 with automatic starting values (Auto start)

GUI is configured to be ideal for a 1080p monitor. If you're using a higher resolution, increasing the figure sizes likely a good idea

Please extract the zip file into the folder where the python files are stored.

-----------------------------------------------------------------------------------------------------------------------------------

Installation
------------

Use a fresh environment so the tested versions are installed (SATLAS2 0.4.0 does not work with SciPy 1.15 or newer).

With conda (recommended on macOS and Windows 11):

    conda env create -f environment.yml
    conda activate cris-hfs
    python main_v3.py

Or with pip (Python 3.10 to 3.13):

    python -m venv .venv
    .venv\Scripts\activate        (Windows)   or   source .venv/bin/activate   (macOS)
    pip install -r requirements.txt
    python main_v3.py

Running the tests
-----------------

    pip install -r requirements-dev.txt
    pytest

Tests on simulated spectra always run. The regression tests on real data (In-115, scan 3596) run only when
the environment variable CRIS_TEST_DATA points to a folder holding scan_3596/ and 3596.csv; the data is not stored
in this public repository.

Binning: experiment configs, noise cut and TOF gate
---------------------------------------------------

Experiment constants live in small TOML files in configs/ (transition wavenumber, harmonic, wavemeter channel,
ISCOOL divider, CEC calibration, noise cut, bin size, TOF gate). Use "Load config..." in the Binning tab to fill the
fields, and "Save config..." to store your own. configs/Sb_217nm.toml holds the values that were hard-coded up to
version 3.0; configs/In_246p8nm.toml is the In 246.8 nm line.

Noise cut (the noise channel is used as a veto, window set in μs):
- Veto coincident count (default): removes only a signal count that falls within the window of a noise count in the
  same bunch. The bunch still counts towards the number of bunches.
- Drop whole bunch: removes every bunch that has a coincident signal count.
- Legacy (v3.0): exactly what version 3.0 did. It drops any bunch that holds both a signal and a noise count, even
  when they do not coincide. Use it to reproduce older results.

Combining scans: bunch numbers are made unique per scan, and scans with a different transition, harmonic,
wavemeter channel or bin size cannot be combined.

Exporting writes the binned CSV and a .settings.json file next to it with every setting used, the TOF gate of each
scan, and the counts and bunches, so a spectrum can always be reproduced.

Enter the transition wavenumber (cm⁻¹) in the Binning tab; it is no longer fixed to the Sb line.
"Auto TOF gate" (on by default) gates on the main TOF peak, between the points where counts drop below 5% of
the peak height. Untick it to type a manual gate. The chosen gate is shown in the status line.

Full functionality of GUI requires the following:

-----------------------------------------------------------------------------------------------------------------------------------

Set up a CSV file in

{program location}/Elements/'[Element symbol].csv'

e.g C:/CRIS-Hyperfine-GUI-3.0/Elements/Sb.csv

with headings: 

Mass, ExactMass, A_l, A_u, B_l, B_u, I, centroid,

Example Sb.csv left as a guide



Full functionality is possible with only Mass and ExactMass columns. Everything else can be inputted into GUI manually.

-----------------------------------------------------------------------------------------------------------------------------------

For binning and fitting:

Binning requires you to go select the scan folder where things like wavemeter_ds.csv and tagger_ds.csv are saved for that scan

Compatible Scan folder set up contains:

cec_voltage_ds, diodes_ds, iscool2_ds, powermeter_1_ds, powermeter_3_ds, tagger_ds, wavemeter_ds, wavemeter_pdl_ds

These file names are given in Dopplershift_analysis if you wish to change the file names the program looks for.


The binning process formats data ready for fitting. Format for fitting looks like:

x, xerr, y, yerr, bunches

COLUMN NAMES ARE SENSITIVE but column order doesn't matter


Fiting is to y/bunches vs x

x is relative frequency, y is counts.

If your data is already normalised to counts per bunch: simply set bunches to 1 for each data point.


If the fit or show estimate buttons don't do anything: Check your I and Js before looking into data or code.

If error pops up that uncertainties couldn't be estimated: your starting parameters are likely too far away from the final fit. Try Auto start.

### Auto start

Auto start finds starting values for the selected fit from I and the two J values alone, so you do not need to guess A, B and the centroid.

1. Import a binned scan and set I, J lower and J upper.
2. Tick Fix next to any A or B you already know. Fixed values are kept during the search.
3. Press Auto start. It finds the peaks, tries every way of assigning them to hyperfine lines, and fits the most promising assignments with SATLAS2 (Racah intensities). This takes about 1 s for a typical In scan and up to about 20 s for large spins such as I = 8.
4. The best solution is loaded into the sliders and up to five alternatives are listed with their reduced chi-square. If solution 2 fits almost as well, a warning is shown: check both before trusting the result.
5. Press Fit Peaks to refine.

Auto start fits one state. For a spectrum with an isomer, run it for the ground state first, then set up fit 2 by hand.

If A_u/A_l is known (for an isotope chain it is almost the same for every isotope), enter A_l and A_u of a known isotope,
tick "A_u/A_l Fix" and then press Auto start. This rules out "mirror" solutions with a different A_u/A_l, which can fit
nearly as well when the line intensities differ from the Racah values. On the In-115 scans of the 246.8 nm campaign it
finds the right solution for all 43 complete scans with the ratio locked, against 38 without.

### Intensities and line shape

Each fit has three line-shape settings:

- Intensities: Racah (relative line intensities fixed by angular momentum coupling), Saturation (Racah intensities bent
  towards the saturated limit by one fitted parameter, which suits the high laser powers used in CRIS) or Free (one
  amplitude per line, as in version 3.0).
- Peak: Voigt, or Skewed Voigt for an asymmetric tail.
- Side peaks: 0 to 3 extra copies of every line at a fitted offset, with Poisson weights.

"Compare line shapes" fits the selected fit from its current values with five combinations and ranks them by AIC (lower
is better). A difference above about 10 is clear; below 2 the data cannot tell the models apart, so keep the simpler one.
The saved parameters record the model used, chi2/ndf and AIC.

-----------------------------------------------------------------------------------------------------------------------------------

For moment extraction:


Reference isotope values are required for the moment calculation.
Program calls upon the I values from the Elements csv so ensure this column is filled.


Set up a CSV file in

{program location}/References/'[Element symbol]_[Mass Number].csv'

e.g C:/CRIS-Hyperfine-GUI-3.0/References/Sb_123.csv

with headings:

A_l, A_u, B_l, B_u, mu, Q, I,

Please use mu as the header: pandas doesn't like μ

Example Sb_123.csv left as guide

-----------------------------------------------------------------------------------------------------------------------------------

For any questions: contact me at shayrowlinson@gmail.com or shay.rowlinson@student.manchester.ac.uk
