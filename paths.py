# -*- coding: utf-8 -*-
"""
paths.py

Where the program keeps its data. Everything lives in one data folder:

    <data folder>/Elements/<Element>.csv           isotope table (mass, exact mass, spin, ...)
    <data folder>/References/<Element>_<Mass>.csv  reference isotope for moments
    <data folder>/<Element>_Results/<Mass>/        saved fits, moments and centroids

The data folder is the program folder, unless the CRIS_DATA_DIR environment
variable names another one (for example a shared drive). Paths never depend on
the folder the program was started from.
"""

import os

APP_DIR = os.path.dirname(os.path.abspath(__file__))
CONFIGS_DIR = os.path.join(APP_DIR, "configs")


def data_dir():
    return os.environ.get("CRIS_DATA_DIR") or APP_DIR


def elements_dir():
    return os.path.join(data_dir(), "Elements")


def references_dir():
    return os.path.join(data_dir(), "References")


def results_dir(element, mass=None):
    """<data folder>/<Element>_Results, or its <mass> subfolder."""
    folder = os.path.join(data_dir(), f"{element.strip().capitalize()}_Results")
    return folder if mass is None else os.path.join(folder, str(mass).strip())
