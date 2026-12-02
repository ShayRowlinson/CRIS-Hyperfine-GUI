import os
import sys

import matplotlib

matplotlib.use("Agg")

# Make the top-level modules importable without installing the package.
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
