"""Render Figure S7: basin contributions and 95% bootstrap intervals."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sensitivity_plots import render

if __name__ == "__main__":
    render(__file__, "basins")
