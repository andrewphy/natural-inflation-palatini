"""Every number needed to reproduce the figures: scan ranges and curves."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCANS, CONTOURS, FIGURES = ROOT / "data/scans", ROOT / "data/contours", ROOT / "figures"

EFOLDS = (50, 60, 65)
N_F = 1000      # values of f per alpha

# coupling -> alpha -> (f_min, f_max). For alpha < 0 in C and D,
# f_max <= phi_crit / pi, so that gamma^2 > 0 up to the minimum at f*pi.
SCAN_RANGES = {
    "A": {-0.2: (3, 80), 0.0: (3, 80), 0.5: (3, 80), 0.7: (3, 80)},
    "B": {-0.1: (3, 80), 0.0: (3, 80), 0.1: (3, 80), 0.5: (3, 80), 0.8: (3, 80)},
    "C": {-0.1: (1.7, 3.18309), -0.01: (1.7, 31.8309), 0.0: (3, 80),
          0.01: (3, 100), 0.1: (3, 1100), 0.2: (3, 1100), 0.5: (3, 1100)},
    "D": {-0.01: (1.7, 3.14159), -0.001: (3, 10), -0.0005: (3, 14),
          0.0: (3, 80), 0.001: (3, 80), 0.01: (3, 80)},
    "E": {a: (3, 80) for a in (-0.5, -0.1, -0.01, 0.0, 0.01, 0.1, 0.5)},
}
# Logarithmic spacing in f where the interesting region is at small f.
LOG_SPACING = {"C", "E"}

# Potentials U(chi), f = 1: figure -> (coupling, alphas, phi_min, phi_max, x-limit)
PI = 3.141592653589793
POTENTIALS = {
    1:  ("A", (-0.05, 0.0, 0.5, 1.0), 1e-10, 2 * PI, 3.4),
    3:  ("B", (-0.5, -0.1, -0.01, 0.0, 0.1, 0.01, 0.5), 1e-10, 2 * PI, 3.4),
    6:  ("C", (-0.1, 0.0, 0.1, 0.01, 0.2, 5.0), 1e-10, PI, 3.4),
    9:  ("D", (-0.09, -0.05, 0.0, 0.1, 0.01, 0.5, 1.0), 1e-10, PI, None),
    11: ("E", (0.0, 0.01, 0.1, 0.2, 1.0), 0.1, PI, None),
}

# (n_s, r) planes: figure -> (coupling, alphas, efolds, f-range or None, x/y limits or None).
NS_R = {
    "2":  ("A", (-0.2, 0.0, 0.5, 0.7), (50, 60), None, None),
    "4":  ("B", (-0.1, 0.0, 0.1, 0.5, 0.8), (50, 60), None, None),
    "5":  ("B", (0.5, 0.8), (60,), None, ((0.943, 0.988), (0.19, 0.37))),
    # 7: as published, alpha > 0 restricted to f >= 50. 7b: the range in the caption.
    "7":  ("C", (-0.1, -0.01, 0.0, 0.01, 0.1, 0.2, 0.5), (50, 60), (50, 1100), None),
    "7b": ("C", (-0.1, -0.01, 0.0, 0.01, 0.1, 0.2, 0.5), (50, 60), (3, 80), None),
    "8":  ("C", (0.1, 0.2, 0.5), (50,), (3, 80), ((0.915, 0.96), (0.53, 0.71))),
    "10": ("D", (-0.01, -0.001, -0.0005, 0.0, 0.01, 0.001), (50, 60), None, None),
    "12": ("E", (-0.5, -0.1, -0.01, 0.0, 0.01, 0.1, 0.5), (50, 60), None, None),
}
