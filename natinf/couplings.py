"""Non-minimal couplings gamma^2(phi) of Section 4 of the paper (M_pl = 1).

A coupling is fully specified by G = gamma^2 and its first two derivatives;
every other quantity (U, K, epsilon, eta) follows from them in `model.py`.
To study a new coupling, add an entry to COUPLINGS.
"""
from dataclasses import dataclass
from typing import Callable

import numpy as np


@dataclass(frozen=True)
class Coupling:
    name: str
    G: Callable      # G(phi, alpha, f) = gamma^2
    dG: Callable     # dG/dphi
    d2G: Callable    # d^2G/dphi^2
    phi_low: Callable = lambda alpha: 1e-10    # lower edge of the field domain
    phi_crit: Callable = lambda alpha: np.inf  # gamma^2 > 0 requires phi < phi_crit


COUPLINGS = {
    "A": Coupling("cosine",
                  lambda p, a, f: 1 + a * (1 + np.cos(p / f)),
                  lambda p, a, f: -a / f * np.sin(p / f),
                  lambda p, a, f: -a / f**2 * np.cos(p / f)),
    "B": Coupling("sine",
                  lambda p, a, f: 1 + a * np.sin(p / f),
                  lambda p, a, f: a / f * np.cos(p / f),
                  lambda p, a, f: -a / f**2 * np.sin(p / f)),
    "C": Coupling("linear",
                  lambda p, a, f: 1 + a * p,
                  lambda p, a, f: a + 0 * p,
                  lambda p, a, f: 0 * p,
                  phi_crit=lambda a: -1 / a if a < 0 else np.inf),
    "D": Coupling("quadratic",
                  lambda p, a, f: 1 + a * p**2,
                  lambda p, a, f: 2 * a * p,
                  lambda p, a, f: 2 * a + 0 * p,
                  phi_crit=lambda a: 1 / np.sqrt(-a) if a < 0 else np.inf),
    # phi = 0 is singular; for alpha < 0, gamma^2 > 0 requires phi > sqrt(|alpha|)
    "E": Coupling("inverse quadratic",
                  lambda p, a, f: 1 + a / p**2,
                  lambda p, a, f: -2 * a / p**3,
                  lambda p, a, f: 6 * a / p**4,
                  phi_low=lambda a: 1e-3 + (np.sqrt(-a) if a < 0 else 0.0)),
}
