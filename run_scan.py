"""Compute (n_s, r) over the parameter space and write data/scans/<coupling>.csv.

    python run_scan.py                  all couplings, as in the paper
    python run_scan.py A D --n-f 100    selected couplings, coarser grid
"""
import argparse
import csv
import time
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed

from natinf import Model, NoInflation
from natinf.config import EFOLDS, LOG_SPACING, N_F, SCAN_RANGES, SCANS


def point(coupling, alpha, f, eta):
    """Rows (alpha, f, formalism, N, n_s, r) at one point; points without enough inflation are dropped."""
    rows = []
    for formalism in ("metric", "palatini"):
        model = Model(coupling, alpha, f, formalism)
        for N in EFOLDS:
            try:
                ns, r = model.observables(N, eta)
            except NoInflation:
                continue
            rows.append((alpha, f"{f:.10g}", formalism, N, f"{ns:.10g}", f"{r:.10g}"))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("couplings", nargs="*", help="any of A B C D E (default: all)")
    ap.add_argument("--n-f", type=int, default=N_F, help="values of f per alpha (default: %(default)s)")
    ap.add_argument("--eta", choices=("fd", "analytic"), default="fd",
                    help="fd: finite differences, as in the paper; analytic: closed form")
    ap.add_argument("--out", type=Path, default=SCANS, help="output directory")
    ap.add_argument("--jobs", type=int, default=-1)
    a = ap.parse_args()
    unknown = set(a.couplings) - set(SCAN_RANGES)
    if unknown:
        ap.error(f"unknown coupling(s): {', '.join(sorted(unknown))}")
    a.out.mkdir(parents=True, exist_ok=True)

    for c in a.couplings or SCAN_RANGES:
        t = time.perf_counter()
        space = np.geomspace if c in LOG_SPACING else np.linspace
        tasks = [(alpha, f) for alpha, lim in SCAN_RANGES[c].items() for f in space(*lim, a.n_f)]
        results = Parallel(n_jobs=a.jobs)(delayed(point)(c, al, f, a.eta) for al, f in tasks)
        rows = [row for res in results for row in res]
        with open(a.out / f"{c}.csv", "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(("alpha", "f", "formalism", "N", "ns", "r"))
            w.writerows(rows)
        print(f"coupling {c}: {len(rows)} rows in {time.perf_counter() - t:.0f} s", flush=True)


if __name__ == "__main__":
    main()
