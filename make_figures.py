"""Draw the figures of the paper into figures/ from data/.

    python make_figures.py            all figures
    python make_figures.py 2 7b 11    selected figures
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from natinf import COUPLINGS, Model
from natinf.config import CONTOURS, FIGURES, NS_R, POTENTIALS, SCANS

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm",
                     "xtick.direction": "in", "ytick.direction": "in",
                     "xtick.top": True, "ytick.right": True})
COLORS = ["#1f77b4", "#000000", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#17becf"]
STYLES = {"metric": "-", "palatini": "--"}
STYLE_HANDLES = [Line2D([], [], color="k", ls=ls, label=k.capitalize()) for k, ls in STYLES.items()]


def palette(alphas):
    """alpha = 0 is always black."""
    rest = iter(c for c in COLORS if c != "#000000")
    return {a: "#000000" if a == 0 else next(rest) for a in alphas}


def save(fig, name):
    FIGURES.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        meta = {"CreationDate": None} if ext == "pdf" else None
        fig.savefig(FIGURES / f"{name}.{ext}", dpi=200, bbox_inches="tight", metadata=meta)
    plt.close(fig)
    print("saved", name)


def fill(ax, x, y, color, alpha, z):
    ok = np.isfinite(x) & np.isfinite(y)
    ax.fill(x[ok], y[ok], facecolor=color, edgecolor=color, alpha=alpha, lw=0.7, zorder=z)


def draw_contours(ax):
    """Planck 2018 and Planck+BK14 (95%, 68%), and ACT (outer, inner)."""
    p = pd.read_csv(CONTOURS / "planck2018.csv", sep=";", skiprows=1, header=0).to_numpy(float)
    for col, color, a, z in ((0, "#BFACD2", .5, 1), (2, "#7B5EA7", .3, 2),
                             (4, "#F5C98A", .5, 3), (6, "#E08020", .3, 4)):
        fill(ax, p[:, col], p[:, col + 1], color, a, z)
    for name, color, a, z in (("act_outer", "#8EC6D9", .35, 5), ("act_inner", "#287C9E", .28, 6)):
        q = pd.read_csv(CONTOURS / f"{name}.csv", header=None).to_numpy(float)
        # digitised points come unordered: sort them by angle around the centroid
        d = q - q.mean(axis=0)
        q = q[np.argsort(np.arctan2(d[:, 1], d[:, 0]))]
        fill(ax, q[:, 0], q[:, 1], color, a, z)


def ns_r(key):
    coupling, alphas, efolds, f_range, limits = NS_R[key]
    data = pd.read_csv(SCANS / f"{coupling}.csv")
    colors = palette(alphas)
    fig, axes = plt.subplots(1, len(efolds), figsize=(5.5 * len(efolds), 4.6), squeeze=False)
    for ax, N in zip(axes[0], efolds):
        draw_contours(ax)
        for a in alphas:
            for formalism, ls in STYLES.items():
                s = data[(data.alpha == a) & (data.formalism == formalism) & (data.N == N)]
                if f_range and a > 0:
                    s = s[s.f.between(*f_range)]
                s = s.sort_values("f")
                ax.plot(s.ns, s.r, color=colors[a], ls=ls, lw=1.6, zorder=10,
                        alpha=0.6 if ls == "-" else 1)
        xlim, ylim = limits or ((0.945, 0.990), (0, 0.18))
        ax.set(xlim=xlim, ylim=ylim, xlabel="$n_s$", ylabel="$r_{0.002}$", title=f"$N={N}$")
        legends = [([Patch(color="#BFACD2", label="Planck TT,TE,EE+lowE+lensing"),
                     Patch(color="#F5C98A", label="Planck+BK14"),
                     Patch(color="#8EC6D9", label="ACT-LB-BK18")], "upper left"),
                   ([Line2D([], [], color=colors[a], label=rf"$\alpha={a:g}$") for a in alphas]
                    + STYLE_HANDLES, "upper right")]
        if limits:
            legends = legends[1:]   # zooms lie outside the contours
        for handles, loc in legends:
            ax.add_artist(ax.legend(handles=handles, loc=loc, fontsize=7.5)).set_zorder(20)
    fig.suptitle(f"Coupling {coupling} ({COUPLINGS[coupling].name})", fontsize=11)
    fig.tight_layout()
    tail = key.lstrip("0123456789")
    save(fig, f"fig{int(key.rstrip('b')):02d}{tail}_ns_r_{coupling}")


def potential(key):
    coupling, alphas, lo, hi, xmax = POTENTIALS[key]
    colors = palette(alphas)
    fig, ax = plt.subplots(figsize=(6.5, 4.6))
    for a in alphas:
        top = min(hi, COUPLINGS[coupling].phi_crit(a)) - 1e-3
        phi = np.linspace(lo, top, 20_000)
        for formalism, ls in STYLES.items():
            m = Model(coupling, a, 1.0, formalism)
            ax.plot(m.chi(phi), m.U(phi), color=colors[a], ls=ls, lw=1.8,
                    alpha=0.6 if ls == "-" else 1)
    ax.set(xlabel=r"$\chi/f$", ylabel=r"$U/\Lambda^4$", title=f"Coupling {coupling}, $f=1$")
    ax.set_xlim(0, xmax)
    ax.set_ylim(bottom=0)
    handles = [Line2D([], [], color=colors[a], label=rf"$\alpha={a:g}$") for a in alphas]
    ax.legend(handles=handles + STYLE_HANDLES, loc="upper right", fontsize=8)
    save(fig, f"fig{key:02d}_potential_{coupling}")


def main():
    keys = [str(k) for k in POTENTIALS] + list(NS_R)
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("figures", nargs="*", help="any of: " + ", ".join(keys))
    wanted = ap.parse_args().figures or keys
    for k in wanted:
        if k not in keys:
            ap.error(f"unknown figure {k}")
        ns_r(k) if k in NS_R else potential(int(k))


if __name__ == "__main__":
    main()
