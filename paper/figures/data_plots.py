"""Regenerate the numerical figures from the checked finite systems.

From the repository root: OPENBLAS_NUM_THREADS=1 python paper/figures/data_plots.py
The results are vector PDFs next to this source. Colour is supplemented by
markers or line styles. The empirical curves are never used to fit exponents.
"""

import os
from pathlib import Path
import sys
import tempfile

# Matplotlib can run on a read-only home (for example on a build service).
_cache = tempfile.TemporaryDirectory(prefix="honeycomb-mpl-")
os.environ.setdefault("MPLCONFIGDIR", _cache.name)
os.environ.setdefault("XDG_CACHE_HOME", _cache.name)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedFormatter, FixedLocator, FuncFormatter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from checks.asymptotics import (WIDTHS, density, enumerated_returns, quantile_errors,
                                real_roots_and_log_residue, renewal_profile, residue_parts)

from checks.bethe import twist_profile
from checks.slopes import coefficient_slopes, load_counts, susceptibility_slopes

INK = "#203B46"
SLATE = "#506873"
TEAL = "#007C80"
COPPER = "#AF5035"
OCHRE = "#A46B20"
PALE = "#D8E9E6"
GRID = "#D8E0E0"
PDF_METADATA = {"Title": "Finite honeycomb walk calculations", "Author": "",
                "Creator": "honeycomb-counting", "CreationDate": None, "ModDate": None}


def pair_of_axes(space=0.38):
    fig, axes = plt.subplots(1, 2, figsize=(6.45, 2.38))
    fig.subplots_adjust(left=0.088, bottom=0.24, right=0.975, top=0.84, wspace=space)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=2.8, width=0.6, pad=3)
        ax.grid(axis="y", color=GRID, linewidth=0.45)
        ax.set_axisbelow(True)
    return fig, axes


def title(ax, line):
    ax.set_title(line, loc="left", fontsize=9, fontweight="semibold", color=INK, pad=8)


def legend(ax, **kwargs):
    ax.legend(frameon=False, fontsize=6.9, handlelength=1.6, handletextpad=0.45,
              borderaxespad=0.25, labelspacing=0.32, **kwargs)


def save(fig, filename):
    path = HERE / filename
    fig.savefig(path, metadata=PDF_METADATA, facecolor="white")
    plt.close(fig)
    print(filename)


def plot_quantiles():
    fig, (ax, err) = pair_of_axes(0.42)
    title(ax, "Where the roots lie")
    n = 31
    y, _ = real_roots_and_log_residue(n, True)
    mesh = np.linspace(-1.65, 1.65, 501)
    ax.fill_between(mesh, 0, density(mesh), color=PALE, zorder=1)
    ax.plot(mesh, density(mesh), color=TEAL, lw=1.5, label=r"density $\rho$")
    center = (y[1:] + y[:-1]) / 2
    ax.plot(center, 1 / (n * np.diff(y)), "o", ms=3.1, color=COPPER,
            markeredgewidth=0.35, markeredgecolor="white", label=r"gaps, $N=31$")
    ax.vlines(y, -0.058, -0.022, color=SLATE, lw=0.52)
    ax.set(xlim=(-1.68, 1.68), ylim=(-0.063, 1.10), xlabel=r"Rapidity $y$", ylabel="Density")
    ax.set_xticks([-1.5, -0.75, 0, 0.75, 1.5])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    legend(ax, loc="upper left")

    title(err, "Error in the root label")
    err.axhline(0, color=SLATE, lw=0.58)
    for n, color, marker in ((7, COPPER, "s"), (31, OCHRE, "^"), (127, TEAL, "o")):
        x = np.arange(1, n) / n
        err.plot(x, 1000 * quantile_errors(n), color=color, lw=0.95, marker=marker,
                 ms=2.7, markevery=max(1, n//12), label=rf"$N={n}$")
    err.set(xlim=(0, 1), ylim=(-12.6, 12.6), xlabel=r"Relative rank $j/N$",
            ylabel=r"$10^3\,[NF(y_j)-j]$")
    err.set_xticks([0, 0.25, 0.5, 0.75, 1])
    err.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
    err.set_yticks([-10, -5, 0, 5, 10])
    legend(err, loc="upper right", ncol=1)
    save(fig, "data-root-quantiles.pdf")


def plot_escape():
    fig, (roots_ax, gap_ax) = pair_of_axes(0.40)
    gap, roots, magnetic, _ = twist_profile(7)
    power = -np.log2(gap)
    title(roots_ax, "One neutral root separates")
    roots_ax.fill_between(power, roots[:, 0], roots[:, -2], color=PALE, lw=0)
    roots_ax.plot(power, roots[:, :-1], color=TEAL, lw=0.65)
    roots_ax.plot(power, roots[:, -1], color=COPPER, lw=1.35, marker="o", ms=2.8, markevery=2)
    roots_ax.scatter(np.full(len(magnetic), power[-1]+0.55), magnetic, marker="_", s=12,
                     color=INK, lw=0.85, zorder=3)
    roots_ax.annotate(r"largest root $Y$", (12.0, roots[9, -1]), xytext=(-16, 12),
                      textcoords="offset points", fontsize=7.5, color=COPPER)
    roots_ax.text(4.1, 0.80, "six finite roots", fontsize=7.0, color=TEAL)
    roots_ax.set(ylabel=r"Rapidity at $N=7$", ylim=(-0.77, 7.2))
    roots_ax.set_yticks([0, 2, 4, 6])

    title(gap_ax, "Scale of the departing root")
    for width, color, marker in ((5, TEAL, "o"), (7, COPPER, "s"), (9, OCHRE, "^")):
        gap, roots, _, tangent = twist_profile(width)
        scaled = np.exp(-2*roots[:, -1]) / gap
        gap_ax.plot(power, scaled, lw=1.1, marker=marker, markevery=3, ms=2.4, color=color,
                    label=rf"$N={width}$")
        gap_ax.hlines(tangent, power[0], power[-1]+0.55, color=color, lw=0.67, ls=(0, (3, 2)))
    gap_ax.set(ylabel=r"$e^{-2Y}/\epsilon$", ylim=(0.63, 1.54))
    gap_ax.set_yticks([0.7, 0.9, 1.1, 1.3, 1.5])
    legend(gap_ax, loc="lower right", ncol=1)
    for ax in (roots_ax, gap_ax):
        ax.set_xlim(2.7, 20.9)
        ax.set_xticks([3, 8, 14, 20], [r"$2^{-3}$", r"$2^{-8}$", r"$2^{-14}$", r"$2^{-20}$"])
        ax.set_xlabel(r"Twist gap $\epsilon=3/8-\delta$")
    save(fig, "data-twist-escape.pdf")


def plot_residue():
    fig, (growth, parts) = pair_of_axes(0.35)
    title(growth, "Growth of the residue ratio")
    width = np.asarray(WIDTHS)
    rows = np.vstack([residue_parts(n) for n in WIDTHS])
    differences = rows - rows[0]
    growth.set_xscale("log")
    growth.plot(width, (13/24) * np.log(width/width[0]), "--", lw=1.15, color=SLATE,
                label=r"$(13/24)\,\log(N/7)$")
    growth.plot(width, differences.sum(axis=1), "o", ms=5.1, markeredgewidth=1,
                markerfacecolor="white", color=TEAL, label="evaluated roots", zorder=3)
    growth.xaxis.set_major_locator(FixedLocator(width))
    growth.xaxis.set_major_formatter(FixedFormatter([str(n) for n in width]))
    growth.minorticks_off()
    growth.set(xlim=(5.8, 154), ylim=(-0.10, 1.73), xlabel=r"Circumference $N$",
               ylabel=r"$\log(d_N/d_7)$")
    growth.set_yticks([0, 0.4, 0.8, 1.2, 1.6])
    legend(growth, loc="upper left")

    title(parts, "Contributions from width 7 to 127")
    vals = differences[-1, :3]
    colors = [TEAL, COPPER, OCHRE]
    parts.axhline(0, color=SLATE, lw=0.7)
    for j, (v, color) in enumerate(zip(vals, colors)):
        parts.vlines(j, 0, v, color=color, lw=5.3, alpha=0.52)
        parts.scatter(j, v, color=color, s=22, zorder=3)
        parts.annotate(f"{v:+.3f}".replace("-", "−"), (j, v), xytext=(0, 7),
                       textcoords="offset points", ha="center", fontsize=7.7, color=INK)
    parts.set(xlim=(-0.49, 2.49), ylim=(-0.10, 1.73), ylabel="Change in log weight")
    parts.set_yticks([0, 0.4, 0.8, 1.2, 1.6])
    parts.set_xticks(range(3), ["Deletion", "Motion", "Determinant"])
    save(fig, "data-residue-accounting.pdf")


def plot_renewal():
    fig, (bridge_ax, irr_ax) = pair_of_axes(0.45)
    title(bridge_ax, "Tilted mass at a fixed height")
    title(irr_ax, "First return to a singleton cut")
    markers = ("o", "s", "^")
    for n, color, marker in zip((3, 5, 7), (TEAL, COPPER, OCHRE), markers):
        u, f, plateau, rho = renewal_profile(n)
        x = np.arange(8)
        bridge_ax.plot(x, u[x], color=color, lw=1.25, marker=marker, ms=2.6, label=rf"$N={n}$")
        bridge_ax.hlines(plateau, x[0], x[-1], color=color, lw=0.75, ls=(0, (3, 2)))
        irr_ax.semilogy(x[1:], f[x[1:]], color=color, lw=1.2, marker=marker, ms=3)
        heights = np.arange(1, 4 if n == 3 else 3)
        enum = np.stack([enumerated_returns(n, h, rho) for h in heights])
        for ax, ordinates in ((bridge_ax, enum[:, 0]), (irr_ax, enum[:, 1])):
            ax.scatter(heights, ordinates, edgecolors=color, facecolors="white", lw=0.85,
                       marker=marker, s=19, zorder=4)
    bridge_ax.set(xlim=(-0.16, 7.16), ylim=(0.847, 1.017),
                  xlabel=r"Height $h$ (rows)", ylabel=r"$b_{N,h}\,\rho_N^{-h}$")
    bridge_ax.set_xticks([0, 1, 2, 3, 4, 5, 6, 7])
    bridge_ax.set_yticks([0.86, 0.90, 0.94, 0.98, 1])
    legend(bridge_ax, loc="upper right", ncol=3, columnspacing=0.65)
    irr_ax.set(xlim=(0.82, 7.18), ylim=(7e-9, 2.4),
               xlabel=r"Height $h$ (rows)", ylabel=r"First-return mass $F_N(J=h)$")
    irr_ax.set_xticks([1, 2, 3, 4, 5, 6, 7])
    irr_ax.set_yticks([1, 1e-2, 1e-4, 1e-6, 1e-8])
    save(fig, "data-cylinder-renewal.pdf")


def plot_exponent_slopes():
    counts = load_counts()
    fig, (coeff, chi) = pair_of_axes(0.40)
    title(coeff, "Count at a prescribed length")
    title(chi, "Susceptibility near criticality")
    for ax, target, label in ((coeff, 11/32, "11/32"), (chi, 43/32, "43/32")):
        ax.axhline(target, lw=0.9, ls=(0, (3, 2)), color=SLATE)
        ax.annotate(label, (0.03, target), xycoords=("axes fraction", "data"),
                    xytext=(0, 3), textcoords="offset points", fontsize=7.2, color=SLATE)

    windows = list(coefficient_slopes(counts))
    even, odd = windows[::2], windows[1::2]
    pairs = np.arange(len(even))
    for rows, shift, marker, color, label in ((even, -0.10, "o", TEAL, "Even"),
                                              (odd, 0.10, "s", COPPER, "Odd")):
        coeff.scatter(pairs + shift, [float(value) for _, _, value in rows],
                      marker=marker, s=20, color=color, label=label, zorder=3)
    labels = [f"{a}–{b}\n{c}–{d}" for (a, b, _), (c, d, _) in zip(even, odd)]
    coeff.set_xticks(pairs, labels)
    coeff.set(xlim=(-0.5, len(pairs)-0.5), ylim=(0.309, 0.350),
              xlabel="Length windows (even / odd)", ylabel="Coefficient slope")
    coeff.set_yticks([0.31, 0.32, 0.33, 0.34])
    legend(coeff, loc="lower right", ncol=2, columnspacing=0.6)

    intervals = list(susceptibility_slopes(counts))
    scale = np.array([s for s, _, _ in intervals], dtype=float)
    lower = np.array([float(lo) for _, lo, _ in intervals])
    upper = np.array([float(hi) for _, _, hi in intervals])
    chi.vlines(scale, lower, upper, color=TEAL, lw=2.0, zorder=3)
    for end in (lower, upper):
        chi.plot(scale, end, ls="none", marker="_", ms=8.0, mew=1.4, color=TEAL)
    chi.set_xticks(scale)
    chi.set(xlim=(scale.min()-1.2, scale.max()+1.2), xlabel=r"Starting scale $s=(1-\mu z)^{-1}$",
            ylabel="Susceptibility slope")
    chi.margins(y=0.16)
    save(fig, "data-exponent-slopes.pdf")


def main():
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 7.6,
                         "axes.labelsize": 8.0, "axes.labelcolor": INK,
                         "text.color": INK, "axes.edgecolor": SLATE, "axes.linewidth": 0.6,
                         "xtick.color": SLATE, "ytick.color": SLATE, "pdf.fonttype": 42,
                         "svg.fonttype": "none", "mathtext.fontset": "dejavusans"}):
        plot_quantiles()
        plot_escape()
        plot_residue()
        plot_renewal()
        plot_exponent_slopes()


if __name__ == "__main__":
    main()
