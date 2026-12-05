"""Draw the tagged amplitude and its two physical readings at width 13.

From the repository root: python paper/figures/tagged_source.py
The phase layer is sampled on a fine grid. All contours and marks are vector paths.
"""

import os
from pathlib import Path
import sys
import tempfile

_cache = tempfile.TemporaryDirectory(prefix="honeycomb-tag-mpl-")
os.environ.setdefault("MPLCONFIGDIR", _cache.name)
os.environ.setdefault("XDG_CACHE_HOME", _cache.name)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib import patheffects
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from checks.tagged_polynomial import real_shifts, tag_polynomial, tag_roots
from tag_rim import draw_rims


INK = "#203B46"
SOFT = "#49636B"
# Each endpoint is the same teal. A positive real value is warm ochre.
PHASE = LinearSegmentedColormap.from_list("tag_phase", [
    "#377D82", "#47668B", "#6A5888", "#B27287", "#F2C68B",
    "#C1AB6F", "#81A480", "#539580", "#377D82"
], N=1024)
META = {"Title": "From the summed current to a single midpoint",
        "Author": "", "Creator": "honeycomb-counting", "CreationDate": None, "ModDate": None}


def panel_heading(fig, letter, title, y):
    fig.text(.039, y, letter, size=10.4, color="#00787B", weight="bold", va="center")
    fig.text(.081, y, title, size=11.2, color=INK, weight="semibold", va="center")


def phase_plane(fig):
    ax = fig.add_axes([.100, .416, .855, .468])
    roots = tag_roots()
    xlim = (-5*np.pi/8, 5*np.pi/8)
    ylim = (-.95, 1.02)
    # Sample cell centres for the raster. Contours use the same point data.
    nx, ny = 1600, 800
    x_edges = np.linspace(*xlim, nx + 1)
    y_edges = np.linspace(*ylim, ny + 1)
    x = (x_edges[:-1] + x_edges[1:])/2
    y = (y_edges[:-1] + y_edges[1:])/2
    z = x[None, :] + 1j*y[:, None]
    amplitude = tag_polynomial(z, roots) / tag_polynomial(0, roots)
    phase = np.angle(amplitude)
    strength = np.log10(np.abs(amplitude))
    ax.imshow(phase, extent=(*xlim, *ylim), origin="lower", cmap=PHASE,
              vmin=-np.pi, vmax=np.pi, interpolation="none", aspect="auto")
    # A thin light halo keeps an isoline legible across every phase colour.
    levels = np.arange(-8, 3)
    for color, width, opacity in (("white", 1.05, .34), ("#243B49", .41, .65)):
        ax.contour(x, y, strength, levels=levels, colors=[color], linewidths=width,
                   alpha=opacity, linestyles="solid")
    ax.axhline(0, color=INK, ls=(0, (2, 3)), alpha=.44, lw=.5)
    for real in (-np.pi/2, np.pi/2):
        ax.scatter(np.full(roots.size, real), roots, s=12.4, facecolor="white",
                   edgecolor="#203846", linewidth=.55, zorder=4)
    shifts = real_shifts()
    ax.scatter(shifts, np.zeros_like(shifts), marker="D", s=18,
               facecolor="#112830", edgecolor="white", linewidth=.60, zorder=5)

    # This arrow is on the imaginary axis, the ray used for the leading coefficient.
    halo = [patheffects.withStroke(linewidth=2.15, foreground="#FFF4DE", alpha=.94)]
    ann = ax.annotate("", xy=(0, .973), xytext=(0, .54),
                      arrowprops={"arrowstyle": "-|>", "lw": 1.1,
                                  "mutation_scale": 9.5, "color": INK})
    ann.arrow_patch.set_path_effects(halo)
    ax.text(.057, .76, r"$z\to i\infty$", fontsize=8.6, color=INK,
            va="center", path_effects=halo)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xticks(np.arange(-2, 3)*np.pi/4,
                  [r"$-\pi/2$", r"$-\pi/4$", "0", r"$\pi/4$", r"$\pi/2$"])
    ax.set_yticks([-.75, -.5, -.25, 0, .25, .5, .75, 1.0],
                  ["−0.75", "−0.5", "−0.25", "0", "0.25", "0.5", "0.75", "1"])
    ax.set_xlabel(r"$\mathrm{Re}\,z$", labelpad=1.2)
    ax.set_ylabel(r"$\mathrm{Im}\,z$", labelpad=2)
    ax.tick_params(length=2.5, width=.6, pad=2.6)
    for spine in ax.spines.values():
        spine.set_color("#6C8184")
        spine.set_linewidth(.55)


def keys(fig):
    # Phase and mark keys share a single reading line above the plot.
    fig.text(.101, .919, "Phase", size=7.2, color=SOFT, va="center")
    phase_bar = fig.add_axes([.166, .913, .160, .012])
    strip = np.linspace(-np.pi, np.pi, 512)
    phase_bar.imshow(strip[None, :], aspect="auto", extent=(-np.pi, np.pi, 0, 1),
                     interpolation="none", cmap=PHASE, vmin=-np.pi, vmax=np.pi)
    phase_bar.set_xticks([])
    phase_bar.set_yticks([])
    for spine in phase_bar.spines.values():
        spine.set_visible(False)
    for coord, label in ((.166, r"$-\pi$"), (.246, "0"), (.326, r"$\pi$")):
        fig.text(coord, .908, label, ha="center", va="top", color=SOFT, size=6.3)
    marks = fig.add_axes([.380, .900, .57, .037])
    marks.set(xlim=(0, 1), ylim=(0, 1))
    marks.set_axis_off()
    for key, pos, label in (("o", .025, "zero"), ("D", .260, "real shift")):
        marks.scatter(pos, .5, marker=key, s=15,
                      facecolor="white" if key == "o" else "#112830",
                      edgecolor=INK, linewidth=.7)
        marks.text(pos+.037, .5, label, va="center", size=7.1, color=INK)
    marks.plot([.59, .65], [.5, .5], lw=.7, color=INK)
    marks.text(.68, .5, "constant modulus", va="center", size=7.1, color=INK)


def main():
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 7.7,
                         "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": SOFT, "ytick.color": SOFT,
                         "pdf.fonttype": 42, "mathtext.fontset": "dejavusans"}):
        fig = plt.figure(figsize=(6.45, 5.55), facecolor="white")
        panel_heading(fig, "a", "The one-tag amplitude", .971)
        fig.text(.956, .971, r"$J(z)/J(0)\quad N=13$", ha="right", va="center",
                 fontsize=9.1, color=SOFT)
        phase_plane(fig)
        keys(fig)
        panel_heading(fig, "b", "Reading the source on the cylinder", .293)
        rim_axes = fig.add_axes([.012, .004, .976, .265])
        draw_rims(rim_axes)
        output = HERE / "tagged-source.pdf"
        fig.savefig(output, metadata=META, facecolor="white")
        plt.close(fig)
        print(output.name)


if __name__ == "__main__":
    main()
