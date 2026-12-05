"""Two vector views of the same thirteen-port cut in a honeycomb cylinder."""

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import FancyArrowPatch, Polygon


WIDTH = 13
INK = "#203B46"
TEAL = "#007C80"
COPPER = "#A94C33"


def _cylinder(ax, cx, summed):
    radius, depth, vertical = 1.02, 0.160, 0.295
    cy, end = 0.601, 1.24

    def project(angle, height):
        return np.stack((cx + radius*np.sin(angle),
                         cy + vertical*height - depth*np.cos(angle)), axis=-1)

    def point(u, h):
        return project(2*np.pi*u/WIDTH, h)

    front = np.linspace(-np.pi/2, np.pi/2, 101)
    back = np.linspace(np.pi/2, 3*np.pi/2, 101)
    # A translucent-looking section reveals the port marks on the far side.
    outline = np.vstack((project(back, end), project(front, -end)))
    ax.add_patch(Polygon(outline, closed=True, facecolor="#F5F9F8",
                         edgecolor="none", zorder=0))
    for h in (-end, end):
        for arc, color, pattern in ((front, "#849E9D", "-"),
                                    (back, "#ADBEBC", (0, (1.0, 2.4)))):
            xy = project(arc, h)
            ax.plot(*xy.T, color=color, ls=pattern, lw=0.55,
                    solid_capstyle="round", zorder=1)
    for side in (-radius, radius):
        ax.plot([cx+side]*2, [cy-vertical*end, cy+vertical*end],
                color="#A6BAB7", lw=0.55, zorder=1)

    # Coordinates are in port spacings and honeycomb edge lengths. The
    # central bond crosses the cut at its midpoint h=0. Connect the two
    # zigzag rows to their respective upper and lower continuation bonds.
    lattice = []
    for i in range(WIDTH):
        edges = [((i, -0.5), (i, 0.5))]
        for sign in (-1, 1):
            for side in (-0.5, 0.5):
                edges.append(((i, sign*0.5), (i+side, sign)))
            edges.append(((i+0.5, sign), (i+0.5, sign*end)))
        for (u1, h1), (u2, h2) in edges:
            u = np.linspace(u1, u2, 13)
            h = np.linspace(h1, h2, 13)
            # Only the front lattice is inked. The far arc of the cut
            # stays visible, so that all thirteen port positions can be read.
            visible = np.cos(2*np.pi*u/WIDTH) >= -1e-10
            if np.count_nonzero(visible) > 1:
                lattice.append(point(u[visible], h[visible]))
    ax.add_collection(LineCollection(lattice, colors="#BCD0CD", linewidths=0.55,
                                     capstyle="round", zorder=1))

    for arc, color, pattern in ((back, "#82A4A3", (0, (1.3, 2.2))),
                                (front, "#627F7D", "-")):
        ax.plot(*project(arc, 0).T, color=color, lw=0.75, ls=pattern,
                solid_capstyle="round", zorder=2)

    # All thirteen dots have the same weight on the summed cut. They are
    # terms of the insertion sum rather than simultaneously starting walks.
    ports = point(np.arange(WIDTH), 0)
    ax.scatter(*ports.T, s=16 if summed else 10.5,
               facecolor=TEAL if summed else "#F9FBFA",
               edgecolor="white" if summed else "#90A8A5",
               linewidth=0.58, zorder=3)

    if not summed:
        fixed = 2
        x, y = point(fixed, 0)
        for sign, word in ((1, "up"), (-1, "down")):
            tip = point(fixed, sign*0.5)
            ax.add_patch(FancyArrowPatch((x, y), tip, arrowstyle="-|>",
                                         color=COPPER, mutation_scale=6.0,
                                         lw=1.18, shrinkA=0, shrinkB=0, zorder=5))
            # Thin leaders label the tip of each half-edge outside the mesh.
            lab_x = cx + 1.14
            lab_y = y + sign*0.235
            ax.plot([tip[0]+0.028, lab_x-0.09, lab_x-0.03],
                    [tip[1]+sign*0.02, lab_y, lab_y],
                    color="#BA8B7C", lw=0.52, zorder=4)
            ax.text(lab_x, lab_y, word, ha="left", va="center", fontsize=7.1,
                    color="#89412E", zorder=6)
        ax.scatter(x, y, s=23, facecolor=COPPER, edgecolor="white",
                   linewidth=0.7, zorder=6)


def draw_rims(ax):
    """Use the whole axis for two equal-size cylinder diagrams, left to right."""
    ax.set_xlim(0, 6.45)
    ax.set_ylim(0, 1.52)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()

    for cx, summed, title, reading in (
            (1.59, True, "Sum over all 13 ports", r"One tag, $z\to i\infty$"),
            (4.55, False, "One prescribed midpoint",
             r"Two-tag fusion, $(z,w)=(-3\pi/8,0)$")):
        _cylinder(ax, cx, summed)
        ax.text(cx, 1.426, title, ha="center", va="center",
                fontsize=8.5, fontweight="semibold", color=INK)
        ax.text(cx, 1.226, reading, ha="center", va="center",
                fontsize=7.4, color="#4D6468")
