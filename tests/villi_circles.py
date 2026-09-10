"""
villi_circles.py

Generates a 2D image of two finger-like "villi" projections, each filled
with a hexagonally close-packed arrangement of circles of equal radius.

Each villus is modeled as a tapered stadium shape: the width narrows
linearly from a wide base to a narrower tip, capped with a semicircle
sized to the tip width. Circle centers are generated on a hex grid and
kept only if the entire circle fits inside the villus outline.

Usage:
    python villi_circles.py

Adjust the parameters in the CONFIG section below to change villus size,
taper, spacing, circle radius, or packing density.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.path import Path
import matplotlib.patches as mpatches


# ----------------------------- CONFIG -----------------------------
BASE_WIDTH = 55.0          # width of the villus at its base (bottom)
TIP_WIDTH = 22.0           # width of the villus at the top of the straight
                           # section, just before the rounded tip cap
VILLUS_LENGTH = 140.0      # length of the straight (tapered) part
CIRCLE_RADIUS = 3.0        # radius of every packed circle
PACKING_GAP = 0.4          # small gap between neighboring circles
BOUNDARY_MARGIN = 1.0      # inset from villus wall so circles don't poke through
VILLUS_SEPARATION = 70.0   # center-to-center distance between the two villi
BASE_Y = 0.0               # y-coordinate of the villus base (bottom)
# --------------------------------------------------------------------


def half_width_at(y, base_y, length, base_width, tip_width):
    """
    Half-width of the tapered stalk at height y, linearly interpolated
    between base_width (at base_y) and tip_width (at base_y + length).
    Clamped to the stalk's y-range.
    """
    t = np.clip((y - base_y) / length, 0.0, 1.0)
    width = base_width + t * (tip_width - base_width)
    return width / 2.0


def make_villus_path(cx, base_y, base_width, tip_width, length, n_arc_pts=60):
    """
    Build a matplotlib Path describing a tapered villus outline: a
    trapezoid (wide at the base, narrow at the top) capped by a
    semicircle sized to the tip width.

    cx          : x-coordinate of the villus centerline
    base_y      : y-coordinate of the villus base
    base_width  : width at the base (bottom)
    tip_width   : width at the top of the tapered section (cap diameter)
    length      : length of the tapered section (not counting the cap)
    """
    half_base = base_width / 2.0
    half_tip = tip_width / 2.0
    tip_y = base_y + length
    tip_center = (cx, tip_y)

    # Semicircle arc across the top, from the right shoulder to the left
    # shoulder, going over the top (angles from 0 to 180 degrees).
    angles = np.linspace(0.0, np.pi, n_arc_pts)
    arc_x = tip_center[0] + half_tip * np.cos(angles)
    arc_y = tip_center[1] + half_tip * np.sin(angles)

    # Full outline: bottom-right -> up tapered right side -> arc over tip
    # -> down tapered left side -> close at bottom-left.
    verts = []
    verts.append((cx + half_base, base_y))   # bottom-right
    verts.append((cx + half_tip, tip_y))     # top-right (start of arc)
    for x, y in zip(arc_x, arc_y):
        verts.append((x, y))
    verts.append((cx - half_base, base_y))   # bottom-left
    verts.append((cx + half_base, base_y))   # close back to start

    codes = [Path.MOVETO] + [Path.LINETO] * (len(verts) - 1)
    return Path(verts, codes)


def signed_distance_inside(cx, base_y, base_width, tip_width, length, px, py):
    """
    Returns (inside, clearance) for point (px, py) relative to the
    tapered villus shape, where clearance is the (approximate) distance
    to the nearest wall. Used to test whether a circle of a given radius
    fits fully inside.
    """
    tip_y = base_y + length

    if py <= tip_y:
        half_w = half_width_at(py, base_y, length, base_width, tip_width)
        clearance = half_w - abs(px - cx)
        inside = clearance > 0 and py >= base_y
        return inside, clearance
    else:
        half_tip = tip_width / 2.0
        dist_to_tip = np.hypot(px - cx, py - tip_y)
        clearance = half_tip - dist_to_tip
        inside = clearance > 0
        return inside, clearance


def pack_circles_in_villus(cx, base_y, base_width, tip_width, length,
                            radius, gap, margin):
    """
    Generate hexagonally packed circle centers that fit fully inside the
    tapered villus shape (trapezoid + semicircular tip).
    """
    spacing = 2 * radius + gap          # center-to-center horizontal spacing
    row_height = spacing * np.sqrt(3) / 2.0

    half_tip = tip_width / 2.0
    top_y = base_y + length + half_tip  # topmost possible point of the villus
    max_half_w = max(base_width, tip_width) / 2.0

    centers = []
    row = 0
    y = base_y + radius + margin
    while y <= top_y - radius - margin:
        # Local half-width at this row (use the stalk taper below the cap,
        # or the tip radius geometry above it — the x-scan just needs an
        # upper bound, the per-point test below does the real work).
        if y <= base_y + length:
            local_half_w = half_width_at(y, base_y, length, base_width, tip_width)
        else:
            local_half_w = half_tip

        x_offset = (spacing / 2.0) if (row % 2 == 1) else 0.0
        x = cx - max_half_w + radius + margin + x_offset
        x_limit = cx + max_half_w - radius - margin
        while x <= x_limit + 1e-9:
            inside, clearance = signed_distance_inside(
                cx, base_y, base_width, tip_width, length, x, y
            )
            if inside and clearance >= radius + margin:
                centers.append((x, y))
            x += spacing
        y += row_height
        row += 1

    return centers


def draw_villi():
    fig, ax = plt.subplots(figsize=(8, 8))

    villus_centers_x = [-VILLUS_SEPARATION / 2.0, VILLUS_SEPARATION / 2.0]
    colors = ["#c96f6f", "#6f96c9"]  # outline colors, one per villus
    fill_colors = ["#f2b8b8", "#b8cdf2"]  # circle fill colors, one per villus

    for cx, outline_color, fill_color in zip(
        villus_centers_x, colors, fill_colors
    ):
        # Draw villus outline
        path = make_villus_path(cx, BASE_Y, BASE_WIDTH, TIP_WIDTH, VILLUS_LENGTH)
        patch = mpatches.PathPatch(
            path, facecolor="none", edgecolor=outline_color, linewidth=2.5
        )
        ax.add_patch(patch)

        # Pack and draw circles
        centers = pack_circles_in_villus(
            cx,
            BASE_Y,
            BASE_WIDTH,
            TIP_WIDTH,
            VILLUS_LENGTH,
            CIRCLE_RADIUS,
            PACKING_GAP,
            BOUNDARY_MARGIN,
        )
        for (x, y) in centers:
            circ = Circle(
                (x, y),
                CIRCLE_RADIUS,
                facecolor=fill_color,
                edgecolor="black",
                linewidth=0.5,
            )
            ax.add_patch(circ)

        print(f"Villus at x={cx}: packed {len(centers)} circles")

    max_half_w = max(BASE_WIDTH, TIP_WIDTH) / 2.0
    ax.set_xlim(
        -VILLUS_SEPARATION / 2.0 - max_half_w - 10,
        VILLUS_SEPARATION / 2.0 + max_half_w + 10,
    )
    ax.set_ylim(BASE_Y - 10, BASE_Y + VILLUS_LENGTH + TIP_WIDTH / 2.0 + 10)
    ax.set_aspect("equal")
    ax.set_title("Two Asymmetric Villi (Wide Base) Filled with Equal-Radius Circles")
    ax.axis("off")

    plt.tight_layout()
    plt.savefig("villi_circles.png", dpi=200)
    print("Saved figure to villi_circles.png")
    plt.close(fig)


if __name__ == "__main__":
    draw_villi()
