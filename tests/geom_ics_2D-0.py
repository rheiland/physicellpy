"""hex_annulus.py - place cells in a 2D hexagonally-packed annulus.

Algorithm ported from tests/ics_tab.py's hex_pts_annulus() (PhysiCell
Studio's ICs tab): a hex grid -- row spacing cell_radius*sqrt(3), alternate
rows offset by cell_radius -- filtered to points whose distance from
(x0, y0) falls in [r1, r2].

hex_annulus_positions() is pure Python with no physicell_py dependency, so
it's independently testable/reusable (e.g. to sanity-check point counts or
plot the layout before ever calling pc.initialize()). create_hex_annulus()
is the physicell_py-specific wrapper that actually places cells there.
"""
import math

import physicell_py as pc

# 4/3 * pi, matching core/PhysiCell_phenotype.cpp's Geometry::update_radius
# exactly (same literal, not just the same formula) -- radius = (volume /
# four_thirds_pi) ** (1/3). Used to derive a cell definition's actual
# configured radius from phenotype.volume.total when no explicit
# cell_radius is given, so packing spacing matches the cells being placed
# instead of an arbitrary guess.
FOUR_THIRDS_PI = 4.188790204786391


def hex_annulus_positions(x0, y0, r1, r2, cell_radius, spacing=1.0):
    """Compute hex-packed (x, y) positions within an annulus.

    x0, y0: annulus center
    r1, r2: inner/outer radii (r1 may be 0 for a filled disc; r2 > r1)
    cell_radius: packing radius -- circles of this radius, spaced
        2*cell_radius apart within a row and cell_radius*sqrt(3) between
        rows, tile the plane without overlapping
    spacing: multiplier on the spacings above (>1 adds gaps between cells,
        <1 packs them closer -- and eventually overlapping)
    """
    if r2 <= r1:
        raise ValueError(f"r2 ({r2}) must be greater than r1 ({r1})")
    if r1 < 0:
        raise ValueError(f"r1 ({r1}) must be >= 0")

    x_spacing = 2.0 * cell_radius * spacing
    y_spacing = cell_radius * math.sqrt(3.0) * spacing

    positions = []
    row = 0
    y = -r2
    while y <= r2:
        row += 1
        x_offset = (row % 2) * cell_radius
        x = -r2
        while x <= r2:
            xo = x + x_offset
            dist = math.hypot(xo, y)
            if r1 <= dist <= r2:
                positions.append((x0 + xo, y0 + y))
            x += x_spacing
        y += y_spacing

    return positions


def create_hex_annulus(cell_definition, x0, y0, r1, r2, spacing=1.0, z=0.0, cell_radius=None):
    """Create cells in a hex-packed annulus. Requires pc.initialize() to
    have already been called (cell_definition must already exist).

    cell_definition: a pc.CellDefinition, e.g. pc.find_cell_definition("cancer")
    x0, y0, r1, r2, spacing: see hex_annulus_positions()
    z: z-coordinate for every placed cell (this is a 2D packing)
    cell_radius: override the packing radius; defaults to cell_definition's
        actual configured radius, derived from phenotype.volume.total (see
        FOUR_THIRDS_PI above) rather than an arbitrary guess -- a cell type
        configured with a different volume than PhysiCell's ~8.41 micron
        default would otherwise get packed with the wrong spacing and end
        up overlapping or needlessly sparse.

    Returns the list of created Cell objects.
    """
    if cell_radius is None:
        cell_radius = (cell_definition.phenotype.volume.total / FOUR_THIRDS_PI) ** (1.0 / 3.0)

    cells = []
    for x, y in hex_annulus_positions(x0, y0, r1, r2, cell_radius, spacing):
        c = pc.create_cell(cell_definition)
        c.position = [x, y, z]
        cells.append(c)
    return cells
