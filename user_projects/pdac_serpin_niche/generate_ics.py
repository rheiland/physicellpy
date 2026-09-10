"""Generates initial cell positions for the pdac_serpin_niche project --
config/cells.csv plus an SVG for visual sanity-checking -- reflecting the
spatial relationships described in a Nature paper on Serpin-expressing
(Serpine1/Serpinb2) PDAC subclones:

  - a RARE subclone of PDAC cells (cancer_serpin_pos) forms a spatially
    localized niche within a larger Serpin-negative tumor mass -- "rare
    SERPINB2- and SERPINE1-expressing PDAC subpopulations" -- not a
    tumor-wide genotype;
  - macrophages are recruited specifically to that niche via fibrin/ECM
    remodeling ("macrophages localized significantly closer to
    CK19+PAI1+ and CK19+PAI2+ tumour cells"), so they're modeled here as
    an elevated-density halo around the niche rather than uniform;
  - CD8+ T cells are locally excluded near the niche ("relatively few
    cells are sufficient to suppress CD8+ T cell accumulation within
    shared spatial niches") -- modeled here by placing intratumoral CD8
    T cells only outside the niche+macrophage-halo zone;
  - CAFs form a desmoplastic rim at the tumor-stroma margin, and
    endothelial cells are sparse (PDAC is poorly vascularized) -- both
    generic PDAC histology, not paper-specific claims;
  - fibrin/collagen ECM is modeled as actual PhysiMeSS fibre agents
    (see physimess_bindings.cpp / tests/physimess.py), denser in and
    around the niche than the surrounding stroma -- "cancer-produced
    Serpine1 and Serpinb2 remodel the ECM by promoting collagen and
    fibrin deposition," a localized effect tied to the Serpin+ cells,
    not a uniform tumor-wide density.

Run generate_config.py first to produce config/PhysiCell_settings.xml.
"""
import math
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../tests"))
import physicellpy as pc
from geom_ics_2D import hex_annulus_positions, create_random_annulus, random_annulus_positions

os.chdir(os.path.dirname(os.path.abspath(__file__)))
random.seed(0)

pc.initialize("config/PhysiCell_settings.xml")

# Wire every registered CellDefinition up for PhysiMeSS before creating any
# cells (instantiate_cell is read once, at create_cell() time) -- fibrin_ecm
# becomes a real PhysiMeSS_Fibre (rigid rod, renders as a line); every other
# type still needs this too, since fibre_agent_SVG (set for all of them)
# is what makes ordinary cells keep rendering as circles *and* fibres
# render as lines from the same coloring pass -- see tests/physimess.py.
pc.setup_physimess_cell_definition(pc.cell_defaults, is_fibre=False)
for cd_name in pc.cell_type_names():
    cd = pc.find_cell_definition(cd_name)
    pc.setup_physimess_cell_definition(cd, is_fibre=pc.is_fibre(cd))

# --- geometry ---
TUMOR_RADIUS = 250.0
NICHE_CENTER = (100.0, 80.0)   # off-center: the niche is a local subregion
                                # of the tumor, not concentric with it
NICHE_RADIUS = 70.0
HALO_OUTER_RADIUS = 140.0      # macrophage-recruitment / CD8-exclusion zone
STROMA_INNER = TUMOR_RADIUS
STROMA_OUTER = TUMOR_RADIUS + 90.0
CAF_OUTER = TUMOR_RADIUS + 70.0

# Read from the actual microenvironment rather than duplicating
# generate_config.py's DOMAIN_HALF_WIDTH as a second hardcoded number.
_Xmin, _Ymin, _Zmin, _Xmax, _Ymax, _Zmax = pc.microenvironment.bounding_box
DOMAIN_HALF_WIDTH_FOR_FIBRES = min(_Xmax - 0.0, _Ymax - 0.0) - 20.0  # margin so
    # most randomly-placed fibres survive check_out_of_bounds() rather than
    # needing remove_physimess_out_of_bounds_fibres() to discard them

cd_by_name = {name: pc.find_cell_definition(name) for name in pc.cell_type_names()}


def place(cell_def, x, y, z=0.0):
    c = pc.create_cell(cell_def)
    c.position = [x, y, z]
    return c


# --- tumor mass: hex-packed disc, partitioned into the rare Serpin+ niche
# vs. the Serpin-negative bulk by distance from NICHE_CENTER, so the two
# subclones tile the same mass with no overlap or gap ---
neg_def = cd_by_name["cancer_serpin_neg"]
pos_def = cd_by_name["cancer_serpin_pos"]
cancer_radius = (neg_def.phenotype.volume.total / (4.0 / 3.0 * math.pi)) ** (1.0 / 3.0)

n_pos = n_neg = 0
for x, y in hex_annulus_positions(0.0, 0.0, 0.0, TUMOR_RADIUS, cancer_radius):
    if math.hypot(x - NICHE_CENTER[0], y - NICHE_CENTER[1]) <= NICHE_RADIUS:
        place(pos_def, x, y)
        n_pos += 1
    else:
        place(neg_def, x, y)
        n_neg += 1

# --- fibrin/collagen ECM: dense meshwork in and around the niche (where
# Serpin+ cells remodel the ECM), sparse baseline elsewhere. Placed as
# PhysiMeSS_Fibre agents, not ordinary cells -- each needs
# assign_fibre_orientation() (reads length/radius/angle from custom_data,
# picks an orientation) and check_out_of_bounds() (re-rolls orientation if
# the fibre's endpoints would fall outside the domain) right after
# creation, matching every PhysiMeSS sample project's own setup_tissue().
fibre_def = cd_by_name["fibrin_ecm"]


def place_fibre(x, y, z=0.0):
    f = place(fibre_def, x, y, z)
    f.assign_fibre_orientation()
    f.check_out_of_bounds([x, y, z])
    return f


n_fibres_niche = n_fibres_baseline = 0
for x, y in random_annulus_positions(*NICHE_CENTER, 0.0, HALO_OUTER_RADIUS, 150):
    place_fibre(x, y)
    n_fibres_niche += 1
for x, y in random_annulus_positions(0.0, 0.0, 0.0, DOMAIN_HALF_WIDTH_FOR_FIBRES, 40):
    if math.hypot(x - NICHE_CENTER[0], y - NICHE_CENTER[1]) > HALO_OUTER_RADIUS:
        place_fibre(x, y)
        n_fibres_baseline += 1
pc.remove_physimess_out_of_bounds_fibres()

# --- macrophages: dense halo recruited to the niche, sparse baseline
# elsewhere in the stroma ---
create_random_annulus(cd_by_name["macrophage"], *NICHE_CENTER, NICHE_RADIUS, HALO_OUTER_RADIUS, 40)
create_random_annulus(cd_by_name["macrophage"], 0.0, 0.0, STROMA_INNER, STROMA_OUTER, 15)

# --- CAFs: desmoplastic rim at the tumor margin ---
create_random_annulus(cd_by_name["CAF"], 0.0, 0.0, TUMOR_RADIUS, CAF_OUTER, 90)

# --- stromal immune infiltrate: the bulk of each population sits in the
# peritumoral stroma, not inside the tumor mass ---
create_random_annulus(cd_by_name["CD8_Tcell"], 0.0, 0.0, STROMA_INNER, STROMA_OUTER, 60)
create_random_annulus(cd_by_name["CD4_Tcell"], 0.0, 0.0, STROMA_INNER, STROMA_OUTER, 40)
create_random_annulus(cd_by_name["Treg"], 0.0, 0.0, STROMA_INNER, STROMA_OUTER, 20)
create_random_annulus(cd_by_name["Bcell"], 0.0, 0.0, STROMA_INNER, STROMA_OUTER, 25)

# --- intratumoral CD8 T cells: baseline infiltration into the
# Serpin-negative bulk, explicitly absent from the niche+halo zone (the
# actual phenomenon the paper describes) ---
candidates = random_annulus_positions(0.0, 0.0, 0.0, TUMOR_RADIUS, 40)
n_intratumoral_cd8 = 0
for x, y in candidates:
    if math.hypot(x - NICHE_CENTER[0], y - NICHE_CENTER[1]) > HALO_OUTER_RADIUS:
        place(cd_by_name["CD8_Tcell"], x, y)
        n_intratumoral_cd8 += 1

# --- endothelial cells: sparse, stromal (PDAC is poorly vascularized) ---
create_random_annulus(cd_by_name["endothelial"], 0.0, 0.0, STROMA_INNER, STROMA_OUTER, 12)

# --- write cells.csv (standard PhysiCell initial_conditions CSV format) ---
# Rebuilt from pc.all_cells() rather than the `placed` list above:
# create_random_annulus() creates and places cells internally (returning
# them, which earlier code here originally discarded) -- querying the
# live simulation state directly is simpler than threading every helper's
# return value back into a shared list, and guarantees the CSV always
# matches whatever's actually in the simulation.
all_cells = pc.all_cells()
csv_path = "config/cells.csv"
with open(csv_path, "w") as f:
    f.write("x,y,z,type\n")
    for c in all_cells:
        x, y, z = c.position
        f.write(f"{x},{y},{z},{c.type_name}\n")

print(f"wrote {len(all_cells)} cells to {csv_path}")
print(f"  tumor mass: {n_neg} cancer_serpin_neg, {n_pos} cancer_serpin_pos (niche)")
print(f"  intratumoral CD8_Tcell (niche-excluded): {n_intratumoral_cd8}")
print(f"  fibrin_ecm: {n_fibres_niche} in niche+halo, {n_fibres_baseline} baseline stroma")
for name in cd_by_name:
    n = sum(1 for c in all_cells if c.type_name == name)
    print(f"  {name}: {n}")

# --- visual sanity check ---
folder = pc.config_folder()
pc.svg_options.length_bar = 100
pc.save_svg(f"{folder}/initial_conditions.svg", cell_coloring="by_number")
pc.save_svg_legend(f"{folder}/legend.svg", cell_coloring="by_number")
print(f"saved {folder}/initial_conditions.svg (+ legend.svg) for visual inspection")
