"""Runs the pdac_serpin_niche model -- same PhysiMeSS pattern as
physimess.py, but loading a pre-generated initial condition instead of
placing cells by hand here.

Run user_projects/pdac_serpin_niche/generate_config.py then generate_ics.py
first (see that project's own docstrings for the biology this layout is
based on) -- they produce config/PhysiCell_settings.xml and config/cells.csv
respectively. This script just loads that CSV and runs the model forward,
the same way any PhysiCell project's own main.cpp would.

Difference from physimess.py's own manual fibre-placement loop:
load_cells_from_pugixml() (config's own <initial_conditions>, already
pointed at cells.csv) creates every cell/fibre from the CSV's
x,y,z,type columns in one call, for every type at once -- but the CSV only
encodes position and type, not a fibre's length/radius/orientation (those
live in custom_data, applied by assign_fibre_orientation()). So exactly
like custom.cpp's own setup_tissue() does for a CSV-loaded scenario, every
loaded fibre still needs assign_fibre_orientation() called on it
individually, after loading.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import physicellpy as pc

# Same CWD requirement seen with villagers_zombies.py/physimess.py --
# PhysiCell resolves the config's own relative <folder> paths against the
# process's working directory, not the config file's location.
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "../user_projects/pdac_serpin_niche"))

pc.initialize("config/PhysiCell_settings.xml")

# Wire every registered CellDefinition up for PhysiMeSS before loading any
# cells -- instantiate_cell is read once, at create_cell() time, and
# load_cells_from_pugixml() below calls create_cell() internally for every
# row in cells.csv.
pc.setup_physimess_cell_definition(pc.cell_defaults, is_fibre=False)
for cd_name in pc.cell_type_names():
    cd = pc.find_cell_definition(cd_name)
    pc.setup_physimess_cell_definition(cd, is_fibre=pc.is_fibre(cd))

pc.load_cells_from_pugixml()

# CSV rows only carry position/type -- give every loaded fibre its own
# length/radius/orientation from custom_data, matching
# sample_projects/physimess/custom_modules/custom.cpp's own
# "isFibreFromFile" branch in setup_tissue().
n_fibres_before = 0
for c in pc.all_cells():
    if pc.is_fibre(c):
        c.assign_fibre_orientation()
        n_fibres_before += 1
pc.remove_physimess_out_of_bounds_fibres()

all_cells = pc.all_cells()
n_fibres_after = sum(1 for c in all_cells if pc.is_fibre(c))
print(f"loaded {len(all_cells)} agents from config/cells.csv "
      f"({n_fibres_after} fibres, {len(all_cells) - n_fibres_after} cells); "
      f"{n_fibres_before - n_fibres_after} fibre(s) removed as out-of-bounds")

folder = pc.config_folder()
pc.svg_options.length_bar = 100
pc.save_svg(f"{folder}/initial.svg")
pc.save_svg_legend(f"{folder}/legend.svg")

demo_max_time = pc.max_time()
report_every = 60.0
next_report = 0.0
output_index = 0

while pc.current_time() < demo_max_time:
    # Matches main.cpp's own call order: physimess_mechanics() before
    # run_simulation_step(), both driven every diffusion step.
    pc.physimess_mechanics(pc.mechanics_dt())
    pc.run_simulation_step()

    if pc.current_time() >= next_report:
        n = len(pc.all_cells())
        print(f"t = {pc.current_time():7.1f} min | agents = {n}")
        pc.save_svg(f"{folder}/snapshot{output_index:08d}.svg")
        output_index += 1
        next_report += report_every

print(f"done -- wrote {output_index} snapshot(s) to {folder}/")
