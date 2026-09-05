import random
import physicellpy as pc
from geom_ics_2D import create_hex_annulus, create_random_annulus
from run_isolated import DONE_MARKER

# pc.initialize("./config/PhysiCell_settings.xml")
# pc.initialize("./config/cancer_immune.xml")
pc.initialize("./config/cancer_immune_4core.xml")

# (venv_3.15_pybind11) (base) M1P~/git/physicellpy/tests$ grep "<cell_def" config/cancer_immune.xml 
#         <cell_definition name="cancer" ID="0">
#         <cell_definition name="macrophage" ID="1">
#         <cell_definition name="M1 macrophage" ID="2">
#         <cell_definition name="effector T cell" ID="3">

cancer_def = pc.find_cell_definition("cancer")

random.seed(0)
# n_cells = 20
# for _ in range(n_cells):
#     c = pc.create_cell(cancer_def)
#     c.position = [random.uniform(-100, 100), random.uniform(-100, 100), 0.0]

# hex_annulus_positions(x0, y0, r1, r2, cell_radius, spacing=1.0):
cells = create_hex_annulus(cancer_def, 0, 0, 0, 200, spacing=1.0, z=0.0, cell_radius=None)

mac_def = pc.find_cell_definition("macrophage")
# def create_random_annulus(cell_definition, x0, y0, r1, r2, n, z=0.0, rng=None):
cells = create_random_annulus(mac_def, 0, 0, 250, 300, 100, z=0.0, rng=None)

eff_t_def = pc.find_cell_definition("effector T cell")
cells = create_random_annulus(eff_t_def, 0, 0, 250, 300, 10, z=0.0, rng=None)

print(f"placed {len(pc.all_cells())} cells")
print(f"dt = {pc.diffusion_dt()} min, config max_time = {pc.max_time()} min")

folder = pc.config_folder()
pc.svg_options.length_bar = 200

pc.save_svg(f"{folder}/initial.svg")
pc.save_svg_legend(f"{folder}/legend.svg")
pc.save_multicellds(f"{folder}/initial")

# demo run: config's full max_time (7200 min at dt=0.01) is ~720k steps --
# too slow for a quick demo, so cap it here. Use pc.max_time() for a real run.
demo_max_time = 1440.0  # minutes
report_every = 30.0    # minutes
next_report = 0.0
output_index = 0

while pc.current_time() < demo_max_time:
    pc.run_simulation_step()

    if pc.current_time() >= next_report:
        n_alive = sum(1 for c in pc.all_cells() if not c.phenotype.death.dead)
        print(f"t = {pc.current_time():7.1f} min | cells = {len(pc.all_cells())} | alive = {n_alive}")

        pc.save_svg(f"{folder}/snapshot{output_index:08d}.svg")
        pc.save_multicellds(f"{folder}/output{output_index:08d}")
        output_index += 1
        next_report += report_every

print(f"done -- wrote {output_index} snapshot(s) to {folder}/")
print(DONE_MARKER)