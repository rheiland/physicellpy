import physicellpy as pc
import random
from geom_ics_2D import create_hex_annulus, create_random_annulus
from run_isolated import DONE_MARKER

random.seed(0)
pc.initialize("./config/cancer_immune_4core.xml")

#         <cell_definition name="cancer" ID="0">
#         <cell_definition name="macrophage" ID="1">
#         <cell_definition name="M1 macrophage" ID="2">
#         <cell_definition name="effector T cell" ID="3">

cancer_def = pc.find_cell_definition("cancer")
cells = create_hex_annulus(cancer_def, 0, 0, 0, 200, spacing=1.0, z=0.0, cell_radius=None)

mac_def = pc.find_cell_definition("macrophage")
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