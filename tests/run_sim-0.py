import random
import physicell_py as pc

pc.initialize("./config/PhysiCell_settings.xml")

cancer_def = pc.find_cell_definition("cancer")

random.seed(0)
n_cells = 20
for _ in range(n_cells):
    c = pc.create_cell(cancer_def)
    c.position = [random.uniform(-100, 100), random.uniform(-100, 100), 0.0]

print(f"placed {len(pc.all_cells())} cells")
print(f"dt = {pc.diffusion_dt()} min, max_time = {pc.max_time()} min")

report_every = 60.0  # minutes
next_report = 0.0

while pc.current_time() < pc.max_time():
    pc.run_simulation_step()

    if pc.current_time() >= next_report:
        n_alive = sum(1 for c in pc.all_cells() if not c.phenotype.death.dead)
        print(f"t = {pc.current_time():7.1f} min | cells = {len(pc.all_cells())} | alive = {n_alive}")
        next_report += report_every

print("done")
