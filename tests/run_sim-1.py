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
print(f"dt = {pc.diffusion_dt()} min, config max_time = {pc.max_time()} min")

# demo run: config's full max_time (7200 min at dt=0.01) is ~720k steps --
# too slow for a quick demo, so cap it here. Use pc.max_time() for a real run.
demo_max_time = 30.0  # minutes
report_every = 5.0    # minutes
next_report = 0.0

while pc.current_time() < demo_max_time:
    pc.run_simulation_step()

    if pc.current_time() >= next_report:
        n_alive = sum(1 for c in pc.all_cells() if not c.phenotype.death.dead)
        print(f"t = {pc.current_time():7.1f} min | cells = {len(pc.all_cells())} | alive = {n_alive}")
        next_report += report_every

print("done")
