"""Standalone physicellpy test: burns through the microenvironment's
initial-condition transient (diffusion + cell secretion/uptake, no
mechanics or cell cycle) before starting the real simulation loop -- the
Python translation of this C++ helper:

    void run_biotransport( double t_max )
    {
        std::cout << "working on initial conditions .. " << std::endl;
        double t = 0.0;
        for( int i=0 ; i < (*all_cells).size() ; i++ )
        {
            Cell* pCell = (*all_cells)[i];
            pCell->set_total_volume( pCell->phenotype.volume.total );
            pCell->set_internal_uptake_constants( diffusion_dt );
        }
        while( t < t_max )
        {
            microenvironment.simulate_diffusion_decay( diffusion_dt );
            #pragma omp parallel for
            for( int i=0 ; i < (*all_cells).size() ; i++ )
                (*all_cells)[i]->phenotype.secretion.advance(
                    (*all_cells)[i], (*all_cells)[i]->phenotype, diffusion_dt );
            t += diffusion_dt;
        }
    }

Uses a copy of villagers_zombies's own config (user_projects/vz_pre_diffuse,
a separate project so this test's own <user_parameters> addition and
output/ don't collide with that project's) -- villager secretes "quorum
factor" at rate 10/min, so the field actually changes during conditioning,
not a silent no-op.

This required 3 new physicellpy bindings that didn't exist yet, added
alongside this script:
  - Cell.set_internal_uptake_constants(dt) -- inherited from Basic_Agent,
    wasn't bound at all.
  - Secretion.advance(cell, phenotype, dt) -- was bound directly to
    &Secretion::advance, whose real signature takes a Basic_Agent*
    (Cell's C++ base class, not registered as a pybind class of its own),
    so calling it with an actual Cell object raised a TypeError; now
    wrapped in a lambda that upcasts in C++, never crossing pybind's type
    system.
  - Microenvironment.simulate_diffusion_decay(dt) -- previously only
    reachable as a hardcoded step inside run_simulation_step(), which
    also runs mechanics/phenotype -- too much for a conditioning-only
    loop.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import physicellpy as pc
from geom_ics_2D import create_random_annulus

# Same CWD requirement as every other tests/ script -- PhysiCell resolves
# the config's own relative <folder> paths against the process's working
# directory, not the config file's location.
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "../user_projects/vz_pre_diffuse"))

pc.initialize("config/PhysiCell_settings.xml")

villager_def = pc.find_cell_definition("villager")
create_random_annulus(villager_def, 0, 0, 0, 400, 200, z=0.0)

zombie_def = pc.find_cell_definition("zombie")
create_random_annulus(zombie_def, 0, 0, 0, 400, 10, z=0.0)

print(f"placed {len(pc.all_cells())} cells")


def run_biotransport(t_max):
    """Direct translation of the C++ function of the same name: advances
    diffusion/decay and per-cell secretion/uptake only (no mechanics, no
    cell cycle) for t_max minutes, letting the substrate fields settle
    out of their flat initial condition before the real simulation
    starts."""
    print("working on initial conditions .. ")
    dt = pc.diffusion_dt()
    all_cells = pc.all_cells()
    for cell in all_cells:
        cell.set_total_volume(cell.phenotype.volume.total)
        cell.set_internal_uptake_constants(dt)

    t = 0.0
    while t < t_max:
        pc.microenvironment.simulate_diffusion_decay(dt)
        # The C++ original parallelizes this loop with #pragma omp
        # parallel for -- not reproduced here (would need per-cell GIL
        # juggling for no real benefit; this loop's cost is the diffusion
        # solve above, not the per-cell secretion update).
        for cell in all_cells:
            cell.phenotype.secretion.advance(cell, cell.phenotype, dt)
        t += dt


before = pc.microenvironment.substrate_field("quorum factor").mean()

duration = pc.parameters.doubles("duration_of_uE_conditioning")
run_biotransport(duration)

after = pc.microenvironment.substrate_field("quorum factor").mean()
print(f"conditioned for {duration:g} min: mean quorum factor {before:.4g} -> {after:.4g}")

folder = pc.config_folder()
pc.svg_options.length_bar = 200
pc.save_svg(f"{folder}/initial.svg")
pc.save_svg_legend(f"{folder}/legend.svg")

demo_max_time = 60.0
report_every = 20.0
next_report = 0.0
output_index = 0

while pc.current_time() < demo_max_time:
    pc.run_simulation_step()

    if pc.current_time() >= next_report:
        n = len(pc.all_cells())
        print(f"t = {pc.current_time():7.1f} min | agents = {n}")
        pc.save_svg(f"{folder}/snapshot{output_index:08d}.svg")
        output_index += 1
        next_report += report_every

print(f"done -- wrote {output_index} snapshot(s) to {folder}/")
