"""
Python port of the update_phenotype pattern from
PhysiCell-development/sample_projects/heterogeneity/custom_modules/custom.cpp:

    pCD->functions.update_phenotype = tumor_cell_phenotype_with_oncoprotein;

    void tumor_cell_phenotype_with_oncoprotein( Cell* pCell, Phenotype& phenotype, double dt )
    {
        update_cell_and_death_parameters_O2_based(pCell, phenotype, dt);
        if( get_single_signal(pCell, "dead") > 0.5 )
        {
            pCell->functions.update_phenotype = NULL;
            return;
        }
        double cycle_rate = get_single_behavior(pCell, "cycle entry");
        cycle_rate *= get_single_signal(pCell, "custom:oncoprotein");
        set_single_behavior(pCell, "cycle entry", cycle_rate);
    }

Now a direct, faithful port: get_single_signal/get_single_behavior/
set_single_behavior/update_cell_and_death_parameters_O2_based are all bound
in physicellpy (rebuild before running this), so the Python callback below
does exactly what the C++ one does, name-for-name.

Registration order matters: the C++ project sets
pCD->functions.update_phenotype in create_cell_types(), which always runs
BEFORE setup_tissue(). create_cell() only copies a definition's hook onto a
newly created cell if the hook was already registered at creation time, so
tumor_def.set_update_phenotype(...) has to happen before setup_tissue(pc)
places any cells here too -- registering it after would silently miss every
cell already created.
"""
import physicellpy as pc
from heterogeneity_setup_tissue import setup_tissue

pc.initialize("../PhysiCell-development/sample_projects/heterogeneity/config/PhysiCell_settings.xml")

tumor_def = pc.find_cell_definition("cancer cell")

# custom.cpp's create_cell_types() sets these on pCD->parameters before
# setup_tissue() ever runs -- required so update_cell_and_death_parameters_O2_based's
# O2 multiplier is computed against this project's actual O2 level (~38) rather
# than PhysiCell's generic normoxic default (160), which otherwise suppresses
# proliferation to a small fraction of the intended rate.
tumor_def.parameters.o2_proliferation_saturation = 38
tumor_def.parameters.o2_reference = 38

def tumor_cell_phenotype_with_oncoprotein(cell, phenotype, dt):
    pc.update_cell_and_death_parameters_O2_based(cell, phenotype, dt)

    if pc.get_single_signal(cell, "dead") > 0.5:
        cell.clear_update_phenotype()
        return

    cycle_rate = pc.get_single_behavior(cell, "cycle entry")
    cycle_rate *= pc.get_single_signal(cell, "custom:oncoprotein")
    pc.set_single_behavior(cell, "cycle entry", cycle_rate)

tumor_def.set_update_phenotype(tumor_cell_phenotype_with_oncoprotein)

cells = setup_tissue(pc)

for _ in range(50):
    pc.run_simulation_step()

for c in cells[:10]:
    print(f"cell {c.ID}: oncoprotein={c.custom_data['oncoprotein']:.3f}  "
          f"cycle entry rate={pc.get_single_behavior(c, 'cycle entry'):.6f}")
