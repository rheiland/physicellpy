import physicell_py as pc

cell_def = pc.CellDefinition()   # in practice: pulled from a config-populated registry
c = pc.create_cell(cell_def)
c.position = [0.0, 0.0, 0.0]
c.phenotype.volume.total = 2494.0
c.phenotype.motility.is_motile = True
c.phenotype.motility.migration_speed = 1.0

for cell in pc.all_cells():
    print(cell, cell.position, cell.phenotype.volume.total)

# secretion, by substrate name
c.phenotype.secretion.set_secretion_rate(microenv, "oxygen", 10.0)

# attack rate against another cell type, by name
c.phenotype.cell_interactions.set_attack_rate("cancer_cell", 0.1)

# zero-copy view of this cell's local substrate concentrations
local = c.nearest_density_vector()   # numpy array, no copy
print(local)

# whole-field snapshot for one substrate (this one DOES copy)
oxygen_field = microenv.substrate_field("oxygen")
nx, ny, nz = microenv.mesh_shape
oxygen_grid = oxygen_field.reshape(nz, ny, nx)  # BioFVM's voxel ordering is z-major

