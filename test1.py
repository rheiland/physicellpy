import physicell_py as pc

cell_def = pc.CellDefinition()   # in practice: pulled from a config-populated registry
c = pc.create_cell(cell_def)
c.position = [0.0, 0.0, 0.0]
c.phenotype.volume.total = 2494.0
c.phenotype.motility.is_motile = True
c.phenotype.motility.migration_speed = 1.0

for cell in pc.all_cells():
    print(cell, cell.position, cell.phenotype.volume.total)


