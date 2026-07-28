import physicell_py as pc

pc.initialize("./config/PhysiCell_settings.xml")

variant = pc.CellDefinition(pc.find_cell_definition("cancer"))
variant.name = "cancer_resistant"
variant.type = len(pc.cell_type_names())   # pick an unused type ID
variant.phenotype.death.dead = False

pc.register_cell_definition(variant)

print(pc.cell_type_names())                      # now includes 'cancer_resistant'
same = pc.find_cell_definition("cancer_resistant")  # works
c = pc.create_cell(variant)
