"""Same logic as test1.py, adapted as a run_isolated.py worker: the only
change is printing DONE_MARKER as the very last statement, after all real
work and output. That's the one line any script needs to add to work with
run_isolated.py -- everything else about the script stays the same.
"""
import physicell_py as pc
from run_isolated import DONE_MARKER

pc.initialize("./config/cancer_immune.xml")

print("\n------- original cell types")
print(pc.cell_type_names())

print("\n------- original len(pc.cell_type_names()) = ", len(pc.cell_type_names()))

variant = pc.CellDefinition(pc.find_cell_definition("cancer"))
variant.name = "cancer_resistant"
variant.type = len(pc.cell_type_names())   # pick an unused type ID
variant.phenotype.death.dead = False

print("\n------- before register")
pc.register_cell_definition(variant)
print("\n------- after register\n")

print("\n------- before find_cell_definition")
same = pc.find_cell_definition("cancer_resistant")  # works
print("\n------- after find_cell_definition")

print("\n------- before create_cell(variant):")
c = pc.create_cell(variant)
print("\n------- after create_cell(variant):")
print("\n------- cell types")
print(pc.cell_type_names())

print(DONE_MARKER)
