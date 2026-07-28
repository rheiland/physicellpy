import physicell_py as pc

print("Loaded physicell_py OK")
print([x for x in dir(pc) if not x.startswith("_")])

cd = pc.CellDefinition()
print("Default CellDefinition name:", cd.name)
print("Default volume.total:", cd.phenotype.volume.total)
