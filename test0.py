import physicellpy as pc

print("Loaded physicellpy OK")
print([x for x in dir(pc) if not x.startswith("_")])

cd = pc.CellDefinition()
print("Default CellDefinition name:", cd.name)
print("Default volume.total:", cd.phenotype.volume.total)
