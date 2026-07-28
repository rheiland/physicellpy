import physicell_py as pcpy

pcpy.initialize('./basic_cancer_immune_drug/config/PhysiCell_settings.xml')
print(pcpy.cell_defaults.name, pcpy.cell_defaults.phenotype.volume.total)


