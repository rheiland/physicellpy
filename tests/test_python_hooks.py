import physicellpy as pc

pc.initialize("./config/PhysiCell_settings.xml")

cancer_def = pc.find_cell_definition("default")

call_count = {"update_phenotype": 0, "custom_cell_rule": 0}

def my_update_phenotype(cell, phenotype, dt):
    call_count["update_phenotype"] += 1
    # mutate the phenotype from Python -- verify this actually reaches the C++ object
    phenotype.secretion.set_secretion_rate("substrate", 12.34)

def my_custom_cell_rule(cell, phenotype, dt):
    call_count["custom_cell_rule"] += 1

# register per-definition, so every cell created from cancer_def gets both hooks
cancer_def.set_update_phenotype(my_update_phenotype)
cancer_def.set_custom_cell_rule(my_custom_cell_rule)

cells = []
for i in range(20):
    c = pc.create_cell(cancer_def)
    c.position = [i * 10.0 - 100.0, 0.0, 0.0]
    cells.append(c)

print("secretion rate before stepping:", cells[0].phenotype.secretion.secretion_rate("substrate"))

for _ in range(50):
    pc.run_simulation_step()

print("secretion rate after stepping:", cells[0].phenotype.secretion.secretion_rate("substrate"))
print("call counts:", call_count)

assert cells[0].phenotype.secretion.secretion_rate("substrate") == 12.34, "Python hook did not mutate the real phenotype!"
assert call_count["update_phenotype"] > 0, "update_phenotype hook was never called!"
assert call_count["custom_cell_rule"] > 0, "custom_cell_rule hook was never called!"

print("PASS: Python phenotype hooks work correctly, including reference semantics.")

# --- per-cell override test ---
override_calls = {"n": 0}
def override_hook(cell, phenotype, dt):
    override_calls["n"] += 1

cells[1].set_update_phenotype(override_hook)
# dt_phenotype=6 min, dt_diffusion=0.01 min -- need >600 steps to cross into
# the next phenotype-update cycle
for _ in range(700):
    pc.run_simulation_step()
print("override call count (should be > 0, cell 1 only):", override_calls["n"])
assert override_calls["n"] > 0

print("PASS: per-cell override works.")
print("done")
