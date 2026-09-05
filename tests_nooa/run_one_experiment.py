#!/usr/bin/env python3
"""Runs exactly one PhysiCell simulation and prints its result as JSON.

Why a separate process instead of just importing physicellpy directly in
the agent: PhysiCell keeps its simulation state in C++ globals (the cell
registry, the microenvironment, etc.) with no reset/teardown path -- calling
pc.initialize() a second time in the same process doesn't give you a fresh
simulation, it corrupts whatever's already there. One simulation per process
is the only supported lifecycle. Running each experiment in its own
subprocess sidesteps that entirely, and happens to satisfy NOOA's own stated
requirement to run agent-driven code under OS-level isolation, not just
in-process guardrails -- two problems, one fix.

Usage: python run_one_experiment.py <drug_secretion_rate> <minutes>
"""
import json
import sys

import physicellpy as pc

drug_secretion_rate = float(sys.argv[1])
minutes = float(sys.argv[2])

pc.initialize("./config/PhysiCell_settings.xml")
pc.setup_tissue()

# adapt these names to whatever your config actually calls the tumor type
# and the drug substrate
cancer_def = pc.find_cell_definition("cancer")
cancer_def.phenotype.secretion.set_secretion_rate("drug", drug_secretion_rate)

while pc.current_time() < minutes:
    pc.run_simulation_step()

cells = pc.all_cells()
cancer_alive = sum(1 for c in cells if c.type_name == "cancer" and not c.phenotype.death.dead)
healthy_alive = sum(1 for c in cells if c.type_name != "cancer" and not c.phenotype.death.dead)

print(json.dumps({
    "drug_secretion_rate": drug_secretion_rate,
    "minutes": minutes,
    "cancer_alive": cancer_alive,
    "healthy_alive": healthy_alive,
    "total_cells": len(cells),
}))

