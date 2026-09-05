"""NOOA agent that searches for a PhysiCell drug dose by reasoning over
results from its own tool method, instead of a manual/grid parameter sweep.

Each call to run_experiment() launches tests/config/... in a fresh
subprocess (see run_one_experiment.py for why) and returns a plain dict --
an ordinary Python method, so it's automatically visible to the LLM as a
tool. The generation method (find_effective_dose) has no body: the LLM
writes the actual search loop, deciding which dose to try next based on
what run_experiment() returned last time.
"""
import asyncio
import json
import subprocess
import sys
from typing import TypedDict

from nooa import Agent
from nooa.unifiedllm import get_llm_client

llm = get_llm_client("claude-haiku-4-5")  # or any litellm model name


class DoseResult(TypedDict):
    drug_secretion_rate: float
    cancer_alive: int
    healthy_alive: int
    total_cells: int


class DoseSearchResult(TypedDict):
    dose: float
    result: DoseResult
    reasoning: str


class DoseFinderAgent(Agent, llm=llm):
    """You design PhysiCell drug-dosing experiments to find the lowest dose
    that controls tumor growth without excessive off-target cell death."""

    # SW1: deterministic helper -- automatically visible to the LLM as a tool.
    # Runs one full simulation in an isolated subprocess and returns the result.
    def run_experiment(self, drug_secretion_rate: float, minutes: float = 120.0) -> DoseResult:
        """Run one PhysiCell simulation at the given drug secretion rate for
        `minutes` of simulated time. Returns final cancer/healthy cell counts."""
        proc = subprocess.run(
            [sys.executable, "run_one_experiment.py", str(drug_secretion_rate), str(minutes)],
            capture_output=True, text=True, timeout=120, check=True,
        )
        return json.loads(proc.stdout)

    # SW3: generation method -- the LLM writes the search loop itself,
    # calling run_experiment() as many times as it judges necessary.
    async def find_effective_dose(self, max_experiments: int = 5) -> DoseSearchResult:
        """Search for the lowest drug_secretion_rate (try values between 0.0
        and 20.0) that brings cancer_alive under 20% of total_cells, while
        keeping healthy_alive above 80% of its value at drug_secretion_rate=0.
        Use at most max_experiments calls to run_experiment(). Return the
        best dose found, its result, and one sentence explaining the choice."""
        ...


async def main():
    agent = DoseFinderAgent()
    best = await agent.find_effective_dose(max_experiments=5)
    print(best)


if __name__ == "__main__":
    asyncio.run(main())

