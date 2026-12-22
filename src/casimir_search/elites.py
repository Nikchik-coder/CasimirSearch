"""An uncertainty-aware MAP-Elites archive independent of the physics."""

from collections import defaultdict
from math import isfinite


class Elites:
    """Minimize a scalar per descriptor. Never compare different fidelities."""

    def __init__(self):
        self.cells = defaultdict(dict)
        self.refined = {}
        self.spread = 0.0

    def add(self, cell, key, loss):
        if not isfinite(loss):
            raise ValueError("Nonfinite score")
        self.cells[cell][key] = loss

    def refine(self, cell, key, loss):
        if not isfinite(loss):
            raise ValueError("Nonfinite score")
        self.spread = max(self.spread, abs(loss - self.cells[cell][key]))
        self.refined[key] = loss

    def contenders(self, cell):
        """Keep overlapping score intervals, including displaced incumbents."""
        values = self.cells[cell]
        limit = min(values.values()) + 2 * self.spread
        fine = [self.refined[k] for k in values if k in self.refined]
        # Union of near-ties at either fidelity. Do not rank mixed meshes.
        return [
            k
            for k, v in values.items()
            if v <= limit
            or (k in self.refined and self.refined[k] <= min(fine) + 2 * self.spread)
        ]

    def elite(self, cell):
        values = self.cells[cell]
        refined = [key for key in values if key in self.refined]
        if refined:
            return min(refined, key=self.refined.get)
        return min(values, key=values.get)

    def parents(self, rng):
        keys = list(self.cells)
        cell = keys[rng.integers(len(keys))]
        if rng.random() < 0.65:
            return self.elite(cell)
        pool = self.contenders(cell)
        return pool[rng.integers(len(pool))]
