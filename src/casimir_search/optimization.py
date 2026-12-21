"""Search strategies operate on numeric designs and named scores only."""

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np
from scipy.optimize import differential_evolution
from scipy.stats import qmc


@dataclass(frozen=True)
class Trial:
    number: int
    stage: str
    design: np.ndarray
    scores: Mapping[str, float]


@dataclass
class Search:
    """Minimize one metric while preserving the other measurements per trial."""

    evaluate: Callable[[np.ndarray], Mapping[str, float]]
    metric: str
    record: Callable[[Trial], None]
    on_improvement: Callable[[Trial], None] | None = None
    count: int = field(default=0, init=False)
    best: Trial | None = field(default=None, init=False)

    def submit(self, design: np.ndarray, stage: str) -> float:
        point = np.array(design, dtype=float, copy=True)
        point.setflags(write=False)
        scores = {name: float(value) for name, value in self.evaluate(point).items()}
        score = scores[self.metric]
        if not all(np.isfinite(value) for value in scores.values()):
            raise FloatingPointError("Nonfinite search result")
        trial = Trial(self.count + 1, stage, point, MappingProxyType(scores))
        self.record(trial)
        self.count += 1
        if self.best is None or score < self.best.scores[self.metric]:
            self.best = trial
            if self.on_improvement is not None:
                self.on_improvement(trial)
        return score

    def run(self, stages: Iterable[Callable[["Search"], None]]) -> Trial:
        for stage in stages:
            stage(self)
        if self.best is None:
            raise ValueError("No designs were evaluated")
        return self.best


@dataclass(frozen=True)
class Bounds:
    low: np.ndarray
    high: np.ndarray

    def check(self, design):
        if (
            design.shape != self.low.shape
            or not np.isfinite(design).all()
            or np.any((design < self.low - 1e-10) | (design > self.high + 1e-10))
        ):
            raise ValueError("Design lies outside the search bounds")


@dataclass(frozen=True)
class Sobol:
    bounds: Bounds
    count: int
    seed: int

    def __call__(self, search: Search):
        lo, hi = self.bounds.low, self.bounds.high
        if self.count <= 0:
            raise ValueError("Sobol count must be positive")
        sampler = qmc.Sobol(lo.size, scramble=True, seed=self.seed)
        for sample in sampler.random_base2((self.count - 1).bit_length()):
            search.submit(lo + (hi - lo) * sample.reshape(lo.shape), "sobol")


@dataclass(frozen=True)
class DifferentialEvolution:
    bounds: Bounds
    population: Callable[[np.ndarray], np.ndarray]
    rounds: int
    seed: int

    def __call__(self, search: Search):
        if search.best is None:
            raise ValueError("An initial design is required")
        lo, hi = self.bounds.low, self.bounds.high
        initial = self.population(search.best.design)
        differential_evolution(
            lambda x: search.submit(x.reshape(lo.shape), "evolution"),
            bounds=list(zip(lo.ravel(), hi.ravel())),
            init=initial.reshape(len(initial), lo.size),
            maxiter=self.rounds,
            seed=self.seed,
            polish=False,
            recombination=0.65,
            tol=0.0,
            atol=0.0,
        )
