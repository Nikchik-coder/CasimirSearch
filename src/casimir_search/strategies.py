"""Population strategies operating in unit coordinates with batch evaluation."""

import numpy as np


def fold(x):
    """Reflect continuous coordinates at box bounds, including multiple crossings."""
    return 1 - abs(np.remainder(x, 2) - 1)


def differential_trials(population, loss, rng):
    """Mixed rand/1 and current-to-pbest/1 with binomial crossover."""
    population = np.asarray(population, dtype=float)
    size, n = population.shape
    if size < 5 or np.shape(loss) != (size,):
        raise ValueError("Expected five or more scored parents")
    elite = np.argsort(loss)[: max(2, size // 5)]
    out = []
    for i, x in enumerate(population):
        pool = np.delete(np.arange(size), i)
        a, b, c = population[rng.choice(pool, 3, replace=False)]
        f = rng.uniform(0.42, 0.88)
        if rng.random() < 0.30:
            mutant = a + f * (b - c)
        else:
            mutant = x + f * (population[rng.choice(elite)] - x + a - b)
        mask = rng.random(n) < rng.uniform(0.25, 0.95)
        mask[rng.integers(n)] = True
        out.append(fold(np.where(mask, mutant, x)))
    return np.array(out)


class CMA:
    """Full-covariance positive-weight CMA-ES. See Hansen, arXiv:1604.00772.

    Evaluate folded proposals. Update in the underlying, unfolded normal space
    so repeated reflections do not bias adaptation of coordinates near zero.
    """

    def __init__(self, center, sigma=0.025, size=10):
        self.center = np.array(center, dtype=float)
        if self.center.ndim != 1 or not self.center.size or sigma <= 0 or size < 4:
            raise ValueError("Invalid CMA start")
        n = self.center.size
        self.size = size
        self.sigma = sigma
        self.cov = np.eye(n)
        self.pc = np.zeros(n)
        self.ps = np.zeros(n)
        self.generation = 0
        w = np.log((size + 1) / 2) - np.log(np.arange(1, size // 2 + 1))
        self.w = w / w.sum()
        mu = 1 / (self.w @ self.w)
        self.mu = mu
        self.cc = (4 + mu / n) / (n + 4 + 2 * mu / n)
        self.cs = (mu + 2) / (n + mu + 5)
        self.c1 = 2 / ((n + 1.3) ** 2 + mu)
        self.cm = min(1 - self.c1, 2 * (mu - 2 + 1 / mu) / ((n + 2) ** 2 + mu))
        self.damping = 1 + 2 * max(0, np.sqrt((mu - 1) / (n + 1)) - 1) + self.cs
        self.chi = np.sqrt(n) * (1 - 1 / (4 * n) + 1 / (21 * n * n))

    def propose(self, rng):
        d, b = np.linalg.eigh(self.cov)
        if d.min() <= 0:
            raise ValueError("Lost positive covariance")
        self.white = (b / np.sqrt(d)) @ b.T
        self.steps = (rng.normal(size=(self.size, len(d))) * np.sqrt(d)) @ b.T
        return fold(self.center + self.sigma * self.steps)

    def update(self, loss):
        if np.shape(loss) != (self.size,) or not np.isfinite(loss).all():
            raise ValueError("Expected all finite CMA fitness values")
        y = self.steps[np.argsort(loss)[: len(self.w)]]
        step = self.w @ y
        self.generation += 1
        self.center += self.sigma * step
        cs, cc = self.cs, self.cc
        self.ps = (1 - cs) * self.ps + np.sqrt(cs * (2 - cs) * self.mu) * (
            self.white @ step
        )
        norm = np.linalg.norm(self.ps) / self.chi
        reliable = norm / np.sqrt(1 - (1 - cs) ** (2 * self.generation)) < 1.4 + 2 / (
            len(step) + 1
        )
        self.pc = (1 - cc) * self.pc + reliable * np.sqrt(
            cc * (2 - cc) * self.mu
        ) * step
        correction = 0 if reliable else self.c1 * cc * (2 - cc)
        self.cov = (
            (1 - self.c1 - self.cm + correction) * self.cov
            + self.c1 * np.outer(self.pc, self.pc)
            + self.cm * ((y.T * self.w) @ y)
        )
        self.cov = 0.5 * (self.cov + self.cov.T)
        self.sigma *= np.exp(cs / self.damping * (norm - 1))
