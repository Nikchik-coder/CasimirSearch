"""Translationally averaged raw moments. Apply all subtractions after blocking."""

import numpy as np

RECTANGLES = ((2, 4), (2, 6), (4, 4), (4, 6), (4, 8), (6, 4), (6, 6))
FLOW = (0.2, 0.4, 0.6)


def sources(sim, rectangles=RECTANGLES, stout=5):
    xp = sim.xp
    stacks = xp.empty((len(rectangles), 4, sim.V, 3))
    for time in range(4):
        u = sim.smooth(sim.links, stout, 0.12, time)
        for i, (R, T) in enumerate(rectangles):
            stacks[i, time] = sim.loops(u, time, R, T)
    return stacks


def fold(sim, h, w, bins):
    a = sim.xp.empty((sim.V, bins, 6))
    sim.backend.launch("profile", bins * sim.V, h, w, sim.nb, bins, a)
    cross = sim.xp.empty((12 * sim.L**2, 6))
    sim.backend.launch("section", len(cross), sim.L, h, w, cross)
    return sim.xp.concatenate([a.mean(axis=0), cross.mean(axis=0, keepdims=True)])


def flux(sim, rectangles=RECTANGLES, step=0.05, bins=9, stout=5):
    xp = sim.xp
    stacks = sources(sim, rectangles, stout)
    u = sim.links
    result = []
    for _ in FLOW:
        u = sim.smooth(u, round(0.2 / step), step)
        _, h = sim.observe(u)
        result.append(xp.stack([fold(sim, h, w, bins) for w in stacks]))
    return xp.stack(result)


def planes(sim, step=0.05):
    xp = sim.xp
    u = sim.links
    result = []
    for _ in FLOW:
        u = sim.smooth(u, round(0.2 / step), step)
        _, h = sim.observe(u)
        # homogeneous tangential axes, mirror normal z
        result.append(h.reshape((sim.L,) * 4 + (10,)).mean(axis=(0, 1, 3)))
    return xp.stack(result)


def diagnostics(sim):
    p = sim.observe(sim.links, False).mean(axis=0)
    # The plates span x,y,t. Average over which tangential axis plays time.
    tangential = (p[0] + p[2] + p[4]) / 3
    normal = (p[1] + p[3] + p[5]) / 3
    return sim.xp.stack(
        (p.mean(), sim.beta * sim.L * (tangential - normal), tangential, normal)
    )


def validate(backend):
    from time import monotonic

    from .lattice import Backend, Lattice

    probes = []
    times = []
    for device in [Backend(), backend]:
        sim = Lattice(device, 4, 5.8, 6109)
        start = monotonic()
        sim.sweep(2)
        p, h = sim.observe(sim.links)
        w = sources(sim, ((2, 2),), 2)
        probes.append(
            [
                device.host(v)
                for v in (
                    sim.links,
                    p,
                    h,
                    sim.smooth(sim.links, 2),
                    w,
                    fold(sim, h, w[0], 5),
                )
            ]
        )
        times.append(monotonic() - start)
    diffs = []
    for a, b in zip(*probes):
        np.testing.assert_allclose(a, b, rtol=2e-10, atol=2e-10)
        diffs.append(float(np.max(abs(a - b))))
    return {"cpu_s": times[0], "first_probe_s": times[1], "errors": diffs}


SMEAR = (0, 2, 10)


def source_audit(sim, step=0.05, bins=5):
    """Reuse identical gauge fields at three stout depths. Retain correlations."""
    xp = sim.xp
    stacks = xp.concatenate([sources(sim, RECTANGLES, n) for n in SMEAR])
    u = sim.links
    result = []
    for _ in FLOW:
        u = sim.smooth(u, round(0.2 / step), step)
        _, h = sim.observe(u)
        a = xp.stack([fold(sim, h, w, bins) for w in stacks])
        result.append(a.reshape(len(SMEAR), len(RECTANGLES), bins + 1, 6))
    return xp.stack(result, axis=1)
