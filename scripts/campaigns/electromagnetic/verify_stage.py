"""Recompute the fine leaders plus both baselines and an independent-run control."""

import json
from dataclasses import replace
from time import perf_counter

import numpy as np
import pec_trial
from pec_trial import Rule, checkpoint, key_for, triangles
from search_stage import reconstruct

from casimir_search.bdm import direct_linear_flux
from casimir_search.em.contacts import certificate, decode
from casimir_search.em.maps import Cube
from casimir_search.em.panels import PanelRule
from casimir_search.em.ranking import scores
from casimir_search.em.runtime import CPU
from casimir_search.strategies import fold

TARGET = Rule(56, 20, 48, cutoff=48.0, maps=True)
RULES = {
    "spatial": replace(TARGET, order=32, cutoff=32.0, maps=False),
    "target": TARGET,
    "alternate": replace(TARGET, grading=0.0, flip=True, maps=False),
    "pair44": replace(TARGET, cells=44, maps=False),
    "lower44": replace(TARGET, cells=44, part="lower", maps=False),
    "upper44": replace(TARGET, cells=44, part="upper", maps=False),
}
INDEPENDENT = {
    "flux24": Rule(24, 20, 48, cutoff=48.0, flip=True, direct=True),
    "flux32": Rule(32, 20, 48, cutoff=48.0, flip=True, direct=True),
    "lower32": Rule(32, 20, 48, cutoff=48.0, flip=True, direct=True, part="lower"),
    "upper32": Rule(32, 20, 48, cutoff=48.0, flip=True, direct=True, part="upper"),
}


def selected(rows):
    by_mean = sorted(
        (r for r in rows if r["stage"] != "seed"), key=lambda r: r["fine"]["mean"]
    )
    controls = [
        next(r for r in rows if r["label"] == label) for label in ("flat", "dent-03")
    ]
    other = next((r for r in by_mean[5:] if r["run"] != by_mean[0]["run"]), by_mean[5])
    return by_mean[:5] + controls + [other]


def perturb(row, sign):
    x = np.array(row["genes"])
    delta = np.random.default_rng(411000 + row["index"]).normal(size=len(x))
    return decode(row["chart"], fold(x + sign * 0.003 * delta))


def independent(chart, nets, rule, runtime):
    sheets, _ = certificate(chart, nets)
    cube = Cube((0, 0, 0), 0.3, rule.grid)
    bodies = [triangles(s, rule) for s in sheets]
    if rule.part != "pair":
        bodies = [bodies[("lower", "upper").index(rule.part)]]
    return direct_linear_flux(
        bodies,
        cube.points,
        order=rule.order,
        cutoff=rule.cutoff,
        runtime=runtime,
        panels=PanelRule(rule.panel, near=1.5),
    )


def check_flux(chart, nets, rule, ref):
    data = independent(chart, nets, rule, pec_trial.device)
    np.testing.assert_allclose(data, ref, atol=2e-11, rtol=2e-10)
    return float(abs(data - ref).max())


def run_flux(key, chart, nets, rule):
    runtime = pec_trial.device
    pool = runtime.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    tensor = independent(chart, nets, rule, runtime)
    return {
        **scores(tensor, 0.3**3),
        "key": key,
        "seconds": perf_counter() - start,
        "device": pec_trial.card,
        "pool": pool.total_bytes(),
    }


def flux_batch(devices, rows, rule):
    path = devices.root / "flux.json"
    cache = json.loads(path.read_text()) if path.exists() else {}
    tasks = {}
    keys = []
    for row in rows:
        nets = reconstruct(row)
        key = "bdm1-" + key_for(nets, rule)
        keys.append(key)
        if key not in cache:
            tasks[key] = (key, row["chart"], nets, rule)
    pending = list(tasks.values())
    for i in range(0, len(pending), 2):
        jobs = [
            w.submit(run_flux, *task)
            for w, task in zip(devices.workers, pending[i : i + 2])
        ]
        for job in jobs:
            r = job.result()
            cache[r["key"]] = r
        checkpoint(path, cache)
        print("Independent", len(cache), r["seconds"], flush=True)
    return [cache[k] for k in keys]


def verify_perturbations(root, devices, rows):
    """Only the five finalists get perturbations. Keep the controls unchanged."""
    finalists = rows[:5]
    for name, sign in (("minus", -1), ("plus", 1)):
        requests = [
            (r["chart"], perturb(r, sign), replace(TARGET, maps=False))
            for r in finalists
        ]
        observations = devices.submit(requests)
        for r, (_, h, _), obs in zip(finalists, requests, observations, strict=True):
            r[name] = {**obs, "max_control_shift": float(abs(h - reconstruct(r)).max())}
        checkpoint(root / "verified.json", rows)
        print("E", name, "finished", flush=True)


def verify(root, devices):
    rows = selected(json.loads((root / "refined.json").read_text()))
    # Both independent device implementations must first match the CPU.
    example = rows[0]
    test = (
        example["chart"],
        reconstruct(example),
        Rule(6, 3, 12, grading=0.0, flip=True, direct=True),
    )
    ref = independent(*test, CPU)
    jobs = [w.submit(check_flux, *test, ref) for w in devices.workers]
    checkpoint(root / "flux-calibration.json", [j.result() for j in jobs])
    for name, rule in {**RULES, **INDEPENDENT}.items():
        if name in INDEPENDENT:
            observations = flux_batch(devices, rows, rule)
        else:
            observations = devices.submit(
                [(r["chart"], reconstruct(r), rule) for r in rows]
            )
        for r, obs in zip(rows, observations, strict=True):
            r[name] = obs
        checkpoint(root / "verified.json", rows)
        print("E", name, "leader", rows[0]["index"], rows[0][name]["mean"], flush=True)
    verify_perturbations(root, devices, rows)
