"""One fixed PEC evaluation and two pinned device workers for Phase 4."""

import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import asdict, dataclass
from multiprocessing import get_context
from time import perf_counter

import numpy as np

from casimir_search.em.contacts import certificate
from casimir_search.em.integrate import integrate
from casimir_search.em.maps import Cube
from casimir_search.em.mesh import Surface
from casimir_search.em.pair import integrate_pair
from casimir_search.em.panels import PanelRule
from casimir_search.em.ranking import scores
from casimir_search.em.runtime import CPU, cuda


@dataclass(frozen=True)
class Rule:
    cells: int
    grid: int
    order: int
    grading: float = 1.6
    cutoff: float = 32.0
    flip: bool = False
    direct: bool = False
    panel: int = 6
    part: str = "pair"
    maps: bool = False


SMALL = Rule(8, 4, 16, 0.0)
SCREEN = Rule(32, 6, 16)
MEDIUM = Rule(48, 10, 32)
FINE = Rule(56, 10, 32)


def triangles(sheet, rule):
    mesh = sheet.mesh(rule.cells, rule.grading)
    if not rule.flip:
        return mesh
    # Change connectivity while keeping asymmetric Cartesian vertices fixed.
    pairs = mesh.triangles.reshape(-1, 6, 3)
    return Surface(pairs[:, [0, 1, 5, 1, 2, 5]].reshape(-1, 3, 3))


def evaluate(chart, nets, rule, runtime=CPU):
    sheets, proof = certificate(chart, nets)
    bodies = [triangles(s, rule) for s in sheets]
    cube = Cube((0, 0, 0), 0.3, rule.grid)
    if rule.part != "pair":
        bodies = [bodies[("lower", "upper").index(rule.part)]]
    solve = integrate if rule.direct or len(bodies) == 1 else integrate_pair
    field = solve(
        bodies,
        cube.points,
        order=rule.order,
        cutoff=rule.cutoff,
        batch=128,
        runtime=runtime,
        panels=PanelRule(rule.panel, near=1.5),
        probe_degree=5,
    )
    runtime.sync()
    if field.tensor.dtype != np.float64:
        raise ValueError("FP64 field required")
    np.testing.assert_allclose(
        field.density, field.electric + field.magnetic, atol=2e-13, rtol=1e-12
    )
    return {**proof, **scores(field.tensor, 0.3**3)}, field.tensor


def initialize(worker):
    global device, card
    os.environ["CUDA_VISIBLE_DEVICES"] = str(worker)
    device = cuda()
    card = worker
    if (
        device.xp.cuda.runtime.getDeviceCount() != 1
        or not 0 < device.xp.get_default_memory_pool().get_limit() <= 24 * 1024**3
    ):
        raise RuntimeError("One GPU with a capped pool required")
    print("Device", worker, "PID", os.getpid(), flush=True)


def compute(root, chart, nets, rule, key):
    pool = device.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    info, tensor = evaluate(chart, nets, rule, device)
    seconds = perf_counter() - start
    if rule.maps:
        store_field(root, key, tensor)
    return dict(**info, device=card, seconds=seconds, pool=pool.total_bytes(), key=key)


def store_field(root, key, tensor):
    tmp = root / (key + ".tmp")
    with tmp.open("wb") as stream:
        np.save(stream, tensor, allow_pickle=False)
    tmp.replace(root / (key + ".npy"))


def key_for(nets, rule):
    h = hashlib.sha256(json.dumps(asdict(rule), sort_keys=True).encode())
    h.update(np.asarray(nets, dtype="<f8").tobytes())
    return h.hexdigest()


def checkpoint(path, data):
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(data, allow_nan=False) + "\n")
    tmp.replace(path)


class Devices(ExitStack):
    """Single writer. Each two-task checkpoint is reusable on deterministic replay."""

    def __init__(self, root):
        super().__init__()
        self.root = root
        self.workers = [
            self.enter_context(
                ProcessPoolExecutor(
                    max_workers=1,
                    initializer=initialize,
                    initargs=(i,),
                    mp_context=get_context("spawn"),
                )
            )
            for i in range(2)
        ]
        self.cache = {}
        self.path = root / "cache.jsonl"
        if self.path.exists():
            with self.path.open("rb+") as f:
                while line := f.readline():
                    if not line.endswith(b"\n"):
                        f.truncate(f.tell() - len(line))
                        break
                    for row in json.loads(line):
                        self.cache[row["key"]] = row

    def calibrate(self, chart, nets):
        _, ref = evaluate(chart, nets, SMALL)
        tasks = [w.submit(check_device, chart, nets, ref) for w in self.workers]
        errors = [t.result() for t in tasks]
        print("Pointwise errors", errors, flush=True)
        return errors

    def submit(self, requests):
        keys = []
        pending = {}
        for chart, nets, rule in requests:
            key = key_for(nets, rule)
            keys.append(key)
            if (
                key not in self.cache
                or rule.maps
                and not (self.root / (key + ".npy")).is_file()
            ):
                pending[key] = (chart, nets, rule)
        return self.batch(
            keys, {k: (self.root, *args, k) for k, args in pending.items()}, compute
        )

    def batch(self, keys, pending, evaluate_one):
        """One durable append for every completed worker pair."""
        items = list(pending.items())
        with self.path.open("a") as f:
            for start in range(0, len(items), 2):
                jobs = [
                    w.submit(evaluate_one, *task)
                    for w, (k, task) in zip(self.workers, items[start : start + 2])
                ]
                batch = [job.result() for job in jobs]
                f.write(json.dumps(batch, allow_nan=False) + "\n")
                f.flush()
                os.fsync(f.fileno())
                self.cache.update({r["key"]: r for r in batch})
                if len(self.cache) % 32 < 2 or batch[0]["seconds"] > 4:
                    print(
                        "Cached",
                        len(self.cache),
                        "last",
                        round(batch[0]["seconds"], 3),
                        flush=True,
                    )
        return [self.cache[k] for k in keys]


def check_device(chart, nets, ref):
    _, obs = evaluate(chart, nets, SMALL, device)
    np.testing.assert_allclose(obs, ref, atol=2e-11, rtol=2e-10)
    return float(np.abs(obs - ref).max())
