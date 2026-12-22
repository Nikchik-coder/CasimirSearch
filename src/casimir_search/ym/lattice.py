"""Periodic Wilson action in lattice units. Link arrays have site, direction, row, column axes."""

import ctypes as ct
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

SOURCE = Path(__file__).with_name("kernels.cu")


@lru_cache
def cpu_module():
    with tempfile.TemporaryDirectory() as root:
        lib = Path(root) / "ym.so"
        subprocess.run(
            [
                "g++",
                "-x",
                "c++",
                "-std=c++17",
                "-O3",
                "-shared",
                "-fPIC",
                str(SOURCE),
                "-o",
                str(lib),
            ],
            check=True,
        )
        return ct.CDLL(str(lib))


class Backend:
    def __init__(self, xp=np):
        self.xp = xp
        self.module = (
            cpu_module()
            if xp is np
            else xp.RawModule(
                code=SOURCE.read_text(encoding="ascii"), options=("--std=c++17",)
            )
        )

    def host(self, a):
        return np.asarray(a) if self.xp is np else self.xp.asnumpy(a)

    def launch(self, name, n, *args):
        if self.xp is np:
            fn = getattr(self.module, name)
            fn.restype = None
            fn(
                ct.c_int(n),
                *(
                    ct.c_void_p(x.ctypes.data)
                    if isinstance(x, np.ndarray)
                    else ct.c_int(x)
                    if isinstance(x, int)
                    else ct.c_double(x)
                    for x in args
                ),
            )
        else:
            fn = self.module.get_function(name)
            fn(
                ((n + 63) // 64,),
                (64,),
                (
                    np.int32(n),
                    *(np.int32(x) if isinstance(x, int) else x for x in args),
                ),
            )


def geometry(L, walls=(), strength=None):
    if (
        L < 4
        or L % 2
        or len(set(walls)) != len(walls)
        or any(not isinstance(z, int) or not 0 <= z < L for z in walls)
        or (strength is not None and strength < 1)
    ):
        raise ValueError("use an even periodic lattice with distinct physical sites")
    coords = np.indices((L,) * 4, dtype=np.int32).reshape(4, -1).T
    sites = np.arange(L**4, dtype=np.int32).reshape((L,) * 4)
    table = np.stack(
        [np.roll(sites, i, j).ravel() for i in (-1, 1) for j in range(4)], axis=1
    )
    parity = np.argsort(coords.sum(axis=1) % 2, kind="stable").astype(np.int32)
    tangential = np.array([1, 1, 0, 1], bool)
    mask = np.isin(coords[:, 2], walls)[:, None] & tangential
    weight = np.ones((L**4, 4, 4))
    if strength is not None:
        weight[mask[:, :, None] & tangential] = strength
        mask[:] = False
    return table, parity, mask.astype(np.int32), weight


class Lattice:
    """Cabibbo–Marinari heatbath, spatial stout and RK3 Wilson flow."""

    def __init__(self, backend, L, beta, seed, walls=(), strength=None):
        self.L, self.beta, self.seed, self.step = L, float(beta), seed, 0
        self.V = L**4
        self.backend = backend
        self.xp = backend.xp
        self.nb, self.sites, self.fixed, self.weight = map(
            self.xp.asarray, geometry(L, walls, strength)
        )
        self.links = self.xp.tile(
            self.xp.eye(3, dtype=self.xp.complex128), (self.V, 4, 1, 1)
        )

    def _check_links(self, u):
        if not (
            isinstance(u, self.xp.ndarray)
            and u.dtype == self.xp.complex128
            and u.shape == (self.V, 4, 3, 3)
            and u.flags.c_contiguous
        ):
            raise ValueError("need a contiguous FP64 link field on this backend")

    def sweep(self, count=1):
        self._check_links(self.links)
        for _ in range(count):
            for m in range(4):
                for h in range(2):
                    self.backend.launch(
                        "sweep",
                        self.V // 2,
                        self.links,
                        self.nb,
                        self.sites,
                        self.fixed,
                        self.weight,
                        m,
                        h,
                        self.seed,
                        self.step,
                        self.beta,
                    )
                    self.step += 1

    def smooth(self, u, iterations, dt=0.05, omit=-1):
        self._check_links(u)
        if not 0 < dt <= 0.15 or omit not in range(-1, 4):
            raise ValueError("invalid smoothing step")
        stages = (
            [(dt, 0.0)]
            if omit >= 0
            else [(dt / 4, 0.0), (dt * 8 / 9, -17 / 9), (dt * 3 / 4, -1.0)]
        )
        z = self.xp.empty_like(u)
        for _ in range(iterations):
            for c, d in stages:
                out = self.xp.empty_like(u)
                self.backend.launch(
                    "evolve", self.V * 4, u, out, z, self.nb, self.fixed, omit, c, d
                )
                u = out
        return u

    def observe(self, u, full=True):
        self._check_links(u)
        p = self.xp.empty((self.V, 6))
        f = self.xp.empty((self.V * 6 if full else 1, 3, 3), dtype=self.xp.complex128)
        self.backend.launch("squares", self.V * 6, u, self.nb, p, f, int(full))
        if not full:
            return p
        h = self.xp.empty((self.V, 10))
        self.backend.launch("tensor", self.V, f, h)
        return p, h

    def loops(self, u, time, R, T):
        self._check_links(u)
        if (
            not all(isinstance(j, int) for j in (time, R, T))
            or time not in range(4)
            or min(R, T) < 2
            or R % 2
            or T % 2
        ):
            raise ValueError("centred loops need even positive sides")
        w = self.xp.empty((self.V, 3))
        self.backend.launch("loops", 3 * self.V, u, self.nb, time, R, T, w)
        return w
