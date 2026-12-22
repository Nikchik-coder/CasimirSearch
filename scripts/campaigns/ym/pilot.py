"""Single-device pure gauge pilot. Retain all blocked raw moments and latest chain state."""

import argparse
import json
import time
from pathlib import Path

import numpy as np

from casimir_search.ym.lattice import Backend, Lattice
from casimir_search.ym.observations import (
    diagnostics,
    flux,
    planes,
    source_audit,
    validate,
)


def schedules(mode):
    # name, L, beta, seed, warmup, n, stride, block, walls, multiplier
    if mode == "cpu":
        return [("cold", 6, 5.8, 6110, 48, 64, 1, 8, (), None)]
    if mode == "audit":
        return [
            ("operator", 12, 5.8, 6140, 240, 2048, 4, 16, (), None),
            ("operator_fine", 16, 6.0, 6141, 240, 1280, 4, 16, (), None),
        ]
    if mode == "probe":
        return [
            ("trial", 10, 5.8, 6111, 72, 48, 3, 4, (), None),
            ("pair", 10, 5.8, 6112, 64, 48, 3, 4, (0, 2), None),
        ]
    if mode == "flux":
        return [
            (name, L, beta, seed, 240, n, 4, 16, (), None)
            for name, L, beta, seed, n in [
                ("coarse", 12, 5.8, 6113, 1536),
                ("hot", 12, 5.8, 6114, 1536),
                ("wide", 16, 5.8, 6115, 1024),
                ("fine", 16, 6.0, 6116, 1536),
            ]
        ]
    if mode == "walls":
        return [
            ("w" + str(i), 12, 5.8, 6120 + i, 240, 1280, 4, 16, walls, strength)
            for i, (walls, strength) in enumerate(
                [
                    ((), None),
                    ((0,), None),
                    ((0, 2), None),
                    ((0, 3), None),
                    ((0, 4), None),
                    ((0, 5), None),
                    ((0, 6), None),
                    ((0,), 8.0),
                    ((0, 2), 8.0),
                    ((0, 4), 8.0),
                ]
            )
        ]
    raise ValueError(mode)


def snapshot(path, sim, obs, blocks):
    tmp = path.with_suffix(".tmp")
    with tmp.open("wb") as file:
        np.savez(
            file,
            links=sim.backend.host(sim.links),
            step=sim.step,
            obs=obs,
            blocks=blocks,
        )
    tmp.replace(path)


def chain(device, folder, mode, config):
    name, L, beta, seed, warm, n, stride, block, walls, strength = config
    sim = Lattice(device, L, beta, seed, walls, strength)
    if name == "hot":
        rng = np.random.default_rng(seed)
        size = sim.links.shape
        u, r = np.linalg.qr(rng.normal(size=size) + 1j * rng.normal(size=size))
        u *= np.sign(np.diagonal(r, axis1=-2, axis2=-1).real)[..., None, :]
        u[..., 0, :] /= np.linalg.det(u)[..., None]
        sim.links = device.xp.asarray(u)
    state = folder / (name + ".npz")
    obs, blocks = [], []
    if state.exists():
        with np.load(state) as ar:
            sim.links = device.xp.asarray(ar["links"])
            sim.step = int(ar["step"])
            obs, blocks = list(ar["obs"]), list(ar["blocks"])
    else:
        sim.sweep(warm)
    start = time.monotonic()
    prior = len(obs)
    total = 0
    for i in range(len(obs), n):
        sim.sweep(stride)
        obs.append(device.host(diagnostics(sim)))
        if mode != "cpu":
            val = (
                source_audit(sim)
                if mode == "audit"
                else planes(sim)
                if walls or mode == "walls"
                else flux(sim)
            )
            total = val if i % block == 0 else total + val
        if (i + 1) % block == 0:
            if mode != "cpu":
                blocks.append(device.host(total / block))
            if (i + 1) % (4 * block) == 0 or i + 1 == n:
                snapshot(state, sim, obs, blocks)
                print(
                    name,
                    i + 1,
                    n,
                    np.mean(obs, axis=0)[:2],
                    round(time.monotonic() - start, 3),
                    flush=True,
                )
    links = device.host(sim.links)
    err = float(np.max(abs(links @ links.conj().swapaxes(-2, -1) - np.eye(3))))
    assert err < 1e-9 and np.isfinite(obs).all() and np.isfinite(blocks).all()
    return {
        "config": config,
        "unitarity": err,
        "seconds": time.monotonic() - start,
        "new_samples": n - prior,
        "mean": np.mean(obs, axis=0).tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("cpu", "probe", "flux", "walls", "audit"))
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    if args.mode == "cpu":
        xp = np
    else:
        import cupy as xp

        xp.get_default_memory_pool().set_limit(size=24 * 2**30)
    device = Backend(xp)
    start = time.monotonic()
    meta = {
        "probe": validate(device),
        "mode": args.mode,
        "version": xp.__version__,
        "chains": [],
    }
    print(meta, flush=True)
    for cfg in schedules(args.mode):
        meta["chains"].append(chain(device, args.folder, args.mode, cfg))
        meta.update(
            seconds=time.monotonic() - start,
            pool_bytes=0 if xp is np else xp.get_default_memory_pool().total_bytes(),
        )
        (args.folder / (args.mode + ".json")).write_text(
            json.dumps(meta, indent=2) + "\n"
        )


if __name__ == "__main__":
    main()
