"""Deterministic Dirac reference calculations and quadrature refinements."""

import argparse
import csv
import json
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy import constants as si

from casimir_search.fermions import landau as la
from casimir_search.fermions.tubes import return_flux


def save(path, rows):
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def cpu(out):
    refs = []
    for b, m, a in product([4, 40, 400], [0, 0.5, 1, 10], [0, 0.125, 0.25, 0.5]):
        direct = la.independent(b, m, a)
        val = la.determinant([[b, m, 0, a]], 0.05)[0, 0]
        np.testing.assert_allclose(val, direct, atol=2e-11, rtol=1e-10)
        refs.append(
            {
                "b": b,
                "m": m,
                "phase": a,
                "direct_rho": direct[1],
                "direct_nz": direct[-1],
                "rho": val[1],
                "nz": val[-1],
                "max_abs_error": max(abs(val - direct)),
            }
        )
    save(out / "reference.csv", refs)
    rows = []
    for width, ratio in product([0.1, 1, 10, 100], [2, 5, 10, 20, 50]):
        exact, num, vac = return_flux(width, ratio, 0.001 * la.B_CRIT, 256)
        _, _, low = return_flux(width, ratio, 0.001 * la.B_CRIT, 128)
        rows.append(
            {
                "width_compton": width,
                "return_ratio": ratio,
                "classic_J_m": exact,
                "numeric_J_m": num,
                "vacuum_J_m": vac,
                "ratio": vac / exact,
                "vacuum_step_J_m": abs(vac - low),
            }
        )
    save(out / "tubes.csv", rows)
    # Area chosen for exactly 1000 nominal flux quanta, no lateral boundary.
    rows = []
    for L, B, m, T in product(
        [1e-15, la.COMPTON, 1e-12, 1e-11, 1e-10, 40e-9, 1e-6, 1.0],
        [1.0, 100.0, la.B_CRIT, 100 * la.B_CRIT],
        [0, 0.01, 1],
        [0.0, 300.0],
    ):
        args = la.units(L, B, m, T, 0.5)
        v, bath = la.determinant([args], 0.05)[0]
        rows.append(
            dict(
                length_m=L,
                B_T=B,
                mass_fraction=m,
                temperature_K=T,
                b=args[0],
                m=args[1],
                tau=args[2],
                rho=v[1],
                nz=v[-1],
                bath_nz_J_m3=bath[-1] * la.HC / L**4,
                **la.accounting(L, B, 1000 * si.h / (si.e * B), v[1], v[-1]),
            )
        )
    save(out / "physical.csv", rows)
    return {"reference": len(refs), "tubes": 20, "physical": len(rows)}


def sweep(out, xp):
    cases = list(
        product(
            [0, 0.001, 0.1, 1, 10, 100, 1e3, 1e5],
            [0, 0.01, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 100],
            [0, 0.01, 0.1, 0.25, 0.5, 1, 2, 5, 10],
            np.arange(17) / 32,
        )
    )

    def solve(batch, step):
        v = la.determinant(batch, step, xp)
        return v if xp is np else xp.asnumpy(v)

    sample = cases[::97]
    control = la.determinant(sample, 0.1)
    gpu = solve(sample, 0.1)
    np.testing.assert_allclose(gpu, control, atol=2e-9, rtol=2e-11)
    start = time.monotonic()
    fields = [pre + key for pre in ("", "bath_") for key in la.FIELDS]
    rows = []
    for i in range(0, len(cases), 512):
        batch = cases[i : i + 512]
        path = out / f"part-{i:05}.csv"
        if not path.exists():
            hi = solve(batch, 0.05)
            lo = solve(batch, 0.10)
            assert np.isfinite(hi).all() and np.isfinite(lo).all()
            chunk = [
                dict(
                    b=b,
                    m=m,
                    tau=t,
                    phase=a,
                    **dict(zip(fields, ref.ravel())),
                    rho_step=abs(ref[0, 1] - base[0, 1]),
                    nz_step=abs(ref[0, 4] - base[0, 4]),
                )
                for (b, m, t, a), ref, base in zip(batch, hi, lo)
            ]
            save(path, chunk)
        with path.open() as file:
            rows.extend(csv.DictReader(file))
        print(len(rows), flush=True)
    if len(rows) != len(cases):
        raise ValueError("incomplete checkpoints")
    save(out / "sweep.csv", rows)
    return {
        "rows": len(rows),
        "sweep_seconds": time.monotonic() - start,
        "cpu_max_error": float(np.max(abs(control - gpu))),
        "pool_bytes": 0 if xp is np else xp.get_default_memory_pool().total_bytes(),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["cpu", "gpu", "replay"])
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    start = time.monotonic()
    xp = np
    if args.mode == "gpu":
        import cupy as xp

        xp.get_default_memory_pool().set_limit(size=24 * 2**30)
        xp.random.seed(6100)
    result = cpu(args.out) if args.mode == "cpu" else sweep(args.out, xp)
    result.update(
        seconds=time.monotonic() - start,
        backend=xp.__name__,
        version=xp.__version__,
        mode=args.mode,
        seed=6100,
    )
    print(result)
    (args.out / (args.mode + ".json")).write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
