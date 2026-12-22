"""Remove periodic continuation from the optimal tested low-energy pitch."""

import json
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from itertools import product
from pathlib import Path

import numpy as np
from light_rays import phase_time, segment, write
from pack_devices import read
from tunnel_gpu import RULES, grade

from casimir_search.em.ring_current import axial
from casimir_search.em.tunnels import D, grid_case, record


def run(job):
    scale, eps, repeat, metal, method, q = job
    scale *= repeat
    name = f"ripple_{repeat}_{eps}"
    L = scale * D
    if method == "grid":
        r, arr = grid_case(name, scale, q + 1, metal)
        z, y = arr.T
    else:
        _, n, ang, deg = RULES[q]
        mesh = grade(name, L, q)
        dz = np.geomspace(0.25, 80000, 132)
        z = np.r_[
            -dz[::-1] - L / 2, np.linspace(-L / 2, L / 2, 1 + 2 * int(L)), dz + L / 2
        ]
        y = axial(mesh, z, n, 24 if q == 1 else 29, ang, deg, metal=metal)
        r = record(name, scale, q, metal, 0, 0, z, y)
    a, b, v = segment(z, y, L)
    return dict(
        **r,
        method=method,
        start_nm=a,
        end_nm=b,
        advance_s=phase_time(v),
        net_s=phase_time(r["complete"]),
        body_s=phase_time(r["body"]),
    ), np.column_stack([z, y])


def campaign(root):
    start = datetime.now(timezone.utc)
    rows = read(root.parent / "light-pitch-01" / "pitch_check.csv")
    best = max((r for r in rows if r["m"] == "11"), key=lambda r: float(r["advance_s"]))
    scale, eps = float(best["scale"]), float(best["eps"])
    items = [
        (scale, eps, *props)
        for props in product((1, 4), ("Al", "PEC"), ("grid", "surface"), (1, 2))
    ]
    items.sort(key=lambda t: (t[2], t[-1], t[4]), reverse=True)
    records = []
    traces = []
    with ProcessPoolExecutor(10) as pool:
        for fut in as_completed([pool.submit(run, job) for job in items]):
            r, arr = fut.result()
            key = f"{r['name']}-{r['method']}-{r['metal']}-{r['q']}"
            np.save(root / (key + ".npy"), arr)
            print(key, r["advance_s"], r["net_s"], flush=True)
            assert r["net_s"] > 0
            records.append(dict(path=key, **r))
            traces.extend({"path": key, "z_nm": x, "N": y} for x, y in arr)
    write(root, "open", sorted(records, key=lambda r: r["path"]))
    write(root, "open_traces", sorted(traces, key=lambda r: (r["path"], r["z_nm"])))
    (root / "open.json").write_text(
        json.dumps(
            {
                "start_utc": start.isoformat(),
                "revision": subprocess.check_output(
                    ["git", "rev-parse", "HEAD"], text=True
                ).strip(),
                "pitch_nm": scale * D,
                "eps": eps,
                "cases": len(records),
                "workers": 10,
                "precision": "FP64",
                "seconds": (datetime.now(timezone.utc) - start).total_seconds(),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    campaign(Path(sys.argv[1]))
