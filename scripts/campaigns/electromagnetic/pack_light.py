"""Validate and archive light controls with comparable pulse sampling."""

import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from pack_devices import read, write

from casimir_search.em.optics import INDEX, REDUCED, phase_time
from casimir_search.em.pulse import TIME_FS, detour, pulse


def collect(rows, dest):
    stats = []
    curves = []
    cases = sorted({(r["name"], int(r["L"])) for r in rows})
    for name, L in cases:
        for level in range(4):
            group = [
                r
                for r in rows
                if r["name"] == name and int(r["L"]) == L and int(r["level"]) == level
            ]
            assert len(group) == (97 if level < 2 else 41)
            assert (
                max(float(r[x]) for r in group for x in ("reciprocity", "residual"))
                < 1e-8
            )
            for full in [False, True] if level < 2 else [False]:
                chosen = [r for r in group if full or int(r["i"]) in range(8, 89, 2)]
                q = np.array([float(r["q"]) for r in chosen])
                H = np.array(
                    [complex(float(r["real"]), float(r["imag"])) for r in chosen]
                )
                result, shape = pulse(q, H, L + 120)
                stats.append(
                    dict(
                        name=name,
                        L=L,
                        level=level,
                        n=len(q),
                        direct_fs=(L + 120) / 100 * TIME_FS,
                        extra_min_fs=detour(L + 120, 40) / 100 * TIME_FS,
                        **result,
                    )
                )
                print(name, L, level, len(q), result["shift_fs"], result["peak_ratio"])
                if level == 3:
                    curves.extend(
                        {"name": name, "L": L, "t_fs": t, "free": f, "with_wall": h}
                        for t, f, h in shape[::4]
                    )
    write(dest, "pulse", stats)
    write(dest, "envelopes", curves)


def pack(dest, base):
    manifest = {
        "baseline": "068be73",
        "backend": "CPU FP64 and complex128",
        "clearance_nm": 40,
        "index_per_Pa": INDEX,
        "seconds_per_nJ_m2": phase_time(1),
        "reduced_compton_m": REDUCED,
        "runs": {},
    }
    spectra = []
    for tag, files in [
        ("pulse-01", {"transfer": 940}),
        ("rays-01", {"rays": 201, "screen": 2266, "windows": 1115, "traces": 22975}),
        ("beam-01", {"beam": 36, "beam_samples": 3582}),
        ("pitch-01", {"pitch_grid": 200, "pitch_steps": None, "pitch_check": 24}),
        ("check-01", {}),
        ("check-02", {"higher": 164, "front": 951, "limits": 201}),
    ]:
        folder = base / ("light-" + tag)
        if not files and not folder.exists():
            # A fresh replay omits the historical failed quadrature attempt.
            continue
        lines = (folder / "manifest").read_text().splitlines()
        status = int((folder / "exit").read_text())
        assert status == int(not files)

        def utc(x):
            return datetime.strptime(x, "%a %b %d %H:%M:%S UTC %Y")

        record = {
            "revision": lines[0],
            "start_utc": utc(lines[1]).isoformat() + "Z",
            "seconds": (utc(lines[-1]) - utc(lines[1])).total_seconds(),
            "python": lines[3],
            "numpy_scipy": lines[4],
            "exit": status,
            "rows": {},
        }
        if status:
            record["note"] = (
                "Laplace residual exceeded absolute acceptance with default relative quadrature tolerance. Retained and replaced by check-02."
            )
        manifest["runs"][folder.name] = record
        for file, count in files.items():
            rows = read(folder / (file + ".csv"))
            assert count is None or len(rows) == count
            record["rows"][file] = len(rows)
            if file in ("transfer", "higher"):
                spectra.extend(rows)
            if file == "rays":
                for r in rows:
                    if r["advance_bound_s"]:
                        assert float(r["advance_bound_s"]) >= float(r["best_advance_s"])
                    assert float(r["signed_s"]) > 0
                    np.testing.assert_allclose(
                        float(r["positive_s"]) - float(r["negative_s"]),
                        float(r["signed_s"]),
                        atol=1e-58,
                        rtol=1e-10,
                    )
            write(dest, file, rows)
    collect(spectra, dest)
    (dest / "manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    pack(*map(Path, sys.argv[1:]))
