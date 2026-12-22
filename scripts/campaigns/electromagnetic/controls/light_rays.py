"""Score signed and clipped times in the finite and periodic tunnel archive."""

import csv
import sys
from pathlib import Path

import numpy as np
from scipy.constants import c
from scipy.interpolate import PchipInterpolator

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tunnel_analysis import harmonics, paths, read

from casimir_search.em.optics import (
    INDEX,
    fixed_window,
    phase_time,
    segment,
    segment_bound,
)


def write(root, tag, rows):
    with (root / (tag + ".csv")).open("x") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def scores(root):
    times = []
    windows = []
    values = []
    fields = [*paths().values(), *harmonics()]
    ids = {r["path"] for r, _, _ in fields}
    for r, z, f in fields:
        period = "eps" in r
        L = r["scale"] * 40
        k = r["path"]
        z = z.copy()
        z[abs(abs(z) - L / 2) < 1e-6] = np.sign(z[abs(abs(z) - L / 2) < 1e-6]) * L / 2
        bath = r.get("bath", 0)
        obs = f + bath
        left, right, best = segment(z, obs, L)
        spline = PchipInterpolator(z, obs)
        body = spline.integrate(-L / 2, L / 2)
        assert np.isclose(
            body,
            r.get("body", r["positive"] - r["negative"]) + L * bath,
            rtol=1e-6,
            atol=1e-6,
        )
        total = r["positive"] - r["negative"]
        assert np.isclose(r.get("complete", total), total)
        peak = obs[abs(z) <= L / 2].min()
        times.append(
            {
                "path": k,
                "model": "pitch" if period else "open",
                "material": r.get("metal", "PEC"),
                "family": r.get("name", "periodic"),
                "L_nm": L,
                "eps": r.get("eps"),
                "T": r.get("T", 0),
                "oxide": r.get("oxide", 0),
                "min_N": peak,
                "min_dn": peak * INDEX,
                "max_phase_speed_delta_m_s": -c * peak * INDEX,
                "start_nm": left,
                "end_nm": right,
                "best_advance_s": phase_time(best),
                "body_s": phase_time(body),
                "negative_s": phase_time(r["negative"]),
                "positive_s": phase_time(r["positive"]),
                "signed_s": phase_time(total),
                "signed_physical_s": phase_time(total) if not bath else None,
                "vacuum_body_s": L * 1e-9 / c,
                "advance_bound_s": segment_bound(right - left, 40)
                if best and not bath
                else None,
            }
        )
        for w in (20, 40, 80, 160, 320, 640, 1280, 2560, 5120):
            if w <= L:
                x, area = fixed_window(z, obs, L, w)
                windows.append(
                    {"path": k, "width_nm": w, "left_nm": x, "time_s": phase_time(area)}
                )
        if k in (
            "refine-410",
            "pair-2",
            "twist-71",
            "twist-95",
            "twist-51",
            "refine-827",
            "refine-852",
            "wave-25",
            "wave-2",
            "twist-140",
            "refine-767",
            "pair-11",
            "refine-422",
        ):
            inside = (z >= -L / 2 - 160) & (z <= L / 2 + 160)
            p = spline.antiderivative()
            for u, v in zip(z[inside], obs[inside], strict=True):
                values.append(
                    {
                        "path": k,
                        "z_nm": u,
                        "N": v,
                        "dn": INDEX * v,
                        "delay_s": phase_time(p(u) - p(z[inside][0])),
                    }
                )
    write(root, "rays", times)
    write(root, "windows", windows)
    write(root, "traces", values)
    trials = []
    for tag in ("grid", "refine", "search", "pair", "coated", "twist"):
        for r in read(tag):
            trials.append(
                {
                    "path": r["path"],
                    "q": r["q"],
                    "metal": r["metal"],
                    "T": r["T"],
                    "has_trace": int(r["path"] in ids),
                    "clipped_advance_s": phase_time(r["negative"]),
                    "clipped_delay_s": phase_time(r["positive"]),
                    "signed_s": phase_time(r["complete"]),
                    "body_s": phase_time(r["physical_body"]),
                }
            )
    write(root, "screen", trials)
    print("rays", len(times), "windows", len(windows), "screen", len(trials))
    for model in ("pitch", "open"):
        for metal in ("PEC", "Al"):
            a = [
                r
                for r in times
                if r["model"] == model and r["material"] == metal and not r["T"]
            ]
            if a:
                for key in ("best_advance_s", "signed_s"):
                    print(
                        model,
                        metal,
                        key,
                        sorted(
                            [(r[key], r["path"]) for r in a],
                            reverse=key == "best_advance_s",
                        )[:3],
                    )


if __name__ == "__main__":
    scores(Path(sys.argv[1]))
