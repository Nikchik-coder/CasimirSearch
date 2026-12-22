"""Create the self-contained comparison. No network calls or live model."""

import csv
import json
import sys
from pathlib import Path


def parse(x):
    try:
        return float(x)
    except ValueError:
        return x


def build(root):
    def get(name, q=None):
        with (root / (name + ".csv")).open() as f:
            return [
                {k: parse(v) for k, v in r.items()}
                for r in csv.DictReader(f)
                if q is None or r["q"] == str(q)
            ]

    goals = ["energy", "nec", "specific"]
    verified = get("verified", 1)
    profiles = get("profiles")
    zeros = get("zeros", 1)
    for r in verified:

        def match(v, r=r):
            return v["tag"] == r["tag"] and v["nm"] == r["nm"] and v["T"] == r["T"]

        r["points"] = [
            [
                v[k]
                for k in (
                    "radius_nm",
                    "energy",
                    "null_r",
                    "null_t",
                    "electric",
                    "magnetic",
                )
            ]
            for v in profiles
            if match(v)
        ]
        r["zeros"] = {v["field"]: v["radius_nm"] for v in zeros if match(v)}
    boards = []
    grid = get("grid")
    metrics = [
        "nm",
        "t",
        "target",
        "energy",
        "nec",
        "specific",
        "positive",
        "positive_nec",
        "kg_m3",
    ]
    table = []
    fits = get("thermal_films", 1)
    for T in (4, 20, 77, 150, 225, 300):
        for g in goals:
            leader = next(v for v in verified if v["T"] == T and v["tag"] == g)
            best = [
                leader[k if k in ("nm", "t", "target") else "all_" + k] for k in metrics
            ]
            table.append([T, g, "verified", 1, *best])
            pool = sorted(
                [row for row in grid if row["T"] == T], key=lambda row: -row[g]
            )
            for i, line in enumerate(pool[:10], 1):
                table.append([T, g, "grid", i, *(line[k] for k in metrics)])
            for kind, oxide in [("evap", 0), ("evap", 2), ("Al", 2), ("hydro", 0)]:
                rows = [
                    r
                    for r in fits
                    if r["T"] == T
                    and r["goal"] == g
                    and r["kind"] == kind
                    and r["oxide"] == oxide
                ]
                boards.append(max(rows, key=lambda r: r[g]))
    with (root / "leaders.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["T", "objective", "study", "rank", *metrics])
        writer.writerows(table)
    lattice = [r for r in get("coupled") if r["key"].startswith("high-")]
    data = {
        "designs": verified,
        "films": boards,
        "lattice": lattice,
        "free": get("free"),
        "shapes": get("shapes", 2),
        "array": get("array"),
        "coatings": get("coating", 1),
        "web": get("web"),
    }
    s = Path(__file__).with_name("device_view.html").read_text()
    (root / "report.html").write_text(
        s.replace(
            "DEVICE_DATA", json.dumps(data, allow_nan=False, separators=(",", ":"))
        )
    )


if __name__ == "__main__":
    build(Path(sys.argv[1]))
