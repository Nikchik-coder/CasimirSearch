"""Refresh the standalone report's data from the audited numeric tables."""

import csv
import json
from pathlib import Path


def data(folder):
    def read(name):
        with (folder / f"{name}.csv").open(newline="") as stream:
            return list(csv.DictReader(stream))

    mesh = []
    for r in read("runs"):
        if (
            r["worker"].startswith("study")
            and r["shape"] in ("flat", "bowls")
            and r["part"] == "all"
            and r["grid"] == "10"
            and r["order"] == "32"
            and r["method"] == "full"
            and int(r["faces"]) in (1024, 2304, 4096, 6400, 9216, 12544)
            and not r["max_abs_direct_error"]
        ):
            mesh.append(
                [r["shape"], int(r["faces"]), float(r["grading"]), float(r["mean"])]
            )
    edge = []
    for r in read("outer_layers"):
        if r["grid"] == "20" and float(r["z"]) >= 0.14249:
            edge.append(
                [
                    int(r["faces"]),
                    float(r["grading"]),
                    float(r["z"]),
                    float(r["min"]),
                    float(r["mean"]),
                    float(r["max"]),
                    float(r["negative_fraction"]),
                ]
            )
    if len(mesh) != 24 or len(edge) != 85:
        raise ValueError("Incomplete panel tables")
    return {"mesh": sorted(mesh), "edge": sorted(edge)}


def refresh(folder):
    report = folder / "report.html"
    start = '<script type="application/json" id="data">'
    a, b = report.read_text().split(start)
    _, c = b.split("</script>", 1)
    payload = json.dumps(data(folder), separators=(",", ":"), allow_nan=False)
    report.write_text(a + start + payload + "</script>" + c)


if __name__ == "__main__":
    refresh(
        Path(__file__).resolve().parents[3] / "results/electromagnetic/quadrature-01"
    )
