"""Re-embed the numerical tables for the standalone Phase 2 report."""

import csv
import json
from pathlib import Path


def data(rows):
    for row in rows:
        record = {}
        for key in (
            "shape",
            "axis",
            "faces",
            "grid",
            "order",
            "cutoff",
            "extent",
            "mean_pass",
            "mean",
            "mean_step",
            "negative_energy",
            "negative_energy_step",
            "negative_volume",
            "negative_volume_step",
        ):
            value = row[key]
            if key in ("shape", "axis") or value == "unbounded":
                record[key] = value
            elif not value:
                record[key] = None
            else:
                record[key] = float(value)
        yield record


def refresh(folder):
    report = folder / "report.html"
    start = '<script type="application/json" id="series">'
    before, body = report.read_text().split(start)
    _, after = body.split("</script>", 1)
    with (folder / "convergence.csv").open(newline="") as stream:
        payload = json.dumps(
            list(data(csv.DictReader(stream))), separators=(",", ":"), allow_nan=False
        )
    report.write_text(
        before + start + payload.replace("},", "},\n") + "</script>" + after
    )


if __name__ == "__main__":
    refresh(
        Path(__file__).resolve().parents[3] / "results/electromagnetic/convergence-01"
    )
