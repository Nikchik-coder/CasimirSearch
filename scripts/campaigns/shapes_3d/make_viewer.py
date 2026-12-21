import csv
import json
from pathlib import Path

import numpy as np

from casimir_search.field3d import geometry

data = {}
for key, source, geom, n in [
    ("staggered", "refined", "verified", 256),
    ("aligned", "aligned", "aligned", 192),
]:
    data[key] = {}
    with open(source + "/checks.csv") as f:
        for row in csv.DictReader(f):
            if int(row["n"]) != n:
                continue
            label = row["design"]
            c, A = geometry(
                np.loadtxt(f"{geom}/{label}.csv", delimiter=",", skiprows=1)
            )
            info = {"bodies": list(zip(c.tolist(), A.tolist())), "h": float(c[0, 2])}
            for m in ["minimal", "conformal"]:
                info[m] = [
                    float(row[k + "_" + m])
                    for k in ("volume", "solo_sum", "axis_integral")
                ]
            for k, fx, end in [("axis", "axis", 3), ("sample", "volume", 3)]:
                info[k] = (
                    np.loadtxt(f"{source}/{label}_{fx}.csv", delimiter=",", skiprows=1)[
                        :, :end
                    ]
                    .round(11)
                    .tolist()
                )
            data[key][label] = info
    assert len(data[key]) == 2
with Path("Casimir-3D.html").open("x") as out:
    out.write(
        Path(__file__)
        .with_name("viewer.html.in")
        .read_text()
        .replace("__DATA__", json.dumps(data, separators=(",", ":")))
    )
