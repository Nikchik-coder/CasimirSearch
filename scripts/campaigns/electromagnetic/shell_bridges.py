"""Common-scale comparisons, a handle, staggered covers, and a field-operator relaxation."""

import json
import sys
from dataclasses import replace
from pathlib import Path

from pec_trial import Devices
from shell_field import Level, Series, calibrate

from casimir_search.em.shell import Shell


def finalists(root):
    data = json.loads((root / "study.json").read_text())
    if data["stage"] != "complete":
        raise RuntimeError("Search still running")
    out = {}
    for row in data["records"]:
        if row["level"] == "fine18":
            name = row["name"]
            s = Shell(**data["inputs"][name])
            out[name] = replace(s, matched=bool(s.modes))
    return out


def experiment(q):
    parent = {"A": Shell(0.15)}
    for g, n, order in [
        (3, 12, 24),
        (4, 16, 28),
        (4, 18, 28),
        (5, 18, 32),
        (6, 18, 36),
    ]:
        for method in ("dual", "rwg"):
            q.run(
                f"{method}-{n}-{g}",
                Level(n, g, order, 44.0, 6, solver=method, bound=True),
                parent | {"sphere": Shell(0.0)},
            )
    # Fixed expansion factor and same spherical mesh coordinates within each pair.
    root = q.lab.root.parent
    cases = finalists(root / "free-01") | finalists(root / "targets-01")
    for n in (12, 18):
        q.run(f"matched{n}", Level(n, 5, 28, 40.0, 6), cases)
    open_cases = {k: s for k, s in cases.items() if s.kind != "A"}
    q.run("matched-flux", Level(16, 5, 28, 40.0, 6, True, solver="bdm"), open_cases)
    unusual = parent | {
        "handle": Shell(0.15, feature="handle"),
        "overlap": Shell(0.15, feature="overlap", port=0.10, local=True),
        "perforated": Shell(0.15, port=0.10, local=True),
    }
    for n in (12, 14, 16):
        for method in ("rwg", "bdm"):
            q.run(
                f"pilot-{method}{n}",
                Level(n, 5, 28, 40.0, 6, method == "bdm", solver=method),
                unusual,
            )
    # Integration accuracy and source-depth sensitivity of all finalists for the original target.
    data = json.loads((root / "free-01" / "study.json").read_text())
    selected = {
        "exact-" + k: Shell(**data["inputs"][k])
        for k in cases
        if k.split("-")[0] == "A"
    }
    q.run(
        "accurate",
        Level(18, 6, 40, 48.0, grade=0.40, solver="dual", spectral=True),
        selected,
    )
    q.save("complete")


if __name__ == "__main__":
    with Devices(Path(sys.argv[1])) as lab:
        calibrate(lab, ("rwg", "dual", "bdm"))
        experiment(Series(lab))
