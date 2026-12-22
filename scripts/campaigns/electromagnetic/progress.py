"""Read-only inventory of durable results and device time during evolution."""

import argparse
import json
from pathlib import Path
from time import time

from casimir_search.em.ranking import OBJECTIVES


def read_cache(root):
    entries = []
    with (root / "cache.jsonl").open() as f:
        for line in f:
            if line.endswith("\n"):
                entries.extend(json.loads(line))
    return entries


def leaders(rows):
    return {
        name: min(rows, key=lambda r, s=sign, k=name: r[k] * s)
        for name, sign in OBJECTIVES.items()
    }


def progress(root):
    limit = root / "verify.deadline"
    deadline = (
        int(limit.read_text())
        if limit.exists()
        else int((root / "start").read_text()) + 17985
    )
    rows = read_cache(root)
    if (root / "flux.json").exists():
        rows.extend(json.loads((root / "flux.json").read_text()).values())
    print("Seconds to deadline", int(deadline - time()))
    print(
        "Cached solves",
        len(rows),
        "device seconds",
        round(sum(r["seconds"] for r in rows), 2),
    )
    for gpu in (0, 1):
        pool = [r["pool"] for r in rows if r["device"] == gpu]
        if pool:
            print(
                "Device",
                gpu,
                "solves",
                len(pool),
                "max pool MiB",
                round(max(pool) / 2**20),
            )
    history = [
        r
        for p in sorted((root / "history").glob("*.json"))
        for r in json.loads(p.read_text())
    ]
    if history:
        print("Through", len(history), history[-1]["stage"], history[-1]["generation"])
        for name, r in leaders(history).items():
            print(name, r["index"], r["stage"], r["run"], r["chart"], r[name])
    for filename, key in (("refined", "fine"), ("verified", "target")):
        path = root / (filename + ".json")
        if path.exists():
            records = json.loads(path.read_text())
            if key in records[0]:
                best = min(records, key=lambda r: r[key]["mean"])
                print(
                    filename,
                    len(records),
                    best["index"],
                    best["chart"],
                    best[key]["mean"],
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    progress(p.parse_args().root)
