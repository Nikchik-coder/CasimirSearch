"""Package the analytical controls as an offline, interactive reader."""

import argparse
import csv
import json
from pathlib import Path


def build(folder):
    data = {}
    for name in ("string", "bounds", "matched", "modes"):
        with (folder / f"{name}.csv").open() as stream:
            data[name] = list(csv.DictReader(stream))
    template = Path(__file__).with_name("view.html").read_text(encoding="utf-8")
    (folder / "report.html").write_text(
        template.replace("__DATA__", json.dumps(data).replace("<", r"\u003c")),
        encoding="utf-8",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    build(parser.parse_args().folder)
