"""Print the six-body seed and an equal-volume sphere control as JSON."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from casimir_search.geometry import staggered_triples


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "config",
        nargs="?",
        type=Path,
        default=Path(__file__).parent / "configs" / "staggered.json",
    )
    args = parser.parse_args()
    try:
        params = json.loads(args.config.read_text(encoding="utf-8"))
        candidate = staggered_triples(**params)
        control = staggered_triples(**dict(params, aspect_ratio=1.0, tilt_deg=0.0))
    except (OSError, ValueError, TypeError, OverflowError) as error:
        parser.error(str(error))

    layouts = {
        "parameters": params,
        "candidate": [asdict(body) for body in candidate],
        "sphere_control": [asdict(body) for body in control],
    }
    print(json.dumps(layouts, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
