"""Thermal and radial-film controls for truncated periodic profiles."""

import sys
from pathlib import Path

from tunnel_grid import campaign


def cases():
    for count in (1, 8, 32):
        for eps in (0, 0.0002685791502314169, 0.02):
            for T in (0, 77, 300):
                for oxide in (0, 3):
                    yield f"ripple_{count}_{eps}", count * 3.125, 2, "Al", T, oxide


if __name__ == "__main__":
    campaign(Path(sys.argv[1]), cases())
