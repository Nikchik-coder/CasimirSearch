"""Paired independent confirmation of the open-layer derivative."""

from convex_study import run


def plan():
    for stage, (dx, depth, grid, order, cut) in enumerate(
        [
            (0.108, 0.14, 10, 26, 38),
            (0.082, 0.14, 12, 32, 44),
            (0.066, 0.14, 16, 40, 52),
            (0.066, 0.11, 16, 40, 52),
        ]
    ):
        for angle in [50, 70] if stage < 3 else [70]:
            for delta in (
                (0.0, 0.05, 0.001, 0.01)
                if angle == 70 and stage in (1, 2)
                else (0.0, 0.05)
            ):
                yield (
                    f"dual{angle}-{stage}-{delta}",
                    (f"dual-{dx}-{depth}", angle, grid, delta, order, cut),
                )
    for angle in (50, 70):
        for delta in (0.0, 0.05, 0.001, 0.01):
            yield f"bowl{angle}-2-{delta}", (f"bowl{angle}", 20, 16, delta, 44, 55)


if __name__ == "__main__":
    run(plan())
