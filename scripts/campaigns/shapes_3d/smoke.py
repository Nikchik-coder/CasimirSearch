"""Small CPU sanity suite and optional CPU vs GPU agreement gate."""

import argparse

import numpy as np

from casimir_search.field3d import (
    HIGH,
    LOW,
    R0,
    cylinder,
    geometry,
    objective,
    regular,
    sphere_exact,
    sphere_test,
    stress,
    whole_ray,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gpu", action="store_true")
    args = parser.parse_args()
    rng = np.random.default_rng(550)
    d = rng.uniform(LOW, HIGH, (6, 5))
    centers, axes = geometry(d)
    np.testing.assert_allclose(np.linalg.det(axes), R0**3, rtol=1e-12)
    assert (
        np.min(
            np.linalg.norm(centers[:, :2], axis=1) - np.linalg.norm(axes[:, 0], axis=1)
        )
        > 0.99999999
    )
    np.testing.assert_allclose(sphere_test(96, nf=24), sphere_exact(), rtol=0.001)
    q = cylinder(2, 8, 4)
    np.testing.assert_allclose(q[1].sum(), 1.0)
    a = objective(regular(1.05, -0.25, 0.18), q, n=32, nf=16, improved=True)
    b = objective(regular(1.065), q, n=32, nf=16, improved=True)
    assert a[0] < b[0] < 0 and a[1] < b[1] < 0
    p, w = whole_ray(48)
    res = w @ stress(
        geometry(regular(1.05, -0.25, 0.18)), p, n=32, nf=20, improved=True
    )
    assert res.min() > 0 and abs(res[0] - res[1]) < 2e-8
    print("CPU checks passed.", flush=True)
    if args.gpu:
        import cupy

        print("GPU", cupy.cuda.runtime.getDeviceProperties(0)["name"], flush=True)
        for test in (d, regular(1.05, -0.25, 0.18)):
            opts = {"n": 64, "nf": 20, "improved": True, "eta": 0.65}
            ref = stress(geometry(test), q[0], **opts)
            test_gpu = stress(geometry(test), q[0], gpu=True, **opts)
            print(
                "Max absolute stress difference",
                float(np.max(np.abs(test_gpu - ref))),
                flush=True,
            )
            np.testing.assert_allclose(test_gpu, ref, rtol=2e-6, atol=2e-10)
        print("CPU and GPU agree for these small tests.")


if __name__ == "__main__":
    main()
