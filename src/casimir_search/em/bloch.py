"""Coupling correction for the signed mean in a fixed spherical vacuum core.
Real vector spherical harmonics, tangential electric field amplitudes,
Bloch transform on a Bravais lattice with an optional basis.
"""

from functools import lru_cache
from itertools import product

import numpy as np
from scipy.constants import c, hbar, k
from scipy.spatial.transform import Rotation
from scipy.special import ive, kve, sph_harm_y

from .films import dispersion
from .runtime import CPU


def crystal(name):
    """Primitive lattice rows and Cartesian sites in nearest-neighbor units."""
    cell = np.eye(3)
    sites = np.zeros((1, 3))
    if name == "FCC":
        cell = (1 - cell) / np.sqrt(2)
    elif name == "BCC":
        cell = (1 - 2 * cell) / np.sqrt(3)
    elif name == "HCP":
        cell[1] = [0.5, np.sqrt(0.75), 0]
        cell[2, 2] = np.sqrt(8 / 3)
        sites = np.vstack([sites, (cell[0] + cell[1]) / 3 + cell[2] / 2])
    elif name != "SC":
        raise ValueError(name)
    return cell, sites


def neighbors(name, radius):
    basis, sites = crystal(name)
    n = int(np.ceil((radius + 1) * np.linalg.norm(np.linalg.inv(basis), axis=0).max()))
    indices = np.array(list(product(range(-n, n + 1), repeat=3)))
    for i, x in enumerate(sites):
        for j, y in enumerate(sites):
            vec = indices @ basis + y - x
            dist = np.linalg.norm(vec, axis=1)
            mask = (dist > 1e-8) & (dist <= radius + 1e-8)
            yield i, j, indices[mask], vec[mask]


def modes(L):
    l = np.concatenate([np.full(2 * j + 1, j) for j in range(1, L + 1)])
    m = np.concatenate([np.arange(-j, j + 1) for j in range(1, L + 1)])
    return l, m


def harmonics(L, points, deriv):
    l, m = modes(L)
    u = points[:, 2, None]
    phi = np.arctan2(points[:, 1], points[:, 0])[:, None]
    s = np.sqrt(1 - u * u)

    def real(Y):
        return np.where(m < 0, Y.imag, Y.real) * np.where(m == 0, 1, np.sqrt(2))

    args = l, abs(m), np.arccos(u), phi
    if not deriv:
        return real(sph_harm_y(*args))
    y, g = sph_harm_y(*args, diff_n=1)
    theta = np.stack((u * np.cos(phi), u * np.sin(phi), -s), axis=-1)
    azi = np.stack((-np.sin(phi), np.cos(phi), 0 * phi), axis=-1)
    grad = (
        theta * real(g[..., 0])[..., None] + azi * (real(g[..., 1]) / s)[..., None]
    ) / np.sqrt(l * (l + 1))[None, :, None]
    return real(y), grad, np.cross(points[:, None, :], grad)


@lru_cache(maxsize=256)
def rotations(L, directions):
    """Real orthogonal rotation matrices, common to electric and magnetic modes."""
    mu, w = np.polynomial.legendre.leggauss(L + 1)
    phi = np.arange(2 * L + 1) * 2 * np.pi / (2 * L + 1)
    xyz = np.column_stack(
        [(np.sqrt(1 - mu**2)[:, None] * f(phi)).ravel() for f in (np.cos, np.sin)]
        + [np.repeat(mu, len(phi))]
    )
    base = harmonics(L, xyz, False).T * np.repeat(w * 2 * np.pi / len(phi), len(phi))
    result = []
    for d in directions:
        r = Rotation.from_euler(
            "ZY", [np.arctan2(d[1], d[0]), np.arccos(np.clip(d[2], -1, 1))]
        ).as_matrix()
        result.append(base @ harmonics(L, xyz @ r, False))
    return np.array(result)


def slopes(l, x):
    i = ive(l + 0.5, x)
    e = kve(l + 0.5, x)
    return i, e, l + 1 + x * ive(l + 1.5, x) / i, x * kve(l + 1.5, x) / e - l - 1


def axial(L, order, dist, z, S):
    """Vector-wave addition along z. Project at radius s<S inside the empty ball."""
    l, m = modes(L)
    s = 0.47 * S
    mu, w = np.polynomial.legendre.leggauss(order)
    p = np.column_stack([np.sqrt(1 - mu * mu), np.zeros_like(mu), mu])
    xyz = s * p
    xyz[:, 2] -= dist
    r = np.linalg.norm(xyz, axis=1)
    y = xyz / r[:, None]
    Y, Z, X = harmonics(L, y, True)
    _, G, H = harmonics(L, p, True)
    # At phi=0 negative m gives the sine derivative. Interchange sine and
    # cosine sectors for the second half of the azimuthal integral.
    N = len(l)
    u = z[:, None]
    I, _, b, g = slopes(l, u * S)
    i, _, a, _ = slopes(l, u * s)
    radial = u[:, :, None] * r[None, :, None]
    # Decaying Riccati-Bessel recurrence with arbitrary r.
    v = radial
    ratio = np.exp(-u * (r - S))
    radial_e = []
    gout = []
    for j in range(1, L + 1):
        den = g[:, j * j - 2] if j > 1 else z * S
        ratio = ratio * (S / r) * (j + v[..., 0]) / (j + den[:, None])
        v = j + radial**2 / (j + v)
        radial_e.append(ratio)
        gout.append(v[..., 0])
    amp = np.stack(radial_e, axis=-1)[..., l - 1]
    ge = np.stack(gout, axis=-1)[..., l - 1]
    te = amp * (S / r[:, None])
    tm = amp * (S / r[:, None]) ** 2 / g[:, None, :]
    Zout = tm[..., None] * (
        ge[..., None] * Z - (np.sqrt(l * (l + 1)) * Y)[..., None] * y[:, None, :]
    )
    waves = np.concatenate([te[..., None] * X, Zout], axis=2)
    basis = (
        (np.concatenate([H, G], axis=1) * w[:, None, None])
        .transpose(1, 0, 2)
        .reshape(2 * N, -1)
    )
    M = basis @ waves.transpose(0, 1, 3, 2).reshape(len(z), -1, 2 * N)
    rev = np.r_[l * l + l - 1 - m, N + l * l + l - 1 - m]
    mm = np.tile(m, 2)
    M = (
        np.pi
        * (M + M[:, rev, :][:, :, rev] * np.where(mm[:, None] * mm[None, :] < 0, -1, 1))
        * (abs(mm[:, None]) == abs(mm[None, :]))
    )
    A = i / I * np.sqrt(S / s) * np.exp(u * (s - S))
    A = np.concatenate([A, A * a / b * S / s], axis=1)
    D = np.sqrt(np.concatenate([(u * S) ** 2 / (b + g), b * g / (b + g)], axis=1))
    return M * D[:, None, :] / (A * D)[:, :, None]


def shell(L, nm, t, d, z, step):
    """Exterior signed scattering and cap-normalized interior response per m."""
    r = d / (2 * nm)
    S = 0.5 + t / nm
    length = nm * 1e-9
    l = np.arange(1, L + 1)
    m = l * (l + 1)
    km = np.sqrt(z * z + dispersion(z, length, "Al")[0])[:, None]
    z = z[:, None]
    I, K, b, g = slopes(l, z / 2)
    _, _, bs, gs = slopes(l, z * S)
    i, e, H, G = slopes(l, km / 2)
    j, f, J, F = slopes(l, km * S)
    u, v, h, a = slopes(l, z * r)
    P = i / j * f / e * np.exp(-2 * km * (S - 0.5))
    beta = u / v * K / I * np.exp(-2 * z * (0.5 - r))
    kernel = (
        3
        * step
        * hbar
        * c
        / length**4
        / (8 * np.pi**2 * r**3)
        * beta
        * (h * h - m - (z * r) ** 2)
        / (h + a)
    )
    T = []
    W = []
    for pol, y in enumerate((1, (z / km) ** 2)):
        B = P * (y * H - b) / (y * G + b)
        adm = y * (J - F * B) / (1 + B)
        scat = (bs - adm) / (gs + adm) * (-gs / bs if pol else 1)

        def C(Z, y=y):
            load = y * (G - H * Z) / (1 + Z)
            return (load - g) / (load + b)

        cavity = C(P * (y * F - gs) / (y * J + gs))
        cap = C(P * F / J if pol else -P)
        T.append(scat)
        W.append((cap - cavity) * kernel * (1 + scat))
    idx = modes(L)[0] - 1
    return tuple(np.concatenate([v[:, idx] for v in group], axis=1) for group in (T, W))


def coupled(name, nm, t, d, gap, L, order, radius, q, cut, runtime=CPU):
    """Return TE, TM first round trip and full Bloch corrections in J/m³."""
    xp = runtime.xp
    step = 2 * np.pi * k * 300 * nm * 1e-9 / (hbar * c)
    z = np.arange(step, cut, step)
    T, W = shell(L, nm, t, d, z, step)
    if T.max() > 1e-11 or T.min() < -1.000000001:
        raise ArithmeticError("Non-passive shell")
    S = 0.5 + t / nm
    pitch = 2 * S + gap / nm
    total = np.zeros((2, 2))
    basis = len(crystal(name)[1])
    size = T.shape[1]
    N = size * basis
    worst = 0.0
    for sl, U, err in translations(name, L, order, radius, q, z, S, pitch, runtime):
        worst = max(worst, err)
        nb = len(z[sl])
        a = xp.asarray(np.tile(np.sqrt(-T[sl]), basis))
        A = U * a[:, None, :, None] * a[:, None, None, :]
        eye = xp.eye(N)
        with runtime.errors():
            inv = xp.linalg.inv(eye + A)
        # Exclude first-order image aliases analytically. L=U-U a (1+aUa)^-1 a U.
        V = U * a[:, None, None, :]
        for j, X in enumerate((V, V @ inv)):
            diag = -(X * V.conj()).real.sum(-1).mean(1)
            vals = diag.reshape(nb, basis, size).mean(1) * xp.asarray(W[sl])
            total[j] += runtime.host(vals.reshape(nb, 2, -1).sum(axis=(0, 2)))
        del V, X, inv, U, A
    runtime.sync()
    if not np.isfinite(total).all() or worst > 1e-5:
        raise ArithmeticError((total, worst))
    return total, worst


def translations(name, L, order, radius, q, z, S, pitch, runtime):
    xp = runtime.xp
    size = 2 * L * (L + 2)
    basis = len(crystal(name)[1])
    N = size * basis
    cloud = list(neighbors(name, radius))
    phases = np.array(list(product(np.arange(q) / q, repeat=3)))
    table = {}
    # Limit storage for rotated translations and batched inverses.
    batch = min(12, max(1, int(1.6e8 / (16 * N * N * len(phases)))))
    worst = 0
    for start in range(0, len(z), batch):
        sl = slice(start, start + batch)
        nb = len(z[sl])
        U = xp.empty((nb, len(phases), N, N), dtype=xp.complex128)
        for i, j, ids, vec in cloud:
            dist = np.round(np.linalg.norm(vec, axis=1), 10)
            block = xp.zeros((nb, len(phases), size * size), dtype=xp.complex128)
            for D in np.unique(dist):
                if D not in table:
                    table[D] = axial(L, order, D * pitch, z, S)
                mask = dist == D
                R = xp.asarray(
                    rotations(
                        L,
                        tuple(
                            map(
                                tuple,
                                vec[mask] / np.linalg.norm(vec[mask], axis=1)[:, None],
                            )
                        ),
                    )
                )
                F = xp.asarray(table[D][sl])
                n = size // 2
                V = xp.empty((nb, len(R), size, size))
                for a, b in product([0, n], repeat=2):
                    V[:, :, a : a + n, b : b + n] = (
                        R @ F[:, None, a : a + n, b : b + n] @ R.swapaxes(1, 2)
                    )
                phase = xp.asarray(np.exp(2j * np.pi * (phases @ ids[mask].T)))
                block += phase @ V.reshape(nb, len(R), -1).astype(xp.complex128)
            U[:, :, i * size : (i + 1) * size, j * size : (j + 1) * size] = (
                block.reshape(nb, len(phases), size, size)
            )
        adj = U.swapaxes(2, 3).conj()
        worst = max(worst, float(xp.max(xp.abs(U - adj))))
        U = (U + adj) * 0.5
        yield sl, U, worst
        del U, adj
