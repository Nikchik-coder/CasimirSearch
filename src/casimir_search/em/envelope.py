"""Finite quadrature relaxation of the imaginary-frequency Green operator ordering."""


class Envelope:
    def __init__(self, w, rt):
        self.xp = rt.xp
        self.rows = []
        self.sqrtw = self.xp.repeat(self.xp.sqrt(self.xp.asarray(w)), 6)

    def add(self, k, w, matrix):
        """Gram order [probe, electric or magnetic, axis]. Matrix includes dκ/(2π)."""
        xp = self.xp
        g = matrix * self.sqrtw[:, None] * self.sqrtw[None, :]
        h = (g + g.T) * 0.5
        lam, b = xp.linalg.eigh(h)
        # Negative eigenvalues and asymmetry diagnose discretization errors.
        a = b * xp.sqrt(xp.maximum(lam, 0))
        signs = xp.tile(xp.asarray([1.0, 1.0, 1.0, -1.0, -1.0, -1.0]), len(h) // 6)
        vals = xp.linalg.eigvalsh(a.T @ (signs[:, None] * a))
        self.rows.append(
            [
                float(k),
                float(w),
                float(xp.minimum(vals, 0).sum()),
                float(-xp.minimum(lam, 0).sum()),
                float(xp.linalg.norm(h - g)),
                float(signs @ xp.diag(g)),
            ]
        )

    def summary(self):
        return {
            key: sum(r[i] for r in self.rows)
            for i, key in enumerate(
                ("relaxation", "clipped", "skew", "envelope_trace"), 2
            )
        }
