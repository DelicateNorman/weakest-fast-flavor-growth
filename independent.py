"""Separate checks using finite beam matrices and logarithmic lattice sums."""

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.linalg import eigvals
import json


def beams():
    v = np.array([0.578, 0.087, 0.012, 0.0017])
    p = np.array([0.0, 0.0, 1.48, 1.91]) * v
    p[:2] = np.linalg.solve([[1.0, 1.0], v[:2]], [1 - p.sum(), 0.5 - p @ v])
    m = 1 / (p @ (1 / v))
    assert min(p) > 0
    return m, v, m * p / v


def rate(r, v, p):
    den = 1 + (np.asarray(r)[..., None] * v) ** 2
    z = r * ((1 - v**2) * p / den).sum(axis=-1)
    return z + np.sqrt(z * z + 4 * (p / den).sum(axis=-1))


def spectrum(k, v, h):
    t = np.r_[v, -v]
    signed = np.r_[h, -h]
    return eigvals(k * np.diag(t) - (1 - np.outer(t, t)) * signed)


def main():
    m, v, h = beams()
    p = v * h / m
    assert max(abs(h.sum() - 1), abs(h @ v - m), abs(h @ v**2 - m / 2)) < 1e-14
    print("trial m and h", round(m, 10), h.round(9))
    print("local peaks r, scaled rate and matrix growth")
    for lo, hi in [(0, 5), (5, 30), (30, 200), (200, 1500)]:
        opt = minimize_scalar(
            lambda r: -rate(r, v, p), bounds=(lo, hi), method="bounded"
        )
        r, y = opt.x, -opt.fun
        assert lo + 0.1 < r < hi - 0.1
        k = r * y * m
        z = spectrum(k, v, h)
        print(f"{r:.7f} {y:.9f} {max(z.imag):.9f}")
        assert min(abs(z - 1j * m * y)) < 1e-10
    for k in np.r_[0, np.geomspace(0.001, 1000, 120)]:
        assert max(spectrum(-k, v, h).imag) <= 2 * m + 1e-10
    assert abs(max(spectrum(0, v, h).imag) - 2 * m) < 1e-12
    print("negative and zero wave number checks passed")
    data = json.load(open("bench.json"))
    from fractions import Fraction

    r = np.r_[0, np.geomspace(1e-4, 1e4, 15000)]
    for key, a in [("upper", 0.5), ("tilt", 0.54)]:
        x, p = map(lambda s: float(Fraction(s)), data[key])
        V = np.array([x, (a - p * x) / (1 - p)])
        Z = rate(r, V, np.array([p, 1 - p]))
        print("grid peaks", key, round(max(Z), 8))
    print("lattice identities h, f(h), pressure, 2h/(2.46 f(h))")
    for h in (0.3, 0.7, 1.8, 2.0, 4.0):
        t = np.arange(-200, 201)

        def f(u):
            v = np.exp(-abs(t * u))
            return 1 / (2 * v / (1 + v * v)).sum()

        assert abs(f(h) - h / np.pi * f(np.pi**2 / h)) < 1e-13
        u = t * h
        q = np.exp(-abs(u))
        pressure = f(h) ** 2 * np.sum(2 * t * np.tanh(u) * q / (1 + q * q))
        assert abs(pressure - (f(h + 1e-5) - f(h - 1e-5)) / 2e-5) < 1e-9
        print(h, round(f(h), 9), round(pressure, 9), round(2 * h / (2.46 * f(h)), 8))


if __name__ == "__main__":
    main()
