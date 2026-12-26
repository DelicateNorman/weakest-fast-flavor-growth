"""Exact rational certificates using Bernstein subdivision. Python standard library only."""

import json
from fractions import Fraction as F
from math import comb
from itertools import zip_longest
from copy import deepcopy


def need(yes):
    if not yes:
        raise ValueError("inconclusive certificate")


def plus(a, b):
    return [u + v for u, v in zip_longest(a, b, fillvalue=0)]


def times(a, b):
    c = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def scale(a, s):
    return [v * s for v in a]


def positive(a, ray):
    # On a ray use x=t/(1-t) and multiply by (1-t)^degree.
    d = len(a) - 1
    if ray:
        b = [a[k] / F(comb(d, k)) for k in range(d + 1)]
    else:
        b = [
            sum(a[k] * F(comb(i, k), comb(d, k)) for k in range(i + 1))
            for i in range(d + 1)
        ]

    def visit(v, depth):
        if min(v) > 0:
            return 1
        need(v[0] > 0 and v[-1] > 0 and depth < 32)
        left = [v[0]]
        right = [v[-1]]
        while len(v) > 1:
            v = [(u + w) / 2 for u, w in zip(v, v[1:])]
            left.append(v[0])
            right.append(v[-1])
        return visit(left, depth + 1) + visit(right[::-1], depth + 1)

    return visit(b, 0)


def ratio(a, b):
    need(len(a) == 2)
    v, p = map(F, a)
    w = (b - p * v) / (1 - p)
    need(0 < v < b < w <= 1 and 0 < p < 1)
    return [(v, p), (w, 1 - p)]


def upper(y, Z, gap):
    P = [y * y - gap]
    Q = [F(1)]
    for v, p in Z:
        A = [4, 2 * y * (1 - v * v)]
        B = [1, 0, v * v]
        P = plus(times(P, B), scale(times(A, Q), -p))
        Q = times(Q, B)
    return positive(P, True)


def verify(d):
    need(set(d) == {"lo", "hi", "slope", "dual", "upper", "tilt", "majorant"})
    l, h, c = map(F, [d["lo"], d["hi"], d["slope"]])
    need(l == F(2459, 1000) and h == F(493, 200) and c > 0)
    weights = [(F(t), F(p)) for t, p in d["dual"]]
    need(1 <= len(weights) <= 8 and all(t > 0 and p > 0 for t, p in weights))
    need(sum(p for t, p in weights) == 1)
    P = [-l * l - c / 2, c]
    Q = [F(1)]
    for r, p in weights:
        A = [4 + 2 * r * l, 0, -2 * r * l]
        B = [1, 0, r * r]
        P = plus(times(P, B), scale(times(A, Q), p))
        Q = times(Q, B)
    n = [positive(P, False)]
    n.append(upper(h, ratio(d["upper"], F(1, 2)), F(0)))
    n.append(upper(l, ratio(d["tilt"], F(27, 50)), F(2, 5)))
    a, b = map(F, d["majorant"])
    need(a > 0 and b > 0)
    for y in (l, h):
        P = plus(times([a, b], [y, 2, y]), [0, -1, -y])
        n.append(positive(P, True))
    need(b / 2 + (2 * h * a + b * (h * h - 4)) / 10 < F(31, 100))
    return n


def main():
    data = json.load(open("bench.json"))
    print("verified counts of positive Bernstein intervals", verify(data))
    for name, value in [
        ("lo", "12/5"),
        ("hi", "5/2"),
        ("slope", "10"),
        ("dual", []),
        ("upper", ["1/10", "1/10"]),
        ("tilt", ["1/10", "1/10"]),
        ("majorant", ["3/10", "11/50"]),
    ]:
        altered = deepcopy(data)
        altered[name] = value
        try:
            verify(altered)
        except ValueError:
            continue
        raise ArithmeticError("accepted mutation")
    print("seven altered inputs rejected")


if __name__ == "__main__":
    main()
