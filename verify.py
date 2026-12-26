"""Exact finite vertices and outward fixed-point bounds for an infinite pair."""

import json
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import gcd, lcm, prod
from pathlib import Path

from flint import arb, ctx


def require(b):
    if not b:
        raise ValueError("check failed")


def vertices(m):
    for gaps in combinations_with_replacement(range(m // 2 + 1), m):
        sites = [i + 2 * d for i, d in enumerate((0,) + gaps)]
        denominators = [prod(abs(j - k) for k in sites if j != k) for j in sites]
        common = lcm(*denominators)
        weights = [common // v for v in denominators]
        scale = gcd(*weights)
        for h in range(2 * m + 1 - sites[-1]):
            row = [0] * (2 * m + 1)
            for j, w in zip(sites, weights):
                row[j + h] = w // scale
            yield row


def check_row(p, m):
    require(type(p) is list and len(p) == 2 * m + 1)
    require(all(type(w) is int and w >= 0 for w in p))
    require(sum(p) > 0 and gcd(*p) == 1)
    for k in range(m):
        require(sum((-1) ** j * j**k * w for j, w in enumerate(p)) == 0)


def transform(p):
    a = 0
    out = []
    for w in p:
        a = w - a
        out.append(2 * a)
    require(a == 0)
    return out


def opt(m):
    rows = list(vertices(m))
    for p in rows:
        check_row(p, m)
    diag = max(F(sum(w * w for w in p), sum(p) ** 2) for p in rows)
    best = F(0)
    for p in rows:
        c = transform(p)
        for q in rows:
            n = abs(sum(x * y for x, y in zip(c, q)))
            d = sum(p) * sum(q)
            if n * best.denominator > d * best.numerator:
                best = F(n, d)
    return len(rows), diag, best


def audit(data):
    require(type(data) is list and len(data) == 7)
    for m, doc in enumerate(data, 1):
        require(type(doc) is dict and set(doc) == {"p", "q", "diag", "pair", "count"})
        p = doc["p"]
        q = doc["q"]
        check_row(p, m)
        check_row(q, m)
        count, diag, val = opt(m)
        require(doc["diag"] == str(diag) and doc["pair"] == str(val))
        require(type(doc["count"]) is int and doc["count"] == count)
        require(
            abs(sum(x * y for x, y in zip(transform(p), q))) * val.denominator
            == sum(p) * sum(q) * val.numerator
        )


def tail():
    ctx.prec = 192
    A = 3 * arb(3).sqrt() / (2 * arb.pi())
    C = (4 - 2 * A) / 9
    require(arb("0.2606681") < C < arb("0.2606682") and C * 5 / 3 < arb("0.43445"))
    require(1 / arb(3) - C < arb("0.07267") and A < arb("0.828"))
    S = 10**26
    L = int((A * S).floor().unique_fmpz())
    require(L < A * S < L + 1)
    R = 524288

    # Lower masses in units 1/S. Floor both numerators using A >= L/S.
    def mass(j, h):
        if j == 0:
            return S // 3
        if j == 1:
            return S * (6 - h) // 18
        if j == -2:
            return S * h // 18
        if j % 3 != 2:
            return 0
        return L * ((2 - h) * j + 4) // (6 * j * (j - 1) * (j + 2))

    a = b = left = sgn = twice = 0
    for j in range(-R, R + 1):
        u, v = mass(j, 0), mass(j, 1)
        require(u >= 0 and v >= 0)
        a += u
        b += v
        sign = 1 - 2 * (j % 2)
        left += sign * u
        sgn += sign * v
        twice += 2 * sign * v * left
    value = twice - left * sgn
    err = S * S - a * b
    require(
        0 < err
        and (value - err) * 100000 > 26415 * S * S
        and (value + err) * 100000 < 26416 * S * S
    )
    print(
        "Fixed-point enclosure, units 1e-10:",
        (value - err) * 10**10 // S**2,
        -(-(value + err) * 10**10 // S**2),
    )


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("bench.json").read_text())
    audit(data)
    for m, d in enumerate(data, 1):
        print(m, d["count"], d["diag"], d["pair"])
    tail()
