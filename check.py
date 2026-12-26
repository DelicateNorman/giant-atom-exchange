"""Separate finite support enumeration, integral, and rejection checks."""

import copy
import json
from itertools import combinations
from pathlib import Path

import mpmath as mp
import numpy as np
from verify import audit


def finite(data):
    for m, d in enumerate(data, 1):
        n = 2 * m + 1
        s = np.arange(n)
        moment = (-1.0) ** s * (np.linspace(-1.0, 1.0, n) ** np.arange(m)[:, None])
        system = np.vstack((np.ones(n), moment))
        rows = []
        for col in combinations(range(n), m + 1):
            # All moment minors are nonzero. Use signed cofactors.
            block = moment[:, col]
            a = np.array(
                [
                    (-1) ** i * np.linalg.det(np.delete(block, i, axis=1))
                    for i in range(m + 1)
                ]
            )
            if min(a) > 0 or max(a) < 0:
                row = np.zeros(n)
                row[list(col)] = a / sum(a)
                rows.append(row)
        p = np.array(rows)
        assert len(p) == d["count"] and abs(system[1:] @ p.T).max() < 1e-10
        phase = np.abs(2 * s[:, None] - 2 * s - 1) * np.pi / 2
        J = p @ np.sin(phase) @ p.T
        for key, value in [("diag", J.diagonal().max()), ("pair", abs(J).max())]:
            assert abs(float(mp.mpf(d[key])) - value) < 1e-11
    print("Cofactor and sine checks passed for seven orders.")


def independent():
    mp.mp.dps = 55
    w = mp.expj(2 * mp.pi / 3)

    def f(theta):
        z = mp.expj(theta)

        def profile(t):
            return (1 - w + (1 - w * w) * ((1 - t) * z + t / z**2)) / 3

        return mp.re(2 * profile(0) * mp.conj(profile(mp.mpf(1) / 6)) / (1 + z))

    v = mp.quad(f, [0, mp.pi / 3, 2 * mp.pi / 3]) / mp.pi
    assert abs(
        v - (16 * mp.pi - mp.sqrt(3) * (9 + 4 * mp.log(2))) / (36 * mp.pi)
    ) < mp.mpf("1e-47")
    assert mp.mpf("0.26415") < v < mp.mpf("0.26416")
    print("Frequency integral", mp.nstr(v, 32))


def controls(data):
    count = 0
    for k in range(7):
        for key, change in [
            ("p", [-1] * len(data[k]["p"])),
            ("q", [0] * len(data[k]["q"])),
            ("count", False),
            ("diag", "0"),
            ("pair", "1"),
            ("q", [1] + [0] * (2 * k + 2)),
        ]:
            trial = copy.deepcopy(data)
            trial[k][key] = change
            try:
                audit(trial)
            except ValueError:
                count += 1
            else:
                raise AssertionError("accepted wrong row")
    for k in range(1, 7):
        trial = copy.deepcopy(data)
        trial[k]["q"] = trial[k]["p"]
        try:
            audit(trial)
        except ValueError:
            count += 1
        else:
            raise AssertionError("accepted diagonal pair")
    print("Rejected", count, "altered inputs.")


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("bench.json").read_text())
    finite(data)
    independent()
    controls(data)
