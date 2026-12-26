import json
from fractions import Fraction as F
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

path = Path(__file__).parent
rows = json.loads((path / "bench.json").read_text())
fig, axs = plt.subplots(1, 2, figsize=(10.2, 3.35), constrained_layout=True)
c = ["#00746d", "#ca572c"]
for a in axs:
    a.spines[["right", "top"]].set_visible(False)
    a.grid(axis="y", color="#dee6ea")
    a.set_axisbelow(True)
for i, t in enumerate([0, 1 / 6]):
    j = np.arange(-7, 8)
    p = np.zeros(len(j))
    p[j == 0] = 1 / 3
    p[j == 1] = (1 - t) / 3
    p[j == -2] = t / 3
    x = j[j % 3 == 2]
    p[j % 3 == 2] = (
        np.sqrt(3) / (2 * np.pi) * ((1 - 3 * t) * x + 2) / (x * (x - 1) * (x + 2))
    )
    axs[0].bar(
        j + (i - 0.5) * 0.38,
        p,
        width=0.37,
        color=c[i],
        label=["A,  t = 0", "B,  t = 1/6"][i],
    )
    k = ["diag", "pair"][i]
    axs[1].plot(
        range(1, 8),
        [float(F(d[k])) for d in rows],
        ["o-", "s--"][i],
        color=c[i],
        markersize=4,
        label=["Identical", "Independent"][i],
    )
    axs[1].axhline([0.260668146, 0.26415087954][i], lw=1.1, c=c[i], ls=["-", ":"][i])
for a, title, label in zip(
    axs,
    ["A   Limiting contact amplitudes", "B   Finite exchange optima"],
    ["Contact index", "Order m"],
):
    a.set_title(title, loc="left", weight="bold", color="#16304a", pad=10)
    a.set_xlabel(label)
    a.legend(frameon=False, loc="upper right", fontsize=9)
axs[1].set_ylim(0.24, 0.52)
axs[0].set_xlim(-6.8, 7.8)
fig.savefig(path / "exchange.png", dpi=200)
