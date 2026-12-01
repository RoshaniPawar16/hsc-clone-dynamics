"""Figure 1: fate of a single mutant after T years, versus its advantage s.

Run from the repo root:  python scripts/fig1_extinction.py
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")  # write a file, never open a window
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gillespie import simulate

N0, b, d, T = 1000, 1.0, 1.0, 20.0
S_VALUES = np.round(np.arange(0.0, 0.501, 0.05), 2)
REPLICATES = 2000
SMALL = 10  # "alive but small" means 1 <= M < SMALL at time T

rng = np.random.default_rng(2024)
counts = np.zeros((len(S_VALUES), 3))  # columns: extinct, small, large
for i, s in enumerate(S_VALUES):
    for _ in range(REPLICATES):
        # One mutant in a pool already at its steady size N0.
        _, _, M = simulate(W0=N0 - 1, M0=1, T=T, N0=N0, b=b, d=d, s=s, rng=rng,
                           stop_when_no_mutants=True)
        final = M[-1]
        counts[i, 0 if final == 0 else 1 if final < SMALL else 2] += 1
    print(f"s={s:.2f}  extinct/small/large = {counts[i] / REPLICATES}")
frac = counts / REPLICATES
se = np.sqrt(frac * (1 - frac) / REPLICATES)  # binomial standard error per bin

# Branching-process overlay. Far from N0's edge a lone mutant feels the removal
# rate of the pool it sits in: d_eff = d * N_eq / N0 with N_eq = N0 * b / d, so d_eff = b.
d_eff = d * (N0 * b / d) / N0
s_fine = np.linspace(0, 0.5, 200)


def extinct_by_T(s):
    """Linear birth-death process, birth lam = b(1+s), death mu = d_eff: P(extinct by T).

    1/(1+s) is the T -> infinity limit; near s = 0 lineages die slowly, so
    'extinct by T' is noticeably smaller than 'extinct ever'.
    """
    lam, mu = b * (1 + s), d_eff
    if lam == mu:  # the general formula is 0/0 here; this is its limit
        return mu * T / (1 + mu * T)
    g = np.exp((lam - mu) * T)
    return mu * (g - 1) / (lam * g - mu)


fig, ax = plt.subplots(figsize=(7, 4.5))
labels = ["extinct by T", f"alive, < {SMALL} cells", f"alive, >= {SMALL} cells"]
colors = ["#2a78d6", "#eb6834", "#1baf7a"]
for k in range(3):
    ax.errorbar(S_VALUES, frac[:, k], yerr=se[:, k], fmt="o-", color=colors[k],
                lw=2, ms=6, capsize=2, label=labels[k])
# Drawn above the blue points and thinner than the blue line, so both stay visible
# where they overlap.
ax.plot(s_fine, [extinct_by_T(s) for s in s_fine], "-", color="#222222", lw=1.0,
        zorder=4, label=f"branching process, extinct by T = {T:g}")
ax.plot(s_fine, d_eff / (b * (1 + s_fine)), "--", color="#555555", lw=1.5,
        label=r"branching process, extinct ever: $d_{eff}/(b(1+s)) = 1/(1+s)$")
if d != d_eff:  # only differs when d != b
    ax.plot(s_fine, d / (b * (1 + s_fine)), ":", color="#555555", lw=1.5,
            label=r"raw $d/(b(1+s))$")
ax.set_xlabel("mutant division advantage s")
ax.set_ylabel(f"fraction of {REPLICATES} replicates")
ax.set_title(f"Fate of one mutant after T = {T:g} years (N0 = {N0}, b = d = {b:g})")
ax.set_ylim(0, 1.02)
ax.grid(alpha=0.25)
ax.legend(frameon=False, fontsize=9)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
(ROOT / "figures").mkdir(exist_ok=True)
fig.savefig(ROOT / "figures" / "fig1_extinction.png", dpi=150)
np.savetxt(ROOT / "figures" / "fig1_extinction.csv",
           np.column_stack([S_VALUES, frac]), delimiter=",", fmt="%.4f",
           header="s,extinct,alive_small,alive_large")
