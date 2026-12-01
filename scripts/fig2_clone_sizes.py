"""Figure 2: sizes of all surviving mutant clones after a 60-year lifetime.

Run from the repo root:  python scripts/fig2_clone_sizes.py
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from clones import simulate_clones

N0, b, d, T, MU = 1000, 1.0, 1.0, 60.0, 1e-3
LIFETIMES = 100  # one lifetime leaves only a handful of clones, so pool many
RUNS = [(0.1, "#2a78d6"), (0.0, "#eb6834")]  # main run first, comparison second

rng = np.random.default_rng(60)
fig, ax = plt.subplots(figsize=(7, 4.5))
for s, color in RUNS:
    all_sizes, n_born = [], 0
    for _ in range(LIFETIMES):
        _, sizes, _, _ = simulate_clones(T=T, N0=N0, b=b, d=d, s=s, mu=MU, rng=rng)
        all_sizes.append(sizes[sizes > 0])
        n_born += len(sizes)
    alive = np.sort(np.concatenate(all_sizes))
    print(f"s={s}: {n_born} clones born, {len(alive)} alive at T, "
          f"median {np.median(alive):.0f}, largest {alive.max()} cells "
          f"({alive.max() / N0:.1%} of N0)")

    # Complementary cumulative distribution: fraction of surviving clones with at
    # least n cells. Unlike a histogram it needs no bin choice, and on log-log
    # axes the tail (the few largest clones) stays visible.
    n_values = np.unique(alive)
    frac_at_least = np.array([(alive >= n).mean() for n in n_values])
    ax.step(n_values, frac_at_least, where="post", color=color, lw=2,
            label=f"s = {s:g}: {len(alive)} surviving clones of {n_born}")

ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("clone size n (cells) at T")
ax.set_ylabel("fraction of surviving clones with size >= n")
ax.set_title(f"Mutant clone sizes after T = {T:g} years, pooled over {LIFETIMES} lifetimes\n"
             f"(N0 = {N0}, b = d = {b:g}, mu = {MU:g})", fontsize=10)
ax.grid(alpha=0.25, which="both")
ax.legend(frameon=False, fontsize=9)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
(ROOT / "figures").mkdir(exist_ok=True)
fig.savefig(ROOT / "figures" / "fig2_clone_sizes.png", dpi=150)
