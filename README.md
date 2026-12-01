# hsc-clone-dynamics

## Purpose

This is a learning exercise: a stochastic simulation of a blood stem cell pool, built up step by step from a supervisor's whiteboard sketch. It is not a research result, and the parameter values are placeholders rather than fitted or measured numbers. The aim is to understand how a single mutant clone grows, shrinks or disappears in a pool of fixed size.

## Model

The pool holds W wild-type and M mutant stem cells, N = W + M. Each wild-type cell divides at rate b and each mutant cell at rate b(1+s); every cell is removed (differentiation or death) at rate d·N/N0, so removal speeds up when the pool is larger than N0 and slows down when it is smaller, which keeps the pool near N0 when b = d. When a wild-type cell divides, with probability mu the new daughter is a mutant. Events happen one at a time in continuous time and are simulated exactly with the Gillespie algorithm: `src/gillespie.py` counts wild-type and mutant cells only, and `src/clones.py` runs the same events but keeps a separate size for every mutant clone, from the division that created it (mutant cells do not mutate again).

## Figures

- `figures/fig1_extinction.png`: for one mutant placed in a steady pool, the fraction of 2,000 replicates per s that are extinct, alive with fewer than 10 cells, or alive with 10 or more cells after T = 20 years.
- `figures/fig2_clone_sizes.png`: the fraction of surviving mutant clones with at least n cells after a 60-year lifetime, pooled over 100 lifetimes, for s = 0.1 and s = 0.

**Overlay in Figure 1.** A branching process with per-cell birth rate b(1+s) and death rate d_eff goes extinct with probability d_eff / (b(1+s)). A lone mutant feels the removal rate of the pool it sits in, d_eff = d·N_eq/N0, and the pool sits at N_eq = N0·b/d, so d_eff = b and the curve is 1/(1+s) (the raw d/(b(1+s)) is the same curve here because d = b, so it is not plotted).

**Where Figure 1 and the formula disagree.** At s = 0 and s = 0.05 the simulation sits below the dashed line (0.955 against 1.000, and 0.931 against 0.952). The dashed line is the probability that the mutant line ever dies out. The figure counts lines that have died out by T = 20 years. Near s = 0 a line can hang on for decades before it goes, so some of the lines the formula counts as extinct are still alive at T. The solid line is the same branching process, but for extinction by T rather than ever: μ(e^{(λ−μ)T} − 1) / (λe^{(λ−μ)T} − μ), with λ = b(1+s) and μ = d_eff = b, and bT/(1+bT) when λ = μ. The simulation matches it at every s, within 1.5 standard errors. The pool size N0 = 1000 plays no visible part in this figure.

**Tail of Figure 2.** The tail is the few clones that grew much larger than the rest: with s = 0.1 the largest clone reaches 960 cells, almost the whole pool of 1000, so the tail is cut off by the pool size, whereas with s = 0 the largest of 386 surviving clones has 206 cells.

## How to run

From the repo root:

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python tests/test_gillespie.py        # ~1 s
.venv/bin/python tests/test_clones.py           # ~1 s
.venv/bin/python scripts/fig1_extinction.py     # ~10 min; also writes figures/fig1_extinction.csv
.venv/bin/python scripts/fig2_clone_sizes.py    # ~1 min
```

Each script uses a fixed random seed, so it reproduces its figure exactly. Figure 1 was first run with 5,000 replicates per s; that run passed 20 minutes and was stopped, so the figure uses 2,000.

## Parameters and sources

Time is in years. No value below comes from the literature yet.

| Symbol | Meaning | Default | Source |
|---|---|---|---|
| N0 | target pool size | 1000 | PLACEHOLDER (chosen small so the exact simulation runs fast) |
| b | division rate per cell, per year | 1.0 | PLACEHOLDER |
| d | removal rate per cell at N = N0, per year | 1.0 | PLACEHOLDER (set equal to b so the pool sits at N0) |
| s | mutant division advantage | 0 to 0.5 (Fig 1); 0.1 and 0 (Fig 2) | PLACEHOLDER |
| mu | probability a wild-type division produces a mutant | 0 (Fig 1); 1e-3 (Fig 2) | PLACEHOLDER |
| T | simulated time, years | 20 (Fig 1); 60 (Fig 2) | PLACEHOLDER |

## What I do not understand yet

1. Figure 1 uses a pool of 1,000 cells and one mutant, and the result matches the branching-process curve, which has no pool in it. So in this figure the pool size did nothing. A real pool is much larger, and a clone that grows large should at some point feel the pool. I do not know at what size that happens, or whether the removal rule I used is the one the group uses.

2. In my code only wild-type cells mutate, so a clone keeps one identity for its whole life. That was enough for Figure 2. The project is about a second mutation landing in a clone that already has one, and this model cannot do that. I do not know how a second mutation should be represented: as a new clone inside the old one, or as a change to the old clone's rates.

3. Every parameter is one I chose. With b = d = 1 and s = 0.1, one clone reaches 960 of 1,000 cells by sixty years. I do not know whether that comes from s being large, N0 being small, or both. I also do not know which of N0, b and s the lineage-tracing data can fix and which the model has to assume.
