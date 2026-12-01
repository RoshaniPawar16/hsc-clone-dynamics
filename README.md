# hsc-clone-dynamics

## Purpose

This is a learning exercise: a stochastic simulation of a blood stem cell pool, built up step by step from a supervisor's whiteboard sketch. It is not a research result, and the parameter values are mostly placeholders rather than fitted or measured numbers. The aim is to understand how a single mutant clone grows, shrinks or disappears in a pool of fixed size.

## Model

The pool holds W wild-type and M mutant stem cells, N = W + M. Each wild-type cell divides at rate b and each mutant cell at rate b(1+s); every cell is removed (differentiation or death) at rate d·N/N0, so removal speeds up when the pool is larger than N0 and slows down when it is smaller, which keeps the pool near N0 when b = d. When a wild-type cell divides, with probability mu the new daughter is a mutant. Events happen one at a time in continuous time and are simulated exactly with the Gillespie algorithm (`src/gillespie.py`).

## Figures

(added step by step)

## How to run

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python tests/test_gillespie.py
```

## Parameters and sources

Time is in years.

| Symbol | Meaning | Default | Source |
|---|---|---|---|
| N0 | target pool size | 1000 | PLACEHOLDER (chosen small so the exact simulation runs fast) |
| b | division rate per cell, per year | 1.0 | PLACEHOLDER |
| d | removal rate per cell at N = N0, per year | 1.0 | PLACEHOLDER (set equal to b so the pool sits at N0) |
| s | mutant division advantage | 0.0 | PLACEHOLDER (varied in figures) |
| mu | probability a wild-type division produces a mutant | 0.0 | PLACEHOLDER |

## What I do not understand yet

TODO (written by me, not generated).
