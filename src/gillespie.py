"""Exact (Gillespie) simulation of a stem cell pool with wild-type and mutant cells.

Time unit: years. Every default below is a PLACEHOLDER unless the README
parameter table gives a source for it.

Carrying capacity: the per-cell removal rate is d * N / N0, where N = W + M.
Why this form: it is the simplest rule that pulls the pool back towards a fixed
size (removal speeds up when the pool is too big, slows down when too small),
and it leaves division untouched, so the mutant's advantage s acts only on
division as specified. With b == d the neutral pool settles at N = N0; in
general it settles where b = d * N / N0, i.e. N = N0 * b / d.
"""
import numpy as np


def simulate(W0=1000, M0=0, T=10.0, N0=1000, b=1.0, d=1.0, s=0.0, mu=0.0, rng=None,
             stop_when_no_mutants=False):
    """Run one trajectory from (W0, M0) until time T or until the pool is empty.

    stop_when_no_mutants ends the run as soon as M hits 0; with mu = 0 the
    mutant can never come back, so the rest of the run would be wasted work.
    Returns three arrays: event times, wild-type counts, mutant counts.
    """
    rng = np.random.default_rng() if rng is None else rng
    t, W, M = 0.0, W0, M0
    times, Ws, Ms = [t], [W], [M]

    while True:
        N = W + M
        if N == 0 or (stop_when_no_mutants and M == 0):
            break
        removal = d * N / N0  # per-cell removal rate at the current pool size
        rates = (b * W, b * (1 + s) * M, removal * W, removal * M)
        total = sum(rates)

        # Waiting time to the next event is exponential with the summed rate.
        t += rng.exponential(1.0 / total)
        if t > T:
            break

        # Pick which event happened, each with probability rate / total.
        r = rng.random() * total
        if r < rates[0]:
            # Wild-type division: with probability mu the new daughter is a mutant.
            if rng.random() < mu:
                M += 1
            else:
                W += 1
        elif r < rates[0] + rates[1]:
            M += 1
        elif r < rates[0] + rates[1] + rates[2]:
            W -= 1
        else:
            M -= 1

        times.append(t)
        Ws.append(W)
        Ms.append(M)

    return np.array(times), np.array(Ws), np.array(Ms)
