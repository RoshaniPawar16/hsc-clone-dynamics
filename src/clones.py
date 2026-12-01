"""Same stem cell pool as gillespie.py, but every mutant clone is tracked separately.

State: W (wild-type count), sizes[i] (current size of clone i), born[i] (time
clone i's founding mutation happened). Clones are numbered in order of birth and
a clone that dies keeps its slot at size 0, so ids are never reused.

Event rates and carrying capacity are identical to gillespie.py. Mutant cells
do not mutate again, so each clone keeps a single identity.
"""
import numpy as np


def simulate_clones(T=60.0, N0=1000, b=1.0, d=1.0, s=0.0, mu=1e-3, rng=None):
    """Start from N0 wild-type cells and run to time T with mutations arising throughout.

    Returns final W, an array of clone sizes at T, an array of clone birth
    times, and (W, M) sampled once per model year as a (years+1, 2) array.
    """
    rng = np.random.default_rng() if rng is None else rng
    t, W, M = 0.0, N0, 0  # M = sum(sizes), kept as a running total to avoid re-summing
    sizes, born = [], []
    yearly, next_year = [], 0.0

    while W + M > 0:
        N = W + M
        removal = d * N / N0
        rates = (b * W, b * (1 + s) * M, removal * W, removal * M)
        total = sum(rates)
        dt = rng.exponential(1.0 / total)

        # The state is constant between events, so the value at each whole year
        # is the value just before the next event.
        while next_year <= min(t + dt, T):
            yearly.append((W, M))
            next_year += 1.0
        t += dt
        if t > T:
            break

        r = rng.random() * total
        if r < rates[0]:
            if rng.random() < mu:
                sizes.append(1)  # a new mutation founds a new clone
                born.append(t)
                M += 1
            else:
                W += 1
        elif r < rates[0] + rates[1]:
            sizes[pick_clone(sizes, M, rng)] += 1
            M += 1
        elif r < rates[0] + rates[1] + rates[2]:
            W -= 1
        else:
            sizes[pick_clone(sizes, M, rng)] -= 1
            M -= 1

    return W, np.array(sizes, dtype=int), np.array(born), np.array(yearly)


def pick_clone(sizes, M, rng):
    """Index of the clone a mutant event hits, chosen with probability size / M.

    Valid because every mutant cell has the same per-cell rates: pick one
    mutant cell uniformly, then walk along the clones until it falls inside one.
    """
    k = rng.integers(M)
    i = 0
    while k >= sizes[i]:
        k -= sizes[i]
        i += 1
    return i
