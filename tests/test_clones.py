"""Run with: python tests/test_clones.py   (plain asserts, also works under pytest)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from clones import simulate_clones


def test_clone_bookkeeping_and_pool_size():
    N0 = 1000
    W, sizes, born, yearly = simulate_clones(T=60.0, N0=N0, s=0.1, mu=1e-3,
                                             rng=np.random.default_rng(1))
    # The per-clone sizes must add up to the running mutant total.
    assert sizes.min() >= 0
    assert sizes.sum() == yearly[-1, 1] and W == yearly[-1, 0]
    # Clones are numbered in order of birth.
    assert np.all(np.diff(born) > 0)
    # Same carrying capacity as gillespie.py, so the pool stays near N0.
    N = yearly.sum(axis=1)
    assert N.min() > 0.8 * N0 and N.max() < 1.2 * N0, (N.min(), N.max())


if __name__ == "__main__":
    test_clone_bookkeeping_and_pool_size()
    print("ok")
