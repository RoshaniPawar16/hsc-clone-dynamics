"""Run with: python tests/test_gillespie.py   (plain asserts, also works under pytest)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gillespie import simulate


def test_neutral_pool_stays_near_N0():
    # T=50 years at b=d=1 is ~100,000 events: about one second of wall time.
    N0 = 1000
    times, W, M = simulate(W0=N0, T=50.0, N0=N0, s=0.0, rng=np.random.default_rng(1))
    N = W + M
    # Neutral pool fluctuates by roughly sqrt(N0) ~ 3%, so 5% on the mean and
    # 20% on any single moment are loose enough to never fail by chance.
    assert abs(N.mean() - N0) < 0.05 * N0, N.mean()
    assert N.min() > 0.8 * N0 and N.max() < 1.2 * N0, (N.min(), N.max())


if __name__ == "__main__":
    test_neutral_pool_stays_near_N0()
    print("ok")
