"""Regression tests for Issue #132: chunk seed streams in Step 062.

Before the fix, every chunk called _simulate_ar1_noise_matrix with the same
seed, so the 10,000 "independent" simulations contained only 1,250 unique
columns (each repeated 8 times).
"""
import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.steps.step_062_false_positive_simulation import (
    _simulate_ar1_noise_matrix,
)


def test_chunks_with_same_seed_are_identical_documents_bug():
    """Pin the mechanics of the original bug: identical seeds => identical chunks."""
    a = _simulate_ar1_noise_matrix(64, 0.4, 0.05, 32, seed=42)
    b = _simulate_ar1_noise_matrix(64, 0.4, 0.05, 32, seed=42)
    assert np.array_equal(a, b)


def test_advancing_chunk_seeds_give_independent_streams():
    """The production loop seeds chunk c with base_seed + done; columns must
    be unique across the full run."""
    n, n_sim, chunk, base = 128, 512, 128, 42
    cols = []
    done = 0
    while done < n_sim:
        mloc = min(chunk, n_sim - done)
        cols.append(_simulate_ar1_noise_matrix(n, 0.4, 0.05, mloc,
                                               seed=base + done))
        done += mloc
    full = np.concatenate(cols, axis=1)
    # No two columns (simulated noise realizations) may be identical.
    assert np.unique(full, axis=1).shape[1] == n_sim


def test_chunk_seed_ranges_do_not_overlap():
    """Mirror of the production seed bookkeeping: verify non-overlap for the
    default 10,000-simulation layout."""
    n_simulations, base_seed = 10000, 42
    chunk = min(2048, max(256, n_simulations // 8))
    ranges = []
    done = 0
    while done < n_simulations:
        mloc = min(chunk, n_simulations - done)
        ranges.append((base_seed + done, base_seed + done + mloc - 1))
        done += mloc
    for (lo1, hi1), (lo2, hi2) in zip(ranges, ranges[1:]):
        assert hi1 < lo2
    total = sum(hi - lo + 1 for lo, hi in ranges)
    assert total == n_simulations
