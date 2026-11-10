"""Checks for the cross-fitted nearest-competitor arm (PREREG_HARD_COMPETITOR_CROSSFIT_v1).

The arm compares two selection rules on the same cells, so its value rests on three things:
the split-half construction it extends is the released one bit for bit, the two blocks it cuts
from a target's prediction half are disjoint, and the two rules differ only in which block
anchors the selection. These are checked on synthetic data.

Runs standalone as well as under pytest:

    python tests/test_hard_competitor_crossfit.py
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "analysis"))

import candidate_matched_pds as CMP  # noqa: E402
import hard_competitor_crossfit as HC  # noqa: E402

GENE_SEED = {"G1": 0, "G2": 3}


def synthetic(n_var: int = 12, n_wt: int = 80, dim: int = 30, seed: int = 0):
    rng = np.random.default_rng(seed)
    cells = {}
    for gi, g in enumerate(GENE_SEED):
        labs, rows = [], []
        for v in range(n_var):
            n = int(rng.integers(3, 60))          # includes variants below the 5-cell floor
            mu = rng.normal(0, 1, dim)
            rows.append(mu + rng.normal(0, 2, (n, dim)))
            labs += [f"v{v:02d}"] * n
        rows.append(rng.normal(0, 2, (n_wt, dim)))
        labs += ["WT"] * n_wt
        cells[g] = (np.vstack(rows).astype(np.float32), np.asarray(labs))
    return cells


def test_halves_bit_identical_to_released():
    cells = synthetic()
    H = SimpleNamespace(_GENE_SEED=GENE_SEED)
    for seed in range(3):
        t, p, pc, _ = HC.halves_with_cells(cells, list(GENE_SEED), seed, GENE_SEED)
        rt, rp = CMP.halves_delta(H, cells, list(GENE_SEED), seed)
        assert t.keys() == rt.keys() and p.keys() == rp.keys()
        assert all(np.array_equal(t[k], rt[k]) for k in rt)
        assert all(np.array_equal(p[k], rp[k]) for k in rp)
        assert set(pc) == set(p)


def test_blocks_disjoint_and_inside_prediction_half():
    cells = synthetic()
    _, _, pc, wm_p = HC.halves_with_cells(cells, list(GENE_SEED), 0, GENE_SEED)
    X = cells["G1"][0]
    keys = sorted(k for k in pc if k.startswith("G1__"))
    for f in HC.FRACTIONS:
        bl = HC.block_profiles(X, pc, wm_p["G1"], keys, f, np.random.default_rng(1))
        assert bl, "no blocks built"
        for k, (a, p, ca, cp) in bl.items():
            m = len(pc[k]) // f
            assert len(ca) == len(cp) == m
            assert len(np.intersect1d(ca, cp)) == 0
            assert np.isin(ca, pc[k]).all() and np.isin(cp, pc[k]).all()
            assert np.allclose(a, X[ca].mean(0) - wm_p["G1"], atol=1e-6)


def test_rules_coincide_when_blocks_are_identical():
    rng = np.random.default_rng(2)
    D = rng.random(30)
    S = rng.random(30)
    reuse, cross = HC.score_rules(D, D, S, S, 4, [5, 10, 20, 25])
    assert reuse == cross


def test_rules_pair_anchor_and_score_as_registered():
    rng = np.random.default_rng(3)
    D_a, D_p, S_a, S_p = (rng.random(26) for _ in range(4))
    ks = [5, 10, 20, 25]
    reuse, cross = HC.score_rules(D_a, D_p, S_a, S_p, 7, ks)
    for k in ks:
        r = 0.5 * (CMP.pds_hard_k(D_p, 7, S_p, [k])[k] + CMP.pds_hard_k(D_a, 7, S_a, [k])[k])
        c = 0.5 * (CMP.pds_hard_k(D_p, 7, S_a, [k])[k] + CMP.pds_hard_k(D_a, 7, S_p, [k])[k])
        assert reuse[k] == r and cross[k] == c
    assert reuse[26] == cross[26] == 0.5 * (CMP.pds_full(D_p, 7) + CMP.pds_full(D_a, 7))


def test_classify_margins():
    assert HC.classify(-0.01, 0.02) == "not material"
    assert HC.classify(0.06, 0.2) == "material"
    assert HC.classify(-0.3, -0.051) == "material"
    assert HC.classify(0.01, 0.07) == "inconclusive"
    assert HC.classify(-0.05, 0.0) == "inconclusive"


if __name__ == "__main__":
    failed = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"PASS  {name}")
            except AssertionError as exc:
                failed += 1
                print(f"FAIL  {name}: {exc}")
    print(f"\n{'all tests passed' if not failed else f'{failed} test(s) failed'}")
    sys.exit(1 if failed else 0)
