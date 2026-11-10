"""Checks for the plate-centred identification arm (docs/PREREG_RESOLUTION_PLATE_CENTRED_ID_v1.md).

Three things must hold for that arm to mean what it says: with no centring it is the released
identification rule exactly; the correction C* removes the expected squared distance that the
error of the plate means adds, and nothing else; and centring removes an additive plate effect
that, uncorrected, makes perturbations with no effect identifiable.

Runs standalone as well as under pytest:

    python tests/test_resolution_plate_centred_id.py
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pertresolve.resolution.report import resolution_profiles, score_profiles  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "resolution_plate_centred_id", ROOT / "scripts" / "analysis" / "resolution_plate_centred_id.py")
pc = importlib.util.module_from_spec(_spec)
sys.modules["resolution_plate_centred_id"] = pc
_spec.loader.exec_module(pc)
core = pc.core

DEPTH, SEEDS, DIM = 20, 8, 6


def _screen(n_units=14, n_plates=7, offset=0.0, effect=0.6, n_ctrl_per_plate=400,
            cells=120, seed=0):
    """Units spread over plates; each plate carries an additive offset of size ``offset``."""
    rng = np.random.default_rng(seed)
    shifts = rng.normal(0, 1, (n_plates, DIM)) * offset
    X, labels, plate = [], [], []
    for p in range(n_plates):
        X.append(rng.normal(0, 1, (n_ctrl_per_plate, DIM)) + shifts[p])
        labels += ["ctrl"] * n_ctrl_per_plate
        plate += [f"P{p}"] * n_ctrl_per_plate
    for u in range(n_units):
        p = u % n_plates
        mean = rng.normal(0, effect, DIM)
        X.append(rng.normal(0, 1, (cells, DIM)) + mean + shifts[p])
        labels += [f"u{u:02d}"] * cells
        plate += [f"P{p}"] * cells
    return np.vstack(X), np.array(labels), np.array(plate)


def _prep(X, labels, plate):
    plates = np.array(sorted(set(plate.tolist())))
    code = np.searchsorted(plates, plate)
    ctrl_idx = np.flatnonzero(labels == "ctrl")
    mu, v, _ = pc.plate_means(X, code, ctrl_idx, len(plates))
    cache = SimpleNamespace(X=X, labels=labels, control="ctrl", n_seeds=SEEDS, seed=3)
    units = sorted(set(labels.tolist()) - {"ctrl"})
    return cache, units, code, mu, v, len(plates)


def test_released_path_equals_score_profiles():
    X, labels, plate = _screen(offset=0.5, effect=0.8)
    cache, units, code, mu, v, P = _prep(X, labels, plate)
    rel, _, _ = pc.build_signals(cache, units, DEPTH, None, code, mu, v, P)
    eta = pc.eta2_of(rel)
    pset = resolution_profiles(X, labels, control="ctrl", depth=DEPTH, n_seeds=SEEDS, seed=3,
                               perturbations=units)
    assert np.isclose(eta, pset.stats["eta2"], rtol=0, atol=1e-12)
    native = score_profiles(pset, n_boot=10, seed=3).details["identified"]
    assert np.array_equal(pc.identify(rel, eta, None), native)
    for mask in core.matched_k_masks(len(units), 6, 3):
        released = score_profiles(pset, n_boot=10, seed=3, candidate_mask=mask).details["identified"]
        assert np.array_equal(pc.identify(rel, eta, mask), released)


def test_rule_without_beta_is_core_copy():
    rng = np.random.default_rng(1)
    sig = rng.normal(0, 1, (9, 2, DIM))
    mask = rng.random((9, 9)) < 0.6
    for m in (None, mask):
        assert np.array_equal(pc.nn_released_rule(sig, 0.7, m), core.nn_separations(sig, 0.7, m)[0])


def test_weights_and_beta_match_brute_force():
    rng = np.random.default_rng(2)
    code = rng.integers(0, 4, 500)
    cells = rng.integers(0, 500, (5, 2, 30))
    W = pc.group_weights(cells, code, 4)
    for i in range(5):
        for g in range(2):
            assert np.allclose(W[i, g], np.bincount(code[cells[i, g]], minlength=4) / 30)
    v = rng.random(4)
    beta = pc.pair_beta(W[:, 0], v)
    for i in range(5):
        for j in range(5):
            want = 0.0 if i == j else float(((W[i, 0] - W[j, 0]) ** 2 * v).sum())
            assert np.isclose(beta[i, j], want, atol=1e-12)


def test_beta_removes_plate_mean_error_in_expectation():
    """Two null units on different plates, centred with small control pools: the mean of the
    squared profile distance minus beta equals twice the per-profile noise."""
    rng = np.random.default_rng(3)
    n_ctrl, depth, reps = 15, DEPTH, 4000
    raw, corrected = [], []
    for _ in range(reps):
        ctrl = [rng.normal(0, 1, (n_ctrl, DIM)) for _ in range(2)]
        mu = np.stack([c.mean(axis=0) for c in ctrl])
        v = np.array([c.var(axis=0, ddof=1).sum() / n_ctrl for c in ctrl])
        prof = [rng.normal(0, 1, (depth, DIM)).mean(axis=0) - mu[p] for p in range(2)]
        W = np.eye(2)
        d = float(((prof[0] - prof[1]) ** 2).sum())
        raw.append(d)
        corrected.append(d - pc.pair_beta(W, v)[0, 1])
    target = 2 * DIM / depth
    assert abs(np.mean(corrected) / target - 1) < 0.05, np.mean(corrected) / target
    assert np.mean(raw) / target > 1.5          # the uncorrected bias is real at these sizes


def test_centring_removes_additive_plate_effect():
    """Units with no effect, one per plate, large plate offsets: the released rule identifies
    them by their plates; C* does not."""
    X, labels, plate = _screen(n_units=10, n_plates=10, offset=1.5, effect=0.0, cells=100)
    cache, units, code, mu, v, P = _prep(X, labels, plate)
    rel, cen, betas = pc.build_signals(cache, units, DEPTH, None, code, mu, v, P)
    released = pc.identify(rel, pc.eta2_of(rel), None)
    cstar = pc.identify(cen, pc.eta2_of(cen), None, betas)
    assert released.mean() >= 0.9, released.mean()
    assert cstar.mean() <= 0.1, cstar.mean()


def test_centring_keeps_real_effects():
    """Real effects and no plate offsets: centring changes identification little."""
    X, labels, plate = _screen(n_units=12, n_plates=4, offset=0.0, effect=1.2, cells=100)
    cache, units, code, mu, v, P = _prep(X, labels, plate)
    rel, cen, betas = pc.build_signals(cache, units, DEPTH, None, code, mu, v, P)
    released = pc.identify(rel, pc.eta2_of(rel), None)
    cstar = pc.identify(cen, pc.eta2_of(cen), None, betas)
    assert released.mean() >= 0.8, released.mean()
    assert abs(released.mean() - cstar.mean()) <= 0.17, (released.mean(), cstar.mean())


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
