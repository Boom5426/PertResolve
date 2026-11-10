"""The calibration arms rest on replays and copies of the released criterion. These check them.

A null that is meant to apply to the released fractions must be scored against the control
cells the released criterion actually drew, and by exactly its arithmetic. If a replay drifted
by one RNG call, or a copy by one operation, every false-positive rate built on it would
describe some other rule. So the replays are checked bit for bit, and the copies against the
released functions on the same inputs.

Runs standalone as well as under pytest:

    python tests/test_resolution_calibration.py
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pertresolve.resolution.report import (  # noqa: E402
    resolution_profiles,
    score_profiles,
)
from pertresolve.resolution.window import detection_window, energy_distance  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "resolution_calibration_core", ROOT / "scripts" / "analysis" / "resolution_calibration_core.py")
core = importlib.util.module_from_spec(_spec)
sys.modules["resolution_calibration_core"] = core
_spec.loader.exec_module(core)

DEPTH = 50
SEEDS = 8
DIM = 10


def dataset(seed: int = 0, n_pert: int = 14, n_control: int = 2400, effect: float = 0.6):
    """Control plus perturbations of unequal size and unequal per-cell noise."""
    rng = np.random.RandomState(seed)
    blocks, labels = [rng.normal(size=(n_control, DIM))], ["ctrl"] * n_control
    for i in range(n_pert):
        cells = 200 + 37 * i
        scale = 0.8 + 0.05 * i
        mu = rng.normal(scale=effect, size=DIM) * (i % 3 != 0)
        blocks.append(mu + scale * rng.normal(size=(cells, DIM)))
        labels += [f"p{i:02d}"] * cells
    order = rng.permutation(sum(len(b) for b in blocks))
    X = np.vstack(blocks)[order].astype(np.float32)
    return X, np.asarray(labels)[order]


def test_window_replay_is_bit_identical_to_the_released_detection():
    X, labels = dataset()
    win = detection_window(X, labels, control="ctrl", depth=DEPTH, n_seeds=SEEDS, seed=0)
    ctrl, halves = core.released_window_draws(labels, "ctrl", win.perturbations, DEPTH, SEEDS, 0)
    got = core.detection_from_halves(np.asarray(X, dtype=np.float64), halves, ctrl)
    for key in ("d_self", "d_null", "width", "signal", "rankable"):
        assert np.array_equal(got[key], getattr(win, key)), f"{key} differs from detection_window"


def test_profile_replay_is_bit_identical_to_the_released_profiles():
    X, labels = dataset()
    pset = resolution_profiles(X, labels, control="ctrl", depth=DEPTH, n_seeds=SEEDS, seed=0,
                               with_window=False)
    X64 = np.asarray(X, dtype=np.float64)
    groups = core.released_profile_groups(labels, "ctrl", pset.perturbations, DEPTH, SEEDS, 0)
    class _C:  # the fields reference_means reads
        pass
    c = _C()
    c.X, c.labels, c.control, c.depth, c.n_seeds, c.seed = X64, labels, "ctrl", DEPTH, SEEDS, 0
    refs = core.reference_means(c)
    for s in range(SEEDS):
        rebuilt = X64[groups[s]].mean(axis=2) - refs[s]           # (n, 4, K)
        assert np.array_equal(rebuilt[:, 0], pset.builds[s]), f"builds differ at seed {s}"
        assert np.array_equal(rebuilt[:, 1], pset.truths[s]), f"truths differ at seed {s}"
        assert np.array_equal(rebuilt[:, 2:], pset.signals[s]), f"signals differ at seed {s}"


def test_indexed_replay_and_stream_calls_equal_the_released_calls():
    X, labels = dataset(seed=4)
    X64 = np.asarray(X, dtype=np.float64)
    index = core.label_index(labels)
    for name in index:
        assert np.array_equal(index[name], np.where(labels == name)[0])
    for base in (0, 10000):
        pset = resolution_profiles(X, labels, control="ctrl", depth=DEPTH, n_seeds=SEEDS,
                                   seed=base)
        rep = score_profiles(pset, n_boot=20, seed=base, cross_seed=False)
        got = core.stream_calls(X64, labels, "ctrl", pset.perturbations, DEPTH, SEEDS, base,
                                index=index)
        assert np.array_equal(got["rankable"], pset.window.rankable)
        assert np.array_equal(got["identified"], rep.details["identified"])
        assert np.array_equal(got["separations"], rep.details["separations"])
        assert got["eta2"] == pset.stats["eta2"]
        assert np.array_equal(got["signals"], np.stack(pset.signals))


def plated(seed: int = 5):
    """Four plates with offsets. 'conf' sits on plate 0 with no effect of its own; 'real' sits
    on plate 1 with a true effect; 'flat' spans every plate with no effect. Control spans all."""
    rng = np.random.default_rng(seed)
    offsets = rng.normal(scale=0.7, size=(4, DIM))
    X, labels, plate = [], [], []
    def add(name, n, plates, shift):
        for i in range(n):
            p = plates[i % len(plates)]
            X.append(offsets[p] + shift + rng.normal(size=DIM))
            labels.append(name)
            plate.append(f"plate{p}")
    add("ctrl", 4000, [0, 1, 2, 3], 0.0)
    add("conf", 400, [0], 0.0)
    add("real", 400, [1], rng.normal(scale=0.6, size=DIM))
    add("flat", 400, [0, 1, 2, 3], 0.0)
    return np.asarray(X), np.asarray(labels), np.asarray(plate)


def _matched(X, labels, plate, units, stream=1):
    _, halves = core.released_window_draws(labels, "ctrl", units, DEPTH, SEEDS, 0)
    pools = core.control_pools(plate, np.where(labels == "ctrl")[0])
    ctrl = [[core.matched_control(halves[u][s][0], plate, pools, core.spawn(1, 8, stream, u, s))
             for s in range(SEEDS)] for u in range(len(units))]
    return halves, ctrl, core.detection_unitwise(X, halves, ctrl)


def test_matched_rule_keeps_the_released_self_distance_and_width_bit_for_bit():
    X, labels, plate = plated()
    win = detection_window(X, labels, control="ctrl", depth=DEPTH, n_seeds=SEEDS, seed=0)
    _, _, got = _matched(X, labels, plate, win.perturbations)
    assert np.array_equal(got["d_self"], win.d_self)
    assert np.array_equal(got["width"], win.width)


def test_matched_control_cells_share_the_plate_of_the_cell_they_match_and_are_control():
    X, labels, plate = plated()
    units = ["conf", "flat", "real"]
    halves, ctrl, _ = _matched(X, labels, plate, units)
    for u in range(len(units)):
        for s in range(SEEDS):
            first, c = halves[u][s][0], ctrl[u][s]
            assert np.array_equal(plate[first], plate[c])
            assert np.all(labels[c] == "ctrl") and len(np.unique(c)) == len(c)


def test_with_one_plate_matching_is_a_plain_draw_and_an_exhausted_plate_is_refused():
    plate = np.array(["p"] * 300)
    ctrl_idx = np.arange(100, 300)
    pools = core.control_pools(plate, ctrl_idx)
    got = core.matched_control(np.arange(50), plate, pools, core.spawn(3))
    assert len(np.unique(got)) == 50 and np.all(got >= 100)
    small = core.control_pools(plate, np.arange(100, 130))
    assert core.matched_control(np.arange(50), plate, small, core.spawn(3)) is None


def test_a_plate_confound_is_detected_by_the_released_rule_and_not_by_the_matched_one():
    X, labels, plate = plated()
    win = detection_window(X, labels, control="ctrl", depth=DEPTH, n_seeds=SEEDS, seed=0)
    calls = dict(zip(win.perturbations, win.rankable))
    _, _, got = _matched(X, labels, plate, win.perturbations)
    matched = dict(zip(win.perturbations, got["rankable"]))
    assert calls["conf"] and not matched["conf"], (calls, matched)
    assert calls["real"] and matched["real"], (calls, matched)
    assert not matched["flat"]


def test_available_control_shares_no_cell_with_any_released_draw():
    X, labels = dataset()
    pset = resolution_profiles(X, labels, control="ctrl", depth=DEPTH, n_seeds=SEEDS, seed=0,
                               with_window=False)
    cache = core.Cache(name="t", X=np.asarray(X, np.float64), labels=labels, control="ctrl",
                       perturbations=pset.perturbations, builds=np.stack(pset.builds),
                       truths=np.stack(pset.truths), signals=np.stack(pset.signals),
                       win_perturbations=[], win_rankable=np.empty(0, bool), depth=DEPTH,
                       n_seeds=SEEDS, seed=0, eta2_pool=pset.stats["eta2"], meta={})
    free = core.available_control(cache)
    ctrl, _ = core.released_window_draws(labels, "ctrl", [], DEPTH, SEEDS, 0)
    refs = core.released_reference_draws(labels, "ctrl", DEPTH, SEEDS, 0)
    used = np.concatenate(ctrl + refs)
    assert len(np.intersect1d(free, used)) == 0
    assert np.all(labels[free] == "ctrl")
    assert len(free) + len(np.unique(used)) == int((labels == "ctrl").sum())


def test_copied_identification_matches_score_profiles_native_and_masked():
    X, labels = dataset()
    pset = resolution_profiles(X, labels, control="ctrl", depth=DEPTH, n_seeds=SEEDS, seed=0,
                               with_window=False)
    eta2 = pset.stats["eta2"]
    n = len(pset.perturbations)
    masks = [None] + list(core.matched_k_masks(n, 6, 2))
    for mask in masks:
        rep = score_profiles(pset, n_boot=20, seed=0, candidate_mask=mask, cross_seed=False)
        by_seed = np.stack([core.nn_separations(s, eta2, mask)[0] for s in pset.signals])
        identified, seps, spread = core.identification_rule(by_seed)
        assert np.array_equal(seps, rep.details["separations"])
        assert np.array_equal(spread, rep.details["separation_spread"])
        assert np.array_equal(identified, rep.details["identified"])


def test_query_form_equals_the_matrix_form_for_one_row():
    X, labels = dataset()
    pset = resolution_profiles(X, labels, control="ctrl", depth=DEPTH, n_seeds=2, seed=0,
                               with_window=False)
    sig = pset.signals[0]
    e = core.unit_noise(np.stack(pset.builds), np.stack(pset.truths))
    rel, cor, ja, jb = core.nn_separations(sig, pset.stats["eta2"], eta2_unit=e)
    for i in (0, 3, len(sig) - 1):
        others = np.array([j for j in range(len(sig)) if j != i])
        r, c, qa, qb = core.query_separations(sig[i, 0], sig[i, 1], sig[others, 0],
                                              sig[others, 1], pset.stats["eta2"], e[i], e[others])
        assert np.isclose(r, rel[i], rtol=1e-12, atol=1e-12)
        assert np.isclose(c, cor[i], rtol=1e-12, atol=1e-12)
        assert others[qa] == ja[i] and others[qb] == jb[i]


def test_per_unit_noise_pools_to_the_released_eta2():
    X, labels = dataset()
    pset = resolution_profiles(X, labels, control="ctrl", depth=DEPTH, n_seeds=SEEDS, seed=0,
                               with_window=False)
    sig = np.stack(pset.signals)
    from_signal = core.unit_noise(sig[:, :, 0], sig[:, :, 1])
    assert np.isclose(from_signal.mean(), pset.stats["eta2"], rtol=1e-10)
    # The estimate the arms use comes from groups 0 and 1 and tracks the construction:
    # per-cell scale rises with the unit index, so the noise ratio must rise with it too.
    e = core.unit_noise(np.stack(pset.builds), np.stack(pset.truths))
    from scipy.stats import spearmanr
    assert spearmanr(np.arange(len(e)), e)[0] > 0.8


def test_corrected_separation_equals_released_when_every_unit_has_the_pooled_noise():
    rng = np.random.default_rng(1)
    sig = rng.normal(size=(12, 2, 6))
    eta2 = 0.7
    rel, cor, _, _ = core.nn_separations(sig, eta2, eta2_unit=np.full(12, eta2))
    assert np.allclose(rel, cor, rtol=0, atol=1e-12)


def test_the_twin_null_shows_the_pooled_debiasing_bias_and_the_corrected_one_removes_it():
    """Synthetic twin pair of zero separation, noise ratio r against the pool.

    E[released] = 2 * eta2_pool * (r - 1) when the twin is the chosen competitor, and the
    corrected statistic is unbiased. This is the mechanism the self-split arm measures.
    """
    rng = np.random.default_rng(7)
    n, K, reps = 30, 20, 4000
    sd_pool = 1.0
    eta2_pool = K * sd_pool ** 2
    centres = rng.normal(scale=6.0, size=(n, K))
    for r in (1.0, 1.5):
        sd = np.full(n, sd_pool)
        sd[:2] = np.sqrt(r) * sd_pool
        centres[1] = centres[0]                       # units 0 and 1 are twins
        e_true = K * sd ** 2
        rel, cor = [], []
        for _ in range(reps):
            sig = centres[:, None, :] + sd[:, None, None] * rng.normal(size=(n, 2, K))
            a, b, ja, jb = core.nn_separations(sig, eta2_pool, eta2_unit=e_true)
            if ja[0] == 1 and jb[0] == 1:
                rel.append(a[0])
                cor.append(b[0])
        rel, cor = np.asarray(rel), np.asarray(cor)
        se = cor.std() / np.sqrt(len(cor))
        assert abs(cor.mean()) < 4 * se, f"r={r}: corrected mean {cor.mean():.3f}, se {se:.3f}"
        expected = 2 * eta2_pool * (r - 1)
        assert abs(rel.mean() - expected) < 4 * rel.std() / np.sqrt(len(rel)) + 1e-9


def test_control_pseudo_units_are_rarely_detected_and_shifted_ones_always_are():
    rng = np.random.default_rng(3)
    X = rng.normal(size=(6000, DIM))
    labels = np.array(["ctrl"] * 6000)
    ctrl, _ = core.released_window_draws(labels, "ctrl", [], DEPTH, SEEDS, 0)
    used = np.unique(np.concatenate(ctrl))
    free = np.setdiff1d(np.arange(6000), used)
    blocks = core.partition(free, 300, 18, core.spawn(1, 2, 3))
    halves = core.independent_halves(blocks, DEPTH, SEEDS, core.spawn(1, 2, 4))
    null = core.detection_from_halves(X, halves, ctrl)
    assert null["rankable"].mean() <= 0.12, null["rankable"].mean()
    shifted = X.copy()
    hit = np.concatenate(blocks)
    shifted[hit] += 0.8
    alt = core.detection_from_halves(shifted, halves, ctrl)
    assert alt["rankable"].all()


def test_partition_blocks_are_disjoint_and_of_the_stated_size():
    blocks = core.partition(np.arange(1000), 300, 10, core.spawn(9))
    assert len(blocks) == 3 and all(len(b) == 300 for b in blocks)
    assert len(np.unique(np.concatenate(blocks))) == 900


def test_spawned_streams_are_reproducible_and_distinct():
    assert np.array_equal(core.spawn(1, 2).integers(0, 10 ** 9, 5),
                          core.spawn(1, 2).integers(0, 10 ** 9, 5))
    assert not np.array_equal(core.spawn(1, 2).integers(0, 10 ** 9, 5),
                              core.spawn(1, 3).integers(0, 10 ** 9, 5))
    assert core.name_key("norman2019") == core.name_key("norman2019")


def test_permutation_energy_statistic_equals_energy_distance_and_has_its_size():
    rng = np.random.default_rng(11)
    A, B = rng.normal(size=(40, 5)), rng.normal(size=(40, 5))
    e, _ = core.energy_perm_test(A, B, 19, core.spawn(5))
    assert np.isclose(e, energy_distance(A, B), rtol=1e-9, atol=1e-12)
    ps = np.array([core.energy_perm_test(rng.normal(size=(30, 5)), rng.normal(size=(30, 5)),
                                         99, core.spawn(6, i))[1] for i in range(200)])
    assert 0.0 <= (ps <= 0.05).mean() <= 0.10, (ps <= 0.05).mean()
    _, p_alt = core.energy_perm_test(rng.normal(size=(30, 5)) + 1.0, rng.normal(size=(30, 5)),
                                     199, core.spawn(7))
    assert p_alt <= 0.01


def test_bh_and_by_on_a_worked_example():
    p = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216])
    assert core.bh_reject(p, 0.05).sum() == 2
    assert core.bh_reject(p, 0.05, dependent=True).sum() == 1
    assert core.bh_reject(np.array([]), 0.05).size == 0


def test_wilson_kappa_and_cluster_bootstrap():
    lo, hi = core.wilson(0.5, 100)
    assert abs(lo - 0.4038) < 5e-4 and abs(hi - 0.5962) < 5e-4
    lo, hi = core.wilson(0.0, 200)
    assert lo == 0.0 and 0.018 < hi < 0.0195
    a = np.array([1, 1, 0, 0, 1, 0, 1, 0], bool)
    assert core.cohen_kappa(a, a) == 1.0
    assert np.isclose(core.cohen_kappa(a, ~a), -1.0)
    hits = np.r_[np.zeros(50), np.ones(50)]
    rate, lo, hi = core.cluster_bootstrap_rate(hits, np.repeat(np.arange(10), 10), 2000,
                                               core.spawn(8))
    assert rate == 0.5 and lo < 0.5 < hi


def test_fixed_effects_logistic_recovers_a_known_slope():
    rng = np.random.default_rng(12)
    g = np.repeat(np.arange(8), 800)
    x = rng.normal(size=len(g))
    eta = 1.0 * x + rng.normal(scale=1.5, size=8)[g]
    y = rng.random(len(g)) < 1 / (1 + np.exp(-eta))
    fit = core.logistic_fixed_effects(y, x, g)
    assert abs(fit["slope"] - 1.0) < 3 * fit["se"] and fit["se"] < 0.05


def test_matched_k_masks_follow_the_runner_and_hold_k_minus_one_competitors():
    source = (ROOT / "scripts" / "analysis" / "resolution_panel_v2.py").read_text()
    for line in ("order = np.random.default_rng(draw).permutation(n_units)",
                 "competitors = [j for j in order if j != v][:k_value - 1]"):
        assert line in source, f"the runner no longer contains {line!r}; re-derive the masks"
    for mask in core.matched_k_masks(25, 8, 3):
        assert not mask.diagonal().any()
        assert np.all(mask.sum(axis=1) == 7)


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
