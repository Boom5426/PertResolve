"""Pure functions behind the calibration arms of PREREG_RESOLUTION_CALIBRATION_v1.

Nothing here writes a file. The arms in ``resolution_null_calibration.py`` call these on a
configuration cached by ``resolution_cache.py``.

Two kinds of function live here, and the distinction is the point of the module:

**Replays** reproduce, exactly, the cell draws the released criterion made. ``window.py``
draws its control sample and each perturbation's two halves from one ``RandomState(seed + s)``
per seed, in a fixed order; ``profiles.py`` shuffles the control and then each perturbation
from another. A null that is meant to apply to the released fractions has to be scored against
those same control draws, and must not take its own cells from the cells those draws used.
``tests/test_resolution_calibration.py`` checks every replay against the released functions.

**Copies** of the released decision arithmetic, made so that a pseudo-unit (cells that are not
a real perturbation) can be scored by exactly the rule a real one was. Each copy is tested to
equal the released function on the same inputs. The only deliberate departure is the
per-unit debiasing of the identification statistic, which is returned *beside* the released
value and never in its place.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from pertresolve.resolution.window import energy_distance

MASTER_SEED = 20261109


# --------------------------------------------------------------------------------------------
# The cache
# --------------------------------------------------------------------------------------------
@dataclass
class Cache:
    """One configuration, as the released criterion saw it."""

    name: str
    X: np.ndarray                 # float64, the matrix handed to the criterion
    labels: np.ndarray            # str, one per row of X
    control: str
    perturbations: list[str]      # scored units, in profile row order
    builds: np.ndarray            # (S, n, K) group 0
    truths: np.ndarray            # (S, n, K) group 1
    signals: np.ndarray           # (S, n, 2, K) groups 2 and 3
    win_perturbations: list[str]
    win_rankable: np.ndarray
    depth: int
    n_seeds: int
    seed: int
    eta2_pool: float
    meta: dict

    @property
    def control_idx(self) -> np.ndarray:
        return np.where(self.labels == self.control)[0]


def load_cache(path: Path) -> Cache:
    path = Path(path)
    meta = json.loads((path / "meta.json").read_text())
    prof = np.load(path / "profiles.npz", allow_pickle=False)
    X = np.asarray(np.load(path / "X.npy"), dtype=np.float64)
    return Cache(
        name=meta["name"], X=X, labels=np.load(path / "labels.npy").astype(str),
        control=meta["control"], perturbations=[str(p) for p in prof["perturbations"]],
        builds=prof["builds"], truths=prof["truths"], signals=prof["signals"],
        win_perturbations=[str(p) for p in prof["win_perturbations"]],
        win_rankable=prof["win_rankable"].astype(bool),
        depth=int(meta["depth"]), n_seeds=int(meta["n_seeds"]), seed=int(meta["seed"]),
        eta2_pool=float(meta["stats"]["eta2"]), meta=meta)


def spawn(*key: int) -> np.random.Generator:
    """An independent generator for one (configuration, arm, repetition) key."""
    return np.random.default_rng(np.random.SeedSequence([MASTER_SEED, *key]))


def name_key(name: str) -> int:
    """A stable integer for a configuration name (Python's ``hash`` is salted per process)."""
    return int.from_bytes(name.encode("utf-8"), "little") % (2 ** 31)


# --------------------------------------------------------------------------------------------
# Replays of the released draws
# --------------------------------------------------------------------------------------------
def label_index(labels: np.ndarray) -> dict[str, np.ndarray]:
    """``{label: np.where(labels == label)[0]}`` for every label, in one pass.

    A stable sort keeps each label's indices ascending, so every array equals what
    ``np.where`` returns and a replay that copies from it consumes the RNG identically.
    """
    labels = np.asarray(labels)
    names, inv = np.unique(labels, return_inverse=True)
    order = np.argsort(inv, kind="stable")
    bounds = np.cumsum(np.bincount(inv, minlength=len(names)))[:-1]
    return {str(n): idx for n, idx in zip(names, np.split(order, bounds))}


def _where(labels, index, name):
    return np.where(labels == name)[0] if index is None else index[str(name)].copy()


def released_window_draws(labels: np.ndarray, control: str, units: list[str], depth: int,
                          n_seeds: int, seed: int, index: dict | None = None):
    """The control sample and the two halves ``detection_window`` drew, per seed.

    Mirrors ``window.py:134-142``: per seed one ``RandomState(seed + s)``; first a control
    sample of ``depth`` cells, then, for each unit in order, a shuffle of its cell indices
    whose first two blocks of ``depth`` are the halves.

    Returns:
        ``ctrl``: list of ``n_seeds`` index arrays. ``halves``: list over units of lists over
        seeds of ``(first, second)`` index arrays.
    """
    labels = np.asarray(labels)
    control_idx = _where(labels, index, control)
    ctrl, halves = [], [[] for _ in units]
    for s in range(n_seeds):
        rng = np.random.RandomState(seed + s)
        ctrl.append(rng.choice(control_idx, min(depth, len(control_idx)), replace=False))
        for u, p in enumerate(units):
            idx = _where(labels, index, p)
            rng.shuffle(idx)
            halves[u].append((idx[:depth], idx[depth:2 * depth]))
    return ctrl, halves


def released_reference_draws(labels: np.ndarray, control: str, depth: int, n_seeds: int,
                             seed: int, index: dict | None = None) -> list[np.ndarray]:
    """The control cells behind each seed's shared profile reference (``profiles.py:131-141``).

    ``resolution_profiles`` calls ``group_profiles`` once with ``seed`` and then once per
    ``seed + s``; the first call repeats the ``s = 0`` draw, so ``n_seeds`` draws cover all.
    """
    labels = np.asarray(labels)
    out = []
    for s in range(n_seeds):
        rng = np.random.RandomState(seed + s)
        control_idx = _where(labels, index, control)
        rng.shuffle(control_idx)
        out.append(control_idx[:min(depth, len(control_idx))].copy())
    return out


def released_profile_groups(labels: np.ndarray, control: str, units: list[str], depth: int,
                            n_seeds: int, seed: int, n_groups: int = 4,
                            index: dict | None = None) -> np.ndarray:
    """Cell indices of every released profile group, ``(n_seeds, n_units, n_groups, depth)``.

    Mirrors ``group_profiles``: one ``RandomState(seed + s)``, the control shuffle first, then
    each unit's shuffle in order. Used by the tests and to confirm disjointness.
    """
    labels = np.asarray(labels)
    out = np.empty((n_seeds, len(units), n_groups, depth), dtype=np.int64)
    for s in range(n_seeds):
        rng = np.random.RandomState(seed + s)
        control_idx = _where(labels, index, control)
        rng.shuffle(control_idx)
        for u, p in enumerate(units):
            idx = _where(labels, index, p)
            rng.shuffle(idx)
            for g in range(n_groups):
                out[s, u, g] = idx[g * depth:(g + 1) * depth]
    return out


def available_control(cache: Cache) -> np.ndarray:
    """Control cells used by no released control draw and no released reference."""
    n_win = min(cache.n_seeds, 8)
    ctrl, _ = released_window_draws(cache.labels, cache.control, [], cache.depth, n_win,
                                    cache.seed)
    refs = released_reference_draws(cache.labels, cache.control, cache.depth, cache.n_seeds,
                                    cache.seed)
    # Every block above must be the one the released criterion drew. The window's control
    # draw is the first use of its generator and the reference shuffle the first use of the
    # profile generator, so neither depends on the units that follow.
    used = np.unique(np.concatenate(ctrl + refs))
    return np.setdiff1d(cache.control_idx, used)


def reference_means(cache: Cache) -> list[np.ndarray]:
    refs = released_reference_draws(cache.labels, cache.control, cache.depth, cache.n_seeds,
                                    cache.seed)
    return [cache.X[r].mean(axis=0) for r in refs]


# --------------------------------------------------------------------------------------------
# Detection arithmetic (copy of window.py:144-153)
# --------------------------------------------------------------------------------------------
def detection_from_halves(X: np.ndarray, halves, ctrl) -> dict[str, np.ndarray]:
    """Score units from explicit draws with the released detection arithmetic."""
    self_draws = np.array([[energy_distance(X[f], X[g]) for f, g in unit] for unit in halves])
    null_draws = np.array([[energy_distance(X[f], X[ctrl[s]])
                            for s, (f, _) in enumerate(unit)] for unit in halves])
    if len(halves) == 0:
        empty = np.empty(0)
        return dict(d_self=empty, d_null=empty, width=empty, signal=empty,
                    rankable=np.empty(0, dtype=bool))
    d_self = np.median(self_draws, axis=1)
    d_null = np.median(null_draws, axis=1)
    width = np.percentile(self_draws, 97.5, axis=1) - np.percentile(self_draws, 2.5, axis=1)
    signal = d_null - d_self
    return dict(d_self=d_self, d_null=d_null, width=width, signal=signal,
                rankable=signal > width)


def detection_unitwise(X: np.ndarray, halves, ctrl_us) -> dict[str, np.ndarray]:
    """``detection_from_halves`` with a control sample per unit and seed, ``ctrl_us[u][s]``.

    Same arithmetic as ``window.py:144-153``; only the control sample differs, so ``d_self`` and
    ``width`` equal the released values whenever ``halves`` are the released halves.
    """
    self_draws = np.array([[energy_distance(X[f], X[g]) for f, g in unit] for unit in halves])
    null_draws = np.array([[energy_distance(X[f], X[ctrl_us[u][s]])
                            for s, (f, _) in enumerate(unit)] for u, unit in enumerate(halves)])
    if len(halves) == 0:
        empty = np.empty(0)
        return dict(d_self=empty, d_null=empty, width=empty, signal=empty,
                    rankable=np.empty(0, dtype=bool))
    d_self = np.median(self_draws, axis=1)
    d_null = np.median(null_draws, axis=1)
    width = np.percentile(self_draws, 97.5, axis=1) - np.percentile(self_draws, 2.5, axis=1)
    signal = d_null - d_self
    return dict(d_self=d_self, d_null=d_null, width=width, signal=signal,
                rankable=signal > width)


def control_pools(plate: np.ndarray, control_idx: np.ndarray) -> dict[str, np.ndarray]:
    """Control cell indices per plate value."""
    plate = np.asarray(plate).astype(str)
    out = {}
    for p in np.unique(plate[control_idx]):
        out[str(p)] = np.sort(control_idx[plate[control_idx] == p])
    return out


def matched_control(first: np.ndarray, plate: np.ndarray, pools: dict[str, np.ndarray],
                    rng: np.random.Generator) -> np.ndarray | None:
    """One control cell per cell of ``first``, from the same plate, without replacement.

    Plates are visited in sorted order so the draw is reproducible from ``rng``. Returns
    ``None`` when some plate holds fewer control cells than the half needs from it.
    """
    first = np.asarray(first)
    of_first = np.asarray(plate)[first].astype(str)   # subset first: plate spans every cell
    out = np.empty(len(first), dtype=np.int64)
    for p in sorted(set(of_first.tolist())):
        at = np.flatnonzero(of_first == p)
        pool = pools.get(p)
        if pool is None or len(pool) < len(at):
            return None
        out[at] = rng.choice(pool, size=len(at), replace=False)
    return out


def independent_halves(pools: list[np.ndarray], depth: int, n_seeds: int,
                       rng: np.random.Generator):
    """Two halves per seed for each pool, from an independent stream."""
    out = []
    for pool in pools:
        unit = []
        for _ in range(n_seeds):
            perm = rng.permutation(pool)
            unit.append((perm[:depth], perm[depth:2 * depth]))
        out.append(unit)
    return out


def partition(cells: np.ndarray, size: int, cap: int, rng: np.random.Generator):
    """Disjoint blocks of ``size`` cells, at most ``cap`` of them."""
    perm = rng.permutation(cells)
    k = min(len(perm) // size, cap)
    return [perm[i * size:(i + 1) * size] for i in range(k)]


# --------------------------------------------------------------------------------------------
# Profiles and per-unit noise
# --------------------------------------------------------------------------------------------
def pseudo_profiles(X: np.ndarray, pools: list[np.ndarray], refs: list[np.ndarray],
                    depth: int, rng: np.random.Generator, n_groups: int = 4) -> np.ndarray:
    """``(S, n_pools, n_groups, K)`` profiles built the way ``group_profiles`` builds them.

    Per seed, each pool's cells are shuffled once and cut into disjoint blocks of ``depth``,
    and every block subtracts that seed's released shared reference, so a pseudo-unit's
    profile carries the same reference noise as the real units it is compared with.
    """
    S, K = len(refs), X.shape[1]
    out = np.empty((S, len(pools), n_groups, K))
    for s in range(S):
        for u, pool in enumerate(pools):
            perm = rng.permutation(pool)
            for g in range(n_groups):
                out[s, u, g] = X[perm[g * depth:(g + 1) * depth]].mean(axis=0) - refs[s]
    return out


def unit_noise(builds: np.ndarray, truths: np.ndarray) -> np.ndarray:
    """Per-unit per-profile noise from groups 0 and 1, which identification never uses.

    ``E[0.5 * ||g0 - g1||^2] = eta2_v`` because the shared reference cancels. Averaged over
    seeds. Shapes ``(S, n, K)`` in, ``(n,)`` out.
    """
    return 0.5 * ((builds - truths) ** 2).sum(axis=-1).mean(axis=0)


# --------------------------------------------------------------------------------------------
# Identification arithmetic (copy of scaling.py:294-307 and report.py:276-296)
# --------------------------------------------------------------------------------------------
def _sq_dists(mat: np.ndarray, mask: np.ndarray | None) -> np.ndarray:
    gram = mat @ mat.T
    sq = np.diag(gram)
    out = sq[:, None] + sq[None, :] - 2.0 * gram
    np.fill_diagonal(out, np.inf)
    if mask is not None:
        out = np.where(mask, out, np.inf)
    return out


def nn_separations(signal: np.ndarray, eta2_pool: float, mask: np.ndarray | None = None,
                   eta2_unit: np.ndarray | None = None):
    """One seed's nearest-competitor separations, released and per-unit debiased.

    Args:
        signal: ``(n, 2, K)`` signal groups of one seed.
        eta2_pool: the released pooled noise.
        mask: optional ``(n, n)`` candidate mask, as in the released estimator.
        eta2_unit: optional ``(n,)`` per-unit noise; when given, the corrected separation
            ``0.5 * ((d_b[i, j_a] - e_i - e_ja) + (d_a[i, j_b] - e_i - e_jb))`` is returned.

    Returns:
        ``released`` (n,), ``corrected`` (n,) or None, ``j_a`` and ``j_b`` (n,) competitors.
    """
    signal = np.asarray(signal, dtype=np.float64)
    n = signal.shape[0]
    a, b = signal[:, 0, :], signal[:, 1, :]
    da, db = _sq_dists(a, mask), _sq_dists(b, mask)
    ja, jb = da.argmin(axis=1), db.argmin(axis=1)
    rows = np.arange(n)
    released = 0.5 * (db[rows, ja] + da[rows, jb]) - 2.0 * eta2_pool
    corrected = None
    if eta2_unit is not None:
        e = np.asarray(eta2_unit, dtype=np.float64)
        corrected = 0.5 * ((db[rows, ja] - e - e[ja]) + (da[rows, jb] - e - e[jb]))
    return released, corrected, ja, jb


def query_separations(qa: np.ndarray, qb: np.ndarray, ca: np.ndarray, cb: np.ndarray,
                      eta2_pool: float, e_q: float | None = None,
                      e_c: np.ndarray | None = None):
    """The same statistic for one query against an explicit candidate list.

    ``qa``/``qb`` are the query's two signal profiles; ``ca``/``cb`` the candidates', shape
    ``(m, K)``. Used for pseudo-units, which are not rows of the cached profile matrix.
    """
    da = ((ca - qa) ** 2).sum(axis=1)
    db = ((cb - qb) ** 2).sum(axis=1)
    ja, jb = int(da.argmin()), int(db.argmin())
    released = 0.5 * (db[ja] + da[jb]) - 2.0 * eta2_pool
    corrected = None
    if e_q is not None and e_c is not None:
        corrected = 0.5 * ((db[ja] - e_q - e_c[ja]) + (da[jb] - e_q - e_c[jb]))
    return released, corrected, ja, jb


def identification_rule(sep_by_seed: np.ndarray):
    """``report.py:289-296``: mean over seeds exceeds the 2.5 to 97.5 percentile spread."""
    sep_by_seed = np.asarray(sep_by_seed, dtype=np.float64)
    seps = sep_by_seed.mean(axis=0)
    if len(sep_by_seed) < 3:
        return np.zeros(seps.shape, dtype=bool), seps, np.full(seps.shape, np.nan)
    spread = (np.percentile(sep_by_seed, 97.5, axis=0)
              - np.percentile(sep_by_seed, 2.5, axis=0))
    return seps > spread, seps, spread


def stream_calls(X: np.ndarray, labels: np.ndarray, control: str, units: list[str],
                 depth: int, n_seeds: int, seed: int, index: dict | None = None) -> dict:
    """The released per-unit detection and identification calls for one base seed.

    Equivalent to ``resolution_profiles`` followed by ``score_profiles`` for the two calls
    (tested bit for bit), without the ceiling, the graded predictors and the bootstrap, which
    the reproducibility arm does not read. ``index`` from :func:`label_index` makes it fast on
    millions of cells.
    """
    from pertresolve.resolution.scaling import gram_of, signal_noise, stats_from_gram

    n_win = min(n_seeds, 8)
    ctrl, halves = released_window_draws(labels, control, units, depth, n_win, seed, index)
    det = detection_from_halves(X, halves, ctrl)
    groups = released_profile_groups(labels, control, units, depth, n_seeds, seed,
                                     index=index)
    refs = released_reference_draws(labels, control, depth, n_seeds, seed, index)
    n = len(units)
    ssw_acc, d2_acc = np.zeros(n), np.zeros((n, n))
    builds, truths, signals = [], [], []
    for s in range(n_seeds):
        prof = X[groups[s]].mean(axis=2) - X[refs[s]].mean(axis=0)
        sig = prof[:, 2:]
        ssw, d2 = stats_from_gram(gram_of(sig), n, 2)
        ssw_acc += ssw
        d2_acc += d2
        builds.append(prof[:, 0])
        truths.append(prof[:, 1])
        signals.append(sig)
    eta2 = signal_noise(ssw_acc / n_seeds, d2_acc / n_seeds, 2)["eta2"]
    by_seed = np.stack([nn_separations(sg, eta2)[0] for sg in signals])
    identified, seps, spread = identification_rule(by_seed)
    return dict(rankable=det["rankable"], identified=identified, separations=seps,
                spread=spread, eta2=eta2, builds=np.stack(builds), truths=np.stack(truths),
                signals=np.stack(signals))


def matched_k_masks(n_units: int, k: int, draws: int):
    """The runner's matched-K masks (``resolution_panel_v2.py:523-528``), one per draw."""
    for draw in range(draws):
        order = np.random.default_rng(draw).permutation(n_units)
        mask = np.zeros((n_units, n_units), dtype=bool)
        for v in range(n_units):
            competitors = [j for j in order if j != v][:k - 1]
            mask[v, competitors] = True
        yield mask


# --------------------------------------------------------------------------------------------
# Statistics
# --------------------------------------------------------------------------------------------
def wilson(p_hat: float, n: float, alpha: float = 0.05) -> tuple[float, float]:
    """Wilson interval for a proportion ``p_hat`` observed on ``n`` independent units."""
    from scipy.stats import norm

    if n <= 0:
        return (float("nan"), float("nan"))
    z = float(norm.ppf(1 - alpha / 2))
    denom = 1 + z * z / n
    centre = (p_hat + z * z / (2 * n)) / denom
    half = z * np.sqrt(p_hat * (1 - p_hat) / n + z * z / (4 * n * n)) / denom
    lo = 0.0 if p_hat <= 0.0 else max(0.0, centre - half)     # exact at the boundaries
    hi = 1.0 if p_hat >= 1.0 else min(1.0, centre + half)
    return (float(lo), float(hi))


def cohen_kappa(a: np.ndarray, b: np.ndarray) -> float:
    a, b = np.asarray(a, dtype=bool), np.asarray(b, dtype=bool)
    po = float((a == b).mean())
    pa, pb = a.mean(), b.mean()
    pe = float(pa * pb + (1 - pa) * (1 - pb))
    return float("nan") if pe == 1.0 else (po - pe) / (1 - pe)


def bh_reject(p: np.ndarray, q: float = 0.05, dependent: bool = False) -> np.ndarray:
    """Benjamini-Hochberg; with ``dependent`` the Benjamini-Yekutieli correction."""
    p = np.asarray(p, dtype=np.float64)
    m = len(p)
    if m == 0:
        return np.zeros(0, dtype=bool)
    c = np.sum(1.0 / np.arange(1, m + 1)) if dependent else 1.0
    order = np.argsort(p)
    passed = p[order] <= q * np.arange(1, m + 1) / (m * c)
    k = np.flatnonzero(passed).max() + 1 if passed.any() else 0
    out = np.zeros(m, dtype=bool)
    out[order[:k]] = True
    return out


def cluster_bootstrap_rate(hits: np.ndarray, clusters: np.ndarray, n_boot: int,
                           rng: np.random.Generator) -> tuple[float, float, float]:
    """Pooled rate with a percentile interval from resampling whole clusters."""
    hits = np.asarray(hits, dtype=np.float64)
    clusters = np.asarray(clusters)
    keys, inv = np.unique(clusters, return_inverse=True)
    sums = np.bincount(inv, weights=hits, minlength=len(keys))
    counts = np.bincount(inv, minlength=len(keys)).astype(np.float64)
    rate = float(sums.sum() / counts.sum())
    draws = rng.integers(0, len(keys), size=(n_boot, len(keys)))
    boot = sums[draws].sum(axis=1) / counts[draws].sum(axis=1)
    return rate, float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))


def cluster_bootstrap_sums(sums: np.ndarray, counts: np.ndarray, n_boot: int,
                           rng: np.random.Generator) -> tuple[float, float, float]:
    """Pooled ratio ``sum(sums) / sum(counts)`` with a percentile interval over clusters."""
    sums = np.asarray(sums, dtype=np.float64)
    counts = np.asarray(counts, dtype=np.float64)
    if counts.sum() == 0:
        return float("nan"), float("nan"), float("nan")
    rate = float(sums.sum() / counts.sum())
    draws = rng.integers(0, len(sums), size=(n_boot, len(sums)))
    boot = sums[draws].sum(axis=1) / np.maximum(counts[draws].sum(axis=1), 1e-300)
    return rate, float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))


def two_level_bootstrap(hits: np.ndarray, outer: np.ndarray, inner: np.ndarray, n_boot: int,
                        rng: np.random.Generator) -> tuple[float, float, float]:
    """Pooled rate with clusters resampled first, then source units within each cluster."""
    hits = np.asarray(hits, dtype=np.float64)
    outer, inner = np.asarray(outer), np.asarray(inner)
    if len(hits) == 0:
        return float("nan"), float("nan"), float("nan")
    groups = []
    for o in np.unique(outer):
        m = outer == o
        keys, inv = np.unique(inner[m], return_inverse=True)
        groups.append((np.bincount(inv, weights=hits[m], minlength=len(keys)),
                       np.bincount(inv, minlength=len(keys)).astype(np.float64)))
    rate = float(hits.mean())
    boot = np.empty(n_boot)
    for b in range(n_boot):
        s = c = 0.0
        for g in rng.integers(0, len(groups), size=len(groups)):
            gs, gc = groups[g]
            pick = rng.integers(0, len(gs), size=len(gs))
            s += gs[pick].sum()
            c += gc[pick].sum()
        boot[b] = s / c
    return rate, float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))


def logistic_fixed_effects(y: np.ndarray, x: np.ndarray, groups: np.ndarray,
                           max_iter: int = 100, tol: float = 1e-10) -> dict[str, float]:
    """Unpenalised logistic regression of ``y`` on ``x`` with one intercept per group.

    Newton-Raphson; the standard error of the slope is from the inverse observed information.
    Groups whose outcomes are all 0 or all 1 carry no information on the slope and are
    dropped first, which is what a conditional fixed-effects fit would do.
    """
    y = np.asarray(y, dtype=np.float64)
    x = np.asarray(x, dtype=np.float64)
    groups = np.asarray(groups)
    keep = np.zeros(len(y), dtype=bool)
    for g in np.unique(groups):
        m = groups == g
        if 0 < y[m].sum() < m.sum():
            keep |= m
    y, x, groups = y[keep], x[keep], groups[keep]
    levels = np.unique(groups)
    if len(levels) == 0:
        return dict(slope=float("nan"), se=float("nan"), z=float("nan"), n=0, n_groups=0)
    D = (groups[:, None] == levels[None, :]).astype(np.float64)
    Z = np.column_stack([x, D])
    beta = np.zeros(Z.shape[1])
    for _ in range(max_iter):
        eta = np.clip(Z @ beta, -35, 35)
        p = 1.0 / (1.0 + np.exp(-eta))
        W = p * (1 - p)
        H = Z.T @ (Z * W[:, None])
        step = np.linalg.solve(H, Z.T @ (y - p))
        beta += step
        if np.max(np.abs(step)) < tol:
            break
    eta = np.clip(Z @ beta, -35, 35)
    p = 1.0 / (1.0 + np.exp(-eta))
    H = Z.T @ (Z * (p * (1 - p))[:, None])
    se = float(np.sqrt(np.linalg.inv(H)[0, 0]))
    return dict(slope=float(beta[0]), se=se, z=float(beta[0] / se), n=int(len(y)),
                n_groups=int(len(levels)))


# --------------------------------------------------------------------------------------------
# Permutation energy test
# --------------------------------------------------------------------------------------------
def energy_perm_test(A: np.ndarray, B: np.ndarray, n_perm: int, rng: np.random.Generator,
                     batch: int = 250) -> tuple[float, float]:
    """Two-sample energy test by label permutation, same V-statistic as ``energy_distance``.

    Returns the observed statistic and ``p = (1 + #{E_perm >= E_obs}) / (1 + n_perm)``.
    Valid when the pooled cells are exchangeable under the null.
    """
    Z = np.vstack([A, B]).astype(np.float64)
    m, n = len(A), len(B)
    sq = (Z ** 2).sum(axis=1)
    D = np.sqrt(np.maximum(sq[:, None] + sq[None, :] - 2.0 * Z @ Z.T, 0.0))
    np.fill_diagonal(D, 0.0)
    total = D.sum()

    def stat(L: np.ndarray) -> np.ndarray:            # L: (P, m + n) indicator of group A
        Q = L @ D
        s_aa = (Q * L).sum(axis=1)
        s_ab = (Q * (1.0 - L)).sum(axis=1)
        s_bb = total - 2.0 * s_ab - s_aa
        return 2.0 * s_ab / (m * n) - s_aa / (m * m) - s_bb / (n * n)

    base = np.zeros(m + n)
    base[:m] = 1.0
    e_obs = float(stat(base[None, :])[0])
    exceed, done = 0, 0
    while done < n_perm:
        k = min(batch, n_perm - done)
        L = np.stack([rng.permutation(base) for _ in range(k)])
        exceed += int((stat(L) >= e_obs - 1e-12 * abs(e_obs)).sum())
        done += k
    return e_obs, (1 + exceed) / (1 + n_perm)
