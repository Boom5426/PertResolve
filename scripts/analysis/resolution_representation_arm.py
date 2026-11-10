"""Representation arm (5.8) of docs/PREREG_RESOLUTION_CALIBRATION_v1.md.

The released criterion reduces the stored matrix to 50 principal components. This arm asks
whether the cross-configuration claims survive two other representations of the same cells:

    released     the cached 50 components of the stored matrix
    lognorm      library size normalised to 10,000, log1p, then 50 components
    ctrl_basis   50 components fitted on the control cells only, applied to every cell

The cells come from the frozen runner itself: its reduction step is intercepted, the matrix
and the retained rows are captured, and the runner stops there. The captured row count and
labels are checked against the cache, so every representation describes the cells the
released criterion scored. The detection and identification calls are then made with the
same seed on each representation; the cell draws depend only on the labels, so they are
identical across representations.

Both new reductions use the runner's own implicit-centring randomised PCA
(``_randomized_pca_sparse``), on every configuration, so that no configuration's comparison
mixes reduction algorithms within the new representations. The released representation keeps
whatever path the runner took (recorded as ``reduce_path``).

Usage:

    python resolution_representation_arm.py --cache-root CACHE --out OUT --config NAME
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from pertresolve.paths import reject_repo_results  # noqa: E402

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("resolution_calibration_core",
                                               HERE / "resolution_calibration_core.py")
core = importlib.util.module_from_spec(_spec)
sys.modules["resolution_calibration_core"] = core
_spec.loader.exec_module(core)

PREREG = "docs/PREREG_RESOLUTION_CALIBRATION_v1.md"
TARGET_SUM = 1e4
N_COMPONENTS = 50
K_MATCHED, K_DRAWS = 40, 10


class _Captured(Exception):
    pass


def load_runner():
    spec = importlib.util.spec_from_file_location("resolution_panel_v2",
                                                  HERE / "resolution_panel_v2.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def capture_matrix(runner, argv: list[str]):
    """Run the frozen runner up to its reduction and return ``(matrix, keep)``."""
    box = {}

    def grab(adata, keep, *a, **k):
        box["X"], box["keep"] = adata.X, np.asarray(keep, dtype=bool)
        raise _Captured

    original = runner._reduce
    runner._reduce = grab
    try:
        runner.main(argv)
    except _Captured:
        pass
    finally:
        runner._reduce = original
    if "X" not in box:
        raise SystemExit("the runner finished without reaching its reduction")
    return box["X"], box["keep"]


def make_lognorm_mapped(base_cls):
    class LogNormMapped(base_cls):
        """A memory-mapped CSR whose blocks are normalised and log1p'd on the fly."""

        def __init__(self, src):
            self.__dict__.update(src.__dict__)
            self.dtype = np.dtype(np.float32)

        def block(self, lo, hi):
            return _lognorm_csr(super().block(lo, hi))

    return LogNormMapped


def _lognorm_csr(M):
    import scipy.sparse as sp

    M = sp.csr_matrix(M, dtype=np.float32)
    totals = np.asarray(M.sum(axis=1)).ravel().astype(np.float64)
    scale = np.divide(TARGET_SUM, totals, out=np.zeros_like(totals), where=totals > 0)
    out = sp.diags(scale.astype(np.float32)) @ M
    out = sp.csr_matrix(out, dtype=np.float32)
    out.data = np.log1p(out.data)
    return out


def _rows_csr(M, rows: np.ndarray, mapped_cls):
    """Rows of the captured matrix as an in-memory CSR (float32)."""
    import scipy.sparse as sp

    if isinstance(M, mapped_cls):
        pieces = []
        rows = np.sort(rows)
        cuts = np.flatnonzero(np.diff(rows) != 1)
        starts = np.concatenate(([0], cuts + 1))
        ends = np.concatenate((cuts + 1, [len(rows)]))
        for a, b in zip(starts, ends):
            pieces.append(M.block(int(rows[a]), int(rows[b - 1]) + 1))
        return sp.vstack(pieces, format="csr").astype(np.float32)
    sub = M[rows]
    return sp.csr_matrix(sub, dtype=np.float32)


def control_basis_scores(M, keep_rows: np.ndarray, ctrl_rows: np.ndarray, mapped_cls,
                         seed: int) -> np.ndarray:
    """Components fitted on control rows (implicit centring), applied to every kept row."""
    C = _rows_csr(M, keep_rows[ctrl_rows], mapped_cls).astype(np.float64)
    n, p = C.shape
    mu = np.asarray(C.mean(axis=0)).ravel()
    k = min(N_COMPONENTS + 10, min(n, p))
    rng = np.random.RandomState(seed)

    def mm(B):
        return C @ B - (mu @ B)[None, :]

    def rmm(B):
        return C.T @ B - np.outer(mu, B.sum(axis=0))

    Q, _ = np.linalg.qr(mm(rng.normal(size=(p, k))))
    for _ in range(7):
        Z, _ = np.linalg.qr(rmm(Q))
        Q, _ = np.linalg.qr(mm(Z))
    _, _, Vt = np.linalg.svd(rmm(Q).T, full_matrices=False)
    V = Vt[:N_COMPONENTS].T                                  # (p, 50)
    shift = mu @ V
    out = np.empty((len(keep_rows), N_COMPONENTS))
    step = 50_000
    for lo in range(0, len(keep_rows), step):
        block = _rows_csr(M, keep_rows[lo:lo + step], mapped_cls).astype(np.float64)
        out[lo:lo + step] = np.asarray(block @ V) - shift[None, :]
    return out


def lognorm_scores(runner, M, keep: np.ndarray, seed: int) -> np.ndarray:
    if isinstance(M, runner.MappedCSR):
        if not keep.all():
            raise SystemExit("a memory-mapped matrix with a row selection is not supported")
        return runner._randomized_pca_sparse(make_lognorm_mapped(runner.MappedCSR)(M),
                                             N_COMPONENTS, seed)
    T = _lognorm_csr(_rows_csr(M, np.flatnonzero(keep), runner.MappedCSR))
    return runner._randomized_pca_sparse(T, N_COMPONENTS, seed)


def calls_for(X, cache: core.Cache, index) -> dict:
    c = core.stream_calls(X, cache.labels, cache.control, cache.perturbations, cache.depth,
                          cache.n_seeds, cache.seed, index)
    n = len(cache.perturbations)
    k40 = None
    if n >= K_MATCHED:
        fr = []
        for mask in core.matched_k_masks(n, K_MATCHED, K_DRAWS):
            by_seed = np.stack([core.nn_separations(sg, c["eta2"], mask)[0]
                                for sg in c["signals"]])
            fr.append(float(core.identification_rule(by_seed)[0].mean()))
        k40 = float(np.mean(fr))
    return dict(rankable=c["rankable"], identified=c["identified"],
                detectable_fraction=float(c["rankable"].mean()),
                identifiable_fraction=float(c["identified"].mean()),
                identifiable_k40=k40, eta2=float(c["eta2"]))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache-root", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True,
                    help="output root; refused inside the repository's results/ tree")
    ap.add_argument("--config", required=True)
    a = ap.parse_args(argv)
    a.out = reject_repo_results(a.out)
    dest = a.out / "representation"
    dest.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    cache = core.load_cache(a.cache_root / a.config)
    rc = cache.meta.get("raw_check", {})
    runner = load_runner()
    argv_r = list(cache.meta["runner_argv"])
    with tempfile.TemporaryDirectory() as tmp:
        argv_r[argv_r.index("--out") + 1] = tmp
        M, keep = capture_matrix(runner, argv_r)
    keep_rows = np.flatnonzero(keep)
    if len(keep_rows) != len(cache.labels):
        raise SystemExit(f"{a.config}: runner retained {len(keep_rows)} rows, cache has "
                         f"{len(cache.labels)}")
    index = core.label_index(cache.labels)

    reps = {"released": cache.X}
    timings = {}
    is_counts = (rc.get("frac_integer", 0.0) or 0.0) >= 0.99 and not rc.get("any_negative")
    if is_counts:
        t = time.time()
        reps["lognorm"] = lognorm_scores(runner, M, keep, cache.seed)
        timings["lognorm"] = round(time.time() - t, 1)
    t = time.time()
    reps["ctrl_basis"] = control_basis_scores(M, keep_rows, cache.control_idx,
                                              runner.MappedCSR, cache.seed)
    timings["ctrl_basis"] = round(time.time() - t, 1)
    del M

    results, rows = {}, {}
    for name, X in reps.items():
        X = np.asarray(X, dtype=np.float64)
        c = calls_for(X, cache, index)
        if name == "released" and not np.array_equal(c["rankable"], cache.win_rankable):
            raise SystemExit(f"{a.config}: released representation does not reproduce the "
                             "cached detection calls")
        rows[name] = c
        results[name] = {k: c[k] for k in ("detectable_fraction", "identifiable_fraction",
                                           "identifiable_k40", "eta2")}
        results[name]["X_sha256"] = hashlib.sha256(
            np.ascontiguousarray(X).view(np.uint8)).hexdigest()
    agreement = {}
    for name in reps:
        if name == "released":
            continue
        agreement[name] = {
            "kappa_detection": core.cohen_kappa(rows["released"]["rankable"], rows[name]["rankable"]),
            "kappa_identification": core.cohen_kappa(rows["released"]["identified"],
                                                     rows[name]["identified"])}
    counts = np.array([len(index[p]) for p in cache.perturbations])
    payload = {
        "prereg": PREREG, "arm": "representation", "config": a.config,
        "raw_check": rc, "is_counts": is_counts,
        "lognorm_skipped_reason": None if is_counts else "stored matrix is not raw counts",
        "reduce_path_released": cache.meta.get("reduce_path"),
        "n_units": len(cache.perturbations), "n_cells_scored": int(len(keep_rows)),
        "median_cells_per_unit": float(np.median(counts)),
        "representations": results, "agreement_with_released": agreement,
        "seconds": round(time.time() - t0, 1), "timings": timings}
    (dest / f"{a.config}.json").write_text(json.dumps(payload, indent=2, default=float))
    import pandas as pd
    table = {"perturbation": [p.replace("\x1f", " | ") for p in cache.perturbations],
             "n_cells": counts}
    for name, c in rows.items():
        table[f"detectable_{name}"] = c["rankable"]
        table[f"identified_{name}"] = c["identified"]
    pd.DataFrame(table).to_csv(dest / f"{a.config}.csv", index=False)
    print(json.dumps({k: payload[k] for k in ("config", "representations", "seconds")},
                     indent=2, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main())
