"""Cache one panel configuration's reduced matrix and profiles, and gate it against the record.

Part of ``docs/PREREG_RESOLUTION_CALIBRATION_v1.md``. The calibration arms (control nulls,
self-split nulls, Monte Carlo reproducibility, calibrated variants) all need the exact
matrix and cell draws the frozen criterion saw. Re-deriving them inside each arm would re-run
the most expensive and least reproducible step, the reduction, once per arm. So it is run
once, here, by the frozen panel runner itself, and what the runner computes is saved.

Nothing in the released code path changes. ``scripts/analysis/resolution_panel_v2.py`` is
loaded as a module and its ``main`` is called with the original arguments. Two calls are
intercepted on the way, and each interceptor calls the original and returns its result
untouched:

  ``_reduce``                  records which reduction ran, a raw-count check on the input
                               matrix, and the ``obs`` side columns of the retained cells
  ``resolution_profiles``      saves ``X``, the labels, the control, the profile set and the
                               detection window, the first time it is called

The runner then writes its own JSON and units CSV to its own ``--out``, exactly as in the
panel batches, and those are compared unit by unit with the committed record. A cache whose
units disagree with the record is still written, because a disagreement is a finding, but its
gate says so and the calibration arms refuse it.

Usage (runner arguments follow ``--``)::

    python resolution_cache.py --out CACHE_ROOT --gate-units REF_units.csv \
        --gate-json REF.json -- --h5ad FILE --name NAME --perturbation-key K \
        --control C --out RUNNER_OUT
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import platform
import socket
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from pertresolve.paths import reject_repo_results  # noqa: E402

RUNNER = Path(__file__).resolve().parent / "resolution_panel_v2.py"
RAW_CHECK_ROWS = 2000


def load_runner(path: Path):
    """Import the panel runner from its file without executing its ``__main__`` block."""
    spec = importlib.util.spec_from_file_location("resolution_panel_v2", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sha256_array(a: np.ndarray) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()


def raw_count_check(M, keep: np.ndarray, mapped_type) -> dict:
    """Is the matrix handed to the reduction raw counts? Checked, not assumed.

    The manuscript says the RNA configurations are reduced from unnormalised counts. That is
    a statement about every source file, so each one is checked: the share of stored values
    that are whole numbers, whether any are negative, and the per-cell total. Evenly spaced
    rows are read, so the check is deterministic and needs no random draw.
    """
    import scipy.sparse as sp

    rows = np.flatnonzero(keep)
    pick = rows[np.unique(np.linspace(0, len(rows) - 1,
                                      min(RAW_CHECK_ROWS, len(rows))).astype(int))]
    if isinstance(M, mapped_type):
        blocks = [M.block(int(r), int(r) + 1) for r in pick]
        sub = sp.vstack(blocks).tocsr()
    else:
        sub = M[pick]
    if sp.issparse(sub):
        values = np.asarray(sub.data, dtype=np.float64)
        totals = np.asarray(sub.sum(axis=1)).ravel()
    else:
        dense = np.asarray(sub, dtype=np.float64)
        values = dense[dense != 0]
        totals = dense.sum(axis=1)
    if values.size == 0:
        return {"n_rows_checked": int(len(pick)), "n_values": 0}
    return {
        "n_rows_checked": int(len(pick)),
        "n_values": int(values.size),
        "frac_integer": float(np.mean(values == np.round(values))),
        "min_value": float(values.min()),
        "max_value": float(values.max()),
        "any_negative": bool((values < 0).any()),
        "row_total_q05_q50_q95": [float(np.percentile(totals, q)) for q in (5, 50, 95)],
    }


def environment() -> dict:
    """Versions and threading, because a reduction is only reproducible on a known stack."""
    import scipy
    import sklearn

    env = {
        "hostname": socket.gethostname(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "sklearn": sklearn.__version__,
        "thread_env": {k: os.environ.get(k) for k in
                       ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
        "cpu_count": os.cpu_count(),
    }
    try:
        from threadpoolctl import threadpool_info

        env["threadpools"] = [{k: p.get(k) for k in
                               ("internal_api", "version", "num_threads", "threading_layer")}
                              for p in threadpool_info()]
    except ImportError:
        env["threadpools"] = "threadpoolctl not installed"
    return env


def save_obs(obs, path: Path) -> dict:
    """Write the retained cells' ``obs`` to parquet, stringifying only if parquet refuses."""
    try:
        obs.to_parquet(path)
        return {"obs_file": path.name, "obs_columns": list(map(str, obs.columns)),
                "obs_stringified": False}
    except (TypeError, ValueError, ImportError) as exc:
        frame = obs.copy()
        for col in frame.columns:
            if frame[col].dtype == object:
                frame[col] = frame[col].astype(str)
        frame.to_parquet(path)
        return {"obs_file": path.name, "obs_columns": list(map(str, frame.columns)),
                "obs_stringified": True, "obs_parquet_error": repr(exc)}


def read_units(path: Path):
    import pandas as pd

    return pd.read_csv(path, dtype={"perturbation": str}, keep_default_na=False)


def gate(runner_units: Path, runner_json: Path, ref_units: Path | None,
         ref_json: Path | None, ref_fractions: dict | None) -> dict:
    """Compare the re-run with the committed record, unit by unit where a record exists.

    Fractions can agree while units disagree (KOLF flipped 37% of shared units between two
    runs with near-equal fractions), so a fraction match alone is never reported as a pass
    when a units file is available.
    """
    new = json.loads(runner_json.read_text())
    out: dict = {"n_perturbations": new["n_perturbations"],
                 "detectable_fraction": new["detectable_fraction"],
                 "identifiable_fraction": new["identifiable_fraction"]}
    if ref_units is not None:
        a = read_units(runner_units)
        b = read_units(ref_units)
        out["units_text_identical"] = runner_units.read_bytes() == ref_units.read_bytes()
        m = a.merge(b, on="perturbation", suffixes=("_new", "_ref"), how="outer",
                    indicator=True)
        out["n_units_new"] = int(len(a))
        out["n_units_ref"] = int(len(b))
        out["n_units_only_one_side"] = int((m["_merge"] != "both").sum())
        both = m[m["_merge"] == "both"]
        for col in ("detectable", "identifiable"):
            out[f"{col}_disagree"] = int((both[f"{col}_new"].astype(str)
                                          != both[f"{col}_ref"].astype(str)).sum())
        for col in ("separation", "spread"):
            diff = (both[f"{col}_new"].astype(float) - both[f"{col}_ref"].astype(float)).abs()
            out[f"{col}_max_abs_diff"] = float(diff.max()) if len(diff) else float("nan")
    if ref_json is not None:
        ref = json.loads(ref_json.read_text())
        for key in ("detectable_fraction", "identifiable_fraction", "replicate_ceiling",
                    "rho2_nn_median", "n_perturbations"):
            if key in ref and key in new:
                out[f"ref_{key}"] = ref[key]
                out[f"{key}_equal"] = ref[key] == new[key]
    if ref_fractions:
        for key, value in ref_fractions.items():
            out[f"ref_{key}"] = value
            out[f"{key}_equal"] = bool(np.isclose(new[key], value, rtol=0, atol=1e-12))

    calls_ok = (out.get("n_units_only_one_side", 0) == 0
                and out.get("detectable_disagree", 0) == 0
                and out.get("identifiable_disagree", 0) == 0)
    if ref_units is not None:
        if out["units_text_identical"]:
            out["verdict"] = "PASS_BITEXACT"
        elif calls_ok:
            out["verdict"] = "PASS_CALLS"       # every per-unit call agrees; floats differ
        else:
            out["verdict"] = "FAIL"
    else:
        fr_ok = all(out.get(f"{k}_equal", False) for k in (ref_fractions or {}))
        out["verdict"] = "PASS_FRACTIONS_ONLY" if fr_ok and ref_fractions else "FAIL"
    return out


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--" not in argv:
        raise SystemExit("separate this script's options from the runner's with --")
    split = argv.index("--")
    ours, runner_argv = argv[:split], argv[split + 1:]

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True,
                    help="cache root; <out>/<name>/ receives the cache. Refused inside results/.")
    ap.add_argument("--runner", type=Path, default=RUNNER)
    ap.add_argument("--gate-units", type=Path, default=None,
                    help="committed <name>_units.csv the re-run must reproduce")
    ap.add_argument("--gate-json", type=Path, default=None,
                    help="committed <name>.json whose scalars are compared")
    ap.add_argument("--gate-fractions", default=None,
                    help="JSON object of reference fractions, for a configuration with no "
                         "committed units file (the v1 rows)")
    args = ap.parse_args(ours)
    args.out = reject_repo_results(args.out)

    runner = load_runner(args.runner)
    report = sys.modules.get("pertresolve.resolution.report")
    if report is None:
        import pertresolve.resolution.report as report  # noqa: F811

    name = runner_argv[runner_argv.index("--name") + 1]
    runner_out = Path(runner_argv[runner_argv.index("--out") + 1])
    cache = args.out / name
    cache.mkdir(parents=True, exist_ok=True)

    state: dict = {"saved": False, "meta": {}}
    original_reduce = runner._reduce
    original_profiles = report.resolution_profiles

    def reduce_and_record(adata, keep, *a, **k):
        X, path = original_reduce(adata, keep, *a, **k)
        state["meta"]["reduce_path"] = path
        state["meta"]["raw_check"] = raw_count_check(adata.X, keep, runner.MappedCSR)
        obs = getattr(adata, "obs", None)
        if obs is not None:
            state["meta"].update(save_obs(obs.iloc[np.flatnonzero(keep)], cache / "obs.parquet"))
        else:
            state["meta"]["obs_file"] = None
        return X, path

    def profiles_and_save(X, labels, **kwargs):
        pset = original_profiles(X, labels, **kwargs)
        if state["saved"]:
            return pset
        X_arr = np.asarray(X)
        lab = np.asarray(labels).astype(str)
        np.save(cache / "X.npy", X_arr)
        np.save(cache / "labels.npy", lab)
        win = pset.window
        np.savez(
            cache / "profiles.npz",
            perturbations=np.asarray(pset.perturbations, dtype=str),
            builds=np.stack(pset.builds), truths=np.stack(pset.truths),
            signals=np.stack(pset.signals),
            win_perturbations=np.asarray(win.perturbations if win else [], dtype=str),
            win_d_self=win.d_self if win else np.empty(0),
            win_d_null=win.d_null if win else np.empty(0),
            win_signal=win.signal if win else np.empty(0),
            win_width=win.width if win else np.empty(0),
            win_rankable=win.rankable if win else np.empty(0, dtype=bool),
        )
        state["meta"].update({
            "name": name,
            "control": kwargs["control"],
            "profile_kwargs": {k: v for k, v in kwargs.items()
                               if k not in ("control", "perturbations")},
            "perturbations_arg": (None if kwargs.get("perturbations") is None
                                  else list(kwargs["perturbations"])),
            "X_shape": list(X_arr.shape), "X_dtype": str(X_arr.dtype),
            "X_sha256": sha256_array(X_arr), "labels_sha256": sha256_array(lab),
            "n_control_cells": int((lab == kwargs["control"]).sum()),
            "stats": {k: float(v) for k, v in pset.stats.items()},
            "excluded": dict(pset.excluded),
            "control_cells_per_reference": pset.control_cells_per_reference,
            "depth": pset.depth, "n_seeds": pset.n_seeds, "seed": pset.seed,
        })
        state["saved"] = True
        return pset

    runner._reduce = reduce_and_record
    report.resolution_profiles = profiles_and_save
    t0 = time.time()
    try:
        rc = runner.main(runner_argv)
    finally:
        runner._reduce = original_reduce
        report.resolution_profiles = original_profiles
    if not state["saved"]:
        raise SystemExit(f"{name}: the runner never formed profiles, so nothing was cached")

    ref_fractions = json.loads(args.gate_fractions) if args.gate_fractions else None
    verdict = gate(runner_out / f"{name}_units.csv", runner_out / f"{name}.json",
                   args.gate_units, args.gate_json, ref_fractions)
    state["meta"].update({
        "prereg": "docs/PREREG_RESOLUTION_CALIBRATION_v1.md",
        "runner": str(args.runner), "runner_argv": runner_argv,
        "runner_rc": rc, "seconds_total": round(time.time() - t0, 1),
        "gate_units": str(args.gate_units) if args.gate_units else None,
        "gate_json": str(args.gate_json) if args.gate_json else None,
        "gate": verdict, "environment": environment(),
    })
    (cache / "meta.json").write_text(json.dumps(state["meta"], indent=2, default=str))
    print(json.dumps({"name": name, "gate": verdict}, indent=2, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
