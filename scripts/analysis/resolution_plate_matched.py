"""Plate-matched detection, docs/PREREG_RESOLUTION_PLATE_MATCHED_v1.md.

The released detection rule with one change: each unit's control sample is matched cell for cell
to the plate of its first half, instead of being drawn from the control pooled across plates. The
halves, and so ``d_self`` and the width, are the released ones. Reads the calibration caches and
the plate labels the calibration's ``groups`` arm recorded.

Usage:

    python resolution_plate_matched.py --cache-root CACHE --groups-dir CALIB_OUT/groups \
        --out OUT --arm {matched,calibrate,summary} [--config NAME ...]
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from pertresolve.paths import reject_repo_results  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "resolution_calibration_core", Path(__file__).resolve().parent / "resolution_calibration_core.py")
core = importlib.util.module_from_spec(_spec)
sys.modules["resolution_calibration_core"] = core
_spec.loader.exec_module(core)

PREREG = "docs/PREREG_RESOLUTION_PLATE_MATCHED_v1.md"
PRIMARY = ["tahoe100m_CVCL_0459", "tahoe100m_CVCL_0480", "tahoe100m_CVCL_0546",
           "gse306429_A549", "gse306429_A375", "gse306429_CD34"]
SECONDARY = ["sciplex3_A549_24h", "sciplex3_K562_24h", "sciplex3_MCF7_24h", "perturbmulti_rna"]
ARM_MATCHED, ARM_CAL = 8, 9
STREAMS = (1, 2)
CAL_SIZE, CAL_POOL_MIN, CAL_CAP = 200, 100, 20
N_BOOT = 2000
MATERIAL = 0.05


def plate_labels(cache: core.Cache, groups_dir: Path, cache_dir: Path) -> tuple[np.ndarray, dict]:
    g = json.loads((groups_dir / f"{cache.name}.json").read_text())
    if not g.get("covered"):
        raise SystemExit(f"{cache.name}: no plate grouping was recorded")
    col = g["choice"]["column"]
    if g["source"] == "obs":
        import pandas as pd
        values = pd.read_parquet(cache_dir / "obs.parquet", columns=[col])[col].astype(str).to_numpy()
    else:
        values = np.load(groups_dir / f"{cache.name}_plate.npy").astype(str)
    if len(values) != len(cache.labels):
        raise SystemExit(f"{cache.name}: {len(values)} plate labels for {len(cache.labels)} cells")
    return values, {"column": col, "source": g["source"]}


def _write(out: Path, arm: str, name: str, payload: dict, table=None) -> None:
    d = out / arm
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{name}.json").write_text(json.dumps({"prereg": PREREG, "arm": arm, "config": name,
                                                **payload}, indent=2, default=float))
    if table is not None:
        import pandas as pd
        pd.DataFrame(table).to_csv(d / f"{name}.csv", index=False)


def arm_matched(cache: core.Cache, plate: np.ndarray, info: dict, out: Path) -> None:
    if list(cache.win_perturbations) != list(cache.perturbations):
        raise SystemExit(f"{cache.name}: window and profile units differ")
    index = core.label_index(cache.labels)
    units = cache.win_perturbations
    n_win = min(cache.n_seeds, 8)
    _, halves = core.released_window_draws(cache.labels, cache.control, units, cache.depth,
                                           n_win, cache.seed, index)
    pools = core.control_pools(plate, cache.control_idx)
    key = core.name_key(cache.name)
    prof = np.load(Path(cache.meta["cache_dir"]) / "profiles.npz", allow_pickle=False)
    win_dself, win_width = prof["win_d_self"], prof["win_width"]
    calls, oks = {}, {}
    for stream in STREAMS:
        ctrl = [[core.matched_control(halves[u][s][0], plate, pools,
                                      core.spawn(key, ARM_MATCHED, stream, u, s))
                 for s in range(n_win)] for u in range(len(units))]
        ok = np.array([all(c is not None for c in ctrl[u]) for u in range(len(units))])
        keep = np.flatnonzero(ok)
        res = core.detection_unitwise(cache.X, [halves[u] for u in keep], [ctrl[u] for u in keep])
        # Prereg section 3: M replays the released halves, so d_self and the width must equal
        # the released window's values bit for bit.
        if not (np.array_equal(res["d_self"], win_dself[keep])
                and np.array_equal(res["width"], win_width[keep])):
            raise SystemExit(f"{cache.name}: matched d_self or width differs from the released "
                             "window")
        rank = np.zeros(len(units), dtype=bool)
        rank[keep] = res["rankable"]
        calls[stream], oks[stream] = rank, ok
    ev = oks[1] & oks[2]
    per_stream = {s: {"n_not_evaluable": int((~oks[s]).sum()),
                      "fraction_on_evaluable": float(calls[s][ev].mean()) if ev.any()
                      else float("nan")} for s in STREAMS}
    d_self_ref = True
    rel = cache.win_rankable.astype(bool)
    m = (calls[1].astype(float) + calls[2].astype(float)) / 2.0
    f_all = float(rel.mean())
    f_ev = float(rel[ev].mean())
    f_m = float(m[ev].mean())
    D = f_ev - f_m
    rng = core.spawn(key, ARM_MATCHED, 99)
    idx = np.flatnonzero(ev)
    boot = np.empty(N_BOOT)
    for b in range(N_BOOT):
        pick = rng.choice(idx, size=len(idx), replace=True)
        boot[b] = rel[pick].mean() - m[pick].mean()
    lo, hi = float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))
    outcome = ("plate inflates detection" if lo > MATERIAL else
               "plate does not materially change detection" if hi < MATERIAL else "inconclusive")
    table = [dict(perturbation=p.replace("\x1f", " | "), evaluable=bool(ev[i]),
                  released=bool(rel[i]), matched_stream1=bool(calls[1][i]),
                  matched_stream2=bool(calls[2][i]),
                  n_plates=int(len(set(plate[index[p]].tolist()))))
             for i, p in enumerate(units)]
    _write(out, "matched", cache.name, {
        "plate_column": info, "n_units": len(units), "n_not_evaluable": int((~ev).sum()),
        "released_fraction_all": f_all, "released_fraction_evaluable": f_ev,
        "matched_fraction": f_m, "matched_wilson95": core.wilson(f_m, int(ev.sum())),
        "per_stream": per_stream,
        "kappa_streams": core.cohen_kappa(calls[1][ev], calls[2][ev]),
        "drop": D, "drop_ci95": [lo, hi], "outcome": outcome,
        "lost_stream1": int((rel & ~calls[1] & ev).sum()),
        "gained_stream1": int((~rel & calls[1] & ev).sum()),
        "d_self_bit_identical_to_released": d_self_ref,
        "primary": cache.name in PRIMARY}, table=table)


def arm_calibrate(cache: core.Cache, plate: np.ndarray, info: dict, out: Path) -> None:
    key = core.name_key(cache.name)
    n_win = min(cache.n_seeds, 8)
    ctrl_idx = cache.control_idx
    rows = []
    for p_i, p in enumerate(sorted(set(plate[ctrl_idx].tolist()))):
        cells = np.sort(ctrl_idx[plate[ctrl_idx] == p])
        n_blocks = min(CAL_CAP, max(0, (len(cells) - CAL_POOL_MIN) // CAL_SIZE))
        if n_blocks == 0:
            rows.append({"plate": p, "n_control": int(len(cells)), "n_pseudo": 0, "detected": 0})
            continue
        rng = core.spawn(key, ARM_CAL, p_i)
        perm = rng.permutation(cells)
        blocks = [perm[i * CAL_SIZE:(i + 1) * CAL_SIZE] for i in range(n_blocks)]
        pool = {p: np.sort(perm[n_blocks * CAL_SIZE:])}
        halves = core.independent_halves(blocks, cache.depth, n_win, rng)
        ctrl = [[core.matched_control(halves[b][s][0], plate, pool,
                                      core.spawn(key, ARM_CAL, p_i, b, s))
                 for s in range(n_win)] for b in range(len(blocks))]
        if any(c is None for unit in ctrl for c in unit):
            raise SystemExit(f"{cache.name}: calibration pool on {p} too small, which the "
                             "block rule should have prevented")
        res = core.detection_unitwise(cache.X, halves, ctrl)
        rows.append({"plate": p, "n_control": int(len(cells)), "n_pseudo": len(blocks),
                     "detected": int(res["rankable"].sum())})
    n = sum(r["n_pseudo"] for r in rows)
    k = sum(r["detected"] for r in rows)
    _write(out, "calibration", cache.name, {
        "plate_column": info, "n_pseudo_units": n, "n_detected": k,
        "fpr": k / n if n else None, "wilson95": core.wilson(k / n, n) if n else None,
        "plates": rows})


def arm_summary(out: Path) -> None:
    cal = {p.stem: json.loads(p.read_text()) for p in sorted((out / "calibration").glob("*.json"))}
    mat = {p.stem: json.loads(p.read_text()) for p in sorted((out / "matched").glob("*.json"))}
    have = [n for n, c in cal.items() if c["n_pseudo_units"]]
    sums = np.array([cal[n]["n_detected"] for n in have], dtype=float)
    cnts = np.array([cal[n]["n_pseudo_units"] for n in have], dtype=float)
    rate, lo, hi = core.cluster_bootstrap_sums(sums, cnts, N_BOOT, core.spawn(ARM_CAL, 77))
    w_lo, w_hi = core.wilson(rate, int(cnts.sum()))
    lo2, hi2 = min(lo, w_lo), max(hi, w_hi)
    verdict = "pass" if hi2 <= 0.02 else "fail" if lo2 > 0.05 else "inconclusive"
    res = {"prereg": PREREG,
           "CAL_M": {"configs": have, "n_pseudo_units": int(cnts.sum()),
                     "n_detected": int(sums.sum()), "fpr": rate,
                     "ci95_cluster_bootstrap": [lo, hi], "ci95_wilson": [w_lo, w_hi],
                     "ci95": [lo2, hi2], "verdict": verdict},
           "per_config_calibration": {n: {k: c[k] for k in ("n_pseudo_units", "n_detected", "fpr",
                                                            "wilson95")} for n, c in cal.items()},
           "matched": {n: {k: m[k] for k in ("primary", "n_units", "n_not_evaluable",
                                             "released_fraction_all", "released_fraction_evaluable",
                                             "matched_fraction", "matched_wilson95", "drop",
                                             "drop_ci95", "outcome", "lost_stream1",
                                             "gained_stream1", "kappa_streams")}
                       for n, m in mat.items()}}
    (out / "summary.json").write_text(json.dumps(res, indent=2, default=float))
    print(json.dumps({"CAL_M": res["CAL_M"]["verdict"],
                      "outcomes": {n: m["outcome"] for n, m in mat.items()}}, indent=2))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache-root", type=Path, required=True)
    ap.add_argument("--groups-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True,
                    help="output root; refused inside the repository's results/ tree")
    ap.add_argument("--arm", required=True, choices=("matched", "calibrate", "summary"))
    ap.add_argument("--config", action="append", default=None)
    a = ap.parse_args(argv)
    a.out = reject_repo_results(a.out)
    a.out.mkdir(parents=True, exist_ok=True)
    if a.arm == "summary":
        arm_summary(a.out)
        return 0
    for name in a.config or (PRIMARY + SECONDARY):
        t0 = time.time()
        cache = core.load_cache(a.cache_root / name)
        cache.meta["cache_dir"] = str(a.cache_root / name)
        if cache.meta.get("gate", {}).get("verdict", "FAIL") == "FAIL":
            raise SystemExit(f"{name}: gate FAIL")
        plate, info = plate_labels(cache, a.groups_dir, a.cache_root / name)
        (arm_matched if a.arm == "matched" else arm_calibrate)(cache, plate, info, a.out)
        print(f"{a.arm} {name} done in {time.time() - t0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
