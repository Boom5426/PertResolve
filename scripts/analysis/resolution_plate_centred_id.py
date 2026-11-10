"""Identification under plate structure, docs/PREREG_RESOLUTION_PLATE_CENTRED_ID_v1.md.

The released identification rule on plate-centred profiles. Every perturbation cell has the mean
of its plate's control cells subtracted (rule C), and the expected squared distance that the
error of those plate means adds between two profiles is subtracted from every pairwise distance
(correction C*, primary). The profile groups, seeds and K = 40 candidate draws are the released
ones, replayed exactly, so centring is the only change and no new random draw enters.

Arms:

* ``run``: per configuration, the full released unit set at the released depth, and for the
  depth-sweep configurations the fixed cohort at every swept depth. Gate G1 (exact replay of the
  released identification) runs first; G2 (detection under C against plate-matched detection)
  runs for the six primary configurations.
* ``summary``: outcomes, the depth-rise test and the flags of the pre-registration.

Usage:

    python resolution_plate_centred_id.py --cache-root CACHE --groups-dir CALIB_OUT/groups \
        --reference-root REF --out OUT --arm {run,summary} [--config NAME ...]

``REF`` mirrors the repository's ``results/`` tree for the files the gate reads (the canonical
K = 40 table and panel table, the v3, matched40 and depth-sweep JSON files, and the plate-matched
summary), at the same relative paths.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from pertresolve.paths import reject_repo_results  # noqa: E402

_here = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("resolution_plate_matched",
                                               _here / "resolution_plate_matched.py")
pm = importlib.util.module_from_spec(_spec)
sys.modules["resolution_plate_matched"] = pm
_spec.loader.exec_module(pm)
core = pm.core

PREREG = "docs/PREREG_RESOLUTION_PLATE_CENTRED_ID_v1.md"
PRIMARY = pm.PRIMARY
SECONDARY = pm.SECONDARY
DEPTH_SWEEP = {"gse306429_A375": (25, 50, 100, 200), "gse306429_CD34": (25, 50, 100, 200),
               "sciplex3_MCF7_24h": (25, 50, 100)}
DEPTH_PRIMARY = ("gse306429_A375", "gse306429_CD34")
K, DRAWS = 40, 10
ARM_ID, RISE_KEY = 10, 250
N_BOOT = 2000
MATERIAL = 0.05
FLAG_R = 0.25
TOL = 1e-12
PLATE_SUMMARY = "resolution_calibration_v1/plate_matched/summary.json"
PLATE_SUMMARY_SHA256 = "bf880ec8bc0dc99d82576e173f36c9204fed203d85416d3f2db9401d98817299"


# --------------------------------------------------------------------------------------------
# Plate means and the correction
# --------------------------------------------------------------------------------------------
def plate_means(X: np.ndarray, plate_code: np.ndarray, control_idx: np.ndarray, n_plates: int):
    """``mu`` (P, K): mean of each plate's control cells. ``v`` (P,): trace of their sample
    covariance (ddof 1) divided by their number, the expected squared error of ``mu_P``."""
    mu = np.full((n_plates, X.shape[1]), np.nan)
    v = np.full(n_plates, np.nan)
    n = np.zeros(n_plates, dtype=np.int64)
    for p in range(n_plates):
        cells = control_idx[plate_code[control_idx] == p]
        n[p] = len(cells)
        if len(cells) >= 2:
            Xp = X[cells]
            mu[p] = Xp.mean(axis=0)
            v[p] = Xp.var(axis=0, ddof=1).sum() / len(cells)
    return mu, v, n


def group_weights(cells: np.ndarray, plate_code: np.ndarray, n_plates: int) -> np.ndarray:
    """Fraction of each group's cells on each plate. ``cells`` (..., depth) -> (..., P)."""
    codes = plate_code[cells]
    lead = codes.shape[:-1]
    flat = codes.reshape(-1, codes.shape[-1])
    rows = np.repeat(np.arange(flat.shape[0]), flat.shape[1])
    W = np.bincount(rows * n_plates + flat.ravel(),
                    minlength=flat.shape[0] * n_plates).reshape(flat.shape[0], n_plates)
    return (W / codes.shape[-1]).reshape(*lead, n_plates)


def pair_beta(W: np.ndarray, v: np.ndarray) -> np.ndarray:
    """``beta_ij = sum_P (W_iP - W_jP)^2 v_P`` for one signal group, (n, P) -> (n, n)."""
    q = (W ** 2) @ v
    cross = (W * v) @ W.T
    beta = q[:, None] + q[None, :] - 2.0 * cross
    np.fill_diagonal(beta, 0.0)
    return beta


def nn_released_rule(signal: np.ndarray, eta2: float, mask: np.ndarray | None,
                     beta: tuple[np.ndarray, np.ndarray] | None = None) -> np.ndarray:
    """``core.nn_separations``'s released separation, with ``beta`` subtracted from every pairwise
    squared distance (both signal groups) before the competitor is chosen, when given."""
    a, b = signal[:, 0, :], signal[:, 1, :]
    da, db = core._sq_dists(a, mask), core._sq_dists(b, mask)
    if beta is not None:
        da = da - beta[0]
        db = db - beta[1]
    ja, jb = da.argmin(axis=1), db.argmin(axis=1)
    rows = np.arange(signal.shape[0])
    return 0.5 * (db[rows, ja] + da[rows, jb]) - 2.0 * eta2


def eta2_of(signals: np.ndarray) -> float:
    """The released pooled noise from ``(S, n, 2, K)`` signal groups (``core.stream_calls``)."""
    from pertresolve.resolution.scaling import gram_of, signal_noise, stats_from_gram
    S, n = signals.shape[:2]
    ssw_acc, d2_acc = np.zeros(n), np.zeros((n, n))
    for s in range(S):
        ssw, d2 = stats_from_gram(gram_of(signals[s]), n, 2)
        ssw_acc += ssw
        d2_acc += d2
    return float(signal_noise(ssw_acc / S, d2_acc / S, 2)["eta2"])


# --------------------------------------------------------------------------------------------
# One scoring job: a unit set at one depth
# --------------------------------------------------------------------------------------------
def build_signals(cache, units, depth, index, plate_code, mu, v, n_plates):
    """Released, centred and correction terms for one unit set and depth."""
    groups = core.released_profile_groups(cache.labels, cache.control, units, depth,
                                          cache.n_seeds, cache.seed, index=index)
    refs = core.released_reference_draws(cache.labels, cache.control, depth, cache.n_seeds,
                                         cache.seed, index)
    rel, cen, betas = [], [], []
    for s in range(cache.n_seeds):
        prof = cache.X[groups[s]].mean(axis=2) - cache.X[refs[s]].mean(axis=0)
        sig = prof[:, 2:]
        W = group_weights(groups[s][:, 2:, :], plate_code, n_plates)        # (n, 2, P)
        rel.append(sig)
        cen.append(sig - W @ mu)
        betas.append((pair_beta(W[:, 0], v), pair_beta(W[:, 1], v)))
    return np.stack(rel), np.stack(cen), betas


def identify(signals, eta2, mask, betas=None) -> np.ndarray:
    by_seed = np.stack([nn_released_rule(signals[s], eta2, mask,
                                         None if betas is None else betas[s])
                        for s in range(len(signals))])
    return core.identification_rule(by_seed)[0]


def score_job(cache, units, depth, index, plate_code, mu, v, n_plates) -> dict:
    rel, cen, betas = build_signals(cache, units, depth, index, plate_code, mu, v, n_plates)
    eta_rel, eta_cen = eta2_of(rel), eta2_of(cen)
    n = len(units)
    out = {"n_units": n, "depth": depth, "eta2_released": eta_rel, "eta2_centred": eta_cen,
           "reliability_r": float(np.nanmax(v) / eta_rel), "signals_released": rel}
    native = {"released": identify(rel, eta_rel, None),
              "C": identify(cen, eta_cen, None),
              "Cstar": identify(cen, eta_cen, None, betas)}
    per_unit = {k: np.zeros(n) for k in ("released", "C", "Cstar")}
    per_draw = {k: [] for k in ("released", "C", "Cstar")}
    for mask in core.matched_k_masks(n, K, DRAWS):
        calls = {"released": identify(rel, eta_rel, mask),
                 "C": identify(cen, eta_cen, mask),
                 "Cstar": identify(cen, eta_cen, mask, betas)}
        for k, c in calls.items():
            per_unit[k] += c / DRAWS
            per_draw[k].append(float(c.mean()))
    out.update(native=native, per_unit=per_unit, per_draw=per_draw)
    return out


def detection_centred(cache, index, plate_code, mu) -> dict:
    """G2: released window draws and detection arithmetic, on centred cells."""
    if list(cache.win_perturbations) != list(cache.perturbations):
        raise SystemExit(f"{cache.name}: window and profile units differ")
    n_win = min(cache.n_seeds, 8)
    ctrl, halves = core.released_window_draws(cache.labels, cache.control,
                                              cache.win_perturbations, cache.depth, n_win,
                                              cache.seed, index)
    used = np.unique(np.concatenate(ctrl + [c for unit in halves for pair in unit for c in pair]))
    remap = lambda a: np.searchsorted(used, a)                                  # noqa: E731
    halves_r = [[(remap(f), remap(g)) for f, g in unit] for unit in halves]
    ctrl_r = [remap(c) for c in ctrl]
    plain = core.detection_from_halves(cache.X[used], halves_r, ctrl_r)
    if not np.array_equal(plain["rankable"], cache.win_rankable):
        raise SystemExit(f"{cache.name}: detection replay differs from the released window")
    centred = core.detection_from_halves(cache.X[used] - mu[plate_code[used]], halves_r, ctrl_r)
    return {"f_released": float(plain["rankable"].mean()),
            "f_C": float(centred["rankable"].mean()), "calls_C": centred["rankable"]}


# --------------------------------------------------------------------------------------------
# Gate G1 references
# --------------------------------------------------------------------------------------------
def _draws_at_k(path: Path) -> tuple[dict, list[float]]:
    d = json.loads(path.read_text())
    rows = sorted((r for r in d["matched_arm"]["per_draw"] if r["k"] == K), key=lambda r: r["draw"])
    if [r["draw"] for r in rows] != list(range(DRAWS)):
        raise SystemExit(f"{path}: draws at K = {K} are not 0 to {DRAWS - 1}")
    return d, [float(r["identifiable_fraction"]) for r in rows]


def reference_full(ref_root: Path, name: str) -> dict:
    import pandas as pd
    t = pd.read_csv(ref_root / "canonical" / "resolution_identification_k40.csv")
    row = t.loc[t["dataset"] == name]
    if len(row) != 1 or row.iloc[0]["k40_status"] != "computed":
        raise SystemExit(f"{name}: no computed K = {K} row in the canonical table")
    src = str(row.iloc[0]["source_file"])
    d, draws = _draws_at_k(ref_root / Path(src).relative_to("results"))
    # The canonical CSV stores 10 significant digits; the gate compares against the source run's
    # full-precision value and only checks that the CSV agrees with it to its own precision.
    native = float(d["identifiable_fraction"])
    if abs(native - float(row.iloc[0]["identifiable_native"])) > 1e-9:
        raise SystemExit(f"{name}: canonical native identification disagrees with {src}")
    return {"n": int(row.iloc[0]["n"]), "native": native, "draws": draws, "source": src}


def reference_depth(ref_root: Path, name: str, depth: int) -> dict:
    d, draws = _draws_at_k(ref_root / "resolution_panel_v2" / "depthsweep"
                           / f"depth{depth}_{name}.json")
    if int(d["depth"]) != depth:
        raise SystemExit(f"{name} depth {depth}: reference run has another depth")
    return {"n": int(d["n_perturbations"]), "native": float(d["identifiable_fraction"]),
            "draws": draws, "cohort_min_cells": int(d["selection"]["cohort_min_cells"]),
            "source": f"results/resolution_panel_v2/depthsweep/depth{depth}_{name}.json"}


def gate_g1(job: dict, ref: dict, label: str) -> dict:
    nat = float(job["native"]["released"].mean())
    ok_n = job["n_units"] == ref["n"]
    ok_native = abs(nat - ref["native"]) <= TOL
    ok_draws = (len(job["per_draw"]["released"]) == len(ref["draws"]) and
                max(abs(a - b) for a, b in zip(job["per_draw"]["released"], ref["draws"])) <= TOL)
    res = {"n_ok": ok_n, "native_ok": ok_native, "draws_ok": ok_draws,
           "native_replayed": nat, "native_reference": ref["native"],
           "draws_replayed": job["per_draw"]["released"], "draws_reference": ref["draws"],
           "reference": ref["source"]}
    res["verdict"] = "PASS" if (ok_n and ok_native and ok_draws) else "FAIL"
    if res["verdict"] == "FAIL":
        print(f"G1 FAIL {label}: {res}", flush=True)
    return res


# --------------------------------------------------------------------------------------------
# Arms
# --------------------------------------------------------------------------------------------
def _job_payload(job: dict, units: list[str]) -> tuple[dict, list[dict]]:
    payload = {k: job[k] for k in ("n_units", "depth", "eta2_released", "eta2_centred",
                                   "reliability_r")}
    payload["reliability_flag"] = bool(job["reliability_r"] > FLAG_R)
    payload["native"] = {k: float(c.mean()) for k, c in job["native"].items()}
    payload["k40"] = {k: float(np.mean(d)) for k, d in job["per_draw"].items()}
    payload["k40_per_draw"] = job["per_draw"]
    table = [dict(perturbation=u.replace("\x1f", " | "),
                  native_released=bool(job["native"]["released"][i]),
                  native_C=bool(job["native"]["C"][i]),
                  native_Cstar=bool(job["native"]["Cstar"][i]),
                  k40_released=float(job["per_unit"]["released"][i]),
                  k40_C=float(job["per_unit"]["C"][i]),
                  k40_Cstar=float(job["per_unit"]["Cstar"][i])) for i, u in enumerate(units)]
    return payload, table


def arm_run(cache, plate, info, ref_root: Path, out: Path, f_m: dict) -> None:
    index = core.label_index(cache.labels)
    plates = np.array(sorted(set(plate.tolist())))
    plate_code = np.searchsorted(plates, plate)
    ctrl_idx = cache.control_idx
    mu, v, n_ctrl = plate_means(cache.X, plate_code, ctrl_idx, len(plates))
    unit_cells = np.flatnonzero(np.isin(cache.labels, cache.perturbations))
    if np.isnan(mu[np.unique(plate_code[unit_cells])]).any():
        raise SystemExit(f"{cache.name}: a perturbation cell lies on a plate without control cells")
    plates_info = {"column": info, "plates": plates.tolist(), "n_control": n_ctrl.tolist(),
                   "v": v.tolist()}

    # Full released unit set at the released depth.
    t0 = time.time()
    job = score_job(cache, cache.perturbations, cache.depth, index, plate_code, mu, v, len(plates))
    if not np.array_equal(job["signals_released"], cache.signals):
        raise SystemExit(f"{cache.name}: replayed signal profiles differ from the cache")
    g1 = gate_g1(job, reference_full(ref_root, cache.name), cache.name)
    payload, table = _job_payload(job, cache.perturbations)
    payload.update(gate_G1=g1, plates=plates_info, primary=cache.name in PRIMARY,
                   eta2_cache=cache.eta2_pool, seconds=time.time() - t0)
    if cache.name in PRIMARY:
        det = detection_centred(cache, index, plate_code, mu)
        fm = f_m[cache.name]
        payload["gate_G2"] = {"f_released": det["f_released"], "f_C": det["f_C"], "f_M": fm,
                              "abs_diff": abs(det["f_C"] - fm),
                              "verdict": "PASS" if abs(det["f_C"] - fm) <= MATERIAL else "FAIL"}
        for i, row in enumerate(table):
            row["detection_C"] = bool(det["calls_C"][i])
    pm._write(out, "full", cache.name, {"prereg": PREREG, **payload}, table=table)
    print(f"full {cache.name}: G1 {g1['verdict']} K40 {payload['k40']} "
          f"G2 {payload.get('gate_G2', {}).get('verdict')} ({time.time() - t0:.0f}s)", flush=True)

    # Depth sweep on the fixed cohort.
    for depth in DEPTH_SWEEP.get(cache.name, ()):
        t0 = time.time()
        ref = reference_depth(ref_root, cache.name, depth)
        # The released sweep's own cohort rule (800 cells for sweeps to 200 per group, 400 for
        # the sci-Plex MCF7 sweep to 100), read from the run it is paired with.
        names, counts = np.unique(cache.labels, return_counts=True)
        cohort = sorted(str(n) for n, c in zip(names, counts)
                        if str(n) != cache.control and c >= ref["cohort_min_cells"])
        job = score_job(cache, cohort, depth, index, plate_code, mu, v, len(plates))
        g1 = gate_g1(job, ref, f"{cache.name} d{depth}")
        payload, table = _job_payload(job, cohort)
        payload.update(gate_G1=g1, cohort_min_cells=ref["cohort_min_cells"],
                       seconds=time.time() - t0)
        pm._write(out, "depth", f"{cache.name}_d{depth}", {"prereg": PREREG, **payload},
                  table=table)
        print(f"depth {cache.name} d{depth}: G1 {g1['verdict']} K40 {payload['k40']} "
              f"({time.time() - t0:.0f}s)", flush=True)


def _boot_diff(x: np.ndarray, y: np.ndarray, rng: np.random.Generator) -> tuple[float, float, float]:
    """Mean of ``x - y`` over units, with a unit bootstrap 95% interval."""
    n = len(x)
    boot = np.empty(N_BOOT)
    for b in range(N_BOOT):
        pick = rng.integers(0, n, size=n)
        boot[b] = x[pick].mean() - y[pick].mean()
    return float(x.mean() - y.mean()), float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))


def _outcome(lo: float, hi: float) -> str:
    if lo > MATERIAL:
        return "plate inflates identification"
    if hi < -MATERIAL:
        return "plate deflates identification"
    if lo > -MATERIAL and hi < MATERIAL:
        return "not material"
    return "inconclusive"


def arm_summary(out: Path) -> None:
    import pandas as pd
    res = {"prereg": PREREG, "full": {}, "depth": {}, "rise": {}}
    for p in sorted((out / "full").glob("*.json")):
        j = json.loads(p.read_text())
        u = pd.read_csv(p.with_suffix(".csv"))
        name = p.stem
        d, lo, hi = _boot_diff(u["k40_released"].to_numpy(), u["k40_Cstar"].to_numpy(),
                               core.spawn(core.name_key(name), ARM_ID, int(j["depth"])))
        g2 = j.get("gate_G2")
        decision = (j["primary"] and j["gate_G1"]["verdict"] == "PASS"
                    and (g2 is None or g2["verdict"] == "PASS") and not j["reliability_flag"])
        res["full"][name] = {"primary": j["primary"], "n": j["n_units"],
                             "G1": j["gate_G1"]["verdict"], "G2": g2,
                             "reliability_r": j["reliability_r"],
                             "reliability_flag": j["reliability_flag"],
                             "k40": j["k40"], "native": j["native"],
                             "D": d, "D_ci95": [lo, hi],
                             "outcome": (_outcome(lo, hi) if j["gate_G1"]["verdict"] == "PASS"
                                         else "G1 failed, no outcome"),
                             "carries_decision": bool(decision)}
    def g2_of(name: str) -> str | None:
        """Prereg section 4: a configuration failing G2 carries no identification decision,
        at any depth."""
        g2 = res["full"].get(name, {}).get("G2")
        return None if g2 is None else g2["verdict"]

    for p in sorted((out / "depth").glob("*.json")):
        j = json.loads(p.read_text())
        u = pd.read_csv(p.with_suffix(".csv"))
        name, depth = p.stem.rsplit("_d", 1)
        d, lo, hi = _boot_diff(u["k40_released"].to_numpy(), u["k40_Cstar"].to_numpy(),
                               core.spawn(core.name_key(name), ARM_ID, int(depth)))
        res["depth"][p.stem] = {"config": name, "depth": int(depth), "n": j["n_units"],
                                "G1": j["gate_G1"]["verdict"],
                                "reliability_r": j["reliability_r"],
                                "reliability_flag": j["reliability_flag"],
                                "k40": j["k40"], "native": j["native"],
                                "D": d, "D_ci95": [lo, hi],
                                "outcome": (_outcome(lo, hi) if j["gate_G1"]["verdict"] == "PASS"
                                            else "G1 failed, no outcome"),
                                "primary": name in DEPTH_PRIMARY,
                                "G2_of_configuration": g2_of(name),
                                "carries_decision": bool(name in DEPTH_PRIMARY
                                                         and j["gate_G1"]["verdict"] == "PASS"
                                                         and g2_of(name) == "PASS"
                                                         and not j["reliability_flag"])}
    for name in DEPTH_SWEEP:
        a, b = out / "depth" / f"{name}_d50.csv", out / "depth" / f"{name}_d200.csv"
        if not (a.exists() and b.exists()):
            continue
        u50, u200 = pd.read_csv(a), pd.read_csv(b)
        if list(u50["perturbation"]) != list(u200["perturbation"]):
            raise SystemExit(f"{name}: depth cohorts differ")
        entry = {}
        for arm in ("released", "C", "Cstar"):
            r, lo, hi = _boot_diff(u200[f"k40_{arm}"].to_numpy(), u50[f"k40_{arm}"].to_numpy(),
                                   core.spawn(core.name_key(name), ARM_ID, RISE_KEY))
            entry[arm] = {"rise": r, "ci95": [lo, hi]}
        entry["survives_plate_centring"] = bool(entry["Cstar"]["ci95"][0] > MATERIAL)
        valid = [res["depth"][f"{name}_d{d}"] for d in (50, 200)]
        entry["G2_of_configuration"] = g2_of(name)
        entry["carries_decision"] = bool(name in DEPTH_PRIMARY
                                         and all(e["G1"] == "PASS" for e in valid)
                                         and g2_of(name) == "PASS"
                                         and not any(e["reliability_flag"] for e in valid))
        res["rise"][name] = entry
    (out / "summary.json").write_text(json.dumps(res, indent=2, default=float))
    print(json.dumps({"full": {n: (e["outcome"], round(e["D"], 4)) for n, e in res["full"].items()},
                      "depth": {n: (e["outcome"], round(e["D"], 4)) for n, e in res["depth"].items()},
                      "rise": {n: e["survives_plate_centring"] for n, e in res["rise"].items()}},
                     indent=2))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache-root", type=Path)
    ap.add_argument("--groups-dir", type=Path)
    ap.add_argument("--reference-root", type=Path,
                    help="mirror of the repository's results/ tree for the gate files")
    ap.add_argument("--out", type=Path, required=True,
                    help="output root; refused inside the repository's results/ tree")
    ap.add_argument("--arm", required=True, choices=("run", "summary"))
    ap.add_argument("--config", action="append", default=None)
    a = ap.parse_args(argv)
    a.out = reject_repo_results(a.out)
    a.out.mkdir(parents=True, exist_ok=True)
    if a.arm == "summary":
        arm_summary(a.out)
        return 0
    raw = (a.reference_root / PLATE_SUMMARY).read_bytes()
    if hashlib.sha256(raw).hexdigest() != PLATE_SUMMARY_SHA256:
        raise SystemExit(f"{PLATE_SUMMARY} is not the plate-matched result of record")
    f_m = {n: float(m["matched_fraction"]) for n, m in json.loads(raw)["matched"].items()}
    for name in a.config or (PRIMARY + SECONDARY):
        t0 = time.time()
        cache = core.load_cache(a.cache_root / name)
        cache.meta["cache_dir"] = str(a.cache_root / name)
        if cache.meta.get("gate", {}).get("verdict", "FAIL") == "FAIL":
            raise SystemExit(f"{name}: cache gate FAIL")
        plate, info = pm.plate_labels(cache, a.groups_dir, a.cache_root / name)
        arm_run(cache, plate.astype(str), info, a.reference_root, a.out, f_m)
        print(f"{name} done in {time.time() - t0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
