"""Calibration arms of docs/PREREG_RESOLUTION_CALIBRATION_v1.md, on cached configurations.

Each configuration was cached by ``resolution_cache.py`` from a re-run of the frozen panel
runner that passed its reproduction gate. Every arm here reads that cache, never the source
data, and writes one JSON (and where useful one CSV) per configuration under
``<out>/<arm>/``. ``summary`` then applies the pre-registered decision rules.

Arms (prereg section in brackets):

    groups          choose the structured-null grouping per configuration [5.2], recorded
                    before det_structured reads it
    det_control     detection, control pseudo-unit null, conditional and unconditional [5.1]
    det_structured  detection, structured null [5.2]
    id_selfsplit    identification, self-split twin null, perturbation and control twins
                    [5.3, and the corrected rule's false-positive rate for 5.7]
    id_corrected    released calls with per-unit noise, the noise-ratio diagnostic, and the
                    per-unit-debiased identification, native and matched K = 40 [5.4, 5.7]
    etest           detection by permutation energy test, BH and BY, and its size [5.7]
    mc              Monte Carlo reproducibility over independent base seeds [5.5]
    summary         decision rules [6]

Usage:

    python resolution_null_calibration.py --cache-root CACHE --out OUT --arm ARM \
        [--config NAME ...]
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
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

SEP = "\x1f"
PREREG = "docs/PREREG_RESOLUTION_CALIBRATION_v1.md"
N_CONFIGS = 29                               # Bonferroni denominator, prereg section 6
STRATA = (200, 300, 400, 800)                # pseudo-unit sizes, prereg 5.1
R_REPARTITIONS = 10
BLOCK_CAP = 200
UNCOND_REPS = 20
STRUCT_MIN, STRUCT_CAP = 200, 2000
SELF_MIN_CELLS, SELF_MAX_UNITS, SELF_SPLITS = 400, 150, 5
K_MATCHED, K_DRAWS = 40, 10
CTRL_TWIN_BLOCKS = 30
ETEST_CELLS, ETEST_PERM, ETEST_Q = 100, 999, 0.05
MC_BASES = (0, 10000, 20000, 30000, 40000)
MC_BASES_TAHOE = (0, 10000, 20000)
N_BOOT = 2000
ARM_KEY = dict(det_control=1, det_uncond=2, id_selfsplit=3, id_control_twins=4, etest=5,
               det_structured=6, summary=7)

# Prereg 5.2: a guide identifier first, then plate, batch, replicate, well, GEM group,
# sample or library. Matched case-insensitively against obs column names.
GROUP_CLASSES = (
    ("guide", r"guide|sgrna|grna|sgid|protospacer"),
    ("plate", r"plate"),
    ("batch", r"batch"),
    ("replicate", r"replicate|(^|_)rep($|_)"),
    ("well", r"well"),
    ("gem", r"gem"),
    ("sample", r"sample"),
    ("library", r"library|(^|_)lib($|_)"),
)


# --------------------------------------------------------------------------------------------
def _write(out: Path, arm: str, name: str, payload: dict, table=None) -> None:
    d = out / arm
    d.mkdir(parents=True, exist_ok=True)
    payload = {"prereg": PREREG, "arm": arm, "config": name, **payload}
    (d / f"{name}.json").write_text(json.dumps(payload, indent=2, default=_jsonable))
    if table is not None:
        import pandas as pd
        pd.DataFrame(table).to_csv(d / f"{name}.csv", index=False)


def _jsonable(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return str(o)


def _released_units(cache: core.Cache) -> dict[str, dict]:
    """The runner's units file for this re-run, keyed by cache label."""
    import pandas as pd
    argv = cache.meta["runner_argv"]
    path = Path(argv[argv.index("--out") + 1]) / f"{cache.name}_units.csv"
    frame = pd.read_csv(path, dtype={"perturbation": str}, keep_default_na=False)
    out = {}
    for row in frame.itertuples(index=False):
        key = str(row.perturbation).replace(" | ", SEP)
        out[key] = dict(detectable=str(row.detectable) == "True",
                        identifiable=str(row.identifiable) == "True")
    return out


def _runner_json(cache: core.Cache) -> dict:
    argv = cache.meta["runner_argv"]
    return json.loads((Path(argv[argv.index("--out") + 1]) / f"{cache.name}.json").read_text())


def _cell_counts(cache: core.Cache, index: dict) -> np.ndarray:
    return np.array([len(index[p]) for p in cache.perturbations])


def _stratum_of(cells: int) -> int:
    if cells < 250:
        return 200
    if cells < 350:
        return 300
    if cells < 600:
        return 400
    return 800


def _check_cache(cache: core.Cache) -> None:
    if list(cache.win_perturbations) != list(cache.perturbations):
        raise SystemExit(f"{cache.name}: window and profile units differ; the arms assume "
                         "the released call path, where they are the same list")
    if cache.meta.get("gate", {}).get("verdict", "FAIL") == "FAIL":
        raise SystemExit(f"{cache.name}: gate FAIL, excluded by prereg section 3")


# --------------------------------------------------------------------------------------------
# groups [5.2]
# --------------------------------------------------------------------------------------------
# The streamed multi-file writer records its provenance before the caller adds the source
# arguments, so the Tahoe subsets' provenance.json lacks them. They are taken from the batch
# that produced those subsets, v2panel/run_batch14.sh (lines 12 and 19-21). A wrong value
# cannot pass silently: the rebuilt labels must equal the cached labels row for row.
TAHOE_EXTRACTION = {
    "source": "<external-data-root>/VCData/Tahoe-100M/h5ad/"
              "plate*_filt_Vevo_Tahoe100M_WServicesFrom_ParseGigalab.h5ad",
    "unit_key": "drugname_drugconc",
    "stratum_key": "cell_line",
    "provenance_of_these_values": "v2panel/run_batch14.sh",
}


def tahoe_plates(cache: core.Cache) -> tuple[np.ndarray | None, dict]:
    """Plate per cached row for a multi-file extraction, from the extraction's file order.

    ``extract_panel_subset.read_h5ad_multi`` writes the kept rows of each source file in turn,
    files in sorted order. Re-deriving each file's kept rows and checking the concatenated
    labels against the cached labels, row for row, makes the reconstruction verifiable.
    Selection is done in categorical-code space, as the extraction did.
    """
    import glob

    argv = cache.meta["runner_argv"]
    if "--npz" not in argv:
        return None, {"reason": "not an extraction"}
    npz = Path(argv[argv.index("--npz") + 1])
    prov = json.loads((npz / "provenance.json").read_text())
    if prov.get("encoding") != "csr_matrix, multi-file, streamed":
        return None, {"reason": f"extraction encoding {prov.get('encoding')!r} is not multi-file"}
    import h5py
    spec = importlib.util.spec_from_file_location(
        "extract_panel_subset", Path(__file__).resolve().parent / "extract_panel_subset.py")
    ext = importlib.util.module_from_spec(spec)
    sys.modules["extract_panel_subset"] = ext
    spec.loader.exec_module(ext)

    used_fallback = "source" not in prov
    if used_fallback:
        if not npz.name.startswith("tahoe_"):
            return None, {"reason": "multi-file provenance without source arguments"}
        source = TAHOE_EXTRACTION["source"]
        unit_key = TAHOE_EXTRACTION["unit_key"]
        stratum = [(TAHOE_EXTRACTION["stratum_key"], npz.name[len("tahoe_"):])]
    else:
        source, unit_key, stratum = prov["source"], prov["unit_key"], prov.get("stratum") or []

    files = sorted(glob.glob(source))
    wanted = set(np.unique(cache.labels).tolist())
    pieces, plates, counts = [], [], {}
    for src in files:
        with h5py.File(src, "r") as f:
            obs = f["obs"]
            codes, cats = ext._read_codes(obs, unit_key)
            keep = np.ones(len(codes), dtype=bool)
            for key, value in stratum:
                s_codes, s_cats = ext._read_codes(obs, key)
                ok = [i for i, c in enumerate(s_cats) if c == value]
                keep &= np.isin(s_codes, ok) if ok else False
        folded, _ = ext.collapse_labels(np.asarray(cats), prov.get("collapse"))
        folded = np.asarray([str(v) for v in folded])
        keep &= np.isin(folded, list(wanted))[codes]
        pieces.append(folded[codes[keep]])
        plates.append(np.full(int(keep.sum()), Path(src).stem, dtype=object))
        counts[Path(src).stem] = int(keep.sum())
    rebuilt = np.concatenate(pieces) if pieces else np.empty(0, dtype=str)
    ok = len(rebuilt) == len(cache.labels) and bool(np.all(rebuilt == cache.labels))
    info = {"files": [Path(f).name for f in files], "rows_per_file": counts,
            "source_arguments": "fallback " + TAHOE_EXTRACTION["provenance_of_these_values"]
                                if used_fallback else "provenance.json",
            "stratum": stratum, "labels_match_row_for_row": ok}
    return (np.concatenate(plates).astype(str) if ok else None), info


def arm_groups(cache: core.Cache, out: Path) -> None:
    import pandas as pd

    avail = core.available_control(cache)
    obs_path = Path(cache.meta.get("cache_dir", "")) / "obs.parquet"
    columns, choice, source = {}, None, None
    frame = None
    if cache.meta.get("obs_file") and obs_path.exists():
        frame = pd.read_parquet(obs_path)
        if len(frame) != len(cache.labels):
            raise SystemExit(f"{cache.name}: obs has {len(frame)} rows, cache {len(cache.labels)}")
        source = "obs"
    else:
        plates, info = tahoe_plates(cache)
        columns["_reconstruction"] = info
        if plates is not None:
            frame = pd.DataFrame({"plate": plates})
            source = "reconstructed plate"
    excluded_keys = set()
    argv = cache.meta["runner_argv"]
    for i, a in enumerate(argv):
        if a in ("--perturbation-key", "--stratum-key"):
            excluded_keys.add(argv[i + 1])
    if frame is not None:
        sub = frame.iloc[avail]
        for cls, pattern in GROUP_CLASSES:
            for col in frame.columns:
                if col in excluded_keys or not re.search(pattern, str(col), re.IGNORECASE):
                    continue
                vc = sub[col].astype(str).value_counts()
                qualifying = {str(k): int(v) for k, v in vc.items() if v >= STRUCT_MIN}
                columns[str(col)] = {"class": cls, "n_values_available": int(len(vc)),
                                     "qualifying": qualifying}
                if choice is None and len(qualifying) >= 2:
                    choice = {"column": str(col), "class": cls, "qualifying": qualifying}
    _write(out, "groups", cache.name, {
        "source": source, "n_available_control": int(len(avail)),
        "candidates": columns, "choice": choice,
        "covered": choice is not None,
    })
    if choice is not None and source == "reconstructed plate":
        np.save(out / "groups" / f"{cache.name}_plate.npy", frame["plate"].to_numpy().astype(str))


# --------------------------------------------------------------------------------------------
# det_control [5.1]
# --------------------------------------------------------------------------------------------
def arm_det_control(cache: core.Cache, out: Path) -> None:
    index = core.label_index(cache.labels)
    avail = core.available_control(cache)
    n_win = min(cache.n_seeds, 8)
    ctrl, _ = core.released_window_draws(cache.labels, cache.control, [], cache.depth, n_win,
                                         cache.seed, index)
    key = core.name_key(cache.name)
    strata = {}
    for m in STRATA:
        reps = []
        for r in range(R_REPARTITIONS):
            rng = core.spawn(key, ARM_KEY["det_control"], m, r)
            blocks = core.partition(avail, m, BLOCK_CAP, rng)
            if not blocks:
                break
            halves = core.independent_halves(blocks, cache.depth, n_win, rng)
            res = core.detection_from_halves(cache.X, halves, ctrl)
            reps.append({"n": len(blocks), "detected": int(res["rankable"].sum()),
                         "median_signal_over_width": float(np.median(
                             res["signal"] / np.where(res["width"] > 0, res["width"], np.nan)))})
        if not reps:
            strata[m] = {"feasible": False}
            continue
        n_eff = reps[0]["n"]
        fpr = float(np.mean([r["detected"] / r["n"] for r in reps]))
        strata[m] = {"feasible": True, "n_eff": n_eff, "R": len(reps), "fpr": fpr,
                     "detected_total": int(sum(r["detected"] for r in reps)),
                     "blocks_total": int(sum(r["n"] for r in reps)),
                     "wilson95": core.wilson(fpr, n_eff),
                     "wilson_bonferroni": core.wilson(fpr, n_eff, 0.05 / N_CONFIGS),
                     "reps": reps}

    # Weights from the real units' cell counts; an infeasible stratum is replaced by the
    # largest feasible one (prereg 5.1).
    counts = _cell_counts(cache, index)
    feasible = [m for m in STRATA if strata[m]["feasible"]]
    weights: dict[int, float] = {}
    for c in counts:
        m = _stratum_of(int(c))
        if m not in feasible:
            m = max(feasible) if feasible else None
        if m is not None:
            weights[m] = weights.get(m, 0.0) + 1.0 / len(counts)
    f = float(cache.win_rankable.mean())
    weighted = None
    if weights:
        p = sum(w * strata[m]["fpr"] for m, w in weights.items())
        # Effective size of a weighted mean of independent stratum proportions (Kish).
        n_w = 1.0 / sum(w * w / strata[m]["n_eff"] for m, w in weights.items())
        ub = core.wilson(p, n_w)[1]
        lb_bonf = core.wilson(p, n_w, 0.05 / N_CONFIGS)[0]
        threshold = 0.01 if f == 0 else min(0.01, 0.1 * f)
        verdict = ("pass" if ub <= threshold else
                   "fail" if lb_bonf > 0.1 * f else "inconclusive")
        weighted = {"weights": {str(k): v for k, v in weights.items()}, "fpr": p,
                    "n_eff": n_w, "wilson95": core.wilson(p, n_w),
                    "wilson_bonferroni": core.wilson(p, n_w, 0.05 / N_CONFIGS),
                    "pass_threshold": threshold, "fail_threshold": 0.1 * f,
                    "excess_over_null": (f - p) / (1 - p) if p < 1 else float("nan"),
                    "det_config_verdict": verdict}

    # Unconditional variant: fresh control draws from a reserved block each repetition.
    ctrl_all = cache.control_idx
    n_res = max(400, min(1000, int(0.2 * len(ctrl_all))))
    uncond = []
    if len(ctrl_all) >= n_res + 300:
        for j in range(UNCOND_REPS):
            rng = core.spawn(key, ARM_KEY["det_uncond"], j)
            perm = rng.permutation(ctrl_all)
            reserve, rest = perm[:n_res], perm[n_res:]
            draws = [rng.choice(reserve, cache.depth, replace=False) for _ in range(n_win)]
            blocks = core.partition(rest, 300, BLOCK_CAP, rng)
            halves = core.independent_halves(blocks, cache.depth, n_win, rng)
            res = core.detection_from_halves(cache.X, halves, draws)
            uncond.append({"n": len(blocks), "fpr": float(res["rankable"].mean())})
    unc = None
    if uncond:
        rates = np.array([u["fpr"] for u in uncond])
        unc = {"reserve": n_res, "reps": uncond, "mean": float(rates.mean()),
               "sd": float(rates.std(ddof=1)), "min": float(rates.min()),
               "max": float(rates.max())}

    _write(out, "det_control", cache.name, {
        "released_detectable_fraction": f, "n_units": len(counts),
        "n_available_control": int(len(avail)), "n_control": int(len(ctrl_all)),
        "strata": {str(k): v for k, v in strata.items()}, "weighted": weighted,
        "unconditional_300": unc})


# --------------------------------------------------------------------------------------------
# det_structured [5.2]
# --------------------------------------------------------------------------------------------
def arm_det_structured(cache: core.Cache, out: Path) -> None:
    import pandas as pd

    gpath = out / "groups" / f"{cache.name}.json"
    if not gpath.exists():
        raise SystemExit(f"{cache.name}: run the groups arm first")
    g = json.loads(gpath.read_text())
    if not g["covered"]:
        _write(out, "det_structured", cache.name, {"covered": False, "source": g["source"]})
        return
    col = g["choice"]["column"]
    if g["source"] == "obs":
        values = pd.read_parquet(Path(cache.meta["cache_dir"]) / "obs.parquet",
                                 columns=[col])[col].astype(str).to_numpy()
    else:
        values = np.load(out / "groups" / f"{cache.name}_plate.npy")
    avail = core.available_control(cache)
    n_win = min(cache.n_seeds, 8)
    ctrl, _ = core.released_window_draws(cache.labels, cache.control, [], cache.depth, n_win,
                                         cache.seed)
    key = core.name_key(cache.name)
    rows = []
    for v_i, value in enumerate(sorted(g["choice"]["qualifying"])):
        cells = avail[values[avail] == value]
        rng = core.spawn(key, ARM_KEY["det_structured"], v_i)
        if len(cells) > STRUCT_CAP:
            cells = np.sort(rng.choice(cells, STRUCT_CAP, replace=False))
        halves = core.independent_halves([cells], cache.depth, n_win, rng)
        res = core.detection_from_halves(cache.X, halves, ctrl)
        rows.append({"value": value, "n_cells": int(len(cells)),
                     "detected": bool(res["rankable"][0]), "signal": float(res["signal"][0]),
                     "width": float(res["width"][0]), "d_self": float(res["d_self"][0]),
                     "d_null": float(res["d_null"][0])})
    n = len(rows)
    p = float(np.mean([r["detected"] for r in rows]))
    f = float(cache.win_rankable.mean())
    ub = core.wilson(p, n)[1]
    lb = core.wilson(p, n, 0.05 / N_CONFIGS)[0]
    threshold = 0.01 if f == 0 else min(0.01, 0.1 * f)
    _write(out, "det_structured", cache.name, {
        "covered": True, "source": g["source"], "column": col, "class": g["choice"]["class"],
        "n_groups": n, "fpr": p, "wilson95": core.wilson(p, n),
        "wilson_bonferroni": core.wilson(p, n, 0.05 / N_CONFIGS),
        "released_detectable_fraction": f,
        "det_config_verdict": ("pass" if ub <= threshold else
                               "fail" if lb > 0.1 * f else "inconclusive"),
        "groups": rows})


# --------------------------------------------------------------------------------------------
# id_selfsplit [5.3, 5.7]
# --------------------------------------------------------------------------------------------
def _score_twin(prof, q, cand_sig, e_cand, e_twin, e_q, eta2_pool):
    """Released and corrected identification of twin ``q`` against twin + candidates."""
    twin = 1 - q
    S = prof.shape[0]
    rel, cor, chose_twin = np.empty(S), np.empty(S), 0
    e_c = np.r_[e_twin, e_cand]
    for s in range(S):
        ca = np.vstack([prof[s, twin, 2][None], cand_sig[s, :, 0]])
        cb = np.vstack([prof[s, twin, 3][None], cand_sig[s, :, 1]])
        r, c, ja, jb = core.query_separations(prof[s, q, 2], prof[s, q, 3], ca, cb,
                                              eta2_pool, e_q, e_c)
        rel[s], cor[s] = r, c
        chose_twin += int(ja == 0) + int(jb == 0)
    id_rel, sep_rel, spread_rel = core.identification_rule(rel[:, None])
    id_cor, sep_cor, spread_cor = core.identification_rule(cor[:, None])
    return dict(identified_released=bool(id_rel[0]), sep_released=float(sep_rel[0]),
                spread_released=float(spread_rel[0]), identified_corrected=bool(id_cor[0]),
                sep_corrected=float(sep_cor[0]), spread_corrected=float(spread_cor[0]),
                twin_chosen_share=chose_twin / (2 * S))


def arm_id_selfsplit(cache: core.Cache, out: Path) -> None:
    index = core.label_index(cache.labels)
    units = cache.perturbations
    n = len(units)
    counts = _cell_counts(cache, index)
    eta2 = cache.eta2_pool
    e_real = core.unit_noise(cache.builds, cache.truths)
    refs = core.reference_means(cache)
    key = core.name_key(cache.name)
    signals = cache.signals                                   # (S, n, 2, K)
    rows = []

    eligible = np.flatnonzero(counts >= SELF_MIN_CELLS)
    rng0 = core.spawn(key, ARM_KEY["id_selfsplit"])
    chosen = np.sort(rng0.choice(eligible, size=min(SELF_MAX_UNITS, len(eligible)),
                                 replace=False)) if len(eligible) else np.empty(0, int)
    for v in chosen:
        others = np.array([j for j in range(n) if j != v])
        for t in range(SELF_SPLITS):
            rng = core.spawn(key, ARM_KEY["id_selfsplit"], int(v), t)
            perm = rng.permutation(index[units[v]])
            half = len(perm) // 2
            prof = core.pseudo_profiles(cache.X, [perm[:half], perm[half:2 * half]], refs,
                                        cache.depth, rng)
            e_tw = core.unit_noise(prof[:, :, 0], prof[:, :, 1])          # (2,)
            k40 = np.sort(rng.choice(others, size=min(K_MATCHED - 2, len(others)),
                                     replace=False))
            for pool_name, pool in (("k40", k40), ("native", others)):
                for q in (0, 1):
                    res = _score_twin(prof, q, signals[:, pool], e_real[pool], e_tw[1 - q],
                                      e_tw[q], eta2)
                    rows.append(dict(kind="unit", source=units[v].replace(SEP, " | "),
                                     n_cells=int(counts[v]), split=t, query=q, pool=pool_name,
                                     K=len(pool) + 2, r_unit=float(e_real[v] / eta2),
                                     r_query=float(e_tw[q] / eta2), **res))

    # Secondary: control twins, two 200-cell halves of a 400-cell block of available control.
    avail = core.available_control(cache)
    blocks = core.partition(avail, 400, CTRL_TWIN_BLOCKS,
                            core.spawn(key, ARM_KEY["id_control_twins"]))
    all_units = np.arange(n)
    for b_i, block in enumerate(blocks):
        for t in range(SELF_SPLITS):
            rng = core.spawn(key, ARM_KEY["id_control_twins"], b_i, t)
            perm = rng.permutation(block)
            prof = core.pseudo_profiles(cache.X, [perm[:200], perm[200:400]], refs,
                                        cache.depth, rng)
            e_tw = core.unit_noise(prof[:, :, 0], prof[:, :, 1])
            k40 = np.sort(rng.choice(all_units, size=min(K_MATCHED - 2, n), replace=False))
            for pool_name, pool in (("k40", k40), ("native", all_units)):
                for q in (0, 1):
                    res = _score_twin(prof, q, signals[:, pool], e_real[pool], e_tw[1 - q],
                                      e_tw[q], eta2)
                    rows.append(dict(kind="control", source=f"control_block_{b_i}",
                                     n_cells=400, split=t, query=q, pool=pool_name,
                                     K=len(pool) + 2, r_unit=float(e_tw.mean() / eta2),
                                     r_query=float(e_tw[q] / eta2), **res))

    import pandas as pd
    frame = pd.DataFrame(rows)
    summary = {}
    if len(frame):
        for (kind, pool), sub in frame.groupby(["kind", "pool"]):
            summary[f"{kind}_{pool}"] = {
                "n_queries": int(len(sub)), "n_sources": int(sub["source"].nunique()),
                "K_values": sorted(set(int(k) for k in sub["K"])),
                "fpr_released": float(sub["identified_released"].mean()),
                "fpr_corrected": float(sub["identified_corrected"].mean()),
                "twin_chosen_share": float(sub["twin_chosen_share"].mean())}
    _write(out, "id_selfsplit", cache.name, {
        "eta2_pool": eta2, "n_units": n, "n_units_eligible": int(len(eligible)),
        "n_units_chosen": int(len(chosen)), "n_control_blocks": len(blocks),
        "summary": summary}, table=rows)


# --------------------------------------------------------------------------------------------
# id_corrected [5.4, 5.7]
# --------------------------------------------------------------------------------------------
def arm_id_corrected(cache: core.Cache, out: Path) -> None:
    n = len(cache.perturbations)
    eta2 = cache.eta2_pool
    e = core.unit_noise(cache.builds, cache.truths)
    S = cache.n_seeds

    def run(mask):
        rel, cor, comp_e = [], [], []
        for s in range(S):
            r, c, ja, jb = core.nn_separations(cache.signals[s], eta2, mask, e)
            rel.append(r)
            cor.append(c)
            comp_e.append(0.5 * (e[ja] + e[jb]))
        id_r, sep_r, spr_r = core.identification_rule(np.stack(rel))
        id_c, sep_c, spr_c = core.identification_rule(np.stack(cor))
        return id_r, sep_r, spr_r, id_c, sep_c, spr_c, np.mean(comp_e, axis=0)

    id_r, sep_r, spr_r, id_c, sep_c, spr_c, comp = run(None)
    released = _released_units(cache)
    agree = [released[p]["identifiable"] == bool(id_r[i])
             for i, p in enumerate(cache.perturbations)]
    if not all(agree):
        raise SystemExit(f"{cache.name}: copied rule disagrees with the runner on "
                         f"{len(agree) - sum(agree)} units")
    r_unit = e / eta2
    r_pair = (e + comp) / (2 * eta2)
    table = [dict(perturbation=p.replace(SEP, " | "), detectable=bool(cache.win_rankable[i]),
                  identified_released=bool(id_r[i]), identified_corrected=bool(id_c[i]),
                  sep_released=float(sep_r[i]), spread_released=float(spr_r[i]),
                  sep_corrected=float(sep_c[i]), spread_corrected=float(spr_c[i]),
                  r_unit=float(r_unit[i]), r_pair=float(r_pair[i]))
             for i, p in enumerate(cache.perturbations)]

    matched = None
    if n >= K_MATCHED:
        per_draw = []
        for d, mask in enumerate(core.matched_k_masks(n, K_MATCHED, K_DRAWS)):
            mr, _, _, mc, _, _, _ = run(mask)
            per_draw.append({"draw": d, "released": float(mr.mean()),
                             "corrected": float(mc.mean()),
                             "jointly_released": float((mr & cache.win_rankable).mean()),
                             "jointly_corrected": float((mc & cache.win_rankable).mean())})
        runner_k40 = None
        rj = _runner_json(cache)
        m = rj.get("matched_arm") or {}           # the runner's key (resolution_panel_v2.py)
        rows = [r for r in m.get("per_draw", []) if int(r.get("k", -1)) == K_MATCHED]
        if rows:
            runner_k40 = [float(r["identifiable_fraction"]) for r in rows]
            if not np.allclose(runner_k40, [p["released"] for p in per_draw], atol=0, rtol=0):
                raise SystemExit(f"{cache.name}: matched K = 40 copy disagrees with the runner")
        matched = {"per_draw": per_draw,
                   "released_mean": float(np.mean([p["released"] for p in per_draw])),
                   "corrected_mean": float(np.mean([p["corrected"] for p in per_draw])),
                   "runner_k40_checked": runner_k40 is not None}

    _write(out, "id_corrected", cache.name, {
        "n_units": n, "eta2_pool": eta2,
        "native": {"released": float(id_r.mean()), "corrected": float(id_c.mean()),
                   "jointly_released": float((id_r & cache.win_rankable).mean()),
                   "jointly_corrected": float((id_c & cache.win_rankable).mean()),
                   "runner_agreement": True},
        "r_unit_quantiles": np.percentile(r_unit, [5, 25, 50, 75, 95]).tolist(),
        "matched_k40": matched}, table=table)


# --------------------------------------------------------------------------------------------
# etest [5.7]
# --------------------------------------------------------------------------------------------
def arm_etest(cache: core.Cache, out: Path) -> None:
    index = core.label_index(cache.labels)
    key = core.name_key(cache.name)
    avail = core.available_control(cache)
    rng = core.spawn(key, ARM_KEY["etest"])
    perm = rng.permutation(avail)
    ctrl100, rest = perm[:ETEST_CELLS], perm[ETEST_CELLS:]
    _, halves = core.released_window_draws(cache.labels, cache.control, cache.perturbations,
                                           cache.depth, 1, cache.seed, index)
    Xc = cache.X[ctrl100]
    p_units, e_units = [], []
    for u in range(len(cache.perturbations)):
        cells = np.r_[halves[u][0][0], halves[u][0][1]]
        e_obs, p = core.energy_perm_test(cache.X[cells], Xc, ETEST_PERM,
                                         core.spawn(key, ARM_KEY["etest"], 1, u))
        p_units.append(p)
        e_units.append(e_obs)
    p_units = np.asarray(p_units)
    bh = core.bh_reject(p_units, ETEST_Q)
    by = core.bh_reject(p_units, ETEST_Q, dependent=True)

    blocks = core.partition(rest, 300, BLOCK_CAP, core.spawn(key, ARM_KEY["etest"], 2))
    p_null = np.asarray([core.energy_perm_test(cache.X[b[:ETEST_CELLS]], Xc, ETEST_PERM,
                                               core.spawn(key, ARM_KEY["etest"], 3, i))[1]
                         for i, b in enumerate(blocks)])
    table = [dict(perturbation=p.replace(SEP, " | "), p=float(p_units[i]),
                  energy=float(e_units[i]), bh=bool(bh[i]), by=bool(by[i]),
                  released_detectable=bool(cache.win_rankable[i]))
             for i, p in enumerate(cache.perturbations)]
    _write(out, "etest", cache.name, {
        "n_units": len(p_units), "bh_fraction": float(bh.mean()), "by_fraction": float(by.mean()),
        "raw_p05_fraction": float((p_units <= 0.05).mean()),
        "released_detectable_fraction": float(cache.win_rankable.mean()),
        "agreement_bh_vs_released": float((bh == cache.win_rankable).mean()),
        "size_check": {"n_pseudo_units": int(len(p_null)),
                       "reject_p05": float((p_null <= 0.05).mean()) if len(p_null) else None,
                       "wilson95": core.wilson(float((p_null <= 0.05).mean()), len(p_null))
                       if len(p_null) else None,
                       "bh_fraction": float(core.bh_reject(p_null, ETEST_Q).mean())
                       if len(p_null) else None}}, table=table)


# --------------------------------------------------------------------------------------------
# mc [5.5]
# --------------------------------------------------------------------------------------------
def _finite_mean(values) -> float:
    v = np.asarray(list(values), dtype=np.float64)
    v = v[np.isfinite(v)]
    return float(v.mean()) if v.size else float("nan")


def arm_mc(cache: core.Cache, out: Path) -> None:
    index = core.label_index(cache.labels)
    bases = MC_BASES_TAHOE if cache.name.startswith("tahoe100m") else MC_BASES
    calls = {}
    for b in bases:
        c = core.stream_calls(cache.X, cache.labels, cache.control, cache.perturbations,
                              cache.depth, cache.n_seeds, b, index)
        calls[b] = (c["rankable"], c["identified"])
    released = _released_units(cache)
    rel_id = np.array([released[p]["identifiable"] for p in cache.perturbations])
    if not (np.array_equal(calls[0][0], cache.win_rankable) and
            np.array_equal(calls[0][1], rel_id)):
        raise SystemExit(f"{cache.name}: stream 0 does not reproduce the released calls")
    det = {b: float(c[0].mean()) for b, c in calls.items()}
    idf = {b: float(c[1].mean()) for b, c in calls.items()}
    kap_det = {b: core.cohen_kappa(calls[0][0], calls[b][0]) for b in bases[1:]}
    kap_id = {b: core.cohen_kappa(calls[0][1], calls[b][1]) for b in bases[1:]}
    flip_det = {b: float((calls[0][0] != calls[b][0]).mean()) for b in bases[1:]}
    _write(out, "mc", cache.name, {
        "bases": list(bases), "detectable_fraction": det, "identifiable_fraction": idf,
        "sd_detectable": float(np.std(list(det.values()), ddof=1)),
        "sd_identifiable": float(np.std(list(idf.values()), ddof=1)),
        "kappa_detection": kap_det, "kappa_identification": kap_id,
        # Kappa is undefined when both streams call nothing (or everything); such streams
        # are left out of the mean, and an all-undefined mean is reported as NaN.
        "mean_kappa_detection": _finite_mean(kap_det.values()),
        "mean_kappa_identification": _finite_mean(kap_id.values()),
        "flip_share_detection": flip_det,
        "stream0_reproduces_released": True})


# --------------------------------------------------------------------------------------------
# summary [6]
# --------------------------------------------------------------------------------------------
SHARED_CELL_MIN = 0.5
_SHARED: dict[str, float] = {}


def shared_cell_pairs(cache_root: Path) -> dict[str, float]:
    """Cell overlap of each RNA / protein pair, from the cached ``obs`` indices.

    Prereg section 2 counts a pair that shares its cells as one cluster and names Frangieh.
    Papalexi (ECCITE-seq) and PerturbMulti are RNA / protein pairs too; whether they share
    cells is measured here rather than assumed, and a pair is merged when at least half of
    the smaller configuration's cells appear in both.
    """
    import pandas as pd
    out = {}
    for rna in sorted(cache_root.glob("*_rna*/obs.parquet")):
        name = rna.parent.name
        prot = cache_root / name.replace("_rna", "_protein", 1) / "obs.parquet"
        if not prot.exists():
            continue
        ia = pd.read_parquet(rna, columns=[]).index
        ib = pd.read_parquet(prot, columns=[]).index
        out[name.replace("_rna", "", 1)] = len(ia.intersection(ib)) / min(len(ia), len(ib))
    return out


def _cluster_of(name: str) -> str:
    """Configurations that share cells count as one cluster (prereg section 2)."""
    m = re.match(r"^(.*)_(rna|protein)(.*)$", name)
    if not m:
        return name
    pair = f"{m.group(1)}{m.group(3)}"
    if m.group(1) == "frangieh" or _SHARED.get(pair, 0.0) >= SHARED_CELL_MIN:
        return pair
    return name


def _load(out: Path, arm: str) -> dict[str, dict]:
    d = out / arm
    return {p.stem: json.loads(p.read_text()) for p in sorted(d.glob("*.json"))} if d.exists() else {}


def _verdict(lo: float, hi: float, pass_at: float = 0.01, fail_at: float = 0.05) -> str:
    return "pass" if hi <= pass_at else "fail" if lo > fail_at else "inconclusive"


def arm_summary(out: Path, cache_root: Path) -> None:
    import pandas as pd

    rng = core.spawn(ARM_KEY["summary"])
    _SHARED.update(shared_cell_pairs(cache_root))
    res: dict = {"prereg": PREREG, "shared_cell_pairs": dict(_SHARED),
                 "interval_rule": "verdicts use the wider of the cluster bootstrap interval and "
                                  "a Wilson interval on the number of independent units "
                                  "(pseudo-units of one repartition; source units), fixed "
                                  "before any real-data result was read, because a bootstrap "
                                  "of all-zero clusters returns [0, 0] at any sample size"}

    # DET-rule: pooled conditional FPR per stratum, cluster bootstrap over configurations.
    dc = _load(out, "det_control")
    det_rule = {}
    for m in STRATA:
        by_cluster: dict[str, list] = {}
        for name, r in dc.items():
            st = r["strata"][str(m)]
            if st.get("feasible"):
                acc = by_cluster.setdefault(_cluster_of(name), [0, 0, 0])
                acc[0] += st["detected_total"]
                acc[1] += st["blocks_total"]
                acc[2] += st["n_eff"]
        if not by_cluster:
            det_rule[str(m)] = {"n_clusters": 0}
            continue
        sums = np.array([v[0] for v in by_cluster.values()])
        cnts = np.array([v[1] for v in by_cluster.values()])
        n_eff = int(sum(v[2] for v in by_cluster.values()))
        rate, lo, hi = core.cluster_bootstrap_sums(sums, cnts, N_BOOT, rng)
        w_lo, w_hi = core.wilson(rate, n_eff)
        det_rule[str(m)] = {"n_clusters": len(by_cluster), "n_eff": n_eff, "fpr": rate,
                            "ci95_cluster_bootstrap": [lo, hi], "ci95_wilson_n_eff": [w_lo, w_hi],
                            "ci95": [min(lo, w_lo), max(hi, w_hi)],
                            "verdict": _verdict(min(lo, w_lo), max(hi, w_hi))}
    verdicts = [v.get("verdict") for v in det_rule.values() if "verdict" in v]
    res["DET_rule"] = {"strata": det_rule, "verdict": (
        "fail" if "fail" in verdicts else
        "pass" if verdicts and all(v == "pass" for v in verdicts) else "inconclusive")}
    res["DET_config_control"] = {
        n: {"f": r["released_detectable_fraction"],
            **({k: r["weighted"][k] for k in ("fpr", "wilson95", "wilson_bonferroni",
                                              "excess_over_null", "det_config_verdict")}
               if r["weighted"] else {"det_config_verdict": "not covered"}),
            "unconditional_300": (None if r["unconditional_300"] is None else
                                  {k: r["unconditional_300"][k] for k in ("mean", "sd", "min", "max")}),
            "conditional_300": r["strata"]["300"].get("fpr")}
        for n, r in dc.items()}
    ds = _load(out, "det_structured")
    res["DET_config_structured"] = {
        n: ({k: r[k] for k in ("column", "class", "source", "n_groups", "fpr", "wilson95",
                               "det_config_verdict")} if r["covered"] else {"covered": False})
        for n, r in ds.items()}

    # ID-rule: self-split twins at K = 40, per noise-ratio stratum, two-level bootstrap.
    frames = []
    for p in sorted((out / "id_selfsplit").glob("*.csv")):
        f = pd.read_csv(p)
        f["config"] = p.stem
        frames.append(f)
    id_rule = {}
    if frames:
        F = pd.concat(frames, ignore_index=True)
        F["cluster"] = F["config"].map(_cluster_of)
        F["r_stratum"] = pd.cut(F["r_unit"], [-np.inf, 0.8, 1.2, np.inf],
                                labels=["lt0.8", "0.8-1.2", "gt1.2"], right=False)
        for kind in ("unit", "control"):
            for pool in ("k40", "native"):
                sub = F[(F["kind"] == kind) & (F["pool"] == pool)]
                if pool == "k40":
                    sub = sub[sub["K"] == K_MATCHED]
                block = {}
                for stratum, s2 in sub.groupby("r_stratum", observed=True):
                    entry = {"n_queries": int(len(s2)), "n_configs": int(s2["config"].nunique())}
                    n_src = int((s2["config"] + "/" + s2["source"].astype(str)).nunique())
                    entry["n_sources"] = n_src
                    for rule in ("released", "corrected"):
                        rate, lo, hi = core.two_level_bootstrap(
                            s2[f"identified_{rule}"].to_numpy(), s2["cluster"].to_numpy(),
                            (s2["config"] + "/" + s2["source"].astype(str)).to_numpy(),
                            N_BOOT, rng)
                        w_lo, w_hi = core.wilson(rate, n_src)
                        lo2, hi2 = min(lo, w_lo), max(hi, w_hi)
                        entry[rule] = {"fpr": rate, "ci95_two_level_bootstrap": [lo, hi],
                                       "ci95_wilson_sources": [w_lo, w_hi], "ci95": [lo2, hi2],
                                       "verdict": _verdict(lo2, hi2)}
                    entry["twin_chosen_share"] = float(s2["twin_chosen_share"].mean())
                    block[str(stratum)] = entry
                id_rule[f"{kind}_{pool}"] = block
        prim = id_rule.get("unit_k40", {})
        pv = [v["released"]["verdict"] for v in prim.values()]
        res["ID_rule_verdict"] = ("fail" if "fail" in pv else
                                  "pass" if pv and all(v == "pass" for v in pv) else
                                  "inconclusive")
    res["ID_rule"] = id_rule

    # Noise-ratio diagnostic (5.4): released native calls, configurations with >= 3 identified.
    ic_frames = []
    for p in sorted((out / "id_corrected").glob("*.csv")):
        f = pd.read_csv(p)
        if f["identified_released"].sum() >= 3:
            f["config"] = p.stem
            ic_frames.append(f)
    if ic_frames:
        G = pd.concat(ic_frames, ignore_index=True)
        res["noise_ratio_logistic"] = {
            "x": "log r_pair", **core.logistic_fixed_effects(
                G["identified_released"].to_numpy(), np.log(G["r_pair"].to_numpy()),
                G["config"].to_numpy()),
            "configs": sorted(G["config"].unique().tolist())}
    ic = _load(out, "id_corrected")
    res["identification_variants"] = {
        n: {"native_released": r["native"]["released"], "native_corrected": r["native"]["corrected"],
            "k40_released": (r["matched_k40"] or {}).get("released_mean"),
            "k40_corrected": (r["matched_k40"] or {}).get("corrected_mean"),
            "r_unit_quantiles": r["r_unit_quantiles"]}
        for n, r in ic.items()}

    et = _load(out, "etest")
    res["etest"] = {n: {k: r[k] for k in ("released_detectable_fraction", "bh_fraction",
                                          "by_fraction", "agreement_bh_vs_released",
                                          "size_check")} for n, r in et.items()}
    mc = _load(out, "mc")
    res["REPRO"] = {n: {k: r[k] for k in ("mean_kappa_detection", "mean_kappa_identification",
                                          "sd_detectable", "sd_identifiable")}
                    | {"per_unit_lists_reportable_detection": r["mean_kappa_detection"] >= 0.6,
                       "per_unit_lists_reportable_identification":
                           (r["mean_kappa_identification"] >= 0.6)
                           if np.isfinite(r["mean_kappa_identification"]) else None}
                    for n, r in mc.items()}
    # REP (5.8): the two cross-configuration claims, per representation, on the eight
    # configurations. The prereg fixes the claims, not a numeric threshold for "close to 0 to
    # 1", so the range and the rank correlations are reported as numbers.
    rep = _load(out, "representation")
    if rep:
        from scipy.stats import spearmanr
        names = sorted(rep)
        block = {"configs": names}
        for r_name in ("released", "lognorm", "ctrl_basis"):
            have = [n for n in names if r_name in rep[n]["representations"]]
            f = np.array([rep[n]["representations"][r_name]["detectable_fraction"] for n in have])
            cells = np.array([rep[n]["median_cells_per_unit"] for n in have])
            n_units = np.array([rep[n]["n_units"] for n in have])
            entry = {"configs": have,
                     "detectable": dict(zip(have, f.tolist())),
                     "identifiable_k40": {n: rep[n]["representations"][r_name]["identifiable_k40"]
                                          for n in have},
                     "min": float(f.min()) if len(f) else None,
                     "max": float(f.max()) if len(f) else None}
            if len(f) >= 4:
                rc, pc = spearmanr(cells, f)
                rn, pn = spearmanr(n_units, f)
                entry.update(spearman_vs_median_cells=[float(rc), float(pc)],
                             spearman_vs_n_units=[float(rn), float(pn)])
            if r_name != "released":
                entry["kappa_detection_vs_released"] = {
                    n: rep[n]["agreement_with_released"][r_name]["kappa_detection"] for n in have}
            block[r_name] = entry
        res["REP"] = block

    (out / "summary.json").write_text(json.dumps(res, indent=2, default=_jsonable))
    print(json.dumps({"DET_rule": res["DET_rule"]["verdict"],
                      "ID_rule": res.get("ID_rule_verdict")}, indent=2))


# --------------------------------------------------------------------------------------------
ARMS = dict(groups=arm_groups, det_control=arm_det_control, det_structured=arm_det_structured,
            id_selfsplit=arm_id_selfsplit, id_corrected=arm_id_corrected, etest=arm_etest,
            mc=arm_mc)


def _configs(cache_root: Path, wanted: list[str] | None) -> list[str]:
    names = []
    for meta in sorted(cache_root.glob("*/meta.json")):
        m = json.loads(meta.read_text())
        if m.get("gate", {}).get("verdict", "FAIL") == "FAIL":
            print(f"skip {m.get('name')}: gate FAIL")
            continue
        names.append(meta.parent.name)
    if wanted:
        missing = sorted(set(wanted) - set(names))
        if missing:
            raise SystemExit(f"not cached or gate failed: {missing}")
        names = [n for n in names if n in wanted]
    return names


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache-root", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True,
                    help="output root; refused inside the repository's results/ tree")
    ap.add_argument("--arm", required=True, choices=sorted(ARMS) + ["summary"])
    ap.add_argument("--config", action="append", default=None)
    ap.add_argument("--skip-done", action="store_true",
                    help="skip configurations that already have this arm's output")
    a = ap.parse_args(argv)
    a.out = reject_repo_results(a.out)
    a.out.mkdir(parents=True, exist_ok=True)
    if a.arm == "summary":
        arm_summary(a.out, a.cache_root)
        return 0
    for name in _configs(a.cache_root, a.config):
        if a.skip_done and (a.out / a.arm / f"{name}.json").exists():
            continue
        t0 = time.time()
        cache = core.load_cache(a.cache_root / name)
        cache.meta["cache_dir"] = str(a.cache_root / name)
        _check_cache(cache)
        ARMS[a.arm](cache, a.out)
        print(f"{a.arm} {name} done in {time.time() - t0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
