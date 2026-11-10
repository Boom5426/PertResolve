#!/usr/bin/env python3
"""Cross-fitted nearest-competitor selection for the split-half reference.

Implements ``docs/PREREG_HARD_COMPETITOR_CROSSFIT_v1.md``. In the released nearest-competitor
("hard") arm of ``candidate_matched_pds.py`` the split-half reference selects its ``K - 1``
competitors with the same prediction-half response it is then scored with. This script scores
the reference twice on the same cells, at a reduced prediction depth: once with the anchor and
the scored prediction taken from the same block of the target's prediction-half cells
(``reuse``, the released rule at block depth) and once from disjoint blocks (``crossfit``).
Everything else, including the candidates' truth halves and the competitors' selection
profiles, is the released construction, and the released rule at the released depth is
recomputed as a gate against the committed table.

Usage:
    python scripts/analysis/hard_competitor_crossfit.py --base BASE --out OUT
    python scripts/analysis/hard_competitor_crossfit.py --base BASE --out OUT \\
        --genes JAK1 --n-seed 2          # smoke; not a formal run

    --base     directory holding the per-gene arrays (env: PERTRESOLVE_DATA).
    --out      output directory; refused inside the repository's results/ tree.
    --genes    comma-separated subset of genes (default: all four).
    --n-seed   cell-subsample seeds (default 15, the released value).
    --preds    directory of per-method prediction .npz, read only for the split list
               (default: <base>/preds5).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import candidate_matched_pds as CMP  # noqa: E402
from pertresolve.paths import (  # noqa: E402
    add_harness_to_path,
    reject_repo_results,
    require_inputs,
    resolve_base,
)

PREREG_SEED = 20261110
FRACTIONS = (2, 4)            # f = 2 primary, f = 4 secondary (direction only)
PRIMARY_F = 2
TAU = 0.05
DEPTH_TOL = 0.01
N_BOOT = 2000
RELEASED_SEEDS = 15
GATE_ATOL = 1e-6
COMMITTED = "results/candidate_and_power/candidate_matched_pds.csv.gz"


def halves_with_cells(gene_cells: dict, genes: list[str], seed: int, gene_seed: dict,
                      nsub: int = CMP.NSUB):
    """``candidate_matched_pds.halves_delta`` with the prediction-half cell indices kept.

    The random stream, the order of draws and the arithmetic are those of ``halves_delta``,
    so ``truth`` and ``pred`` are bit-identical to it (checked as a gate).

    Returns:
        ``truth``, ``pred`` (``{gene__variant: profile}``), ``pred_cells``
        (``{gene__variant: indices}``) and ``wm_p`` (``{gene: wild-type prediction mean}``).
    """
    truth, pred, pred_cells, wm_p_by_gene = {}, {}, {}, {}
    for g in genes:
        X, lab = gene_cells[g]
        rng = np.random.RandomState(1000 + 7 * seed + gene_seed[g])
        wt = np.where(np.isin(lab, CMP.WT_TAGS))[0]
        if len(wt) == 0:
            wm_t = wm_p = np.zeros(X.shape[1], np.float32)
        else:
            rng.shuffle(wt)
            h = len(wt) // 2
            wm_t = X[wt[:h][:nsub]].mean(0)
            wm_p = X[wt[h:][:nsub]].mean(0)
        wm_p_by_gene[g] = wm_p
        for v in np.unique(lab):
            if v in CMP.WT_TAGS:
                continue
            idx = np.where(lab == v)[0]
            if len(idx) < 5:
                continue
            rng.shuffle(idx)
            h = len(idx) // 2
            key = f"{g}__{v}"
            truth[key] = (X[idx[:h][:nsub]].mean(0) - wm_t).astype(np.float32)
            pc = idx[h:][:nsub]
            pred[key] = (X[pc].mean(0) - wm_p).astype(np.float32)
            pred_cells[key] = pc.copy()
    return truth, pred, pred_cells, wm_p_by_gene


def block_profiles(X: np.ndarray, pred_cells: dict, wm_p: np.ndarray, keys: list[str],
                   f: int, rng: np.random.Generator) -> dict:
    """Two disjoint ``1/f`` blocks of each target's prediction-half cells, as profiles.

    ``keys`` must be in sorted variant order; one permutation is drawn per key in that order.
    A target whose prediction half has fewer than ``f`` cells gets no entry.

    Returns:
        ``{key: (A, P, cells_A, cells_P)}``.
    """
    out = {}
    for key in keys:
        pc = pred_cells[key]
        perm = rng.permutation(len(pc))
        m = len(pc) // f
        if m == 0:
            continue
        ca, cp = pc[perm[:m]], pc[perm[m:2 * m]]
        out[key] = ((X[ca].mean(0) - wm_p).astype(np.float32),
                    (X[cp].mean(0) - wm_p).astype(np.float32), ca, cp)
    return out


def score_rules(D_a: np.ndarray, D_p: np.ndarray, S_a: np.ndarray, S_p: np.ndarray,
                ci: int, ks: list[int]) -> tuple[dict, dict]:
    """PDS under the reuse and cross-fitted rules, each the mean of its two folds.

    ``D_x`` is the distance row from block ``x`` to every candidate's truth half; ``S_x`` the
    selection row from block ``x`` to every candidate's selection profile. The full pool
    (``K = len(D_a)``) is included and is identical under both rules.
    """
    pool = len(D_a)
    reuse = {k: 0.5 * (a + b) for (k, a), b in zip(
        CMP.pds_hard_k(D_p, ci, S_p, ks).items(), CMP.pds_hard_k(D_a, ci, S_a, ks).values())}
    cross = {k: 0.5 * (a + b) for (k, a), b in zip(
        CMP.pds_hard_k(D_p, ci, S_a, ks).items(), CMP.pds_hard_k(D_a, ci, S_p, ks).values())}
    full = 0.5 * (CMP.pds_full(D_p, ci) + CMP.pds_full(D_a, ci))
    reuse[pool] = full
    cross[pool] = full
    return reuse, cross


def boot_ci(values: np.ndarray, rng: np.random.Generator) -> tuple[float, float]:
    if len(values) < 2:
        return float("nan"), float("nan")
    draws = rng.integers(0, len(values), size=(N_BOOT, len(values)))
    means = values[draws].mean(axis=1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def classify(lo: float, hi: float, tau: float = TAU) -> str:
    if lo > -tau and hi < tau:
        return "not material"
    if lo > tau or hi < -tau:
        return "material"
    return "inconclusive"


def summarise(per_var: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Paired reuse-minus-cross-fitted difference per gene, depth and K, variant bootstrap."""
    blk = per_var[per_var.rule.isin(["reuse", "crossfit"])]
    wide = blk.pivot_table(index=["gene", "f", "K", "pool", "split", "variant"],
                           columns="rule", values="pds").reset_index()
    wide["delta"] = wide["reuse"] - wide["crossfit"]
    per_v = wide.groupby(["gene", "f", "K", "pool", "variant"], as_index=False)[
        ["reuse", "crossfit", "delta"]].mean()
    rows = []
    for (g, f, k, pool), grp in per_v.groupby(["gene", "f", "K", "pool"], sort=True):
        lo, hi = boot_ci(grp.delta.to_numpy(), rng)
        rows.append(dict(gene=g, f=int(f), K=int(k), pool=int(pool), n_var=len(grp),
                         pds_reuse=float(grp.reuse.mean()),
                         pds_crossfit=float(grp.crossfit.mean()),
                         delta=float(grp.delta.mean()), delta_lo=lo, delta_hi=hi,
                         outcome=("full pool" if k == pool else classify(lo, hi))))
    return pd.DataFrame(rows)


def decline(per_var: pd.DataFrame, rule: str, f: int, rng: np.random.Generator) -> dict:
    """Per gene, PDS(full pool) minus PDS(K = 5) under one rule, variant bootstrap."""
    d = per_var[(per_var.rule == rule) & (per_var.f == f)]
    out = {}
    for g, grp in d.groupby("gene", sort=True):
        full = grp[grp.K == grp.pool].set_index(["split", "variant"]).pds
        k5 = grp[grp.K == 5].set_index(["split", "variant"]).pds
        both = (full - k5).dropna().groupby(level="variant").mean()
        lo, hi = boot_ci(both.to_numpy(), rng)
        out[g] = dict(n_var=int(len(both)), decline=float(both.mean()), lo=lo, hi=hi)
    return out


def gate_against_committed(per_var: pd.DataFrame, committed: Path) -> dict:
    """The released rule at the released depth against the committed per-variant table."""
    pub = pd.read_csv(committed)
    pub = pub[(pub.arm == "hard") & (pub.method == CMP.MEASUREMENT)]
    mine = per_var[per_var.rule == "released"]
    pub = pub[pub.gene.isin(mine.gene.unique())]
    m = mine.merge(pub, on=["gene", "split", "K", "variant"], how="outer",
                   suffixes=("", "_pub"), indicator=True)
    unmatched = int((m["_merge"] != "both").sum())
    both = m[m["_merge"] == "both"]
    diff = float((both.pds - both.pds_pub).abs().max()) if len(both) else float("nan")
    seeds_ok = bool((both.n_seed == both.n_seed_pub).all())
    return dict(rows_compared=int(len(both)), rows_unmatched=unmatched, max_abs_diff=diff,
                n_seed_equal=seeds_ok,
                passed=bool(unmatched == 0 and diff <= GATE_ATOL and seeds_ok))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_args(argv=None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default=None,
                    help="directory holding the per-gene arrays (env: PERTRESOLVE_DATA)")
    ap.add_argument("--out", required=True, metavar="OUT_DIR",
                    help="output directory; refused inside the repository's results/ tree")
    ap.add_argument("--genes", default=None, help="comma-separated subset of genes")
    ap.add_argument("--n-seed", type=int, default=RELEASED_SEEDS,
                    help="cell-subsample seeds (default: %(default)s, the released value)")
    ap.add_argument("--preds", default=None,
                    help="per-method prediction .npz directory, read for the split list only")
    return ap.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    base = resolve_base(args.base)
    out = reject_repo_results(args.out)
    out.mkdir(parents=True, exist_ok=True)
    require_inputs(base / "pertresolve_bench.csv", ROOT / COMMITTED)
    harness_dir = add_harness_to_path(base)
    import harness as H  # noqa: E402

    preds_dir = Path(args.preds) if args.preds else base / "preds5"
    first = sorted(preds_dir.glob("*.npz"))
    if not first:
        raise SystemExit(f"no prediction files under {preds_dir}")
    split_source = np.load(first[0], allow_pickle=True)
    genes = args.genes.split(",") if args.genes else list(H.GENES)
    unknown = [g for g in genes if g not in H.GENES]
    if unknown:
        raise SystemExit(f"unknown genes {unknown}; known: {list(H.GENES)}")
    formal = args.n_seed == RELEASED_SEEDS and set(genes) == set(H.GENES)

    gene_cells = {g: (lambda X, lab: (X, np.asarray(lab)))(*H.load_gene(g)) for g in genes}
    splits = {g: sorted({k.split("__")[1] for k in split_source.files
                         if k.startswith(f"{g}__")}) for g in genes}
    cand = {(g, s): H.split_vars(g, s)[0] + H.split_vars(g, s)[1]
            for g in genes for s in splits[g]}
    print(f"{len(genes)} genes, {args.n_seed} seeds, splits from {first[0].name}: {splits}",
          flush=True)

    acc: dict = {}
    halves_identical = True
    blocks_disjoint = True
    full_pool_zero = True

    def record(g, s, rule, f, k, pool, v, val):
        acc.setdefault((g, s, rule, f, k, pool, v), []).append(val)

    for seed in range(args.n_seed):
        truth_h, pred_h, pred_cells, wm_p = halves_with_cells(gene_cells, genes, seed,
                                                              H._GENE_SEED)
        ref_t, ref_p = CMP.halves_delta(H, gene_cells, genes, seed)
        halves_identical &= (truth_h.keys() == ref_t.keys() and pred_h.keys() == ref_p.keys()
                             and all(np.array_equal(truth_h[k], ref_t[k]) for k in ref_t)
                             and all(np.array_equal(pred_h[k], ref_p[k]) for k in ref_p))
        for g in genes:
            X = gene_cells[g][0]
            keys = sorted(k for k in pred_cells if k.startswith(f"{g}__"))
            blocks = {f: block_profiles(X, pred_cells, wm_p[g], keys, f,
                                        np.random.default_rng([PREREG_SEED, seed,
                                                               H._GENE_SEED[g], f]))
                      for f in FRACTIONS}
            for f, bl in blocks.items():
                for key, (_, _, ca, cp) in bl.items():
                    blocks_disjoint &= (len(np.intersect1d(ca, cp)) == 0
                                        and np.isin(ca, pred_cells[key]).all()
                                        and np.isin(cp, pred_cells[key]).all())
            for s in splits[g]:
                cv = [v for v in cand[(g, s)] if f"{g}__{v}" in truth_h]
                if len(cv) < 2:
                    continue
                pool = len(cv)
                idx = {v: i for i, v in enumerate(cv)}
                ks = [k for k in CMP.K_LADDER if k <= pool]
                te_all = [v for v in H.split_vars(g, s)[1] if v in idx]
                Tm = CMP.norm(np.stack([truth_h[f"{g}__{u}"] for u in cv]))
                Sc = CMP.norm(np.stack([pred_h[f"{g}__{u}"] for u in cv]))
                # released rule, released depth (the gate)
                Pm = CMP.norm(np.stack([pred_h[f"{g}__{v}"] for v in te_all]))
                D_h, Sel = 1 - Pm @ Tm.T, 1 - Pm @ Sc.T
                for i, v in enumerate(te_all):
                    ci = idx[v]
                    record(g, s, "released", 1, pool, pool, v, CMP.pds_full(D_h[i], ci))
                    for k, val in CMP.pds_hard_k(D_h[i], ci, Sel[i], ks).items():
                        record(g, s, "released", 1, k, pool, v, val)
                # reuse and cross-fitted rules at block depth
                for f, bl in blocks.items():
                    te = [v for v in te_all if f"{g}__{v}" in bl]
                    if not te:
                        continue
                    A = CMP.norm(np.stack([bl[f"{g}__{v}"][0] for v in te]))
                    P = CMP.norm(np.stack([bl[f"{g}__{v}"][1] for v in te]))
                    D_a, D_p, S_a, S_p = 1 - A @ Tm.T, 1 - P @ Tm.T, 1 - A @ Sc.T, 1 - P @ Sc.T
                    for i, v in enumerate(te):
                        reuse, cross = score_rules(D_a[i], D_p[i], S_a[i], S_p[i], idx[v], ks)
                        full_pool_zero &= reuse[pool] == cross[pool]
                        for k in reuse:
                            record(g, s, "reuse", f, k, pool, v, reuse[k])
                            record(g, s, "crossfit", f, k, pool, v, cross[k])
        print(f"seed {seed} done", flush=True)

    per_var = pd.DataFrame([dict(gene=g, split=s, rule=r, f=f, K=k, pool=p, variant=v,
                                 pds=float(np.mean(vals)), n_seed=len(vals))
                            for (g, s, r, f, k, p, v), vals in acc.items()])
    per_var.to_csv(out / "hard_crossfit_per_variant.csv.gz", index=False, float_format="%.8f",
                   compression="gzip")

    rng = np.random.default_rng(PREREG_SEED)
    summary = summarise(per_var, rng)
    summary.to_csv(out / "hard_crossfit_summary.csv", index=False, float_format="%.6f")

    gate = gate_against_committed(per_var, ROOT / COMMITTED)
    gate.update(halves_bit_identical=bool(halves_identical),
                blocks_disjoint=bool(blocks_disjoint),
                full_pool_difference_zero=bool(full_pool_zero))
    gate["passed"] = bool(gate["passed"] and halves_identical and blocks_disjoint
                          and full_pool_zero)

    prim = summary[(summary.f == PRIMARY_F) & (summary.K < summary.pool)]
    outcomes = prim.outcome.tolist()
    verdict = ("MATERIAL" if "material" in outcomes else
               "NOT_MATERIAL" if all(o == "not material" for o in outcomes) else
               "INCONCLUSIVE")
    depth = {}
    for g in sorted(summary.gene.unique()):
        sub = summary[(summary.gene == g) & (summary.K < summary.pool)]
        m2 = float(sub[sub.f == PRIMARY_F].delta.abs().max())
        m4 = float(sub[sub.f == 4].delta.abs().max())
        depth[g] = dict(max_abs_delta_f2=m2, max_abs_delta_f4=m4,
                        non_increasing=bool(m2 <= m4 + DEPTH_TOL))
    decl = {rule: decline(per_var, rule, f, rng)
            for rule, f in (("released", 1), ("reuse", PRIMARY_F), ("crossfit", PRIMARY_F))}

    code = {p: sha256(ROOT / p) for p in (
        "scripts/analysis/hard_competitor_crossfit.py",
        "scripts/analysis/candidate_matched_pds.py",
        "pertresolve/paths.py")}
    code[str(harness_dir / "harness.py")] = sha256(harness_dir / "harness.py")
    result = dict(prereg="docs/PREREG_HARD_COMPETITOR_CROSSFIT_v1.md", formal=formal,
                  genes=genes, n_seed=args.n_seed, fractions=list(FRACTIONS), tau=TAU,
                  gate=gate, verdict=verdict if gate["passed"] else "GATE_FAILED",
                  primary_cells=prim[["gene", "K", "n_var", "delta", "delta_lo", "delta_hi",
                                      "outcome"]].to_dict(orient="records"),
                  depth_qualifier=depth,
                  depth_non_increasing_all=bool(all(d["non_increasing"]
                                                    for d in depth.values())),
                  decline_full_minus_k5=decl, code_sha256=code)
    (out / "summary.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(dict(gate=gate, verdict=result["verdict"], depth=depth), indent=2))
    pd.set_option("display.width", 200)
    print(summary.to_string(index=False))
    return 0 if gate["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
