"""Identification at the matched candidate-set size K = 40, one row per panel configuration.

PREREG_RESOLUTION_PANEL_v3 fixes K = 40 (depth 50, ten candidate draws with seeds 0 to 9, mean
across draws, 10th to 90th percentile as spread) as the size at which identification is compared
across configurations, and rule T2 assigns configurations with fewer than 40 scored perturbations
to the native arm only. This script collects the matched-arm outputs and joins them to the
canonical panel table. Nothing is recomputed.

Sources, both runner outputs with a ``matched_arm.per_draw`` block:

* ``results/resolution_panel_v2/v3/{kcurve,matched40}_<config>.json``, the v3 runs;
* ``results/resolution_calibration_v1/matched40/<config>.json``, the six configurations the v3
  runs did not cover, run with the same runner and parameters during the calibration
  (``docs/PREREG_RESOLUTION_CALIBRATION_v1.md``, cache step).

Every row's native identification fraction is checked against the canonical table, so a source
that scored a different unit set fails the build.

Usage:
    python scripts/analysis/build_identification_k40_table.py --out OUT_DIR
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from pertresolve.paths import reject_repo_results  # noqa: E402

K = 40
PREFIXES = ("kcurve_", "matched40_")
DEFAULT_SOURCES = ("results/resolution_panel_v2/v3", "results/resolution_calibration_v1/matched40")
TABLE = "results/canonical/resolution_panel_v2_table.csv"


def collect(sources: list[Path]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for src in sources:
        for f in sorted(src.glob("*.json")):
            d = json.loads(f.read_text())
            if "matched_arm" not in d:
                continue
            name = d["name"]
            for p in PREFIXES:
                if name.startswith(p):
                    name = name[len(p):]
            draws = [r for r in d["matched_arm"]["per_draw"] if r["k"] == K]
            if not draws:
                continue
            if name in out:
                raise SystemExit(f"{name}: K = {K} found in two sources, {out[name]['source_file']} "
                                 f"and {f.relative_to(ROOT)}")
            v = np.array([r["identifiable_fraction"] for r in draws], dtype=float)
            out[name] = dict(n_perturbations=int(d["n_perturbations"]),
                             native_identifiable=float(d["identifiable_fraction"]),
                             n_draws=len(v), identifiable_k40=float(v.mean()),
                             identifiable_k40_p10=float(np.percentile(v, 10)),
                             identifiable_k40_p90=float(np.percentile(v, 90)),
                             source_file=str(f.relative_to(ROOT)))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True,
                    help="output directory; refused inside the repository's results/ tree")
    a = ap.parse_args(argv)
    out = reject_repo_results(a.out)
    out.mkdir(parents=True, exist_ok=True)

    found = collect([ROOT / s for s in DEFAULT_SOURCES])
    table = pd.read_csv(ROOT / TABLE)
    rows = []
    for _, r in table.iterrows():
        row = dict(dataset=r["dataset"], arm=r["arm"], n=int(r["n"]),
                   demonstration_subsample=bool(r["demonstration_subsample"]),
                   detectable_fraction=float(r["detectable_fraction"]),
                   identifiable_native=float(r["identifiable_fraction"]), k=K)
        hit = found.pop(r["dataset"], None)
        if int(r["n"]) < K:
            if hit is not None:
                raise SystemExit(f"{r['dataset']}: K = {K} output exists for a pool below {K}")
            row.update(k40_status=f"pool below {K} (PREREG v3 rule T2)")
        elif hit is None:
            raise SystemExit(f"{r['dataset']}: no K = {K} output, n = {int(r['n'])}")
        else:
            if hit["n_perturbations"] != int(r["n"]) or not np.isclose(
                    hit["native_identifiable"], float(r["identifiable_fraction"]), rtol=0, atol=1e-12):
                raise SystemExit(f"{r['dataset']}: {hit['source_file']} scored n = "
                                 f"{hit['n_perturbations']}, native {hit['native_identifiable']}; "
                                 f"the canonical table has n = {int(r['n'])}, "
                                 f"native {float(r['identifiable_fraction'])}")
            row.update(k40_status="computed", **{k: hit[k] for k in (
                "n_draws", "identifiable_k40", "identifiable_k40_p10", "identifiable_k40_p90",
                "source_file")})
        rows.append(row)
    if found:
        raise SystemExit(f"K = {K} outputs with no canonical row: {sorted(found)}")
    df = pd.DataFrame(rows)
    df.to_csv(out / "resolution_identification_k40.csv", index=False, float_format="%.10g")
    print(df[["dataset", "n", "identifiable_native", "identifiable_k40", "k40_status"]]
          .to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
