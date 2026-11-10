"""95% intervals for every panel detection fraction, one row per configuration.

The released detection fraction of a configuration carries two sources of uncertainty:

* which perturbations the screen happens to contain, a binomial quantity on ``n`` units, given
  by a Wilson interval;
* which cells the eight random partitions happened to draw, measured by the calibration's
  reproducibility arm as the standard deviation of the fraction across five independent seed
  streams (``docs/PREREG_RESOLUTION_CALIBRATION_v1.md``, arm REPRO; base seeds 0, 10,000,
  20,000, 30,000 and 40,000, the first being the released run).

The two are combined by widening each side of the Wilson interval in quadrature with
``1.96 * sd_mc`` and clipping to [0, 1]. The two demonstration subsamples were not part of the
calibration, so they carry the Wilson interval alone and say so in ``interval_basis``.

``kappa_detection`` is the mean Cohen's kappa of the per-perturbation detection calls across the
five streams, and ``unit_calls_reportable`` marks the configurations whose per-perturbation calls
meet the prespecified kappa of at least 0.6. Elsewhere only the configuration-level fraction is
interpreted. The demonstration subsamples have neither. Kappa is 0 by construction when one
stream calls every unit the same way (``gse306429_A549`` at 1.000 and ``frangieh_protein_IFNg`` at
0.000 in the released stream), since chance agreement then equals observed agreement; both stay
not reportable, which is the conservative reading.

For the ten configurations with a recorded plate or batch grouping, the table also carries the
plate-matched detection fraction ``f_M`` of ``docs/PREREG_RESOLUTION_PLATE_MATCHED_v1.md``, its
Wilson interval on the units evaluable under plate matching, and the prespecified outcome. Other
rows leave those columns empty: no plate grouping was recorded for them, which is not evidence
that they have no plate structure.

Nothing is recomputed: the fractions come from the canonical panel table and the standard
deviations from ``results/resolution_calibration_v1/calibration_summary.json`` (sha256
e9b95892..., the calibration's result of record), and the plate-matched fractions from
``results/resolution_calibration_v1/plate_matched/summary.json`` (sha256 bf880ec8...).

Usage:
    python scripts/analysis/build_detection_intervals_table.py --out OUT_DIR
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

from pertresolve.paths import reject_repo_results  # noqa: E402

TABLE = "results/canonical/resolution_panel_v2_table.csv"
CALIBRATION = "results/resolution_calibration_v1/calibration_summary.json"
CALIBRATION_SHA256 = "e9b95892338ca120b0e982e3c8cd461e46f6de44910506e1eafb6f8895d62d2c"
PLATE = "results/resolution_calibration_v1/plate_matched/summary.json"
PLATE_SHA256 = "bf880ec8bc0dc99d82576e173f36c9204fed203d85416d3f2db9401d98817299"
Z = 1.959963984540054
# Prespecified in the calibration (arm REPRO): per-perturbation calls are reported only where
# their mean Cohen's kappa across the five seed streams is at least this value.
KAPPA_REPORTABLE = 0.6


def wilson(k: float, n: int) -> tuple[float, float]:
    p = k / n
    denom = 1 + Z * Z / n
    centre = (p + Z * Z / (2 * n)) / denom
    half = Z * np.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / denom
    lo = 0.0 if p <= 0.0 else max(0.0, centre - half)
    hi = 1.0 if p >= 1.0 else min(1.0, centre + half)
    return float(lo), float(hi)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True,
                    help="output directory; refused inside the repository's results/ tree")
    a = ap.parse_args(argv)
    out = reject_repo_results(a.out)
    out.mkdir(parents=True, exist_ok=True)

    raw = (ROOT / CALIBRATION).read_bytes()
    if hashlib.sha256(raw).hexdigest() != CALIBRATION_SHA256:
        raise SystemExit(f"{CALIBRATION} is not the calibration's result of record")
    repro = json.loads(raw)["REPRO"]
    raw = (ROOT / PLATE).read_bytes()
    if hashlib.sha256(raw).hexdigest() != PLATE_SHA256:
        raise SystemExit(f"{PLATE} is not the plate-matched result of record")
    plate = json.loads(raw)["matched"]
    table = pd.read_csv(ROOT / TABLE)

    rows = []
    for _, r in table.iterrows():
        n, f = int(r["n"]), float(r["detectable_fraction"])
        k = f * n
        if abs(k - round(k)) > 1e-6:
            raise SystemExit(f"{r['dataset']}: {f} x {n} is not a whole number of perturbations")
        w_lo, w_hi = wilson(round(k), n)
        demo = bool(r["demonstration_subsample"])
        entry = repro.get(r["dataset"])
        if entry is None and not demo:
            raise SystemExit(f"{r['dataset']}: no reproducibility entry in the calibration")
        if entry is not None and demo:
            raise SystemExit(f"{r['dataset']}: a demonstration subsample has a calibration entry")
        sd = float(entry["sd_detectable"]) if entry is not None else float("nan")
        if np.isnan(sd):
            lo, hi, basis = w_lo, w_hi, "Wilson only (not in the calibration)"
        else:
            lo = max(0.0, f - float(np.hypot(f - w_lo, Z * sd)))
            hi = min(1.0, f + float(np.hypot(w_hi - f, Z * sd)))
            basis = "Wilson widened in quadrature by 1.96 x MC sd (5 streams)"
        kappa = float(entry["mean_kappa_detection"]) if entry is not None else float("nan")
        reportable = bool(entry["per_unit_lists_reportable_detection"]) if entry is not None else False
        if entry is not None and reportable != (kappa >= KAPPA_REPORTABLE):
            raise SystemExit(f"{r['dataset']}: the calibration's reportability flag disagrees with "
                             f"kappa {kappa:.3f} against the prespecified {KAPPA_REPORTABLE}")
        row = dict(dataset=r["dataset"], resource=r["resource"], n=n,
                   demonstration_subsample=demo, detectable_fraction=f,
                   wilson_lo=w_lo, wilson_hi=w_hi, mc_sd=sd, lo95=lo, hi95=hi,
                   interval_basis=basis, kappa_detection=kappa,
                   unit_calls_reportable=reportable, plate_grouping=False)
        m = plate.pop(r["dataset"], None)
        if m is not None:
            if int(m["n_units"]) != n or not np.isclose(m["released_fraction_all"], f,
                                                           rtol=0, atol=1e-12):
                raise SystemExit(f"{r['dataset']}: the plate-matched run scored a different "
                                 "unit set from the canonical table")
            row.update(plate_grouping=True, plate_primary=bool(m["primary"]),
                       matched_fraction=float(m["matched_fraction"]),
                       matched_lo95=float(m["matched_wilson95"][0]),
                       matched_hi95=float(m["matched_wilson95"][1]),
                       matched_n_evaluable=n - int(m["n_not_evaluable"]),
                       plate_outcome=m["outcome"])
        rows.append(row)
    if plate:
        raise SystemExit(f"plate-matched configurations with no canonical row: {sorted(plate)}")
    df = pd.DataFrame(rows)
    df.to_csv(out / "resolution_detection_intervals.csv", index=False, float_format="%.10g")
    print(df[["dataset", "n", "detectable_fraction", "mc_sd", "lo95", "hi95",
              "matched_fraction", "matched_lo95", "matched_hi95"]]
          .to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
