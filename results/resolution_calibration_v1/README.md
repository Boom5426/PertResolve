# resolution_calibration_v1

Outputs promoted from the compute workspace
(`<external-data-root>/NUS/VCCompass/resolution_calibration_v1/`) so that the manuscript numbers
built on them trace to tracked files. Nothing here is recomputed locally.

Provenance in this public copy. The analyses ran in the development repository before its
package was renamed from `alleleperturb` to `pertresolve`, so the code hashes recorded below and
inside the JSON files refer to those pre-rename sources, not to the scripts in this checkout. The
`docs/` pre-registrations and result documents cited here belong to that repository and are not
part of this release. In the six `matched40/` files the server data root is replaced by
`<external-data-root>`; every other file is byte-identical to the result of record, so the
sha256 values below hold.

| Path | What it is | Pre-registration | Result document |
|---|---|---|---|
| `calibration_summary.json` | the calibration's result of record, server `out/summary.json`, sha256 `e9b95892...` | `docs/PREREG_RESOLUTION_CALIBRATION_v1.md` | `docs/RESULT_RESOLUTION_CALIBRATION_v1.md` |
| `matched40/` | runner outputs (`--matched-k 40 --draws 10`) for the six configurations the v3 runs did not cover: `vcc_training`, `xatlas_hct116`, `xatlas_hek293t`, `parse10m_Donor1`, `parse10m_Donor5`, `parse10m_Donor12`; server `runner_out/` | `docs/PREREG_RESOLUTION_PANEL_v3.md` (parameters), run during the calibration cache step | `docs/RESULT_RESOLUTION_CALIBRATION_v1.md`, K40 completion |
| `plate_matched/` | plate-matched detection, server `out/plate_matched/`; `summary.json` sha256 `bf880ec8...` | `docs/PREREG_RESOLUTION_PLATE_MATCHED_v1.md` | `docs/RESULT_RESOLUTION_PLATE_MATCHED_v1.md` |
| `plate_centred_id/` | identification on plate-centred profiles (rules C and C*), full configurations (`full/`) and depth sweeps (`depth/`), server `out/plate_centred_id/`; `summary.json` sha256 `0fc9cba1...`; `summary_rev2_superseded.json` kept for the record; code and gate-reference hashes in `PROVENANCE_code_sha256.txt` | `docs/PREREG_RESOLUTION_PLATE_CENTRED_ID_v1.md` | `docs/RESULT_RESOLUTION_PLATE_CENTRED_ID_v1.md` |

Derived canonical tables:

- `results/canonical/resolution_identification_k40.csv`, from
  `scripts/analysis/build_identification_k40_table.py` (reads `matched40/` and
  `results/resolution_panel_v2/v3/`).
- `results/canonical/resolution_detection_intervals.csv`, from
  `scripts/analysis/build_detection_intervals_table.py` (reads `calibration_summary.json`).
