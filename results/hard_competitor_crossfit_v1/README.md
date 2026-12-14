# hard_competitor_crossfit_v1

Outputs promoted from the compute workspace
(`<external-data-root>/NUS/VCCompass/hard_competitor_crossfit_v1/out/`). Nothing here is
recomputed locally. They back Supplementary Table 5 and the cross-fitted values in the
candidate-set paragraph and Methods of the manuscript.

Pre-registration: `docs/PREREG_HARD_COMPETITOR_CROSSFIT_v1.md`. Result document:
`docs/RESULT_HARD_COMPETITOR_CROSSFIT_v1.md`. Code: `scripts/analysis/hard_competitor_crossfit.py`.

Provenance in this public copy. The run used the development repository before its package was
renamed from `alleleperturb` to `pertresolve`, so the hashes in `code_sha256.txt` and in
`summary.json` refer to those pre-rename sources, not to the scripts in this checkout. The
`docs/` files cited above belong to that repository and are not part of this release. In
`summary.json` one code-hash key carried the server data root, which is replaced here by
`<external-data-root>`; that is the only difference from the result of record.

| File | What it is |
|---|---|
| `summary.json` | result of record (sha256 `11925a09ee97320ec423fef4a2dff85dae79d6b1f74c39b5486bf49f07e4d55b` before the path replacement, `91d0707afa1a8c6b1a4f9b22baf8123c3c89d24c69c44d22e1d3e6fccacb0649` for this copy): gate, verdict, primary cells, depth qualifier, full-pool-to-K = 5 declines, code hashes |
| `hard_crossfit_summary.csv` | per gene, block depth `f` (2 primary, 4 secondary) and `K`: reuse and cross-fitted PDS, their paired difference with a 95% variant bootstrap interval, and the prespecified outcome |
| `hard_crossfit_per_variant.csv.gz` | per gene, split, rule (`released` at the released depth, `reuse`, `crossfit`), `f`, `K` and variant: PDS averaged over 15 seeds |
| `run.log` | the run's log |
| `code_sha256.txt` | sha256 of the pre-registration, script, reused modules and test at launch |

`rule = released` rows reproduce the committed nearest-competitor rows of
`results/candidate_and_power/candidate_matched_pds.csv.gz` to file precision (the gate).
