# Canonical results and reproduction index

This directory is the provenance map for the final manuscript PDFs in
[`manuscript/`](../../manuscript/). The final main-text numbering is Figures
1–6; the Supplementary Information contains Supplementary Figures 1–3,
Supplementary Tables 1–7 and Supplementary Notes 1–5. The CSV/JSON files here are committed, frozen numerical outputs; this index
does not recompute, overwrite or hand-edit their numeric values.

Figure, panel and Supplementary numbers in this index follow the final
manuscript. Relative to the previous version, Fig. 2 lost its
differential-expression fidelity panel (former Fig. 2g and 2h are now 2f and
2g), former Fig. 5d and 5e moved to Supplementary Fig. 3a and 3b (former 5f is
now 5d), Fig. 6 lost its sampling-depth projection panel (former Fig. 6f and 6g
are now 6e and 6f), and the Supplementary Tables and Notes were renumbered in
order of first citation. File and script names keep their original numbers;
for example, `released_model_table3_summary.csv` backs Supplementary Table 2.
Rows for items that are no longer reported in the manuscript are retained for
provenance.

## Reading the artifacts

Some committed panel artifacts preserve historical column names because their
values are frozen. In those files, `detectable_fraction`,
`identifiable_fraction` and `replicate_ceiling` should be read as the separately
reported detection, identification and split-half reproducibility-reference
axes. A historical `verdict` column is not the public resolution API and must
not be used to reconstruct a forced ladder. The current generator emits the
independent names `detection_fraction`, `identification_fraction`,
`split_half_reproducibility_reference` and `model_ranking_p_correct_order`.

The split-half quantity is an empirical reproducibility reference, not a hard
ceiling or bound. A value above 0.65 alone does not establish benchmarkability;
model-ranking resolution is a separate empirical output. Detection is measured
against the reference condition and identification against nearby candidates;
neither is treated here as a logical prerequisite for the other.

Status labels in the index mean:

- **confirmed**: the artifact and generator are explicitly tied by the script
  contract or a committed provenance check;
- **static**: a final PDF asset exists, but its rendering source is not part
  of the public software repository;
- **mapping unconfirmed**: no public generator-to-panel provenance has been
  confirmed. The mapping is intentionally not inferred from a suggestive filename.

All commands below write to scratch directories. Set the external input root
explicitly when a command needs the large processed arrays:

```bash
export PERTRESOLVE_DATA=/absolute/path/to/processed-pertresolve-workspace
```

The generators reject output paths inside the committed `results/` tree.

The final manuscript contains Figures 1–6 and Supplementary Figures 1–3.
This index records the public numerical artifacts and confirmed generator
mappings behind those figures; it does not infer panel provenance where that
mapping has not been established. The public repository also ships
`assets/fig1.pdf` as the static overview used by the README. Final journal
figure-layout sources are not included.

## Figure/panel → table → generator → input → command

| Figure/panel | Table or artifact | Generator | Required input | Reproduction command | Status |
| --- | --- | --- | --- | --- | --- |
| Fig. 1a–g | `assets/fig1.pdf` | Static manuscript asset | Final static Figure 1 PDF | No public rendering command; open `assets/fig1.pdf` | static |
| Fig. 2a | Final static `fig2.pdf` is present in the manuscript build; no panel-specific table confirmed | — | — | — | static; data mapping unconfirmed |
| Fig. 2b | `results/pearson_delta_bootstrap_summary.csv` | No public generator confirmed | Per-variant Pearson-δ for the 18 feature-based predictors and two references | none | final manuscript panel; table confirmed |
| Fig. 2c | `results/canonical/definitive_summary.csv` | `scripts/analysis/regenerate_canonical_pds.py` | Same as Fig. 2b | Same command as Fig. 2b | final manuscript panel; panel→table mapping unconfirmed |
| Fig. 2d | `results/reviewer_controls/residual_decomp_measurement.csv` | `results/reviewer_controls/residual_decomp.py` | Processed allele arrays and canonical benchmark inputs | `python results/reviewer_controls/residual_decomp.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-residual-decomp` | final manuscript panel; table generator confirmed |
| Fig. 2e | `results/canonical/residual_axis_models.csv`, `residual_axis_per_gene.csv`, `residual_axis_ceiling.csv` | `scripts/analysis/residual_axis.py` | Processed allele arrays and prediction archive | `python scripts/analysis/residual_axis.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-residual` | final manuscript panel; table generator confirmed |
| Fig. 2f | `results/canonical/released_model_table3_summary.csv` | `scripts/analysis/released_model_table3_summary.py` | Committed `unified_results5.csv` and `definitive_summary.csv` | `python scripts/analysis/released_model_table3_summary.py --check` | confirmed |
| Fig. 2g | `fig2_topk_summary.csv`, `fig2_topk_per_query.csv` | `scripts/analysis/fig2_topk.py` after `train_only_grid.py --dump-rank-counts` | Per-seed rank counts, canonical PDS table | `python scripts/analysis/fig2_topk.py --counts /tmp/pertresolve-grid/per_seed_rank_counts_trainonly.csv.gz --pds results/canonical/per_seed_variant_pds.csv.gz --out /tmp/pertresolve-topk` | final manuscript panel; table generator confirmed |
| Former Fig. 2f (differential-expression fidelity) | No panel-specific table confirmed | — | — | — | panel no longer reported in the manuscript; retained for provenance (differential-expression agreement is now described in Supplementary Note 1); data mapping unconfirmed |
| Fig. 3a | Final static PDF is present in the manuscript build; no numeric table confirmed | — | Final manuscript figure asset | — | static; rendering source not public |
| Fig. 3b | `oracle_ceiling.csv` and `definitive_summary.csv` | `oracle_ceiling.py` plus canonical model scorer | Processed arrays, predictions, benchmark manifest | `python scripts/analysis/oracle_ceiling.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-oracle`; then the Fig. 2b command | final manuscript panel; panel→table assembly unconfirmed |
| Fig. 3c | Final static `fig3.pdf` is present in the manuscript build; no panel-specific table confirmed | — | — | — | static; data mapping unconfirmed |
| Fig. 3d | `results/canonical/pairwise_resolvability.csv` | `scripts/analysis/pairwise_resolvability.py` | Processed allele arrays and `pertresolve_bench.csv` | `python scripts/analysis/pairwise_resolvability.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-pairs` | final manuscript panel; table generator confirmed |
| Fig. 3e | `results/candidate_and_power/resolved_pair_accuracy.csv` | `scripts/analysis/resolved_pair_accuracy.py` | Processed allele arrays and prediction archive | `python scripts/analysis/resolved_pair_accuracy.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-pair-accuracy` | final manuscript panel; table generator confirmed |
| Fig. 3f | `results/canonical/split_half_topk.csv`, `split_half_topk_per_variant.csv` | `scripts/analysis/split_half_topk.py` | Processed allele arrays and canonical per-variant reference | `python scripts/analysis/split_half_topk.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-topk-reference` | final manuscript panel; table generator confirmed |
| Fig. 3g | Final static `fig3.pdf` is present in the manuscript build; no panel-specific table confirmed | — | — | — | static; data mapping unconfirmed |
| Fig. 4a | Final static `fig4.pdf` is present in the manuscript build; no numeric table confirmed | — | Final manuscript figure asset | — | static; data mapping unconfirmed |
| Fig. 4b | `results/canonical/fig4b_selfnull_dist.csv` | No single public panel generator confirmed | Native-depth window outputs | — | final manuscript panel; panel provenance unconfirmed |
| Fig. 4c–d | `results/canonical/canonical_numbers.json`, `unrankable_canonical.json` | No single public panel generator confirmed | Native-depth window and native-depth eligibility summaries | — | final manuscript panel; data mapping unconfirmed |
| Fig. 4e | `results/canonical/resolution_sweep.csv` | `scripts/analysis/resolution_sweep.py` | Processed allele arrays and controlled-geometry inputs | `python scripts/analysis/resolution_sweep.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-sweep` | final manuscript panel; table generator confirmed |
| Fig. 4f | `results/canonical/metric_family_floor.csv` | `scripts/analysis/metric_floor.py` | Processed allele arrays | `python scripts/analysis/metric_floor.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-metric-floor` | final manuscript panel; table generator confirmed |
| Fig. 5a–d; Supplementary Fig. 3a–b | `results/canonical/resolution_panel_v2_table.csv` | `scripts/analysis/build_resolution_panel_table.py` | Panel JSON runs plus v1 `resolution_panel.csv` | `python scripts/analysis/build_resolution_panel_table.py --panel results/resolution_panel_v2 --v1 results/canonical/resolution_panel.csv --out /tmp/pertresolve-panel-table` | final manuscript panel; aggregation confirmed |
| Fig. 5b, 5c; Supplementary Fig. 3b (95% intervals, plate-matched fractions, per-perturbation reportability) | `results/canonical/resolution_detection_intervals.csv` | `scripts/analysis/build_detection_intervals_table.py` | Committed `resolution_panel_v2_table.csv`, `results/resolution_calibration_v1/calibration_summary.json` and `results/resolution_calibration_v1/plate_matched/summary.json` | `python scripts/analysis/build_detection_intervals_table.py --out /tmp/pertresolve-detection-intervals` | final manuscript panel; rebuilds byte-identical from this checkout |
| Fig. 5d; Supplementary Table 4, 40-candidate column | `results/canonical/resolution_identification_k40.csv` | `scripts/analysis/build_identification_k40_table.py` | Committed `results/resolution_panel_v2/v3/` and `results/resolution_calibration_v1/matched40/` runner outputs | `python scripts/analysis/build_identification_k40_table.py --out /tmp/pertresolve-k40` | final manuscript panel; rebuilds byte-identical from this checkout |
| Results depth example (GSE306429 CD34) and Methods, plate-matched detection and plate-centred identification | `results/resolution_calibration_v1/plate_matched/`, `results/resolution_calibration_v1/plate_centred_id/` | `scripts/analysis/resolution_plate_matched.py`, `scripts/analysis/resolution_plate_centred_id.py` | Calibration caches from `scripts/analysis/resolution_cache.py` (not redistributed) | See each script's usage block | result of record; not rerun from this checkout |
| Fig. 6a | No panel-specific table confirmed; design schematic | — | — | — | mapping unconfirmed |
| Fig. 6b | `results/fig6_derived/prospective_auc.csv` | No public generator-to-panel mapping confirmed | Pilot/evaluation derived tables | — | final manuscript panel; data mapping unconfirmed |
| Fig. 6c | `results/candidate_and_power/candidate_matched_summary.csv` | `scripts/analysis/candidate_matched_pds.py` | Processed allele arrays and prediction archive | `python scripts/analysis/candidate_matched_pds.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-candidate-pool` | final manuscript panel; table generator confirmed |
| Fig. 6d | `results/canonical/resolution_sweep.csv` | `scripts/analysis/resolution_sweep.py` | Controlled geometries and measured gene-by-depth inputs | See Fig. 4e command | final manuscript panel; table generator confirmed |
| Fig. 6e | `results/fig6_derived/depthmatch_summary.csv`, `depthmatch_paired.csv` | No public generator-to-panel mapping confirmed | Depth-matched atlas tables | — | final manuscript panel; data mapping unconfirmed |
| Fig. 6f | `results/candidate_and_power/benchmark_power.csv` | `scripts/analysis/benchmark_power.py` | Processed allele arrays and controlled predictor inputs | `python scripts/analysis/benchmark_power.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-power` | final manuscript panel; table generator confirmed |
| Former Fig. 6e (sampling-depth projection) | `results/canonical/resolution_law.json`, `resolution_law_prescriptions.csv` | `scripts/analysis/resolution_law.py` | Scratch `resolution_sweep.csv` | `python scripts/analysis/resolution_law.py --sweep /tmp/pertresolve-sweep/resolution_sweep.csv --out /tmp/pertresolve-resolution-law` | no longer reported in the manuscript; retained for provenance; table generator confirmed |
| Supplementary Fig. 1 | `results/rankability_sensitivity.csv` | No public generator confirmed | Native-depth detection under five criteria for seven datasets | none | table confirmed; column `unrankable_frac` is the complement of the detection-eligible fraction |
| Supplementary Fig. 2 | `results/canonical/resolution_panel_v2_sensitivity.csv` | `scripts/analysis/build_resolution_panel_table.py` | Panel JSON runs | See Fig. 5 command | cell-cap, reduction-path, feature-width and seed branches confirmed; representation branch not in a committed table |
| Supplementary Table 1 | Eligibility screen of assessed allele-resolved studies, tabulated in the Supplementary Information | none | Public accessions listed in the table | none | static SI table; no data table |
| Supplementary Table 2 | `results/canonical/released_model_table3_summary.csv` | `scripts/analysis/released_model_table3_summary.py` | Committed evaluation table and canonical PDS summary | `python scripts/analysis/released_model_table3_summary.py --check` | confirmed |
| Supplementary Table 3 | `results/canonical/oracle_ceiling.csv` plus model summaries | No single public table generator confirmed | Allele-resolved measurement and prediction summaries | — | mapping unconfirmed |
| Supplementary Table 4 | `results/canonical/resolution_panel_v2_table.csv` | `scripts/analysis/build_resolution_panel_table.py` | Panel JSON runs and v1 table | See Fig. 5 command | confirmed aggregation; table-to-PDF assembly pending |
| Supplementary Table 5 | `results/hard_competitor_crossfit_v1/hard_crossfit_summary.csv` | `scripts/analysis/hard_competitor_crossfit.py` | Processed allele arrays and prediction archive | `python scripts/analysis/hard_competitor_crossfit.py --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-crossfit` | result of record; not rerun from this checkout |
| Supplementary Table 6 | `data/pertresolve_bench.csv`, `data/hotspot_external_definition.txt` | No public table generator confirmed | Benchmark metadata and external annotation definition | — | mapping unconfirmed |
| Supplementary Table 7 | `configs/`, public API defaults and manuscript protocol | No public table generator confirmed | Configuration and fixed protocol definitions | — | mapping unconfirmed |
| Supplementary Data 1 | `manuscript/supplementary_data_1_datasets.xlsx` | `scripts/make_dataset_table.py` | Committed metadata and result-file membership checks | `python scripts/make_dataset_table.py --out /tmp/supplementary_data_1_datasets.xlsx` | workbook generator confirmed |

“Panel rendering pending” means the numeric artifact is traceable but the final
plotting source is not included. The public checkout intentionally does not
claim that the plot itself can be regenerated until that source bundle is
released.

## Primary artifact notes

- `definitive_summary.csv` is the primary multi-seed PDS summary. Its PDS and
  Pearson-related companion analyses use the paper's distinct held-out
  variant units and are not replaced by the generic resolution API.
- `oracle_ceiling.csv` is a historical filename for the split-half empirical
  reproducibility reference. It is not a perfect-score target and must not be
  interpreted as a universal upper limit.
- `controlled_recovery.csv` uses the generic controlled predictor family. Its
  `ceiling_pds` column is retained as a within-depth reference for that
  construction; it is not the paper's observed `ΔPDS` between model families.
- `resolution_panel_v2_table.csv` and the v1 panel artifacts preserve frozen
  legacy display fields. The independent public API and current aggregation
  generator are the semantic authority for new use.
- scVIDR, a response-informed control in the previous manuscript version, is
  no longer reported in the manuscript; retained for provenance. Its rows
  remain in the committed tables, including `definitive_summary.csv`,
  `released_model_table3_summary.csv`, `fig2_topk_summary.csv`,
  `fig2_topk_per_query.csv`, `residual_axis_models.csv`,
  `residual_axis_per_gene.csv`,
  `results/candidate_and_power/candidate_matched_summary.csv` and
  `results/candidate_and_power/resolved_pair_accuracy.csv`.

The public repository is intended to reproduce the numerical analyses and
expose their provenance. Final journal figure-layout sources are not included;
the static Figure 1 asset used by the README is available at
[`assets/fig1.pdf`](../../assets/fig1.pdf).
