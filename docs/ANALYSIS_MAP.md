# Analysis map

All code paths below are relative to `analysis/original_workspace/`.

| Branch | Entry point / location | Evidence |
|---|---|---|
| Native MultiNicheNet | `native_updated_annotations_20261019/scripts/run_native.R`, `run_memory_reduced.R`, `prepare_counts.R` | Gene/activity/target joint evidence, not pair-level FDR |
| Direct UC inflammation, anti-TNF, vedolizumab | `run_direct_patient_scores_20261021.py` | Primary full-family BH by space/comparison/layer |
| Other five direct contrasts | `run_additional_direct_scores_20261021.py` | Same primary framework |
| Native-selected receiver analyses | `updated_downstream_BH_20261020/scripts/` | Selected candidate universe, separate downstream families |
| Supervised/unsupervised models | `run_direct_interactome_ml_20261021.py` | Training-fold features, nested prediction, exploratory clustering |
| Complete-family therapy receiver models | `run_therapy_downstream_20261023.py` | Primary complete molecular families |
| Three-ratio receiver models | `run_three_ratio_downstream_20261023.py` | Secondary |
| External biological panel | `targeted_biologic_panel_BH_20261021/run_analysis.py` | Post hoc secondary, no new corrected discoveries |
| Cohort SCVI–Harmony UMAP | `run_scvi_harmony_umap_20261024.R` | Visualization only |

The current manuscript excludes the later rejected incremental and conditional-control analyses. Historical modeling retained in manuscript background is not promoted to current primary evidence by inclusion of any dependency name in original scripts.
