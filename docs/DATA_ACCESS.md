# Data access and exclusions

No public accession or participant-level release has been established. Contact the study team for consent-compatible access. A GitHub clone is not sufficient for a raw-data rerun.

Required controlled inputs include original integer counts and cell identity mappings, the final RNA-only annotations, patient metadata with age/sex/diagnosis/inflammation/exposure, per-patient population counts, paired raw/corrected expression arrays and pseudobulks, and source SCVI_50 embeddings plus capture identifiers for S1. Sample-level folds and predictions are not distributed here.

Repository figures include the approved deidentified patient-point and embedding visualizations. They do not supply individual clinical records or cell-barcode mappings. Aggregate tables contain cohort sizes and summary statistics. No upload of restricted records is authorized by this package.

Canonical clinical definitions use fecal calprotectin >150 µg/g plus symptoms (UC partial Mayo ≥2, CD HBI ≥5). Individual values, the exact noninflamed assignment rule and collection timing were unavailable in the computational record. Preserve those limitations. Capture adjustment is omitted from the interaction models. S1 Harmony uses capture Batch for visualization only.

External priors are listed in `provenance/Frozen_resource_identifiers.csv`; hashes identify exact versions but do not grant redistribution rights. Do not substitute a current resource silently.
