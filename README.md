# Circulating interactome remodeling in inflammatory bowel disease

Gubatan Lab analysis and figure repository for **Systems immunology reveals cellular and molecular remodeling of the circulating interactome in inflammatory bowel disease**.

Jorge Canas and Yuxi Zhou contributed equally. John Gubatan is the senior author.

## Manuscript review · 15 December 2026

[Browse the revised figures, legends and plotting code](review/mechanistic-figures-2026-12-15/) or [open the 18-page PDF](review/mechanistic-figures-2026-12-15/IBD_Interactome_Mechanistic_Figures.pdf). The review package is separate from the frozen analysis release. Run `python scripts/verify_review.py` to check its files and compare all 16 primary direct families with Tables S3 and S4.

## Original release
Private preparation version, 25 October 2026. This snapshot follows the canonical manuscript and narrative-ordered supplementary tables. The subsequent prose preview and rejected incremental analyses are not canonical and are excluded. No DOI, accession, validated biomarker or public data release is claimed.

## Study and evidence
The cohort comprises 634,360 single-cell peripheral blood transcriptomes from 244 participants: 87 UC, 127 CD and 30 non-IBD controls. Cell–cell route scores and sender–receiver-specific ligand–receptor contexts are analyzed separately. Primary direct tests use full-family BH within comparison and space. Native joint prioritization is not interaction-level FDR. Three-ratio downstream models and externally defined targeted-panel BH are secondary. Therapy comparisons describe inflammation during biologic exposure. Clusters are not validated endotypes.

## Contents
- `figures/`: six main and eleven supplementary canonical figures, each as PDF, SVG and PNG, plus current legends.
- `tables/supplementary/`: fourteen narrative-ordered tables and legends.
- `results/aggregate/`: selected aggregate canonical outputs, without participant rows.
- `analysis/original_workspace/`: original scientific implementations and figure-production provenance.
- `provenance/`: analysis registries, resource hashes, table crosswalk and immutable asset checksums.
- `environments/`: recorded software versions and R sessions. These are provenance records, not tested dependency lockfiles.

## Quick verification
Requires Python 3.10 or later, standard library only:

```sh
python scripts/verify_release.py
python scripts/build_gallery.py
```

Open `figures/gallery.html` locally to browse the figures. These commands verify frozen outputs and build the gallery. They do not rerun statistical models.

## Reproduction
Read [Reproduction](docs/REPRODUCTION.md), [Analysis map](docs/ANALYSIS_MAP.md), [Data access](docs/DATA_ACCESS.md) and [Figure map](docs/FIGURE_MAP.md).

The original scripts retain historical workspace paths and multi-stage dependencies. Full statistical and exact figure regeneration require controlled participant inputs, frozen reference resources and intermediate figure assets that are not included here. The repository is not represented as an independently executed end-to-end pipeline. A workspace staging helper preserves the expected code layout without copying participant data or executing analyses.

## Data, reuse and contact
Participant-level matrices, barcodes, clinical records, Seurat objects and credentials are excluded. Original source-data archives retain their identifiers. Historical tables archived outside the submission are not included. Large third-party resources must be obtained under their own terms and matched to the recorded hashes.

No open-source license has been selected for this private preparation. Do not infer reuse permissions for code, figures or third-party resources. Contact John Gubatan at gubatan.johnmark@mayo.edu for study and access questions. Public release requires a documented access route and author approval.
