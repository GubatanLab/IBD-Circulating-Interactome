# Circulating interactome figures for manuscript review

15 December 2026 · Gubatan Lab · review copy

[View the combined PDF](IBD_Interactome_Mechanistic_Figures.pdf) · [Main legends](legends/main.txt) · [Supplementary legends](legends/supplementary.txt) · [Checked families](Checked_families.csv) · [Code](rendering/)

This set uses the saved analyses from [the October snapshot](https://github.com/GubatanLab/IBD-Circulating-Interactome/tree/5128e7a645ae02aa8aff5f18d0ead7611b3e828b). The original release remains intact. No model, eligibility rule or test family changed. The Word drafts, internal source archives and participant-level data files are excluded. Plotted points show de-identified patient distributions and residuals. Keep this review set private pending clearance.

The main biological comparison in active UC illustrates why resolution matters. Three monocyte S100 contexts passed BH while their 231-component cell-pair score did not (q = 0.983). The four therapy comparisons use active versus inactive inflammation during exposure. The estimates describe contemporaneous differences. The pooled cohort reuses the same participants. Full-family BH is primary within each declared family. The three-ratio adjustment and targeted panels are secondary. Receiver associations and curated links generate hypotheses. Prediction gains use conditional intervals.

| Figure | Artwork | Full legend heading |
|---|---|---|
| [Abstract](figures/GA.pdf) | [Preview](preview/GA.png) | [Editable SVG](Graphical_abstract_editable.svg) · [TIFF](Graphical_abstract_300dpi.tif) |
| [1](figures/1.pdf) | [Preview](preview/1.png) | UC and CD share higher B-to-T and lower monocyte-to-NK interaction scores relative to controls |
| [2](figures/2.pdf) | [Preview](preview/2.png) | Shared molecular signatures in UC and CD implicate glycan recognition and chemokine recruitment |
| [3](figures/3.pdf) | [Preview](preview/3.png) | Active Crohn’s disease is associated with higher myeloid–lymphocyte interaction scores |
| [4](figures/4.pdf) | [Preview](preview/4.png) | Active UC implicates monocyte S100 sensing, while active CD implicates cytokine support and recruitment |
| [5](figures/5.pdf) | [Preview](preview/5.png) | Biologic non-response is associated with molecular signatures of recruitment, regulation and adhesion |
| [6](figures/6.pdf) | [Preview](preview/6.png) | HMGB1–CXCR4 scores covary with FOXO transcription factor footprints in the pooled biologic cohort |
| [S1](figures/S1.pdf) | [Preview](preview/S1.png) | Circulating immune populations and interactome coverage across IBD states |
| [S2](figures/S2.pdf) | [Preview](preview/S2.png) | Cellular interaction remodeling across diagnosis, inflammation and biologic therapy |
| [S3](figures/S3.pdf) | [Preview](preview/S3.png) | Myeloid–lymphocyte interaction scores covary with transcriptional and RNA-processing programs |
| [S4](figures/S4.pdf) | [Preview](preview/S4.png) | Molecular interaction scores associate with distinct receiver transcriptional programs |
| [S5](figures/S5.pdf) | [Preview](preview/S5.png) | Recognition, adhesion and inflammatory sensing across the molecular interactome |
| [S6](figures/S6.pdf) | [Preview](preview/S6.png) | Cellular interaction profiles improve discrimination of Crohn’s disease from controls beyond demographics and immune composition |
| [S7](figures/S7.pdf) | [Preview](preview/S7.png) | Molecular interaction profiles improve discrimination of UC and CD from controls beyond demographics and immune composition |
| [S8](figures/S8.pdf) | [Preview](preview/S8.png) | Shared and treatment-associated molecular signatures of biologic non-response |
| [S9](figures/S9.pdf) | [Preview](preview/S9.png) | Targeted APC–lymphocyte analysis retains all 11 primary discoveries within the cellular panel |
| [S10](figures/S10.pdf) | [Preview](preview/S10.png) | Targeted cytokine analysis retains 33 of 34 primary discoveries within the molecular panel |
| [S11](figures/S11.pdf) | [Preview](preview/S11.png) | Elevated cellular interaction scores accompany ustekinumab non-response |

## Reproduction

Run python scripts/verify_release.py and python scripts/verify_review.py from the repository root. These checks need only the Python standard library. They compare stored checksums, identifiers and aggregate counts. They do not run inference. For offline browsing, open Gallery.html in the dated folder.

To regenerate the figures on an authorized analysis workstation, set IBD_FIGURE_INPUTS to the controlled study root containing the directories enumerated by rendering/source.py and integrated_heatmap_main_figures_20261022/source_data. Make Arial and Arial Bold available as arial.ttf and arialbd.ttf through IBD_ARIAL_DIR. Install Poppler with pdftoppm on PATH. In a separate Python environment, change to rendering and run

    python -m pip install -r requirements.txt
    python render.py

Regeneration writes to rendering/output and rendering/review. The plotting code checks stored source values for the 16 primary direct families, paired support, direction and selected example statistics. Timestamps and font environments can change binary hashes of regenerated files. The individual legend texts are manuscript exports. SHA256.json covers the distributed review files except itself.

## Provenance

OpenAI Codex assisted with plotting code, schematic design and caption editing. The plots were rendered programmatically from archived estimates and model outputs. The schematic summary uses vector primitives and explicitly labeled values. Author verification of the presentation, disclosure and permissions is pending. The summary and figures are for internal review.
