# Reproduction levels

## Verified in this preparation
Asset hashes, 6/11/14 inventories, Python syntax and table ordering are checked locally. The standard-library verification and gallery commands were executed. Original clinical models were not refitted, and GitHub Actions status must be checked separately.

## Stage original code
Run `python scripts/stage_workspace.py /absolute/path/to/new/scratch` to recreate the archived code layout. The destination must be new. This copies code only and never executes it. Supply controlled inputs separately according to the source scripts. Set the working directory to the staged root. Root Python entry points are generally preferable to copied scripts inside historical output directories. Set `IBD_PROJECT_ROOT` when supported.

1. Reconstruct the final original-count and RNA-only annotation inputs, excluding granulocytes. Ambient worker scripts are provenance, not a complete portable reconstruction of every earlier manual reconciliation step.
2. Prepare native inputs and frozen priors, then run the saved native preparation/model scripts. Consult original `run_all.ps1` and memory-reduced runner. Validate gene/resource hashes and native outputs.
3. Export matched receiver expression layers and build native-selected receiver inputs with the downstream scripts.
4. Run the two direct-score entry points for all eight comparisons in a fresh workspace. Several scripts intentionally refuse an existing output directory.
5. Run native-selected downstream, clinical prediction/clustering and complete-family therapy downstream with their declared input scopes.
6. Run three-ratio and targeted-panel branches only as secondary analyses.
7. Reconstruct S1 from matched SCVI_50 embeddings using the archived Harmony/UMAP settings. This does not alter clinical scores.

See `ANALYSIS_MAP.md` for entry points. Third-party libraries include numpy, pandas, scipy, statsmodels, scikit-learn, matplotlib, networkx and relevant R/Bioconductor packages. Exact recorded versions are under `environments/`. Historical manifests differ by branch and are not interchangeable. This preparation does not install or validate those entire historical environments.

## Figure regeneration limits
Frozen canonical PDFs/SVGs/PNGs are checksum-verifiable. Production scripts reuse earlier vector pages, drawing primitives, current-pointer snapshots and figure-source tables. Archived script names may contain `preview` because those particular assets were subsequently approved. This does not include rejected `systems_controls_figure_previews_20261024` or `systems_incremental_20261024`.

The figure source history is provided for transparency, not advertised as a standalone renderer. Some source tables include participant observations and remain controlled. Exact reconstruction needs the saved historical assets and pointer state. Do not point production scripts at the live manuscript directory. Use a scratch copy and compare outputs against the canonical hashes.
