# Glioma PDT–DC programme analysis

Code and source data for the manuscript:

> **A PDT-relative dendritic-cell transcriptional programme is definable in mouse glioma co-culture but lacks specific enrichment in human glioma** (working title)

This repository contains the analysis scripts, processed result tables, and documentation behind the frozen analysis (`frozen_v1`). Raw sequencing data and controlled-access clinical data are **not** redistributed here; accessions and source resources are listed in `DATA_AVAILABILITY.md`.

## Structure

```
scripts/          Analysis scripts by stage (00_audit, 03_singlecell, 04_spatial, 05_clinical, 06_figures, 99_codex)
source_data/      Processed tables used for figures and statistics (CSV, <5 MB each)
docs/             Analysis plan, stage reports, manuscript drafts, figure plan, references
DATA_AVAILABILITY.md
requirements.txt
LICENSE
```

## Reproducibility

- Python 3.12.10; main environment packages listed in `requirements.txt`.
- Survival analyses used a separate environment with `lifelines==0.30.3` (`.venv-surv` in the original project).
- Random seeds: 42 (unless a script states otherwise).
- All stage results and figure source data are in `source_data/`; scripts write outputs to `04_results/` when run in the original project layout.
- The frozen analysis state corresponds to git tag `frozen_v1` in the original project.

## Data

Public datasets: GSE218081, GSE197543, GSE131928, GSE237183, adult glioma atlas (DOI 10.1002/mco2.71022), pediatric HGG myeloid atlas (DOI 10.1016/j.xcrm.2026.102766), TCGA (Xena) and CGGA. See `DATA_AVAILABILITY.md`.

## Citation

If you use this code, please cite the manuscript (citation to be updated upon publication) and this repository DOI (to be inserted after Zenodo archiving).

## License

MIT License; see `LICENSE`. The license covers the code and processed tables in this repository, not the original third-party data.
