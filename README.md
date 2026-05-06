# Ferroptosis/redox architecture in chronic myeloid leukemia

This repository contains the public-facing reproducibility materials for the manuscript:

**Ferroptosis-linked redox remodeling defines therapy-associated cell-state architecture in chronic myeloid leukemia**

## Scope

This repository supports a computational transcriptomic study of ferroptosis/redox remodeling in chronic myeloid leukemia (CML). The analysis is organized around five evidence layers:

1. bulk treatment-axis ferroptosis/redox remodeling;
2. regulatory/metabolic/stress program architecture;
3. single-cell/fraction-level pseudo-bulk architecture;
4. bounded response relevance and ML robustness;
5. CMap/LINCS perturbational connectivity.

## Important interpretation boundaries

This repository does **not** provide wet-lab validation, a clinically deployable response predictor, experimental validation of leukemia stem-cell identity, drug validation, therapeutic repurposing evidence, or clinical treatment guidance.

## Repository structure

- `code/R/`: public-facing numbered R scripts used to generate analysis outputs and figures.
- `figures/main/`: final main figure files in PNG and PDF formats.
- `figures/supplementary/`: supplementary figures, if retained.
- `tables/main/`: main figure source tables.
- `tables/supplementary/`: supplementary source tables.
- `tables/source/`: supporting source tables for robustness checks.
- `metadata/`: shareable metadata files.
- `manuscript/`: manuscript draft/reference-placeholder file.
- `docs/`: script index, reference worklist, data availability, and rebuild instructions.
- `session_info/`: R session information files.

## Data availability

This study uses public datasets from GEO and CMap/LINCS/CLUE. Raw public datasets and large raw archives are not redistributed in this repository. Scripts and documentation indicate where public files should be obtained and how processed/shareable outputs were generated.

## Rebuild notes

The full project included internal audit and manuscript-drafting scripts that are not part of this public repository. This clean package contains only public-facing analysis scripts, final source tables, final figures, and reproducibility documentation. Some scripts require manually downloaded public files, particularly single-cell archives and CLUE result archives.

## Citation

Zenodo DOI: `[ZENODO_DOI_PENDING]`

## Contact

To be completed before public release.
