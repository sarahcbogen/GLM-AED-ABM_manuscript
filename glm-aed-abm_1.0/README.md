# GLM-AED-ABM Source Code

This directory is a self-contained snapshot of source code prepared to accompany the manuscript for transparency and reproducibility. Because the subdirectories below are distributed here as standalone code rather than active git repositories or submodules, this document records the exact upstream origins and states from which each component was retrieved.

As a best practice, model users should work with the most recent version of the model source code provided at the repositories linked below.

The novel code developed for GLM-AED-ABM is contained in the GLM, libaed-api, and libaed-water repositories. Additional included repositories and files contain dependencies and compilation support.

------------------------------------------------------------------------

## Code Provenance

| Directory or File(s) | Source Repository | Branch | Commit (Short) | Date Retrieved |
|:--------------|:--------------|:--------------|:--------------|:--------------|
| `clean.sh` `build_glm.sh` `build_env.inc`, `build_aedlibs.inc`, `build_aedlibs.sh` | [AquaticEcoDynamics/AED_Tools](https://github.com/AquaticEcoDynamics/AED_Tools) | `master` | `2306768` | 2026-11-18 |
| `GLM/` | [AquaticEcoDynamics/GLM](https://github.com/AquaticEcoDynamics/GLM) | `ptm_updates` | `789715d` | 2026-11-18 |
| `libaed-water/` | [AquaticEcoDynamics/libaed-water](https://github.com/AquaticEcoDynamics/libaed-water/tree/master) | `v3.0.1` | `8c268ea` | 2026-11-18 |
| `libaed-api/` | [AquaticEcoDynamics/libaed-api](https://github.com/AquaticEcoDynamics/libaed-api) | `ptm_update` | `36fc613` | 2026-11-18 |
| `libaed-benthic/` | [AquaticEcoDynamics/libaed-benthic](https://github.com/AquaticEcoDynamics/libaed-benthic) | `master` | `0cc90d4` | 2026-11-18 |
| `libutil/` | [AquaticEcoDynamics/libutil](https://github.com/AquaticEcoDynamics/libutil) | `master` | `c8fe70e` | 2026-11-18 |
| `libplot/` | [AquaticEcoDynamics/libplot](https://github.com/AquaticEcoDynamics/libplot) | `master` | `2a540c7` | 2026-11-18 |

------------------------------------------------------------------------
