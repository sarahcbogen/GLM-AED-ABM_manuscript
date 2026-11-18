# Working title: GLM-AED-ABM_manuscript repository

This repository contains the assets needed to generate the analyses and figures used in our targeted GMD manuscript for GLM-AED-ABM.

## Project Directory Structure

```plaintext
├── glm-aed-abm_1.0/               # Model source code
├── sims/                          # Simulation configuration files and execution scripts
│   ├── _create_companion_sims.R   # Script to derive all simulation directories from sim_main
│   ├── _run_all_glm.sh            # Script for running all model simulations
│   ├── sim_main/
│   ├── sim_main_hourly/
│   ├── sim_doubleKePhy/
│   └── sim_noParts/
├── data/                          # Data used for validation
│   ├── _combine_chla_obs.R        # Script to prepare chla validation data
│   └── combined_chla_obs.csv      # chla validation data
├── figures/                       # Manuscript figures
│   └── _build_paper_figs.R        # Script to generate figures 
└── README.md                      # Repository documentation
```

## Requirements

### Software

- (R version number)
- RStudio (optional)

### Packages

Required R packages my be installed with the command:
```r
install.packages(c("package1", "package2", ...))
```

### Simulations

### Data





