# Working title: GLM-AED-ABM_manuscript repositry

This repository contains the assets needed to generate the analyses and figures used in our targeted GMD manuscript for GLM-AED-ABM.

## Project Directory Structure

```plaintext
├── _build_gmd_figs.R              # Script to generate figures
├── data/                          # Data used for validation
│   ├── combine_chla_obs.R.R       # Script to prepare chla validation data
│   └── combined_chla_obs.csv      # chla validation data
├── figures/                       # Final image files            
├── sims/                          # Model configuration and output files
│   ├── create_companion_sims.R    # 
│   ├── run_all_glm.sh             # Script for running all model simulations
│   ├── sim_main/
│   ├── sim_doubleKePhy/
│   └── sim_noParts/
└── README.md                      # Repository documentation
```

## Requirements

The simulations are designed to be run 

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





