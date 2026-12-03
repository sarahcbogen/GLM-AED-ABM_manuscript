# Model code and evaluation for GLM-AED-ABM 1.0: an agent-based model to simulate phytoplankton dynamics and water quality feedbacks in lakes and reservoirs

This repository contains the assets needed to generate the analyses and figures used in the Bogen et al. manuscript submitted to Geoscientific Model Development.

## Directory Structure

``` plaintext
├── glm-aed-abm_1.0/               # Model source code
├── sims/                          # Simulation configuration files and execution scripts
│   ├── create_companion_sims.R    # Script to derive all simulations from sim_main
│   ├── run_hourly_glm.sh          # Script for running the hourly sim only
│   ├── run_all_glm.sh             # Script for running all other simulations
│   └── sim_main/                  # Main simulation
├── data/                          # Data used for validation
│   └── combine_chla_obs.R         # Script to prepare chla validation data
├── figures/                       # Manuscript figures
│   └── build_paper_figs.R         # Script to generate figures 
├── Dockerfile                     # Docker environment file for compiling and running model
└── README.md                      # Repository documentation
```

## Overview

The data and analysis pipeline that reproduces manuscript figures may be divided into two high-level steps with differing system requirements: Compiling/running the model and building the figures.

1. [Compile and Run the Model](#1-compile-and-run-the-model)
   - [1.0 Prerequisites](#10-prerequisites)
   - [1.1 Setup docker environment](#11-setup-docker-environment)
   - [1.2 Compile source code and test executable](#12-compile-source-code-and-test-executable)
   - [1.3 Run simulations](#13-run-simulations)
   - [1.4 Exit docker environment](#14-exit-docker-environment)
2. [Generate manuscript figures](#2-generate-manuscript-figures)
   - [2.0 Prerequisites](#20-prerequisites)
   - [2.1 Obtain and prepare validation data](#21-obtain-and-prepare-validation-data)
   - [2.2 Generate figures](#22-generate-figures)

When working from the Github repository, all of the above steps must be completed in order. The Zenodo release includes all intermediate outputs and thus reproducibility can be tested at any point in the pipeline. Details for each step appear below.

---

## 1. Compile and Run the Model

### 1.0 Prerequisites

- Install R (version >= 4.0.0 recommended)
- Install Docker Desktop (macOS or Windows) or Docker Engine (Linux)

### 1.1 Setup docker environment

This repository includes a `Dockerfile` that builds the Linux environment required to compile and run the model.

Ensure Docker is running on your machine before proceeding.

Open a terminal and navigate to the root directory (where the `Dockerfile` is located).

Run the following command from the root directory to build the image locally (same command across macOS, Linux, and Windows operating systems):

``` bash
docker build -t glm-aed-abm-image .
```

*(Note: On Apple Silicon M1-M4 Macs, Docker automatically builds the native `arm64` image.)*

Run the command corresponding to your operating system and terminal shell to start the container and mount this repository into a working directory in the Docker image called `/workspace`:

- **macOS (Intel & Apple Silicon) / Linux / Windows (WSL 2):**

  ``` bash
  docker run -it --rm -v "$(pwd):/workspace" -w /workspace glm-aed-abm-image
  ```

- **Windows (PowerShell):**

  ``` powershell
  docker run -it --rm -v "${PWD}:/workspace" -w /workspace glm-aed-abm-image
  ```

- **Windows (Command Prompt / `cmd.exe`):**

  ``` cmd
  docker run -it --rm -v "%cd%:/workspace" -w /workspace glm-aed-abm-image
  ```

- **Windows (Git Bash):**

  ``` bash
  MSYS_NO_PATHCONV=1 docker run -it --rm -v "$(pwd):/workspace" -w /workspace glm-aed-abm-image
  ```

Once the container starts, your terminal prompt will change to a Linux Ubuntu prompt within the container with the repository files mounted in the current directory.

### 1.2 Compile source code and test executable

To compile the source code, first navigate to the model source code subdirectory:

```bash
cd /workspace/glm-aed-abm_1.0
```

Then run the provided repository cleaning script and the model compilation script:

```bash
./clean.sh
./build_glm.sh
```

An executable file called `glm` will then appear within the `GLM/` subdirectory.

An example model simulation configuration `sim_test/` is provided for the user to verify the compiled executable works. To test, navigate to the simulation directory and call the executable:

```bash
cd sim_test
../GLM/glm
```

Model progress should track in standard output and model output files should appear in a new `sim_test/outputs` subdirectory.

### 1.3 Run simulations

GLM-AED-ABM simulations associated with the manuscript are contained in the `sims` subdirectory:

```bash
cd /workspace/sims/
```

The primary simulation configuration `sim_main/` is provided. The additional paper simulations `sim_noParts`, `sim_doubleKePhy`, and `sim_main_hourly` must first be derived from `sim_main/` by running the following script:

```bash
./create_companion_sims.R
```

All simulations except for `sim_main_hourly` may then be run by calling the provided execution script:

```bash
./run_all_glm.sh
```

The remaining simulation, `sim_main_hourly`, may take multiple hours to run and is run by a separate script for convenience:

```bash
./run_hourly_glm.sh
```

### 1.4 Exit docker environment

Exit the Docker container and return to your local terminal by typing the command  (`exit`). Any files compiled or generated inside of `/workspace` are saved directly to your local repository folder and remain there after you exit the container. The remainder of the pipeline does not require the Docker environment.

---

## 2. Generate manuscript figures

### 2.0 Prerequisites

- Set up an account with EDI: (https://edirepository.org/)
- Install R (version >= 4.0.0 recommended)
- Install RStudio (recommended)
- Install required CRAN packages with the command:

``` r
install.packages(c("purrr", "dplyr", "ncdf4", "ggplot2", "tidyr", "patchwork", "ggh4x", "devtools"))
```

- Install glmr and glmtools from the GLEON git organization:

```r
devtools::install_github("GLEON/GLM3r")
devtools::install_github("GLEON/glmtools")
```

### 2.1 Obtain and prepare validation data

To prepare chlorophyll a validation data for use in the figure generation script, the published data must be downloaded from the EDI website at the following DOIs:

https://doi.org/10.6073/pasta/96955da18a4bb1d01137837e73e79d5e

https://doi.org/10.6073/pasta/6e20223ea2c07feba4dbf5934d8a5b75

In both cases, select the "Full Data Package (Zip)" download button, unzip the downloaded folder, and place the full folder in the `data/` subdirectory such that:

``` plaintext
├── data/                          
│   ├── combine_chla_obs.R
│   ├── edi.200.16                # CTD data
|   └── edi.555.6                 # Filtered data
```

To prepare data for use by the figure generation script, run the data preparation script:

```bash
Rscript combine_chla_obs.R
```

The combined data file `combined_chla_obs.csv` should then appear in the `data/` subdirectory.

### 2.2 Generate figures

To reproduce manuscript figures, open `figures/build_paper_figs.R` in RStudio or a similar IDE. Follow the instructions in the file header. Resulting figure image files will appear in the `figures/` subdirectory.

