
# A scoping review of hunter gathered data and its applications.

## Overview

This project explores the use of **hunter gathered data** in published scientific literature, with a focus on identifying methods and applications of hunter gathered data aswell as trends over time and patterns of study locations.

The repository includes:

* Data extracted from articles
* Scripts for data analysis, model diagnostics, and visual presentation.

---

## Repository Structure

```
├── 01_data/
│   ├── 01_raw/                  # Raw datasets (do not touch)
│   └── 02_clean/                # Processed/cleaned datasets to be used in analyses.
├── 02_analysis/                 # Scripts and results
│   ├── 01_scripts/              # R and Stan scripts
│   │   ├── 01_data_processing/
│   │   ├── 02_stan_models/
│   │   └── 03_analysis/
│   ├── 02_results/
│   ├── 03_figures/  
│   └── 04_tables/              
├── 03_manuscript/               # Manuscript text
└── README.md
```

---

## Installation & Requirements

This project was developed in **R** version 4.5.1.

### R Packages

Make sure to check the start of each script for the packages which are required to run it.

To install missing packages (example below):

```r
install.packages(c("ggplot2", "tidyverse", "viridisLite"))
```

### CmdStanR setup

The Bayesian trend analysis requires [CmdStanR](https://mc-stan.org/cmdstanr/).
Make sure to follow the guide: (https://mc-stan.org/cmdstanr/) for installation, 
requires having a C++ toolchain installed on the computer.
```r
cmdstanr::install_cmdstan()
```

---

## Usage

1. **Check pathways in code**
   Make sure to check that whenever pathways are referenced in the code the pathway is equivalent for you. 
   this should be the case as long as this project is set as the working directory.

2. **Run analysis**
   Execute the desired script (example below):

   ```r
   source("02_analysis/02_r_scripts/01_spatial_analysis_heatmap.R")
   ```

3. **Outputs**

   Figures created should be saved in 03_figures. To change this edit pathways in script. Other results are viewed directly from the script.

---

## Key Features

* **Hunting data usage**: Analysis of the main purpose and topics of articles using hunting data.
* **The distribution of research using hunting data**: Models to map how research using hunting data relates to territory GDP and biodiversity.
* **Diagnostic tests**: All analyis scripts contain diagnostics for each model.

---

## Authors

* **Izabel R. Eriksson**
* 📧 [erikssonizabel@gmail.com](mailto:erikssonizabel@gmail.com)
* **Doortje Theunissen**
* 📧 [doortje.theunissen@liu.se](mailto:doortje.theunissen@liu.se)

---

## License

This project is licensed under the GNU General Public License v3.0 (GPL-3.0).

You are free to:

Use, modify, and distribute this project,

As long as any derivative work is also distributed under the same license.

See the LICENSE file in the project.

---
