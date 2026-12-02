# Data and code for Chan et al., A waming climate increases suitability for vector-borne disease transmission on Inuinnait Nuna, the Canadian Arctic.

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE) [![DOI](https://img.shields.io/badge/DOI-pending-lightgrey.svg)](#citation)

Authors: Lilian T.Y. Chan, Marta Shocket, Shauna Dworatzek, Danielle S.J. Nowosad, Jason Laurich, Thomas Mcilwraith, Beau Taptuna, Hannah Zikalala, Sarah J Adamowicz and Joey R. Bernhardt

Description: In this study, we developed a temperature-dependent, trait-based mechanistic model to quantify the thermal suitability of transmission for Setaria yehi, a mosquito-borne nematode parasite of caribou in the Canadian Arctic. We synthesized published laboratory data on mosquito and parasite thermal traits, fitted thermal performance curves (TPCs) in a Bayesian framework, and integrated these traits into a transmission suitability model. We then projected transmission suitability under historical and future climate scenarios to assess how Arctic warming may change the duration and geographic extent of transmission.

Raw trait data are located in the repository's [data-raw/](https://github.com/BernhardtLab/Arctic-VBD/tree/master/data-raw) folder. The analysis workflow consists of scripts numbered 00 to 16, which are meant to be run in order. Scripts are in the [R-scripts/](https://github.com/BernhardtLab/Arctic-VBD/tree/master/R-scripts) folder, and the figures and tables they produce are saved in the [figures/](https://github.com/BernhardtLab/Arctic-VBD/tree/master/figures) folder.


## Scripts
**00_Conceptual_figure.R**: This script creates the conceptual figures for the manuscript (Figures 1 and 2).

**00_Functions.R**: This script contains helper functions sourced by the other scripts.

**00_TPC_models.R**: This script provides the JAGS models used to fit the TPCs.

**01_Data_Processing.R**: This script cleans and processes the raw trait data, then exports each trait as a separate CSV file to [data-processed/](https://github.com/BernhardtLab/Arctic-VBD/tree/master/data-processed).

**Scripts 02 - 09**: Each script fits TPCs for one trait, with the naming convention: "0X_trait_fits_{trait name}.R". Model outputs are saved to [data-processed/{trait_name}](https://github.com/BernhardtLab/Arctic-VBD/tree/master/data-processed) and used as inputs for scripts 11–12. Individual TPC fit plots are saved to [figures/TPC-fits/](https://github.com/BernhardtLab/Arctic-VBD/tree/master/figures/TPC-fits).

**10_latitudinal_analysis.R**: This script tests the relationship between latitude and TPC parameters for all traits except vector competence.

**11_suitability_calculation.R**: This script parameterizes the suitability model and runs the sensitivity analysis.

**12_plot_trait_TPCs.R**: This script creates plots the TPCs and builds summary tables of TPC parameters. It produces main-text Figure 3, Supplementary Figures S1–S6, and Supplementary Tables S5–S6.

**13_mapping_median.ipynb**: This script creates spatiotemporal maps of the number of days per year exceeding the suitability threshold, using posterior median predictions (50% quantile). It also examines temporal trends in three focal regions (Cambridge Bay, Kugluktuk, and Yellowknife): time series of suitable transmission days, the first and last days of the transmission season, and mean summer temperature under current and future climate scenarios.. 

**14_mapping_lowerCI.ipynb**: Same as script 13, using the lower bound of the 95% credible interval (2.5% quantile).

**15_mapping_upperCI.ipynb**: Same as script 13, using the upper bound of the 95% credible interval (97.5% quantile).

**16_Kitikmeot_summer_temp.R**": This script calculates mean air temperature in Cambridge Bay and Kugluktuk over the 2025 sampling period.


## Data

The [data-raw/](https://github.com/BernhardtLab/Arctic-VBD/tree/master/data-raw) folder contains three directories:

-   **[trait-data/](https://github.com/BernhardtLab/Arctic-VBD/tree/master/data-raw/trait-data)**: Published estimates of thermal traits, one file per source. This is the main input for script 01.

-   **[temperature-data/](https://github.com/BernhardtLab/Arctic-VBD/tree/master/data-raw/temperature-data)**: Daily temperature from the Kugluktuk and Cambridge Bay weather stations, one file per year and location. Files are named en_climate_daily_NU_[ID]_[year]_P1D.csv, where ID = 2300903 is Kugluktuk and ID = 2400601 is Cambridge Bay. The 2025 files are the input for script 16.

-   **[climate-data/ssp245/](https://uoguelphca-my.sharepoint.com/:f:/g/personal/tszying_uoguelph_ca/IgAjtUYlIpvkQL_ylKhceUdCAVMyJ2UoFbmArgeBJ-UFTK4?e=0NLugc)**: Climate projections, one .nc file per year from 1950 to 2100. These are the main input for scripts 13–15. The files are too large to store on GitHub; they can be obtained from https://uoguelphca-my.sharepoint.com/:f:/g/personal/tszying_uoguelph_ca/IgAjtUYlIpvkQL_ylKhceUdCAVMyJ2UoFbmArgeBJ-UFTK4?e=0NLugc.

The [data-processed/](https://github.com/BernhardtLab/Arctic-VBD/tree/main/data/processed-data) folder the outputs of the analysis scripts:

-   **TraitData_[trait].csv**: Cleaned data for each trait, generated by script 01. Required inputs for scripts 02–09.

-   **[mapping/]**(https://github.com/BernhardtLab/Arctic-VBD/tree/master/data-processed/mapping): Number of suitable days for each time period, generated by scripts 13–15.


-   It also contains a folder per trait and [suitability/](https://github.com/BernhardtLab/Arctic-VBD/tree/main/data/processed-data/suitability), each containing:

  -   **params.fullpost.csv**: Full posterior distributions of the TPC parameters (T0, Tm, q) and thermal breadth (Tbreadth); 12,000 rows (MCMC iterations).
  -   **params.summary.csv**: Summary statistics of the TPC parameters.
  -   **prediction.summary.csv**: Posterior summary of the TPC predictions.


## Archive

The [archive/](https://github.com/BernhardtLab/Arctic-VBD/tree/master/archive) folder contains earlier versions of scripts, data, and figures that were produced during the development of the analysis but are not part of the final manuscript workflow. This includes previous R scripts, intermediate data files, and older figure outputs. These files are retained for reference but are not required to reproduce the results in the paper.


## Requirements

### R

The R scripts were developed and tested in R (4.5.2); users are advised to use a recent version of R (≥ 4.0) for compatibility. They require the following packages (versions used for the manuscript in parentheses):

-   `tidyverse` (2.0.0)
-   `R2jags` (0.8-9)
-   `rjags` (4-17)
-   `mcmcplots` (0.4.3)
-   `MASS` (7.3-65)
-   `coda` (0.19-4.1)
-   `metafor` (5.0-1)
-   `janitor` (2.2.1)
-   `readxl` (1.5.0)
-   `cowplot` (1.2.0)
-   `ggpubr` (1.0.0)
-   `ggsci` (5.1.0)
-   `grafify` (5.1.0)
-   `purrr` (1.2.2)
-   `flextable` (0.10.0)
-   `officer` (0.7.5)
-   `RColorBrewer` (1.1-3)
-   `sp` (2.2-3)
-   `Matrix` (1.7-5)
-   `lubridate` (1.9.5)
-   `metadat` (1.6-0)
-   `numDeriv` (2016.8-1.1)  


Packages can be installed with `install.packages()`. Note that R2jags and rjags also require JAGS to be installed separately on your system.

### Python

Scripts 13–15 are Jupyter notebooks and require Python (3.13.9) with the following packages 

-   `numpy`
-   `scipy`
-   `matplotlib`
-   `cartopy`
-   `pandas`
-   `jupyterlab`
-   `xarray`
-   `netCDF4`
-   `zarr`
-   `clisops`
-   `esgf-pyclient`
-   `siphon`
-   `dask`
-   `xclim`
-   `libpysal`
-   `esda`


## Reproducibility

To reproduce the exact results from the manuscript, package versions matter. To check your current package environment, run the following in R:

``` r
sessionInfo()
```

If you encounter differences in results, please check your package versions against those listed in `sessionInfo()` output.

## Citation

If you use this code or data, please cite the associated manuscript:

> 

## License

This repository is released under the [MIT License](LICENSE).

## Contact

If you have any questions about this repository, please direct them to the manuscript's corresponding author, Joey Bernhardt, at [joey.bernhardt\@uoguelph.ca](mailto:joey.bernhardt@uoguelph.ca)
