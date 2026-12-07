---
editor_options: 
  markdown: 
    wrap: 72
---

# Organic management of grain field confers resistance to drought stress for gross primary productivity and ecosystem respiration

Code and data supporting:

> Forbes, E.S., Arndt, K.A., Burch, R., Howard, M., Runge, T., Sheffer,
> M., Tang, J., Sanderman, J. (2026). Organic management of grain field
> confers resistance to drought stress for gross primary productivity
> and ecosystem respiration. *Science of the Total Environment*.
> Preprint: 10.31223/X57K0F

## Overview

This repository contains the data and R code used to compare carbon and
greenhouse gas exchange between an organically managed (EF01) and a
conventionally managed (EF02) agricultural field in Columbia County, New
York. The analyses use eddy covariance towers (2018–2020), survey
chamber fluxes (2019-2020), and soil carbon, nitrogen and organic matter
measurements (2020). The work is a collaboration between Hudson Carbon,
the Marine Biological Laboratories Ecosystems Center, and the Woodwell
Climate Research Center.

## Farmer privacy and site locations

To protect the privacy of our partner farms, this repository does not
include tower or sampling coordinates, or the code that generates the
site map (Fig. 1). The anonymized map is provided as a finished figure.
All other figure- and table-generating code is included.

## Repository structure

| Path | Contents |
|------------------------------------|------------------------------------|
| `eddy_covariance_fluxdata/` | Input data: EddyPro full output by field and year (`*_fulloutput*.csv`) |
| `eddy_covariance_fluxdata/` | Input data: Processed daily flux data (`organic_final.csv`, `conv_final.csv`) |
| `eddy_covariance_fluxdata/` | Input data: Processed survey chamber data (`2019 FLUX data summary.xlsx`, `2020 FLUX data summary with monthly means.xlsx`) |
| `eddy_covariance_fluxdata/` | Input data: collated, anonymized farm management records (`management_data_collated.xlsx`), |
| `eddy_covariance_fluxdata/` | Input data: soil organic matter (`EF0_LOI (2020, EF01 & EF02).xlsx`) |
| `eddy_covariance_fluxdata/` | Input data: soil C and N (`2015-2020_Nitrogen_Results.xlsx`) |
| `eddy_covariance_fluxdata/` | Input data: U.S. Drought Monitor data (`USDM-columbia-county-ny.csv`) |
| `R scripts/` | Analysis scripts (see run order below) |
| `tables/` | Model output tables (CSV) and formatted manuscript tables (DOCX) |
| `final_figures/` | Individual plots and table images exported from R |
| `crop_staging_reference_tables.md` | Rules used to assign crop phenological stages |

## Data

-   **Eddy covariance:** LI-COR 7500DS, Gill Windmaster anemometer;
    EddyPro V7.0.9; 30-min averaging
-   **Survey chambers:** non-winter months 2019-2020; LGR UGGA 915-001
-   **Soils:** fall 2020 cores to 70 cm; organic matter (loss on
    ignition), C and N concentrations and stocks, bulk density
-   **Management:** tillage, planting, fertilization, harvest and
    grazing records provided by the farm managers
-   **External data:** U.S. Drought Monitor, Columbia County, NY; ERA5
    reanalysis

## Reproducing the analysis

Analyses were run in R 4.4.2 (RStudio 2025.8.0.204). Open
`eddy covariance.Rproj` so that file paths (via `here`) resolve, then
restore package versions:

``` r
install.packages("renv")
renv::restore()
```

Render `analysis_pipeline.qmd` (Quarto). It runs every script in
`R scripts/` in order, shows all model output, and previews every figure
at its printed size. All manuscript figures are built in
`R scripts/ms_figures.R`; `save_figures()` writes them to
`final_figures/` (600 dpi TIFF).

## Figures and tables

| Paper item | Built in | From models/data in |
|------------------------|------------------------|------------------------|
| Fig. 1 Site maps | Not reproducible (farmer privacy); `final_figures/fig1_fieldmap_update.jpg` | — |
| Figs. 2–4 EC fluxes by stage, time series, temperature × VPD contrasts | `ms_figures.R` | `gam_avgdaily_cropstage_{NEE,GPP,Reco}.r` |
| Fig. 5 Cumulative NEE and NECB | `ms_figures.R` | `gam_cumulative_carbon_analysis.r` |
| Fig. 6 Chamber fluxes | `ms_figures.R` | `gam_finalmodels_chambers.r` |
| Fig. 7 Soil OM, C and N stocks | `ms_figures.R` | `soilgeochemistry.r` |
| Supplementary figures | `ms_figures.R` (S2b, S3, S6 in their own scripts) | as above |
| Model tables | `table_render_pubtables.R` | all model scripts |
| Table 6 Annual carbon balance | `gam_cumulative_carbon_analysis.r` | — |

## License

Code: `LICENSE.md`\
Data: CC BY 4.0.

## Contact

Elizabeth Forbes: forbeselizabeth.s\@gmail.com
