<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/recap/readme-banner-dark.svg">
    <img alt="dSMADI · Downscaled Soil Moisture Agricultural Drought Index" src="docs/assets/recap/readme-banner-light.svg" width="100%">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/yuyi13"><img alt="RECAP: Pipeline" src="docs/assets/recap/recap-pipeline.svg"></a>
  <a href="https://github.com/yuyi13"><img alt="RECAP: Reproduction" src="docs/assets/recap/recap-reproduction.svg"></a>
  <a href="https://doi.org/10.5281/zenodo.22622492"><img alt="Data: Zenodo" src="https://img.shields.io/badge/data-Zenodo-1682D4"></a>
  <a href="LICENSE"><img alt="Licence: MIT" src="https://img.shields.io/badge/licence-MIT-yellow"></a>
</p>

# Assessing how spatiotemporal fusion enables an agricultural drought index to represent ecosystem evaporative stress dynamics at continent-to-field scales

This repository accompanies Yu et al. (2026), which is under review in *Remote Sensing of Environment*. The study calculates a weekly Soil Moisture Agricultural Drought Index (SMADI) for Australia at 5 km and a downscaled version (dSMADI) at 100 m around 12 flux towers for 2016–2023, and it tests whether the index follows ecosystem evaporative stress from the continent to the field. The repository holds a runnable demonstration, pipelines that calculate the index for any site and the evaporative stress at any flux tower from public archives, the original Australian pipeline, the files that redraw the 38 figures of the paper and its supplement, and the scripts of the analyses.

## Scientific background

Agricultural drought starts when the soil holds too little water for crops and pastures. Ecosystem evaporative stress, the shortfall of actual against potential evapotranspiration, can appear before the deficit in soil moisture (SM) is fully developed, and it differs from field to field. Satellite drought indices combine SM, land surface temperature (LST) and vegetation, but most of them resolve 1 km or more. Whether such an index can follow evaporative stress in heterogeneous farmland is the question of this study.

SMADI (Sánchez et al., 2016, 2018) multiplies the conditions of SM and LST and divides them by the condition of the vegetation two weeks later. Here, every input is scaled between its monthly percentiles of 2016–2023, and a logarithm brings the raw index to a scale from 0 (no drought) to 1 (extreme drought). The inputs of SMADI are SM from the Soil Moisture Active Passive (SMAP) mission, Himawari LST (Yu et al., 2024) and the vegetation index NDVI from MODIS nadir-adjusted reflectance (Schaaf et al., 2002). For dSMADI, ubESTARFM (Yu et al., 2023) fuses the LST and NDVI with Landsat to daily 100 m images, and SM comes from the Satellite-Guided Root-zone Moisture Analysis and Forecast System (S-GRAFS; Tian et al., 2023) at 1 km. The equations are in [`pipeline/README.md`](pipeline/README.md#the-index).

The primary study area is Australia. Twelve tiles of 1° × 1° around OzFlux towers cover croplands, pastures, woodlands and forests at 100 m. Three cropland sites of FLUXNET in the United States (US-Mo3), Switzerland (CH-Oe2) and China (CN-Dmn) test the index in the northern hemisphere.

<p align="center">
  <img src="docs/assets/figures/fig01_study_area.jpg" width="100%" alt="Study area (Fig. 1)">
  <br><em>Study area (Fig. 1): land cover, the 12 tiles in Australia and the three sites in the northern hemisphere.</em>
</p>

## Repository map

| Folder | What it holds | Status |
|---|---|---|
| [`demo/`](demo/) | A demonstration in two steps: it calculates the dSMADI of one week from daily inputs, and it plots the monthly dSMADI of one year that is saved in this repository | Runnable |
| [`pipeline/global/`](pipeline/global/) | SMADI and dSMADI for any site on land, from Google Earth Engine | Runnable with external data |
| [`pipeline/fluxnet/`](pipeline/fluxnet/) | Evaporative stress index (ESI) at any flux tower, from FLUXNET | Runnable with external data |
| [`pipeline/australia/`](pipeline/australia/) | SMADI of Australia and dSMADI of the 12 tiles, as produced for the paper; needs the high-performance computing (HPC) environment of the National Computational Infrastructure (NCI) | Reference-only |
| [`scripts/figures/`](scripts/figures/) | One file for each of the 38 figures of the paper and its supplement, and one for the seven supplementary tables, with their source data | Runnable |
| [`scripts/analysis/`](scripts/analysis/) | The analyses of the paper and its supplement in eight stages, and the extraction of the source data | Reference-only |
| [`ancillary/`](ancillary/) | Site tables, map outlines and the inputs of the demo | Data |
| [`docs/`](docs/) | README images, RECAP assets and the path changes of December 2026 | Documentation |

*Runnable* means that the command completes with the files in this repository. *Runnable with external data* means that the workflow runs after its inputs have been downloaded from public archives, some of them with a user account. *Reference-only* scripts record the published processing; they need inputs that are not public.

## Quick start

Clone the repository and run the demo:

```bash
git clone https://github.com/yuyi13/dSMADI.git
cd dSMADI
Rscript demo/demo.R
```

The demo needs R with the package `terra` (tested with R 4.5), takes a few seconds and has two steps.

### Step 1: calculate the dSMADI of one week

The demo calculates the daily dSMADI of 27 September to 3 October 2019 from SM, LST and NDVI and their monthly bounds. The calculation ends with a logarithm, which spreads out the low values of the raw index, where the limits of the drought classes lie:

<p align="center">
  <img src="docs/assets/figures/fig03_log_transformation.png" width="640" alt="Logarithmic scaling of the raw index (Fig. 3)">
  <br><em>Logarithmic scaling of the raw index (Fig. 3).</em>
</p>

The weekly dSMADI is the median of the daily maps:

<p align="center">
  <img src="docs/assets/figures/fig_demo_step1_weekly_dsmadi.png" width="400" alt="Output of step 1: weekly dSMADI around the Coleambally Irrigation Area, 27 September to 3 October 2019">
  <br><em>Output of step 1: weekly dSMADI at 100 m, 10 × 10 km around the Coleambally Irrigation Area (CIA), New South Wales. The dashed square marks the CIA (4 × 4 km).</em>
</p>

### Step 2: plot the dSMADI time series

The monthly dSMADI of the CIA from July 2019 to June 2020 is saved in this repository, as an extract of the released dataset. The demo reads the 12 maps and plots them:

<p align="center">
  <img src="docs/assets/figures/fig_demo_step2_monthly_dsmadi.png" width="100%" alt="Output of step 2: monthly dSMADI of the Coleambally Irrigation Area, July 2019 to June 2020">
  <br><em>Output of step 2: monthly dSMADI at 100 m in the CIA. Drought is strongest from November to January and eases in early 2020. Fields with green vegetation keep lower values.</em>
</p>

## Run the pipeline

Two of the three pipelines run for a place of your choice, because they read public archives. The Australian pipeline depends on the computing environment and the data of the study:

| Pipeline | Result | Data | Where it runs |
|---|---|---|---|
| [`pipeline/global/`](pipeline/global/) | Daily SMADI at 5 km | Google Earth Engine, [free for non-commercial use](https://developers.google.com/earth-engine/guides/noncommercial_tiers) | A laptop |
| [`pipeline/global/`](pipeline/global/) with `--scale highres` | Also daily dSMADI at 100 m | The same | A cluster or a large workstation |
| [`pipeline/fluxnet/`](pipeline/fluxnet/) | Daily evapotranspiration and ESI at a flux tower | FLUXNET, without an account | A laptop |
| [`pipeline/australia/`](pipeline/australia/) | The published indices of Australia | Collections of the NCI and files that are not public | The HPC environment of the NCI |

A new site needs its coordinates. Install the packages, log in to Earth Engine and enter your folders and your Earth Engine project in the paths file:

```bash
python -m pip install -r pipeline/requirements.txt
earthengine authenticate
cp pipeline/global/config/paths.example.yaml pipeline/global/config/paths.yaml
```

Then add the site and calculate its SMADI:

```bash
python pipeline/global/step1.1_prepare_site_table.py --site-id Narrabri --lat -30.27 --lon 149.80
python pipeline/global/run_site.py --site-id Narrabri
```

The index compares each day with the usual range of its calendar month. The first run therefore downloads the whole record of the site, 2016–2023. This takes three to four hours by the estimate of a short test, and the calculation takes minutes.

The two index pipelines go through the same stages. The numbers are the steps in the script names:

| Stage | `pipeline/australia/` | `pipeline/global/` | What it does |
|---|---|---|---|
| Inputs | 1.1–2.3 | 1.1–3.2 | Collect SM, LST and NDVI, bring them to the grids of the index and fill short gaps |
| Fusion | 3.1–3.3 | 4.1 | Fuse LST and NDVI to daily 100 m images with ubESTARFM |
| Index | 4.1–5.3 | 5.1 | Calculate the monthly bounds, the condition indices, SMADI and dSMADI |
| Composites and evaluation | 6.1, 6.2 | 6.1–7.1 | Composite the index to weeks and months, compare it with the towers and audit the outputs |

The ESI of a flux tower needs two commands. Step 1.1 downloads the flux records, and step 2.1 calculates the daily ratio of actual to potential evapotranspiration:

```bash
python pipeline/fluxnet/step1.1_download_fluxnet.py --sites US-Mo3
python pipeline/fluxnet/step2.1_calculate_tower_esi.py
```

[`pipeline/README.md`](pipeline/README.md) holds the equations and leads to the guide of each pipeline. The fusion algorithm has its own repository, [ubESTARFM](https://github.com/yuyi13/ubESTARFM).

## Reproduce the figures

```bash
Rscript scripts/figures/fig10_dsmadi_esi_spring_maps.R    # one figure
for f in scripts/figures/fig[0-9A-D]*.R; do Rscript "$f"; done    # every figure of the paper
for f in scripts/figures/figS*.R; do Rscript "$f"; done    # every figure of the supplement
Rscript scripts/figures/tabS01_S07_supplement_tables.R    # the tables of the supplement
```

Each script reads only `scripts/figures/source_data/` and `ancillary/`, and writes to `scripts/figures/outputs/`. The 38 figures have 37 scripts and one PowerPoint file, the editable source of Fig. 2. [`scripts/figures/README.md`](scripts/figures/README.md) lists the packages of each script, and [`scripts/figures/source_data/README.md`](scripts/figures/source_data/README.md) describes every data file.

| Fig. | What it shows | File in `scripts/figures/` |
|---|---|---|
| | **Paper** | |
| 1 | Study area: land cover, the 15 tiles and the climate zones | `fig01_study_area.R` |
| 2 | Experimental design | `fig02_experimental_design.pptx` |
| 3 | Logarithmic scaling of the raw index | `fig03_log_transformation.R` |
| 4 | Monthly SMADI across Australia, 2016–2023 | `fig04_monthly_smadi_maps.R` |
| 5 | Correlation of SMADI and rSMCI with SPEI at five timescales | `fig05_smadi_spei_correlation_maps.R` |
| 6 | SPEI, SMADI and dSMADI at three sites in spring 2019 | `fig06_spei_smadi_dsmadi_examples.R` |
| 7 | Monthly index and components over the Coleambally Irrigation Area | `fig07_cia_monthly_components.R` |
| 8 | Spatial variability of dSMADI and ECOSTRESS ESI in the 12 tiles | `fig08_spatial_variability_rainclouds.R` |
| 9 | Bivariate climatology of dSMADI and ESI at three sites | `fig09_bivariate_climatology_maps.R` |
| 10 | Weekly dSMADI and ESI at Yanco in four springs | `fig10_dsmadi_esi_spring_maps.R` |
| 11 | Spatial correlation of dSMADI with ESI by cropland class | `fig11_spatial_correlation_by_class.R` |
| 12 | Weekly index at 5 km, 100 m and the tower at four sites | `fig12_smadi_time_series.R` |
| 13 | Weekly index with tower ESI and evapotranspiration at four sites | `fig13_smadi_tower_esi_time_series.R` |
| 14 | Relative importance of the components across Australia | `fig14_relative_importance_australia.R` |
| 15 | Relative importance of the components in the 12 tiles | `fig15_relative_importance_tiles.R` |
| 16 | Relative importance of the components at the 12 towers | `fig16_relative_importance_towers.R` |
| 17 | Satellite grids and the footprint of a flux tower at Narrabri | `fig17_footprint_illustration.R` |
| 18 | Evaluation at the three northern sites | `fig18_northern_drought_propagation.R` |
| A1 | True-colour images of the three northern sites | `figA1_northern_site_context.R` |
| B1 | From a Himawari snapshot to LST at 10:00 local solar time | `figB1_lst_local_solar_time.R` |
| C1 | NDVI, water index and true colour over the Coleambally Irrigation Area | `figC1_cia_ndvi_vwi_rgb.R` |
| D1 | Fused LST and NDVI against their inputs at two sites | `figD1_fusion_examples.R` |
| | **Supplement** | |
| S1 | Sensitivity of dSMADI to the normalisation period | `figS01_normalisation_bounds.R` |
| S2 | Monthly rSMCI across Australia, 2016–2023 | `figS02_monthly_rsmci_maps.R` |
| S3 | Monthly SMADI before the logarithm, 2016–2023 | `figS03_monthly_smadi_raw_maps.R` |
| S4 | Correlation of SPEI with rSMCI and with SMADI before the logarithm | `figS04_smadi_raw_spei_correlation_maps.R` |
| S5 | Himawari and fused LST against the 12 towers | `figS05_lst_scatterplots.R` |
| S6 | Fused NDVI against MODIS NDVI at the 12 towers | `figS06_ndvi_scatterplots.R` |
| S7 | MODIS against VIIRS NDVI at the 12 towers | `figS07_modis_viirs_ndvi_scatterplots.R` |
| S8 | Yearly differences between MODIS and VIIRS NDVI | `figS08_modis_viirs_annual_difference.R` |
| S9 | Spatial correlation of dSMADI and its components with ESI | `figS09_signed_spatial_correlation.R` |
| S10 | Agreement with tower ESI under controlled inputs and scales | `figS10_controlled_contrasts.R` |
| S11 | Correlation of each component with tower ESI | `figS11_components.R` |
| S12 | Agreement with tower ESI in dry, intermediate and wet weeks | `figS12_moisture_regimes.R` |
| S13 | Lagged correlations among dSMADI, tower ESI and SM | `figS13_lead_lag.R` |
| S14 | Maps and histograms of the relative importance across Australia | `figS14_relative_importance_australia_maps.R` |
| S15 | Uncertainty of weekly dSMADI | `figS15_uncertainty.R` |
| S16 | Relative importance at the towers with common SM products | `figS16_decomposition.R` |
| Tables S1–S7 | Controlled configurations, Landsat-only index, components, input substitution, northern sites, and land cover at 5 km and 100 m | `tabS01_S07_supplement_tables.R` |

SPEI is the Standardised Precipitation Evapotranspiration Index, and rSMCI is the SM term of the index.

## Workflow

<p align="center">
  <img src="docs/assets/figures/fig02_experimental_design.png" width="100%" alt="Experimental design (Fig. 2)">
  <br><em>Experimental design (Fig. 2).</em>
</p>

The analyses in `scripts/analysis/` compare the index with independent references, attribute its variability and test its sensitivity. They cover the paper and the supplement:

| Stage | Scripts | What it does | Figures and tables |
|---|---|---|---|
| Towers | `step1.*` | Extract the index, its inputs and the tower records at the flux towers | 12, 13, 16, S5, S6; Table S4 |
| ECOSTRESS ESI | `step2.*` | Composite the ESI and compare its spatial patterns with dSMADI and its components | 8–11, S9 |
| SPEI | `step3.*` | Correlate monthly SMADI with SPEI at five timescales | 5, S4 |
| Landsat reference | `step4.*` | Derive clear-day indices and images over the Coleambally Irrigation Area | 7, C1 |
| Relative importance | `step5.*` | Decompose the variance of the index over Australia, in the tiles and at the towers, also by land cover | 14, 15, S14, S16; Tables S6, S7 |
| Input products | `step6.*` | Compare MODIS with VIIRS NDVI, and the inputs of the Australian pipeline with those of the global one | S7, S8; Table S4 |
| Site-level tests | `step7.*` | Test inputs and scales under control, a Landsat-only index, the normalisation period, moisture regimes and lags, and propagate the uncertainty | S1, S10–S13, S15; Tables S1–S3 |
| Northern sites | `step8.*` | Prepare the images and windows of the three sites and compare the components with the towers | 1, 18, A1; Tables 3, A2, S5 |
| Source data | `step9.*` | Extract the source data of the figures and tables and the inputs of the demo from the processing archive (not public) | All scripted figures; Tables S1–S7 |

[`scripts/analysis/README.md`](scripts/analysis/README.md) describes every step.

## Data and archives

| Item | Where | Licence | Status |
|---|---|---|---|
| dSMADI (100 m) and SMADI (5 km), 2016–2023 | Zenodo, [doi:10.5281/zenodo.22622492](https://doi.org/10.5281/zenodo.22622492) | CC BY 4.0 | Archive of record (latest version) |
| Demo inputs and map outlines | [`ancillary/`](ancillary/) | See [`ancillary/README.md`](ancillary/README.md#licences) | In this repository |
| Source data of the figures and supplementary tables | [`scripts/figures/source_data/`](scripts/figures/source_data/) | MIT, with the code; extracts of third-party products keep their licences, see [the list](scripts/figures/source_data/README.md#licences) | In this repository |

## Citation

### Preprint

Please cite the preprint when you use this repository:

> Y. Yu, T. R. McVicar, T. G. Van Niel, L. J. Renzullo, S. Tian, B. P. Malone, J. Peng, P. Filippi and T. F. A. Bishop, "Assessing how spatiotemporal fusion enables an agricultural drought index to represent ecosystem evaporative stress dynamics at continent-to-field scales," *ESS Open Archive*, 2026, doi: [10.22541/essoar.15001424/v1](https://doi.org/10.22541/essoar.15001424/v1).

```bibtex
@article{Yu2026_dSMADI_ESSOAr,
  author  = {Yi Yu and Tim R. McVicar and Thomas G. Van Niel and Luigi J. Renzullo and Siyuan Tian and Brendan P. Malone and Jian Peng and Patrick Filippi and Thomas F. A. Bishop},
  title   = {Assessing how spatiotemporal fusion enables an agricultural drought index to represent ecosystem evaporative stress dynamics at continent-to-field scales},
  journal = {ESS Open Archive},
  year    = {2026},
  doi     = {10.22541/essoar.15001424/v1}
}
```

When you use the index itself, please also cite the dataset with the DOI above.

## References

- Sánchez, N., González-Zamora, Á., Piles, M. and Martínez-Fernández, J., 2016. A new Soil Moisture Agricultural Drought Index (SMADI) integrating MODIS and SMOS products: A case of study over the Iberian Peninsula. *Remote Sensing*, *8*(4), 287. https://doi.org/10.3390/rs8040287
- Sánchez, N., González-Zamora, Á., Martínez-Fernández, J., Piles, M. and Pablos, M., 2018. Integrated remote sensing approach to global agricultural drought monitoring. *Agricultural and Forest Meteorology*, *259*, 141–153. https://doi.org/10.1016/j.agrformet.2018.04.022
- Schaaf, C. B., Gao, F., Strahler, A. H., Lucht, W., Li, X., Tsang, T., et al., 2002. First operational BRDF, albedo nadir reflectance products from MODIS. *Remote Sensing of Environment*, *83*(1–2), 135–148. https://doi.org/10.1016/S0034-4257(02)00091-3
- Tian, S., Renzullo, L. J. and Cai, D., 2023. Satellite-driven 10km global root-zone soil moisture analysis for drought monitoring. *Zenodo*. https://doi.org/10.5281/zenodo.7553987
- Yu, Y., Renzullo, L. J., McVicar, T. R., Malone, B. P. and Tian, S., 2023. Generating daily 100 m resolution land surface temperature estimates continentally using an unbiased spatiotemporal fusion approach. *Remote Sensing of Environment*, *297*, 113784. https://doi.org/10.1016/j.rse.2023.113784
- Yu, Y., Renzullo, L. J., McVicar, T. R., Van Niel, T. G., Cai, D., Tian, S. and Ma, Y., 2024. Solar zenith angle-based calibration of Himawari-8 land surface temperature for correcting diurnal retrieval error characteristics. *Remote Sensing of Environment*, *308*, 114176. https://doi.org/10.1016/j.rse.2024.114176

## Licence

The code and the figure source data that were calculated for the paper are released under the [MIT licence](LICENSE). The dataset on Zenodo is published under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The bundled inputs and the extracts of third-party products keep the licences of their providers.
