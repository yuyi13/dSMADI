# Pipeline

The pipeline turns daily soil moisture (SM), land surface temperature (LST) and NDVI into the Soil Moisture Agricultural Drought Index (SMADI) at 5 km and into its downscaled version (dSMADI) at 100 m. It has three workflows:

| Folder | What it does | Data | Where it runs | Status |
|---|---|---|---|---|
| [`global/`](global/) | Calculates SMADI and dSMADI for any site | Google Earth Engine | A laptop for SMADI at 5 km, a cluster for dSMADI at 100 m | Runnable with external data |
| [`fluxnet/`](fluxnet/) | Calculates the evaporative stress index (ESI) at any flux tower, the reference for the two indices | FLUXNET | A laptop | Runnable with external data |
| [`australia/`](australia/) | Produced SMADI for Australia and dSMADI for 12 tiles around OzFlux towers | Data collections of the National Computational Infrastructure (NCI) and files that are not public | The high-performance computing (HPC) environment of the NCI | Reference-only |

## Calculate the index for your site

Three commands calculate daily SMADI at 5 km for 2016–2023 around a new site, once the packages are installed and the [paths file](global/#quick-start) is filled in. They run from the root of the repository:

```bash
earthengine authenticate
python pipeline/global/step1.1_prepare_site_table.py --site-id Narrabri --lat -30.27 --lon 149.80
python pipeline/global/run_site.py --site-id Narrabri
```

The index compares each day with the usual range of its calendar month, so the workflow first collects the whole record of the site. This takes three to four hours by the estimate of a short test, and the calculation itself takes minutes. Step 1 of the [demo](../demo/) shows the calculation for one week, without any download.

## The index

Each input is scaled between its near-minimum and near-maximum at the same location in the same calendar month $m$. The bounds are the 2.5th and 97.5th percentiles of 2016–2023:

$$\mathrm{rSMCI}=\frac{SM_{97.5,m}-SM}{SM_{97.5,m}-SM_{2.5,m}},\qquad \mathrm{rTCI}=\frac{LST-LST_{2.5,m}}{LST_{97.5,m}-LST_{2.5,m}},\qquad \mathrm{VCI}=\frac{NDVI-NDVI_{2.5,m}}{NDVI_{97.5,m}-NDVI_{2.5,m}}$$

The three condition indices are held between 0.025 and 0.975. They combine to the raw index, in which the vegetation term is taken 14 days later, and the logarithm to base 40 brings the raw index to a scale from 0 to 1:

$$\mathrm{SMADI_{raw}}(t)=\frac{\mathrm{rSMCI}(t)\,\mathrm{rTCI}(t)}{\mathrm{VCI}(t+14\ \mathrm{d})},\qquad \mathrm{SMADI}(t)=\log_{40}\left(\mathrm{SMADI_{raw}}(t)+1\right)$$

Higher values mean stronger drought. The limits of the five drought intensity classes of [Sánchez et al. (2018)](https://doi.org/10.1016/j.agrformet.2018.04.022) are raw values of 1, 2, 3 and 4, which become 0.188, 0.298, 0.376 and 0.436 on the logarithmic scale.

## Stages of the two index workflows

The numbers refer to the steps in the script names.

| Stage | `australia/` | `global/` |
|---|---|---|
| Collect and prepare the inputs | 1.1–1.4, 2.1, 2.2 | 1.1–2.4 |
| Fill gaps in time | 1.5, 2.3 | 3.1, 3.2 |
| Fuse LST and NDVI to daily 100 m images | 3.1–3.3 | 4.1 |
| Calculate the bounds and condition indices | 4.1–4.3 | 5.1 |
| Calculate the index | 5.1–5.3 | 5.1 |
| Composite to weeks and months | 6.1, 6.2 | 6.1 (weeks) |
| Evaluate the index | [`scripts/analysis/`](../scripts/analysis/) | 6.1, 6.2 |
| Audit the outputs | – | 2.1, 2.2, 3.2, 7.1 |

Both workflows calculate the same index, from different inputs:

| | `australia/` | `global/` |
|---|---|---|
| Soil moisture | SMAP Level 2 (5 km index), S-GRAFS at 1 km (100 m index) | SMAP Level 4 |
| Coarse LST | Himawari-8/9 (Australian National University) | MODIS MOD21A1D |
| Coarse NDVI | MODIS MCD43A4 | MODIS MCD43A4 or VIIRS VNP43IA4 |
| Fine LST and NDVI | Landsat 8/9: split-window LST, NDVI from NBAR reflectance | Landsat 8/9 Collection 2 Level 2 |
| Gap filling | Linear, over at most three Landsat scenes or eight days of LST | Quadratic, in moving windows |
| Image pairs | Coarse image with valid values in more than 66% of the tile | Landsat scene at least 80% clear |
| Fusion | [ubESTARFM](https://github.com/yuyi13/ubESTARFM) `v2.0.0` in R | ubESTARFM in Python |

The substitution of the inputs was tested at the OzFlux towers in [step 6.3 of the analysis](../scripts/analysis/).
