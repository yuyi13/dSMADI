# Ancillary inputs

This directory contains only small inputs that make the repository easier to inspect. Large source and derived datasets remain outside Git.

## Australian inputs

| Path | Purpose | Source status |
|---|---|---|
| `au/0_study_sites.csv` | Metadata, bounding boxes, land cover, time zones, and Landsat tiles for 12 Australian sites | Copied from the original AU workflow |
| `au/study_area.tif` | Small Australian study-area raster mask | Copied from the original AU workflow |

Global site tables and runtime configuration stay beside the maintained workflow under [`2_experimental_scripts/global_transferability/config/`](../2_experimental_scripts/global_transferability/config/) because the pipeline resolves them relative to its experiment root.

No file in this directory is a substitute for the external MODIS, VIIRS, SMAP, Landsat, ERA5-Land, ECOSTRESS, OzFlux, FLUXNET, or emissivity archives required by the experiments.
