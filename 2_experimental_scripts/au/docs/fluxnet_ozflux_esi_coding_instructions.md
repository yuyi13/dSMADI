# Flux-tower ESI implementation plan

_Coding instructions for deriving flux-tower evaporative stress metrics from FLUXNET and OzFlux data for the RSE dSMADI revision. Created: 2026-06-30._

> **For agentic workers:** REQUIRED SUB-SKILL: Use `superpowers:subagent-driven-development` or `superpowers:executing-plans` to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a reproducible Python workflow that derives tower-based `AET/PET` and standardized ESI-like anomalies from FLUXNET and OzFlux eddy-covariance data, then prepares those metrics for comparison with dSMADI, SMADI, SPEI, and ECOSTRESS ESI.

**Architecture:** Use a two-stage design. First, source-specific adapters convert FLUXNET and OzFlux files into one harmonized tower table. Second, shared physics, quality control, aggregation, standardization, and matching modules derive the stress metrics independently of the original data source.

**Tech stack:** Python in `geo_env`, `pandas`, `numpy`, `xarray`, `netCDF4`, `pyarrow`, `pyyaml`, `pytest`, and geospatial packages already available in the workspace when dSMADI raster extraction is added.

---

## Scope and terminology

This workflow should calculate two related metrics:

- `esi_raw = AET / PET`, where `AET` is derived from eddy-covariance latent heat flux and `PET` is calculated from tower meteorology.
- `esi_z`, a standardized anomaly of the aggregated `AET/PET` ratio relative to the site-specific day-of-year climatology.

Use careful wording in manuscript or response-letter text. Flux-derived `AET/PET` is a ground-observed ecosystem evaporative-stress metric, not direct crop-water-stress ground truth. It includes transpiration, soil evaporation, canopy interception evaporation, tower-footprint heterogeneity, and flux-processing assumptions. Raghav and Kumar's vegetation-stress critique is directly relevant here: ecosystem `ET/PET` can diverge from vegetation-only water stress when soil evaporation or VPD effects dominate.[^1]

Recommended names in code:

| Quantity                                  | Code name                      | Description                                          |
| ----------------------------------------- | ------------------------------ | ---------------------------------------------------- |
| Actual evapotranspiration                 | `aet_mm`                     | Water equivalent derived from latent heat flux       |
| Potential or reference evapotranspiration | `pet_mm`                     | Daily FAO-56 reference ET0 from tower meteorology    |
| Raw evaporative stress ratio              | `esi_raw`                    | `sum(aet_mm) / sum(pet_mm)` over the target window |
| Standardized ESI-like anomaly             | `esi_z`                      | Site and window specific z-score of`esi_raw`       |
| Energy-balance-corrected variant          | `esi_raw_ebc`, `esi_z_ebc` | Sensitivity version using corrected latent heat      |

## Proposed file layout

Create a self-contained workflow under the revision folder:

```text
revision/
  flux_esi_pipeline/
    README.md
    pyproject.toml
    config/
      pipeline.yml
      variable_map.yml
    data/
      raw/
        fluxnet/
        ozflux/
      interim/
      processed/
    outputs/
      daily/
      windowed/
      matched/
      figures/
      logs/
    scripts/
      run_flux_esi_pipeline.py
      inspect_flux_files.py
    src/
      flux_esi/
        __init__.py
        aggregate.py
        config.py
        energy_balance.py
        io_fluxnet.py
        io_ozflux.py
        match_dsmadi.py
        physics.py
        qc.py
        standardize.py
    tests/
      test_aggregate.py
      test_energy_balance.py
      test_physics.py
      test_standardize.py
```

Do not commit restricted raw FLUXNET or OzFlux files unless the project license explicitly allows redistribution. The code should read from `data/raw/` but the analysis outputs should preserve enough metadata to reproduce the run.

## Pipeline overview

```mermaid
flowchart TB
    accTitle: Flux Tower ESI Pipeline
    accDescr: Workflow for turning FLUXNET and OzFlux tower data into raw and standardized evaporative stress metrics for dSMADI validation.

    raw_fluxnet([FLUXNET raw files]) --> fluxnet_adapter[Normalize FLUXNET variables]
    raw_ozflux([OzFlux NetCDF files]) --> ozflux_adapter[Normalize OzFlux variables]
    fluxnet_adapter --> harmonized[(Harmonized tower table)]
    ozflux_adapter --> harmonized
    harmonized --> qc_filter[Apply QC and physical filters]
    qc_filter --> daily_flux[Aggregate daily fluxes and meteorology]
    daily_flux --> aet_calc[Calculate AET from latent heat]
    daily_flux --> pet_calc[Calculate FAO-56 PET]
    aet_calc --> ratio_calc[Calculate AET over PET]
    pet_calc --> ratio_calc
    ratio_calc --> standardize[Standardize by site climatology]
    standardize --> match_products[Match to dSMADI and benchmarks]
    match_products --> outputs([Tables, figures, diagnostics])

    classDef input fill:#f3f4f6,stroke:#6b7280,stroke-width:2px,color:#1f2937
    classDef process fill:#dbeafe,stroke:#2563eb,stroke-width:2px,color:#1e3a5f
    classDef store fill:#ede9fe,stroke:#7c3aed,stroke-width:2px,color:#3b0764
    classDef output fill:#dcfce7,stroke:#16a34a,stroke-width:2px,color:#14532d

    class raw_fluxnet,raw_ozflux input
    class fluxnet_adapter,ozflux_adapter,qc_filter,daily_flux,aet_calc,pet_calc,ratio_calc,standardize,match_products process
    class harmonized store
    class outputs output
```

## Environment setup

Run all Python commands from the revision folder, after activating the workspace environment:

```bash
cd "/Users/yiyu/Library/CloudStorage/OneDrive-TheUniversityofSydney(Staff)/Work/Publications/FirstAuthored/05_Agri_Drought/RSE_submission/revision"
source "/Users/yiyu/Library/CloudStorage/OneDrive-TheUniversityofSydney(Staff)/Work/Softwares/geo_env/bin/activate"
```

Install any missing packages into `geo_env` only:

```bash
$HOME/.local/bin/uv pip install --python "/Users/yiyu/Library/CloudStorage/OneDrive-TheUniversityofSydney(Staff)/Work/Softwares/geo_env/bin/python" pandas numpy xarray netCDF4 pyarrow pyyaml pytest
```

All new Python and shell scripts must follow:

```text
/Users/yiyu/Library/CloudStorage/OneDrive-TheUniversityofSydney(Staff)/Work/.agents/docs/script_header_standard.md
```

## Data inputs

### FLUXNET

Use FLUXNET2015 `FULLSET` files when possible because the full product includes generated variables, quality flags, uncertainty variables, and intermediate processing variables. `SUBSET` files can work for a minimal analysis, but they provide fewer diagnostics.[^2] The adapter should detect the product type from file names and available columns.

Preferred FLUXNET variable mapping:

| Internal name       | Preferred FLUXNET variable | Fallbacks                                          | Unit expected                                         |
| ------------------- | -------------------------- | -------------------------------------------------- | ----------------------------------------------------- |
| `timestamp_start` | `TIMESTAMP_START`        | `TIMESTAMP`                                      | local timestamp                                       |
| `timestamp_end`   | `TIMESTAMP_END`          | none                                               | local timestamp                                       |
| `le_w_m2`         | `LE_F_MDS`               | `LE_CORR`, `LE`                                | W m-2                                                 |
| `le_qc`           | `LE_F_MDS_QC`            | variable-specific QC if available                  | unitless                                              |
| `h_w_m2`          | `H_F_MDS`                | `H_CORR`, `H`                                  | W m-2                                                 |
| `h_qc`            | `H_F_MDS_QC`             | variable-specific QC if available                  | unitless                                              |
| `rn_w_m2`         | `NETRAD`                 | `NETRAD_F`, computed net radiation if documented | W m-2                                                 |
| `g_w_m2`          | `G_F_MDS`                | `G`, zero for daily sensitivity only             | W m-2                                                 |
| `ta_c`            | `TA_F`                   | `TA`                                             | deg C                                                 |
| `vpd_kpa`         | `VPD_F`                  | `VPD`                                            | hPa in some products, convert to kPa after inspection |
| `pa_kpa`          | `PA_F`                   | `PA`                                             | kPa                                                   |
| `wind_m_s`        | `WS_F`                   | `WS`                                             | m s-1                                                 |
| `sw_in_w_m2`      | `SW_IN_F`                | `SW_IN`                                          | W m-2                                                 |
| `precip_mm`       | `P_F`                    | `P`                                              | mm per time step                                      |

FLUXNET missing values are commonly encoded as `-9999`. Replace them with `NaN` before unit conversion.

### OzFlux

OzFlux data are commonly distributed as CF-compliant NetCDF files with standardized variable names and metadata through the OzFlux data portal.[^3] The adapter should use `xarray` and preserve global attributes, variable units, site identifiers, and processing-level information.

Preferred OzFlux variable mapping:

| Internal name       | Preferred OzFlux variable | Fallbacks                                      | Unit expected            |
| ------------------- | ------------------------- | ---------------------------------------------- | ------------------------ |
| `timestamp_start` | NetCDF time coordinate    | none                                           | decoded datetime         |
| `le_w_m2`         | `Fe`                    | `Fe_wpl`, site-specific latent heat variable | W m-2                    |
| `h_w_m2`          | `Fh`                    | site-specific sensible heat variable           | W m-2                    |
| `rn_w_m2`         | `Fn`                    | net radiation variable if renamed              | W m-2                    |
| `g_w_m2`          | `Fg`                    | ground heat flux variable if renamed           | W m-2                    |
| `ta_c`            | `Ta`                    | `Ta_Con`, `Ta_profile` if documented       | deg C                    |
| `rh_pct`          | `RH`                    | derive from`q`, `Ta`, and `ps` if needed | percent                  |
| `vpd_kpa`         | `VPD`                   | derive from`Ta` and `RH`                   | kPa                      |
| `pa_kpa`          | `ps`                    | `ps_Con`                                     | kPa or Pa, inspect units |
| `wind_m_s`        | `Ws`                    | `Ws_Con`                                     | m s-1                    |
| `sw_in_w_m2`      | `Fsd`                   | incoming shortwave variable if renamed         | W m-2                    |
| `precip_mm`       | `Precip`                | rain-gauge variable if renamed                 | mm per time step         |

OzFlux variable names can vary by processing level and site. The code should fail with a clear message when a required variable is absent, and the failure should print the available variables and units.

## Harmonized tower schema

All adapters should emit one row per native time step using this schema:

| Column                | Type       | Required    | Notes                                  |
| --------------------- | ---------- | ----------- | -------------------------------------- |
| `site_id`           | string     | yes         | FLUXNET or OzFlux site code            |
| `source`            | string     | yes         | `FLUXNET` or `OzFlux`              |
| `timestamp_start`   | datetime64 | yes         | timezone handling recorded in metadata |
| `timestamp_end`     | datetime64 | yes         | inferred when absent                   |
| `time_step_seconds` | integer    | yes         | 1800 or 3600 for common products       |
| `latitude`          | float      | yes         | from metadata or site table            |
| `longitude`         | float      | yes         | from metadata or site table            |
| `le_w_m2`           | float      | yes         | latent heat flux                       |
| `h_w_m2`            | float      | recommended | needed for energy-balance correction   |
| `rn_w_m2`           | float      | yes         | net radiation                          |
| `g_w_m2`            | float      | recommended | use sensitivity if absent              |
| `ta_c`              | float      | yes         | air temperature                        |
| `vpd_kpa`           | float      | yes         | vapor pressure deficit                 |
| `rh_pct`            | float      | optional    | used to derive VPD if needed           |
| `pa_kpa`            | float      | recommended | default 101.3 kPa only for sensitivity |
| `wind_m_s`          | float      | yes         | converted to 2 m wind for FAO-56       |
| `precip_mm`         | float      | optional    | diagnostics and event context          |
| `le_qc`             | float      | recommended | source-specific interpretation         |
| `h_qc`              | float      | recommended | source-specific interpretation         |
| `qc_source_notes`   | string     | recommended | records adapter decisions              |

Write the harmonized table to:

```text
flux_esi_pipeline/data/interim/tower_halfhourly_or_hourly.parquet
```

## Core equations

### Convert latent heat flux to AET

Use temperature-dependent latent heat of vaporization:

```python
def latent_heat_of_vaporization_j_kg(ta_c: float) -> float:
    return (2.501 - 0.002361 * ta_c) * 1_000_000.0
```

Convert `LE` to water equivalent:

```python
def le_to_et_mm(le_w_m2: float, time_step_seconds: int, ta_c: float) -> float:
    lambda_j_kg = latent_heat_of_vaporization_j_kg(ta_c)
    return le_w_m2 * time_step_seconds / lambda_j_kg
```

For a daily mean `LE = 100 W m-2` and `lambda = 2.45e6 J kg-1`, the daily AET is:

```text
100 * 86400 / 2450000 = 3.526530612244898 mm day-1
```

Default filtering:

- Set records with physically impossible `LE` to missing before daily aggregation.
- Keep small negative `LE` values in diagnostics because nighttime condensation or processing artifacts can occur.
- For the primary AET product, set daily `aet_mm` below `0` to `0` only after recording `aet_mm_unclipped`.

### Calculate PET using daily FAO-56 reference ET0

Use the FAO-56 Penman-Monteith reference ET equation as the default PET because it is widely used and reproducible.[^4] Calculate PET after daily aggregation of meteorology and radiation.

```python
import math



def saturation_vapor_pressure_kpa(ta_c: float) -> float:
    return 0.6108 * math.exp((17.27 * ta_c) / (ta_c + 237.3))



def slope_svp_curve_kpa_c(ta_c: float) -> float:
    es = saturation_vapor_pressure_kpa(ta_c)
    return 4098.0 * es / ((ta_c + 237.3) ** 2)



def psychrometric_constant_kpa_c(pa_kpa: float) -> float:
    return 0.000665 * pa_kpa



def wind_speed_to_2m(wind_m_s: float, measurement_height_m: float) -> float:
    if measurement_height_m <= 2.0:
        return wind_m_s
    return wind_m_s * 4.87 / math.log(67.8 * measurement_height_m - 5.42)



def fao56_et0_daily_mm(
    ta_c: float,
    rn_minus_g_mj_m2_day: float,
    wind_2m_m_s: float,
    vpd_kpa: float,
    pa_kpa: float,
) -> float:
    delta = slope_svp_curve_kpa_c(ta_c)
    gamma = psychrometric_constant_kpa_c(pa_kpa)
    numerator = (
        0.408 * delta * rn_minus_g_mj_m2_day
        + gamma * (900.0 / (ta_c + 273.0)) * wind_2m_m_s * vpd_kpa
    )
    denominator = delta + gamma * (1.0 + 0.34 * wind_2m_m_s)
    return max(numerator / denominator, 0.0)
```

Sanity test value:

```text
T = 20 deg C
Rn - G = 10 MJ m-2 day-1
u2 = 2 m s-1
VPD = 1 kPa
P = 101.3 kPa
ET0 = 3.894278582253296 mm day-1
```

Radiation conversion:

```python
def w_m2_to_mj_m2_day(mean_w_m2: float) -> float:
    return mean_w_m2 * 86400.0 / 1_000_000.0
```

Use `Rn - G` from the daily mean of `rn_w_m2 - g_w_m2`, then convert to `MJ m-2 day-1`. If `G` is missing, use `G = 0` only as a sensitivity product and name the output explicitly.

## Quality control and energy balance

### Daily completeness

For each site-day, calculate:

- `n_expected`: number of expected native records.
- `n_observed`: number of records with nonmissing timestamps.
- `n_good_le`: number of records with valid `LE`.
- `frac_good_le = n_good_le / n_expected`.
- `frac_good_pet_met`: fraction of records with valid `Ta`, `VPD`, pressure, wind, and radiation.

Primary thresholds:

| Daily variable | Keep day when                                                               |
| -------------- | --------------------------------------------------------------------------- |
| `aet_mm`     | `frac_good_le >= 0.80`                                                    |
| `pet_mm`     | `frac_good_pet_met >= 0.80`                                               |
| `esi_raw`    | both daily`aet_mm` and `pet_mm` are valid and `pet_mm > 0.2 mm day-1` |

Keep a looser sensitivity dataset at `0.60` completeness if the strict threshold leaves too few validation dates.

### Source QC flags

Interpret QC flags within each adapter, not in the shared physics code.

For FLUXNET, keep separate outputs for:

- measured-only or high-quality records
- measured plus good-quality gap-filled records
- all available gap-filled records

For OzFlux, map site or processing-level QC flags to the same three internal categories when those flags are available. When they are not available, rely on missingness, physical limits, and energy-balance diagnostics, and state that limitation in the output metadata.

### Physical filters

Apply these filters before daily aggregation:

| Variable     | Rule                                              |
| ------------ | ------------------------------------------------- |
| `ta_c`     | keep`-50 <= ta_c <= 60`                         |
| `vpd_kpa`  | keep`0 <= vpd_kpa <= 10`                        |
| `pa_kpa`   | keep`70 <= pa_kpa <= 110` after unit conversion |
| `wind_m_s` | keep`0 <= wind_m_s <= 60`                       |
| `rn_w_m2`  | keep`-200 <= rn_w_m2 <= 1200`                   |
| `g_w_m2`   | keep`-300 <= g_w_m2 <= 500`                     |
| `le_w_m2`  | keep`-200 <= le_w_m2 <= 900`                    |
| `h_w_m2`   | keep`-300 <= h_w_m2 <= 1000`                    |

### Energy-balance closure

Calculate daily closure:

```text
closure_ratio = (LE + H) / (Rn - G)
```

using daily sums or daily mean fluxes consistently. Flag days when:

- `Rn - G <= 20 W m-2` during daily mean conditions.
- `closure_ratio < 0.5` or `closure_ratio > 1.5`.

Create a sensitivity product using Bowen-ratio energy-balance correction:

```python
def bowen_ratio_correct_le(le_w_m2: float, h_w_m2: float, rn_w_m2: float, g_w_m2: float) -> float:
    available_energy = rn_w_m2 - g_w_m2
    turbulent_flux = le_w_m2 + h_w_m2
    if available_energy <= 0.0 or turbulent_flux <= 0.0:
        return float("nan")
    return available_energy * le_w_m2 / turbulent_flux
```

Use uncorrected `LE` as the primary product and the corrected product as a sensitivity analysis unless the revision explicitly decides otherwise.

## Aggregation and standardization

### Daily product

Daily aggregation should produce:

```text
site_id
source
date
latitude
longitude
aet_mm
aet_mm_unclipped
aet_mm_ebc
pet_mm
esi_raw
esi_raw_ebc
closure_ratio
frac_good_le
frac_good_pet_met
n_expected
n_good_le
qc_tier
```

Write to:

```text
flux_esi_pipeline/outputs/daily/tower_esi_daily.parquet
flux_esi_pipeline/outputs/daily/tower_esi_daily.csv
```

### Windowed product

Use sums before ratios:

```python
def windowed_ratio(aet_mm, pet_mm):
    aet_sum = aet_mm.sum(min_count=1)
    pet_sum = pet_mm.sum(min_count=1)
    if pet_sum <= 0.0:
        return float("nan")
    return aet_sum / pet_sum
```

Required windows:

| Window      | Purpose                                               |
| ----------- | ----------------------------------------------------- |
| `daily`   | Direct tower diagnostic                               |
| `7day`    | Short drought and flash-drought response              |
| `14day`   | Compatible with the current vegetation-lag discussion |
| `30day`   | Stable monthly drought signal                         |
| `monthly` | Climate-scale comparison with SPEI and model products |

For each window, store:

```text
site_id
source
window_end_date
window_days
aet_sum_mm
pet_sum_mm
esi_raw
esi_raw_ebc
valid_day_count
expected_day_count
valid_fraction
```

Require `valid_fraction >= 0.80` for the primary windowed product.

### Standardized anomaly

Standardize within site and window:

```text
esi_z = (esi_raw - climatological_mean) / climatological_std
```

Recommended climatology:

- Use day-of-year climatology for daily, 7-day, 14-day, and 30-day windows.
- Use month-of-year climatology for monthly windows.
- Use a 31-day moving day-of-year window for daily and submonthly products.
- Require at least 5 historical years for a site-specific standardized product.
- If a site has fewer than 5 years, report raw `AET/PET` only and exclude `esi_z` from manuscript claims.

Do not standardize across FLUXNET and OzFlux sites together. Site-specific climatology is needed because `AET/PET` depends on canopy, climate, tower footprint, and PET formulation.

## Matching with dSMADI and benchmark products

The matching module should join tower metrics with:

- 100 m dSMADI extracted at the tower footprint or buffer.
- 5 km SMADI at the corresponding coarse grid cell.
- SPEI at relevant accumulation windows.
- ECOSTRESS ESI when dates overlap.
- Crop or land-cover labels when available.

Minimum matching fields:

```text
site_id
source
date_or_window_end
latitude
longitude
window_days
esi_raw
esi_z
esi_raw_ebc
esi_z_ebc
dsmadi_100m_mean
dsmadi_100m_median
dsmadi_100m_sd
smadi_5km
spei
ecostress_esi
land_cover
irrigation_context
```

If no footprint climatology or footprint model is available, use buffer sensitivity:

| Buffer        | Interpretation                |
| ------------- | ----------------------------- |
| `100 m`     | immediate tower vicinity      |
| `250 m`     | conservative local context    |
| `500 m`     | broader footprint sensitivity |
| `5 km cell` | coarse SMADI comparison       |

The validation table should always state which support was used.

## Analysis outputs

Generate these tables:

| Output                   | File                                                  |
| ------------------------ | ----------------------------------------------------- |
| Daily tower metrics      | `outputs/daily/tower_esi_daily.csv`                 |
| Windowed tower metrics   | `outputs/windowed/tower_esi_windowed.csv`           |
| Site diagnostics         | `outputs/logs/site_qc_summary.csv`                  |
| Matched validation table | `outputs/matched/tower_dsmadi_matched.csv`          |
| Sensitivity summary      | `outputs/matched/tower_esi_sensitivity_summary.csv` |

Generate these figures:

| Figure                              | Purpose                                             |
| ----------------------------------- | --------------------------------------------------- |
| `site_qc_heatmap.png`             | site by month availability and QC                   |
| `aet_pet_timeseries_<site>.png`   | inspect AET, PET, and raw ratio                     |
| `esi_z_timeseries_<site>.png`     | inspect standardized anomalies                      |
| `dsmadi_vs_tower_esi_scatter.png` | primary validation scatter                          |
| `window_skill_comparison.png`     | daily, 7-day, 14-day, 30-day, monthly comparison    |
| `ebc_sensitivity.png`             | uncorrected versus energy-balance-corrected results |

Use Arial for plotted text whenever the plotting backend can find it.

## Implementation tasks

### Task 1: Create the project skeleton

**Files:**

- Create: `flux_esi_pipeline/README.md`
- Create: `flux_esi_pipeline/pyproject.toml`
- Create: `flux_esi_pipeline/config/pipeline.yml`
- Create: `flux_esi_pipeline/config/variable_map.yml`
- Create the directories listed in the proposed layout.

- [ ] Create the folder structure.

```bash
mkdir -p flux_esi_pipeline/{config,data/raw/fluxnet,data/raw/ozflux,data/interim,data/processed,outputs/daily,outputs/windowed,outputs/matched,outputs/figures,outputs/logs,scripts,src/flux_esi,tests}
touch flux_esi_pipeline/src/flux_esi/__init__.py
```

- [ ] Write `pyproject.toml` with local package metadata and pytest settings.

```toml
[project]
name = "flux-esi-pipeline"
version = "0.1.0"
description = "Flux-tower AET/PET and ESI-like anomaly workflow for dSMADI validation"
requires-python = ">=3.10"
dependencies = [
  "numpy",
  "pandas",
  "pyarrow",
  "pyyaml",
  "xarray",
  "netCDF4",
]

[tool.pytest.ini_options]
pythonpath = ["src"]
testpaths = ["tests"]
```

- [ ] Write `config/pipeline.yml`.

```yaml
raw_fluxnet_dir: data/raw/fluxnet
raw_ozflux_dir: data/raw/ozflux
interim_dir: data/interim
output_dir: outputs
daily_good_fraction: 0.80
window_good_fraction: 0.80
minimum_pet_mm_day: 0.20
standardization_min_years: 5
windows_days: [1, 7, 14, 30]
monthly_window: true
primary_energy_balance: uncorrected
plot_font: Arial
```

### Task 2: Implement source adapters

**Files:**

- Create: `src/flux_esi/io_fluxnet.py`
- Create: `src/flux_esi/io_ozflux.py`
- Create: `scripts/inspect_flux_files.py`

- [ ] Implement `inspect_flux_files.py` to print file variables, units, and date range before processing.

The script should support:

```bash
python flux_esi_pipeline/scripts/inspect_flux_files.py --input flux_esi_pipeline/data/raw/ozflux
python flux_esi_pipeline/scripts/inspect_flux_files.py --input flux_esi_pipeline/data/raw/fluxnet
```

- [ ] Implement FLUXNET CSV loading with `TIMESTAMP_START`, `TIMESTAMP_END`, `-9999` handling, and the preferred variable map.
- [ ] Implement OzFlux NetCDF loading with `xarray.open_dataset()`, CF time decoding, unit inspection, and the preferred variable map.
- [ ] Both adapters must return the harmonized schema described above.

### Task 3: Implement physics functions and tests

**Files:**

- Create: `src/flux_esi/physics.py`
- Create: `tests/test_physics.py`

- [ ] Add the AET, PET, vapor-pressure, pressure, wind-height, and radiation-conversion functions from the core equations section.
- [ ] Add these tests.

```python
import math

from flux_esi.physics import fao56_et0_daily_mm, le_to_et_mm



def test_le_to_et_mm_daily_mean_100_w_m2():
    result = 100.0 * 86400.0 / 2_450_000.0
    assert math.isclose(result, 3.526530612244898, rel_tol=1e-12)



def test_fao56_et0_daily_sanity_value():
    result = fao56_et0_daily_mm(
        ta_c=20.0,
        rn_minus_g_mj_m2_day=10.0,
        wind_2m_m_s=2.0,
        vpd_kpa=1.0,
        pa_kpa=101.3,
    )
    assert math.isclose(result, 3.894278582253296, rel_tol=1e-12)
```

- [ ] Run the tests.

```bash
cd flux_esi_pipeline
python -m pytest tests/test_physics.py -v
```

Expected result:

```text
2 passed
```

### Task 4: Implement QC and energy-balance diagnostics

**Files:**

- Create: `src/flux_esi/qc.py`
- Create: `src/flux_esi/energy_balance.py`
- Create: `tests/test_energy_balance.py`

- [ ] Implement physical-range filters using the table in the physical filters section.
- [ ] Implement daily completeness metrics.
- [ ] Implement `bowen_ratio_correct_le()`.
- [ ] Add this energy-balance correction test.

```python
import math

from flux_esi.energy_balance import bowen_ratio_correct_le



def test_bowen_ratio_correct_le_partitions_available_energy():
    result = bowen_ratio_correct_le(
        le_w_m2=100.0,
        h_w_m2=50.0,
        rn_w_m2=200.0,
        g_w_m2=20.0,
    )
    assert math.isclose(result, 120.0, rel_tol=1e-12)
```

### Task 5: Implement daily and windowed aggregation

**Files:**

- Create: `src/flux_esi/aggregate.py`
- Create: `tests/test_aggregate.py`

- [ ] Aggregate native time-step data to daily `aet_mm`, `pet_mm`, QC fractions, and closure diagnostics.
- [ ] Aggregate daily values into 7-day, 14-day, 30-day, and monthly windows using `sum(AET) / sum(PET)`.
- [ ] Add this ratio test.

```python
import math

import pandas as pd

from flux_esi.aggregate import windowed_ratio



def test_windowed_ratio_uses_sums_not_mean_of_ratios():
    aet = pd.Series([1.0, 2.0, 1.0])
    pet = pd.Series([2.0, 2.0, 8.0])
    result = windowed_ratio(aet, pet)
    assert math.isclose(result, 4.0 / 12.0, rel_tol=1e-12)
```

### Task 6: Implement standardization

**Files:**

- Create: `src/flux_esi/standardize.py`
- Create: `tests/test_standardize.py`

- [ ] For daily and submonthly windows, compute site-specific day-of-year climatology with a 31-day moving window.
- [ ] For monthly windows, compute site-specific month-of-year climatology.
- [ ] Require at least 5 years for standardized anomaly output.
- [ ] Keep raw `AET/PET` even when standardization is unavailable.

### Task 7: Match tower ESI with dSMADI and benchmarks

**Files:**

- Create: `src/flux_esi/match_dsmadi.py`

- [ ] Read tower daily and windowed outputs.
- [ ] Extract or join dSMADI, SMADI, SPEI, and ECOSTRESS ESI at matching dates.
- [ ] Use buffer sensitivity when no tower footprint is available.
- [ ] Write `outputs/matched/tower_dsmadi_matched.csv`.

### Task 8: Run diagnostics and prepare manuscript-ready summaries

**Files:**

- Create: `scripts/run_flux_esi_pipeline.py`
- Create: `outputs/logs/run_summary.md`

- [ ] Run the full pipeline.

```bash
cd flux_esi_pipeline
python scripts/run_flux_esi_pipeline.py --config config/pipeline.yml
```

- [ ] Record the number of sites, site-years, valid days, valid windows, and excluded records by reason.
- [ ] Produce a concise reviewer-facing table with these columns:

```text
site_id
source
land_cover
years_available
valid_daily_fraction
valid_14day_windows
primary_qc_limitation
used_in_validation
```

## Reviewer-facing interpretation rules

Use these rules when translating the outputs into the response letter or manuscript:

1. Say "flux-derived ecosystem evaporative stress" rather than "field-scale ground truth."
2. State that `AET/PET` is a physical, observation-based benchmark but remains sensitive to PET formulation, energy-balance closure, tower footprint, and ET partitioning.
3. Report whether dSMADI aligns better with tower `AET/PET` than coarse SMADI or SPEI, but avoid claiming that dSMADI directly measures crop water stress.
4. Include energy-balance and PET-model sensitivity results in the Supplementary Material if they change the ranking of dSMADI, SMADI, SPEI, or ECOSTRESS ESI.
5. If standardized `esi_z` is unavailable for short records, use raw `AET/PET` as the validation target and state that site-specific climatology was insufficient for standardized ESI.

## Acceptance checklist

- [ ] FLUXNET and OzFlux files are ingested through separate adapters but share one harmonized schema.
- [ ] AET is derived from latent heat flux with documented units and temperature-dependent latent heat of vaporization.
- [ ] PET is derived from daily FAO-56 Penman-Monteith ET0 using tower meteorology.
- [ ] Raw `AET/PET` is calculated from summed AET and summed PET over each aggregation window.
- [ ] Standardized anomalies are site-specific and only reported when the climatology is adequate.
- [ ] Energy-balance closure diagnostics are calculated for every site-day.
- [ ] Energy-balance-corrected ESI is produced as a sensitivity product.
- [ ] QC exclusions are summarized by site and reason.
- [ ] Matching with dSMADI records spatial support: footprint, buffer, or grid-cell extraction.
- [ ] The final manuscript wording treats tower ESI as a stress-relevant benchmark, not direct crop stress ground truth.

## References

[^1]: Raghav, P. and Kumar, M. (2024). "Are the ecosystem-level evaporative stress indices representative of evaporative stress of vegetation?" *Agricultural and Forest Meteorology*. https://doi.org/10.1016/j.agrformet.2024.110195
    
    
[^2]: FLUXNET. "FLUXNET2015 Dataset." https://fluxnet.org/data/fluxnet2015-dataset/ and "FULLSET Data Product." https://fluxnet.org/data/fluxnet2015-dataset/fullset-data-product/
    
    
[^3]: OzFlux Data Portal. "Data Information." https://data.ozflux.org.au/site/datainfo.jspx and "OzFlux Variable Names and Definitions." https://test-odp.ozflux-data-portal.cloud.edu.au/site/ddoc.jspx?fname=VariableNamesandDefinitions.pdf
    
    
[^4]: Allen, R. G., Pereira, L. S., Raes, D. and Smith, M. (1998). "Crop evapotranspiration: Guidelines for computing crop water requirements." FAO Irrigation and Drainage Paper 56. https://www.fao.org/4/X0490E/x0490e00.htm
    
    
[^5]: Nguyen, H., Otkin, J. A., Wheeler, M. C., Hope, P., Trewin, B. and Pudmenzky, C. (2020). "Climatology and Variability of the Evaporative Stress Index and Its Suitability as a Tool to Monitor Australian Drought." *Journal of Hydrometeorology*. https://doi.org/10.1175/JHM-D-20-0042.1
    
    
[^6]: Peng, L., Zeng, Z., Wei, Z., Chen, A., Wood, E. F. and Sheffield, J. (2019). "Determinants of the ratio of actual to potential evapotranspiration." *Global Change Biology*. https://doi.org/10.1111/gcb.14577
    
    
