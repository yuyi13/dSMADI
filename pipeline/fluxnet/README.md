# FLUXNET pipeline

**Status: Runnable with external data.** This workflow downloads the archive of any FLUXNET tower and derives actual evapotranspiration (AET), potential evapotranspiration (PET) and their ratio, the evaporative stress index (ESI). The paper compares SMADI and dSMADI with this index at 12 towers in Australia, and shows AET and PET at three towers of the northern hemisphere. The archives also supply the tower data of the [global pipeline](../global/).

## Quick start

The commands run from the root of the repository, on a laptop. They need no account and no settings.

```bash
python -m pip install -r pipeline/requirements.txt
python pipeline/fluxnet/step1.1_download_fluxnet.py --sites AU-Ync US-Mo3
python pipeline/fluxnet/step2.1_calculate_tower_esi.py
```

| Step | Script | What it does | Writes to |
|---|---|---|---|
| 1.1 | `step1.1_download_fluxnet.py` | Looks up the towers in the public catalogue, downloads their archives and names missing variables | `outputs/archives/` |
| 2.1 | `step2.1_calculate_tower_esi.py` | Calculates daily AET, PET and ESI and their sums over trailing windows | `outputs/tower_esi/` |

[FLUXNET](https://fluxnet.org) lists the IDs of the towers. Step 1.1 with `--list-only` shows the years that are available before you download, and `--start-year` and `--end-year` ask for archives that cover a period. It uses the [FLUXNET Shuttle](https://github.com/fluxnet/shuttle) 0.3.8, which reads the archives of AmeriFlux, ICOS and TERN. If only the program [uv](https://docs.astral.sh/uv/) is installed, the step fetches the Shuttle through it.

Archives that you already have work as well: name their folder with `--archive-root` in step 2.1. Without `--sites`, step 2.1 reads all archives of the folder.

`config/settings.yaml` holds the quality limits and the window lengths of the paper.

## The Australian towers of the paper

For its 12 towers in Australia the paper used the Level 3 files of OzFlux (`<site>_L3.nc`), which are available from the [OzFlux data portal](https://data.ozflux.org.au). Remove the comment signs of the section `ozflux` in `config/settings.yaml`, enter the folder of the files, and run:

```bash
python pipeline/fluxnet/step2.1_calculate_tower_esi.py --network ozflux
```

Eleven of the 12 towers were also in the FLUXNET catalogue in September 2026; Gatum Pasture was missing. FLUXNET fills and corrects the fluxes in its own way, so an ESI from these archives differs from the one in the paper.

## Method

**AET.** The latent heat flux of every record becomes a water depth with the latent heat of vaporisation at air temperature (Eq. 2 of the paper). Daily AET is the sum of the records and is held at zero or above; the unclipped sum is kept in the table.

**PET.** Daily PET is the FAO-56 Penman–Monteith grass-reference evapotranspiration from the daily means of net radiation, ground heat flux, air temperature, vapour pressure deficit, air pressure and wind speed at 2 m (Eqs. 3 and 4). FLUXNET archives give the wind speed at the height of the instrument, and the workflow uses it unchanged. PET is therefore too high where the instrument stands above 2 m: by about 3% at 3 m and 12% at 10 m, calculated with the records of Ridgefield in 2023.

**ESI.** ESI is the ratio of the sums of AET and PET over trailing windows of 1, 7, 14 and 30 days. The paper uses the one-day window and composites it to weekly medians.

**Quality control.** Records outside broad physical ranges are removed. FLUXNET records are used when they are measured or gap-filled with good quality. A day needs at least 80% valid records, and a window at least 80% valid days.

Two variants serve as sensitivity checks. The first corrects AET for the energy balance, with the corrected latent heat flux of the product where it exists and a daily Bowen-ratio correction elsewhere. The second expresses ESI as a standardised anomaly from the climatology of a 31-day window around each day of the year, and needs at least five years.

ESI can exceed 1. PET refers to a well-watered grass surface, so the AET of a wet or aerodynamically rough ecosystem can be larger. The tables keep these values, and the figures cut them at 1.

## Results

| File | Content |
|---|---|
| `tower_daily_flux_esi.csv` | Daily AET, PET, ESI, the daily means behind PET, and the share of valid records |
| `tower_window_flux_esi.csv` | AET, PET and ESI of the trailing windows, with the energy-balance-corrected and standardised variants |
| `site_audit.csv`, `archive_read_audit.csv` | Period, number of days and files read for each site |
| `tower_dsmadi_match.csv`, `tower_dsmadi_correlations.csv` | Only with the section `dsmadi` in the settings: ESI joined with SMADI and dSMADI at the OzFlux towers, and their correlations |

The section `dsmadi` needs the series that [stage 1 of the analysis](../../scripts/analysis/) extracts at the towers.

## Tests

```bash
python -m pytest pipeline/fluxnet/tests
```

The tests need no data. One of them runs step 2.1 on a synthetic archive and compares AET, PET and ESI with values calculated by hand.

### Tested so far

The paper ran earlier versions of both steps for its towers. In the present form (December 2026), step 2.1 was run on a Level 3 file of OzFlux (Ridgefield, January to August 2023) and on synthetic FLUXNET archives. A download with step 1.1, and step 2.1 on the archives that it brings, are still to be done.

## Citing the data

FLUXNET archives are shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). `outputs/archives/inventory_fluxnet.csv` gives the citation of each archive.
