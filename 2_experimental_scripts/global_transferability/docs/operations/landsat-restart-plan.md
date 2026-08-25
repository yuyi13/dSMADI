# Target-WRS Landsat restart plan

## Scope

The restart reuses the downloaded raw Landsat archive. It retains all
unaffected MODIS, VIIRS, SMAP, ERA5-Land, and FLUXNET products.

The authoritative WRS lookup is:

| Site | WRS path | WRS row |
|---|---:|---:|
| US-Mo3 | 025 | 033 |
| CH-Oe2 | 195 | 027 |
| CN-Dmn | 133 | 033 |

Across the buffered interval, the lookup retains 642 of 3,406 unique
downloaded scenes and excludes 2,764 adjacent-scene records.

## Correctness changes

1. Filter the Earth Engine collection and the existing raw archive by the
   configured target WRS path/row.
2. Require positive raw surface-reflectance and surface-temperature DNs so
   fill DN zero cannot become 149 K or artificial NDVI zero.
3. Reject prepared LST outside 250–350 K.
4. Require unique Landsat acquisition dates before constructing five-scene
   SG windows.
5. Treat finite observations outside the declared physical range as missing
   before SG fitting.
6. Record WRS path/row and new processing versions in rasters and inventories.
7. Audit target WRS lineage, duplicate dates, physical ranges, the 149 K fill
   signature, processing versions, grids, masks, and exact expected scene
   identities.

## Submitted dependency graph

```text
complete Python regression suite
             |
             v
3 isolated five-scene pilots
             |
             v
recoverable stale-output quarantine
             |
             v
3 target-only preparation jobs
             |
             v
3 Landsat-LST SG jobs
             |
             v
3 Landsat-NDVI SG jobs
             |
             v
MODIS and VIIRS gap-fill audits
```

All jobs are submitted together. PBS `afterok` dependencies enforce the
sequence; no estimated-time sleeps or calendar delays are used. LST and NDVI
are serialized within each site, limiting production SG concurrency to three
jobs.

## Quarantine boundary

After all three pilots pass, the workflow moves these stale artifacts into a
timestamped directory below
`/scratch/os22/yy4778/agri_drought/global/quarantine`:

- `prepared/landsat`;
- `prepared/fusion_inputs/landsat`;
- Landsat preparation and gap-fill inventories;
- the two existing pilot fused rasters, their four cached model files, and
  their two fusion inventories;
- stale final gap-fill audit CSVs and provenance records.

Nothing is permanently deleted. The latest quarantine location is recorded
in
`/g/data/ym05/agri_drought/global_transferability/logs/landsat_restart_quarantine_latest.txt`.

## Completion gate

The restart is ready for fusion only when both regenerated audit reports
contain `passed,ok`:

```text
/g/data/ym05/agri_drought/global_transferability/final_audit_modis.csv
/g/data/ym05/agri_drought/global_transferability/final_audit_viirs.csv
```

Wave 2 fusion must not be submitted before that gate completes successfully.
