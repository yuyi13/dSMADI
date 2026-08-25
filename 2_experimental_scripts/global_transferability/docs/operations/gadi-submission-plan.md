# Gadi submission plan for the global transferability workflow

## Recommendation

Use PBS job dependencies and throttled job arrays. Do not use `sleep` inside
PBS jobs or rely on estimated elapsed times between stages.

Gadi's installed PBS Professional 2024.1.2 supports:

- `qsub -W depend=afterok:<jobid>`, which makes a job eligible only after all
  listed parent jobs finish successfully;
- colon-separated parent job IDs for a multi-job gate;
- scheduler-safe throttled arrays such as `qsub -J 1-9%3`, where at most
  three subjobs run concurrently and the array stays below Gadi's configured
  `max_array_size = 10`; and
- `qsub -a [[CC]YY]MMDDhhmm[.SS]`, which sets an earliest eligible start time.

The dependency is the data-safety mechanism. The array throttle is the
resource and filesystem-load control. `qsub -a` can be combined with a
dependency if a calendar restriction is genuinely needed, but it should not
replace the dependency.

References:

- [NCI Gadi job submission tutorial](https://opus.nci.org.au/spaces/Help/pages/241927319/Job%2BSubmission%2BTutorial...)
- [PBS Professional dependency reference](https://help.altair.com/2022.1.0/PBS%20Professional/PBSReferenceGuide2022.1.pdf)
- [Worked Gadi `afterok` example](https://sydney-informatics-hub.github.io/usyd-gadi-onboarding-guide/notebooks/12_walltime.html)

## Recommended execution policy

Submit the workflow in two dependency-controlled waves.

1. **Wave 1:** ERA5-Land → raw audit → preparation → full-buffer gap filling
   → gap-fill audit.
2. Inspect the Wave 1 audit and a sample of logs and products.
3. **Wave 2:** fusion → fusion audit → SMADI → evaluation and final audits.

The entire graph can technically be submitted at once. The two-wave approach
is preferred because fusion is the expensive stage, and a human checkpoint
after complete gap filling provides a useful opportunity to review runtime,
memory, storage growth, and output quality.

## Dependency graph

```text
3 ERA5-Land arrays (30 yearly subjobs, up to 3 running)
        |
        v
raw audit
        |
        v
3 site-preparation jobs
        |
        v
3 gap-fill arrays (15 site/series subjobs, max 3 running)
        |
        v
MODIS and VIIRS gap-fill audits
        |
        v
---------------- manual checkpoint ----------------
        |
        v
cross-year cache, CH VIIRS overlap, dual-output, and no-extrapolation pilots
        |
        v
full-buffer fusion array
(9 complete-period site/target/source subjobs, max 3 running)
        |
        v
MODIS and VIIRS fusion audits
        |
        v
SMADI array (6 site/source subjobs, max 2 running)
        |
        +--------------------+
        |                    |
        v                    v
MODIS evaluation       VIIRS evaluation
(includes final audit) (includes final audit)
```

## Stage-by-stage plan

| Stage | Work | PBS shape | Dependency | Completion gate |
|---|---:|---:|---|---|
| 1. ERA5-Land | 3 sites × 10 buffered years | Three existing `1-10%1` arrays | None | All 30 subjobs exit 0 |
| 2. Raw audit | Exact raw inventory audit | One small job | All three ERA5 array parents | `03_audit_raw.py --stage full` exits 0 |
| 3. Preparation | FLUXNET/ERA5 and Landsat preparation | 3 site jobs | Raw audit | All three jobs exit 0 |
| 4. Gap filling | 3 sites × 5 complete-buffer series | Three `1-5%1` arrays | All preparation jobs | All 15 subjobs exit 0 |
| 5. Gap-fill audit | Exact MODIS and VIIRS coverage | One small job | All three gap-fill array parents | Both source audits exit 0 |
| 6. Fusion pilot | Cross-year cache reuse, CH-Oe2 VIIRS overlap, dual outputs, and no extrapolation | Four pilot jobs plus one audit | Wave 2 test gate | Pilot JSON contains `status=passed` |
| 7. Fusion | 3 sites × 3 target/source cases over the complete buffered period | One `1-9%3` array | Fusion pilot audit | All nine subjobs exit 0 |
| 8. Fusion audit | Exact dual-product MODIS and VIIRS fusion coverage | One small job | Full-period fusion array parent | Both source audits exit 0 |
| 9. SMADI | 3 sites × 2 NDVI sources | One `1-6%2` array | Fusion audit | All six subjobs exit 0 |
| 10. Evaluation | MODIS and VIIRS correlations/plots/audits | 2 jobs | SMADI array parent | Both final audits exit 0 |

The fusion array has nine complete-period tasks because LST is fused once:

- 3 LST tasks: one per site;
- 3 MODIS-NDVI tasks: one per site; and
- 3 VIIRS-NDVI tasks: one per site.

## Wave 1 submission

### 1. Submit the ERA5-Land arrays together

The existing wrapper already limits each site's array to one running subjob.
Submitting all three arrays allows at most three simultaneous Earth Engine
requests, matching the workflow's current conservative concurrency setting.

```bash
ROOT=/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability

era_ch=$(qsub -v "SITE_ID=CH-Oe2" \
  "${ROOT}/pbs/download_era5_netrad.pbs")
era_us=$(qsub -v "SITE_ID=US-Mo3" \
  "${ROOT}/pbs/download_era5_netrad.pbs")
era_cn=$(qsub -v "SITE_ID=CN-Dmn" \
  "${ROOT}/pbs/download_era5_netrad.pbs")

era_dependencies="${era_ch}:${era_us}:${era_cn}"
```

Expected work: 30 point-extraction subjobs covering 2015-08-01 through
2024-03-31.

### 2. Gate preparation with the full raw audit

Add a small `pbs/audit_raw.pbs` wrapper that runs:

```bash
/g/data/yx97/softwares/geo_env/bin/python \
  /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/03_audit_raw.py \
  --stage full
```

Submit it with:

```bash
raw_audit=$(qsub \
  -W "depend=afterok:${era_dependencies}" \
  "${ROOT}/pbs/audit_raw.pbs")
```

The expected inventory after ERA5-Land completes is:

- 41,401 already validated records; plus
- 9,498 ERA5-Land daily records (3 sites × 3,166 dates);
- 50,899 unique raw inventory records in total.

### 3. Submit the three preparation jobs behind the raw audit

```bash
prepare_ch=$(qsub \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CH-Oe2" \
  "${ROOT}/pbs/prepare_site.pbs")

prepare_us=$(qsub \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=US-Mo3" \
  "${ROOT}/pbs/prepare_site.pbs")

prepare_cn=$(qsub \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CN-Dmn" \
  "${ROOT}/pbs/prepare_site.pbs")

prepare_dependencies="${prepare_ch}:${prepare_us}:${prepare_cn}"
```

This stage regenerates each site's daily tower table using ERA5-Land net
radiation and prepares the complete Landsat archive.

### 4. Run all complete-buffer gap fills as three throttled arrays

The Gadi queue limits the number of subjobs in one array. The
`pbs/gapfill_array.pbs` wrapper therefore uses `GAPFILL_OFFSET` to map three
five-subjob arrays onto these logical indices:

```text
1–3    modis_lst       × CH-Oe2, US-Mo3, CN-Dmn
4–6    modis_ndvi      × CH-Oe2, US-Mo3, CN-Dmn
7–9    viirs_ndvi      × CH-Oe2, US-Mo3, CN-Dmn
10–12  landsat_lst     × CH-Oe2, US-Mo3, CN-Dmn
13–15  landsat_ndvi    × CH-Oe2, US-Mo3, CN-Dmn
```

Each subjob should execute the existing `pbs/gapfill_site.pbs` logic for one
site/series combination. Each batch runs at most one subjob, giving a total
concurrency cap of three:

```bash
gapfill_batch_1=$(qsub \
  -W "depend=afterok:${prepare_dependencies}" \
  -J "1-5%1" -v "GAPFILL_OFFSET=0" \
  "${ROOT}/pbs/gapfill_array.pbs")
gapfill_batch_2=$(qsub \
  -W "depend=afterok:${prepare_dependencies}" \
  -J "1-5%1" -v "GAPFILL_OFFSET=5" \
  "${ROOT}/pbs/gapfill_array.pbs")
gapfill_batch_3=$(qsub \
  -W "depend=afterok:${prepare_dependencies}" \
  -J "1-5%1" -v "GAPFILL_OFFSET=10" \
  "${ROOT}/pbs/gapfill_array.pbs")

gapfill_dependencies="${gapfill_batch_1}:${gapfill_batch_2}:${gapfill_batch_3}"
```

Every subjob must use the complete fixed interval:

```text
2015-08-01 through 2024-03-31
```

Do not split gap filling by year. Complete gap filling is what makes all
reference dates visible to every full-period fusion task.

### 5. Gate Wave 2 with exact gap-fill audits

Add `pbs/audit_gapfill.pbs` that runs:

```bash
set -euo pipefail

ROOT=/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability
PYTHON=/g/data/yx97/softwares/geo_env/bin/python

"${PYTHON}" "${ROOT}/11_audit_outputs.py" \
  --level gapfill --ndvi-source modis
"${PYTHON}" "${ROOT}/11_audit_outputs.py" \
  --level gapfill --ndvi-source viirs
```

Submit it behind all three array parent IDs returned by `qsub`:

```bash
gapfill_audit=$(qsub \
  -W "depend=afterok:${gapfill_dependencies}" \
  "${ROOT}/pbs/audit_gapfill.pbs")
```

## Manual checkpoint after Wave 1

Before submitting fusion:

```bash
qstat -swx "${gapfill_audit}"

tail -n 100 "${ROOT}"/logs/*gapfill*

cat /g/data/ym05/agri_drought/global_transferability/final_audit_modis.csv
cat /g/data/ym05/agri_drought/global_transferability/final_audit_viirs.csv
```

Confirm:

- both audit CSVs contain one `passed,ok` record;
- no gap-fill inventory contains `status=failed`;
- full-buffer inventories exist for all 15 site/series combinations;
- observed pixels were preserved;
- masks contain only zero and one;
- scratch storage has sufficient headroom for fusion outputs and model caches;
- the measured gap-fill runtime and memory remain within the requested
  resources.

## Wave 2 submission

### 6. Gate production with corrected fusion pilots

Run two US-Mo3 LST pilot dates on opposite sides of a calendar-year boundary
that share the same Landsat reference pair. Run the second after the first and
require it to report `cache_status=loaded`. In parallel, run a late-2023
CH-Oe2 MODIS-NDVI target and require `outside_reference_support`, confirming
that the no-extrapolation policy remains active. Also run CH-Oe2 VIIRS-NDVI
for 2016-11-21, which lies in the interval affected by the earlier
zero-overlap reference, and require positive joint reference support plus
valid gap-filled and masked outputs.

`pbs/audit_fusion_pilot.pbs` runs `14_validate_fusion_wave2.py` after these
pilots. Production fusion depends on this audit.

### 7. Run fusion as one full-period throttled array

`pbs/fusion_full_array.pbs` maps the indices as follows:

```text
1–3  LST × CH-Oe2, US-Mo3, CN-Dmn
4–6  MODIS NDVI × CH-Oe2, US-Mo3, CN-Dmn
7–9  VIIRS NDVI × CH-Oe2, US-Mo3, CN-Dmn
```

Every task covers 2015-08-01 through 2024-03-31. Reference selection and pair
construction use this entire buffered archive, so Landsat pairs can span
calendar years without special handling. The raw Landsat clear-fraction
threshold is 0.80. Each prediction is written twice:

- `fused_gapfilled`, bounded to the physical variable range without applying
  the daily raw MODIS/VIIRS mask; and
- `fused_masked`, containing the same prediction restricted to that raw mask.

High-resolution dSMADI uses `fused_gapfilled` by default. Each fusion subjob
requests 25 CPUs, matching the 25 spatial patches in the 5-by-5 ubESTARFM
tiling. Keep `target_batch_size=16`: it controls simultaneous target dates
and associated memory independently of the spatial worker count.

Submit no more than three complete-period fusion subjobs concurrently:

```bash
fusion_array=$(qsub \
  -W "depend=afterok:${fusion_pilot_audit}" \
  -J "1-9%3" \
  "${ROOT}/pbs/fusion_full_array.pbs")
```

Each site/target/source case has its own cache tree, so these nine jobs do not
contend for the same model. The array size of nine conforms to Gadi's
configured maximum array size of ten.

### 8. Audit all fusion products

`pbs/audit_fusion.pbs` runs:

```bash
set -euo pipefail

ROOT=/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability
PYTHON=/g/data/yx97/softwares/geo_env/bin/python

"${PYTHON}" "${ROOT}/11_audit_outputs.py" \
  --level fusion --ndvi-source modis
"${PYTHON}" "${ROOT}/11_audit_outputs.py" \
  --level fusion --ndvi-source viirs
```

Submit:

```bash
fusion_audit=$(qsub \
  -W "depend=afterany:${fusion_array}" \
  "${ROOT}/pbs/audit_fusion.pbs")
```

`afterany` ensures that the audit runs even if an array element fails. SMADI
uses `afterok` on this audit, so incomplete fusion cannot release downstream
processing.

### 9. Compute SMADI with a six-task array

`pbs/smadi_array.pbs` maps:

```text
1–3  MODIS × CH-Oe2, US-Mo3, CN-Dmn
4–6  VIIRS × CH-Oe2, US-Mo3, CN-Dmn
```

Each subjob should run the existing `compute_smadi.pbs` logic. Limit this
memory- and I/O-heavy stage to two concurrent subjobs initially:

```bash
smadi_array=$(qsub \
  -W "depend=afterok:${fusion_audit}" \
  -J "1-6%2" \
  "${ROOT}/pbs/smadi_array.pbs")
```

### 10. Submit both evaluations together

```bash
evaluation_modis=$(qsub \
  -W "depend=afterok:${smadi_array}" \
  -v "NDVI_SOURCE=modis" \
  "${ROOT}/pbs/evaluate.pbs")

evaluation_viirs=$(qsub \
  -W "depend=afterok:${smadi_array}" \
  -v "NDVI_SOURCE=viirs" \
  "${ROOT}/pbs/evaluate.pbs")
```

Each evaluation job produces the three requested correlations, plots the
results, and runs the final exact evaluation audit.

## Optional one-command submission driver

Use `submit_wave2.sh`, which:

1. uses `set -euo pipefail`;
2. submits each stage with `qsub`;
3. captures every returned job ID;
4. passes those exact IDs to `afterok`, with `afterany` used only to launch
   the failure-detecting full fusion audit;
5. writes a timestamped job manifest under `logs/`;
6. prints the dependency graph and monitoring commands; and
7. gates production on the fusion pilot audit.

After the manual Wave 1 checkpoint:

```bash
bash submit_wave2.sh --dry-run
bash submit_wave2.sh
```

## Why fixed delays are not recommended

A delayed submission such as:

```bash
qsub -a 202607270900 job.pbs
```

only says that the job cannot start before that time. It does not prove that
its inputs are complete or that upstream jobs succeeded.

Combining time and dependency is valid:

```bash
qsub \
  -a 202607270900 \
  -W "depend=afterok:${parent_job_id}" \
  job.pbs
```

In that case, both conditions must be satisfied. This is useful for a planned
maintenance window or a deliberate project-quota schedule, but not for normal
workflow sequencing.

Do not put a long `sleep` at the start of a PBS script. Once the job begins,
the requested CPUs and memory are allocated while it sleeps, wasting
walltime and service units.

## Failure and restart policy

- Use `afterok` for scientific stage gates. Use `afterany` only for an audit
  that must inspect and report a failed upstream array.
- If any parent exits nonzero, do not release downstream jobs manually until
  the failure has been understood and fixed.
- Rerun only the failed full-period array indices or downstream jobs.
- All workflow scripts are restartable and validate existing outputs.
- Rerun the relevant audit before releasing the next stage.
- Preserve the original job manifest and create a new recovery manifest.
- Do not use `--overwrite` unless an existing validated product is known to be
  scientifically or structurally wrong.

Useful commands:

```bash
qstat -u "$USER"
qstat -swx JOB_ID
qstat -fx JOB_ID
```

For an array, inspect individual subjobs and logs before rerunning a failed
index.

## Immediate next action

The immediate blocker is ERA5-Land. The safest next action is:

1. add the small raw-audit, gap-fill-array, and gap-fill-audit wrappers;
2. add the dependency-aware submission driver;
3. validate all new shell scripts with `bash -n`;
4. submit Wave 1;
5. monitor the first ERA5 year from each site;
6. allow the dependency chain to continue only if all ERA5 arrays and the raw
   audit succeed; and
7. review the complete gap-fill audit before submitting Wave 2.

No Gadi jobs should be submitted until the wrapper scripts and job-ID manifest
logic have been reviewed.
