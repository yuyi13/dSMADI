#!/usr/bin/env bash
# Script: submit_mcd43a4_all_processed_restart.sh
# Objective: Submit the targeted MCD43A4 all-processed-QA reprocessing dependency graph.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-08-20
# Last updated: 2026-08-25
# Inputs: Updated MCD43A4 policy code, retained non-NDVI inputs, PBS wrappers, qsub access, and optional --dry-run.
# Outputs: Submitted PBS jobs and a timestamped restart manifest under the global logs directory.
# Usage: bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/submit_mcd43a4_all_processed_restart.sh [--dry-run]
# Requirements: Bash, PBS Pro qsub, Earth Engine credentials, gdata/ym05, gdata/yx97, scratch/os22

set -euo pipefail

ROOT="/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability"
LOG_ROOT="${ROOT}/logs"
DRY_RUN="false"

if [[ "${1:-}" == "--dry-run" ]]; then
  DRY_RUN="true"
elif [[ -n "${1:-}" ]]; then
  echo "Usage: $0 [--dry-run]" >&2
  exit 2
fi

required_scripts=(
  "${ROOT}/01_download_gee.py"
  "${ROOT}/06_gapfill_fusion_inputs.py"
  "${ROOT}/07_fuse.py"
  "${ROOT}/08_compute_smadi.R"
  "${ROOT}/11_audit_outputs.py"
  "${ROOT}/15_audit_smadi_inputs.py"
  "${ROOT}/pbs/test_wave2.pbs"
  "${ROOT}/pbs/download_gee.pbs"
  "${ROOT}/pbs/audit_raw.pbs"
  "${ROOT}/pbs/gapfill_site.pbs"
  "${ROOT}/pbs/audit_gapfill.pbs"
  "${ROOT}/pbs/audit_smadi_inputs.pbs"
  "${ROOT}/pbs/fuse_site.pbs"
  "${ROOT}/pbs/audit_fusion.pbs"
  "${ROOT}/pbs/compute_smadi.pbs"
  "${ROOT}/pbs/evaluate.pbs"
)
for script in "${required_scripts[@]}"; do
  if [[ ! -r "${script}" ]]; then
    echo "Missing required restart script: ${script}" >&2
    exit 2
  fi
done
if ! command -v qsub >/dev/null; then
  echo "Required command is unavailable: qsub" >&2
  exit 2
fi
if ! grep -Fqx \
  "  mcd43a4_mandatory_qa: full_and_magnitude_inversions" \
  "${ROOT}/workflow_config.yaml"; then
  echo "MCD43A4 all-processed quality policy is not configured." >&2
  exit 2
fi

mkdir -p "${LOG_ROOT}"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
manifest="${LOG_ROOT}/mcd43a4_all_processed_restart_${timestamp}.csv"
if [[ "${DRY_RUN}" == "false" ]]; then
  printf "stage,job_id,dependency\n" > "${manifest}"
fi

record_job() {
  local stage="$1"
  local job_id="$2"
  local dependency="$3"
  if [[ "${DRY_RUN}" == "false" ]]; then
    printf "%s,%s,%s\n" \
      "${stage}" "${job_id}" "${dependency}" >> "${manifest}"
  fi
}

submit_job() {
  local stage="$1"
  local dependency="$2"
  shift 2
  if [[ "${DRY_RUN}" == "true" ]]; then
    printf "DRY RUN %-27s qsub" "${stage}" >&2
    printf " %q" "$@" >&2
    printf "\n" >&2
    printf "dryrun_%s" "${stage}"
    return 0
  fi

  local job_id
  job_id=$(qsub "$@")
  if [[ ! "${job_id}" =~ ^[0-9]+(\[\])?\.[A-Za-z0-9._-]+$ ]]; then
    echo "Unexpected qsub response for ${stage}: ${job_id}" >&2
    exit 2
  fi
  record_job "${stage}" "${job_id}" "${dependency}"
  echo "Submitted ${stage}: ${job_id}" >&2
  printf "%s" "${job_id}"
}

test_gate=$(submit_job \
  "mcd43_test_gate" \
  "" \
  -N "gm43_test" \
  "${ROOT}/pbs/test_wave2.pbs")

download_ch=$(submit_job \
  "download_modis_ndvi_ch" \
  "${test_gate}" \
  -N "gm43_dl_ch" \
  -W "depend=afterok:${test_gate}" \
  -v "SITE_ID=CH-Oe2,PRODUCT=modis_ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/download_gee.pbs")
download_us=$(submit_job \
  "download_modis_ndvi_us" \
  "${test_gate}" \
  -N "gm43_dl_us" \
  -W "depend=afterok:${test_gate}" \
  -v "SITE_ID=US-Mo3,PRODUCT=modis_ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/download_gee.pbs")
download_cn=$(submit_job \
  "download_modis_ndvi_cn" \
  "${test_gate}" \
  -N "gm43_dl_cn" \
  -W "depend=afterok:${test_gate}" \
  -v "SITE_ID=CN-Dmn,PRODUCT=modis_ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/download_gee.pbs")

download_dependencies="${download_ch}:${download_us}:${download_cn}"
raw_audit=$(submit_job \
  "raw_audit" \
  "${download_dependencies}" \
  -N "gm43_raw_aud" \
  -W "depend=afterany:${download_dependencies}" \
  "${ROOT}/pbs/audit_raw.pbs")

gapfill_ch_001=$(submit_job \
  "gapfill_ch_0p001" \
  "${raw_audit}" \
  -N "gm43_gch1" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CH-Oe2,SERIES=modis_ndvi,TARGET_RESOLUTION=0.001,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")
gapfill_us_001=$(submit_job \
  "gapfill_us_0p001" \
  "${raw_audit}" \
  -N "gm43_gus1" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=US-Mo3,SERIES=modis_ndvi,TARGET_RESOLUTION=0.001,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")
gapfill_cn_001=$(submit_job \
  "gapfill_cn_0p001" \
  "${raw_audit}" \
  -N "gm43_gcn1" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CN-Dmn,SERIES=modis_ndvi,TARGET_RESOLUTION=0.001,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")

gapfill_ch_005=$(submit_job \
  "gapfill_ch_0p05" \
  "${raw_audit}" \
  -N "gm43_gch5" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CH-Oe2,SERIES=modis_ndvi,TARGET_RESOLUTION=0.05,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")
gapfill_us_005=$(submit_job \
  "gapfill_us_0p05" \
  "${raw_audit}" \
  -N "gm43_gus5" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=US-Mo3,SERIES=modis_ndvi,TARGET_RESOLUTION=0.05,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")
gapfill_cn_005=$(submit_job \
  "gapfill_cn_0p05" \
  "${raw_audit}" \
  -N "gm43_gcn5" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CN-Dmn,SERIES=modis_ndvi,TARGET_RESOLUTION=0.05,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")

gapfill_001_dependencies="${gapfill_ch_001}:${gapfill_us_001}:${gapfill_cn_001}"
gapfill_audit=$(submit_job \
  "gapfill_audit" \
  "${gapfill_001_dependencies}" \
  -N "gm43_gap_aud" \
  -W "depend=afterany:${gapfill_001_dependencies}" \
  "${ROOT}/pbs/audit_gapfill.pbs")

gapfill_005_dependencies="${gapfill_ch_005}:${gapfill_us_005}:${gapfill_cn_005}"
smadi_input_audit=$(submit_job \
  "smadi_input_audit" \
  "${gapfill_005_dependencies}" \
  -N "gm43_smi_aud" \
  -W "depend=afterany:${gapfill_005_dependencies}" \
  "${ROOT}/pbs/audit_smadi_inputs.pbs")

fusion_ch=$(submit_job \
  "fusion_modis_ndvi_ch" \
  "${gapfill_audit}" \
  -N "gm43_fus_ch" \
  -W "depend=afterok:${gapfill_audit}" \
  -v "SITE_ID=CH-Oe2,NDVI_SOURCE=modis,FUSION_TARGET=ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/fuse_site.pbs")
fusion_us=$(submit_job \
  "fusion_modis_ndvi_us" \
  "${gapfill_audit}" \
  -N "gm43_fus_us" \
  -W "depend=afterok:${gapfill_audit}" \
  -v "SITE_ID=US-Mo3,NDVI_SOURCE=modis,FUSION_TARGET=ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/fuse_site.pbs")
fusion_cn=$(submit_job \
  "fusion_modis_ndvi_cn" \
  "${gapfill_audit}" \
  -N "gm43_fus_cn" \
  -W "depend=afterok:${gapfill_audit}" \
  -v "SITE_ID=CN-Dmn,NDVI_SOURCE=modis,FUSION_TARGET=ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/fuse_site.pbs")

fusion_dependencies="${fusion_ch}:${fusion_us}:${fusion_cn}"
fusion_audit=$(submit_job \
  "fusion_audit" \
  "${fusion_dependencies}" \
  -N "gm43_fus_aud" \
  -W "depend=afterany:${fusion_dependencies}" \
  "${ROOT}/pbs/audit_fusion.pbs")

smadi_dependencies="${fusion_audit}:${smadi_input_audit}"
smadi_ch=$(submit_job \
  "smadi_modis_ch" \
  "${smadi_dependencies}" \
  -N "gm43_sm_ch" \
  -W "depend=afterok:${smadi_dependencies}" \
  -v "SITE_ID=CH-Oe2,NDVI_SOURCE=modis,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs")
smadi_us=$(submit_job \
  "smadi_modis_us" \
  "${smadi_dependencies}" \
  -N "gm43_sm_us" \
  -W "depend=afterok:${smadi_dependencies}" \
  -v "SITE_ID=US-Mo3,NDVI_SOURCE=modis,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs")
smadi_cn=$(submit_job \
  "smadi_modis_cn" \
  "${smadi_dependencies}" \
  -N "gm43_sm_cn" \
  -W "depend=afterok:${smadi_dependencies}" \
  -v "SITE_ID=CN-Dmn,NDVI_SOURCE=modis,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs")

smadi_jobs="${smadi_ch}:${smadi_us}:${smadi_cn}"
evaluation=$(submit_job \
  "evaluation_modis" \
  "${smadi_jobs}" \
  -N "gm43_eval" \
  -W "depend=afterok:${smadi_jobs}" \
  -v "NDVI_SOURCE=modis" \
  "${ROOT}/pbs/evaluate.pbs")

if [[ "${DRY_RUN}" == "true" ]]; then
  echo "MCD43A4 all-processed restart dry run completed; no jobs were submitted."
else
  echo "MCD43A4 all-processed restart graph submitted."
  echo "Manifest: ${manifest}"
  echo "Final evaluation job: ${evaluation}"
  echo "Monitor: qstat -u ${USER}"
fi
