#!/usr/bin/env bash
# Script: submit_vnp43ia4_all_processed_restart.sh
# Objective: Extend a held MCD43A4 restart with VNP43IA4 all-processed-QA reprocessing and shared audits.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-08-20
# Last updated: 2026-08-25
# Inputs: MODIS_MANIFEST, updated VNP43IA4 policy code, retained non-NDVI inputs, qsub/qalter access, and optional --dry-run.
# Outputs: Submitted VIIRS PBS jobs, extended shared audit dependencies, and a timestamped restart manifest.
# Usage: MODIS_MANIFEST=/path/to/modis_restart.csv bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/submit_vnp43ia4_all_processed_restart.sh [--dry-run]
# Requirements: Bash, PBS Pro qsub/qalter/qstat, Earth Engine credentials, gdata/ym05, gdata/yx97, scratch/os22

set -euo pipefail

ROOT="/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability"
LOG_ROOT="${ROOT}/logs"
DRY_RUN="false"
MODIS_MANIFEST="${MODIS_MANIFEST:-}"

if [[ "${1:-}" == "--dry-run" ]]; then
  DRY_RUN="true"
elif [[ -n "${1:-}" ]]; then
  echo "Usage: $0 [--dry-run]" >&2
  exit 2
fi
if [[ ! -s "${MODIS_MANIFEST}" ]]; then
  echo "Set MODIS_MANIFEST to the active MODIS restart manifest." >&2
  exit 2
fi

required_scripts=(
  "${ROOT}/01_download_gee.py"
  "${ROOT}/06_gapfill_fusion_inputs.py"
  "${ROOT}/07_fuse.py"
  "${ROOT}/08_compute_smadi.R"
  "${ROOT}/11_audit_outputs.py"
  "${ROOT}/15_audit_smadi_inputs.py"
  "${ROOT}/pbs/download_gee.pbs"
  "${ROOT}/pbs/audit_raw.pbs"
  "${ROOT}/pbs/gapfill_site.pbs"
  "${ROOT}/pbs/fuse_site.pbs"
  "${ROOT}/pbs/compute_smadi.pbs"
  "${ROOT}/pbs/evaluate.pbs"
)
for script in "${required_scripts[@]}"; do
  if [[ ! -r "${script}" ]]; then
    echo "Missing required restart script: ${script}" >&2
    exit 2
  fi
done
for command_name in qsub qalter qstat; do
  if ! command -v "${command_name}" >/dev/null; then
    echo "Required command is unavailable: ${command_name}" >&2
    exit 2
  fi
done
if ! grep -Fqx \
  "  vnp43ia4_mandatory_qa: full_and_magnitude_inversions" \
  "${ROOT}/workflow_config.yaml"; then
  echo "VNP43IA4 all-processed quality policy is not configured." >&2
  exit 2
fi

manifest_job() {
  local stage="$1"
  local job_id
  job_id=$(awk -F, -v expected="${stage}" '
    $1 == expected {print $2}
  ' "${MODIS_MANIFEST}")
  if [[ ! "${job_id}" =~ ^[0-9]+(\[\])?\.[A-Za-z0-9._-]+$ ]]; then
    echo "Missing or invalid ${stage} job in ${MODIS_MANIFEST}." >&2
    exit 2
  fi
  printf "%s" "${job_id}"
}

test_gate=$(manifest_job "mcd43_test_gate")
modis_gapfill_ch_001=$(manifest_job "gapfill_ch_0p001")
modis_gapfill_us_001=$(manifest_job "gapfill_us_0p001")
modis_gapfill_cn_001=$(manifest_job "gapfill_cn_0p001")
modis_gapfill_ch_005=$(manifest_job "gapfill_ch_0p05")
modis_gapfill_us_005=$(manifest_job "gapfill_us_0p05")
modis_gapfill_cn_005=$(manifest_job "gapfill_cn_0p05")
gapfill_audit=$(manifest_job "gapfill_audit")
smadi_input_audit=$(manifest_job "smadi_input_audit")
modis_fusion_ch=$(manifest_job "fusion_modis_ndvi_ch")
modis_fusion_us=$(manifest_job "fusion_modis_ndvi_us")
modis_fusion_cn=$(manifest_job "fusion_modis_ndvi_cn")
fusion_audit=$(manifest_job "fusion_audit")

for job_id in \
  "${test_gate}" \
  "${gapfill_audit}" \
  "${smadi_input_audit}" \
  "${fusion_audit}"; do
  if ! qstat "${job_id}" >/dev/null 2>&1; then
    echo "Required active MODIS job is unavailable: ${job_id}" >&2
    exit 2
  fi
done

mkdir -p "${LOG_ROOT}"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
manifest="${LOG_ROOT}/vnp43ia4_all_processed_restart_${timestamp}.csv"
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

extend_audit_dependency() {
  local stage="$1"
  local job_id="$2"
  local dependency="$3"
  if [[ "${DRY_RUN}" == "true" ]]; then
    printf "DRY RUN %-27s qalter -W %q %q\n" \
      "${stage}" "depend=afterany:${dependency}" "${job_id}" >&2
    return 0
  fi
  qalter -W "depend=afterany:${dependency}" "${job_id}"
  record_job "${stage}" "${job_id}" "${dependency}"
  echo "Extended ${stage}: ${job_id}" >&2
}

download_ch=$(submit_job \
  "download_viirs_ndvi_ch" \
  "${test_gate}" \
  -N "gv43_dl_ch" \
  -W "depend=afterok:${test_gate}" \
  -v "SITE_ID=CH-Oe2,PRODUCT=viirs_ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/download_gee.pbs")
download_us=$(submit_job \
  "download_viirs_ndvi_us" \
  "${test_gate}" \
  -N "gv43_dl_us" \
  -W "depend=afterok:${test_gate}" \
  -v "SITE_ID=US-Mo3,PRODUCT=viirs_ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/download_gee.pbs")
download_cn=$(submit_job \
  "download_viirs_ndvi_cn" \
  "${test_gate}" \
  -N "gv43_dl_cn" \
  -W "depend=afterok:${test_gate}" \
  -v "SITE_ID=CN-Dmn,PRODUCT=viirs_ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/download_gee.pbs")

download_dependencies="${download_ch}:${download_us}:${download_cn}"
raw_audit=$(submit_job \
  "raw_audit_after_viirs" \
  "${download_dependencies}" \
  -N "gv43_raw_aud" \
  -W "depend=afterany:${download_dependencies}" \
  "${ROOT}/pbs/audit_raw.pbs")

gapfill_ch_001=$(submit_job \
  "gapfill_viirs_ch_0p001" \
  "${raw_audit}" \
  -N "gv43_gch1" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CH-Oe2,SERIES=viirs_ndvi,TARGET_RESOLUTION=0.001,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")
gapfill_us_001=$(submit_job \
  "gapfill_viirs_us_0p001" \
  "${raw_audit}" \
  -N "gv43_gus1" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=US-Mo3,SERIES=viirs_ndvi,TARGET_RESOLUTION=0.001,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")
gapfill_cn_001=$(submit_job \
  "gapfill_viirs_cn_0p001" \
  "${raw_audit}" \
  -N "gv43_gcn1" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CN-Dmn,SERIES=viirs_ndvi,TARGET_RESOLUTION=0.001,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")

gapfill_ch_005=$(submit_job \
  "gapfill_viirs_ch_0p05" \
  "${raw_audit}" \
  -N "gv43_gch5" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CH-Oe2,SERIES=viirs_ndvi,TARGET_RESOLUTION=0.05,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")
gapfill_us_005=$(submit_job \
  "gapfill_viirs_us_0p05" \
  "${raw_audit}" \
  -N "gv43_gus5" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=US-Mo3,SERIES=viirs_ndvi,TARGET_RESOLUTION=0.05,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")
gapfill_cn_005=$(submit_job \
  "gapfill_viirs_cn_0p05" \
  "${raw_audit}" \
  -N "gv43_gcn5" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CN-Dmn,SERIES=viirs_ndvi,TARGET_RESOLUTION=0.05,OVERWRITE=true" \
  "${ROOT}/pbs/gapfill_site.pbs")

all_gapfill_001=(
  "${modis_gapfill_ch_001}"
  "${modis_gapfill_us_001}"
  "${modis_gapfill_cn_001}"
  "${gapfill_ch_001}"
  "${gapfill_us_001}"
  "${gapfill_cn_001}"
)
all_gapfill_001_dependencies=$(IFS=:; printf "%s" "${all_gapfill_001[*]}")
extend_audit_dependency \
  "extend_gapfill_audit" \
  "${gapfill_audit}" \
  "${all_gapfill_001_dependencies}"

all_gapfill_005=(
  "${modis_gapfill_ch_005}"
  "${modis_gapfill_us_005}"
  "${modis_gapfill_cn_005}"
  "${gapfill_ch_005}"
  "${gapfill_us_005}"
  "${gapfill_cn_005}"
)
all_gapfill_005_dependencies=$(IFS=:; printf "%s" "${all_gapfill_005[*]}")
extend_audit_dependency \
  "extend_smadi_input_audit" \
  "${smadi_input_audit}" \
  "${all_gapfill_005_dependencies}"

fusion_ch=$(submit_job \
  "fusion_viirs_ndvi_ch" \
  "${gapfill_audit}" \
  -N "gv43_fus_ch" \
  -W "depend=afterok:${gapfill_audit}" \
  -v "SITE_ID=CH-Oe2,NDVI_SOURCE=viirs,FUSION_TARGET=ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/fuse_site.pbs")
fusion_us=$(submit_job \
  "fusion_viirs_ndvi_us" \
  "${gapfill_audit}" \
  -N "gv43_fus_us" \
  -W "depend=afterok:${gapfill_audit}" \
  -v "SITE_ID=US-Mo3,NDVI_SOURCE=viirs,FUSION_TARGET=ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/fuse_site.pbs")
fusion_cn=$(submit_job \
  "fusion_viirs_ndvi_cn" \
  "${gapfill_audit}" \
  -N "gv43_fus_cn" \
  -W "depend=afterok:${gapfill_audit}" \
  -v "SITE_ID=CN-Dmn,NDVI_SOURCE=viirs,FUSION_TARGET=ndvi,OVERWRITE=true" \
  "${ROOT}/pbs/fuse_site.pbs")

all_fusion=(
  "${modis_fusion_ch}"
  "${modis_fusion_us}"
  "${modis_fusion_cn}"
  "${fusion_ch}"
  "${fusion_us}"
  "${fusion_cn}"
)
all_fusion_dependencies=$(IFS=:; printf "%s" "${all_fusion[*]}")
extend_audit_dependency \
  "extend_fusion_audit" \
  "${fusion_audit}" \
  "${all_fusion_dependencies}"

smadi_dependencies="${fusion_audit}:${smadi_input_audit}"
smadi_ch=$(submit_job \
  "smadi_viirs_ch" \
  "${smadi_dependencies}" \
  -N "gv43_sm_ch" \
  -W "depend=afterok:${smadi_dependencies}" \
  -v "SITE_ID=CH-Oe2,NDVI_SOURCE=viirs,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs")
smadi_us=$(submit_job \
  "smadi_viirs_us" \
  "${smadi_dependencies}" \
  -N "gv43_sm_us" \
  -W "depend=afterok:${smadi_dependencies}" \
  -v "SITE_ID=US-Mo3,NDVI_SOURCE=viirs,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs")
smadi_cn=$(submit_job \
  "smadi_viirs_cn" \
  "${smadi_dependencies}" \
  -N "gv43_sm_cn" \
  -W "depend=afterok:${smadi_dependencies}" \
  -v "SITE_ID=CN-Dmn,NDVI_SOURCE=viirs,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs")

smadi_jobs="${smadi_ch}:${smadi_us}:${smadi_cn}"
evaluation=$(submit_job \
  "evaluation_viirs" \
  "${smadi_jobs}" \
  -N "gv43_eval" \
  -W "depend=afterok:${smadi_jobs}" \
  -v "NDVI_SOURCE=viirs" \
  "${ROOT}/pbs/evaluate.pbs")

if [[ "${DRY_RUN}" == "true" ]]; then
  echo "VNP43IA4 all-processed restart dry run completed; no jobs were changed."
else
  echo "VNP43IA4 restart submitted and shared audits extended."
  echo "Manifest: ${manifest}"
  echo "Shared gap-fill audit: ${gapfill_audit}"
  echo "Shared fusion audit: ${fusion_audit}"
  echo "Final VIIRS evaluation job: ${evaluation}"
  echo "Monitor: qstat -u ${USER}"
fi
