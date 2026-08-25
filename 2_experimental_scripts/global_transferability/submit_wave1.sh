#!/usr/bin/env bash
# Script: submit_wave1.sh
# Objective: Submit the ERA5-to-gap-fill-audit Wave 1 PBS dependency graph and record every job ID.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-07-26
# Last updated: 2026-08-25
# Inputs: Validated Wave 1 PBS wrappers, qsub access, Earth Engine credentials, and optional --dry-run.
# Outputs: Submitted PBS jobs and a timestamped CSV job manifest under the global logs directory.
# Usage: bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/submit_wave1.sh [--dry-run]
# Requirements: Bash, PBS Pro qsub, authenticated Earth Engine account, yx97 project membership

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
  "${ROOT}/pbs/download_era5_netrad.pbs"
  "${ROOT}/pbs/audit_raw.pbs"
  "${ROOT}/pbs/prepare_site.pbs"
  "${ROOT}/pbs/gapfill_array.pbs"
  "${ROOT}/pbs/audit_gapfill.pbs"
)
for script in "${required_scripts[@]}"; do
  if [[ ! -r "${script}" ]]; then
    echo "Missing required PBS script: ${script}" >&2
    exit 2
  fi
done
if ! command -v qsub >/dev/null; then
  echo "qsub is unavailable." >&2
  exit 2
fi
if [[ ! -r /home/603/yy4778/.config/earthengine/credentials ]]; then
  echo "Earth Engine credentials are unavailable." >&2
  exit 2
fi

mkdir -p "${LOG_ROOT}"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
manifest="${LOG_ROOT}/wave1_submission_${timestamp}.csv"

if [[ "${DRY_RUN}" == "false" ]]; then
  printf "stage,job_id\n" > "${manifest}"
fi

record_job() {
  local stage="$1"
  local job_id="$2"
  if [[ "${DRY_RUN}" == "false" ]]; then
    printf "%s,%s\n" "${stage}" "${job_id}" >> "${manifest}"
  fi
}

submit_job() {
  local stage="$1"
  shift
  if [[ "${DRY_RUN}" == "true" ]]; then
    printf "DRY RUN %-18s qsub" "${stage}" >&2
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
  record_job "${stage}" "${job_id}"
  echo "Submitted ${stage}: ${job_id}" >&2
  printf "%s" "${job_id}"
}

era_ch=$(submit_job \
  "era5_ch_oe2" \
  -N "g_era_ch" \
  -v "SITE_ID=CH-Oe2" \
  "${ROOT}/pbs/download_era5_netrad.pbs")

era_us=$(submit_job \
  "era5_us_mo3" \
  -N "g_era_us" \
  -v "SITE_ID=US-Mo3" \
  "${ROOT}/pbs/download_era5_netrad.pbs")

era_cn=$(submit_job \
  "era5_cn_dmn" \
  -N "g_era_cn" \
  -v "SITE_ID=CN-Dmn" \
  "${ROOT}/pbs/download_era5_netrad.pbs")

era_dependencies="${era_ch}:${era_us}:${era_cn}"
raw_audit=$(submit_job \
  "raw_audit" \
  -N "g_raw_audit" \
  -W "depend=afterok:${era_dependencies}" \
  "${ROOT}/pbs/audit_raw.pbs")

prepare_ch=$(submit_job \
  "prepare_ch_oe2" \
  -N "g_prep_ch" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CH-Oe2" \
  "${ROOT}/pbs/prepare_site.pbs")

prepare_us=$(submit_job \
  "prepare_us_mo3" \
  -N "g_prep_us" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=US-Mo3" \
  "${ROOT}/pbs/prepare_site.pbs")

prepare_cn=$(submit_job \
  "prepare_cn_dmn" \
  -N "g_prep_cn" \
  -W "depend=afterok:${raw_audit}" \
  -v "SITE_ID=CN-Dmn" \
  "${ROOT}/pbs/prepare_site.pbs")

prepare_dependencies="${prepare_ch}:${prepare_us}:${prepare_cn}"
gapfill_batch_1=$(submit_job \
  "gapfill_batch_1" \
  -N "g_gap_1" \
  -W "depend=afterok:${prepare_dependencies}" \
  -J "1-5%1" \
  -v "GAPFILL_OFFSET=0" \
  "${ROOT}/pbs/gapfill_array.pbs")

gapfill_batch_2=$(submit_job \
  "gapfill_batch_2" \
  -N "g_gap_2" \
  -W "depend=afterok:${prepare_dependencies}" \
  -J "1-5%1" \
  -v "GAPFILL_OFFSET=5" \
  "${ROOT}/pbs/gapfill_array.pbs")

gapfill_batch_3=$(submit_job \
  "gapfill_batch_3" \
  -N "g_gap_3" \
  -W "depend=afterok:${prepare_dependencies}" \
  -J "1-5%1" \
  -v "GAPFILL_OFFSET=10" \
  "${ROOT}/pbs/gapfill_array.pbs")

gapfill_dependencies="${gapfill_batch_1}:${gapfill_batch_2}:${gapfill_batch_3}"
gapfill_audit=$(submit_job \
  "gapfill_audit" \
  -N "g_gap_audit" \
  -W "depend=afterok:${gapfill_dependencies}" \
  "${ROOT}/pbs/audit_gapfill.pbs")

if [[ "${DRY_RUN}" == "true" ]]; then
  echo "Wave 1 dry run completed; no jobs were submitted."
else
  echo "Wave 1 submitted."
  echo "Manifest: ${manifest}"
  echo "Final Wave 1 gate: ${gapfill_audit}"
  echo "Monitor: qstat -u ${USER}"
  echo "Inspect gate: qstat -fx ${gapfill_audit}"
fi
