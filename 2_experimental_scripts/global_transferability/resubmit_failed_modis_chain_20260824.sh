#!/usr/bin/env bash
# Script: resubmit_failed_modis_chain_20260824.sh
# Objective: Restart the timed-out CH LST fusion and rebuild its MODIS-only audit, SMADI, and evaluation dependency chain.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-08-24
# Last updated: 2026-08-25
# Inputs: Valid SG31/SG3M gap-fill products, completed US/CN LST and MODIS NDVI fusions, PBS access, and current yx97 quota.
# Outputs: A dependency-linked normal-queue recovery chain and timestamped submission manifest in the global logs directory.
# Usage: bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/resubmit_failed_modis_chain_20260824.sh [--dry-run]
# Requirements: Bash, PBS Pro, nci_account, project yx97, gdata/ym05, gdata/yx97, scratch/os22

set -euo pipefail

ROOT="/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability"
LOG_ROOT="${ROOT}/logs"
PROJECT="yx97"
DRY_RUN="false"
MAX_SU="481.00"
MIN_HEADROOM_SU="100"

if [[ "${1:-}" == "--dry-run" ]]; then
  DRY_RUN="true"
elif [[ -n "${1:-}" ]]; then
  echo "Usage: $0 [--dry-run]" >&2
  exit 2
fi

required_scripts=(
  "${ROOT}/07_fuse.py"
  "${ROOT}/08_compute_smadi.R"
  "${ROOT}/11_audit_outputs.py"
  "${ROOT}/pbs/fuse_site.pbs"
  "${ROOT}/pbs/audit_fusion.pbs"
  "${ROOT}/pbs/compute_smadi.pbs"
  "${ROOT}/pbs/evaluate.pbs"
)
for script in "${required_scripts[@]}"; do
  if [[ ! -r "${script}" ]]; then
    echo "Missing required script: ${script}" >&2
    exit 2
  fi
done
for command_name in qsub qstat nci_account awk; do
  if ! command -v "${command_name}" >/dev/null; then
    echo "Required command is unavailable: ${command_name}" >&2
    exit 2
  fi
done

if qstat -u "${USER}" 2>/dev/null | grep -Eq 'r24_(flch|faud|sm|eval)'; then
  echo "A 2026-08-24 recovery job is already active; refusing duplicates." >&2
  exit 2
fi

read -r available_value available_unit < <(
  nci_account -P "${PROJECT}" |
    awk '$1 == "Avail:" {print $2, $3; exit}'
)
available_su=$(
  awk -v value="${available_value}" -v unit="${available_unit}" '
    BEGIN {
      if (unit == "KSU") {
        value *= 1000
      } else if (unit != "SU") {
        exit 2
      }
      printf "%.2f", value
    }
  '
)
if ! awk \
  -v available="${available_su}" \
  -v planned="${MAX_SU}" \
  -v margin="${MIN_HEADROOM_SU}" \
  'BEGIN {exit(available >= planned + margin ? 0 : 1)}'; then
  echo \
    "Recovery maximum ${MAX_SU} SU plus ${MIN_HEADROOM_SU} SU headroom" \
    "exceeds ${available_su} SU available." >&2
  exit 2
fi

mkdir -p "${LOG_ROOT}"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
manifest="${LOG_ROOT}/failed_modis_chain_recovery_${timestamp}.csv"
if [[ "${DRY_RUN}" == "false" ]]; then
  printf \
    "stage,job_id,dependency,queue,ncpus,mem_gb,walltime,max_su,overwrite\n" \
    > "${manifest}"
fi

submit_job() {
  local stage="$1"
  local job_name="$2"
  local dependency_type="$3"
  local dependency="$4"
  local ncpus="$5"
  local memory_gb="$6"
  local walltime="$7"
  local max_su="$8"
  local overwrite="$9"
  local variables="${10}"
  local wrapper="${11}"
  local args=(
    -P "${PROJECT}"
    -q normal
    -N "${job_name}"
    -l "ncpus=${ncpus},mem=${memory_gb}GB,walltime=${walltime}"
  )
  if [[ -n "${dependency}" ]]; then
    args+=( -W "depend=${dependency_type}:${dependency}" )
  fi
  if [[ -n "${variables}" ]]; then
    args+=( -v "${variables}" )
  fi
  args+=( "${wrapper}" )
  if [[ "${DRY_RUN}" == "true" ]]; then
    printf "DRY RUN %-22s qsub" "${stage}" >&2
    printf " %q" "${args[@]}" >&2
    printf "\n" >&2
    printf "dryrun_%s" "${stage}"
    return 0
  fi
  local job_id
  job_id=$(qsub "${args[@]}")
  if [[ ! "${job_id}" =~ ^[0-9]+\.[A-Za-z0-9._-]+$ ]]; then
    echo "Unexpected qsub response for ${stage}: ${job_id}" >&2
    exit 2
  fi
  printf "%s,%s,%s,normal,%s,%s,%s,%s,%s\n" \
    "${stage}" "${job_id}" "${dependency}" "${ncpus}" \
    "${memory_gb}" "${walltime}" "${max_su}" "${overwrite}" \
    >> "${manifest}"
  echo "Submitted ${stage}: ${job_id}" >&2
  printf "%s" "${job_id}"
}

# No OVERWRITE variable: valid outputs through 2023-08-19 are reused.
fusion_ch=$(submit_job \
  "lst_fusion_ch_retry" "r24_flch" "" "" \
  25 32 "04:00:00" "200.00" "false" \
  "SITE_ID=CH-Oe2,NDVI_SOURCE=modis,FUSION_TARGET=lst" \
  "${ROOT}/pbs/fuse_site.pbs")

fusion_audit=$(submit_job \
  "fusion_audit" "r24_faud" afterany "${fusion_ch}" \
  1 12 "02:30:00" "15.00" "false" \
  "NDVI_SOURCE=modis" "${ROOT}/pbs/audit_fusion.pbs")

smadi_ch=$(submit_job \
  "smadi_modis_ch" "r24_sm_ch" afterok "${fusion_audit}" \
  1 48 "03:30:00" "84.00" "true" \
  "SITE_ID=CH-Oe2,NDVI_SOURCE=modis,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs")
smadi_us=$(submit_job \
  "smadi_modis_us" "r24_sm_us" afterok "${fusion_audit}" \
  1 48 "03:30:00" "84.00" "true" \
  "SITE_ID=US-Mo3,NDVI_SOURCE=modis,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs")
smadi_cn=$(submit_job \
  "smadi_modis_cn" "r24_sm_cn" afterok "${fusion_audit}" \
  1 48 "03:45:00" "90.00" "true" \
  "SITE_ID=CN-Dmn,NDVI_SOURCE=modis,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs")

smadi_dependencies="${smadi_ch}:${smadi_us}:${smadi_cn}"
submit_job \
  "evaluation_modis" "r24_eval" afterok "${smadi_dependencies}" \
  4 16 "01:00:00" "8.00" "true" \
  "NDVI_SOURCE=modis" "${ROOT}/pbs/evaluate.pbs" >/dev/null

if [[ "${DRY_RUN}" == "true" ]]; then
  echo "Dry run complete; maximum recovery charge ${MAX_SU} SU." >&2
else
  echo "Recovery manifest: ${manifest}" >&2
  echo "Maximum recovery charge: ${MAX_SU} SU." >&2
fi
