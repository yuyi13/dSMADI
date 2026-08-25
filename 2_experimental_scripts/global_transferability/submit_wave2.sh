#!/usr/bin/env bash
# Script: submit_wave2.sh
# Objective: Submit the pilot-gated full-period fusion, audit, SMADI, and evaluation dependency graph.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-07-27
# Last updated: 2026-08-25
# Inputs: Accepted Wave 1 audits, Wave 2 wrappers, qsub access, and optional --dry-run.
# Outputs: Submitted PBS jobs and a timestamped Wave 2 job manifest under the global logs directory.
# Usage: bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/submit_wave2.sh [--dry-run]
# Requirements: Bash, PBS Pro qsub/qmgr, gdata/ym05, gdata/yx97, scratch/os22

set -euo pipefail

ROOT="/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability"
LOG_ROOT="${ROOT}/logs"
RESULT_ROOT="/g/data/ym05/agri_drought/global_transferability"
DRY_RUN="false"

if [[ "${1:-}" == "--dry-run" ]]; then
  DRY_RUN="true"
elif [[ -n "${1:-}" ]]; then
  echo "Usage: $0 [--dry-run]" >&2
  exit 2
fi

required_scripts=(
  "${ROOT}/07_fuse.py"
  "${ROOT}/11_audit_outputs.py"
  "${ROOT}/14_validate_fusion_wave2.py"
  "${ROOT}/15_audit_smadi_inputs.py"
  "${ROOT}/pbs/test_wave2.pbs"
  "${ROOT}/pbs/fuse_site.pbs"
  "${ROOT}/pbs/fusion_full_array.pbs"
  "${ROOT}/pbs/audit_fusion_pilot.pbs"
  "${ROOT}/pbs/audit_fusion.pbs"
  "${ROOT}/pbs/smadi_inputs_array.pbs"
  "${ROOT}/pbs/audit_smadi_inputs.pbs"
  "${ROOT}/pbs/smadi_array.pbs"
  "${ROOT}/pbs/compute_smadi.pbs"
  "${ROOT}/pbs/evaluate.pbs"
)
for script in "${required_scripts[@]}"; do
  if [[ ! -r "${script}" ]]; then
    echo "Missing required Wave 2 script: ${script}" >&2
    exit 2
  fi
done
for command_name in qsub qmgr; do
  if ! command -v "${command_name}" >/dev/null; then
    echo "Required command is unavailable: ${command_name}" >&2
    exit 2
  fi
done

max_array_size=$(
  qmgr -c "print server" |
    awk '
      $1 == "set" &&
      $2 == "server" &&
      $3 == "max_array_size" {
        print $5
      }
    '
)
if [[ ! "${max_array_size}" =~ ^[0-9]+$ ]] ||
  (( max_array_size < 9 )); then
  echo \
    "Gadi max_array_size must be at least 9; found ${max_array_size:-none}." \
    >&2
  exit 2
fi

for source in modis viirs; do
  audit_path="${RESULT_ROOT}/final_audit_${source}.csv"
  if [[ ! -s "${audit_path}" ]] ||
    ! awk -F, -v expected_source="${source}" '
      NR == 2 {
        sub(/\r$/, "", $4)
        valid = $1 == "gapfill" && $2 == expected_source &&
          $3 == "passed" && $4 == "ok"
      }
      END {
        exit(valid ? 0 : 1)
      }
    ' "${audit_path}"; then
    echo "Wave 1 audit is not an accepted gap-fill pass: ${audit_path}" >&2
    exit 2
  fi
done

for source in modis viirs; do
  provenance="${RESULT_ROOT}/provenance_${source}.txt"
  required_provenance=(
    "download_start=2015-08-01"
    "download_end=2024-03-31"
    "landsat_target_wrs_CH-Oe2=195/027"
    "landsat_target_wrs_US-Mo3=025/033"
    "landsat_target_wrs_CN-Dmn=133/033"
    "fusion_engine=python"
    "sg_polynomial_order=2"
    "sg_daily_window_days=17"
    "sg_daily_min_valid=5"
    "sg_landsat_window_scenes=5"
    "sg_landsat_min_valid=3"
    "sg_require_both_sides=true"
  )
  if [[ ! -s "${provenance}" ]]; then
    echo "Missing Wave 1 provenance: ${provenance}" >&2
    exit 2
  fi
  for required_line in "${required_provenance[@]}"; do
    if ! grep -Fqx "${required_line}" "${provenance}"; then
      echo \
        "Wave 1 provenance lacks '${required_line}': ${provenance}" \
        >&2
      exit 2
    fi
  done
done

mkdir -p "${LOG_ROOT}"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
manifest="${LOG_ROOT}/wave2_submission_${timestamp}.csv"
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
    printf "DRY RUN %-24s qsub" "${stage}" >&2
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
  "wave2_test_gate" \
  "" \
  -N "g_w2_test" \
  "${ROOT}/pbs/test_wave2.pbs")

smadi_input_array=$(submit_job \
  "smadi_input_array" \
  "${test_gate}" \
  -N "g_sm_input" \
  -W "depend=afterok:${test_gate}" \
  -J "1-9%3" \
  "${ROOT}/pbs/smadi_inputs_array.pbs")

smadi_input_audit=$(submit_job \
  "smadi_input_audit" \
  "${smadi_input_array}" \
  -N "g_sm_in_aud" \
  -W "depend=afterany:${smadi_input_array}" \
  "${ROOT}/pbs/audit_smadi_inputs.pbs")

pilot_us_2022=$(submit_job \
  "pilot_us_lst_2022" \
  "${test_gate}" \
  -N "g_fp_u22" \
  -W "depend=afterok:${test_gate}" \
  -v \
  "SITE_ID=US-Mo3,NDVI_SOURCE=modis,FUSION_TARGET=lst,START_DATE=2022-12-31,END_DATE=2022-12-31" \
  "${ROOT}/pbs/fuse_site.pbs")

pilot_us_2023=$(submit_job \
  "pilot_us_lst_2023" \
  "${pilot_us_2022}" \
  -N "g_fp_u23" \
  -W "depend=afterok:${pilot_us_2022}" \
  -v \
  "SITE_ID=US-Mo3,NDVI_SOURCE=modis,FUSION_TARGET=lst,START_DATE=2023-01-01,END_DATE=2023-01-01" \
  "${ROOT}/pbs/fuse_site.pbs")

pilot_ch_support=$(submit_job \
  "pilot_ch_support" \
  "${test_gate}" \
  -N "g_fp_ch" \
  -W "depend=afterok:${test_gate}" \
  -v \
  "SITE_ID=CH-Oe2,NDVI_SOURCE=modis,FUSION_TARGET=ndvi,START_DATE=2023-12-31,END_DATE=2023-12-31" \
  "${ROOT}/pbs/fuse_site.pbs")

pilot_ch_viirs=$(submit_job \
  "pilot_ch_viirs_overlap" \
  "${test_gate}" \
  -N "g_fp_chv" \
  -W "depend=afterok:${test_gate}" \
  -v \
  "SITE_ID=CH-Oe2,NDVI_SOURCE=viirs,FUSION_TARGET=ndvi,START_DATE=2016-11-21,END_DATE=2016-11-21" \
  "${ROOT}/pbs/fuse_site.pbs")

pilot_dependencies="${pilot_us_2023}:${pilot_ch_support}:${pilot_ch_viirs}"
pilot_audit=$(submit_job \
  "fusion_pilot_audit" \
  "${pilot_dependencies}" \
  -N "g_fp_audit" \
  -W "depend=afterok:${pilot_dependencies}" \
  "${ROOT}/pbs/audit_fusion_pilot.pbs")

fusion_array=$(submit_job \
  "fusion_full_period" \
  "${pilot_audit}" \
  -N "g_f_full" \
  -W "depend=afterok:${pilot_audit}" \
  -J "1-9%3" \
  "${ROOT}/pbs/fusion_full_array.pbs")

fusion_audit=$(submit_job \
  "fusion_audit" \
  "${fusion_array}" \
  -N "g_f_audit" \
  -W "depend=afterany:${fusion_array}" \
  "${ROOT}/pbs/audit_fusion.pbs")

smadi_array=$(submit_job \
  "smadi_array" \
  "${fusion_audit}:${smadi_input_audit}" \
  -N "g_smadi" \
  -W "depend=afterok:${fusion_audit}:${smadi_input_audit}" \
  -J "1-6%2" \
  "${ROOT}/pbs/smadi_array.pbs")

evaluation_modis=$(submit_job \
  "evaluation_modis" \
  "${smadi_array}" \
  -N "g_eval_mod" \
  -W "depend=afterok:${smadi_array}" \
  -v "NDVI_SOURCE=modis" \
  "${ROOT}/pbs/evaluate.pbs")

evaluation_viirs=$(submit_job \
  "evaluation_viirs" \
  "${smadi_array}" \
  -N "g_eval_vrs" \
  -W "depend=afterok:${smadi_array}" \
  -v "NDVI_SOURCE=viirs" \
  "${ROOT}/pbs/evaluate.pbs")

if [[ "${DRY_RUN}" == "true" ]]; then
  echo "Wave 2 dry run completed; no jobs were submitted."
else
  echo "Wave 2 dependency graph submitted."
  echo "Manifest: ${manifest}"
  echo "Fusion audit gate: ${fusion_audit}"
  echo "Final jobs: ${evaluation_modis}, ${evaluation_viirs}"
  echo "Monitor: qstat -u ${USER}"
fi
