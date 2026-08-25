#!/usr/bin/env bash
# Script: submit_smadi_restart.sh
# Objective: Submit the corrected SMADI-input, audit, SMADI, evaluation, and plotting restart graph while retaining fusion products.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-07-28
# Last updated: 2026-08-25
# Inputs: Corrected workflow scripts, retained fusion outputs, qsub access, and optional --dry-run.
# Outputs: Submitted PBS jobs and a timestamped restart manifest under the global logs directory.
# Usage: bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/submit_smadi_restart.sh [--dry-run]
# Requirements: Bash, PBS Pro qsub, gdata/ym05, gdata/yx97, scratch/os22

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
  "${ROOT}/06_gapfill_fusion_inputs.py"
  "${ROOT}/08_compute_smadi.R"
  "${ROOT}/09_evaluate_transferability.R"
  "${ROOT}/10_plot_transferability.R"
  "${ROOT}/11_audit_outputs.py"
  "${ROOT}/15_audit_smadi_inputs.py"
  "${ROOT}/pbs/test_wave2.pbs"
  "${ROOT}/pbs/smadi_inputs_array.pbs"
  "${ROOT}/pbs/audit_smadi_inputs.pbs"
  "${ROOT}/pbs/smadi_array.pbs"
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

mkdir -p "${LOG_ROOT}"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
manifest="${LOG_ROOT}/smadi_restart_submission_${timestamp}.csv"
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
  "restart_test_gate" \
  "" \
  -N "g_sm_test" \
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

smadi_array=$(submit_job \
  "smadi_array" \
  "${smadi_input_audit}" \
  -N "g_smadi" \
  -W "depend=afterok:${smadi_input_audit}" \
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
  echo "SMADI restart dry run completed; no jobs were submitted."
else
  echo "SMADI restart dependency graph submitted."
  echo "Manifest: ${manifest}"
  echo "SMADI-input audit gate: ${smadi_input_audit}"
  echo "Final jobs: ${evaluation_modis}, ${evaluation_viirs}"
  echo "Monitor: qstat -u ${USER}"
fi
