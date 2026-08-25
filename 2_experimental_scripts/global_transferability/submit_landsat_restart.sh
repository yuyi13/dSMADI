#!/usr/bin/env bash
# Script: submit_landsat_restart.sh
# Objective: Submit the pilot-gated target-WRS Landsat rebuild, SG, and audit dependency graph.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-07-26
# Last updated: 2026-08-25
# Inputs: Existing raw Landsat archive, corrected workflow code, qsub access, and optional --dry-run.
# Outputs: Submitted PBS jobs and a timestamped job manifest under the global logs directory.
# Usage: bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/submit_landsat_restart.sh [--dry-run]
# Requirements: Bash, PBS Pro qsub, Python geo_env, gdata/ym05, gdata/yx97, scratch/os22

set -euo pipefail

ROOT="/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability"
LOG_ROOT="${ROOT}/logs"
PYTHON="/g/data/yx97/softwares/geo_env/bin/python"
DRY_RUN="false"

if [[ "${1:-}" == "--dry-run" ]]; then
  DRY_RUN="true"
elif [[ -n "${1:-}" ]]; then
  echo "Usage: $0 [--dry-run]" >&2
  exit 2
fi

required_scripts=(
  "${ROOT}/12_validate_landsat_restart.py"
  "${ROOT}/13_audit_landsat_selection.py"
  "${ROOT}/pbs/test_landsat_restart.pbs"
  "${ROOT}/pbs/validate_landsat_restart.pbs"
  "${ROOT}/pbs/quarantine_landsat_restart.pbs"
  "${ROOT}/pbs/reprepare_landsat_site.pbs"
  "${ROOT}/pbs/gapfill_site.pbs"
  "${ROOT}/pbs/audit_gapfill.pbs"
)
for script in "${required_scripts[@]}"; do
  if [[ ! -r "${script}" ]]; then
    echo "Missing required restart script: ${script}" >&2
    exit 2
  fi
done
if ! command -v qsub >/dev/null; then
  echo "qsub is unavailable." >&2
  exit 2
fi

"${PYTHON}" "${ROOT}/13_audit_landsat_selection.py"

mkdir -p "${LOG_ROOT}"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
manifest="${LOG_ROOT}/landsat_restart_submission_${timestamp}.csv"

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
  "regression_test_gate" \
  "" \
  -N "g_ltests" \
  "${ROOT}/pbs/test_landsat_restart.pbs")

pilot_ch=$(submit_job \
  "pilot_ch_oe2" \
  "${test_gate}" \
  -N "g_lpv_ch" \
  -W "depend=afterok:${test_gate}" \
  -v "SITE_ID=CH-Oe2" \
  "${ROOT}/pbs/validate_landsat_restart.pbs")
pilot_us=$(submit_job \
  "pilot_us_mo3" \
  "${test_gate}" \
  -N "g_lpv_us" \
  -W "depend=afterok:${test_gate}" \
  -v "SITE_ID=US-Mo3" \
  "${ROOT}/pbs/validate_landsat_restart.pbs")
pilot_cn=$(submit_job \
  "pilot_cn_dmn" \
  "${test_gate}" \
  -N "g_lpv_cn" \
  -W "depend=afterok:${test_gate}" \
  -v "SITE_ID=CN-Dmn" \
  "${ROOT}/pbs/validate_landsat_restart.pbs")

pilot_dependencies="${pilot_ch}:${pilot_us}:${pilot_cn}"
quarantine=$(submit_job \
  "quarantine_stale" \
  "${pilot_dependencies}" \
  -N "g_lq_stale" \
  -W "depend=afterok:${pilot_dependencies}" \
  "${ROOT}/pbs/quarantine_landsat_restart.pbs")

prep_ch=$(submit_job \
  "prepare_ch_oe2" \
  "${quarantine}" \
  -N "g_lprep_ch" \
  -W "depend=afterok:${quarantine}" \
  -v "SITE_ID=CH-Oe2" \
  "${ROOT}/pbs/reprepare_landsat_site.pbs")
prep_us=$(submit_job \
  "prepare_us_mo3" \
  "${quarantine}" \
  -N "g_lprep_us" \
  -W "depend=afterok:${quarantine}" \
  -v "SITE_ID=US-Mo3" \
  "${ROOT}/pbs/reprepare_landsat_site.pbs")
prep_cn=$(submit_job \
  "prepare_cn_dmn" \
  "${quarantine}" \
  -N "g_lprep_cn" \
  -W "depend=afterok:${quarantine}" \
  -v "SITE_ID=CN-Dmn" \
  "${ROOT}/pbs/reprepare_landsat_site.pbs")

lst_ch=$(submit_job \
  "gapfill_lst_ch_oe2" \
  "${prep_ch}" \
  -N "g_llst_ch" \
  -W "depend=afterok:${prep_ch}" \
  -v "SITE_ID=CH-Oe2,SERIES=landsat_lst" \
  "${ROOT}/pbs/gapfill_site.pbs")
lst_us=$(submit_job \
  "gapfill_lst_us_mo3" \
  "${prep_us}" \
  -N "g_llst_us" \
  -W "depend=afterok:${prep_us}" \
  -v "SITE_ID=US-Mo3,SERIES=landsat_lst" \
  "${ROOT}/pbs/gapfill_site.pbs")
lst_cn=$(submit_job \
  "gapfill_lst_cn_dmn" \
  "${prep_cn}" \
  -N "g_llst_cn" \
  -W "depend=afterok:${prep_cn}" \
  -v "SITE_ID=CN-Dmn,SERIES=landsat_lst" \
  "${ROOT}/pbs/gapfill_site.pbs")

ndvi_ch=$(submit_job \
  "gapfill_ndvi_ch_oe2" \
  "${lst_ch}" \
  -N "g_lndvi_ch" \
  -W "depend=afterok:${lst_ch}" \
  -v "SITE_ID=CH-Oe2,SERIES=landsat_ndvi" \
  "${ROOT}/pbs/gapfill_site.pbs")
ndvi_us=$(submit_job \
  "gapfill_ndvi_us_mo3" \
  "${lst_us}" \
  -N "g_lndvi_us" \
  -W "depend=afterok:${lst_us}" \
  -v "SITE_ID=US-Mo3,SERIES=landsat_ndvi" \
  "${ROOT}/pbs/gapfill_site.pbs")
ndvi_cn=$(submit_job \
  "gapfill_ndvi_cn_dmn" \
  "${lst_cn}" \
  -N "g_lndvi_cn" \
  -W "depend=afterok:${lst_cn}" \
  -v "SITE_ID=CN-Dmn,SERIES=landsat_ndvi" \
  "${ROOT}/pbs/gapfill_site.pbs")

audit_dependencies="${ndvi_ch}:${ndvi_us}:${ndvi_cn}"
audit=$(submit_job \
  "gapfill_audit" \
  "${audit_dependencies}" \
  -N "g_laudit" \
  -W "depend=afterok:${audit_dependencies}" \
  "${ROOT}/pbs/audit_gapfill.pbs")

if [[ "${DRY_RUN}" == "true" ]]; then
  echo "Landsat restart dry run completed; no jobs were submitted."
else
  echo "Landsat restart graph submitted."
  echo "Manifest: ${manifest}"
  echo "Final audit gate: ${audit}"
  echo "Monitor: qstat -u ${USER}"
fi
