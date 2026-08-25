#!/usr/bin/env bash
# Script: submit_modis_ndvi_sg31_sg3m_extension.sh
# Objective: Extend the live LST rebuild with MODIS NDVI SG31(5), Landsat NDVI SG3M(3), and a MODIS-only downstream graph.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-08-23
# Last updated: 2026-08-25
# Inputs: Validated workflow code, the dependency-held LST rebuild jobs, retained raw NDVI data, qsub/qalter/qdel access, and optional --dry-run.
# Outputs: New mixed-queue NDVI jobs, rewired MODIS dependencies, deleted held VIIRS jobs, and a timestamped CSV manifest.
# Usage: bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/submit_modis_ndvi_sg31_sg3m_extension.sh [--dry-run]
# Requirements: Bash, PBS Pro, project yx97, gdata/ym05, gdata/yx97, scratch/os22

set -euo pipefail

ROOT="/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability"
LOG_ROOT="${ROOT}/logs"
PROJECT="yx97"
DRY_RUN="false"
FORWARD_MAX_SU="2522.50"
MIN_HEADROOM_SU="100"

if [[ "${1:-}" == "--dry-run" ]]; then
  DRY_RUN="true"
elif [[ -n "${1:-}" ]]; then
  echo "Usage: $0 [--dry-run]" >&2
  exit 2
fi

# Mutable jobs from the live SG31/SG3M LST rebuild.
GAPFILL_AUDIT="177130760.gadi-pbs"
LST_FUSIONS=(
  "177130762.gadi-pbs"
  "177130763.gadi-pbs"
  "177130764.gadi-pbs"
)
FUSION_AUDIT="177130765.gadi-pbs"
MODIS_SMADI=(
  "177130766.gadi-pbs"
  "177130767.gadi-pbs"
  "177130768.gadi-pbs"
)
VIIRS_SMADI=(
  "177130769.gadi-pbs"
  "177130770.gadi-pbs"
  "177130771.gadi-pbs"
)
MODIS_EVALUATION="177130772.gadi-pbs"
VIIRS_EVALUATION="177130773.gadi-pbs"
RUNNING_LST_FINE=(
  "177130750.gadi-pbs"
  "177130753.gadi-pbs"
  "177130757.gadi-pbs"
)

required_scripts=(
  "${ROOT}/06_gapfill_fusion_inputs.py"
  "${ROOT}/07_fuse.py"
  "${ROOT}/08_compute_smadi.R"
  "${ROOT}/11_audit_outputs.py"
  "${ROOT}/15_audit_smadi_inputs.py"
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
    echo "Missing required script: ${script}" >&2
    exit 2
  fi
done
for command_name in qsub qalter qdel qstat nci_account; do
  if ! command -v "${command_name}" >/dev/null; then
    echo "Required command is unavailable: ${command_name}" >&2
    exit 2
  fi
done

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
  -v planned="${FORWARD_MAX_SU}" \
  -v margin="${MIN_HEADROOM_SU}" \
  'BEGIN {exit(available >= planned + margin ? 0 : 1)}'; then
  echo \
    "Forward maximum ${FORWARD_MAX_SU} SU plus ${MIN_HEADROOM_SU} SU" \
    "headroom exceeds ${available_su} SU available." >&2
  exit 2
fi

job_state() {
  qstat -fx "$1" 2>/dev/null |
    awk '$1 == "job_state" {print $3; exit}'
}

mutable_jobs=(
  "${GAPFILL_AUDIT}"
  "${FUSION_AUDIT}"
  "${MODIS_SMADI[@]}"
  "${VIIRS_SMADI[@]}"
  "${MODIS_EVALUATION}"
  "${VIIRS_EVALUATION}"
)
for job_id in "${mutable_jobs[@]}"; do
  state=$(job_state "${job_id}")
  if [[ "${state}" != "H" ]]; then
    echo "Expected dependency-held job ${job_id}, found state ${state:-missing}." >&2
    exit 2
  fi
done

mkdir -p "${LOG_ROOT}"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
manifest="${LOG_ROOT}/modis_ndvi_sg31_sg3m_extension_${timestamp}.csv"
if [[ "${DRY_RUN}" == "false" ]]; then
  printf "action,stage,job_id,dependency,queue,ncpus,mem_gb,walltime,max_su\n" > "${manifest}"
fi

record_action() {
  if [[ "${DRY_RUN}" == "false" ]]; then
    printf "%s,%s,%s,%s,%s,%s,%s,%s,%s\n" "$@" >> "${manifest}"
  fi
}

job_max_su() {
  local queue="$1"
  local ncpus="$2"
  local memory_gb="$3"
  local walltime="$4"
  awk \
    -v queue="${queue}" \
    -v ncpus="${ncpus}" \
    -v memory_gb="${memory_gb}" \
    -v walltime="${walltime}" '
      BEGIN {
        split(walltime, parts, ":")
        hours = parts[1] + parts[2] / 60 + parts[3] / 3600
        charged_cores = ncpus
        if (memory_gb / 4 > charged_cores) {
          charged_cores = memory_gb / 4
        }
        multiplier = queue == "express" ? 6 : 2
        printf "%.2f", hours * charged_cores * multiplier
      }
    '
}

submit_job() {
  local stage="$1"
  local job_name="$2"
  local queue="$3"
  local dependency_type="$4"
  local dependency="$5"
  local ncpus="$6"
  local memory_gb="$7"
  local walltime="$8"
  local variables="$9"
  local wrapper="${10}"
  local max_su
  local args=(
    -P "${PROJECT}"
    -q "${queue}"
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
  max_su=$(job_max_su "${queue}" "${ncpus}" "${memory_gb}" "${walltime}")
  if [[ "${DRY_RUN}" == "true" ]]; then
    printf "DRY RUN %-28s qsub" "${stage}" >&2
    printf " %q" "${args[@]}" >&2
    printf "\n" >&2
    printf "dryrun_%s" "${stage}"
    return 0
  fi
  local job_id
  job_id=$(qsub "${args[@]}")
  if [[ ! "${job_id}" =~ ^[0-9]+(\[\])?\.[A-Za-z0-9._-]+$ ]]; then
    echo "Unexpected qsub response for ${stage}: ${job_id}" >&2
    exit 2
  fi
  record_action \
    "submit" "${stage}" "${job_id}" "${dependency}" "${queue}" \
    "${ncpus}" "${memory_gb}" "${walltime}" "${max_su}"
  echo "Submitted ${stage}: ${job_id}" >&2
  printf "%s" "${job_id}"
}

alter_dependency() {
  local stage="$1"
  local job_id="$2"
  local dependency_type="$3"
  local dependency="$4"
  if [[ "${DRY_RUN}" == "true" ]]; then
    echo "DRY RUN ${stage}: qalter dependency ${job_id}" >&2
  else
    qalter -W "depend=${dependency_type}:${dependency}" "${job_id}"
    record_action \
      "qalter_dependency" "${stage}" "${job_id}" "${dependency}" \
      "unchanged" "" "" "" ""
  fi
}

delete_job() {
  local stage="$1"
  local job_id="$2"
  if [[ "${DRY_RUN}" == "true" ]]; then
    echo "DRY RUN ${stage}: qdel ${job_id}" >&2
  else
    qdel "${job_id}"
    record_action \
      "qdel" "${stage}" "${job_id}" "" "deleted" "" "" "" ""
  fi
}

sites=("CH-Oe2" "US-Mo3" "CN-Dmn")
site_tokens=("ch" "us" "cn")
daily_walltimes=("01:00:00" "01:00:00" "01:30:00")
fusion_walltimes=("03:00:00" "04:00:00" "04:30:00")

fine_dependencies=()
coarse_dependencies=()
for index in "${!sites[@]}"; do
  site="${sites[index]}"
  token="${site_tokens[index]}"
  fine_job=$(submit_job \
    "modis_ndvi_fine_${token}" "n31_mf_${token}" express "" "" \
    8 8 "${daily_walltimes[index]}" \
    "SITE_ID=${site},SERIES=modis_ndvi,TARGET_RESOLUTION=0.001,OVERWRITE=true" \
    "${ROOT}/pbs/gapfill_site.pbs")
  landsat_job=$(submit_job \
    "landsat_ndvi_fine_${token}" "n3m_lf_${token}" express "" "" \
    8 8 "00:15:00" \
    "SITE_ID=${site},SERIES=landsat_ndvi,TARGET_RESOLUTION=0.001,OVERWRITE=true" \
    "${ROOT}/pbs/gapfill_site.pbs")
  coarse_job=$(submit_job \
    "modis_ndvi_coarse_${token}" "n31_mc_${token}" express "" "" \
    4 4 "00:15:00" \
    "SITE_ID=${site},SERIES=modis_ndvi,TARGET_RESOLUTION=0.05,OVERWRITE=true" \
    "${ROOT}/pbs/gapfill_site.pbs")
  fine_dependencies+=("${fine_job}" "${landsat_job}")
  coarse_dependencies+=("${coarse_job}")
done

fine_dependencies+=("${RUNNING_LST_FINE[@]}")
fine_dependency_string=$(IFS=:; echo "${fine_dependencies[*]}")
coarse_dependency_string=$(IFS=:; echo "${coarse_dependencies[*]}")

input_audit=$(submit_job \
  "smadi_input_audit" "n31_iaud" express afterany \
  "${coarse_dependency_string}" 2 8 "00:30:00" \
  "NDVI_SOURCE=modis" "${ROOT}/pbs/audit_smadi_inputs.pbs")

ndvi_fusions=()
for index in "${!sites[@]}"; do
  site="${sites[index]}"
  token="${site_tokens[index]}"
  fusion_job=$(submit_job \
    "modis_ndvi_fusion_${token}" "n31_fu_${token}" normal afterok \
    "${GAPFILL_AUDIT}" 25 32 "${fusion_walltimes[index]}" \
    "SITE_ID=${site},NDVI_SOURCE=modis,FUSION_TARGET=ndvi,OVERWRITE=true" \
    "${ROOT}/pbs/fuse_site.pbs")
  ndvi_fusions+=("${fusion_job}")
done

alter_dependency \
  "gapfill_audit" "${GAPFILL_AUDIT}" afterany \
  "${fine_dependency_string}"

all_fusions=("${LST_FUSIONS[@]}" "${ndvi_fusions[@]}")
fusion_dependency_string=$(IFS=:; echo "${all_fusions[*]}")
new_fusion_audit=$(submit_job \
  "fusion_audit" "n31_faud" normal afterany \
  "${fusion_dependency_string}" 1 12 "02:30:00" \
  "NDVI_SOURCE=modis" "${ROOT}/pbs/audit_fusion.pbs")

new_modis_smadi=()
for index in "${!sites[@]}"; do
  walltime="03:00:00"
  if [[ "${sites[index]}" == "CN-Dmn" ]]; then
    walltime="03:15:00"
  fi
  smadi_job=$(submit_job \
    "smadi_modis_${site_tokens[index]}" \
    "n31_s_m${site_tokens[index]}" normal afterok \
    "${new_fusion_audit}:${input_audit}" 1 48 "${walltime}" \
    "SITE_ID=${sites[index]},NDVI_SOURCE=modis,OVERWRITE=true" \
    "${ROOT}/pbs/compute_smadi.pbs")
  new_modis_smadi+=("${smadi_job}")
done
new_smadi_dependency=$(IFS=:; echo "${new_modis_smadi[*]}")
submit_job \
  "evaluation_modis" "n31_ev_mod" normal afterok \
  "${new_smadi_dependency}" 4 16 "01:00:00" \
  "NDVI_SOURCE=modis" "${ROOT}/pbs/evaluate.pbs" >/dev/null

# Deleting the held parent removes its obsolete MODIS and VIIRS dependents.
delete_job "obsolete_fusion_audit_and_dependents" "${FUSION_AUDIT}"
if [[ "${DRY_RUN}" == "false" ]]; then
  for job_id in \
    "${MODIS_SMADI[@]}" \
    "${VIIRS_SMADI[@]}" \
    "${MODIS_EVALUATION}" \
    "${VIIRS_EVALUATION}"; do
    record_action \
      "dependency_deleted" "obsolete_downstream" "${job_id}" "" \
      "deleted" "" "" "" ""
  done
fi

if [[ "${DRY_RUN}" == "true" ]]; then
  echo "Dry run complete. Forward maximum after rewiring: ${FORWARD_MAX_SU} SU." >&2
else
  echo "Submission manifest: ${manifest}" >&2
  echo "Forward maximum after rewiring: ${FORWARD_MAX_SU} SU." >&2
fi
