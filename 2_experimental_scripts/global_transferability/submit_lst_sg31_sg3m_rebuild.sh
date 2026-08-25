#!/usr/bin/env bash
# Script: submit_lst_sg31_sg3m_rebuild.sh
# Objective: Submit the quota-capped all-express SG31(5)+SG3M(3) LST production rebuild and downstream MODIS/VIIRS jobs.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-08-23
# Last updated: 2026-08-25
# Inputs: Existing raw/prepared LST and retained NDVI products, audited workflow code, qsub access, and optional --dry-run.
# Outputs: A dependency-linked PBS rebuild and timestamped submission manifest under the global logs directory.
# Usage: bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/submit_lst_sg31_sg3m_rebuild.sh [--dry-run]
# Requirements: Bash, PBS Pro qsub, nci_account, project yx97, gdata/ym05, gdata/yx97, scratch/os22

set -euo pipefail

ROOT="/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability"
LOG_ROOT="${ROOT}/logs"
PROJECT="yx97"
DRY_RUN="false"
MIN_HEADROOM_SU="30"

if [[ "${1:-}" == "--dry-run" ]]; then
  DRY_RUN="true"
elif [[ -n "${1:-}" ]]; then
  echo "Usage: $0 [--dry-run]" >&2
  exit 2
fi

required_scripts=(
  "${ROOT}/06_gapfill_fusion_inputs.py"
  "${ROOT}/07_fuse.py"
  "${ROOT}/08_compute_smadi.R"
  "${ROOT}/11_audit_outputs.py"
  "${ROOT}/15_audit_smadi_inputs.py"
  "/g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/global_transferability/fig_global_smadi_drought_propagation.R"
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
    echo "Missing required rebuild script: ${script}" >&2
    exit 2
  fi
done
for command_name in qsub qstat nci_account awk; do
  if ! command -v "${command_name}" >/dev/null; then
    echo "Required command is unavailable: ${command_name}" >&2
    exit 2
  fi
done

active_jobs=$(qstat -u "${USER}" 2>/dev/null || true)
if [[ "${active_jobs}" == *"g31_"* ]]; then
  echo "An SG31/SG3M rebuild job is already active; refusing duplicates." >&2
  echo "${active_jobs}" >&2
  exit 2
fi

budget_su="0"
add_budget() {
  local ncpus="$1"
  local memory_gb="$2"
  local walltime="$3"
  local count="${4:-1}"
  budget_su=$(
    awk \
      -v total="${budget_su}" \
      -v ncpus="${ncpus}" \
      -v memory_gb="${memory_gb}" \
      -v walltime="${walltime}" \
      -v count="${count}" '
        BEGIN {
          split(walltime, parts, ":")
          hours = parts[1] + parts[2] / 60 + parts[3] / 3600
          charged_cores = ncpus
          if (memory_gb / 4 > charged_cores) {
            charged_cores = memory_gb / 4
          }
          printf "%.2f", total + count * hours * charged_cores * 6
        }
      '
  )
}

# Fine MODIS LST: CH, US, CN; fine Landsat LST; native 5 km MODIS LST.
add_budget 8 8 "01:30:00"
add_budget 8 8 "01:00:00"
add_budget 8 8 "01:30:00"
add_budget 8 8 "00:15:00" 3
add_budget 4 4 "00:15:00" 3
# Gap-fill and native-input audits.
add_budget 1 4 "02:00:00"
add_budget 2 8 "00:30:00"
# CH, US, CN full-period LST fusion and the fusion audit.
add_budget 25 32 "03:00:00"
add_budget 25 32 "03:00:00"
add_budget 25 32 "04:30:00"
add_budget 1 12 "02:30:00"
# Six right-sized SMADI jobs: three at 3 h and three at 3 h 15 min.
add_budget 1 48 "03:00:00" 3
add_budget 1 48 "03:15:00" 3
# MODIS and VIIRS evaluations; the MODIS job also rebuilds the drought figure.
add_budget 4 16 "01:00:00" 2

read -r available_value available_unit < <(
  nci_account -P "${PROJECT}" |
    awk '$1 == "Avail:" {print $2, $3; exit}'
)
if [[ -z "${available_value:-}" || -z "${available_unit:-}" ]]; then
  echo "Unable to parse available SU for ${PROJECT}." >&2
  exit 2
fi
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
required_with_headroom=$(
  awk -v budget="${budget_su}" -v margin="${MIN_HEADROOM_SU}" \
    'BEGIN {printf "%.2f", budget + margin}'
)
if ! awk \
  -v available="${available_su}" \
  -v required="${required_with_headroom}" \
  'BEGIN {exit(available >= required ? 0 : 1)}'; then
  echo \
    "Rebuild reservation ${budget_su} SU plus ${MIN_HEADROOM_SU} SU" \
    "headroom exceeds ${available_su} SU available." >&2
  exit 2
fi

echo "All-express maximum requested reservation: ${budget_su} SU"
echo "Reported project availability: ${available_su} SU"
echo "Submission headroom: $(
  awk -v available="${available_su}" -v budget="${budget_su}" \
    'BEGIN {printf "%.2f", available - budget}'
) SU"

mkdir -p "${LOG_ROOT}"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
manifest="${LOG_ROOT}/lst_sg31_sg3m_rebuild_${timestamp}.csv"
if [[ "${DRY_RUN}" == "false" ]]; then
  printf \
    "stage,job_id,dependency,queue,ncpus,mem_gb,walltime,max_su\n" \
    > "${manifest}"
fi

record_job() {
  local stage="$1"
  local job_id="$2"
  local dependency="$3"
  local ncpus="$4"
  local memory_gb="$5"
  local walltime="$6"
  local max_su="$7"
  if [[ "${DRY_RUN}" == "false" ]]; then
    printf "%s,%s,%s,express,%s,%s,%s,%s\n" \
      "${stage}" \
      "${job_id}" \
      "${dependency}" \
      "${ncpus}" \
      "${memory_gb}" \
      "${walltime}" \
      "${max_su}" \
      >> "${manifest}"
  fi
}

job_max_su() {
  local ncpus="$1"
  local memory_gb="$2"
  local walltime="$3"
  awk \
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
        printf "%.2f", hours * charged_cores * 6
      }
    '
}

submit_job() {
  local stage="$1"
  local job_name="$2"
  local dependency_type="$3"
  local dependency="$4"
  local ncpus="$5"
  local memory_gb="$6"
  local walltime="$7"
  local variables="$8"
  local wrapper="$9"
  local max_su
  local args=(
    -P "${PROJECT}"
    -q express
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
  max_su=$(job_max_su "${ncpus}" "${memory_gb}" "${walltime}")
  if [[ "${DRY_RUN}" == "true" ]]; then
    printf "DRY RUN %-24s qsub" "${stage}" >&2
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
  record_job \
    "${stage}" \
    "${job_id}" \
    "${dependency}" \
    "${ncpus}" \
    "${memory_gb}" \
    "${walltime}" \
    "${max_su}"
  echo "Submitted ${stage}: ${job_id} (${max_su} SU maximum)" >&2
  printf "%s" "${job_id}"
}

sites=("CH-Oe2" "US-Mo3" "CN-Dmn")
site_tokens=("ch" "us" "cn")
modis_walltimes=("01:30:00" "01:00:00" "01:30:00")
fusion_walltimes=("03:00:00" "03:00:00" "04:30:00")

fine_dependencies=()
coarse_dependencies=()
for index in "${!sites[@]}"; do
  site="${sites[index]}"
  token="${site_tokens[index]}"
  modis_job=$(submit_job \
    "modis_lst_fine_${token}" \
    "g31_mf_${token}" \
    "afterok" \
    "" \
    8 \
    8 \
    "${modis_walltimes[index]}" \
    "SITE_ID=${site},SERIES=modis_lst,TARGET_RESOLUTION=0.001,OVERWRITE=true" \
    "${ROOT}/pbs/gapfill_site.pbs")
  landsat_job=$(submit_job \
    "landsat_lst_fine_${token}" \
    "g31_lf_${token}" \
    "afterok" \
    "" \
    8 \
    8 \
    "00:15:00" \
    "SITE_ID=${site},SERIES=landsat_lst,TARGET_RESOLUTION=0.001,OVERWRITE=true" \
    "${ROOT}/pbs/gapfill_site.pbs")
  coarse_job=$(submit_job \
    "modis_lst_coarse_${token}" \
    "g31_mc_${token}" \
    "afterok" \
    "" \
    4 \
    4 \
    "00:15:00" \
    "SITE_ID=${site},SERIES=modis_lst,TARGET_RESOLUTION=0.05,OVERWRITE=true" \
    "${ROOT}/pbs/gapfill_site.pbs")
  fine_dependencies+=("${modis_job}" "${landsat_job}")
  coarse_dependencies+=("${coarse_job}")
done

fine_dependency_string=$(IFS=:; echo "${fine_dependencies[*]}")
coarse_dependency_string=$(IFS=:; echo "${coarse_dependencies[*]}")
gapfill_audit=$(submit_job \
  "gapfill_audit" \
  "g31_gaud" \
  "afterany" \
  "${fine_dependency_string}" \
  1 \
  4 \
  "02:00:00" \
  "" \
  "${ROOT}/pbs/audit_gapfill.pbs")
input_audit=$(submit_job \
  "smadi_input_audit" \
  "g31_iaud" \
  "afterany" \
  "${coarse_dependency_string}" \
  2 \
  8 \
  "00:30:00" \
  "" \
  "${ROOT}/pbs/audit_smadi_inputs.pbs")

fusion_dependencies=()
for index in "${!sites[@]}"; do
  site="${sites[index]}"
  token="${site_tokens[index]}"
  fusion_job=$(submit_job \
    "lst_fusion_${token}" \
    "g31_fu_${token}" \
    "afterok" \
    "${gapfill_audit}" \
    25 \
    32 \
    "${fusion_walltimes[index]}" \
    "SITE_ID=${site},NDVI_SOURCE=modis,FUSION_TARGET=lst,OVERWRITE=true" \
    "${ROOT}/pbs/fuse_site.pbs")
  fusion_dependencies+=("${fusion_job}")
done
fusion_dependency_string=$(IFS=:; echo "${fusion_dependencies[*]}")
fusion_audit=$(submit_job \
  "fusion_audit" \
  "g31_faud" \
  "afterany" \
  "${fusion_dependency_string}" \
  1 \
  12 \
  "02:30:00" \
  "" \
  "${ROOT}/pbs/audit_fusion.pbs")

smadi_dependencies=()
for source in modis viirs; do
  for index in "${!sites[@]}"; do
    site="${sites[index]}"
    token="${site_tokens[index]}"
    walltime="03:00:00"
    if [[ "${site}" == "CN-Dmn" ]] || \
      [[ "${source}" == "viirs" && "${site}" == "CH-Oe2" ]]; then
      walltime="03:15:00"
    fi
    smadi_job=$(submit_job \
      "smadi_${source}_${token}" \
      "g31_s_${source:0:1}${token}" \
      "afterok" \
      "${fusion_audit}:${input_audit}" \
      1 \
      48 \
      "${walltime}" \
      "SITE_ID=${site},NDVI_SOURCE=${source},OVERWRITE=true" \
      "${ROOT}/pbs/compute_smadi.pbs")
    smadi_dependencies+=("${smadi_job}")
  done
done
smadi_dependency_string=$(IFS=:; echo "${smadi_dependencies[*]}")

evaluation_modis=$(submit_job \
  "evaluation_modis" \
  "g31_ev_mod" \
  "afterok" \
  "${smadi_dependency_string}" \
  4 \
  16 \
  "01:00:00" \
  "NDVI_SOURCE=modis" \
  "${ROOT}/pbs/evaluate.pbs")
evaluation_viirs=$(submit_job \
  "evaluation_viirs" \
  "g31_ev_vrs" \
  "afterok" \
  "${smadi_dependency_string}" \
  4 \
  16 \
  "01:00:00" \
  "NDVI_SOURCE=viirs" \
  "${ROOT}/pbs/evaluate.pbs")

if [[ "${DRY_RUN}" == "true" ]]; then
  echo "SG31/SG3M rebuild dry run completed; no jobs were submitted."
else
  echo "SG31/SG3M all-express dependency graph submitted."
  echo "Manifest: ${manifest}"
  echo "Audit gates: ${gapfill_audit}, ${input_audit}, ${fusion_audit}"
  echo "Final jobs: ${evaluation_modis}, ${evaluation_viirs}"
  echo "Monitor: qstat -u ${USER}"
fi
