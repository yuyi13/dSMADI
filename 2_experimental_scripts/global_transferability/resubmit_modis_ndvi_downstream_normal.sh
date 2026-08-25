#!/usr/bin/env bash
# Script: resubmit_modis_ndvi_downstream_normal.sh
# Objective: Recover the live MODIS SG31/SG3M extension by resubmitting held downstream jobs to normal after Gadi rejects queue moves.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-08-23
# Last updated: 2026-08-25
# Inputs: Submitted NDVI gap-fill/fusion jobs, dependency-held original downstream jobs, validated PBS wrappers, and qsub/qalter/qdel access.
# Outputs: A normal-queue MODIS audit/SMADI/evaluation chain, corrected gap-fill dependency, removed obsolete held jobs, and a CSV manifest.
# Usage: bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/resubmit_modis_ndvi_downstream_normal.sh
# Requirements: Bash, PBS Pro, project yx97, gdata/ym05, gdata/yx97, scratch/os22

set -euo pipefail

ROOT="/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability"
LOG_ROOT="${ROOT}/logs"
PROJECT="yx97"
GAPFILL_AUDIT="177130760.gadi-pbs"
OLD_DOWNSTREAM=(
  "177130765.gadi-pbs"
  "177130766.gadi-pbs"
  "177130767.gadi-pbs"
  "177130768.gadi-pbs"
  "177130769.gadi-pbs"
  "177130770.gadi-pbs"
  "177130771.gadi-pbs"
  "177130772.gadi-pbs"
  "177130773.gadi-pbs"
)
FINE_DEPENDENCIES="177133053.gadi-pbs:177133054.gadi-pbs:177133056.gadi-pbs:177133057.gadi-pbs:177133059.gadi-pbs:177133060.gadi-pbs:177130750.gadi-pbs:177130753.gadi-pbs:177130757.gadi-pbs"
FUSION_DEPENDENCIES="177130762.gadi-pbs:177130763.gadi-pbs:177130764.gadi-pbs:177133063.gadi-pbs:177133064.gadi-pbs:177133065.gadi-pbs"
INPUT_AUDIT="177133062.gadi-pbs"

for command_name in qsub qalter qdel qstat; do
  if ! command -v "${command_name}" >/dev/null; then
    echo "Required command is unavailable: ${command_name}" >&2
    exit 2
  fi
done

job_state() {
  qstat -fx "$1" 2>/dev/null |
    awk '$1 == "job_state" {print $3; exit}'
}

if [[ "$(job_state "${GAPFILL_AUDIT}")" != "H" ]]; then
  echo "Gap-fill audit is no longer dependency-held: ${GAPFILL_AUDIT}" >&2
  exit 2
fi
for job_id in "${OLD_DOWNSTREAM[@]}"; do
  if [[ "$(job_state "${job_id}")" != "H" ]]; then
    echo "Old downstream job is no longer dependency-held: ${job_id}" >&2
    exit 2
  fi
done

mkdir -p "${LOG_ROOT}"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
manifest="${LOG_ROOT}/modis_ndvi_downstream_normal_${timestamp}.csv"
printf "action,stage,job_id,dependency,queue,ncpus,mem_gb,walltime,max_su\n" > "${manifest}"

submit_job() {
  local stage="$1"
  local job_name="$2"
  local dependency="$3"
  local ncpus="$4"
  local memory_gb="$5"
  local walltime="$6"
  local variables="$7"
  local wrapper="$8"
  local max_su="$9"
  local args=(
    -P "${PROJECT}"
    -q normal
    -N "${job_name}"
    -l "ncpus=${ncpus},mem=${memory_gb}GB,walltime=${walltime}"
    -W "depend=afterok:${dependency}"
  )
  if [[ -n "${variables}" ]]; then
    args+=( -v "${variables}" )
  fi
  args+=( "${wrapper}" )
  local job_id
  job_id=$(qsub "${args[@]}")
  if [[ ! "${job_id}" =~ ^[0-9]+\.[A-Za-z0-9._-]+$ ]]; then
    echo "Unexpected qsub response for ${stage}: ${job_id}" >&2
    exit 2
  fi
  printf "submit,%s,%s,%s,normal,%s,%s,%s,%s\n" \
    "${stage}" "${job_id}" "${dependency}" "${ncpus}" \
    "${memory_gb}" "${walltime}" "${max_su}" >> "${manifest}"
  echo "Submitted ${stage}: ${job_id}" >&2
  printf "%s" "${job_id}"
}

# afterany is intentional for the audit so it can report failed fusion jobs.
fusion_audit=$(qsub \
  -P "${PROJECT}" \
  -q normal \
  -N "n31_faud" \
  -l "ncpus=1,mem=12GB,walltime=02:30:00" \
  -W "depend=afterany:${FUSION_DEPENDENCIES}" \
  -v "NDVI_SOURCE=modis" \
  "${ROOT}/pbs/audit_fusion.pbs")
printf "submit,fusion_audit,%s,%s,normal,1,12,02:30:00,15.00\n" \
  "${fusion_audit}" "${FUSION_DEPENDENCIES}" >> "${manifest}"

smadi_ch=$(submit_job \
  "smadi_modis_ch" "n31_s_mch" "${fusion_audit}:${INPUT_AUDIT}" \
  1 48 "03:00:00" "SITE_ID=CH-Oe2,NDVI_SOURCE=modis,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs" "72.00")
smadi_us=$(submit_job \
  "smadi_modis_us" "n31_s_mus" "${fusion_audit}:${INPUT_AUDIT}" \
  1 48 "03:00:00" "SITE_ID=US-Mo3,NDVI_SOURCE=modis,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs" "72.00")
smadi_cn=$(submit_job \
  "smadi_modis_cn" "n31_s_mcn" "${fusion_audit}:${INPUT_AUDIT}" \
  1 48 "03:15:00" "SITE_ID=CN-Dmn,NDVI_SOURCE=modis,OVERWRITE=true" \
  "${ROOT}/pbs/compute_smadi.pbs" "78.00")
smadi_dependencies="${smadi_ch}:${smadi_us}:${smadi_cn}"
evaluation=$(submit_job \
  "evaluation_modis" "n31_ev_mod" "${smadi_dependencies}" \
  4 16 "01:00:00" "NDVI_SOURCE=modis" \
  "${ROOT}/pbs/evaluate.pbs" "8.00")

qalter -W "depend=afterany:${FINE_DEPENDENCIES}" "${GAPFILL_AUDIT}"
printf "qalter_dependency,gapfill_audit,%s,%s,express,1,4,02:00:00,12.00\n" \
  "${GAPFILL_AUDIT}" "${FINE_DEPENDENCIES}" >> "${manifest}"

qdel "${OLD_DOWNSTREAM[@]}"
for job_id in "${OLD_DOWNSTREAM[@]}"; do
  printf "qdel,obsolete_downstream,%s,,deleted,,,,\n" "${job_id}" >> "${manifest}"
done

echo "Submitted fusion audit: ${fusion_audit}" >&2
echo "Submitted evaluation: ${evaluation}" >&2
echo "Recovery manifest: ${manifest}" >&2
