#!/usr/bin/env bash
# Script: quarantine_landsat_restart.sh
# Objective: Move stale Landsat-derived and pilot fusion artifacts into a recoverable timestamped quarantine.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-07-26
# Last updated: 2026-08-25
# Inputs: Existing stale Landsat preparation, SG, fusion, model, inventory, audit, and provenance paths.
# Outputs: Timestamped scratch quarantine, move manifest, and latest-quarantine pointer under global logs.
# Usage: bash /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/quarantine_landsat_restart.sh
# Requirements: Bash, mv, find, gdata/ym05, scratch/os22

set -euo pipefail

SCRATCH_ROOT="/scratch/os22/yy4778/agri_drought/global"
RESULT_ROOT="/g/data/ym05/agri_drought/global_transferability"
LOG_ROOT="/g/data/ym05/agri_drought/global_transferability/logs"
timestamp=$(date -u +%Y%m%dT%H%M%SZ)
job_token="${PBS_JOBID:-interactive}"
job_token="${job_token//[^A-Za-z0-9_.-]/_}"
QUARANTINE_ROOT="${SCRATCH_ROOT}/quarantine/landsat_restart_${timestamp}_${job_token}"
MANIFEST="${QUARANTINE_ROOT}/moved_paths.tsv"

mkdir -p "${QUARANTINE_ROOT}" "${LOG_ROOT}"
printf "source\tdestination\n" > "${MANIFEST}"

move_path() {
  local source="$1"
  local relative="$2"
  local destination="${QUARANTINE_ROOT}/${relative}"
  if [[ ! -e "${source}" && ! -L "${source}" ]]; then
    return 0
  fi
  mkdir -p "$(dirname "${destination}")"
  mv -- "${source}" "${destination}"
  printf "%s\t%s\n" "${source}" "${destination}" >> "${MANIFEST}"
}

move_path \
  "${SCRATCH_ROOT}/prepared/landsat" \
  "prepared/landsat"
move_path \
  "${SCRATCH_ROOT}/prepared/fusion_inputs/landsat" \
  "prepared/fusion_inputs/landsat"

move_path \
  "${SCRATCH_ROOT}/fused/lst/US-Mo3/2023/fused_lst_US-Mo3_20230602_0p001.tif" \
  "fused/lst/US-Mo3/2023/fused_lst_US-Mo3_20230602_0p001.tif"
move_path \
  "${SCRATCH_ROOT}/fused/ndvi/modis/US-Mo3/2023/fused_ndvi_modis_US-Mo3_20230602_0p001.tif" \
  "fused/ndvi/modis/US-Mo3/2023/fused_ndvi_modis_US-Mo3_20230602_0p001.tif"
move_path \
  "${SCRATCH_ROOT}/fusion_models/lst/none/US-Mo3/93a2cb9811ebfb9e81f8c2b8.json" \
  "fusion_models/lst/none/US-Mo3/93a2cb9811ebfb9e81f8c2b8.json"
move_path \
  "${SCRATCH_ROOT}/fusion_models/lst/none/US-Mo3/93a2cb9811ebfb9e81f8c2b8.npz" \
  "fusion_models/lst/none/US-Mo3/93a2cb9811ebfb9e81f8c2b8.npz"
move_path \
  "${SCRATCH_ROOT}/fusion_models/ndvi/modis/US-Mo3/0263b6b605e88ec650c31b15.json" \
  "fusion_models/ndvi/modis/US-Mo3/0263b6b605e88ec650c31b15.json"
move_path \
  "${SCRATCH_ROOT}/fusion_models/ndvi/modis/US-Mo3/0263b6b605e88ec650c31b15.npz" \
  "fusion_models/ndvi/modis/US-Mo3/0263b6b605e88ec650c31b15.npz"
move_path \
  "${SCRATCH_ROOT}/inventory/fusion/fusion_lst_none_US-Mo3_20230601_20230831.csv" \
  "inventory/fusion/fusion_lst_none_US-Mo3_20230601_20230831.csv"
move_path \
  "${SCRATCH_ROOT}/inventory/fusion/fusion_ndvi_modis_US-Mo3_20230601_20230831.csv" \
  "inventory/fusion/fusion_ndvi_modis_US-Mo3_20230601_20230831.csv"

while IFS= read -r -d '' source; do
  move_path \
    "${source}" \
    "inventory/prepared/$(basename "${source}")"
done < <(
  find "${SCRATCH_ROOT}/inventory/prepared" \
    -maxdepth 1 -type f -name 'landsat_*.csv' -print0
)

while IFS= read -r -d '' source; do
  move_path \
    "${source}" \
    "inventory/gapfill/$(basename "${source}")"
done < <(
  find "${SCRATCH_ROOT}/inventory/gapfill" \
    -maxdepth 1 -type f -name 'landsat_*.csv' -print0
)

for filename in \
  final_audit_modis.csv \
  final_audit_viirs.csv \
  provenance_modis.txt \
  provenance_viirs.txt; do
  move_path \
    "${RESULT_ROOT}/${filename}" \
    "result_root/${filename}"
done

printf "%s\n" "${QUARANTINE_ROOT}" \
  > "${LOG_ROOT}/landsat_restart_quarantine_latest.txt"
printf "Quarantine: %s\nManifest: %s\n" \
  "${QUARANTINE_ROOT}" "${MANIFEST}"
