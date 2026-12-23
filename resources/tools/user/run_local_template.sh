#!/usr/bin/env bash
set -euo pipefail

: "${RHBM_GEM_EXECUTABLE:=./build/bin/RHBM-GEM}"
: "${RHBM_GEM_DATA_DIR:=${HOME}/.rhbmgem/data}"
: "${RHBM_GEM_DATABASE_PATH:=${RHBM_GEM_DATA_DIR}/joint.sqlite}"
: "${RHBM_GEM_QSCORE_DATABASE:=${RHBM_GEM_DATA_DIR}/qscore.sqlite}"
: "${RHBM_GEM_OUTPUT_DATABASE:=${RHBM_GEM_DATA_DIR}/rhbm.sqlite}"
: "${RHBM_GEM_MODEL_PATH:?set RHBM_GEM_MODEL_PATH to a model (.cif/.pdb) or confirmed geometry (.json)}"
: "${RHBM_GEM_MAP_PATH:?set RHBM_GEM_MAP_PATH to a map file (.map/.mrc/.ccp4)}"
: "${RHBM_GEM_KEY_TAG:=model}"
: "${RHBM_GEM_JOBS:=4}"

"${RHBM_GEM_EXECUTABLE}" potential_joint \
  -d "${RHBM_GEM_DATABASE_PATH}" \
  -m "${RHBM_GEM_MAP_PATH}" \
  -a "${RHBM_GEM_MODEL_PATH}" \
  -k "${RHBM_GEM_KEY_TAG}" \
  -j "${RHBM_GEM_JOBS}"

"${RHBM_GEM_EXECUTABLE}" qscore \
  -d "${RHBM_GEM_DATABASE_PATH}" \
  -k "${RHBM_GEM_KEY_TAG}" \
  --output-database "${RHBM_GEM_QSCORE_DATABASE}"

"${RHBM_GEM_EXECUTABLE}" potential_rhbm \
  -d "${RHBM_GEM_DATABASE_PATH}" \
  -k "${RHBM_GEM_KEY_TAG}" \
  --output-database "${RHBM_GEM_OUTPUT_DATABASE}"
