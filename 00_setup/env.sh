#!/usr/bin/env bash
# Shared environment setup - sourced by the Track B (reference selection)
# scripts.
#
#   source "${PIPELINE_ROOT}/scripts/env.sh" derep
#
# Compute nodes start from a minimal environment: neither `module` nor `conda`
# is on PATH, and with `set -euo pipefail` a missing conda kills the job in
# under a second with an unhelpful exit code. This centralises the setup.
#
# Envs are activated BY PATH, not by name - LISC's central conda collection is
# read-only, so ours live in scratch (see 00_setup_envs.sh).

ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

REFS="${ROOT}/references"
SAFE="${REFS}/symbionts_safe"
META="${ROOT}/metadata"
LOGS="${ROOT}/logs"
DEREP="${ROOT}/02_derep"
SCREEN="${ROOT}/03_screen"
RAW="${ROOT}/00_raw/demultiplexed"
FASTP="${ROOT}/analysis/02_fastp"

CONDA_ENV_ROOT="${CONDA_ENV_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/conda_envs}"
CONDA_MODULE="${CONDA_MODULE:-Conda}"

mkdir -p "${LOGS}" "${META}"

# --- module system ---------------------------------------------------------
if ! command -v module &>/dev/null; then
    for init in /etc/profile.d/modules.sh \
                /usr/share/lmod/lmod/init/bash \
                /opt/ohpc/admin/lmod/lmod/init/bash; do
        [ -f "$init" ] && { source "$init"; break; }
    done
fi

# --- conda -----------------------------------------------------------------
if ! command -v conda &>/dev/null; then
    module load "${CONDA_MODULE}" 2>/dev/null || {
        echo "ERROR: could not 'module load ${CONDA_MODULE}'." >&2
        echo "  Find the name with: module avail 2>&1 | grep -i conda" >&2
        exit 1
    }
fi
command -v conda &>/dev/null || { echo "ERROR: conda not on PATH." >&2; exit 1; }

CONDA_BASE="$(conda info --base)"
source "${CONDA_BASE}/etc/profile.d/conda.sh"

# --- activate --------------------------------------------------------------
# Accepts either a bare name (resolved under CONDA_ENV_ROOT) or a full path,
# so a LISC-provided env can be passed directly:
#   source env.sh sylph-0.9.0    -> tries CONDA_ENV_ROOT first, then the name
CONDA_ENV="${1:-}"
if [ -n "${CONDA_ENV}" ]; then
    if [ -d "${CONDA_ENV}" ]; then
        TARGET="${CONDA_ENV}"                      # full path given
    elif [ -d "${CONDA_ENV_ROOT}/${CONDA_ENV}" ]; then
        TARGET="${CONDA_ENV_ROOT}/${CONDA_ENV}"    # ours, in scratch
    else
        TARGET="${CONDA_ENV}"                      # fall back to a named env
    fi

    conda activate "${TARGET}" || {
        echo "ERROR: could not activate '${TARGET}'." >&2
        echo "  Available in ${CONDA_ENV_ROOT}:" >&2
        ls -1 "${CONDA_ENV_ROOT}" 2>/dev/null | sed 's/^/    /' >&2
        echo "  Create with: bash scripts/00_setup_envs.sh" >&2
        exit 1
    }
    echo "[env] active: ${TARGET}"
fi

# --- fail loudly on a missing tool -----------------------------------------
# An env can exist but lack a package; without this you get a second silent
# failure with a different exit code and debug the same thing twice.
require_tool() {
    for t in "$@"; do
        command -v "$t" &>/dev/null || {
            echo "ERROR: '$t' not found in '${CONDA_ENV:-<none>}'." >&2
            exit 1
        }
    done
    echo "[env] tools OK: $*"
}
