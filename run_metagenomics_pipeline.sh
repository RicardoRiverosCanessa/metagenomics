#!/usr/bin/env bash
###############################################################################
# run_metagenomics_pipeline.sh — MetaNexus Shotgun Metagenomics Pipeline
#
# Internal checkpoint IDs/directories are stable for existing results.
# Visible execution order begins with fastp, Kraken2/Bracken, then MEGAHIT.
#   01_fastp / 01_qc
#   03_kraken2 / 03_kraken2 (executed before assembly)
#   02_megahit / 02_assembly
#   04_mapping, 05a_vamb, 05b_metabinner, 05c_comebin
#   06_refinement, 07_reassembly, 08_checkm2, 09_filter_mags
#   10_gtdbtk, 11_coverm, 12_summary
#
# Usage:
#   1. Edit all variables in the CONFIGURATION block below.
#   2. bash run_metagenomics_pipeline.sh [--profile PROFILE] [--dry-run] [--force]
#
# Execution model:
#   Container steps: fastp, megahit, kraken2, bracken, bowtie2, samtools,
#                     jgi_summarize_bam_contig_depths, vamb, metabinner,
#                     comebin, metawrap, checkm2, gtdbtk, coverm, Rscript
#   mamba mode     : all tools retain their original host/mamba execution paths
###############################################################################

set -Eeuo pipefail
export PYTHONDONTWRITEBYTECODE=1

early_error_handler() {
    local rc="$1"
    local line="$2"

    trap - ERR
    set +e
    declare -F _cleanup_external_bins_cache_transaction >/dev/null 2>&1 && _cleanup_external_bins_cache_transaction || true
    declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true

    local ts pid
    ts="$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || echo "unknown-time")"
    pid="$$"

    printf '[FATAL] %s [%s] Early pipeline failure: exit=%s line=%s command=<redacted-early-command>\n' \
        "${ts}" "${pid}" "${rc}" "${line}" >&2

    exit "${rc}"
}

early_signal_handler() {
    local sig="$1"
    local rc="$2"

    trap - INT TERM HUP ERR
    set +e
    declare -F _cleanup_active_stage_children >/dev/null 2>&1 && _cleanup_active_stage_children || true
    declare -F _cleanup_external_bins_cache_transaction >/dev/null 2>&1 && _cleanup_external_bins_cache_transaction || true
    if [[ -n "${_F09B_STAGING_ACTIVE_STAGE:-}" ]] && declare -F _f09b_abort_stage_staging >/dev/null 2>&1; then
        _f09b_abort_stage_staging "${_F09B_STAGING_ACTIVE_STAGE}" "signal-${sig:-error-or-exit}" || true
    fi
    declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true

    local ts pid
    ts="$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || echo "unknown-time")"
    pid="$$"

    printf '[FATAL] %s [%s] Early pipeline interrupted by %s (exit=%s)\n' \
        "${ts}" "${pid}" "${sig}" "${rc}" >&2

    exit "${rc}"
}

trap 'early_error_handler "$?" "$LINENO"' ERR
trap 'early_signal_handler INT 130' INT
trap 'early_signal_handler TERM 143' TERM
trap 'early_signal_handler HUP 129' HUP

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_SCRIPTS_DIR="${PIPELINE_DIR}/scripts"
SUMMARY_GENERATOR="${PIPELINE_SCRIPTS_DIR}/generate_pipeline_summaries.py"
WRITE_ERROR_RECORD="${PIPELINE_SCRIPTS_DIR}/write_error_record.py"

readonly PIPELINE_NAME="MetaNexus"
readonly PIPELINE_VERSION="0.3.2"
readonly PIPELINE_RELEASE_STATUS="development"
PIPELINE_START_TIME_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || echo "unknown-time")"
export PIPELINE_START_TIME_UTC
PIPELINE_PID="$$"
PIPELINE_HOSTNAME="$(hostname 2>/dev/null || uname -n 2>/dev/null || echo "localhost")"
PIPELINE_INVOCATION_RAW=("$0" "$@")
PIPELINE_INVOCATION_COMMAND=""
PIPELINE_START_MONOTONIC=""

_rnd="$(head -c 2 /dev/urandom 2>/dev/null | od -An -tx1 2>/dev/null | tr -d ' \n' || true)"
[[ -z "${_rnd}" ]] && _rnd="$(printf '%04x' "$(( RANDOM % 65536 ))")"
RUN_ID="$(date -u +%Y%m%dT%H%M%SZ 2>/dev/null || echo "19700101T000000Z")_${PIPELINE_PID}_${_rnd}"

# ── Capture original environment for SUPPORTED_ENV_FIELDS ──────────────────────
TMPDIR_ENV_ORIGINAL="${TMPDIR:-}"
THREADS_ENV_ORIGINAL="${THREADS:-}"
MEMORY_ENV_ORIGINAL="${MEMORY:-}"
EXEC_MODE_ENV_ORIGINAL="${EXEC_MODE:-}"
SIF_DIR_ENV_ORIGINAL="${SIF_DIR:-}"
KRAKEN2_DB_ENV_ORIGINAL="${KRAKEN2_DB:-}"
CHECKM2_DB_ENV_ORIGINAL="${CHECKM2_DB:-}"
GTDBTK_DATA_PATH_ENV_ORIGINAL="${GTDBTK_DATA_PATH:-}"
METABINNER_SCRIPTS_DIR_ENV_ORIGINAL="${METABINNER_SCRIPTS_DIR:-}"
COMEBIN_DEVICE_ENV_ORIGINAL="${COMEBIN_DEVICE:-}"
COMEBIN_SEED_ENV_ORIGINAL="${COMEBIN_SEED:-}"
MIN_COMPLETENESS_ENV_ORIGINAL="${MIN_COMPLETENESS:-}"
MAX_CONTAMINATION_ENV_ORIGINAL="${MAX_CONTAMINATION:-}"
VAMB_BINSPLIT_SEPARATOR_ENV_ORIGINAL="${VAMB_BINSPLIT_SEPARATOR:-}"
AUTO_PULL_SIF_ENV_ORIGINAL="${AUTO_PULL_SIF:-}"

declare -A CLI_EXPLICIT_FIELDS=()
record_explicit_cli() {
    CLI_EXPLICIT_FIELDS["$1"]=true
}
is_explicit_cli() {
    [[ "${CLI_EXPLICIT_FIELDS["$1"]:-false}" == true ]]
}

###############################################################################
#  CONFIGURATION  —  Edit everything in this block before running             #
###############################################################################

# ── Input / Output ────────────────────────────────────────────────────────────
READS_DIR="${READS_DIR:-${RAW_READS_DIR:-}}" # Raw reads directory (compatibility alias)
RAW_READS_DIR="${READS_DIR}"
CLEAN_READS_DIR="${CLEAN_READS_DIR:-}"
ACTIVE_READS_DIR=""
ACTIVE_READS_SOURCE=""
ACTIVE_R1_FILES=()
ACTIVE_R2_FILES=()
ACTIVE_SAMPLE_IDS=()
OUTDIR="${OUTDIR:-./metagenomics_out}"     # All pipeline output goes here
ASSEMBLY_IN="${ASSEMBLY_IN:-}"   # Pre-assembled FASTA when MEGAHIT is disabled.
BAM_DIR_INPUT="${BAM_DIR_INPUT:-}"
BAM_MANIFEST_INPUT="${BAM_MANIFEST_INPUT:-}"
JGI_DEPTH_FILE_INPUT="${JGI_DEPTH_FILE_INPUT:-}"
BAM_DIR_ACTIVE=""
BAM_MANIFEST_ACTIVE=""
JGI_DEPTH_FILE_ACTIVE=""
COMEBIN_BAM_DIR=""
COVERAGE_SOURCE=""
RESUME_CONTROL=resume
FORCE_STAGE_NAMES=()
RESTART_FROM_NAME=""
RESUME_REQUESTED=false
FORCE_REQUESTED=false
RESTART_REQUESTED=false
RESTART_REQUEST_COUNT=0
RUN_MANIFEST_FILE=""
STAGE_STATUS_FILE=""
RUN_STATUS_FILE=""
RESUME_PLAN_FILE=""
BENCHMARK_WRITER="${PIPELINE_SCRIPTS_DIR}/write_benchmark_manifest.py"
WRITE_DISK_SPACE_REPORT="${PIPELINE_SCRIPTS_DIR}/write_disk_space_report.py"
CURRENT_STAGE_METRICS_DIR=""
GNU_TIME_BIN=""
GNU_TIME_AVAILABLE=false
CURRENT_STAGE=""
CURRENT_STAGE_NAME=""
CURRENT_STAGE_ACTION=""
CURRENT_STAGE_LOG=""
CURRENT_STAGE_RUNTIME="unknown"
CURRENT_STAGE_COMMAND=""
CURRENT_COMMAND_SOURCE_FILE=""
CURRENT_COMMAND_SOURCE_LINE=""

LAST_VALID_CHECKPOINT="none"
LAST_VALID_CHECKPOINT_PATH="none"
LAST_VALID_PRODUCT="none"
LAST_VALID_PRODUCT_FINGERPRINT="none"

_PIPELINE_ROOT_PID="${BASHPID}"
ERROR_HANDLER_ACTIVE=0
ERROR_ALREADY_RECORDED=0
RUN_STATUS_INITIALIZED=false
PIPELINE_TERMINATION_RECORDED=false
_ACTIVE_ERROR_RECORD_PENDING=false
_ACTIVE_ERROR_RECORD_ID=""
_ACTIVE_ERROR_RECORD_KEY=""
_ACTIVE_ERROR_RECORD_OUTDIR=""
_PIPELINE_ACTIVE_CHILD_PID=""
_PIPELINE_ACTIVE_CHILD_OWNER_PID=""
_PIPELINE_ACTIVE_TEE_PID=""
_PIPELINE_ACTIVE_TEE_FIFO=""
_PIPELINE_ACTIVE_TEE_OWNER_PID=""
declare -A STAGE_ACTION=()
declare -A STAGE_REASON=()
declare -A STAGE_STATE=()
declare -A GRAPH_CHILDREN=()
declare -A GRAPH_PARENTS=()
declare -A STAGE_FINAL_STATUS=()
declare -A STAGE_STAGE_NAME=()
declare -A STAGE_CHECKPOINT_PATH=()
declare -A STAGE_REQUESTED_ACTION=()
declare -A STAGE_APPLICABILITY=()
declare -A STAGE_RANGE_STATUS=()
declare -A STAGE_DISPLAY_ORDER_MAP=()
declare -A STAGE_REG_FUNC=()
declare -A STAGE_REG_ENABLE_SRC=()
declare -A STAGE_REG_APPL_RESOLVER=()
declare -A STAGE_REG_STATIC_DEPS=()
declare -A STAGE_REG_ALT_INPUTS=()
declare -A STAGE_REG_PRODUCTS=()
declare -A STAGE_REG_RUNTIME_REQ=()
declare -A STAGE_REG_DB_REQ=()
declare -A STAGE_REG_CKPT_SUPPORT=()
declare -A STAGE_REG_EXT_INPUT_KIND=()
declare -A STAGE_REQUIRED=()
declare -A STAGE_CONFIGURED_ENABLED=()
declare -A STAGE_CHECKPOINT_STATUS=()
declare -A STAGE_CHECKPOINT_REASON=()
declare -A STAGE_INPUT_STATUS=()
declare -A STAGE_RUNTIME_STATUS=()
declare -A STAGE_DATABASE_STATUS=()
declare -A STAGE_OUTPUT_STATUS=()
declare -A STAGE_VALIDATION_STATUS=()
declare -A STAGE_INVALIDATED_BY=()
declare -A STAGE_BLOCKING_STAGE=()
declare -A STAGE_REASON_CODE=()
declare -A STAGE_REASON_DETAIL=()
declare -A STAGE_DIAGNOSTIC_CODES=()
declare -A STAGE_DEPENDENCIES=()
declare -A STAGE_DOWNSTREAM=()
declare -A STAGE_PRIMARY_OUTPUT=()
declare -A STAGE_PRIMARY_LOG=()
declare -A STAGE_PRECONDITIONS=()
# shellcheck disable=SC2034
declare -A STAGE_START_TIME=()
# shellcheck disable=SC2034
declare -A STAGE_END_TIME=()
# shellcheck disable=SC2034
declare -A STAGE_EXIT_CODE=()
declare -A STAGE_CHECKPOINT_WRITTEN=()
declare -A STAGE_EXTERNAL_STATUS=()
declare -A STAGE_EXTERNAL_METHOD=()
declare -A STAGE_EXTERNAL_FINGERPRINT=()
declare -A STAGE_EXTERNAL_COUNT=()
declare -A STAGE_EXTERNAL_DIAGNOSTIC=()
declare -A STAGE_EXTERNAL_ERROR_MESSAGE=()
declare -A STAGE_FROZEN_EXTERNAL_STATUS=()
declare -A STAGE_FROZEN_EXTERNAL_METHOD=()
declare -A STAGE_FROZEN_EXTERNAL=()
declare -A STAGE_FROZEN_EXTERNAL_COUNT=()
declare -A _EXTERNAL_BINS_LOCK_FDS=()
declare -A _EXTERNAL_BINS_LOCK_DEPTH=()
declare -A _EXTERNAL_BINS_LOCK_OWNER_PID=()
declare -A _EXTERNAL_BINS_LEASE_FDS=()
declare -A _EXTERNAL_BINS_LEASE_DEPTH=()
declare -A _EXTERNAL_BINS_LEASE_OWNER_PID=()
_EXTERNAL_BINS_TX_DEPTH=0
_EXTERNAL_BINS_ACTIVE_OWNER_PID=""
_EXTERNAL_BINS_ACTIVE_CP_PID=""
_EXTERNAL_BINS_ACTIVE_PENDING_LOCK_FD=""
_EXTERNAL_BINS_ACTIVE_PENDING_LOCK_PID=""
_EXTERNAL_BINS_ACTIVE_PENDING_LOCK_CHILD_PID=""
_EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_FD=""
_EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_PID=""
_EXTERNAL_BINS_ACTIVE_PENDING_LEASE_FD=""
_EXTERNAL_BINS_ACTIVE_PENDING_LEASE_PID=""
_EXTERNAL_BINS_ACTIVE_CACHE_ROOT=""
_EXTERNAL_BINS_ACTIVE_GENS_ROOT=""
_EXTERNAL_BINS_ACTIVE_STAGING_DIR=""
_EXTERNAL_BINS_ACTIVE_TMP_LINK=""
_EXTERNAL_BINS_ACTIVE_LEGACY_BACKUP=""
_EXTERNAL_BINS_LEGACY_MOVED=false
_EXTERNAL_BINS_ACTIVE_GEN_DIR=""
_EXTERNAL_BINS_STAGING_MOVED_TO_GEN=false
_EXTERNAL_BINS_GEN_PROMOTED_TO_CURRENT=false
_EXTERNAL_BINS_PINNED_GEN_DIR=""
_EXTERNAL_BINS_PINNED_FINAL_DIR=""
_EXTERNAL_BINS_PINNED_CONSUMER=""
_EXTERNAL_BINS_PINNED_ORIG_VAR=""
_EXTERNAL_BINS_PINNED_ORIG_VALUE=""
_EXTERNAL_BINS_PINNED_OWNER_PID=""
EXTERNAL_BINS_CACHE_LOCK_TIMEOUT="${EXTERNAL_BINS_CACHE_LOCK_TIMEOUT:-60}"
_PIPELINE_RUN_LOCK_FD=""
_PIPELINE_RUN_LOCK_FILE=""
_PIPELINE_RUN_LOCK_OUTDIR=""
_PIPELINE_RUN_LOCK_OWNER_PID=""
_PIPELINE_RUN_LOCK_PENDING_FD=""
_PIPELINE_RUN_LOCK_PENDING_OWNER_PID=""
_PIPELINE_RUN_LOCK_CONTENTION=false
OUTPUT_PUBLICATION_SCRIPT="${PIPELINE_SCRIPTS_DIR}/output_publication.py"
OUTPUT_CLEANUP_SCRIPT="${PIPELINE_SCRIPTS_DIR}/output_cleanup.py"
_F09B_STAGING_ACTIVE_STAGE=""
_F09B_STAGING_TEMP_ROOT=""
_F09B_STAGING_UNIT1_DIR=""
_F09B_STAGING_UNIT2_DIR=""
_F09B_FINAL_QC_DIR=""
_F09B_FINAL_ASSEMBLY_DIR=""
_F09B_FINAL_KRAKEN2_DIR=""
_F09B_FINAL_MAPPING_DIR=""
_F09B_FINAL_BINNING_DIR=""
_F09B_FINAL_VAMB_DIR=""
_F09B_FINAL_METABINNER_DIR=""
_F09B_FINAL_COMEBIN_DIR=""
_F09B_FINAL_COMEBIN_BAM_DIR=""
_F09B_FINAL_REFINEMENT_DIR=""
_F09B_FINAL_REFINED_BINS_DIR=""
_F09B_FINAL_BINS_FOR_REASSEMBLY=""
_F09B_FINAL_BINS_FOR_QC=""
_F09B_FINAL_REASSEMBLY_DIR=""
_F09B_FINAL_CHECKM2_DIR=""
_F09B_FINAL_MAGS_DIR=""
_F09B_FINAL_GTDBTK_DIR=""
_F09B_FINAL_ABUNDANCE_DIR=""
_F09B_FINAL_SUMMARY_DIR=""
declare -A STAGE_CHECKPOINT_COMPAT=()
declare -A PREPARED_STAGES=()
declare -A ID_VERSION=() ID_VERSION_SOURCE=() ID_EXECUTION_MODE=()
declare -A ID_RUNTIME_NAME=() ID_RUNTIME_URI=() ID_RUNTIME_PATH=()
declare -A ID_RUNTIME_SIZE=() ID_RUNTIME_MTIME=() ID_RUNTIME_METHOD=()
declare -A ID_RUNTIME_FINGERPRINT=() ID_COMMAND=() ID_STATUS=()
declare -A ID_DATABASE_RELEASE=() ID_DATABASE_VERSION_SOURCE=()
declare -A ID_DATABASE_PATH=() ID_DATABASE_SIZE=() ID_DATABASE_MTIME=()
declare -A ID_DATABASE_METHOD=() ID_DATABASE_FINGERPRINT=() ID_DATABASE_STATUS=()
declare -A SIF_IDENTITY_CACHE=() MAMBA_IDENTITY_CACHE=() VERSION_CACHE=() VAMB_METADATA_CACHE=() DB_IDENTITY_CACHE=() DB_SNAPSHOT=()
declare -A SIF_OBJECT_CACHE=() MAMBA_OBJECT_CACHE=() BIN_OBJECT_CACHE=()
PLAN_EXECUTABLE=false
PENDING_SAMPLE_MANIFEST_DIR=""
PENDING_SAMPLE_MANIFEST_KIND=""
PENDING_SAMPLE_MANIFEST_TARGET=""
PENDING_SAMPLE_MANIFEST_META=""
SOFTWARE_INVENTORY_ROWS=()
DATABASE_INVENTORY_ROWS=()
INVENTORY_UNKNOWN_COUNT=0
INVENTORY_UNAVAILABLE_COUNT=0

# ── Read File Patterns ────────────────────────────────────────────────────────
READ_SUFFIX_R1="_R1.fastq.gz"
READ_SUFFIX_R2="_R2.fastq.gz"

# ── Compute Resources ─────────────────────────────────────────────────────────
# Use "auto" to detect from hardware, a positive integer to set manually, or
# export THREADS / MEMORY as environment variables before running.
THREADS="${THREADS:-auto}"   # logical CPU cores to use (or "auto")
MEMORY="${MEMORY:-auto}"     # GB RAM cap for MEGAHIT / MetaWRAP (or "auto")

# Conceptual resource representation (F-05 contract)
THREADS_REQUESTED="${THREADS}"
THREADS_EFFECTIVE=""
THREADS_SOURCE=""
THREADS_RAW_SOURCE=""

MEMORY_REQUESTED="${MEMORY}"
MEMORY_EFFECTIVE=""
MEMORY_SOURCE=""
MEMORY_RAW_SOURCE=""

RESOURCES_ARE_FROZEN=false

# ── Resource Safety Margins ───────────────────────────────────────────────────
CPU_RESERVE=2    # logical cores always kept free for the OS
MEM_FRACTION=85  # maximum % of available RAM the pipeline may use

# ── Tool Binaries Directory ───────────────────────────────────────────────────
# Compiled binaries accessed directly. Leave empty ("") if already on $PATH.
BIN_DIR=""

# ── Container / Environment Execution Engine ──────────────────────────────────
# EXEC_MODE: "apptainer" — run isolated steps via Apptainer/Singularity .sif
#            "mamba"     — fall back to  mamba run -n <env>  (original behaviour)
EXEC_MODE="${EXEC_MODE:-apptainer}"

# ── Apptainer/Singularity Container Images (.sif) ────────────────────────────
# SIF_DIR  : local directory containing pre-staged .sif container images.
# AUTO_PULL_SIF : retired in v0.3.2; stage images explicitly via 'make pull-containers'.
SIF_DIR="${SIF_DIR:-./containers}"
AUTO_PULL_SIF=false

# Per-tool image paths and their BioContainers / Docker Hub source URIs.
# Override any path to point to a locally-built or pre-cached .sif.
SIF_FASTP="${SIF_DIR}/fastp.sif"
SIF_FASTP_URI="docker://quay.io/biocontainers/fastp:0.23.4--h125f33a_5"

SIF_MEGAHIT="${SIF_DIR}/megahit.sif"
SIF_MEGAHIT_URI="docker://quay.io/biocontainers/megahit:1.2.9--h43eeafb_4"

SIF_KRAKEN2="${SIF_DIR}/kraken2_bracken.sif"
SIF_KRAKEN2_URI="docker://staphb/kraken2:2.1.3"

SIF_MAPPING="${SIF_DIR}/mapping_depth.sif"
SIF_MAPPING_URI="docker://staphb/bowtie2:2.5.4"

SIF_VAMB="${SIF_DIR}/vamb.sif"
SIF_VAMB_URI="docker://ghcr.io/RasmussenLab/vamb:latest"
VAMB_BINSPLIT_SEPARATOR="${VAMB_BINSPLIT_SEPARATOR:-}"
VAMB_BINSPLIT_SEPARATOR_WAS_SET=false
# Vamb --minfasta is a minimum output-bin size, independent of MIN_CONTIG_LEN.
VAMB_MINFASTA="${VAMB_MINFASTA:-1000}"
VAMB_VERSION=""
VAMB_INTERNAL_MIN_CONTIG_LEN=""
VAMB_DEFAULT_THREADS=""

SIF_METABINNER="${SIF_DIR}/metabinner.sif"
SIF_METABINNER_URI="docker://quay.io/biocontainers/metabinner:1.4.4--pyhdfd78af_0"

SIF_COMEBIN="${SIF_DIR}/comebin.sif"
SIF_COMEBIN_URI="docker://quay.io/biocontainers/comebin:1.0.4--pyhdfd78af_0"

SIF_METAWRAP="${SIF_DIR}/metawrap.sif"
SIF_METAWRAP_URI="docker://quay.io/biocontainers/metawrap-mg:1.3.2--hdfd78af_1"

SIF_CHECKM2="${SIF_DIR}/checkm2.sif"
SIF_CHECKM2_URI="docker://quay.io/biocontainers/checkm2:1.0.2--pyh7cba7a3_0"

SIF_GTDBTK="${SIF_DIR}/gtdbtk.sif"
SIF_GTDBTK_URI="docker://quay.io/biocontainers/gtdbtk:2.4.0--pyhdfd78af_0"

SIF_COVERM="${SIF_DIR}/coverm.sif"
SIF_COVERM_URI="docker://quay.io/biocontainers/coverm:0.6.1--h9f5acd7_1"

# ── Mamba Environment Names (used when EXEC_MODE="mamba") ────────────────────
ENV_VAMB="vamb"
ENV_METABINNER="metabinner_env"
ENV_COMEBIN="comebin_env"
ENV_METAWRAP="metawrap_env"
ENV_CHECKM2="checkm2_env"
ENV_GTDBTK="gtdbtk_env"

# ── Database Paths ────────────────────────────────────────────────────────────
KRAKEN2_DB="${KRAKEN2_DB:-}"
CHECKM2_DB="${CHECKM2_DB:-}"
GTDBTK_DATA_PATH="${GTDBTK_DATA_PATH:-}"

# ── MetaBinner Script Paths ───────────────────────────────────────────────────
# When EXEC_MODE="apptainer" the scripts live inside the container at
# /opt/metabinner/scripts; they do NOT need to be present on the host.
# When EXEC_MODE="mamba" set this to the actual host path.
#
# Smart default: if the variable has not been set (or still holds the
# placeholder), the value is resolved later in main() after EXEC_MODE is known.
# You can always override it by exporting before running:
#   export METABINNER_SCRIPTS_DIR=/my/host/path
_METABINNER_SCRIPTS_DIR_ENV="${METABINNER_SCRIPTS_DIR:-}"
METABINNER_SCRIPTS_DIR=""
METABINNER_RUNNER="${METABINNER_RUNNER:-run_metabinner.sh}"

# ── COMEBin Script Path ───────────────────────────────────────────────────────
# Same logic: run_comebin.sh lives inside the container when EXEC_MODE="apptainer".
COMEBIN_SCRIPT="${COMEBIN_SCRIPT:-run_comebin.sh}"
COMEBIN_VERSION="1.1.0"
COMEBIN_DEVICE="${COMEBIN_DEVICE:-cpu}"
COMEBIN_SEED="${COMEBIN_SEED:-42}"
COMEBIN_DEVICE_CLI_SET=false
COMEBIN_PYTORCH_VERSION="uninspected"
COMEBIN_PYTORCH_CUDA_BUILD="uninspected"
COMEBIN_PYTORCH_CUDA_AVAILABLE="uninspected"
COMEBIN_CUDA_DEVICE_COUNT="uninspected"
COMEBIN_APPTAINER_NV=false

# ── Assembly Parameters ───────────────────────────────────────────────────────
MIN_CONTIG_LEN=1000    # bp — contigs shorter than this are discarded

# ── Kraken2 + Bracken Parameters ─────────────────────────────────────────────
BRACKEN_READ_LEN=150
BRACKEN_TAX_LEVEL="S"   # S=Species G=Genus F=Family O=Order C=Class P=Phylum
BRACKEN_THRESHOLD=10

# ── MAG Quality Filtering (CheckM2) ──────────────────────────────────────────
MIN_COMPLETENESS="${MIN_COMPLETENESS:-70}"
MAX_CONTAMINATION="${MAX_CONTAMINATION:-10}"
MAG_FILTERING_APPLICABLE=false

# ── MetaWrap Refinement Thresholds ────────────────────────────────────────────
METAWRAP_COMPLETENESS=50    # passed to bin_refinement -c
METAWRAP_CONTAMINATION=10   # passed to bin_refinement -x

# ── CoverM Parameters ─────────────────────────────────────────────────────────
COVERM_METHODS="relative_abundance"   # leave empty for CoverM built-in default
COVERM_MIN_COVERED_FRACTION="0.0"

# ── Pipeline Step Flags ───────────────────────────────────────────────────────
RUN_FASTP="${RUN_FASTP:-true}"                # Step 01
RUN_MEGAHIT="${RUN_MEGAHIT:-true}"            # Internal checkpoint 02_megahit
RUN_KRAKEN2="${RUN_KRAKEN2:-true}"            # Internal checkpoint 03_kraken2
RUN_BRACKEN="${RUN_BRACKEN:-true}"
RUN_REASSEMBLY="${RUN_REASSEMBLY:-false}"     # Step 07
RUN_GTDBTK="${RUN_GTDBTK:-true}"              # Step 10
RUN_MAPPING="${RUN_MAPPING:-true}"
RUN_BINNING="${RUN_BINNING:-true}"
_REFINEMENT_MODE_WAS_SET="${REFINEMENT_MODE+x}"
if [[ -z "${_REFINEMENT_MODE_WAS_SET}" && -n "${RUN_REFINEMENT+x}" ]]; then
    case "${RUN_REFINEMENT}" in
        true) REFINEMENT_MODE=auto ;;
        false) REFINEMENT_MODE=never ;;
        *) echo "[ERROR] RUN_REFINEMENT must be true or false." >&2; exit 1 ;;
    esac
else
    REFINEMENT_MODE="${REFINEMENT_MODE:-auto}"
fi
unset RUN_REFINEMENT
SELECTED_BINNERS="${SELECTED_BINNERS:-vamb,metabinner,comebin}"
SELECTED_BINNERS_CANONICAL=""
BINS_DIR_INPUT="${BINS_DIR_INPUT:-}"
BINS_SOURCE="${BINS_SOURCE:-auto}"
RUN_REFINEMENT_EFFECTIVE=false
SELECTED_BINNER_ARRAY=()
BINS_SOURCE_RESOLVED=""
BINS_FOR_REASSEMBLY=""
BINS_FOR_QC=""
RUN_CHECKM2="${RUN_CHECKM2:-true}"
RUN_MAG_FILTERING="${RUN_MAG_FILTERING:-true}"
RUN_COVERM="${RUN_COVERM:-true}"
RUN_SUMMARY="${RUN_SUMMARY:-true}"
RUN_TAXONOMY_SUMMARY="${RUN_TAXONOMY_SUMMARY:-true}"
RUN_MAG_SUMMARY="${RUN_MAG_SUMMARY:-true}"
RUN_RUN_OVERVIEW="${RUN_RUN_OVERVIEW:-true}"
START_FROM="${START_FROM:-}"
STOP_AFTER="${STOP_AFTER:-}"
START_FROM_CANONICAL=""
STOP_AFTER_CANONICAL=""
START_FROM_ORDER=0
STOP_AFTER_ORDER=0
STAGE_REGISTRY_VALIDATED=false
_LAST_VALIDATED_REG_SIG=""
REQUESTED_PROFILE="${PROFILE:-full}"
RESULTING_PROFILE="${REQUESTED_PROFILE}"
NEEDS_READS=false
NEEDS_ASSEMBLY=false
NEEDS_MAGS=false

# ── Execution Flags ───────────────────────────────────────────────────────────
DRY_RUN="${DRY_RUN:-false}"                   # Print commands without running them
FORCE_RERUN="${FORCE_RERUN:-false}"           # Ignore checkpoints and rerun every step
PLAN_MODE="${PLAN_MODE:-false}"
PLAN_FORMAT="text"
PLAN_DETAILS="full"
STRICT_PLAN=false
PLAN_IS_FROZEN=false
COLLECTING_PLAN=false

# ── Configuration Management ──────────────────────────────────────────────────
CONFIG_FILE=""
PRINT_CONFIG=false
PRINT_CONFIG_FORMAT="text"
PRINT_CONFIG_FORMAT_SET=false
EFFECTIVE_CONFIG_DIGEST=""
CONFIG_IS_FROZEN=false
CONFIG_TMPDIR=""

# ── Temporary Workspace ────────────────────────────────────────────────────────
# Captured before any export; used as the environment-tier candidate.
TMPDIR_ENV_ORIGINAL="${TMPDIR:-}"
# CLI option value for --tmpdir (empty means not provided).
PIPELINE_TMPDIR_CLI=""
# Resolved tier: cli | environment | fallback
PIPELINE_TMPDIR_SOURCE=""
# Canonical base directory chosen after precedence resolution.
PIPELINE_TMPDIR_BASE=""
# ${PIPELINE_TMPDIR_BASE}/metagenomics_pipeline
PIPELINE_TMP_PARENT=""
# ${PIPELINE_TMP_PARENT}/${RUN_ID}  — set after plan is frozen
PIPELINE_RUN_TMPDIR=""
# ${PIPELINE_RUN_TMPDIR}/reassembly  — set after plan is frozen
REASSEMBLY_TMPDIR=""
# ${PIPELINE_RUN_TMPDIR}/.pipeline_tmp_owner
PIPELINE_TMP_MARKER=""
# false = remove on controlled success/failure; true = always preserve
KEEP_TEMPORARY=false
# Concatenation strategy name and version (frozen at preflight, not changed at runtime)
REASSEMBLY_TEMP_READS_STRATEGY="gzip-member-concat"
REASSEMBLY_TEMP_READS_STRATEGY_VERSION="1"
# Validation name and version
REASSEMBLY_TEMP_READS_VALIDATION="gzip-integrity-and-source-manifest"
REASSEMBLY_TEMP_READS_VALIDATION_VERSION="1"
# Safety margin multiplier applied to estimated space requirement (≥1.0)
REASSEMBLY_CONCAT_SPACE_FACTOR="1.10"
# Minimum inodes required in the pipeline workspace (pipeline files only)
REQUIRED_FREE_INODES=16
# ── Disk Space Assessment Configuration ───────────────────────────────────────
DISK_WARNING_HEADROOM_FACTOR="1.25"
FASTP_OUTPUT_FACTOR="1.10"
MEGAHIT_WORK_FACTOR="2.50"
KRAKEN_OUTPUT_FACTOR="1.00"
MAPPING_OUTPUT_FACTOR="1.50"
DISK_PRECHECK_STAGES=(
  01_fastp
  02_megahit
  03_kraken2
  04_mapping
  05a_vamb
  05b_metabinner
  05c_comebin
  06_refinement
  07_reassembly
  08_checkm2
  10_gtdbtk
  11_coverm
)

###############################################################################
#  END OF CONFIGURATION                                                       #
###############################################################################

# ── CLI Parsing ───────────────────────────────────────────────────────────────
_show_help() {
    cat <<HELP
${PIPELINE_NAME} ${PIPELINE_VERSION} (${PIPELINE_RELEASE_STATUS}) — Shotgun Metagenomics Pipeline

Usage:
  bash run_metagenomics_pipeline.sh [OPTIONS]

Identity & Inspection:
  -V, --version                Show pipeline identity and exit
      --versions               Inspect tools, runtimes, and databases (read-only)
      --versions-all           Inspect all pipeline components across all stages
      --versions-deep          Compute cryptographic fingerprints during inspection
      --versions-format <text|json>
                               Format inspection report as text or json (default: text)
      --strict-versions        Exit with code 1 if any component is unavailable

Configuration:
      --config <file>          Load JSON configuration file
      --print-config           Display effective configuration and exit (read-only)
      --print-config-format <text|json>
                               Format for --print-config (default: text)

Options:
  -r, --reads-dir <directory>  Directory containing raw paired-end reads
      --clean-reads-dir <dir>  Directory containing externally cleaned reads
      --kraken2-db <directory> Kraken2 database directory
      --checkm2-db <file>      CheckM2 database file
      --gtdbtk-data-path <dir> GTDB-Tk reference data directory
  -a, --assembly-in <file>     External assembly FASTA; requires --no-megahit
      --bam-dir <directory>    External <sample>.sorted.bam files (use --no-mapping)
      --bam-manifest <file>    Tab-separated sample_id, bam, index manifest
      --jgi-depth-file <file>  External JGI depth matrix (use --no-mapping)
  -o, --outdir <directory>     Output directory (default: ./metagenomics_out)
      --metabinner-scripts-dir <directory>
                               MetaBinner scripts path (host path for mamba;
                               defaults to /opt/metabinner/scripts for Apptainer)
  -t, --threads <int>          Override THREADS (overrides "auto" and env var)
  -m, --memory  <int>          Override MEMORY in GB (overrides "auto" and env var)
  -e, --engine  <apptainer|mamba>
                               Select execution engine for pipeline tools.
                               Default: apptainer (uses .sif images from SIF_DIR).
                               Fallback: mamba (uses  mamba run -n <env>).
  --fastp / --no-fastp         Enable/disable fastp (default: enabled)
  --profile <full|taxonomy|assembly|custom>
                               Select both branches or individual stages
  --taxonomy-only              Alias for --profile taxonomy
  --assembly-only              Alias for --profile assembly
  --megahit / --no-megahit     Enable/disable MEGAHIT (default: enabled)
  --kraken2 / --no-kraken2     Enable/disable Kraken2 (default: enabled)
  --bracken / --no-bracken     Enable/disable Bracken abundance estimation (default: enabled)
  --reassembly / --no-reassembly
                               Enable/disable MetaWrap reassembly (default: disabled)
  --tmpdir DIR                 Base directory for temporary pipeline workspaces.
                               The pipeline creates an isolated RUN_ID directory
                               below this location. Priority: CLI > TMPDIR env >
                               fallback (OUTDIR/.tmp). Must be absolute or
                               resolvable to an absolute path.
  --keep-temporary             Preserve the current execution's temporary workspace
                               after success or failure.
  --no-keep-temporary          Remove the current execution's temporary workspace
                               during controlled cleanup (default).
  --gtdbtk / --no-gtdbtk       Enable/disable GTDB-Tk (default: enabled)
  --mapping / --no-mapping     Enable/disable mapping (default: enabled)
  --binning / --no-binning     Enable/disable binning (default: enabled)
  --binners <list>             Comma-separated: vamb,metabinner,comebin
  --comebin-device DEVICE      Training device passed to COMEBin through
                               run_comebin.sh -d. Accepted values: cpu,
                               cuda, cuda:N. Default: cpu.
  --comebin-seed INTEGER       COMEBin random seed (default: 42)
  --min-completeness VALUE     Minimum CheckM2 completeness required to retain
                               a MAG. Inclusive threshold. Default: 70.
  --max-contamination VALUE    Maximum CheckM2 contamination allowed to retain
                               a MAG. Inclusive threshold. Default: 10.
  --vamb-binsplit-separator CHAR
                               Advanced Vamb binsplitting; disabled by default
  --refinement-mode <mode>     Consensus refinement: auto, always, or never
  --refinement                 Alias for --refinement-mode always
  --no-refinement              Alias for --refinement-mode never
  --bins-dir <directory>      Directory containing one external final bin collection
  --bins-source <source>       auto, vamb, metabinner, comebin, refined, or external
  --checkm2 / --no-checkm2     Enable/disable CheckM2 (default: enabled)
  --mag-filtering / --no-mag-filtering
                               Enable/disable MAG filtering (default: enabled)
  --coverm / --no-coverm       Enable/disable CoverM (default: enabled)
  --summary / --no-summary     Enable/disable all summaries (default: enabled)
  --taxonomy-summary / --no-taxonomy-summary
                               Enable/disable read-based taxonomy summary (default: enabled)
  --mag-summary / --no-mag-summary
                               Enable/disable MAG quality/taxonomy/abundance summary (default: enabled)
  --run-overview / --no-run-overview
                               Enable/disable technical run overview (default: enabled)
  --start-from <stage>         Start inclusively from a canonical stage ID or
                               public alias (01_fastp..12c_run_overview)
  --stop-after <stage>         Stop inclusively after a canonical stage ID or
                               public alias (01_fastp..12c_run_overview)
  --plan                       Display the execution plan and decisions without executing analysis
  --plan-format <text|json>    Execution plan format (default: text; requires --plan)
  --plan-details <summary|full>
                               Execution plan detail level (default: full; requires --plan)
  --strict-plan                Exit 1 if any required stage is blocked (requires --plan)
  --dry-run / --no-dry-run     Validate and print the frozen plan without writing results
  --force / --no-force         Force all active stages / cancel prior --force
  --resume                     Reuse compatible checkpoints (default)
  --force-stage <stage>        Force a stage and run its effective descendants (canonical names:
                               fastp, kraken2, megahit, mapping, vamb, metabinner, comebin,
                               refinement, reassembly, checkm2, mag-filtering, gtdbtk, coverm,
                               taxonomy-summary, mag-summary, run-overview)
  --restart-from <stage>       Destructively restart one effective chain
  -h, --help                   Show this help message and exit

Example:
  bash run_metagenomics_pipeline.sh \\
    --reads-dir /data/reads \\
    --kraken2-db /databases/kraken2 \\
    --checkm2-db /databases/checkm2/uniref100.KO.1.dmnd \\
    --gtdbtk-data-path /databases/gtdbtk \\
    --outdir ./metagenomics_out

External assembly (only when downstream stages need one):
  bash run_metagenomics_pipeline.sh --no-megahit \\
    --assembly-in /data/assembly/final.contigs.fa --reads-dir /data/reads

Resource auto-detection:
  When THREADS or MEMORY are set to "auto" (the default), the pipeline
  queries the host hardware and applies safety margins:
    CPU_RESERVE  (default 2)  — cores reserved for the OS
    MEM_FRACTION (default 85) — max % of available RAM to use
  Override any of these in the CONFIGURATION block or via environment variables.

Container engine (EXEC_MODE=apptainer):
  .sif images are resolved from SIF_DIR (default: ./containers/) and must be
  staged explicitly beforehand via 'make pull-containers' (or 'make setup').
  Automatic container pulling during execution is not supported.
  Set EXEC_MODE=mamba to bypass containers entirely and use conda environments.
HELP
    exit 0
}

_show_plan_help() {
    cat <<PLAN_HELP
${PIPELINE_NAME} ${PIPELINE_VERSION} (${PIPELINE_RELEASE_STATUS}) — Execution Plan Inspection

Usage:
  ./run_metagenomics_pipeline.sh --plan [OPTIONS]

Options:
  --plan                       Inspect and display the canonical execution plan in a
                               strictly read-only manner without executing analysis.
  --plan-format <text|json>    Output format: text (default) or json.
  --plan-details <summary|full>
                               Detail level: full (default) or summary.
  --strict-plan                Exit with code 1 if any required stage is blocked.
  --profile <profile>          Target pipeline profile (full, taxonomy, assembly, custom).
  --start-from <stage>         Start inclusively from a canonical stage ID or public alias.
  --stop-after <stage>         Stop inclusively after a canonical stage ID or public alias.
  --force-stage <stage>        Force a stage and its effective descendants.
  --restart-from <stage>       Restart from a boundary stage.
  -h, --help                   Show this help message and exit.

Examples:
  ./run_metagenomics_pipeline.sh --plan
  ./run_metagenomics_pipeline.sh --plan --plan-format json
  ./run_metagenomics_pipeline.sh --plan --plan-details summary
  ./run_metagenomics_pipeline.sh --plan --strict-plan
PLAN_HELP
    exit 0
}

_show_versions_help() {
    cat <<VERSIONS_HELP
${PIPELINE_NAME} ${PIPELINE_VERSION} (${PIPELINE_RELEASE_STATUS}) — Version & Runtime Inspection

Usage:
  ./run_metagenomics_pipeline.sh --versions [OPTIONS]

Options:
  --versions                   Inspect pipeline tools, runtimes, and databases in a
                               strictly read-only manner without executing analysis.
  --versions-all               Inspect all tools, runtimes, and reference databases
                               across all stages, regardless of profile or disabled stages.
  --versions-deep              Perform cryptographic fingerprinting of runtime images
                               and reference databases (except deep GTDB-Tk).
  --versions-format <text|json>
                               Output format: text (default) or json.
  --strict-versions            Exit with non-zero code (1) if any inspected tool, runtime,
                               or database is unavailable or unknown.
  -e, --engine <apptainer|mamba>
                               Execution engine to inspect (default: apptainer).
  --profile <full|taxonomy|assembly|custom>
                               Target profile whose stages should be inspected (default: full).
  --taxonomy-only              Alias for --profile taxonomy.
  --assembly-only              Alias for --profile assembly.
  --kraken2-db <dir>           Path to Kraken2/Bracken database directory.
  --checkm2-db <file>          Path to CheckM2 diamond database file.
  --gtdbtk-data-path <dir>     Path to GTDB-Tk reference data directory.
  --sif-dir <dir>              Directory containing .sif images (default: ./containers).
  --timeout <seconds>          Per-command execution timeout (default: 20s).
  -h, --help                   Show this help message and exit.

Examples:
  ./run_metagenomics_pipeline.sh --versions
  ./run_metagenomics_pipeline.sh --versions --versions-format json
  ./run_metagenomics_pipeline.sh --versions --profile taxonomy
  ./run_metagenomics_pipeline.sh --versions --versions-all --versions-deep
  ./run_metagenomics_pipeline.sh --versions --strict-versions
VERSIONS_HELP
    exit 0
}

# shellcheck disable=SC2034
_handle_versions_mode() {
    local -a raw_args=("$@")
    local req_profile="full"
    local run_megahit=true
    local run_fastp=true
    local run_kraken2=true
    local run_mapping=true
    local run_binning=true
    local run_reassembly=false
    local run_checkm2=true
    local run_mag_filtering=true
    local run_gtdbtk=true
    local run_coverm=true
    local run_summary=true
    local run_taxonomy_summary=true
    local run_mag_summary=true
    local run_run_overview=true
    local selected_binners="${SELECTED_BINNERS:-vamb,metabinner,comebin}"
    local refinement_mode="auto"
    local exec_mode="${EXEC_MODE:-apptainer}"
    local sif_dir="${SIF_DIR:-./containers}"
    local kraken2_db="${KRAKEN2_DB:-}"
    local checkm2_db="${CHECKM2_DB:-}"
    local gtdbtk_data_path="${GTDBTK_DATA_PATH:-}"
    local versions_all=false
    local versions_deep=false
    local versions_format="text"
    local strict_versions=false
    local timeout_val=""

    # First pass: check for profile
    local idx=0
    while (( idx < ${#raw_args[@]} )); do
        local arg="${raw_args[idx]}"
        case "${arg}" in
            --profile)
                if (( idx + 1 < ${#raw_args[@]} )); then
                    req_profile="${raw_args[idx+1]}"
                    idx=$((idx + 2))
                else
                    echo "[ERROR] --profile requires a value (full, taxonomy, assembly, custom)." >&2
                    exit 1
                fi
                ;;
            --taxonomy-only) req_profile="taxonomy"; idx=$((idx + 1)) ;;
            --assembly-only) req_profile="assembly"; idx=$((idx + 1)) ;;
            *) idx=$((idx + 1)) ;;
        esac
    done

    # Apply profile defaults
    case "${req_profile}" in
        full)
            run_megahit=true; run_kraken2=true; run_mapping=true; run_binning=true
            refinement_mode="auto"; run_checkm2=true; run_mag_filtering=true
            run_coverm=true; run_summary=true; run_taxonomy_summary=true
            run_mag_summary=true; run_run_overview=true ;;
        taxonomy)
            run_kraken2=true; run_megahit=false; run_mapping=false; run_binning=false
            refinement_mode="never"; run_reassembly=false; run_checkm2=false
            run_mag_filtering=false; run_gtdbtk=false; run_coverm=false
            run_summary=true; run_taxonomy_summary=true; run_mag_summary=false
            run_run_overview=true ;;
        assembly)
            run_kraken2=false; run_megahit=true; run_mapping=true; run_binning=true
            refinement_mode="auto"; run_checkm2=true; run_mag_filtering=true
            run_coverm=true; run_summary=true; run_taxonomy_summary=false
            run_mag_summary=true; run_run_overview=true ;;
        custom) ;;
        *)
            echo "[ERROR] Invalid profile '${req_profile}' (expected full, taxonomy, assembly, or custom)." >&2
            exit 1 ;;
    esac

    # Second pass: parse overrides and versions flags
    idx=0
    while (( idx < ${#raw_args[@]} )); do
        local arg="${raw_args[idx]}"
        case "${arg}" in
            --versions) idx=$((idx + 1)) ;;
            --versions-all) versions_all=true; idx=$((idx + 1)) ;;
            --versions-deep) versions_deep=true; idx=$((idx + 1)) ;;
            --versions-format)
                if (( idx + 1 < ${#raw_args[@]} )); then
                    local fmt_val="${raw_args[idx+1]}"
                    case "${fmt_val}" in
                        text|json) versions_format="${fmt_val}"; idx=$((idx + 2)) ;;
                        *) echo "[ERROR] Invalid format '${fmt_val}' for --versions-format (expected text or json)." >&2; exit 2 ;;
                    esac
                else
                    echo "[ERROR] --versions-format requires a value (text or json)." >&2
                    exit 2
                fi
                ;;
            --strict-versions) strict_versions=true; idx=$((idx + 1)) ;;
            --timeout)
                if (( idx + 1 < ${#raw_args[@]} )); then
                    timeout_val="${raw_args[idx+1]}"
                    idx=$((idx + 2))
                else
                    echo "[ERROR] --timeout requires a value." >&2
                    exit 1
                fi
                ;;
            -e|--engine)
                if (( idx + 1 < ${#raw_args[@]} )); then
                    local eng_val="${raw_args[idx+1]}"
                    case "${eng_val}" in
                        apptainer|mamba) exec_mode="${eng_val}"; idx=$((idx + 2)) ;;
                        *) echo "[ERROR] --engine must be 'apptainer' or 'mamba'." >&2; exit 1 ;;
                    esac
                else
                    echo "[ERROR] --engine requires a value (apptainer or mamba)." >&2
                    exit 1
                fi
                ;;
            --sif-dir)
                if (( idx + 1 < ${#raw_args[@]} )); then
                    sif_dir="${raw_args[idx+1]}"; idx=$((idx + 2))
                else
                    echo "[ERROR] --sif-dir requires a directory path." >&2
                    exit 1
                fi
                ;;
            --kraken2-db)
                if (( idx + 1 < ${#raw_args[@]} )); then
                    kraken2_db="${raw_args[idx+1]}"; idx=$((idx + 2))
                else
                    echo "[ERROR] --kraken2-db requires a directory value." >&2
                    exit 1
                fi
                ;;
            --checkm2-db)
                if (( idx + 1 < ${#raw_args[@]} )); then
                    checkm2_db="${raw_args[idx+1]}"; idx=$((idx + 2))
                else
                    echo "[ERROR] --checkm2-db requires a file value." >&2
                    exit 1
                fi
                ;;
            --gtdbtk-data-path)
                if (( idx + 1 < ${#raw_args[@]} )); then
                    gtdbtk_data_path="${raw_args[idx+1]}"; idx=$((idx + 2))
                else
                    echo "[ERROR] --gtdbtk-data-path requires a directory value." >&2
                    exit 1
                fi
                ;;
            --fastp) run_fastp=true; idx=$((idx + 1)) ;;
            --no-fastp) run_fastp=false; idx=$((idx + 1)) ;;
            --megahit) run_megahit=true; idx=$((idx + 1)) ;;
            --no-megahit) run_megahit=false; idx=$((idx + 1)) ;;
            --kraken2) run_kraken2=true; idx=$((idx + 1)) ;;
            --no-kraken2) run_kraken2=false; idx=$((idx + 1)) ;;
            --mapping) run_mapping=true; idx=$((idx + 1)) ;;
            --no-mapping) run_mapping=false; idx=$((idx + 1)) ;;
            --binning) run_binning=true; idx=$((idx + 1)) ;;
            --no-binning) run_binning=false; idx=$((idx + 1)) ;;
            --binners)
                if (( idx + 1 < ${#raw_args[@]} )); then
                    selected_binners="${raw_args[idx+1]}"; idx=$((idx + 2))
                else
                    idx=$((idx + 1))
                fi
                ;;
            --refinement-mode)
                if (( idx + 1 < ${#raw_args[@]} )); then
                    refinement_mode="${raw_args[idx+1]}"; idx=$((idx + 2))
                else
                    idx=$((idx + 1))
                fi
                ;;
            --refinement) refinement_mode="always"; idx=$((idx + 1)) ;;
            --no-refinement) refinement_mode="never"; idx=$((idx + 1)) ;;
            --reassembly) run_reassembly=true; idx=$((idx + 1)) ;;
            --no-reassembly) run_reassembly=false; idx=$((idx + 1)) ;;
            --checkm2) run_checkm2=true; idx=$((idx + 1)) ;;
            --no-checkm2) run_checkm2=false; idx=$((idx + 1)) ;;
            --mag-filtering) run_mag_filtering=true; idx=$((idx + 1)) ;;
            --no-mag-filtering) run_mag_filtering=false; idx=$((idx + 1)) ;;
            --gtdbtk) run_gtdbtk=true; idx=$((idx + 1)) ;;
            --no-gtdbtk) run_gtdbtk=false; idx=$((idx + 1)) ;;
            --coverm) run_coverm=true; idx=$((idx + 1)) ;;
            --no-coverm) run_coverm=false; idx=$((idx + 1)) ;;
            --summary) run_summary=true; idx=$((idx + 1)) ;;
            --no-summary) run_summary=false; idx=$((idx + 1)) ;;
            --profile) idx=$((idx + 2)) ;;
            --taxonomy-only|--assembly-only) idx=$((idx + 1)) ;;
            -r|--reads-dir|--clean-reads-dir|-a|--assembly-in|--bam-dir|--bam-manifest|\
            --jgi-depth-file|--force-stage|--restart-from|--bins-dir|--bins-source|\
            --vamb-binsplit-separator|--comebin-device|--comebin-seed|--min-completeness|\
            --max-contamination|--tmpdir|-o|--outdir|--metabinner-scripts-dir|-t|--threads|\
            -m|--memory|--start-from|--stop-after)
                idx=$((idx + 2)) ;;
            --dry-run|--no-dry-run|--force|--no-force|--resume|--keep-temporary|--no-keep-temporary|\
            --bracken|--no-bracken|--taxonomy-summary|--no-taxonomy-summary|--mag-summary|\
            --no-mag-summary|--run-overview|--no-run-overview)
                idx=$((idx + 1)) ;;
            *)
                idx=$((idx + 1)) ;;
        esac
    done

    # Compute active stages
    local -a active_stages=()
    if [[ "${versions_all}" == true ]]; then
        active_stages=(01_fastp 03_kraken2 02_megahit 04_mapping 05a_vamb 05b_metabinner 05c_comebin 06_refinement 07_reassembly 08_checkm2 09_filter_mags 10_gtdbtk 11_coverm 12a_taxonomy_summary 12b_mag_summary 12c_run_overview)
    else
        [[ "${run_fastp}" == true ]] && active_stages+=(01_fastp)
        [[ "${run_kraken2}" == true ]] && active_stages+=(03_kraken2)
        [[ "${run_megahit}" == true ]] && active_stages+=(02_megahit)
        [[ "${run_mapping}" == true ]] && active_stages+=(04_mapping)
        if [[ "${run_binning}" == true ]]; then
            IFS=',' read -r -a b_list <<< "${selected_binners}"
            for b in "${b_list[@]}"; do
                case "${b}" in
                    vamb) active_stages+=(05a_vamb) ;;
                    metabinner) active_stages+=(05b_metabinner) ;;
                    comebin) active_stages+=(05c_comebin) ;;
                esac
            done
        fi
        if [[ "${refinement_mode}" == auto || "${refinement_mode}" == always ]]; then
            active_stages+=(06_refinement)
        fi
        [[ "${run_reassembly}" == true ]] && active_stages+=(07_reassembly)
        [[ "${run_checkm2}" == true ]] && active_stages+=(08_checkm2)
        [[ "${run_mag_filtering}" == true ]] && active_stages+=(09_filter_mags)
        [[ "${run_gtdbtk}" == true ]] && active_stages+=(10_gtdbtk)
        [[ "${run_coverm}" == true ]] && active_stages+=(11_coverm)
    fi

    local stages_joined
    stages_joined="$(IFS=,; echo "${active_stages[*]}")"
    [[ -z "${stages_joined}" ]] && stages_joined="none"

    local -a py_cmd=(
        python3 -B "${PIPELINE_SCRIPTS_DIR}/inspect_versions.py"
        --pipeline-name "${PIPELINE_NAME}"
        --pipeline-version "${PIPELINE_VERSION}"
        --pipeline-status "${PIPELINE_RELEASE_STATUS}"
        --engine "${exec_mode}"
        --sif-dir "${sif_dir}"
        --stages "${stages_joined}"
        --format "${versions_format}"
    )
    [[ "${versions_all}" == true ]] && py_cmd+=(--versions-all)
    [[ "${versions_deep}" == true ]] && py_cmd+=(--versions-deep)
    [[ "${strict_versions}" == true ]] && py_cmd+=(--strict-versions)
    [[ -n "${kraken2_db}" ]] && py_cmd+=(--kraken2-db "${kraken2_db}")
    [[ -n "${checkm2_db}" ]] && py_cmd+=(--checkm2-db "${checkm2_db}")
    [[ -n "${gtdbtk_data_path}" ]] && py_cmd+=(--gtdbtk-data-path "${gtdbtk_data_path}")
    [[ -n "${timeout_val}" ]] && py_cmd+=(--timeout "${timeout_val}")

    trap - ERR
    set +e
    "${py_cmd[@]}"
    local rc=$?
    exit "${rc}"
}

dump_cli_registry() {
    PYTHONDONTWRITEBYTECODE=1 python3 - <<'EOF'
import json

REGISTRY = [
  {"cli_option": "--version", "aliases": ["-V"], "canonical_field": "version", "internal_variable": "VERSION", "value_type": "action", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": None, "terminal_or_persistent": "terminal_action", "config_eligible": False},
  {"cli_option": "--help", "aliases": ["-h"], "canonical_field": "help", "internal_variable": "HELP", "value_type": "action", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": None, "terminal_or_persistent": "terminal_action", "config_eligible": False},
  {"cli_option": "--versions", "aliases": [], "canonical_field": "versions", "internal_variable": "VERSIONS", "value_type": "action", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": None, "terminal_or_persistent": "terminal_action", "config_eligible": False},
  {"cli_option": "--versions-all", "aliases": [], "canonical_field": "versions_all", "internal_variable": "VERSIONS_ALL", "value_type": "boolean", "parser_default": False, "built_in_default": False, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--versions-deep", "aliases": [], "canonical_field": "versions_deep", "internal_variable": "VERSIONS_DEEP", "value_type": "boolean", "parser_default": False, "built_in_default": False, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--versions-format", "aliases": [], "canonical_field": "versions_format", "internal_variable": "VERSIONS_FORMAT", "value_type": "string", "parser_default": "text", "built_in_default": "text", "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--strict-versions", "aliases": [], "canonical_field": "strict_versions", "internal_variable": "STRICT_VERSIONS", "value_type": "boolean", "parser_default": False, "built_in_default": False, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--config", "aliases": [], "canonical_field": "config", "internal_variable": "CONFIG_FILE", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "persistent_operational", "config_eligible": False},
  {"cli_option": "--print-config", "aliases": [], "canonical_field": "print_config", "internal_variable": "PRINT_CONFIG", "value_type": "action", "parser_default": False, "built_in_default": False, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": None, "terminal_or_persistent": "terminal_action", "config_eligible": False},
  {"cli_option": "--print-config-format", "aliases": [], "canonical_field": "print_config_format", "internal_variable": "PRINT_CONFIG_FORMAT", "value_type": "string", "parser_default": "text", "built_in_default": "text", "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--timeout", "aliases": [], "canonical_field": "timeout", "internal_variable": "TIMEOUT", "value_type": "integer", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--plan", "aliases": [], "canonical_field": "plan", "internal_variable": "PLAN_MODE", "value_type": "action", "parser_default": False, "built_in_default": False, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": None, "terminal_or_persistent": "terminal_action", "config_eligible": False},
  {"cli_option": "--plan-format", "aliases": [], "canonical_field": "plan_format", "internal_variable": "PLAN_FORMAT", "value_type": "string", "parser_default": "text", "built_in_default": "text", "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--plan-details", "aliases": [], "canonical_field": "plan_details", "internal_variable": "PLAN_DETAILS", "value_type": "string", "parser_default": "full", "built_in_default": "full", "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--strict-plan", "aliases": [], "canonical_field": "strict_plan", "internal_variable": "STRICT_PLAN", "value_type": "boolean", "parser_default": False, "built_in_default": False, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--dry-run", "aliases": ["--no-dry-run"], "canonical_field": "dry_run", "internal_variable": "DRY_RUN", "value_type": "boolean", "parser_default": False, "built_in_default": False, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--dry-run", "negative": "--no-dry-run"}, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--force", "aliases": ["--no-force"], "canonical_field": "force", "internal_variable": "FORCE_RERUN", "value_type": "action", "parser_default": False, "built_in_default": False, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--force", "negative": "--no-force"}, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--resume", "aliases": [], "canonical_field": "resume", "internal_variable": "RESUME_REQUESTED", "value_type": "action", "parser_default": False, "built_in_default": False, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--force-stage", "aliases": [], "canonical_field": "force_stage", "internal_variable": "FORCE_STAGE_NAMES", "value_type": "string", "parser_default": [], "built_in_default": [], "profile_behavior": "none", "environment_source": None, "repeat_behavior": "accumulate", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--restart-from", "aliases": [], "canonical_field": "restart_from", "internal_variable": "RESTART_FROM_NAME", "value_type": "string", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "error_on_repeat", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "one_shot_control", "config_eligible": False},
  {"cli_option": "--profile", "aliases": ["--taxonomy-only", "--assembly-only"], "canonical_field": "profile", "internal_variable": "REQUESTED_PROFILE", "value_type": "string", "parser_default": "full", "built_in_default": "full", "profile_behavior": "selects_profile", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--reads-dir", "aliases": ["-r"], "canonical_field": "reads_dir", "internal_variable": "READS_DIR", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--clean-reads-dir", "aliases": [], "canonical_field": "clean_reads_dir", "internal_variable": "CLEAN_READS_DIR", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--assembly-in", "aliases": ["-a"], "canonical_field": "assembly_in", "internal_variable": "ASSEMBLY_IN", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--bam-dir", "aliases": [], "canonical_field": "bam_dir", "internal_variable": "BAM_DIR_INPUT", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--bam-manifest", "aliases": [], "canonical_field": "bam_manifest", "internal_variable": "BAM_MANIFEST_INPUT", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--jgi-depth-file", "aliases": [], "canonical_field": "jgi_depth_file", "internal_variable": "JGI_DEPTH_FILE_INPUT", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--bins-dir", "aliases": [], "canonical_field": "bins_dir", "internal_variable": "BINS_DIR_INPUT", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--bins-source", "aliases": [], "canonical_field": "bins_source", "internal_variable": "BINS_SOURCE", "value_type": "string", "parser_default": "auto", "built_in_default": "auto", "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--binners", "aliases": [], "canonical_field": "binners", "internal_variable": "SELECTED_BINNERS", "value_type": "array", "parser_default": ["vamb", "metabinner", "comebin"], "built_in_default": ["vamb", "metabinner", "comebin"], "profile_behavior": "none", "environment_source": None, "repeat_behavior": "replace", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--refinement-mode", "aliases": ["--refinement", "--no-refinement"], "canonical_field": "refinement_mode", "internal_variable": "REFINEMENT_MODE", "value_type": "string", "parser_default": "auto", "built_in_default": "auto", "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--start-from", "aliases": [], "canonical_field": "start_from", "internal_variable": "START_FROM", "value_type": "string", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--stop-after", "aliases": [], "canonical_field": "stop_after", "internal_variable": "STOP_AFTER", "value_type": "string", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--kraken2-db", "aliases": [], "canonical_field": "kraken2_db", "internal_variable": "KRAKEN2_DB", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": "KRAKEN2_DB", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--checkm2-db", "aliases": [], "canonical_field": "checkm2_db", "internal_variable": "CHECKM2_DB", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": "CHECKM2_DB", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--gtdbtk-data-path", "aliases": [], "canonical_field": "gtdbtk_data_path", "internal_variable": "GTDBTK_DATA_PATH", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": "GTDBTK_DATA_PATH", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--metabinner-scripts-dir", "aliases": [], "canonical_field": "metabinner_scripts_dir", "internal_variable": "METABINNER_SCRIPTS_DIR", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": "METABINNER_SCRIPTS_DIR", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--comebin-device", "aliases": [], "canonical_field": "comebin_device", "internal_variable": "COMEBIN_DEVICE", "value_type": "string", "parser_default": "cpu", "built_in_default": "cpu", "profile_behavior": "none", "environment_source": "COMEBIN_DEVICE", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--comebin-seed", "aliases": [], "canonical_field": "comebin_seed", "internal_variable": "COMEBIN_SEED", "value_type": "integer", "parser_default": 42, "built_in_default": 42, "profile_behavior": "none", "environment_source": "COMEBIN_SEED", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--min-completeness", "aliases": [], "canonical_field": "min_completeness", "internal_variable": "MIN_COMPLETENESS", "value_type": "number", "parser_default": 70, "built_in_default": 70, "profile_behavior": "none", "environment_source": "MIN_COMPLETENESS", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--max-contamination", "aliases": [], "canonical_field": "max_contamination", "internal_variable": "MAX_CONTAMINATION", "value_type": "number", "parser_default": 10, "built_in_default": 10, "profile_behavior": "none", "environment_source": "MAX_CONTAMINATION", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--vamb-binsplit-separator", "aliases": [], "canonical_field": "vamb_binsplit_separator", "internal_variable": "VAMB_BINSPLIT_SEPARATOR", "value_type": "string", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": "VAMB_BINSPLIT_SEPARATOR", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--fastp", "aliases": ["--no-fastp"], "canonical_field": "run_fastp", "internal_variable": "RUN_FASTP", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--fastp", "negative": "--no-fastp"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--megahit", "aliases": ["--no-megahit"], "canonical_field": "run_megahit", "internal_variable": "RUN_MEGAHIT", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--megahit", "negative": "--no-megahit"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--kraken2", "aliases": ["--no-kraken2"], "canonical_field": "run_kraken2", "internal_variable": "RUN_KRAKEN2", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--kraken2", "negative": "--no-kraken2"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--bracken", "aliases": ["--no-bracken"], "canonical_field": "run_bracken", "internal_variable": "RUN_BRACKEN", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--bracken", "negative": "--no-bracken"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--mapping", "aliases": ["--no-mapping"], "canonical_field": "run_mapping", "internal_variable": "RUN_MAPPING", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--mapping", "negative": "--no-mapping"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--binning", "aliases": ["--no-binning"], "canonical_field": "run_binning", "internal_variable": "RUN_BINNING", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--binning", "negative": "--no-binning"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--reassembly", "aliases": ["--no-reassembly"], "canonical_field": "run_reassembly", "internal_variable": "RUN_REASSEMBLY", "value_type": "boolean", "parser_default": False, "built_in_default": False, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--reassembly", "negative": "--no-reassembly"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--checkm2", "aliases": ["--no-checkm2"], "canonical_field": "run_checkm2", "internal_variable": "RUN_CHECKM2", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--checkm2", "negative": "--no-checkm2"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--mag-filtering", "aliases": ["--no-mag-filtering"], "canonical_field": "run_mag_filtering", "internal_variable": "RUN_MAG_FILTERING", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--mag-filtering", "negative": "--no-mag-filtering"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--gtdbtk", "aliases": ["--no-gtdbtk"], "canonical_field": "run_gtdbtk", "internal_variable": "RUN_GTDBTK", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--gtdbtk", "negative": "--no-gtdbtk"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--coverm", "aliases": ["--no-coverm"], "canonical_field": "run_coverm", "internal_variable": "RUN_COVERM", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--coverm", "negative": "--no-coverm"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--summary", "aliases": ["--no-summary"], "canonical_field": "run_summary", "internal_variable": "RUN_SUMMARY", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--summary", "negative": "--no-summary"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--taxonomy-summary", "aliases": ["--no-taxonomy-summary"], "canonical_field": "run_taxonomy_summary", "internal_variable": "RUN_TAXONOMY_SUMMARY", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--taxonomy-summary", "negative": "--no-taxonomy-summary"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--mag-summary", "aliases": ["--no-mag-summary"], "canonical_field": "run_mag_summary", "internal_variable": "RUN_MAG_SUMMARY", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--mag-summary", "negative": "--no-mag-summary"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--run-overview", "aliases": ["--no-run-overview"], "canonical_field": "run_run_overview", "internal_variable": "RUN_RUN_OVERVIEW", "value_type": "boolean", "parser_default": True, "built_in_default": True, "profile_behavior": "sets_defaults", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--run-overview", "negative": "--no-run-overview"}, "functional_or_operational": "functional", "terminal_or_persistent": "persistent_functional", "config_eligible": True},
  {"cli_option": "--outdir", "aliases": ["-o"], "canonical_field": "outdir", "internal_variable": "OUTDIR", "value_type": "path", "parser_default": "./metagenomics_out", "built_in_default": "./metagenomics_out", "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "persistent_operational", "config_eligible": True},
  {"cli_option": "--tmpdir", "aliases": [], "canonical_field": "tmpdir", "internal_variable": "PIPELINE_TMPDIR_CLI", "value_type": "path", "parser_default": None, "built_in_default": None, "profile_behavior": "none", "environment_source": "TMPDIR", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "persistent_operational", "config_eligible": True},
  {"cli_option": "--keep-temporary", "aliases": ["--no-keep-temporary"], "canonical_field": "keep_temporary", "internal_variable": "KEEP_TEMPORARY", "value_type": "boolean", "parser_default": False, "built_in_default": False, "profile_behavior": "none", "environment_source": None, "repeat_behavior": "last_occurrence_wins", "boolean_pair": {"positive": "--keep-temporary", "negative": "--no-keep-temporary"}, "functional_or_operational": "operational", "terminal_or_persistent": "persistent_operational", "config_eligible": True},
  {"cli_option": "--threads", "aliases": ["-t"], "canonical_field": "threads", "internal_variable": "THREADS", "value_type": "string_or_integer", "parser_default": "auto", "built_in_default": "auto", "profile_behavior": "none", "environment_source": "THREADS", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "persistent_operational", "config_eligible": True},
  {"cli_option": "--memory", "aliases": ["-m"], "canonical_field": "memory", "internal_variable": "MEMORY", "value_type": "string_or_integer", "parser_default": "auto", "built_in_default": "auto", "profile_behavior": "none", "environment_source": "MEMORY", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "persistent_operational", "config_eligible": True},
  {"cli_option": "--engine", "aliases": ["-e"], "canonical_field": "engine", "internal_variable": "EXEC_MODE", "value_type": "string", "parser_default": "apptainer", "built_in_default": "apptainer", "profile_behavior": "none", "environment_source": "EXEC_MODE", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "persistent_operational", "config_eligible": True},
  {"cli_option": "--sif-dir", "aliases": [], "canonical_field": "sif_dir", "internal_variable": "SIF_DIR", "value_type": "path", "parser_default": "./containers", "built_in_default": "./containers", "profile_behavior": "none", "environment_source": "SIF_DIR", "repeat_behavior": "last_occurrence_wins", "boolean_pair": None, "functional_or_operational": "operational", "terminal_or_persistent": "persistent_operational", "config_eligible": True}
]
print(json.dumps(REGISTRY, indent=2))
EOF
}

dump_internal_cli_state() {
    local -a explicit_arr=()
    local k
    for k in "${!CLI_EXPLICIT_FIELDS[@]}"; do
        explicit_arr+=("${k}")
    done
    local explicit_csv
    explicit_csv="$(IFS=,; printf '%s' "${explicit_arr[*]}")"

    _MN_PROFILE="${REQUESTED_PROFILE}" \
    _MN_THREADS="${THREADS}" \
    _MN_MEMORY="${MEMORY}" \
    _MN_ENGINE="${EXEC_MODE}" \
    _MN_SIF_DIR="${SIF_DIR}" \
    _MN_OUTDIR="${OUTDIR}" \
    _MN_TMPDIR="${PIPELINE_TMPDIR_CLI}" \
    _MN_TMPDIR_ENV="${TMPDIR_ENV_ORIGINAL}" \
    _MN_KEEP_TEMP="${KEEP_TEMPORARY}" \
    _MN_READS_DIR="${READS_DIR}" \
    _MN_CLEAN_READS_DIR="${CLEAN_READS_DIR}" \
    _MN_ASSEMBLY_IN="${ASSEMBLY_IN}" \
    _MN_BAM_DIR="${BAM_DIR_INPUT}" \
    _MN_BAM_MANIFEST="${BAM_MANIFEST_INPUT}" \
    _MN_JGI_DEPTH="${JGI_DEPTH_FILE_INPUT}" \
    _MN_BINS_DIR="${BINS_DIR_INPUT}" \
    _MN_BINS_SOURCE="${BINS_SOURCE}" \
    _MN_BINNERS="${SELECTED_BINNERS}" \
    _MN_REFINEMENT_MODE="${REFINEMENT_MODE}" \
    _MN_START_FROM="${START_FROM}" \
    _MN_STOP_AFTER="${STOP_AFTER}" \
    _MN_KRAKEN2_DB="${KRAKEN2_DB}" \
    _MN_CHECKM2_DB="${CHECKM2_DB}" \
    _MN_GTDBTK_DATA_PATH="${GTDBTK_DATA_PATH}" \
    _MN_METABINNER_SCRIPTS_DIR="${METABINNER_SCRIPTS_DIR}" \
    _MN_COMEBIN_DEVICE="${COMEBIN_DEVICE}" \
    _MN_COMEBIN_SEED="${COMEBIN_SEED}" \
    _MN_MIN_COMPLETENESS="${MIN_COMPLETENESS}" \
    _MN_MAX_CONTAMINATION="${MAX_CONTAMINATION}" \
    _MN_VAMB_SEPARATOR="${VAMB_BINSPLIT_SEPARATOR}" \
    _MN_RUN_FASTP="${RUN_FASTP}" \
    _MN_RUN_MEGAHIT="${RUN_MEGAHIT}" \
    _MN_RUN_KRAKEN2="${RUN_KRAKEN2}" \
    _MN_RUN_BRACKEN="${RUN_BRACKEN}" \
    _MN_RUN_MAPPING="${RUN_MAPPING}" \
    _MN_RUN_BINNING="${RUN_BINNING}" \
    _MN_RUN_REASSEMBLY="${RUN_REASSEMBLY}" \
    _MN_RUN_CHECKM2="${RUN_CHECKM2}" \
    _MN_RUN_MAG_FILTERING="${RUN_MAG_FILTERING}" \
    _MN_RUN_GTDBTK="${RUN_GTDBTK}" \
    _MN_RUN_COVERM="${RUN_COVERM}" \
    _MN_RUN_SUMMARY="${RUN_SUMMARY}" \
    _MN_RUN_TAXONOMY_SUMMARY="${RUN_TAXONOMY_SUMMARY}" \
    _MN_RUN_MAG_SUMMARY="${RUN_MAG_SUMMARY}" \
    _MN_RUN_RUN_OVERVIEW="${RUN_RUN_OVERVIEW}" \
    PYTHONDONTWRITEBYTECODE=1 python3 - "${explicit_csv}" <<'EOF'
import json, os, sys

explicit_raw = sys.argv[1].strip()
explicit_fields = sorted([x for x in explicit_raw.split(",") if x])
state = {
    "explicit_fields": explicit_fields,
    "effective_values": {
        "profile": os.environ.get("_MN_PROFILE", ""),
        "threads": os.environ.get("_MN_THREADS", ""),
        "memory": os.environ.get("_MN_MEMORY", ""),
        "engine": os.environ.get("_MN_ENGINE", ""),
        "sif_dir": os.environ.get("_MN_SIF_DIR", ""),
        "outdir": os.environ.get("_MN_OUTDIR", ""),
        "tmpdir": os.environ.get("_MN_TMPDIR", ""),
        "tmpdir_env": os.environ.get("_MN_TMPDIR_ENV", ""),
        "keep_temporary": os.environ.get("_MN_KEEP_TEMP", "") == "true",
        "reads_dir": os.environ.get("_MN_READS_DIR", ""),
        "clean_reads_dir": os.environ.get("_MN_CLEAN_READS_DIR", ""),
        "assembly_in": os.environ.get("_MN_ASSEMBLY_IN", ""),
        "bam_dir": os.environ.get("_MN_BAM_DIR", ""),
        "bam_manifest": os.environ.get("_MN_BAM_MANIFEST", ""),
        "jgi_depth_file": os.environ.get("_MN_JGI_DEPTH", ""),
        "bins_dir": os.environ.get("_MN_BINS_DIR", ""),
        "bins_source": os.environ.get("_MN_BINS_SOURCE", ""),
        "binners": [b.strip() for b in os.environ.get("_MN_BINNERS", "").split(",") if b.strip()],
        "refinement_mode": os.environ.get("_MN_REFINEMENT_MODE", ""),
        "start_from": os.environ.get("_MN_START_FROM", ""),
        "stop_after": os.environ.get("_MN_STOP_AFTER", ""),
        "kraken2_db": os.environ.get("_MN_KRAKEN2_DB", ""),
        "checkm2_db": os.environ.get("_MN_CHECKM2_DB", ""),
        "gtdbtk_data_path": os.environ.get("_MN_GTDBTK_DATA_PATH", ""),
        "metabinner_scripts_dir": os.environ.get("_MN_METABINNER_SCRIPTS_DIR", ""),
        "comebin_device": os.environ.get("_MN_COMEBIN_DEVICE", ""),
        "comebin_seed": int(os.environ.get("_MN_COMEBIN_SEED", "42")),
        "min_completeness": float(os.environ.get("_MN_MIN_COMPLETENESS", "70")),
        "max_contamination": float(os.environ.get("_MN_MAX_CONTAMINATION", "10")),
        "vamb_binsplit_separator": os.environ.get("_MN_VAMB_SEPARATOR", ""),
        "run_fastp": os.environ.get("_MN_RUN_FASTP", "") == "true",
        "run_megahit": os.environ.get("_MN_RUN_MEGAHIT", "") == "true",
        "run_kraken2": os.environ.get("_MN_RUN_KRAKEN2", "") == "true",
        "run_bracken": os.environ.get("_MN_RUN_BRACKEN", "") == "true",
        "run_mapping": os.environ.get("_MN_RUN_MAPPING", "") == "true",
        "run_binning": os.environ.get("_MN_RUN_BINNING", "") == "true",
        "run_reassembly": os.environ.get("_MN_RUN_REASSEMBLY", "") == "true",
        "run_checkm2": os.environ.get("_MN_RUN_CHECKM2", "") == "true",
        "run_mag_filtering": os.environ.get("_MN_RUN_MAG_FILTERING", "") == "true",
        "run_gtdbtk": os.environ.get("_MN_RUN_GTDBTK", "") == "true",
        "run_coverm": os.environ.get("_MN_RUN_COVERM", "") == "true",
        "run_summary": os.environ.get("_MN_RUN_SUMMARY", "") == "true",
        "run_taxonomy_summary": os.environ.get("_MN_RUN_TAXONOMY_SUMMARY", "") == "true",
        "run_mag_summary": os.environ.get("_MN_RUN_MAG_SUMMARY", "") == "true",
        "run_run_overview": os.environ.get("_MN_RUN_RUN_OVERVIEW", "") == "true",
    }
}
print(json.dumps(state, indent=2))
EOF
}

# ── Terminal Pre-parsing (--version, -V, --versions, --plan, --help) ─────────
_has_version=false
_has_versions=false
_has_plan=false
_has_plan_format=false
_has_plan_details=false
_has_strict_plan=false
_has_dry_run=false
_has_help=false

for _arg in "$@"; do
    case "${_arg}" in
        --dump-cli-registry)
            dump_cli_registry
            exit 0
            ;;
        --version|-V)
            _has_version=true
            ;;
        --versions)
            _has_versions=true
            ;;
        --plan)
            _has_plan=true
            ;;
        --plan-format|--plan-format=*)
            _has_plan_format=true
            ;;
        --plan-details|--plan-details=*)
            _has_plan_details=true
            ;;
        --strict-plan)
            _has_strict_plan=true
            ;;
        --dry-run)
            _has_dry_run=true
            ;;
        --help|-h)
            _has_help=true
            ;;
        --auto-pull-sif|--auto-pull-sif=*|--no-auto-pull-sif)
            echo "[ERROR] Automatic container pulling (--auto-pull-sif / AUTO_PULL_SIF) has been retired and is no longer supported. Prepare required container images explicitly before running: make pull-containers" >&2
            exit 2
            ;;
    esac
done

if [[ "${_has_version}" == true && "${_has_versions}" == true ]]; then
    echo "[ERROR] Cannot combine --version/-V with --versions." >&2
    exit 2
fi

if [[ "${_has_plan}" == true && ( "${_has_version}" == true || "${_has_versions}" == true ) ]]; then
    echo "[ERROR] Cannot combine --plan with --version or --versions." >&2
    exit 2
fi

if [[ "${_has_plan}" == true && "${_has_dry_run}" == true ]]; then
    echo "[ERROR] Cannot combine --plan with --dry-run." >&2
    exit 2
fi

if [[ "${_has_plan}" == false && ( "${_has_plan_format}" == true || "${_has_plan_details}" == true || "${_has_strict_plan}" == true ) ]]; then
    echo "[ERROR] --plan-format, --plan-details, and --strict-plan require --plan." >&2
    exit 2
fi

if [[ "${_has_version}" == true ]]; then
    printf '%s %s (%s)\n' "${PIPELINE_NAME}" "${PIPELINE_VERSION}" "${PIPELINE_RELEASE_STATUS}"
    exit 0
fi

if [[ "${_has_plan}" == true && "${_has_help}" == true ]]; then
    _show_plan_help
fi

if [[ "${_has_versions}" == true && "${_has_help}" == true ]]; then
    _show_versions_help
fi

if [[ "${_has_help}" == true && "${_has_versions}" == false && "${_has_plan}" == false ]]; then
    _show_help
fi

if [[ -n "${AUTO_PULL_SIF_ENV_ORIGINAL}" && "${AUTO_PULL_SIF_ENV_ORIGINAL,,}" != "false" && "${AUTO_PULL_SIF_ENV_ORIGINAL}" != "0" ]]; then
    echo "[ERROR] Automatic container pulling (AUTO_PULL_SIF=${AUTO_PULL_SIF_ENV_ORIGINAL}) has been retired and is no longer supported. Prepare required container images explicitly before running: make pull-containers" >&2
    exit 2
fi

if [[ "${_has_versions}" == true ]]; then
    _handle_versions_mode "$@"
fi

# The last profile is applied first; individual CLI options are then applied
# in original order and always take precedence.
_profile_seen=""
_profile_set() {
    local value="$1"
    case "${value}" in
        full|taxonomy|assembly|custom) ;;
        *) echo "[ERROR] Invalid profile '${value}' (expected full, taxonomy, assembly, or custom)." >&2; exit 2 ;;
    esac
    _profile_seen="${value}"
}
_profile_scan=("$@")
while [[ ${#_profile_scan[@]} -gt 0 ]]; do
    case "${_profile_scan[0]}" in
        --profile)
            [[ ${#_profile_scan[@]} -ge 2 && -n "${_profile_scan[1]}" ]] || {
                echo "[ERROR] --profile requires a value." >&2; exit 2; }
            _profile_set "${_profile_scan[1]}"
            _profile_scan=("${_profile_scan[@]:2}") ;;
        --taxonomy-only) _profile_set taxonomy; _profile_scan=("${_profile_scan[@]:1}") ;;
        --assembly-only) _profile_set assembly; _profile_scan=("${_profile_scan[@]:1}") ;;
        -r|--reads-dir|--clean-reads-dir|--kraken2-db|--checkm2-db|--gtdbtk-data-path|\
        -a|--assembly-in|\
        --bam-dir|--bam-manifest|--jgi-depth-file|--force-stage|--restart-from|\
        --binners|--refinement-mode|--bins-dir|--bins-source|--vamb-binsplit-separator|\
        --comebin-device|--comebin-seed|--min-completeness|--max-contamination|\
        --tmpdir|--plan-format|--plan-details|--sif-dir|--config|--print-config-format|\
        -o|--outdir|--metabinner-scripts-dir|-t|--threads|-m|--memory|-e|--engine|--start-from|--stop-after)
            _profile_scan=("${_profile_scan[@]:2}") ;;
        *) _profile_scan=("${_profile_scan[@]:1}") ;;
    esac
done

if [[ -n "${_profile_seen}" ]]; then
    REQUESTED_PROFILE="${_profile_seen}"
    record_explicit_cli "profile"
else
    REQUESTED_PROFILE="full"
fi
RESULTING_PROFILE="${REQUESTED_PROFILE}"
case "${REQUESTED_PROFILE}" in
    full|taxonomy|assembly|custom) ;;
    *) echo "[ERROR] Invalid profile '${REQUESTED_PROFILE}' (expected full, taxonomy, assembly, or custom)." >&2; exit 2 ;;
esac

case "${REQUESTED_PROFILE}" in
    full)
        RUN_MEGAHIT=true
        RUN_KRAKEN2=true
        RUN_MAPPING=true
        RUN_BINNING=true
        REFINEMENT_MODE=auto
        RUN_CHECKM2=true
        RUN_MAG_FILTERING=true
        RUN_COVERM=true
        RUN_SUMMARY=true
        RUN_TAXONOMY_SUMMARY=true
        RUN_MAG_SUMMARY=true
        RUN_RUN_OVERVIEW=true ;;
    taxonomy)
        RUN_KRAKEN2=true
        RUN_MEGAHIT=false
        RUN_MAPPING=false
        RUN_BINNING=false
        REFINEMENT_MODE=never
        RUN_REASSEMBLY=false
        RUN_CHECKM2=false
        RUN_MAG_FILTERING=false
        RUN_GTDBTK=false
        RUN_COVERM=false
        RUN_SUMMARY=true
        RUN_TAXONOMY_SUMMARY=true
        RUN_MAG_SUMMARY=false
        RUN_RUN_OVERVIEW=true ;;
    assembly)
        RUN_KRAKEN2=false
        RUN_MEGAHIT=true
        RUN_MAPPING=true
        RUN_BINNING=true
        REFINEMENT_MODE=auto
        RUN_CHECKM2=true
        RUN_MAG_FILTERING=true
        RUN_COVERM=true
        RUN_SUMMARY=true
        RUN_TAXONOMY_SUMMARY=false
        RUN_MAG_SUMMARY=true
        RUN_RUN_OVERVIEW=true ;;
    custom) ;;
esac

# ── Baseline Precedence: Apply SUPPORTED_ENV_FIELDS values ────────────────────
if [[ -n "${THREADS_ENV_ORIGINAL:-}" ]]; then THREADS="${THREADS_ENV_ORIGINAL}"; fi
if [[ -n "${MEMORY_ENV_ORIGINAL:-}" ]]; then MEMORY="${MEMORY_ENV_ORIGINAL}"; fi
if [[ -n "${EXEC_MODE_ENV_ORIGINAL:-}" ]]; then EXEC_MODE="${EXEC_MODE_ENV_ORIGINAL}"; fi
if [[ -n "${SIF_DIR_ENV_ORIGINAL:-}" ]]; then SIF_DIR="${SIF_DIR_ENV_ORIGINAL}"; fi
if [[ -n "${KRAKEN2_DB_ENV_ORIGINAL:-}" ]]; then KRAKEN2_DB="${KRAKEN2_DB_ENV_ORIGINAL}"; fi
if [[ -n "${CHECKM2_DB_ENV_ORIGINAL:-}" ]]; then CHECKM2_DB="${CHECKM2_DB_ENV_ORIGINAL}"; fi
if [[ -n "${GTDBTK_DATA_PATH_ENV_ORIGINAL:-}" ]]; then GTDBTK_DATA_PATH="${GTDBTK_DATA_PATH_ENV_ORIGINAL}"; fi
if [[ -n "${METABINNER_SCRIPTS_DIR_ENV_ORIGINAL:-}" ]]; then METABINNER_SCRIPTS_DIR="${METABINNER_SCRIPTS_DIR_ENV_ORIGINAL}"; fi
if [[ -n "${COMEBIN_DEVICE_ENV_ORIGINAL:-}" ]]; then COMEBIN_DEVICE="${COMEBIN_DEVICE_ENV_ORIGINAL}"; fi
if [[ -n "${COMEBIN_SEED_ENV_ORIGINAL:-}" ]]; then COMEBIN_SEED="${COMEBIN_SEED_ENV_ORIGINAL}"; fi
if [[ -n "${MIN_COMPLETENESS_ENV_ORIGINAL:-}" ]]; then MIN_COMPLETENESS="${MIN_COMPLETENESS_ENV_ORIGINAL}"; fi
if [[ -n "${MAX_CONTAMINATION_ENV_ORIGINAL:-}" ]]; then MAX_CONTAMINATION="${MAX_CONTAMINATION_ENV_ORIGINAL}"; fi
if [[ -n "${VAMB_BINSPLIT_SEPARATOR_ENV_ORIGINAL:-}" ]]; then
    VAMB_BINSPLIT_SEPARATOR="${VAMB_BINSPLIT_SEPARATOR_ENV_ORIGINAL}"
    VAMB_BINSPLIT_SEPARATOR_WAS_SET=true
fi

# ── Resource Detection, Resolution, and Freeze ────────────────────────────────

DETECTED_CORES=1
DETECTED_CORES_SOURCE="auto-detected"
DETECTED_MEM_GB=4
DETECTED_MEM_SOURCE="auto-detected"

detect_cpu_resources() {
    local sched_cpu=""
    local cg_cpu=""
    local host_cpu=1

    # 1. Scheduler candidates
    local slurm_val="${SLURM_CPUS_PER_TASK:-}"
    local pbs_val="${PBS_NP:-}"
    local has_slurm=false has_pbs=false

    if [[ -n "${slurm_val}" && "${slurm_val}" =~ ^[1-9][0-9]*$ ]]; then
        has_slurm=true
    fi
    if [[ -n "${pbs_val}" && "${pbs_val}" =~ ^[1-9][0-9]*$ ]]; then
        has_pbs=true
    fi

    if [[ "${has_slurm}" == true ]]; then
        sched_cpu="${slurm_val}"
        if [[ "${has_pbs}" == true ]]; then
            echo "[WARN] [Resources] Both SLURM_CPUS_PER_TASK and PBS_NP detected; selecting Slurm." >&2
        fi
    elif [[ "${has_pbs}" == true ]]; then
        sched_cpu="${pbs_val}"
    fi

    # 2. Cgroup candidates
    local cgroup_dir="${METANEXUS_CGROUP_DIR:-/sys/fs/cgroup}"
    local quota="" period=""
    if [[ -r "${cgroup_dir}/cpu.max" ]]; then
        read -r quota period < "${cgroup_dir}/cpu.max" 2>/dev/null || true
    elif [[ -r "${cgroup_dir}/cpu/cpu.max" ]]; then
        read -r quota period < "${cgroup_dir}/cpu/cpu.max" 2>/dev/null || true
    fi
    if [[ -n "${quota:-}" && "${quota}" != "max" && "${quota}" =~ ^[1-9][0-9]*$ && -n "${period:-}" && "${period}" =~ ^[1-9][0-9]*$ ]]; then
        cg_cpu=$(( quota / period ))
        (( cg_cpu < 1 )) && cg_cpu=1
    else
        quota=""
        period=""
        if [[ -r "${cgroup_dir}/cpu.cfs_quota_us" && -r "${cgroup_dir}/cpu.cfs_period_us" ]]; then
            quota="$(cat "${cgroup_dir}/cpu.cfs_quota_us" 2>/dev/null || true)"
            period="$(cat "${cgroup_dir}/cpu.cfs_period_us" 2>/dev/null || true)"
        elif [[ -r "${cgroup_dir}/cpu/cpu.cfs_quota_us" && -r "${cgroup_dir}/cpu/cpu.cfs_period_us" ]]; then
            quota="$(cat "${cgroup_dir}/cpu/cpu.cfs_quota_us" 2>/dev/null || true)"
            period="$(cat "${cgroup_dir}/cpu/cpu.cfs_period_us" 2>/dev/null || true)"
        fi
        if [[ -n "${quota:-}" && "${quota}" =~ ^[1-9][0-9]*$ && "${quota}" -gt 0 && -n "${period:-}" && "${period}" =~ ^[1-9][0-9]*$ ]]; then
            cg_cpu=$(( quota / period ))
            (( cg_cpu < 1 )) && cg_cpu=1
        fi
    fi

    # 3. Host candidate (finite upper bound)
    if [[ -n "${METANEXUS_TEST_DETECTED_CORES:-}" && "${METANEXUS_TEST_DETECTED_CORES}" =~ ^[1-9][0-9]*$ ]]; then
        host_cpu="${METANEXUS_TEST_DETECTED_CORES}"
    elif [[ -n "${METANEXUS_TEST_THREADS_EFFECTIVE:-}" && "${METANEXUS_TEST_THREADS_EFFECTIVE}" =~ ^[1-9][0-9]*$ ]]; then
        host_cpu="${METANEXUS_TEST_THREADS_EFFECTIVE}"
    else
        local total_cores=1
        if command -v nproc &>/dev/null; then
            total_cores=$(nproc 2>/dev/null || echo 1)
        elif command -v getconf &>/dev/null; then
            total_cores=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
        elif [[ -r /proc/cpuinfo ]]; then
            total_cores=$(grep -c '^processor' /proc/cpuinfo 2>/dev/null || echo 1)
        fi
        [[ -z "${total_cores}" || ! "${total_cores}" =~ ^[1-9][0-9]*$ ]] && total_cores=1
        host_cpu="${total_cores}"
    fi

    # Determine winning minimum among finite positive candidates:
    local min_cpu="${host_cpu}"
    local min_src="auto-detected"

    if [[ -n "${sched_cpu}" && -n "${cg_cpu}" ]]; then
        if (( sched_cpu < cg_cpu )); then
            min_cpu="${sched_cpu}"
            min_src="scheduler"
        elif (( cg_cpu < sched_cpu )); then
            min_cpu="${cg_cpu}"
            min_src="cgroup"
        else
            min_cpu="${cg_cpu}"
            min_src="cgroup"
        fi
    elif [[ -n "${sched_cpu}" ]]; then
        min_cpu="${sched_cpu}"
        min_src="scheduler"
    elif [[ -n "${cg_cpu}" ]]; then
        min_cpu="${cg_cpu}"
        min_src="cgroup"
    fi

    if (( host_cpu < min_cpu )); then
        min_cpu="${host_cpu}"
        min_src="auto-detected"
    fi

    # Apply host margin ONLY when:
    # no valid scheduler CPU allocation exists, AND
    # no valid finite cgroup CPU limit exists, AND
    # host fallback is the selected source, AND
    # host CPUs > 4
    local eff_cpu="${min_cpu}"
    if [[ -z "${sched_cpu}" && -z "${cg_cpu}" && "${min_src}" == "auto-detected" ]]; then
        if (( eff_cpu > 4 )); then
            eff_cpu=$(( eff_cpu - CPU_RESERVE ))
            (( eff_cpu < 1 )) && eff_cpu=1
        fi
    fi

    if [[ -n "${METANEXUS_TEST_RESOURCE_SOURCE:-}" && "${min_src}" == "auto-detected" ]]; then
        min_src="${METANEXUS_TEST_RESOURCE_SOURCE}"
    fi

    DETECTED_CORES="${eff_cpu}"
    DETECTED_CORES_SOURCE="${min_src}"
}

detect_memory_resources() {
    local scheduler_memory_bytes="" sched_raw=""
    local cgroup_memory_bytes="" cg_raw=""
    local host_memory_bytes="" host_raw=""

    # 1. Scheduler candidate
    local slurm_mem="${SLURM_MEM_PER_NODE:-}"
    if [[ -n "${slurm_mem}" && "${slurm_mem}" =~ ^[1-9][0-9]*$ ]]; then
        scheduler_memory_bytes=$(( slurm_mem * 1048576 ))
        if (( slurm_mem < 1024 )); then
            sched_raw="${slurm_mem} MiB"
        else
            sched_raw="$(( slurm_mem / 1024 )) GiB"
        fi
    fi

    # 2. Cgroup candidate
    local cgroup_dir="${METANEXUS_CGROUP_DIR:-/sys/fs/cgroup}"
    local mem_limit=""
    if [[ -r "${cgroup_dir}/memory.max" ]]; then
        mem_limit="$(cat "${cgroup_dir}/memory.max" 2>/dev/null || true)"
    elif [[ -r "${cgroup_dir}/memory/memory.max" ]]; then
        mem_limit="$(cat "${cgroup_dir}/memory/memory.max" 2>/dev/null || true)"
    fi
    if [[ -z "${mem_limit}" || "${mem_limit}" == "max" ]]; then
        if [[ -r "${cgroup_dir}/memory.limit_in_bytes" ]]; then
            mem_limit="$(cat "${cgroup_dir}/memory.limit_in_bytes" 2>/dev/null || true)"
        elif [[ -r "${cgroup_dir}/memory/memory.limit_in_bytes" ]]; then
            mem_limit="$(cat "${cgroup_dir}/memory/memory.limit_in_bytes" 2>/dev/null || true)"
        fi
    fi

    if [[ -n "${mem_limit:-}" && "${mem_limit}" != "max" && "${mem_limit}" =~ ^[0-9]+$ ]]; then
        local is_finite
        is_finite="$(PYTHONDONTWRITEBYTECODE=1 python3 -c 'import sys; v=int(sys.argv[1]); print("true" if 0 < v < 9000000000000000000 else "false")' "${mem_limit}" 2>/dev/null || echo false)"
        if [[ "${is_finite}" == "true" ]]; then
            cgroup_memory_bytes="${mem_limit}"
            if (( mem_limit < 1073741824 )); then
                if (( mem_limit % 1048576 == 0 )); then
                    cg_raw="$(( mem_limit / 1048576 )) MiB"
                else
                    cg_raw="${mem_limit} bytes"
                fi
            else
                cg_raw="$(( mem_limit / 1073741824 )) GiB"
            fi
        fi
    fi

    # 3. Host candidate (finite upper bound)
    if [[ -n "${METANEXUS_TEST_DETECTED_MEM_KB:-}" && "${METANEXUS_TEST_DETECTED_MEM_KB}" =~ ^[1-9][0-9]*$ ]]; then
        host_memory_bytes=$(( METANEXUS_TEST_DETECTED_MEM_KB * 1024 ))
        if (( METANEXUS_TEST_DETECTED_MEM_KB < 1048576 )); then
            if (( METANEXUS_TEST_DETECTED_MEM_KB % 1024 == 0 )); then
                host_raw="$(( METANEXUS_TEST_DETECTED_MEM_KB / 1024 )) MiB"
            else
                host_raw="${METANEXUS_TEST_DETECTED_MEM_KB} KiB"
            fi
        else
            host_raw="$(( METANEXUS_TEST_DETECTED_MEM_KB / 1048576 )) GiB"
        fi
    elif [[ -n "${METANEXUS_TEST_DETECTED_MEM_GB:-}" && "${METANEXUS_TEST_DETECTED_MEM_GB}" =~ ^[0-9]+$ ]]; then
        host_memory_bytes=$(( METANEXUS_TEST_DETECTED_MEM_GB * 1073741824 ))
        host_raw="${METANEXUS_TEST_DETECTED_MEM_GB} GiB"
    elif [[ -n "${METANEXUS_TEST_MEMORY_EFFECTIVE:-}" && "${METANEXUS_TEST_MEMORY_EFFECTIVE}" =~ ^[0-9]+$ ]]; then
        host_memory_bytes=$(( METANEXUS_TEST_MEMORY_EFFECTIVE * 1073741824 ))
        host_raw="${METANEXUS_TEST_MEMORY_EFFECTIVE} GiB"
    else
        local mem_kb=0
        if [[ -r /proc/meminfo ]]; then
            mem_kb=$(awk '/^MemTotal:/{print $2; exit}' /proc/meminfo 2>/dev/null || echo 0)
        fi
        if [[ -n "${mem_kb}" && "${mem_kb}" =~ ^[1-9][0-9]*$ ]]; then
            host_memory_bytes=$(( mem_kb * 1024 ))
            if (( mem_kb < 1048576 )); then
                if (( mem_kb % 1024 == 0 )); then
                    host_raw="$(( mem_kb / 1024 )) MiB"
                else
                    host_raw="${mem_kb} KiB"
                fi
            else
                host_raw="$(( mem_kb / 1048576 )) GiB"
            fi
        else
            host_memory_bytes=$(( 4 * 1073741824 ))
            host_raw="4 GiB"
        fi
    fi

    # Determine winning minimum across all finite positive applicable candidates in bytes
    local final_minimum_bytes="${host_memory_bytes}"
    local min_src="auto-detected"
    local min_raw="${host_raw}"

    if [[ -n "${scheduler_memory_bytes}" && -n "${cgroup_memory_bytes}" ]]; then
        if (( scheduler_memory_bytes < cgroup_memory_bytes )); then
            final_minimum_bytes="${scheduler_memory_bytes}"
            min_src="scheduler"
            min_raw="${sched_raw}"
        elif (( cgroup_memory_bytes < scheduler_memory_bytes )); then
            final_minimum_bytes="${cgroup_memory_bytes}"
            min_src="cgroup"
            min_raw="${cg_raw}"
        else
            final_minimum_bytes="${cgroup_memory_bytes}"
            min_src="cgroup"
            min_raw="${cg_raw}"
        fi
    elif [[ -n "${scheduler_memory_bytes}" ]]; then
        final_minimum_bytes="${scheduler_memory_bytes}"
        min_src="scheduler"
        min_raw="${sched_raw}"
    elif [[ -n "${cgroup_memory_bytes}" ]]; then
        final_minimum_bytes="${cgroup_memory_bytes}"
        min_src="cgroup"
        min_raw="${cg_raw}"
    fi

    if (( host_memory_bytes < final_minimum_bytes )); then
        final_minimum_bytes="${host_memory_bytes}"
        min_src="auto-detected"
        min_raw="${host_raw}"
    fi

    # Validate the selected final minimum before conversion
    if (( final_minimum_bytes < 1073741824 )); then
        echo "[ERROR] Detected memory capacity (${min_raw}) from source '${min_src}' is below the minimum operational requirement of 1 GiB." >&2
        return 1
    fi

    # Convert using floor division
    local eff_mem=$(( final_minimum_bytes / 1073741824 ))

    # Apply host margin ONLY when:
    # no valid scheduler memory allocation exists, AND
    # no valid finite cgroup memory limit exists, AND
    # host fallback is the selected source
    if [[ -z "${scheduler_memory_bytes}" && -z "${cgroup_memory_bytes}" && "${min_src}" == "auto-detected" ]]; then
        local raw_host_gib=$(( final_minimum_bytes / 1073741824 ))
        if (( raw_host_gib >= 4 )); then
            eff_mem=$(( raw_host_gib * MEM_FRACTION / 100 ))
            if (( eff_mem < 4 && raw_host_gib >= 4 )); then
                eff_mem=4
            fi
            (( eff_mem > raw_host_gib )) && eff_mem="${raw_host_gib}"
        else
            eff_mem="${raw_host_gib}"
        fi
    fi

    (( eff_mem < 1 )) && eff_mem=1

    if [[ -n "${METANEXUS_TEST_RESOURCE_SOURCE:-}" && "${min_src}" == "auto-detected" ]]; then
        case "${METANEXUS_TEST_RESOURCE_SOURCE}" in
            auto-detected|scheduler|cgroup)
                min_src="${METANEXUS_TEST_RESOURCE_SOURCE}"
                ;;
            *)
                # Ignore any other value consistently
                ;;
        esac
    fi

    DETECTED_MEM_GB="${eff_mem}"
    DETECTED_MEM_SOURCE="${min_src}"
}

resolve_effective_resources() {
    if [[ "${RESOURCES_ARE_FROZEN:-false}" == true ]]; then
        echo "[ERROR] Mutation after configuration freeze detected." >&2
        exit 3
    fi

    # Determine CPU
    if [[ "${THREADS_REQUESTED}" == "auto" ]]; then
        detect_cpu_resources || return $?
        THREADS_EFFECTIVE="${DETECTED_CORES}"
        THREADS_SOURCE="${DETECTED_CORES_SOURCE}"
    else
        if [[ ! "${THREADS_REQUESTED}" =~ ^[1-9][0-9]*$ ]]; then
            echo "[ERROR] Invalid threads requested: ${THREADS_REQUESTED}" >&2
            exit 2
        fi
        THREADS_EFFECTIVE="${THREADS_REQUESTED}"
        case "${THREADS_RAW_SOURCE}" in
            cli) THREADS_SOURCE="cli" ;;
            config) THREADS_SOURCE="config" ;;
            profile) THREADS_SOURCE="profile" ;;
            environment) THREADS_SOURCE="environment" ;;
            builtin|default|"") THREADS_SOURCE="builtin" ;;
            *) THREADS_SOURCE="${THREADS_RAW_SOURCE}" ;;
        esac
    fi
    THREADS="${THREADS_EFFECTIVE}"
    _PHYS_CORES="${THREADS_EFFECTIVE}"

    # Determine Memory
    if [[ "${MEMORY_REQUESTED}" == "auto" ]]; then
        detect_memory_resources || return $?
        MEMORY_EFFECTIVE="${DETECTED_MEM_GB}"
        MEMORY_SOURCE="${DETECTED_MEM_SOURCE}"
    else
        if [[ ! "${MEMORY_REQUESTED}" =~ ^[1-9][0-9]*$ ]]; then
            echo "[ERROR] Invalid memory requested: ${MEMORY_REQUESTED}" >&2
            exit 2
        fi
        MEMORY_EFFECTIVE="${MEMORY_REQUESTED}"
        case "${MEMORY_RAW_SOURCE}" in
            cli) MEMORY_SOURCE="cli" ;;
            config) MEMORY_SOURCE="config" ;;
            profile) MEMORY_SOURCE="profile" ;;
            environment) MEMORY_SOURCE="environment" ;;
            builtin|default|"") MEMORY_SOURCE="builtin" ;;
            *) MEMORY_SOURCE="${MEMORY_RAW_SOURCE}" ;;
        esac
    fi
    MEMORY="${MEMORY_EFFECTIVE}"
    _PHYS_MEM_GB="${MEMORY_EFFECTIVE}"

    return 0
}

FROZEN_SNAPSHOT=""
FROZEN_THREADS_REQUESTED=""
FROZEN_THREADS_EFFECTIVE=""
FROZEN_THREADS_SOURCE=""
FROZEN_MEMORY_REQUESTED=""
FROZEN_MEMORY_EFFECTIVE=""
FROZEN_MEMORY_SOURCE=""
FROZEN_THREADS=""
FROZEN_MEMORY=""

freeze_effective_configuration() {
    EFFECTIVE_CONFIG_DIGEST="$1"
    CONFIG_IS_FROZEN=true
    RESOURCES_ARE_FROZEN=true
    FROZEN_THREADS_REQUESTED="${THREADS_REQUESTED:-}"
    FROZEN_THREADS_EFFECTIVE="${THREADS_EFFECTIVE:-}"
    FROZEN_THREADS_SOURCE="${THREADS_SOURCE:-}"
    FROZEN_MEMORY_REQUESTED="${MEMORY_REQUESTED:-}"
    FROZEN_MEMORY_EFFECTIVE="${MEMORY_EFFECTIVE:-}"
    FROZEN_MEMORY_SOURCE="${MEMORY_SOURCE:-}"
    FROZEN_THREADS="${THREADS:-}"
    FROZEN_MEMORY="${MEMORY:-}"
    FROZEN_SNAPSHOT="profile=${RESULTING_PROFILE:-}|engine=${EXEC_MODE:-}|outdir=${OUTDIR:-}|reads_dir=${READS_DIR:-}|clean_reads_dir=${CLEAN_READS_DIR:-}|assembly_in=${ASSEMBLY_IN:-}|binners=${SELECTED_BINNERS:-}|bins_source=${BINS_SOURCE:-}|refinement_mode=${REFINEMENT_MODE:-}|start_from=${START_FROM:-}|stop_after=${STOP_AFTER:-}|fastp=${RUN_FASTP:-}|megahit=${RUN_MEGAHIT:-}|kraken2=${RUN_KRAKEN2:-}|mapping=${RUN_MAPPING:-}|binning=${RUN_BINNING:-}|checkm2=${RUN_CHECKM2:-}|mag_filtering=${RUN_MAG_FILTERING:-}|gtdbtk=${RUN_GTDBTK:-}|coverm=${RUN_COVERM:-}|summary=${RUN_SUMMARY:-}|threads_requested=${THREADS_REQUESTED:-}|threads_effective=${THREADS_EFFECTIVE:-}|threads_source=${THREADS_SOURCE:-}|memory_requested=${MEMORY_REQUESTED:-}|memory_effective=${MEMORY_EFFECTIVE:-}|memory_source=${MEMORY_SOURCE:-}|threads=${THREADS:-}|memory=${MEMORY:-}"
}

verify_effective_resources_frozen() {
    if [[ "${RESOURCES_ARE_FROZEN:-false}" != true ]]; then
        echo "[ERROR] Resource freeze verification failed: resources are not frozen." >&2
        exit 3
    fi
    if [[ "${THREADS_REQUESTED:-}" != "${FROZEN_THREADS_REQUESTED:-}" || \
          "${THREADS_EFFECTIVE:-}" != "${FROZEN_THREADS_EFFECTIVE:-}" || \
          "${THREADS_SOURCE:-}" != "${FROZEN_THREADS_SOURCE:-}" || \
          "${MEMORY_REQUESTED:-}" != "${FROZEN_MEMORY_REQUESTED:-}" || \
          "${MEMORY_EFFECTIVE:-}" != "${FROZEN_MEMORY_EFFECTIVE:-}" || \
          "${MEMORY_SOURCE:-}" != "${FROZEN_MEMORY_SOURCE:-}" || \
          "${THREADS:-}" != "${FROZEN_THREADS:-}" || \
          "${MEMORY:-}" != "${FROZEN_MEMORY:-}" ]]; then
        echo "[ERROR] Mutation after resource freeze detected." >&2
        exit 3
    fi
}

verify_effective_configuration_frozen() {
    if [[ "${CONFIG_IS_FROZEN:-false}" != true ]]; then
        echo "[ERROR] Configuration freeze verification failed: configuration is not frozen." >&2
        exit 3
    fi
    if [[ -z "${EFFECTIVE_CONFIG_DIGEST:-}" ]]; then
        echo "[ERROR] Configuration freeze verification failed: missing effective configuration digest." >&2
        exit 3
    fi
    local current_snapshot="profile=${RESULTING_PROFILE:-}|engine=${EXEC_MODE:-}|outdir=${OUTDIR:-}|reads_dir=${READS_DIR:-}|clean_reads_dir=${CLEAN_READS_DIR:-}|assembly_in=${ASSEMBLY_IN:-}|binners=${SELECTED_BINNERS:-}|bins_source=${BINS_SOURCE:-}|refinement_mode=${REFINEMENT_MODE:-}|start_from=${START_FROM:-}|stop_after=${STOP_AFTER:-}|fastp=${RUN_FASTP:-}|megahit=${RUN_MEGAHIT:-}|kraken2=${RUN_KRAKEN2:-}|mapping=${RUN_MAPPING:-}|binning=${RUN_BINNING:-}|checkm2=${RUN_CHECKM2:-}|mag_filtering=${RUN_MAG_FILTERING:-}|gtdbtk=${RUN_GTDBTK:-}|coverm=${RUN_COVERM:-}|summary=${RUN_SUMMARY:-}|threads_requested=${THREADS_REQUESTED:-}|threads_effective=${THREADS_EFFECTIVE:-}|threads_source=${THREADS_SOURCE:-}|memory_requested=${MEMORY_REQUESTED:-}|memory_effective=${MEMORY_EFFECTIVE:-}|memory_source=${MEMORY_SOURCE:-}|threads=${THREADS:-}|memory=${MEMORY:-}"
    if [[ "${current_snapshot}" != "${FROZEN_SNAPSHOT}" ]]; then
        if [[ -n "${METANEXUS_DEBUG_FREEZE:-}" ]]; then
            echo "[DEBUG FREEZE] FROZEN:  ${FROZEN_SNAPSHOT}" >&2
            echo "[DEBUG FREEZE] CURRENT: ${current_snapshot}" >&2
        fi
        echo "[ERROR] Mutation after configuration freeze detected." >&2
        exit 3
    fi
    verify_effective_resources_frozen
}

resolve_effective_configuration() {
    local tmp_layers tmp_resolved
    tmp_layers="$(mktemp "${TMPDIR:-/tmp}/metanexus_layers.XXXXXX.json")"
    tmp_resolved="$(mktemp "${TMPDIR:-/tmp}/metanexus_resolved.XXXXXX.json")"

    local explicit_fields_csv=""
    local f
    for f in "${!CLI_EXPLICIT_FIELDS[@]}"; do
        explicit_fields_csv+="${f},"
    done
    explicit_fields_csv="${explicit_fields_csv%,}"

    _MN_CONFIG_FILE="${CONFIG_FILE:-}" \
    _MN_EXPLICIT_FIELDS="${explicit_fields_csv}" \
    _MN_CLI_PROFILE="${CLI_EXPLICIT_FIELDS[profile]:+${REQUESTED_PROFILE}}" \
    _MN_CLI_READS_DIR="${READS_DIR:-}" \
    _MN_CLI_CLEAN_READS_DIR="${CLEAN_READS_DIR:-}" \
    _MN_CLI_OUTDIR="${OUTDIR:-}" \
    _MN_CLI_TMPDIR="${PIPELINE_TMPDIR_CLI:-}" \
    _MN_CLI_THREADS="${THREADS:-}" \
    _MN_CLI_MEMORY="${MEMORY:-}" \
    _MN_CLI_ENGINE="${EXEC_MODE:-}" \
    _MN_CLI_SIF_DIR="${SIF_DIR:-}" \
    _MN_CLI_ASSEMBLY_IN="${ASSEMBLY_IN:-}" \
    _MN_CLI_BAM_DIR="${BAM_DIR_INPUT:-}" \
    _MN_CLI_BAM_MANIFEST="${BAM_MANIFEST_INPUT:-}" \
    _MN_CLI_JGI_DEPTH="${JGI_DEPTH_FILE_INPUT:-}" \
    _MN_CLI_BINS_DIR="${BINS_DIR_INPUT:-}" \
    _MN_CLI_BINS_SOURCE="${BINS_SOURCE:-}" \
    _MN_CLI_BINNERS="${SELECTED_BINNERS:-}" \
    _MN_CLI_REFINEMENT_MODE="${REFINEMENT_MODE:-}" \
    _MN_CLI_START_FROM="${START_FROM:-}" \
    _MN_CLI_STOP_AFTER="${STOP_AFTER:-}" \
    _MN_CLI_KRAKEN2_DB="${KRAKEN2_DB:-}" \
    _MN_CLI_CHECKM2_DB="${CHECKM2_DB:-}" \
    _MN_CLI_GTDBTK_DATA_PATH="${GTDBTK_DATA_PATH:-}" \
    _MN_CLI_METABINNER_SCRIPTS_DIR="${METABINNER_SCRIPTS_DIR:-}" \
    _MN_CLI_COMEBIN_DEVICE="${COMEBIN_DEVICE:-}" \
    _MN_CLI_COMEBIN_SEED="${COMEBIN_SEED:-}" \
    _MN_CLI_MIN_COMPLETENESS="${MIN_COMPLETENESS:-}" \
    _MN_CLI_MAX_CONTAMINATION="${MAX_CONTAMINATION:-}" \
    _MN_CLI_VAMB_SEPARATOR="${VAMB_BINSPLIT_SEPARATOR:-}" \
    _MN_CLI_KEEP_TEMP="${KEEP_TEMPORARY:-}" \
    _MN_CLI_RUN_FASTP="${RUN_FASTP:-}" \
    _MN_CLI_RUN_MEGAHIT="${RUN_MEGAHIT:-}" \
    _MN_CLI_RUN_KRAKEN2="${RUN_KRAKEN2:-}" \
    _MN_CLI_RUN_BRACKEN="${RUN_BRACKEN:-}" \
    _MN_CLI_RUN_MAPPING="${RUN_MAPPING:-}" \
    _MN_CLI_RUN_BINNING="${RUN_BINNING:-}" \
    _MN_CLI_RUN_REASSEMBLY="${RUN_REASSEMBLY:-}" \
    _MN_CLI_RUN_CHECKM2="${RUN_CHECKM2:-}" \
    _MN_CLI_RUN_MAG_FILTERING="${RUN_MAG_FILTERING:-}" \
    _MN_CLI_RUN_GTDBTK="${RUN_GTDBTK:-}" \
    _MN_CLI_RUN_COVERM="${RUN_COVERM:-}" \
    _MN_CLI_RUN_SUMMARY="${RUN_SUMMARY:-}" \
    _MN_CLI_RUN_TAXONOMY_SUMMARY="${RUN_TAXONOMY_SUMMARY:-}" \
    _MN_CLI_RUN_MAG_SUMMARY="${RUN_MAG_SUMMARY:-}" \
    _MN_CLI_RUN_RUN_OVERVIEW="${RUN_RUN_OVERVIEW:-}" \
    _MN_ENV_TMPDIR="${TMPDIR_ENV_ORIGINAL:-}" \
    _MN_ENV_THREADS="${THREADS_ENV_ORIGINAL:-}" \
    _MN_ENV_MEMORY="${MEMORY_ENV_ORIGINAL:-}" \
    _MN_ENV_EXEC_MODE="${EXEC_MODE_ENV_ORIGINAL:-}" \
    _MN_ENV_SIF_DIR="${SIF_DIR_ENV_ORIGINAL:-}" \
    _MN_ENV_KRAKEN2_DB="${KRAKEN2_DB_ENV_ORIGINAL:-}" \
    _MN_ENV_CHECKM2_DB="${CHECKM2_DB_ENV_ORIGINAL:-}" \
    _MN_ENV_GTDBTK_DATA_PATH="${GTDBTK_DATA_PATH_ENV_ORIGINAL:-}" \
    _MN_ENV_METABINNER_SCRIPTS_DIR="${METABINNER_SCRIPTS_DIR_ENV_ORIGINAL:-}" \
    _MN_ENV_COMEBIN_DEVICE="${COMEBIN_DEVICE_ENV_ORIGINAL:-}" \
    _MN_ENV_COMEBIN_SEED="${COMEBIN_SEED_ENV_ORIGINAL:-}" \
    _MN_ENV_MIN_COMPLETENESS="${MIN_COMPLETENESS_ENV_ORIGINAL:-}" \
    _MN_ENV_MAX_CONTAMINATION="${MAX_CONTAMINATION_ENV_ORIGINAL:-}" \
    _MN_ENV_VAMB_SEPARATOR="${VAMB_BINSPLIT_SEPARATOR_ENV_ORIGINAL:-}" \
    _MN_OUTDIR_DEFAULT_TMP="${OUTDIR}/.tmp" \
    PYTHONDONTWRITEBYTECODE=1 python3 - "${tmp_layers}" <<'EOF'
import json, os, sys
out_file = sys.argv[1]

explicit_raw = os.environ.get("_MN_EXPLICIT_FIELDS", "").strip()
explicit_fields = [x for x in explicit_raw.split(",") if x]

def parse_val(v, val_type):
    if not v:
        return None
    if val_type == "int":
        try: return int(v)
        except ValueError: return v
    if val_type == "float":
        try: return float(v)
        except ValueError: return v
    if val_type == "bool":
        return v.lower() == "true"
    if val_type == "list":
        return [x.strip() for x in v.split(",") if x.strip()]
    return v

cli_values = {
    "profile": os.environ.get("_MN_CLI_PROFILE") or None,
    "reads_dir": os.environ.get("_MN_CLI_READS_DIR") or None,
    "clean_reads_dir": os.environ.get("_MN_CLI_CLEAN_READS_DIR") or None,
    "outdir": os.environ.get("_MN_CLI_OUTDIR") or None,
    "tmpdir": os.environ.get("_MN_CLI_TMPDIR") or None,
    "threads": parse_val(os.environ.get("_MN_CLI_THREADS"), "int"),
    "memory": parse_val(os.environ.get("_MN_CLI_MEMORY"), "int"),
    "engine": os.environ.get("_MN_CLI_ENGINE") or None,
    "sif_dir": os.environ.get("_MN_CLI_SIF_DIR") or None,
    "assembly_in": os.environ.get("_MN_CLI_ASSEMBLY_IN") or None,
    "bam_dir": os.environ.get("_MN_CLI_BAM_DIR") or None,
    "bam_manifest": os.environ.get("_MN_CLI_BAM_MANIFEST") or None,
    "jgi_depth_file": os.environ.get("_MN_CLI_JGI_DEPTH") or None,
    "bins_dir": os.environ.get("_MN_CLI_BINS_DIR") or None,
    "bins_source": os.environ.get("_MN_CLI_BINS_SOURCE") or None,
    "binners": parse_val(os.environ.get("_MN_CLI_BINNERS"), "list"),
    "refinement_mode": os.environ.get("_MN_CLI_REFINEMENT_MODE") or None,
    "start_from": os.environ.get("_MN_CLI_START_FROM") or None,
    "stop_after": os.environ.get("_MN_CLI_STOP_AFTER") or None,
    "kraken2_db": os.environ.get("_MN_CLI_KRAKEN2_DB") or None,
    "checkm2_db": os.environ.get("_MN_CLI_CHECKM2_DB") or None,
    "gtdbtk_data_path": os.environ.get("_MN_CLI_GTDBTK_DATA_PATH") or None,
    "metabinner_scripts_dir": os.environ.get("_MN_CLI_METABINNER_SCRIPTS_DIR") or None,
    "comebin_device": os.environ.get("_MN_CLI_COMEBIN_DEVICE") or None,
    "comebin_seed": parse_val(os.environ.get("_MN_CLI_COMEBIN_SEED"), "int"),
    "min_completeness": parse_val(os.environ.get("_MN_CLI_MIN_COMPLETENESS"), "float"),
    "max_contamination": parse_val(os.environ.get("_MN_CLI_MAX_CONTAMINATION"), "float"),
    "vamb_binsplit_separator": os.environ.get("_MN_CLI_VAMB_SEPARATOR") or None,
    "keep_temporary": parse_val(os.environ.get("_MN_CLI_KEEP_TEMP"), "bool"),
    "run_fastp": parse_val(os.environ.get("_MN_CLI_RUN_FASTP"), "bool"),
    "run_megahit": parse_val(os.environ.get("_MN_CLI_RUN_MEGAHIT"), "bool"),
    "run_kraken2": parse_val(os.environ.get("_MN_CLI_RUN_KRAKEN2"), "bool"),
    "run_bracken": parse_val(os.environ.get("_MN_CLI_RUN_BRACKEN"), "bool"),
    "run_mapping": parse_val(os.environ.get("_MN_CLI_RUN_MAPPING"), "bool"),
    "run_binning": parse_val(os.environ.get("_MN_CLI_RUN_BINNING"), "bool"),
    "run_reassembly": parse_val(os.environ.get("_MN_CLI_RUN_REASSEMBLY"), "bool"),
    "run_checkm2": parse_val(os.environ.get("_MN_CLI_RUN_CHECKM2"), "bool"),
    "run_mag_filtering": parse_val(os.environ.get("_MN_CLI_RUN_MAG_FILTERING"), "bool"),
    "run_gtdbtk": parse_val(os.environ.get("_MN_CLI_RUN_GTDBTK"), "bool"),
    "run_coverm": parse_val(os.environ.get("_MN_CLI_RUN_COVERM"), "bool"),
    "run_summary": parse_val(os.environ.get("_MN_CLI_RUN_SUMMARY"), "bool"),
    "run_taxonomy_summary": parse_val(os.environ.get("_MN_CLI_RUN_TAXONOMY_SUMMARY"), "bool"),
    "run_mag_summary": parse_val(os.environ.get("_MN_CLI_RUN_MAG_SUMMARY"), "bool"),
    "run_run_overview": parse_val(os.environ.get("_MN_CLI_RUN_RUN_OVERVIEW"), "bool"),
}

env_values = {
    "tmpdir": os.environ.get("_MN_ENV_TMPDIR") or None,
    "threads": parse_val(os.environ.get("_MN_ENV_THREADS"), "int"),
    "memory": parse_val(os.environ.get("_MN_ENV_MEMORY"), "int"),
    "engine": os.environ.get("_MN_ENV_EXEC_MODE") or None,
    "sif_dir": os.environ.get("_MN_ENV_SIF_DIR") or None,
    "kraken2_db": os.environ.get("_MN_ENV_KRAKEN2_DB") or None,
    "checkm2_db": os.environ.get("_MN_ENV_CHECKM2_DB") or None,
    "gtdbtk_data_path": os.environ.get("_MN_ENV_GTDBTK_DATA_PATH") or None,
    "metabinner_scripts_dir": os.environ.get("_MN_ENV_METABINNER_SCRIPTS_DIR") or None,
    "comebin_device": os.environ.get("_MN_ENV_COMEBIN_DEVICE") or None,
    "comebin_seed": parse_val(os.environ.get("_MN_ENV_COMEBIN_SEED"), "int"),
    "min_completeness": parse_val(os.environ.get("_MN_ENV_MIN_COMPLETENESS"), "float"),
    "max_contamination": parse_val(os.environ.get("_MN_ENV_MAX_CONTAMINATION"), "float"),
    "vamb_binsplit_separator": os.environ.get("_MN_ENV_VAMB_SEPARATOR") or None,
}
env_values = {k: v for k, v in env_values.items() if v is not None}

payload = {
    "config_file": os.environ.get("_MN_CONFIG_FILE") or None,
    "explicit_cli_profile": os.environ.get("_MN_CLI_PROFILE") or None,
    "explicit_cli_fields": explicit_fields,
    "cli_values": {k: v for k, v in cli_values.items() if v is not None or k in explicit_fields},
    "env_values": env_values,
    "outdir_default_tmp": os.environ.get("_MN_OUTDIR_DEFAULT_TMP"),
}

with open(out_file, "w", encoding="utf-8") as out:
    json.dump(payload, out)
EOF

    if [[ "${PRINT_CONFIG:-false}" == true ]]; then
        local p_fmt="${PRINT_CONFIG_FORMAT:-text}"
        local print_rc=0
        PYTHONDONTWRITEBYTECODE=1 python3 -B "${PIPELINE_SCRIPTS_DIR}/resolve_config.py" \
            --layers-json "${tmp_layers}" \
            --print-config \
            --print-config-format "${p_fmt}" || print_rc=$?
        rm -f "${tmp_layers}" "${tmp_resolved}"
        exit "${print_rc}"
    fi

    local res_rc=0
    PYTHONDONTWRITEBYTECODE=1 python3 -B "${PIPELINE_SCRIPTS_DIR}/resolve_config.py" \
        --layers-json "${tmp_layers}" \
        --out-json "${tmp_resolved}" || res_rc=$?

    if (( res_rc != 0 )); then
        rm -f "${tmp_layers}" "${tmp_resolved}"
        exit "${res_rc}"
    fi

    local key val src
    while IFS= read -r -d '' key && IFS= read -r -d '' val && IFS= read -r -d '' src; do
        case "${key}" in
            profile) REQUESTED_PROFILE="${val}"; RESULTING_PROFILE="${val}" ;;
            reads_dir) READS_DIR="${val}"; RAW_READS_DIR="${val}" ;;
            clean_reads_dir) CLEAN_READS_DIR="${val}" ;;
            outdir) OUTDIR="${val}" ;;
            tmpdir)
                if [[ "${src}" == "config" ]]; then
                    CONFIG_TMPDIR="${val}"
                fi
                ;;
            threads)
                THREADS="${val}"
                THREADS_REQUESTED="${val}"
                THREADS_RAW_SOURCE="${src}"
                ;;
            memory)
                MEMORY="${val}"
                MEMORY_REQUESTED="${val}"
                MEMORY_RAW_SOURCE="${src}"
                ;;
            engine) EXEC_MODE="${val}" ;;
            sif_dir) SIF_DIR="${val}" ;;
            assembly_in) ASSEMBLY_IN="${val}" ;;
            bam_dir) BAM_DIR_INPUT="${val}" ;;
            bam_manifest) BAM_MANIFEST_INPUT="${val}" ;;
            jgi_depth_file) JGI_DEPTH_FILE_INPUT="${val}" ;;
            bins_dir) BINS_DIR_INPUT="${val}" ;;
            bins_source) BINS_SOURCE="${val}" ;;
            binners) SELECTED_BINNERS="${val}" ;;
            refinement_mode) REFINEMENT_MODE="${val}" ;;
            start_from) START_FROM="${val}" ;;
            stop_after) STOP_AFTER="${val}" ;;
            kraken2_db) KRAKEN2_DB="${val}" ;;
            checkm2_db) CHECKM2_DB="${val}" ;;
            gtdbtk_data_path) GTDBTK_DATA_PATH="${val}" ;;
            metabinner_scripts_dir) METABINNER_SCRIPTS_DIR="${val}" ;;
            comebin_device) COMEBIN_DEVICE="${val}" ;;
            comebin_seed) COMEBIN_SEED="${val}" ;;
            min_completeness) MIN_COMPLETENESS="${val}" ;;
            max_contamination) MAX_CONTAMINATION="${val}" ;;
            vamb_binsplit_separator) VAMB_BINSPLIT_SEPARATOR="${val}" ;;
            keep_temporary) KEEP_TEMPORARY="${val}" ;;
            run_fastp) RUN_FASTP="${val}" ;;
            run_megahit) RUN_MEGAHIT="${val}" ;;
            run_kraken2) RUN_KRAKEN2="${val}" ;;
            run_bracken) RUN_BRACKEN="${val}" ;;
            run_mapping) RUN_MAPPING="${val}" ;;
            run_binning) RUN_BINNING="${val}" ;;
            run_reassembly) RUN_REASSEMBLY="${val}" ;;
            run_checkm2) RUN_CHECKM2="${val}" ;;
            run_mag_filtering) RUN_MAG_FILTERING="${val}" ;;
            run_gtdbtk) RUN_GTDBTK="${val}" ;;
            run_coverm) RUN_COVERM="${val}" ;;
            run_summary) RUN_SUMMARY="${val}" ;;
            run_taxonomy_summary) RUN_TAXONOMY_SUMMARY="${val}" ;;
            run_mag_summary) RUN_MAG_SUMMARY="${val}" ;;
            run_run_overview) RUN_RUN_OVERVIEW="${val}" ;;
        esac
    done < <(PYTHONDONTWRITEBYTECODE=1 python3 - "${tmp_resolved}" <<'EOF'
import json, sys
with open(sys.argv[1], "r", encoding="utf-8") as f:
    data = json.load(f)
values = data.get("values", {})
sources = data.get("sources", {})
for k, v in values.items():
    if v is None:
        v_str = ""
    elif isinstance(v, bool):
        v_str = "true" if v else "false"
    elif isinstance(v, list):
        v_str = ",".join(str(x) for x in v)
    else:
        v_str = str(v)
    s_str = str(sources.get(k, ""))
    sys.stdout.buffer.write(k.encode("utf-8") + b"\0" + v_str.encode("utf-8") + b"\0" + s_str.encode("utf-8") + b"\0")
EOF
)

    local res_eff_rc=0
    resolve_effective_resources || res_eff_rc=$?
    if (( res_eff_rc != 0 )); then
        rm -f "${tmp_layers}" "${tmp_resolved}"
        exit "${res_eff_rc}"
    fi

    EFFECTIVE_CONFIG_DIGEST="$(PYTHONDONTWRITEBYTECODE=1 python3 -B -c 'import json, sys; print(json.load(open(sys.argv[1]))["effective_config_digest"])' "${tmp_resolved}")"
    freeze_effective_configuration "${EFFECTIVE_CONFIG_DIGEST}"

    rm -f "${tmp_layers}" "${tmp_resolved}"
}

declare -A _STAGE_ALIAS_TO_ID=(
    [01_fastp]="01_fastp" [fastp]="01_fastp"
    [03_kraken2]="03_kraken2" [kraken2]="03_kraken2"
    [02_megahit]="02_megahit" [megahit]="02_megahit"
    [04_mapping]="04_mapping" [mapping]="04_mapping"
    [05a_vamb]="05a_vamb" [vamb]="05a_vamb"
    [05b_metabinner]="05b_metabinner" [metabinner]="05b_metabinner"
    [05c_comebin]="05c_comebin" [comebin]="05c_comebin"
    [06_refinement]="06_refinement" [refinement]="06_refinement"
    [07_reassembly]="07_reassembly" [reassembly]="07_reassembly"
    [08_checkm2]="08_checkm2" [checkm2]="08_checkm2"
    [09_filter_mags]="09_filter_mags" [mag-filtering]="09_filter_mags"
    [10_gtdbtk]="10_gtdbtk" [gtdbtk]="10_gtdbtk"
    [11_coverm]="11_coverm" [coverm]="11_coverm"
    [12a_taxonomy_summary]="12a_taxonomy_summary" [taxonomy-summary]="12a_taxonomy_summary"
    [12b_mag_summary]="12b_mag_summary" [mag-summary]="12b_mag_summary"
    [12c_run_overview]="12c_run_overview" [run-overview]="12c_run_overview"
)

_resolve_stage_id_fast() {
    local -n _rsf_out="$2"
    local _rsf_val="${_STAGE_ALIAS_TO_ID[$1]:-}"
    if [[ -n "${_rsf_val}" ]]; then
        _rsf_out="${_rsf_val}"
        return 0
    fi
    return 1
}

resolve_stage_id() {
    local _fast_id="${_STAGE_ALIAS_TO_ID[$1]:-}"
    if [[ -n "${_fast_id}" ]]; then
        printf '%s\n' "${_fast_id}"
        return 0
    fi
    case "$1" in
        01_fastp|fastp) printf '%s\n' 01_fastp ;;
        03_kraken2|kraken2) printf '%s\n' 03_kraken2 ;;
        02_megahit|megahit) printf '%s\n' 02_megahit ;;
        04_mapping|mapping) printf '%s\n' 04_mapping ;;
        05a_vamb|vamb) printf '%s\n' 05a_vamb ;;
        05b_metabinner|metabinner) printf '%s\n' 05b_metabinner ;;
        05c_comebin|comebin) printf '%s\n' 05c_comebin ;;
        06_refinement|refinement) printf '%s\n' 06_refinement ;;
        07_reassembly|reassembly) printf '%s\n' 07_reassembly ;;
        08_checkm2|checkm2) printf '%s\n' 08_checkm2 ;;
        09_filter_mags|mag-filtering) printf '%s\n' 09_filter_mags ;;
        10_gtdbtk|gtdbtk) printf '%s\n' 10_gtdbtk ;;
        11_coverm|coverm) printf '%s\n' 11_coverm ;;
        12a_taxonomy_summary|taxonomy-summary) printf '%s\n' 12a_taxonomy_summary ;;
        12b_mag_summary|mag-summary) printf '%s\n' 12b_mag_summary ;;
        12c_run_overview|run-overview) printf '%s\n' 12c_run_overview ;;
        summary|12_summary)
            if declare -F log_error >/dev/null 2>&1; then
                log_error "The monolithic 'summary' stage has been replaced by '12a_taxonomy_summary' ('taxonomy-summary'), '12b_mag_summary' ('mag-summary'), and '12c_run_overview' ('run-overview'). Valid canonical stage IDs: 01_fastp, 03_kraken2, 02_megahit, 04_mapping, 05a_vamb, 05b_metabinner, 05c_comebin, 06_refinement, 07_reassembly, 08_checkm2, 09_filter_mags, 10_gtdbtk, 11_coverm, 12a_taxonomy_summary, 12b_mag_summary, 12c_run_overview."
            else
                echo "[ERROR] The monolithic 'summary' stage has been replaced by '12a_taxonomy_summary' ('taxonomy-summary'), '12b_mag_summary' ('mag-summary'), and '12c_run_overview' ('run-overview'). Valid canonical stage IDs: 01_fastp, 03_kraken2, 02_megahit, 04_mapping, 05a_vamb, 05b_metabinner, 05c_comebin, 06_refinement, 07_reassembly, 08_checkm2, 09_filter_mags, 10_gtdbtk, 11_coverm, 12a_taxonomy_summary, 12b_mag_summary, 12c_run_overview." >&2
            fi
            return 1 ;;
        binning|05_binning)
            if declare -F log_error >/dev/null 2>&1; then
                log_error "Ambiguous stage '$1'. Specify an explicit canonical stage ID: 05a_vamb, 05b_metabinner, 05c_comebin, or 06_refinement. Valid canonical stage IDs: 01_fastp, 03_kraken2, 02_megahit, 04_mapping, 05a_vamb, 05b_metabinner, 05c_comebin, 06_refinement, 07_reassembly, 08_checkm2, 09_filter_mags, 10_gtdbtk, 11_coverm, 12a_taxonomy_summary, 12b_mag_summary, 12c_run_overview."
            else
                echo "[ERROR] Ambiguous stage '$1'. Specify an explicit canonical stage ID: 05a_vamb, 05b_metabinner, 05c_comebin, or 06_refinement. Valid canonical stage IDs: 01_fastp, 03_kraken2, 02_megahit, 04_mapping, 05a_vamb, 05b_metabinner, 05c_comebin, 06_refinement, 07_reassembly, 08_checkm2, 09_filter_mags, 10_gtdbtk, 11_coverm, 12a_taxonomy_summary, 12b_mag_summary, 12c_run_overview." >&2
            fi
            return 1 ;;
        *)
            if declare -F log_error >/dev/null 2>&1; then
                log_error "Unknown or ambiguous stage '$1'. Valid canonical stage IDs: 01_fastp, 03_kraken2, 02_megahit, 04_mapping, 05a_vamb, 05b_metabinner, 05c_comebin, 06_refinement, 07_reassembly, 08_checkm2, 09_filter_mags, 10_gtdbtk, 11_coverm, 12a_taxonomy_summary, 12b_mag_summary, 12c_run_overview (aliases: fastp, kraken2, megahit, mapping, vamb, metabinner, comebin, refinement, reassembly, checkm2, mag-filtering, gtdbtk, coverm, taxonomy-summary, mag-summary, run-overview)."
            else
                echo "[ERROR] Unknown or ambiguous stage '$1'. Valid canonical stage IDs: 01_fastp, 03_kraken2, 02_megahit, 04_mapping, 05a_vamb, 05b_metabinner, 05c_comebin, 06_refinement, 07_reassembly, 08_checkm2, 09_filter_mags, 10_gtdbtk, 11_coverm, 12a_taxonomy_summary, 12b_mag_summary, 12c_run_overview (aliases: fastp, kraken2, megahit, mapping, vamb, metabinner, comebin, refinement, reassembly, checkm2, mag-filtering, gtdbtk, coverm, taxonomy-summary, mag-summary, run-overview)." >&2
            fi
            return 1 ;;
    esac
}

_dump_internal_state=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --internal-dump-state)
            _dump_internal_state=true; shift ;;
        --config)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --config requires a configuration file path." >&2; exit 2; }
            CONFIG_FILE="$2"; record_explicit_cli "config"; shift 2 ;;
        --print-config)
            PRINT_CONFIG=true; record_explicit_cli "print_config"; shift ;;
        --print-config-format)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --print-config-format requires an argument (text|json)." >&2; exit 2; }
            case "$2" in
                text|json) PRINT_CONFIG_FORMAT="$2" ;;
                *) echo "[ERROR] Invalid format for --print-config-format: $2. Allowed: text, json." >&2; exit 2 ;;
            esac
            PRINT_CONFIG_FORMAT_SET=true
            record_explicit_cli "print_config_format"
            shift 2 ;;
        --profile) record_explicit_cli "profile"; shift 2 ;;
        --taxonomy-only|--assembly-only) record_explicit_cli "profile"; shift ;;
        -r|--reads-dir)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] $1 requires a directory value." >&2; exit 1; }
            READS_DIR="$2"; RAW_READS_DIR="$2"; record_explicit_cli "reads_dir"; shift 2 ;;
        --clean-reads-dir)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --clean-reads-dir requires a directory value." >&2; exit 1; }
            CLEAN_READS_DIR="$2"; record_explicit_cli "clean_reads_dir"; shift 2 ;;
        --kraken2-db)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --kraken2-db requires a directory value." >&2; exit 1; }
            KRAKEN2_DB="$2"; record_explicit_cli "kraken2_db"; shift 2 ;;
        --checkm2-db)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --checkm2-db requires a file value." >&2; exit 1; }
            CHECKM2_DB="$2"; record_explicit_cli "checkm2_db"; shift 2 ;;
        --gtdbtk-data-path)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --gtdbtk-data-path requires a directory value." >&2; exit 1; }
            GTDBTK_DATA_PATH="$2"; record_explicit_cli "gtdbtk_data_path"; shift 2 ;;
        --binners)
            [[ -z "${2:-}" || -z "${2//[,[:space:]]/}" || "${2}" == -* ]] && {
                echo "[ERROR] --binners requires a comma-separated method list (Allowed: vamb, metabinner, comebin)." >&2; exit 2; }
            SELECTED_BINNERS="$2"; record_explicit_cli "binners"; shift 2 ;;
        --comebin-device)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --comebin-device requires exactly one value (cpu, cuda, or cuda:N)." >&2; exit 1; }
            COMEBIN_DEVICE="$2"
            COMEBIN_DEVICE_CLI_SET=true
            record_explicit_cli "comebin_device"
            shift 2 ;;
        --comebin-seed)
            [[ -z "${2:-}" || ! "${2}" =~ ^[0-9]+$ ]] && {
                echo "[ERROR] --comebin-seed requires a non-negative integer." >&2; exit 1; }
            COMEBIN_SEED="$2"; record_explicit_cli "comebin_seed"; shift 2 ;;
        --min-completeness)
            [[ "${2+x}" != x ]] && {
                echo "[ERROR] --min-completeness requires a value." >&2; exit 1; }
            MIN_COMPLETENESS="$2"
            record_explicit_cli "min_completeness"
            shift 2 ;;
        --max-contamination)
            [[ "${2+x}" != x ]] && {
                echo "[ERROR] --max-contamination requires a value." >&2; exit 1; }
            MAX_CONTAMINATION="$2"
            record_explicit_cli "max_contamination"
            shift 2 ;;
        --refinement-mode)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --refinement-mode requires auto, always, or never." >&2; exit 1; }
            REFINEMENT_MODE="$2"; record_explicit_cli "refinement_mode"; shift 2 ;;
        --bins-dir)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --bins-dir requires a directory value." >&2; exit 1; }
            BINS_DIR_INPUT="$2"; record_explicit_cli "bins_dir"; shift 2 ;;
        --bins-source)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --bins-source requires auto, vamb, metabinner, comebin, refined, or external." >&2; exit 1; }
            case "${2}" in
                auto|vamb|metabinner|comebin|refined|external) BINS_SOURCE="$2" ;;
                *)
                    echo "\`--bins-source\` selects a logical collection. Use \`--bins-dir DIR\` to provide the location of external bins." >&2
                    exit 1
                    ;;
            esac
            record_explicit_cli "bins_source"
            shift 2 ;;
        --vamb-binsplit-separator)
            [[ "${2+x}" != x ]] && {
                echo "[ERROR] --vamb-binsplit-separator requires exactly one non-empty character." >&2; exit 1; }
            VAMB_BINSPLIT_SEPARATOR="$2"
            VAMB_BINSPLIT_SEPARATOR_WAS_SET=true
            record_explicit_cli "vamb_binsplit_separator"
            shift 2 ;;
        -a|--assembly-in)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] $1 requires a FASTA file value." >&2; exit 1; }
            ASSEMBLY_IN="$2"; record_explicit_cli "assembly_in"; shift 2 ;;
        --bam-dir)
            [[ -z "${2:-}" || "${2}" == -* ]] && { echo "[ERROR] --bam-dir requires a directory value." >&2; exit 1; }
            BAM_DIR_INPUT="$2"; record_explicit_cli "bam_dir"; shift 2 ;;
        --bam-manifest)
            [[ -z "${2:-}" || "${2}" == -* ]] && { echo "[ERROR] --bam-manifest requires a file value." >&2; exit 1; }
            BAM_MANIFEST_INPUT="$2"; record_explicit_cli "bam_manifest"; shift 2 ;;
        --jgi-depth-file)
            [[ -z "${2:-}" || "${2}" == -* ]] && { echo "[ERROR] --jgi-depth-file requires a file value." >&2; exit 1; }
            JGI_DEPTH_FILE_INPUT="$2"; record_explicit_cli "jgi_depth_file"; shift 2 ;;
        -o|--outdir)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] $1 requires a directory value." >&2; exit 1; }
            OUTDIR="$2"; record_explicit_cli "outdir"; shift 2 ;;
        --metabinner-scripts-dir)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --metabinner-scripts-dir requires a directory value." >&2; exit 1; }
            _METABINNER_SCRIPTS_DIR_CLI="$2"; record_explicit_cli "metabinner_scripts_dir"; shift 2 ;;
        -t|--threads)
            [[ -z "${2:-}" || ! "${2}" =~ ^([1-9][0-9]*|auto)$ ]] && {
                echo "[ERROR] --threads requires a positive integer or 'auto'." >&2; exit 2; }
            THREADS="$2"; record_explicit_cli "threads"; shift 2 ;;
        -m|--memory)
            [[ -z "${2:-}" || ! "${2}" =~ ^([1-9][0-9]*|auto)$ ]] && {
                echo "[ERROR] --memory requires a positive integer (GB) or 'auto'." >&2; exit 2; }
            MEMORY="$2"; record_explicit_cli "memory"; shift 2 ;;
        -e|--engine)
            [[ -z "${2:-}" ]] && { echo "[ERROR] --engine requires a value (apptainer|mamba)." >&2; exit 1; }
            case "${2}" in
                apptainer|mamba) EXEC_MODE="${2}"; record_explicit_cli "engine"; shift 2 ;;
                *) echo "[ERROR] --engine must be 'apptainer' or 'mamba'." >&2; exit 1 ;;
            esac ;;
        --sif-dir)
            [[ -z "${2:-}" || "${2}" == -* ]] && {
                echo "[ERROR] --sif-dir requires a directory value." >&2; exit 1; }
            SIF_DIR="$2"; record_explicit_cli "sif_dir"; shift 2 ;;
        --fastp)       RUN_FASTP=true;       record_explicit_cli "run_fastp"; shift ;;
        --no-fastp)    RUN_FASTP=false;      record_explicit_cli "run_fastp"; shift ;;
        --megahit)     RUN_MEGAHIT=true;     record_explicit_cli "run_megahit"; shift ;;
        --no-megahit)  RUN_MEGAHIT=false;    record_explicit_cli "run_megahit"; shift ;;
        --kraken2)     RUN_KRAKEN2=true;     record_explicit_cli "run_kraken2"; shift ;;
        --no-kraken2)  RUN_KRAKEN2=false;    record_explicit_cli "run_kraken2"; shift ;;
        --bracken)     RUN_BRACKEN=true;     record_explicit_cli "run_bracken"; shift ;;
        --no-bracken)  RUN_BRACKEN=false;    record_explicit_cli "run_bracken"; shift ;;
        --reassembly)     RUN_REASSEMBLY=true;  record_explicit_cli "run_reassembly"; shift ;;
        --no-reassembly)  RUN_REASSEMBLY=false; record_explicit_cli "run_reassembly"; shift ;;
        --tmpdir)
            # Reject absent or empty argument; also reject another recognized
            # CLI option appearing where the value should be, but allow paths
            # that begin with '-' (e.g. ./-temporary/work).
            if [[ -z "${2+set}" || -z "${2}" ]]; then
                echo "[ERROR] --tmpdir requires a directory value." >&2; exit 1
            fi
            # Check whether the next token is a recognized pipeline option.
            # We test a curated set of single-token flags and two-token keys;
            # any genuine path cannot match this list even if it starts with '-'.
            case "${2}" in
                --tmpdir|--keep-temporary|--no-keep-temporary|\
                --reassembly|--no-reassembly|--dry-run|--no-dry-run|\
                --force|--no-force|--resume|--force-stage|--restart-from|\
                --plan|--plan-format|--plan-details|--strict-plan|\
                --fastp|--no-fastp|--megahit|--no-megahit|--kraken2|--no-kraken2|\
                --bracken|--no-bracken|--gtdbtk|--no-gtdbtk|--mapping|--no-mapping|\
                --binning|--no-binning|--refinement|--no-refinement|--checkm2|--no-checkm2|\
                --mag-filtering|--no-mag-filtering|--coverm|--no-coverm|\
                --summary|--no-summary|--taxonomy-summary|--no-taxonomy-summary|\
                --mag-summary|--no-mag-summary|--run-overview|--no-run-overview|\
                --taxonomy-only|--assembly-only|\
                -r|--reads-dir|--clean-reads-dir|--kraken2-db|--checkm2-db|\
                --gtdbtk-data-path|-a|--assembly-in|--bam-dir|--bam-manifest|\
                --jgi-depth-file|--binners|\
                --refinement-mode|--bins-dir|--bins-source|--vamb-binsplit-separator|\
                --comebin-device|--comebin-seed|--min-completeness|--max-contamination|\
                -o|--outdir|--metabinner-scripts-dir|-t|--threads|-m|--memory|\
                --sif-dir|\
                -e|--engine|--start-from|--stop-after|--profile|-h|--help)
                    echo "[ERROR] --tmpdir requires a directory value (got recognized option '${2}')." >&2
                    exit 1 ;;
            esac
            PIPELINE_TMPDIR_CLI="${2}"; record_explicit_cli "tmpdir"; shift 2 ;;
        --keep-temporary)    KEEP_TEMPORARY=true;  record_explicit_cli "keep_temporary"; shift ;;
        --no-keep-temporary) KEEP_TEMPORARY=false; record_explicit_cli "keep_temporary"; shift ;;
        --gtdbtk)     RUN_GTDBTK=true;    record_explicit_cli "run_gtdbtk"; shift ;;
        --no-gtdbtk)  RUN_GTDBTK=false;   record_explicit_cli "run_gtdbtk"; shift ;;
        --mapping) RUN_MAPPING=true; record_explicit_cli "run_mapping"; shift ;;
        --no-mapping) RUN_MAPPING=false; record_explicit_cli "run_mapping"; shift ;;
        --binning) RUN_BINNING=true; record_explicit_cli "run_binning"; shift ;;
        --no-binning) RUN_BINNING=false; record_explicit_cli "run_binning"; shift ;;
        --refinement) REFINEMENT_MODE=always; record_explicit_cli "refinement_mode"; shift ;;
        --no-refinement) REFINEMENT_MODE=never; record_explicit_cli "refinement_mode"; shift ;;
        --checkm2) RUN_CHECKM2=true; record_explicit_cli "run_checkm2"; shift ;;
        --no-checkm2) RUN_CHECKM2=false; record_explicit_cli "run_checkm2"; shift ;;
        --mag-filtering) RUN_MAG_FILTERING=true; record_explicit_cli "run_mag_filtering"; shift ;;
        --no-mag-filtering) RUN_MAG_FILTERING=false; record_explicit_cli "run_mag_filtering"; shift ;;
        --coverm) RUN_COVERM=true; record_explicit_cli "run_coverm"; shift ;;
        --no-coverm) RUN_COVERM=false; record_explicit_cli "run_coverm"; shift ;;
        --summary) RUN_SUMMARY=true; record_explicit_cli "run_summary"; shift ;;
        --no-summary) RUN_SUMMARY=false; record_explicit_cli "run_summary"; shift ;;
        --taxonomy-summary) RUN_TAXONOMY_SUMMARY=true; record_explicit_cli "run_taxonomy_summary"; shift ;;
        --no-taxonomy-summary) RUN_TAXONOMY_SUMMARY=false; record_explicit_cli "run_taxonomy_summary"; shift ;;
        --mag-summary) RUN_MAG_SUMMARY=true; record_explicit_cli "run_mag_summary"; shift ;;
        --no-mag-summary) RUN_MAG_SUMMARY=false; record_explicit_cli "run_mag_summary"; shift ;;
        --run-overview) RUN_RUN_OVERVIEW=true; record_explicit_cli "run_run_overview"; shift ;;
        --no-run-overview) RUN_RUN_OVERVIEW=false; record_explicit_cli "run_run_overview"; shift ;;
        --start-from)
            [[ $# -lt 2 || -z "${2:-}" || "${2:-}" == -* ]] && {
                echo "[ERROR] --start-from requires a stage value." >&2; exit 2; }
            resolve_stage_id "${2}" >/dev/null || exit 2
            START_FROM="$2"; record_explicit_cli "start_from"; shift 2 ;;
        --stop-after)
            [[ $# -lt 2 || -z "${2:-}" || "${2:-}" == -* ]] && {
                echo "[ERROR] --stop-after requires a stage value." >&2; exit 2; }
            resolve_stage_id "${2}" >/dev/null || exit 2
            STOP_AFTER="$2"; record_explicit_cli "stop_after"; shift 2 ;;
        --plan)
            PLAN_MODE=true; record_explicit_cli "plan"; shift ;;
        --plan-format)
            [[ -z "${2:-}" || "${2}" == -* ]] && { echo "[ERROR] --plan-format requires a value (text or json)." >&2; exit 2; }
            case "${2}" in
                text|json) PLAN_FORMAT="${2}" ;;
                *) echo "[ERROR] Invalid --plan-format '${2}' (expected text or json)." >&2; exit 2 ;;
            esac
            record_explicit_cli "plan_format"
            shift 2 ;;
        --plan-details)
            [[ -z "${2:-}" || "${2}" == -* ]] && { echo "[ERROR] --plan-details requires a value (summary or full)." >&2; exit 2; }
            case "${2}" in
                summary|full) PLAN_DETAILS="${2}" ;;
                *) echo "[ERROR] Invalid --plan-details '${2}' (expected summary or full)." >&2; exit 2 ;;
            esac
            record_explicit_cli "plan_details"
            shift 2 ;;
        --strict-plan)
            STRICT_PLAN=true; record_explicit_cli "strict_plan"; shift ;;
        --dry-run)     DRY_RUN=true;      record_explicit_cli "dry_run"; shift ;;
        --no-dry-run)  DRY_RUN=false;     record_explicit_cli "dry_run"; shift ;;
        --force)     FORCE_RERUN=true; FORCE_REQUESTED=true; record_explicit_cli "force"; shift ;;
        --no-force)  FORCE_RERUN=false; FORCE_REQUESTED=false; record_explicit_cli "force"; shift ;;
        --resume) RESUME_REQUESTED=true; record_explicit_cli "resume"; shift ;;
        --force-stage)
            [[ -z "${2:-}" || "${2}" == -* ]] && { echo "[ERROR] --force-stage requires a stage name." >&2; exit 2; }
            resolve_stage_id "${2}" >/dev/null 2>&1 || { echo "[ERROR] Unknown stage '${2}' for --force-stage." >&2; exit 2; }
            FORCE_STAGE_NAMES+=("$2"); record_explicit_cli "force_stage"; shift 2 ;;
        --restart-from)
            [[ -z "${2:-}" || "${2}" == -* ]] && { echo "[ERROR] --restart-from requires a stage name." >&2; exit 2; }
            resolve_stage_id "${2}" >/dev/null 2>&1 || { echo "[ERROR] Unknown stage '${2}' for --restart-from." >&2; exit 2; }
            RESTART_REQUEST_COUNT=$((RESTART_REQUEST_COUNT + 1))
            (( RESTART_REQUEST_COUNT == 1 )) || {
                echo "[ERROR] --restart-from may be specified only once." >&2; exit 2; }
            RESTART_FROM_NAME="$2"; RESTART_REQUESTED=true; record_explicit_cli "restart_from"; shift 2 ;;
        -h|--help)  _show_help ;;
        *)  echo "[ERROR] Unknown option: $1. Use -h for help." >&2; exit 2 ;;
    esac
done

if [[ "${_dump_internal_state:-false}" == true ]]; then
    dump_internal_cli_state
    exit 0
fi

if [[ "${PRINT_CONFIG_FORMAT_SET:-false}" == true && "${PRINT_CONFIG:-false}" != true ]]; then
    echo "[ERROR] --print-config-format requires --print-config." >&2
    exit 2
fi

if [[ "${PRINT_CONFIG:-false}" == true ]]; then
    if [[ "${PLAN_MODE:-false}" == true ]]; then
        echo "[ERROR] --print-config cannot be combined with --plan." >&2
        exit 2
    fi
    if [[ "${DRY_RUN:-false}" == true ]]; then
        echo "[ERROR] --print-config cannot be combined with --dry-run." >&2
        exit 2
    fi
    if [[ "${VERSIONS_MODE:-false}" == true ]]; then
        echo "[ERROR] --print-config cannot be combined with --versions." >&2
        exit 2
    fi
fi

resolve_effective_configuration || exit $?

if [[ "${VAMB_BINSPLIT_SEPARATOR_WAS_SET}" == true ]]; then
    python3 - "${VAMB_BINSPLIT_SEPARATOR}" <<'PY_VAMB_SEPARATOR_OPTION'
import sys
separator = sys.argv[1]
if len(separator) != 1 or separator.isspace() or separator in "/>":
    raise SystemExit(
        "[ERROR] --vamb-binsplit-separator requires exactly one non-whitespace "
        "character other than '/' or '>'."
    )
PY_VAMB_SEPARATOR_OPTION
fi

if [[ "${PLAN_MODE}" != true ]]; then
    if [[ "${_has_plan_format}" == true || "${_has_plan_details}" == true || "${STRICT_PLAN}" == true ]]; then
        echo "[ERROR] --plan-format, --plan-details, and --strict-plan require --plan." >&2
        exit 2
    fi
fi

if [[ "${PLAN_MODE}" == true && "${DRY_RUN}" == true ]]; then
    echo "[ERROR] --plan cannot be combined with --dry-run." >&2
    exit 2
fi

if [[ "${FORCE_RERUN}" == true ]]; then FORCE_REQUESTED=true; fi
if [[ "${RESUME_REQUESTED}" == true && ( "${FORCE_REQUESTED}" == true || \
      ${#FORCE_STAGE_NAMES[@]} -gt 0 || "${RESTART_REQUESTED}" == true ) ]]; then
    echo "[ERROR] --resume cannot be combined with --force, --force-stage, or --restart-from." >&2
    exit 2
fi
if [[ "${FORCE_REQUESTED}" == true && ( ${#FORCE_STAGE_NAMES[@]} -gt 0 || "${RESTART_REQUESTED}" == true ) ]]; then
    echo "[ERROR] --force cannot be combined with --force-stage or --restart-from." >&2
    exit 2
fi
if (( ${#FORCE_STAGE_NAMES[@]} > 0 )) && [[ "${RESTART_REQUESTED}" == true ]]; then
    echo "[ERROR] --force-stage cannot be combined with --restart-from." >&2
    exit 2
fi
if [[ "${RESTART_REQUESTED}" == true ]]; then
    RESUME_CONTROL=restart
elif (( ${#FORCE_STAGE_NAMES[@]} > 0 )); then
    RESUME_CONTROL=force-stage
elif [[ "${FORCE_REQUESTED}" == true ]]; then
    RESUME_CONTROL=force
else
    RESUME_CONTROL=resume
fi

# Re-derive per-tool SIF paths after effective SIF_DIR resolution (--sif-dir / config / env / default).
SIF_FASTP="${SIF_DIR}/fastp.sif"
SIF_MEGAHIT="${SIF_DIR}/megahit.sif"
SIF_KRAKEN2="${SIF_DIR}/kraken2_bracken.sif"
SIF_MAPPING="${SIF_DIR}/mapping_depth.sif"
SIF_VAMB="${SIF_DIR}/vamb.sif"
SIF_METABINNER="${SIF_DIR}/metabinner.sif"
SIF_COMEBIN="${SIF_DIR}/comebin.sif"
SIF_METAWRAP="${SIF_DIR}/metawrap.sif"
SIF_CHECKM2="${SIF_DIR}/checkm2.sif"
SIF_GTDBTK="${SIF_DIR}/gtdbtk.sif"
SIF_COVERM="${SIF_DIR}/coverm.sif"

# Resolve MetaBinner's path only after parsing, since --engine may override the environment.
if [[ -n "${_METABINNER_SCRIPTS_DIR_CLI:-}" ]]; then
    METABINNER_SCRIPTS_DIR="${_METABINNER_SCRIPTS_DIR_CLI}"
elif [[ -n "${_METABINNER_SCRIPTS_DIR_ENV}" ]]; then
    METABINNER_SCRIPTS_DIR="${_METABINNER_SCRIPTS_DIR_ENV}"
elif [[ "${EXEC_MODE}" == "apptainer" ]]; then
    METABINNER_SCRIPTS_DIR="/opt/metabinner/scripts"
fi

[[ -n "${BIN_DIR}" ]] && export PATH="${BIN_DIR}:${PATH}"

# ── Colour Helpers & Logging ──────────────────────────────────────────────────
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
CYAN='\033[0;36m'
BOLD='\033[1m'
NC='\033[0m'

visible_stage_number() {
    local requested="$1" internal id enabled number=0
    case "${requested}" in
        01) internal=01_fastp ;;
        02) internal=02_megahit ;;
        03) internal=03_kraken2 ;;
        04) internal=04_mapping ;;
        05a) internal=05a_vamb ;;
        05b) internal=05b_metabinner ;;
        05c) internal=05c_comebin ;;
        06) internal=06_refinement ;;
        07) internal=07_reassembly ;;
        08) internal=08_checkm2 ;;
        09) internal=09_filter_mags ;;
        10) internal=10_gtdbtk ;;
        11) internal=11_coverm ;;
        12a) internal=12a_taxonomy_summary ;;
        12b) internal=12b_mag_summary ;;
        12c) internal=12c_run_overview ;;
        12) internal=12c_run_overview ;;
        *) printf '%s' "${requested}"; return ;;
    esac
    local -a order=(01_fastp 03_kraken2 02_megahit 04_mapping 05a_vamb 05b_metabinner
                   05c_comebin 06_refinement 07_reassembly 08_checkm2 09_filter_mags
                   10_gtdbtk 11_coverm 12a_taxonomy_summary 12b_mag_summary 12c_run_overview)
    for id in "${order[@]}"; do
        case "${id}" in
            01_fastp) enabled="${RUN_FASTP}" ;;
            03_kraken2) enabled="${RUN_KRAKEN2}" ;;
            02_megahit) enabled="${RUN_MEGAHIT}" ;;
            04_mapping) enabled="${RUN_MAPPING}" ;;
            05a_vamb) enabled=false; [[ "${RUN_BINNING}" == true ]] && binner_selected vamb && enabled=true ;;
            05b_metabinner) enabled=false; [[ "${RUN_BINNING}" == true ]] && binner_selected metabinner && enabled=true ;;
            05c_comebin) enabled=false; [[ "${RUN_BINNING}" == true ]] && binner_selected comebin && enabled=true ;;
            06_refinement) enabled="${RUN_REFINEMENT_EFFECTIVE}" ;;
            07_reassembly) enabled="${RUN_REASSEMBLY}" ;;
            08_checkm2) enabled="${RUN_CHECKM2}" ;;
            09_filter_mags) enabled="${RUN_MAG_FILTERING}" ;;
            10_gtdbtk) enabled="${RUN_GTDBTK}" ;;
            11_coverm) enabled="${RUN_COVERM}" ;;
            12a_taxonomy_summary) enabled=false; [[ "${RUN_SUMMARY}" == true && "${RUN_TAXONOMY_SUMMARY}" == true && "${RUN_KRAKEN2}" == true ]] && enabled=true ;;
            12b_mag_summary) enabled=false; [[ "${RUN_SUMMARY}" == true && "${RUN_MAG_SUMMARY}" == true && ( "${RUN_CHECKM2}" == true || "${RUN_MAG_FILTERING}" == true || "${RUN_GTDBTK}" == true || "${RUN_COVERM}" == true ) ]] && enabled=true ;;
            12c_run_overview) enabled=false; [[ "${RUN_SUMMARY}" == true && "${RUN_RUN_OVERVIEW}" == true ]] && enabled=true ;;
        esac
        [[ "${enabled}" == true ]] || continue
        number=$((number + 1))
        [[ "${id}" == "${internal}" ]] && { printf '%02d' "${number}"; return; }
    done
    printf '%s' "${requested}"
}

_format_visible_steps() {
    local text="$*" internal visible
    local -a replacements=()
    for internal in 01 02 03 04 05a 05b 05c 06 07 08 09 10 11 12 12a 12b 12c; do
        replacements+=(-e "s/\\[Step ${internal}\\]/__STEP_${internal}__/g")
    done
    for internal in 01 02 03 04 05a 05b 05c 06 07 08 09 10 11 12 12a 12b 12c; do
        visible="$(visible_stage_number "${internal}")"
        replacements+=(-e "s/__STEP_${internal}__/[Step ${visible}]/g")
    done
    text="$(printf '%s' "${text}" | sed "${replacements[@]}")"
    printf '%s' "${text}"
}

log_info()  {
    if [[ "${PLAN_MODE:-false}" == true ]]; then
        echo -e "${GREEN}[INFO]${NC}  $(date '+%Y-%m-%d %H:%M:%S')  $(_format_visible_steps "$*")" >&2
    else
        echo -e "${GREEN}[INFO]${NC}  $(date '+%Y-%m-%d %H:%M:%S')  $(_format_visible_steps "$*")"
    fi
}
log_warn()  {
    if [[ "${PLAN_MODE:-false}" == true ]]; then
        echo -e "${YELLOW}[WARN]${NC}  $(date '+%Y-%m-%d %H:%M:%S')  $(_format_visible_steps "$*")" >&2
    else
        echo -e "${YELLOW}[WARN]${NC}  $(date '+%Y-%m-%d %H:%M:%S')  $(_format_visible_steps "$*")"
    fi
}
log_error() { echo -e "${RED}[ERROR]${NC} $(date '+%Y-%m-%d %H:%M:%S')  $(_format_visible_steps "$*")" >&2; }
log_step()  {
    local n="$1"; shift
    n="$(visible_stage_number "${n}")"
    echo -e "\n${CYAN}${BOLD}╔══════════════════════════════════════════════════════════════╗${NC}"
    echo -e "${CYAN}${BOLD}║  [Step ${n}]  $*${NC}"
    echo -e "${CYAN}${BOLD}╚══════════════════════════════════════════════════════════════╝${NC}\n"
}

validate_percentage_threshold() {
    local name="$1"
    local value="$2"
    if ! LC_ALL=C awk -v value="${value}" '
        BEGIN {
            if (value !~ /^[0-9]+([.][0-9]+)?$/ || value < 0 || value > 100) {
                exit 1
            }
        }
    '; then
        log_error "${name} must be a number between 0 and 100: ${value}"
        return 1
    fi
}

# ── Sanitization Helpers ──────────────────────────────────────────────────────
sanitize_command() {
    local -a cmd=("$@")
    local str=""
    if (( ${#cmd[@]} > 0 )); then
        printf -v str '%q ' "${cmd[@]}"
        str="${str% }"
    fi
    str="$(printf '%s' "${str}" | sed -E \
        -e 's/(--(token|password|secret|credential|api-key|key|access-token))([= ])([^ ]+)/\1\3<redacted>/gI' \
        -e 's/\b(TOKEN|PASSWORD|SECRET|CREDENTIAL|API_KEY|ACCESS_TOKEN)=([^ ]+)/\1=<redacted>/gI')"
    printf '%s' "${str}"
}

sanitize_shell_command() {
    local str="${1:-}"
    str="$(printf '%s' "${str}" | sed -E \
        -e 's/(--(token|password|secret|credential|api-key|key|access-token))([= ])([^ ]+)/\1\3<redacted>/gI' \
        -e 's/\b(TOKEN|PASSWORD|SECRET|CREDENTIAL|API_KEY|ACCESS_TOKEN)=([^ ]+)/\1=<redacted>/gI')"
    printf '%s' "${str}"
}

sanitize_tsv_field() {
    local val="${1:-unknown}"
    local default="${2:-unknown}"
    val="$(printf '%s' "${val}" | tr '\r\n\t' '   ' | sed -E 's/[[:space:]]+/ /g' | sed -E 's/^ +| +$//g')"
    val="$(sanitize_shell_command "${val}")"
    [[ -z "${val}" ]] && val="${default}"
    printf '%s' "${val}"
}

# ── Temporary Workspace Management ───────────────────────────────────────────
#
# Tracking variables for error records and status reporting
TEMPORARY_CLEANUP_STATUS="not-applicable"
TEMPORARY_FILES_PRESERVED=false

#
# resolve_pipeline_tmpdir_base
#   Applies precedence: CLI > TMPDIR env > fallback (OUTDIR/.tmp).
#   Sets PIPELINE_TMPDIR_SOURCE and PIPELINE_TMPDIR_BASE.
#   Must be called during preflight after OUTDIR is known.
#   Does NOT create any directories — that happens in create_pipeline_run_tmpdir.
#
resolve_pipeline_tmpdir_base() {
    local candidate="" source="" outdir_abs=""
    outdir_abs="$(realpath -m -- "${OUTDIR}" 2>/dev/null || printf '%s' "${OUTDIR}")"

    # ── Canonicalize a path (may or may not exist) ────────────────────────────
    _canonicalize_tmpdir_path() {
        local raw="$1"
        local abs=""

        if [[ -L "${raw}" ]]; then
            log_error "[Tmpdir] Base directory is a symlink — refusing: ${raw}"
            return 1
        fi

        if [[ -e "${raw}" ]]; then
            abs="$(realpath -- "${raw}" 2>/dev/null)" || {
                log_error "[Tmpdir] realpath failed for existing path: ${raw}"
                return 1
            }
        else
            # realpath -m accepts non-existent paths; fall back to manual
            if realpath --help 2>&1 | grep -q '\-m'; then
                abs="$(realpath -m -- "${raw}" 2>/dev/null)" || {
                    log_error "[Tmpdir] realpath -m failed for: ${raw}"
                    return 1
                }
            else
                # Manual: resolve the deepest existing ancestor, then append
                local dir basename rest
                dir="${raw}"
                rest=""
                while [[ -n "${dir}" && "${dir}" != "/" && ! -e "${dir}" ]]; do
                    basename="${dir##*/}"
                    dir="${dir%/*}"
                    rest="${basename}${rest:+/}${rest}"
                done
                [[ -z "${dir}" ]] && dir="/"
                local dir_abs
                dir_abs="$(realpath -- "${dir}" 2>/dev/null || printf '%s' "${dir}")"
                abs="${dir_abs}${rest:+/}${rest}"
            fi
        fi
        # Must be absolute
        if [[ "${abs:0:1}" != "/" ]]; then
            log_error "[Tmpdir] Resolved path is not absolute: ${abs} (from: ${raw})"
            return 1
        fi
        # Reject ambiguous ..
        if [[ "${abs}" == *"/../"* || "${abs}" == *"/.." ]]; then
            log_error "[Tmpdir] Resolved path still contains '..': ${abs}"
            return 1
        fi
        printf '%s' "${abs}"
    }

    # ── Location restriction checks ───────────────────────────────────────────
    _check_tmpdir_location() {
        local path="$1"
        local src="$2"

        if [[ -z "${path}" ]]; then
            log_error "[Tmpdir] Resolved tmpdir path is empty."
            return 1
        fi
        if [[ "${path}" == "/" ]]; then
            log_error "[Tmpdir] Refusing to use filesystem root as tmpdir: ${path}"
            return 1
        fi
        if [[ -L "${path}" ]]; then
            log_error "[Tmpdir] Refusing symlink as tmpdir base: ${path}"
            return 1
        fi
        local home_abs=""
        home_abs="$(realpath -- "${HOME:-/nonexistent}" 2>/dev/null || printf '%s' "${HOME:-}")"
        if [[ -n "${home_abs}" && "${path}" == "${home_abs}" ]]; then
            log_error "[Tmpdir] Refusing to use HOME as tmpdir: ${path}"
            return 1
        fi
        if [[ "${path}" == "${outdir_abs}" ]]; then
            log_error "[Tmpdir] Refusing to use OUTDIR itself as tmpdir: ${path}"
            return 1
        fi
        # Reject paths inside OUTDIR — unless this is the fallback tier
        if [[ "${src}" != "fallback" && "${src}" != "builtin-fallback" && ( "${path}" == "${outdir_abs}/"* || "${path}" == "${outdir_abs}" ) ]]; then
            log_error "[Tmpdir] Refusing temporary directory inside OUTDIR (source=${src}): ${path}"
            log_error "         Use --tmpdir with a path outside ${outdir_abs}."
            return 1
        fi
        # Even for fallback, only ${OUTDIR}/.tmp is allowed
        if [[ ( "${src}" == "fallback" || "${src}" == "builtin-fallback" ) && "${path}" != "${outdir_abs}/.tmp" ]]; then
            log_error "[Tmpdir] Internal: fallback path mismatch: expected ${outdir_abs}/.tmp, got ${path}"
            return 1
        fi
        # Repo root guard
        local repo_root=""
        repo_root="$(realpath -m -- "$(dirname "${BASH_SOURCE[0]}")" 2>/dev/null || true)"
        if [[ -n "${repo_root}" && "${path}" == "${repo_root}" ]]; then
            log_error "[Tmpdir] Refusing to use the repository root as tmpdir: ${path}"
            return 1
        fi
        return 0
    }

    # ── Tier: CLI ─────────────────────────────────────────────────────────────
    if [[ -n "${PIPELINE_TMPDIR_CLI}" ]]; then
        source="cli"
        candidate="$(_canonicalize_tmpdir_path "${PIPELINE_TMPDIR_CLI}")" || return 1
        _check_tmpdir_location "${candidate}" "${source}" || return 1
        PIPELINE_TMPDIR_SOURCE="${source}"
        PIPELINE_TMPDIR_BASE="${candidate}"
        PIPELINE_TMP_PARENT="${PIPELINE_TMPDIR_BASE}/metagenomics_pipeline"
        log_info "[Tmpdir] Source: cli | Base: ${PIPELINE_TMPDIR_BASE}"
        return 0
    fi

    # ── Tier: config ──────────────────────────────────────────────────────────
    if [[ -n "${CONFIG_TMPDIR:-}" ]]; then
        source="config"
        candidate="$(_canonicalize_tmpdir_path "${CONFIG_TMPDIR}")" || return 1
        _check_tmpdir_location "${candidate}" "${source}" || return 1
        PIPELINE_TMPDIR_SOURCE="${source}"
        PIPELINE_TMPDIR_BASE="${candidate}"
        PIPELINE_TMP_PARENT="${PIPELINE_TMPDIR_BASE}/metagenomics_pipeline"
        log_info "[Tmpdir] Source: config | Base: ${PIPELINE_TMPDIR_BASE}"
        return 0
    fi

    # ── Tier: environment ─────────────────────────────────────────────────────
    if [[ -n "${TMPDIR_ENV_ORIGINAL}" ]]; then
        source="environment"
        candidate="$(_canonicalize_tmpdir_path "${TMPDIR_ENV_ORIGINAL}")" || return 1
        _check_tmpdir_location "${candidate}" "${source}" || return 1
        PIPELINE_TMPDIR_SOURCE="${source}"
        PIPELINE_TMPDIR_BASE="${candidate}"
        PIPELINE_TMP_PARENT="${PIPELINE_TMPDIR_BASE}/metagenomics_pipeline"
        log_info "[Tmpdir] Source: environment | Base: ${PIPELINE_TMPDIR_BASE}"
        return 0
    fi

    # ── Tier: fallback ────────────────────────────────────────────────────────
    source="builtin-fallback"
    candidate="${outdir_abs}/.tmp"
    PIPELINE_TMPDIR_SOURCE="${source}"
    PIPELINE_TMPDIR_BASE="${candidate}"
    PIPELINE_TMP_PARENT="${PIPELINE_TMPDIR_BASE}/metagenomics_pipeline"
    log_info "[Tmpdir] Source: builtin-fallback | Base: ${PIPELINE_TMPDIR_BASE}"
    return 0
}

# validate_pipeline_tmpdir_base
#   Validates an existing base directory: must be a non-symlink, writable dir
#   whose canonical path matches what was resolved.
#   If the base does not yet exist, validates the nearest existing ancestor.
validate_pipeline_tmpdir_base() {
    local base="${PIPELINE_TMPDIR_BASE}"
    if [[ -z "${base}" ]]; then
        log_error "[Tmpdir] PIPELINE_TMPDIR_BASE is empty."
        return 1
    fi
    if [[ -e "${base}" ]]; then
        if [[ -L "${base}" ]]; then
            log_error "[Tmpdir] Base is a symlink — refusing: ${base}"
            return 1
        fi
        if [[ ! -d "${base}" ]]; then
            log_error "[Tmpdir] Base exists but is not a directory: ${base}"
            return 1
        fi
        if [[ ! -w "${base}" ]]; then
            log_error "[Tmpdir] Base directory is not writable: ${base}"
            return 1
        fi
        local real_base=""
        real_base="$(realpath -- "${base}" 2>/dev/null)" || {
            log_error "[Tmpdir] Cannot resolve canonical path for: ${base}"
            return 1
        }
        if [[ "${real_base}" != "${base}" ]]; then
            log_error "[Tmpdir] Base resolves to a different canonical path."
            log_error "         Expected: ${base}"
            log_error "         Resolved: ${real_base}"
            return 1
        fi
    else
        # Walk up to the nearest existing ancestor
        local ancestor="${base}"
        while [[ -n "${ancestor}" && "${ancestor}" != "/" && ! -e "${ancestor}" ]]; do
            ancestor="${ancestor%/*}"
        done
        [[ -z "${ancestor}" ]] && ancestor="/"
        if [[ -L "${ancestor}" ]]; then
            log_error "[Tmpdir] Nearest existing ancestor is a symlink: ${ancestor}"
            return 1
        fi
        if [[ ! -d "${ancestor}" ]]; then
            log_error "[Tmpdir] Nearest existing ancestor is not a directory: ${ancestor}"
            return 1
        fi
        if [[ ! -w "${ancestor}" ]]; then
            log_error "[Tmpdir] Nearest existing ancestor is not writable: ${ancestor}"
            return 1
        fi
    fi
    return 0
}

# ── Structured Disk Space Assessment ──────────────────────────────────────────

# find_existing_parent PATH
#   Finds the nearest existing ancestor directory for PATH.
#   If PATH exists and is a directory, returns PATH.
#   If PATH is a regular file, returns its dirname.
#   Walks up until an existing directory is found, defaulting to "/".
find_existing_parent() {
    local target="$1"
    [[ -z "${target}" ]] && target="/"
    local dir="${target}"
    if [[ -f "${dir}" ]]; then
        dir="${dir%/*}"
        [[ -z "${dir}" ]] && dir="/"
    fi
    while [[ -n "${dir}" && "${dir}" != "/" && ! -d "${dir}" ]]; do
        dir="${dir%/*}"
    done
    [[ -z "${dir}" ]] && dir="/"
    realpath -m -- "${dir}" 2>/dev/null || printf '%s' "${dir}"
}

# canonicalize_storage_path PATH
#   Resolves an absolute, canonical path for PATH without trailing slashes.
canonicalize_storage_path() {
    local raw="$1"
    [[ -z "${raw}" ]] && { printf '/'; return 0; }
    local abs=""
    if [[ -e "${raw}" ]]; then
        abs="$(realpath -- "${raw}" 2>/dev/null)" || abs="$(realpath -m -- "${raw}" 2>/dev/null)" || abs="${raw}"
    else
        abs="$(realpath -m -- "${raw}" 2>/dev/null)" || {
            local parent rest
            parent="$(find_existing_parent "${raw}")"
            rest="${raw#"${parent}"}"
            rest="${rest#/}"
            abs="${parent%/}/${rest}"
        }
    fi
    while [[ "${abs}" != "/" && "${abs}" == */ ]]; do
        abs="${abs%/}"
    done
    printf '%s' "${abs}"
}

# get_filesystem_device_id PATH
#   Queries the numeric device ID using stat -c '%d' on nearest existing ancestor.
get_filesystem_device_id() {
    local path="$1"
    local check_path
    check_path="$(find_existing_parent "${path}")"
    local dev_id
    dev_id="$(stat -c '%d' -- "${check_path}" 2>/dev/null || echo "")"
    if [[ -n "${dev_id}" && "${dev_id}" =~ ^[0-9]+$ ]]; then
        printf '%s' "${dev_id}"
    else
        printf 'unknown'
    fi
}

# get_filesystem_mount_point PATH
#   Queries the mount point using POSIX df -Pk on nearest existing ancestor.
get_filesystem_mount_point() {
    local path="$1"
    local check_path
    check_path="$(find_existing_parent "${path}")"
    local mount_pt
    mount_pt="$(LC_ALL=C df -Pk -- "${check_path}" 2>/dev/null | awk 'NR>1 { if (NF>=6) { print $6; exit } }')"
    if [[ -n "${mount_pt}" ]]; then
        printf '%s' "${mount_pt}"
    else
        printf 'unknown'
    fi
}

# get_filesystem_id PATH
#   Returns <device_id>|<mount_point> or unknown
get_filesystem_id() {
    local path="$1"
    local dev mnt
    dev="$(get_filesystem_device_id "${path}")"
    mnt="$(get_filesystem_mount_point "${path}")"
    if [[ "${dev}" == "unknown" && "${mnt}" == "unknown" ]]; then
        printf 'unknown'
    else
        printf '%s|%s' "${dev}" "${mnt}"
    fi
}

# compare_filesystem_identities FS_ID_1 FS_ID_2
#   Implements Section 9 logic to detect shared capacity between filesystems.
compare_filesystem_identities() {
    local fs1="$1" fs2="$2"
    if [[ "${fs1}" == "unknown" || "${fs2}" == "unknown" ]]; then
        printf 'unknown'
        return 0
    fi
    local dev1="${fs1%%|*}" mnt1="${fs1#*|}"
    local dev2="${fs2%%|*}" mnt2="${fs2#*|}"

    # 1. if device_id and mount_point match: shared=true
    if [[ "${dev1}" != "unknown" && "${dev2}" != "unknown" && "${dev1}" == "${dev2}" && \
          "${mnt1}" != "unknown" && "${mnt2}" != "unknown" && "${mnt1}" == "${mnt2}" ]]; then
        printf 'true'
        return 0
    fi

    # 2. if device_id missing, but mount_point matches: shared=true
    if [[ ( "${dev1}" == "unknown" || "${dev2}" == "unknown" ) && \
          "${mnt1}" != "unknown" && "${mnt2}" != "unknown" && "${mnt1}" == "${mnt2}" ]]; then
        printf 'true'
        return 0
    fi

    # 3. if device_id matches, but mount_point differs: shared=unknown
    if [[ "${dev1}" != "unknown" && "${dev2}" != "unknown" && "${dev1}" == "${dev2}" && \
          "${mnt1}" != "${mnt2}" ]]; then
        printf 'unknown'
        return 0
    fi

    # 4. if mount_point matches, but device_id differs: shared=unknown
    if [[ "${mnt1}" != "unknown" && "${mnt2}" != "unknown" && "${mnt1}" == "${mnt2}" && \
          "${dev1}" != "${dev2}" ]]; then
        printf 'unknown'
        return 0
    fi

    # 5. only declare false when consistent evidence of different filesystems
    if [[ "${dev1}" != "unknown" && "${dev2}" != "unknown" && "${dev1}" != "${dev2}" && \
          "${mnt1}" != "unknown" && "${mnt2}" != "unknown" && "${mnt1}" != "${mnt2}" ]]; then
        printf 'false'
        return 0
    fi

    # 6. on conflict / edge case: shared=unknown
    printf 'unknown'
}

# get_filesystem_capacity PATH
#   Queries capacity via LC_ALL=C df -Pk -- PATH.
#   Returns tab-separated: total_bytes used_bytes available_bytes mount_point
get_filesystem_capacity() {
    local path="$1"
    local check_path
    check_path="$(find_existing_parent "${path}")"
    local df_out
    df_out="$(LC_ALL=C df -Pk -- "${check_path}" 2>/dev/null | awk 'NR>1 { if (NF>=6 && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $4 ~ /^[0-9]+$/) { print $2, $3, $4, $6; exit } }')"
    if [[ -z "${df_out}" ]]; then
        printf 'NA\tNA\tNA\tunknown\n'
        return 0
    fi
    local tot_k used_k avail_k mnt
    tot_k="$(awk '{print $1}' <<< "${df_out}")"
    used_k="$(awk '{print $2}' <<< "${df_out}")"
    avail_k="$(awk '{print $3}' <<< "${df_out}")"
    mnt="$(awk '{print $4}' <<< "${df_out}")"

    local tot_bytes used_bytes avail_bytes
    tot_bytes="$(awk -v k="${tot_k}" 'BEGIN { printf "%.0f", k * 1024 }')"
    used_bytes="$(awk -v k="${used_k}" 'BEGIN { printf "%.0f", k * 1024 }')"
    avail_bytes="$(awk -v k="${avail_k}" 'BEGIN { printf "%.0f", k * 1024 }')"

    printf '%s\t%s\t%s\t%s\n' "${tot_bytes}" "${used_bytes}" "${avail_bytes}" "${mnt}"
}

# get_available_inodes PATH
#   Queries free inodes via LC_ALL=C df -Pi -- PATH.
#   Returns non-negative integer or NA.
get_available_inodes() {
    local path="$1"
    local check_path
    check_path="$(find_existing_parent "${path}")"
    local ifree
    ifree="$(LC_ALL=C df -Pi -- "${check_path}" 2>/dev/null | awk 'NR>1 { if (NF>=5) { print $4; exit } }')"
    if [[ -n "${ifree}" && "${ifree}" =~ ^[0-9]+$ ]]; then
        printf '%s' "${ifree}"
    else
        printf 'NA'
    fi
}

# sum_file_sizes FILE...
#   Sums file sizes in bytes.
sum_file_sizes() {
    local total=0 s f
    for f in "$@"; do
        if [[ -f "${f}" ]]; then
            s="$(stat -c '%s' -- "${f}" 2>/dev/null || echo 0)"
            if [[ "${s}" =~ ^[0-9]+$ ]]; then
                total=$(( total + s ))
            fi
        fi
    done
    printf '%s' "${total}"
}

# get_canonical_reads_bytes
#   Returns the total size in bytes of active reads from manifest or active arrays.
get_canonical_reads_bytes() {
    local manifest="${SAMPLE_MANIFEST_ACTIVE:-${FASTP_CLEAN_SAMPLE_MANIFEST:-${RAW_SAMPLE_MANIFEST}}}"
    if [[ -s "${manifest}" && -f "${manifest}" ]]; then
        local sum
        sum="$(awk -F'\t' 'NR>1 { if ($8 ~ /^[0-9]+$/) s += $8; if ($9 ~ /^[0-9]+$/) s += $9 } END { printf "%.0f", s }' "${manifest}" 2>/dev/null)"
        if [[ -n "${sum}" && "${sum}" =~ ^[0-9]+$ && "${sum}" -gt 0 ]]; then
            printf '%s' "${sum}"
            return 0
        fi
    fi
    local -a files=()
    if (( ${#ACTIVE_R1_FILES[@]} > 0 )); then
        files=("${ACTIVE_R1_FILES[@]}" "${ACTIVE_R2_FILES[@]}")
    elif (( ${#INPUT_R1_FILES[@]} > 0 )); then
        files=("${INPUT_R1_FILES[@]}" "${INPUT_R2_FILES[@]}")
    fi
    if (( ${#files[@]} > 0 )); then
        sum_file_sizes "${files[@]}"
        return 0
    fi
    printf '0'
}

# estimate_stage_disk_requirement STAGE_ID STORAGE_ROLE
#   Returns tab-separated:
#   estimated_required_bytes safety_factor estimate_confidence required_inodes blocking
estimate_stage_disk_requirement() {
    local stage="$1" role="$2"
    local reads_bytes
    reads_bytes="$(get_canonical_reads_bytes)"

    case "${stage}" in
        01_fastp)
            local factor="${FASTP_OUTPUT_FACTOR:-1.10}"
            local est
            est="$(awk -v b="${reads_bytes}" -v f="${factor}" 'BEGIN { val = b * f; ival = int(val); if (val > ival) ival++; printf "%.0f", ival }')"
            printf '%s\t%s\t%s\t%s\t%s\n' "${est}" "${factor}" "informational" "NA" "false"
            ;;
        02_megahit)
            local factor="${MEGAHIT_WORK_FACTOR:-2.50}"
            local est
            est="$(awk -v b="${reads_bytes}" -v f="${factor}" 'BEGIN { val = b * f; ival = int(val); if (val > ival) ival++; printf "%.0f", ival }')"
            printf '%s\t%s\t%s\t%s\t%s\n' "${est}" "${factor}" "informational" "NA" "false"
            ;;
        03_kraken2)
            local factor="${KRAKEN_OUTPUT_FACTOR:-1.00}"
            local est
            est="$(awk -v b="${reads_bytes}" -v f="${factor}" 'BEGIN { val = b * f; ival = int(val); if (val > ival) ival++; printf "%.0f", ival }')"
            printf '%s\t%s\t%s\t%s\t%s\n' "${est}" "${factor}" "informational" "NA" "false"
            ;;
        04_mapping)
            local factor="${MAPPING_OUTPUT_FACTOR:-1.50}"
            local est
            est="$(awk -v b="${reads_bytes}" -v f="${factor}" 'BEGIN { val = b * f; ival = int(val); if (val > ival) ival++; printf "%.0f", ival }')"
            printf '%s\t%s\t%s\t%s\t%s\n' "${est}" "${factor}" "informational" "NA" "false"
            ;;
        05a_vamb|05b_metabinner|05c_comebin)
            printf 'NA\tNA\tunknown\tNA\tfalse\n'
            ;;
        06_refinement)
            printf 'NA\tNA\tunknown\tNA\tfalse\n'
            ;;
        07_reassembly)
            if [[ "${role}" == "tmpdir" ]]; then
                local factor="${REASSEMBLY_CONCAT_SPACE_FACTOR:-1.10}"
                local est
                est="$(awk -v b="${reads_bytes}" -v f="${factor}" 'BEGIN { val = b * f; ival = int(val); if (val > ival) ival++; printf "%.0f", ival }')"
                printf '%s\t%s\t%s\t%s\t%s\n' "${est}" "${factor}" "hard-minimum" "${REQUIRED_FREE_INODES:-16}" "true"
            else
                printf 'NA\tNA\tunknown\tNA\tfalse\n'
            fi
            ;;
        08_checkm2|10_gtdbtk|11_coverm)
            printf 'NA\tNA\tunknown\tNA\tfalse\n'
            ;;
        pipeline)
            printf 'NA\tNA\tunknown\tNA\tfalse\n'
            ;;
        *)
            printf 'NA\tNA\tnot-applicable\tNA\tfalse\n'
            ;;
    esac
}

# classify_disk_requirement AVAIL_BYTES REQ_BYTES CONFIDENCE BLOCKING AVAIL_INODES REQ_INODES
#   Determines sufficient | warning | insufficient | unknown | not-applicable.
classify_disk_requirement() {
    local avail_bytes="$1" req_bytes="$2" confidence="$3" blocking="$4" avail_inodes="$5" req_inodes="$6"
    local headroom_factor="${DISK_WARNING_HEADROOM_FACTOR:-1.25}"

    if [[ "${confidence}" == "not-applicable" ]]; then
        printf 'not-applicable'
        return 0
    fi
    if [[ "${req_bytes}" == "NA" ]]; then
        printf 'unknown'
        return 0
    fi

    local st="sufficient"

    if [[ "${avail_bytes}" == "NA" ]]; then
        st="warning"
    else
        local warn_threshold
        warn_threshold="$(awk -v r="${req_bytes}" -v h="${headroom_factor}" 'BEGIN { printf "%.0f", r * h }')"

        if [[ "${blocking}" == "true" ]]; then
            if (( avail_bytes < req_bytes )); then
                st="insufficient"
            elif (( avail_bytes < warn_threshold )); then
                st="warning"
            else
                st="sufficient"
            fi
        else
            # Informational never produces insufficient
            if (( avail_bytes < warn_threshold )); then
                st="warning"
            else
                st="sufficient"
            fi
        fi
    fi

    # Inode checks
    if [[ "${st}" != "insufficient" && "${req_inodes}" != "NA" && "${req_inodes}" =~ ^[0-9]+$ && "${req_inodes}" -gt 0 ]]; then
        if [[ "${avail_inodes}" == "NA" ]]; then
            st="warning"
        elif [[ "${avail_inodes}" =~ ^[0-9]+$ ]]; then
            if (( avail_inodes < req_inodes )); then
                if [[ "${blocking}" == "true" ]]; then
                    st="insufficient"
                else
                    st="warning"
                fi
            fi
        fi
    fi

    printf '%s' "${st}"
}

# record_disk_measurement ARGS...
#   Appends a measurement to disk_space.current.tsv (and disk_space.tsv if published).
record_disk_measurement() {
    if [[ "${DRY_RUN}" == true ]]; then
        return 0
    fi
    PYTHONDONTWRITEBYTECODE=1 python3 -B "${WRITE_DISK_SPACE_REPORT}" record "$@" >/dev/null 2>&1
}

# publish_disk_space_report
#   Atomically publishes current.tsv to disk_space.tsv.
publish_disk_space_report() {
    if [[ "${DRY_RUN}" == true ]]; then
        return 0
    fi
    if [[ ! -s "${DISK_SPACE_CURRENT_TSV}" ]]; then
        return 0
    fi
    PYTHONDONTWRITEBYTECODE=1 python3 -B "${WRITE_DISK_SPACE_REPORT}" publish \
        --report-current "${DISK_SPACE_CURRENT_TSV}" \
        --publish-path "${DISK_SPACE_TSV}" \
        --run-id "${RUN_ID}" >/dev/null 2>&1
}

# get_latest_disk_status
#   Returns summary of disk checks.
get_latest_disk_status() {
    if [[ ! -s "${DISK_SPACE_CURRENT_TSV}" ]]; then
        printf 'OVERALL_STATUS=not-applicable\nWARNING_COUNT=0\n'
        return 0
    fi
    PYTHONDONTWRITEBYTECODE=1 python3 -B "${WRITE_DISK_SPACE_REPORT}" summary \
        --report-current "${DISK_SPACE_CURRENT_TSV}" \
        --run-id "${RUN_ID}" 2>/dev/null || printf 'OVERALL_STATUS=unknown\nWARNING_COUNT=0\n'
}

# check_disk_requirement STAGE_ID STORAGE_ROLE PURPOSE TARGET_PATH SHARED_GROUP MEASUREMENT_TYPE [OVERRIDE_REQ_BYTES] [OVERRIDE_IN_BYTES]
#   Executes full check: capacity inquiry, classification, logging, and recording.
check_disk_requirement() {
    local stage="$1" role="$2" purpose="$3" target_path="$4" group="$5" mtype="$6"
    local override_req="${7:-}" override_in="${8:-}"

    local check_id="${stage}.${role}.${purpose}"
    local existing_parent
    existing_parent="$(find_existing_parent "${target_path}")"
    local fs_id
    fs_id="$(get_filesystem_id "${existing_parent}")"

    local cap_info tot_bytes used_bytes avail_bytes
    cap_info="$(get_filesystem_capacity "${existing_parent}")"
    tot_bytes="$(awk '{print $1}' <<< "${cap_info}")"
    used_bytes="$(awk '{print $2}' <<< "${cap_info}")"
    avail_bytes="$(awk '{print $3}' <<< "${cap_info}")"

    local avail_inodes
    avail_inodes="$(get_available_inodes "${existing_parent}")"

    # Estimation
    local req_bytes safety_factor confidence req_inodes blocking
    if [[ -n "${override_req}" ]]; then
        req_bytes="${override_req}"
        safety_factor="${REASSEMBLY_CONCAT_SPACE_FACTOR:-1.10}"
        confidence="hard-minimum"
        req_inodes="${REQUIRED_FREE_INODES:-16}"
        blocking="true"
    else
        local est_line
        est_line="$(estimate_stage_disk_requirement "${stage}" "${role}")"
        req_bytes="$(awk '{print $1}' <<< "${est_line}")"
        safety_factor="$(awk '{print $2}' <<< "${est_line}")"
        confidence="$(awk '{print $3}' <<< "${est_line}")"
        req_inodes="$(awk '{print $4}' <<< "${est_line}")"
        blocking="$(awk '{print $5}' <<< "${est_line}")"
    fi

    local in_bytes="NA"
    if [[ -n "${override_in}" ]]; then
        in_bytes="${override_in}"
    elif [[ "${stage}" != "pipeline" && "${confidence}" != "not-applicable" ]]; then
        in_bytes="$(get_canonical_reads_bytes)"
    fi

    # Classify
    local status
    status="$(classify_disk_requirement "${avail_bytes}" "${req_bytes}" "${confidence}" "${blocking}" "${avail_inodes}" "${req_inodes}")"

    CURRENT_STAGE_DISK_STATUS="${status}"
    CURRENT_STAGE_DISK_REQ="${req_bytes}"
    CURRENT_STAGE_DISK_AVAIL="${avail_bytes}"

    # Build message
    local msg=""
    if [[ "${existing_parent}" != "${target_path}" ]]; then
        msg="filesystem_source=existing-parent;target_path=${target_path}"
    else
        msg="filesystem_source=real"
    fi
    if [[ "${confidence}" == "informational" && "${status}" == "warning" ]]; then
        msg="${msg};headroom_warning=available_below_headroom"
    fi

    local ts_utc
    ts_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || echo "1970-01-01T00:00:00Z")"

    # Record measurement
    if [[ "${DRY_RUN}" != true ]]; then
        record_disk_measurement \
            --report-current "${DISK_SPACE_CURRENT_TSV}" \
            --publish-path "${DISK_SPACE_TSV}" \
            --run-id "${RUN_ID}" \
            --measurement-sequence "auto" \
            --check-id "${check_id}" \
            --timestamp-utc "${ts_utc}" \
            --stage-id "${stage}" \
            --storage-role "${role}" \
            --purpose "${purpose}" \
            --path "${target_path}" \
            --filesystem-id "${fs_id}" \
            --measurement-type "${mtype}" \
            --estimate-confidence "${confidence}" \
            --input-bytes-read "${in_bytes}" \
            --estimated-required-bytes "${req_bytes}" \
            --filesystem-available-bytes "${avail_bytes}" \
            --filesystem-used-bytes "${used_bytes}" \
            --filesystem-total-bytes "${tot_bytes}" \
            --required-free-inodes "${req_inodes}" \
            --available-free-inodes "${avail_inodes}" \
            --safety-factor "${safety_factor}" \
            --shared-capacity-group "${group}" \
            --status "${status}" \
            --message "${msg}"
    fi

    if [[ "${status}" == "insufficient" && "${blocking}" == "true" ]]; then
        log_error "Insufficient disk space for ${check_id}. Stage: ${stage}; filesystem: ${fs_id}; required: ${req_bytes} bytes; available: ${avail_bytes} bytes; path: ${target_path}; confidence: ${confidence}."
        return 1
    elif [[ "${status}" == "warning" ]]; then
        log_warn "Disk space warning for ${check_id}: available (${avail_bytes} B) is near or below estimated requirement (${req_bytes} B) on ${fs_id}."
    fi

    return 0
}

# check_tmpdir_space SOURCE_R1_ARRAY_NAME SOURCE_R2_ARRAY_NAME
#   Canonical implementation of reassembly temporary workspace disk check.
check_tmpdir_space() {
    local -n _r1_arr="$1"
    local -n _r2_arr="$2"
    local total_bytes
    total_bytes="$(sum_file_sizes "${_r1_arr[@]}" "${_r2_arr[@]}")"
    local factor="${REASSEMBLY_CONCAT_SPACE_FACTOR:-1.10}"
    local required_bytes
    required_bytes="$(awk -v b="${total_bytes}" -v f="${factor}" 'BEGIN { val = b * f; ival = int(val); if (val > ival) ival++; printf "%.0f", ival }')"

    local check_path="${PIPELINE_TMPDIR_BASE}"
    if ! check_disk_requirement "07_reassembly" "tmpdir" "read-concatenation" "${check_path}" "07_reassembly" "stage-precheck" "${required_bytes}" "${total_bytes}"; then
        return 1
    fi
    log_info "[Tmpdir] Space check for reassembly temporary concatenation passed (required: ${required_bytes} bytes, factor: ${factor}x)."
    return 0
}

# run_stage_precheck STAGE_ID
#   Remeasures filesystem capacity and executes precheck immediately before a stage.
run_stage_precheck() {
    local stage="$1"
    local r_group="none"
    [[ "${SHARED_CAPACITY_FS}" == "true" ]] && r_group="${stage}"

    case "${stage}" in
        01_fastp)
            check_disk_requirement "01_fastp" "outdir" "cleaned-reads" "${QC_DIR}" "none" "stage-precheck" || return 1
            ;;
        02_megahit)
            check_disk_requirement "02_megahit" "outdir" "assembly" "${ASSEMBLY_DIR}" "none" "stage-precheck" || return 1
            ;;
        03_kraken2)
            check_disk_requirement "03_kraken2" "outdir" "taxonomy-output" "${KRAKEN2_DIR}" "none" "stage-precheck" || return 1
            ;;
        04_mapping)
            check_disk_requirement "04_mapping" "outdir" "mapping-bam" "${MAPPING_DIR}" "none" "stage-precheck" || return 1
            ;;
        05a_vamb)
            check_disk_requirement "05a_vamb" "outdir" "binning" "${VAMB_DIR}" "none" "stage-precheck" || return 1
            ;;
        05b_metabinner)
            check_disk_requirement "05b_metabinner" "outdir" "binning" "${METABINNER_DIR}" "none" "stage-precheck" || return 1
            ;;
        05c_comebin)
            check_disk_requirement "05c_comebin" "outdir" "binning" "${COMEBIN_DIR}" "none" "stage-precheck" || return 1
            ;;
        06_refinement)
            check_disk_requirement "06_refinement" "outdir" "refinement" "${REFINEMENT_DIR}" "none" "stage-precheck" || return 1
            ;;
        07_reassembly)
            check_disk_requirement "07_reassembly" "tmpdir" "read-concatenation" "${PIPELINE_TMPDIR_BASE}" "${r_group}" "stage-precheck" || return 1
            check_disk_requirement "07_reassembly" "outdir" "reassembly-output" "${REASSEMBLY_DIR}" "${r_group}" "stage-precheck" || return 1
            if [[ "${SHARED_CAPACITY_FS}" == "true" ]]; then
                local req_concat
                req_concat="$(estimate_stage_disk_requirement 07_reassembly tmpdir | awk '{print $1}')"
                check_disk_requirement "07_reassembly" "other" "shared-capacity" "${OUTDIR}" "${r_group}" "stage-precheck" "${req_concat}" || return 1
            fi
            ;;
        08_checkm2)
            check_disk_requirement "08_checkm2" "outdir" "quality-assessment" "${CHECKM2_DIR}" "none" "stage-precheck" || return 1
            ;;
        10_gtdbtk)
            check_disk_requirement "10_gtdbtk" "outdir" "classification-output" "${GTDBTK_DIR}" "none" "stage-precheck" || return 1
            ;;
        11_coverm)
            check_disk_requirement "11_coverm" "outdir" "coverage-output" "${ABUNDANCE_DIR}" "none" "stage-precheck" || return 1
            ;;
        *)
            return 0
            ;;
    esac
    return 0
}

# record_post_stage_observation STAGE_ID
#   Records filesystem capacity observation following successful stage completion.
record_post_stage_observation() {
    local stage="$1"
    if [[ "${DRY_RUN}" == true ]]; then return 0; fi

    local check_path="${OUTDIR}"
    local existing_parent
    existing_parent="$(find_existing_parent "${check_path}")"
    local fs_id
    fs_id="$(get_filesystem_id "${existing_parent}")"

    local cap_info tot_bytes used_bytes avail_bytes
    cap_info="$(get_filesystem_capacity "${existing_parent}")"
    tot_bytes="$(awk '{print $1}' <<< "${cap_info}")"
    used_bytes="$(awk '{print $2}' <<< "${cap_info}")"
    avail_bytes="$(awk '{print $3}' <<< "${cap_info}")"

    local avail_inodes
    avail_inodes="$(get_available_inodes "${existing_parent}")"

    local ts_utc
    ts_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || echo "1970-01-01T00:00:00Z")"

    record_disk_measurement \
        --report-current "${DISK_SPACE_CURRENT_TSV}" \
        --publish-path "${DISK_SPACE_TSV}" \
        --run-id "${RUN_ID}" \
        --measurement-sequence "auto" \
        --check-id "${stage}.outdir.observation" \
        --timestamp-utc "${ts_utc}" \
        --stage-id "${stage}" \
        --storage-role "outdir" \
        --purpose "filesystem-observation" \
        --path "${check_path}" \
        --filesystem-id "${fs_id}" \
        --measurement-type "post-stage-observation" \
        --estimate-confidence "not-applicable" \
        --input-bytes-read "NA" \
        --estimated-required-bytes "NA" \
        --filesystem-available-bytes "${avail_bytes}" \
        --filesystem-used-bytes "${used_bytes}" \
        --filesystem-total-bytes "${tot_bytes}" \
        --required-free-inodes "NA" \
        --available-free-inodes "${avail_inodes}" \
        --safety-factor "NA" \
        --shared-capacity-group "none" \
        --status "sufficient" \
        --message "post_stage_observation=stage_finished;stage_id=${stage}"

    if [[ "${stage}" == "07_reassembly" && -n "${PIPELINE_TMPDIR_BASE}" ]]; then
        local tmp_parent tmp_fs_id tmp_cap_info t_tot t_used t_avail t_inodes
        tmp_parent="$(find_existing_parent "${PIPELINE_TMPDIR_BASE}")"
        tmp_fs_id="$(get_filesystem_id "${tmp_parent}")"
        tmp_cap_info="$(get_filesystem_capacity "${tmp_parent}")"
        t_tot="$(awk '{print $1}' <<< "${tmp_cap_info}")"
        t_used="$(awk '{print $2}' <<< "${tmp_cap_info}")"
        t_avail="$(awk '{print $3}' <<< "${tmp_cap_info}")"
        t_inodes="$(get_available_inodes "${tmp_parent}")"

        record_disk_measurement \
            --report-current "${DISK_SPACE_CURRENT_TSV}" \
            --publish-path "${DISK_SPACE_TSV}" \
            --run-id "${RUN_ID}" \
            --measurement-sequence "auto" \
            --check-id "${stage}.tmpdir.observation" \
            --timestamp-utc "${ts_utc}" \
            --stage-id "${stage}" \
            --storage-role "tmpdir" \
            --purpose "filesystem-observation" \
            --path "${PIPELINE_TMPDIR_BASE}" \
            --filesystem-id "${tmp_fs_id}" \
            --measurement-type "post-stage-observation" \
            --estimate-confidence "not-applicable" \
            --input-bytes-read "NA" \
            --estimated-required-bytes "NA" \
            --filesystem-available-bytes "${t_avail}" \
            --filesystem-used-bytes "${t_used}" \
            --filesystem-total-bytes "${t_tot}" \
            --required-free-inodes "NA" \
            --available-free-inodes "${t_inodes}" \
            --safety-factor "NA" \
            --shared-capacity-group "none" \
            --status "sufficient" \
            --message "post_stage_observation=tmpdir_observation;stage_id=${stage}"
    fi
}

# record_final_disk_observations
#   Records final filesystem observation for OUTDIR and TMPDIR at pipeline completion.
record_final_disk_observations() {
    if [[ "${DRY_RUN}" == true ]]; then return 0; fi

    local check_path="${OUTDIR}"
    local existing_parent
    existing_parent="$(find_existing_parent "${check_path}")"
    local fs_id
    fs_id="$(get_filesystem_id "${existing_parent}")"

    local cap_info tot_bytes used_bytes avail_bytes
    cap_info="$(get_filesystem_capacity "${existing_parent}")"
    tot_bytes="$(awk '{print $1}' <<< "${cap_info}")"
    used_bytes="$(awk '{print $2}' <<< "${cap_info}")"
    avail_bytes="$(awk '{print $3}' <<< "${cap_info}")"

    local avail_inodes
    avail_inodes="$(get_available_inodes "${existing_parent}")"

    local ts_utc
    ts_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || echo "1970-01-01T00:00:00Z")"

    record_disk_measurement \
        --report-current "${DISK_SPACE_CURRENT_TSV}" \
        --publish-path "${DISK_SPACE_TSV}" \
        --run-id "${RUN_ID}" \
        --measurement-sequence "auto" \
        --check-id "pipeline.outdir.final" \
        --timestamp-utc "${ts_utc}" \
        --stage-id "pipeline" \
        --storage-role "outdir" \
        --purpose "filesystem-observation" \
        --path "${check_path}" \
        --filesystem-id "${fs_id}" \
        --measurement-type "final-observation" \
        --estimate-confidence "not-applicable" \
        --input-bytes-read "NA" \
        --estimated-required-bytes "NA" \
        --filesystem-available-bytes "${avail_bytes}" \
        --filesystem-used-bytes "${used_bytes}" \
        --filesystem-total-bytes "${tot_bytes}" \
        --required-free-inodes "NA" \
        --available-free-inodes "${avail_inodes}" \
        --safety-factor "NA" \
        --shared-capacity-group "none" \
        --status "sufficient" \
        --message "final_observation=pipeline_completed"

    if [[ -n "${PIPELINE_TMPDIR_BASE}" ]]; then
        local tmp_parent tmp_fs_id tmp_cap_info t_tot t_used t_avail t_inodes
        tmp_parent="$(find_existing_parent "${PIPELINE_TMPDIR_BASE}")"
        tmp_fs_id="$(get_filesystem_id "${tmp_parent}")"
        tmp_cap_info="$(get_filesystem_capacity "${tmp_parent}")"
        t_tot="$(awk '{print $1}' <<< "${tmp_cap_info}")"
        t_used="$(awk '{print $2}' <<< "${tmp_cap_info}")"
        t_avail="$(awk '{print $3}' <<< "${tmp_cap_info}")"
        t_inodes="$(get_available_inodes "${tmp_parent}")"

        record_disk_measurement \
            --report-current "${DISK_SPACE_CURRENT_TSV}" \
            --publish-path "${DISK_SPACE_TSV}" \
            --run-id "${RUN_ID}" \
            --measurement-sequence "auto" \
            --check-id "pipeline.tmpdir.final" \
            --timestamp-utc "${ts_utc}" \
            --stage-id "pipeline" \
            --storage-role "tmpdir" \
            --purpose "filesystem-observation" \
            --path "${PIPELINE_TMPDIR_BASE}" \
            --filesystem-id "${tmp_fs_id}" \
            --measurement-type "final-observation" \
            --estimate-confidence "not-applicable" \
            --input-bytes-read "NA" \
            --estimated-required-bytes "NA" \
            --filesystem-available-bytes "${t_avail}" \
            --filesystem-used-bytes "${t_used}" \
            --filesystem-total-bytes "${t_tot}" \
            --required-free-inodes "NA" \
            --available-free-inodes "${t_inodes}" \
            --safety-factor "NA" \
            --shared-capacity-group "none" \
            --status "sufficient" \
            --message "final_observation=tmpdir_status"
    fi

    publish_disk_space_report
}

# run_disk_preflight
#   Constructs complete preflight assessment for OUTDIR, TMPDIR, and applicable stages.
run_disk_preflight() {
    local preflight_errors=0

    # 1. OUTDIR resolution & initial measurement
    OUTDIR="$(canonicalize_storage_path "${OUTDIR}")"
    local outdir_parent
    outdir_parent="$(find_existing_parent "${OUTDIR}")"
    local parent_fs_id
    parent_fs_id="$(get_filesystem_id "${outdir_parent}")"

    local parent_cap p_avail
    parent_cap="$(get_filesystem_capacity "${outdir_parent}")"
    p_avail="$(awk '{print $3}' <<< "${parent_cap}")"

    # Step 3: verify basic minimum space exists to create basic structure
    if [[ "${p_avail}" != "NA" && "${p_avail}" -le 0 ]]; then
        log_error "No disk space available in ${outdir_parent} (${p_avail} bytes) to create OUTDIR structure."
        preflight_errors=$(( preflight_errors + 1 ))
    fi

    # Step 4 & 5: If normal execution, create OUTDIR and measure real filesystem
    if [[ "${DRY_RUN}" != true ]]; then
        mkdir -p "${OUTDIR}" "${LOGS_DIR}" || {
            log_error "Cannot create OUTDIR or LOGS_DIR: ${OUTDIR}"
            return 1
        }
        OUTDIR_FS_ID="$(get_filesystem_id "${OUTDIR}")"
        if [[ "${OUTDIR_FS_ID}" != "${parent_fs_id}" ]]; then
            log_info "[Disk] OUTDIR filesystem resolved to ${OUTDIR_FS_ID} (inferred from parent was ${parent_fs_id})."
        fi
    else
        OUTDIR_FS_ID="${parent_fs_id}"
    fi

    # TMPDIR resolution
    local tmpdir_target="${PIPELINE_TMPDIR_BASE:-${OUTDIR}/.tmp}"
    local tmpdir_parent
    tmpdir_parent="$(find_existing_parent "${tmpdir_target}")"
    TMPDIR_FS_ID="$(get_filesystem_id "${tmpdir_parent}")"

    # Detect shared capacity
    SHARED_CAPACITY_FS="$(compare_filesystem_identities "${OUTDIR_FS_ID}" "${TMPDIR_FS_ID}")"

    # Pipeline general checks
    check_disk_requirement "pipeline" "outdir" "pipeline-outputs" "${OUTDIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
    check_disk_requirement "pipeline" "tmpdir" "workspace" "${tmpdir_target}" "none" "preflight-estimate" || (( preflight_errors += 1 ))

    local largest_blocking_bytes=0 largest_blocking_stg="none"
    local largest_info_bytes=0 largest_info_stg="none"

    # Stage prechecks
    local stg action
    for stg in "${DISK_PRECHECK_STAGES[@]}"; do
        action="${STAGE_ACTION[$stg]:-disabled}"
        if [[ "${action}" == "reuse" ]]; then
            if [[ "${DRY_RUN}" != true ]]; then
                record_disk_measurement \
                    --report-current "${DISK_SPACE_CURRENT_TSV}" \
                    --publish-path "${DISK_SPACE_TSV}" \
                    --run-id "${RUN_ID}" \
                    --measurement-sequence "auto" \
                    --check-id "${stg}.outdir.execution" \
                    --timestamp-utc "$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || echo "1970-01-01T00:00:00Z")" \
                    --stage-id "${stg}" \
                    --storage-role "outdir" \
                    --purpose "reused-checkpoint" \
                    --path "${OUTDIR}" \
                    --filesystem-id "${OUTDIR_FS_ID}" \
                    --measurement-type "preflight-estimate" \
                    --estimate-confidence "not-applicable" \
                    --input-bytes-read "NA" \
                    --estimated-required-bytes "NA" \
                    --filesystem-available-bytes "NA" \
                    --filesystem-used-bytes "NA" \
                    --filesystem-total-bytes "NA" \
                    --required-free-inodes "NA" \
                    --available-free-inodes "NA" \
                    --safety-factor "NA" \
                    --shared-capacity-group "none" \
                    --status "not-applicable" \
                    --message "action=reuse;no_new_space_required"
            fi
            continue
        fi

        if ! stage_action_requires_execution "${stg}"; then
            continue
        fi

        # Track largest requirements
        local est_line est_req est_block
        est_line="$(estimate_stage_disk_requirement "${stg}" "outdir")"
        est_req="$(awk '{print $1}' <<< "${est_line}")"
        est_block="$(awk '{print $5}' <<< "${est_line}")"

        if [[ "${est_req}" != "NA" && "${est_req}" =~ ^[0-9]+$ ]]; then
            if [[ "${est_block}" == "true" ]]; then
                if (( est_req > largest_blocking_bytes )); then
                    largest_blocking_bytes="${est_req}"
                    largest_blocking_stg="${stg}"
                fi
            else
                if (( est_req > largest_info_bytes )); then
                    largest_info_bytes="${est_req}"
                    largest_info_stg="${stg}"
                fi
            fi
        fi

        local r_group="none"
        [[ "${SHARED_CAPACITY_FS}" == "true" ]] && r_group="${stg}"

        case "${stg}" in
            01_fastp)
                check_disk_requirement "01_fastp" "outdir" "cleaned-reads" "${QC_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
            02_megahit)
                check_disk_requirement "02_megahit" "outdir" "assembly" "${ASSEMBLY_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
            03_kraken2)
                check_disk_requirement "03_kraken2" "outdir" "taxonomy-output" "${KRAKEN2_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
            04_mapping)
                check_disk_requirement "04_mapping" "outdir" "mapping-bam" "${MAPPING_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
            05a_vamb)
                check_disk_requirement "05a_vamb" "outdir" "binning" "${VAMB_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
            05b_metabinner)
                check_disk_requirement "05b_metabinner" "outdir" "binning" "${METABINNER_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
            05c_comebin)
                check_disk_requirement "05c_comebin" "outdir" "binning" "${COMEBIN_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
            06_refinement)
                check_disk_requirement "06_refinement" "outdir" "refinement" "${REFINEMENT_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
            07_reassembly)
                local est_tmp_line est_tmp_req est_tmp_block
                est_tmp_line="$(estimate_stage_disk_requirement "07_reassembly" "tmpdir")"
                est_tmp_req="$(awk '{print $1}' <<< "${est_tmp_line}")"
                est_tmp_block="$(awk '{print $5}' <<< "${est_tmp_line}")"
                if [[ "${est_tmp_req}" != "NA" && "${est_tmp_req}" =~ ^[0-9]+$ && "${est_tmp_block}" == "true" ]]; then
                    if (( est_tmp_req > largest_blocking_bytes )); then
                        largest_blocking_bytes="${est_tmp_req}"
                        largest_blocking_stg="07_reassembly"
                    fi
                fi
                check_disk_requirement "07_reassembly" "tmpdir" "read-concatenation" "${PIPELINE_TMPDIR_BASE}" "${r_group}" "preflight-estimate" || (( preflight_errors += 1 ))
                check_disk_requirement "07_reassembly" "outdir" "reassembly-output" "${REASSEMBLY_DIR}" "${r_group}" "preflight-estimate" || (( preflight_errors += 1 ))
                if [[ "${SHARED_CAPACITY_FS}" == "true" ]]; then
                    local req_concat
                    req_concat="$(estimate_stage_disk_requirement 07_reassembly tmpdir | awk '{print $1}')"
                    check_disk_requirement "07_reassembly" "other" "shared-capacity" "${OUTDIR}" "${r_group}" "preflight-estimate" "${req_concat}" || (( preflight_errors += 1 ))
                fi
                ;;
            08_checkm2)
                check_disk_requirement "08_checkm2" "outdir" "quality-assessment" "${CHECKM2_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
            10_gtdbtk)
                check_disk_requirement "10_gtdbtk" "outdir" "classification-output" "${GTDBTK_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
            11_coverm)
                check_disk_requirement "11_coverm" "outdir" "coverage-output" "${ABUNDANCE_DIR}" "none" "preflight-estimate" || (( preflight_errors += 1 ))
                ;;
        esac
    done

    # Publish report if normal execution
    if [[ "${DRY_RUN}" != true ]]; then
        publish_disk_space_report
    fi

    # Determine summary status
    local sum_out
    sum_out="$(get_latest_disk_status)"
    local overall_st warn_cnt
    overall_st="$(grep -E '^OVERALL_STATUS=' <<< "${sum_out}" | cut -d'=' -f2)"
    warn_cnt="$(grep -E '^WARNING_COUNT=' <<< "${sum_out}" | cut -d'=' -f2)"
    DISK_PREFLIGHT_STATUS="${overall_st:-unknown}"
    DISK_WARNING_COUNT="${warn_cnt:-0}"

    local outdir_avail tmpdir_avail
    outdir_avail="$(get_filesystem_capacity "${OUTDIR}" | awk '{print $3}')"
    tmpdir_avail="$(get_filesystem_capacity "${tmpdir_target}" | awk '{print $3}')"

    local largest_block_disp="none:NA"
    if (( largest_blocking_bytes > 0 )); then
        largest_block_disp="${largest_blocking_stg}:${largest_blocking_bytes}"
    fi
    local largest_info_disp="none:NA"
    if (( largest_info_bytes > 0 )); then
        largest_info_disp="${largest_info_stg}:${largest_info_bytes}"
    fi

    # Print visible block
    if [[ "${DRY_RUN}" == true ]]; then
        local in_bytes
        in_bytes="$(get_canonical_reads_bytes)"
        echo "Disk report                    : would write"
        echo "OUTDIR filesystem              : ${OUTDIR_FS_ID}"
        echo "OUTDIR available bytes         : ${outdir_avail}"
        echo "TMPDIR filesystem              : ${TMPDIR_FS_ID}"
        echo "TMPDIR available bytes         : ${tmpdir_avail}"
        echo "Shared filesystem              : ${SHARED_CAPACITY_FS}"
        echo "Estimated input bytes          : ${in_bytes}"
        echo "Largest blocking requirement   : ${largest_block_disp}"
        echo "Largest informational estimate : ${largest_info_disp}"
        echo "Disk status                    : ${DISK_PREFLIGHT_STATUS}"
    else
        echo "Disk report                    : ${DISK_SPACE_TSV}"
        echo "OUTDIR filesystem              : ${OUTDIR_FS_ID}"
        echo "OUTDIR available bytes         : ${outdir_avail}"
        echo "TMPDIR filesystem              : ${TMPDIR_FS_ID}"
        echo "TMPDIR available bytes         : ${tmpdir_avail}"
        echo "Shared filesystem              : ${SHARED_CAPACITY_FS}"
        echo "Largest blocking requirement   : ${largest_block_disp}"
        echo "Largest informational estimate : ${largest_info_disp}"
        echo "Disk preflight status          : ${DISK_PREFLIGHT_STATUS}"
    fi

    if (( preflight_errors > 0 )); then
        return 1
    fi
    return 0
}

# create_pipeline_run_tmpdir
#   Creates PIPELINE_RUN_TMPDIR and REASSEMBLY_TMPDIR exclusively (no -p).
#   Writes the ownership marker.
create_pipeline_run_tmpdir() {
    local parent="${PIPELINE_TMP_PARENT}"
    local run_dir="${PIPELINE_RUN_TMPDIR}"
    local reassembly_dir="${REASSEMBLY_TMPDIR}"
    local marker="${PIPELINE_TMP_MARKER}"

    if [[ -z "${run_dir}" || -z "${reassembly_dir}" || -z "${marker}" ]]; then
        log_error "[Tmpdir] PIPELINE_RUN_TMPDIR / REASSEMBLY_TMPDIR / PIPELINE_TMP_MARKER not set."
        return 1
    fi

    # Create the shared parent (idempotent)
    mkdir -p -- "${parent}" || {
        log_error "[Tmpdir] Cannot create parent directory: ${parent}"
        return 1
    }

    # Create the per-run directory exclusively (fail if it exists)
    local old_umask
    old_umask="$(umask)"
    umask 077
    if ! mkdir --mode=700 -- "${run_dir}" 2>/dev/null; then
        umask "${old_umask}"
        log_error "[Tmpdir] Per-run workspace already exists — refusing to reuse."
        log_error "         Path: ${run_dir}"
        log_error "         Inspect it manually. If it is orphaned, remove it and retry."
        return 1
    fi
    mkdir --mode=700 -- "${reassembly_dir}" || {
        umask "${old_umask}"
        log_error "[Tmpdir] Cannot create reassembly subdirectory: ${reassembly_dir}"
        return 1
    }
    umask "${old_umask}"

    # Write ownership marker (atomic via temporary file)
    local ts_utc
    ts_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || echo "1970-01-01T00:00:00Z")"
    local marker_tmp="${marker}.tmp.$$"
    {
        printf 'schema_version=1\n'
        printf 'run_id=%s\n'          "${RUN_ID}"
        printf 'pipeline_pid=%s\n'    "$$"
        printf 'created_at=%s\n'      "${ts_utc}"
        printf 'tmpdir_source=%s\n'   "${PIPELINE_TMPDIR_SOURCE}"
        printf 'tmpdir_base=%s\n'     "${PIPELINE_TMPDIR_BASE}"
        printf 'run_tmpdir=%s\n'      "${run_dir}"
    } > "${marker_tmp}" || {
        rm -f -- "${marker_tmp}" 2>/dev/null || true
        log_error "[Tmpdir] Cannot write ownership marker (tmp): ${marker_tmp}"
        return 1
    }
    chmod 600 -- "${marker_tmp}" || true
    mv -- "${marker_tmp}" "${marker}" || {
        rm -f -- "${marker_tmp}" 2>/dev/null || true
        log_error "[Tmpdir] Cannot install ownership marker: ${marker}"
        return 1
    }

    log_info "[Tmpdir] Workspace created: ${run_dir}"
    log_info "[Tmpdir] Reassembly tmpdir : ${reassembly_dir}"
    log_info "[Tmpdir] Marker            : ${marker}"
    return 0
}

# validate_run_tmpdir_for_cleanup
#   Returns 0 iff PIPELINE_RUN_TMPDIR is safe to remove:
#   - non-empty, non-symlink directory
#   - absolute path, not /, not HOME, not OUTDIR, not base, not parent
#   - exact match: ${PIPELINE_TMPDIR_BASE}/metagenomics_pipeline/${RUN_ID}
#   - reassembly subdir is not a symlink
#   - ownership marker exists, is regular file, not symlink
#   - ownership marker fields match RUN_ID, PID, base, and run_tmpdir
#   - canonical path matches
#   - concatenated reads/parts are not symlinks
validate_run_tmpdir_for_cleanup() {
    local run_dir="${PIPELINE_RUN_TMPDIR:-}"
    local marker="${PIPELINE_TMP_MARKER:-}"
    local parent="${PIPELINE_TMP_PARENT:-}"
    local base="${PIPELINE_TMPDIR_BASE:-}"
    local reassembly_dir="${REASSEMBLY_TMPDIR:-}"

    [[ -z "${run_dir}" ]] && return 1
    [[ -z "${marker}" ]]  && return 1
    [[ -z "${parent}" ]]  && return 1
    [[ -z "${base}" ]]    && return 1

    # Absolute path check
    [[ "${run_dir:0:1}" == "/" ]] || return 1
    # Forbidden roots
    [[ "${run_dir}" == "/" ]] && return 1
    [[ -n "${HOME:-}" && "${run_dir}" == "${HOME}" ]] && return 1

    local outdir_abs=""
    outdir_abs="$(realpath -m -- "${OUTDIR}" 2>/dev/null || printf '%s' "${OUTDIR}")"
    [[ -n "${outdir_abs}" && "${run_dir}" == "${outdir_abs}" ]] && return 1
    [[ "${run_dir}" == "${base}" ]] && return 1
    [[ "${run_dir}" == "${parent}" ]] && return 1

    # Exact pattern match
    local expected_run_dir="${base}/metagenomics_pipeline/${RUN_ID}"
    if [[ "${run_dir}" != "${expected_run_dir}" ]]; then
        log_warn "[Tmpdir] Workspace path does not match expected pattern — skipping cleanup."
        log_warn "         Expected: ${expected_run_dir}"
        log_warn "         Actual  : ${run_dir}"
        return 1
    fi

    # Symlink checks on directories
    [[ -L "${run_dir}" ]] && { log_warn "[Tmpdir] Workspace is a symlink — skipping cleanup."; return 1; }
    [[ -d "${run_dir}" ]] || return 1
    if [[ -n "${reassembly_dir}" && -e "${reassembly_dir}" ]]; then
        [[ -L "${reassembly_dir}" ]] && { log_warn "[Tmpdir] Reassembly subdir is a symlink — skipping cleanup."; return 1; }
    fi

    # Canonical path equality
    local canon_run=""
    canon_run="$(realpath -- "${run_dir}" 2>/dev/null || printf '%s' "${run_dir}")"
    if [[ "${canon_run}" != "${run_dir}" ]]; then
        log_warn "[Tmpdir] Workspace resolves to a different canonical path — skipping cleanup."
        return 1
    fi

    # Verify parent is direct child
    local actual_parent="${run_dir%/*}"
    local canon_parent=""
    canon_parent="$(realpath -- "${parent}" 2>/dev/null || printf '%s' "${parent}")"
    local canon_actual=""
    canon_actual="$(realpath -- "${actual_parent}" 2>/dev/null || printf '%s' "${actual_parent}")"
    if [[ "${canon_actual}" != "${canon_parent}" ]]; then
        log_warn "[Tmpdir] Workspace parent mismatch — skipping cleanup."
        return 1
    fi

    # Ownership marker checks
    [[ -f "${marker}" && ! -L "${marker}" ]] || { log_warn "[Tmpdir] Ownership marker missing or symlink."; return 1; }

    local m_run_id="" m_pid="" m_base="" m_run_tmpdir=""
    while IFS='=' read -r k v; do
        case "${k}" in
            run_id)       m_run_id="${v}"       ;;
            pipeline_pid) m_pid="${v}"          ;;
            tmpdir_base)  m_base="${v}"         ;;
            run_tmpdir)   m_run_tmpdir="${v}"   ;;
        esac
    done < "${marker}"

    if [[ "${m_run_id}" != "${RUN_ID}" ]]; then
        log_warn "[Tmpdir] Ownership marker RUN_ID mismatch — refusing cleanup (marker: ${m_run_id}, expected: ${RUN_ID})."
        return 1
    fi
    if [[ "${m_pid}" != "$$" ]]; then
        log_warn "[Tmpdir] Ownership marker PID mismatch — refusing cleanup (marker: ${m_pid}, expected: $$)."
        return 1
    fi
    if [[ -n "${m_base}" && "${m_base}" != "${base}" ]]; then
        log_warn "[Tmpdir] Ownership marker base mismatch — refusing cleanup."
        return 1
    fi
    if [[ -n "${m_run_tmpdir}" && "${m_run_tmpdir}" != "${run_dir}" ]]; then
        log_warn "[Tmpdir] Ownership marker run_tmpdir mismatch — refusing cleanup."
        return 1
    fi

    # Concatenated files symlink checks
    if [[ -n "${reassembly_dir}" && -d "${reassembly_dir}" ]]; then
        [[ -L "${reassembly_dir}/concatenated_R1.fastq.gz" ]] && return 1
        [[ -L "${reassembly_dir}/concatenated_R2.fastq.gz" ]] && return 1
        [[ -L "${reassembly_dir}/concatenated_R1.fastq.gz.part" ]] && return 1
        [[ -L "${reassembly_dir}/concatenated_R2.fastq.gz.part" ]] && return 1
    fi

    return 0
}

# cleanup_run_tmpdir
#   Idempotent wrapper that validates and removes PIPELINE_RUN_TMPDIR.
cleanup_run_tmpdir() {
    local run_dir="${PIPELINE_RUN_TMPDIR:-}"
    [[ -z "${run_dir}" || ! -d "${run_dir}" ]] && return 0
    if ! validate_run_tmpdir_for_cleanup; then
        return 1
    fi
    rm -rf -- "${run_dir}"
}

# cleanup_safe_temporaries CONTEXT
#   Removes PIPELINE_RUN_TMPDIR when it is safe to do so.
#   CONTEXT: success | failure | signal
#   Signal context always preserves (cannot guarantee child processes exited).
#   When KEEP_TEMPORARY=true always preserves.
cleanup_safe_temporaries() {
    local context="${1:-unknown}"
    local run_dir="${PIPELINE_RUN_TMPDIR:-}"

    [[ -z "${run_dir}" ]] && return 0
    [[ ! -d "${run_dir}" ]] && return 0

    if [[ "${context}" == "signal" ]]; then
        log_warn "[Tmpdir] Signal received — preserving workspace (cannot guarantee children exited)."
        log_warn "         Preserved at: ${run_dir}"
        log_warn "         Inspect and remove manually when safe."
        TEMPORARY_CLEANUP_STATUS="preserved-after-signal"
        TEMPORARY_FILES_PRESERVED=true
        return 0
    fi

    if [[ "${KEEP_TEMPORARY}" == true ]]; then
        log_info "[Tmpdir] KEEP_TEMPORARY=true — preserving workspace: ${run_dir}"
        TEMPORARY_CLEANUP_STATUS="preserved-by-flag"
        TEMPORARY_FILES_PRESERVED=true
        return 0
    fi

    if [[ "${context}" == "failure" ]]; then
        # Check if child processes of this PID are still active
        if pgrep -P "$$" >/dev/null 2>&1; then
            log_warn "[Tmpdir] Child processes still active — preserving workspace: ${run_dir}"
            log_warn "         Inspect and remove manually when safe."
            TEMPORARY_CLEANUP_STATUS="preserved-active-children"
            TEMPORARY_FILES_PRESERVED=true
            return 0
        fi
    fi

    if ! validate_run_tmpdir_for_cleanup; then
        log_warn "[Tmpdir] Cleanup validation failed — preserving workspace: ${run_dir}"
        log_warn "         Inspect and remove manually when safe."
        TEMPORARY_CLEANUP_STATUS="validation-failed"
        TEMPORARY_FILES_PRESERVED=true
        return 0
    fi

    log_info "[Tmpdir] Removing temporary workspace (context=${context}): ${run_dir}"
    if rm -rf -- "${run_dir}"; then
        log_info "[Tmpdir] Temporary workspace removed."
        TEMPORARY_CLEANUP_STATUS="removed"
        TEMPORARY_FILES_PRESERVED=false
    else
        log_warn "[Tmpdir] rm -rf failed for workspace: ${run_dir}"
        TEMPORARY_CLEANUP_STATUS="removal-failed"
        TEMPORARY_FILES_PRESERVED=true
    fi
}

# _cleanup_external_bins_cache_transaction
#   Idempotently cleans up active external-bins cache staging/unpromoted paths
#   owned by the current shell process (BASHPID) and releases any held cache locks.
#   Never deletes current, published generations, or external targets.
# _kill_and_reap_pid_tree ROOT_PID
#   Recursively collects descendants of an owned child PID and terminates/reaps
#   the entire subtree cleanly without waiting for downstream timeouts.
_kill_and_reap_pid_tree() {
    local root_pid="${1:-}"
    if [[ ! "${root_pid}" =~ ^[1-9][0-9]*$ ]] || (( root_pid <= 1 )) || \
       [[ "${root_pid}" == "$$" || "${root_pid}" == "${BASHPID}" ]]; then
        return 0
    fi

    local -a queue=("${root_pid}")
    local -a tree_pids=()
    local -A seen_pids=()
    seen_pids["${root_pid}"]=1
    local idx=0 cur="" kid=""
    local has_pgrep=false
    command -v pgrep >/dev/null 2>&1 && has_pgrep=true

    while (( idx < ${#queue[@]} )); do
        cur="${queue[$idx]}"
        idx=$(( idx + 1 ))
        tree_pids+=("${cur}")
        if [[ "${has_pgrep}" == true ]]; then
            while IFS= read -r kid; do
                [[ "${kid}" =~ ^[1-9][0-9]*$ ]] || continue
                if [[ -z "${seen_pids[$kid]:-}" ]]; then
                    seen_pids["${kid}"]=1
                    queue+=("${kid}")
                fi
            done < <(pgrep -P "${cur}" 2>/dev/null || true)
        fi
    done

    local i=0 pid=""
    for (( i=${#tree_pids[@]}-1; i>=0; i-- )); do
        pid="${tree_pids[$i]}"
        kill -TERM "${pid}" 2>/dev/null || true
    done

    local poll=0 alive=false
    for (( poll=0; poll<15; poll++ )); do
        alive=false
        for pid in "${tree_pids[@]}"; do
            if kill -0 "${pid}" 2>/dev/null; then
                alive=true
                break
            fi
        done
        [[ "${alive}" == false ]] && break
        sleep 0.02 2>/dev/null || true
    done

    for (( i=${#tree_pids[@]}-1; i>=0; i-- )); do
        pid="${tree_pids[$i]}"
        if kill -0 "${pid}" 2>/dev/null; then
            kill -KILL "${pid}" 2>/dev/null || true
        fi
    done

    wait "${root_pid}" 2>/dev/null || true
    return 0
}

_cleanup_active_stage_children() {
    local _had_errexit=0
    [[ $- == *e* ]] && _had_errexit=1
    set +e

    if [[ "${_PIPELINE_ACTIVE_CHILD_OWNER_PID:-}" == "${BASHPID}" ]]; then
        local _cp="${_PIPELINE_ACTIVE_CHILD_PID:-}"
        _PIPELINE_ACTIVE_CHILD_PID=""
        _PIPELINE_ACTIVE_CHILD_OWNER_PID=""
        if [[ -n "${_cp}" ]]; then
            _kill_and_reap_pid_tree "${_cp}"
        fi
    fi

    if [[ "${_PIPELINE_ACTIVE_TEE_OWNER_PID:-}" == "${BASHPID}" ]]; then
        local _tpid="${_PIPELINE_ACTIVE_TEE_PID:-}"
        local _tfifo="${_PIPELINE_ACTIVE_TEE_FIFO:-}"
        _PIPELINE_ACTIVE_TEE_PID=""
        _PIPELINE_ACTIVE_TEE_FIFO=""
        _PIPELINE_ACTIVE_TEE_OWNER_PID=""
        if [[ -n "${_tpid}" ]]; then
            _kill_and_reap_pid_tree "${_tpid}"
        fi
        if [[ -n "${_tfifo}" && ( -p "${_tfifo}" || -f "${_tfifo}" ) ]]; then
            rm -f -- "${_tfifo}" 2>/dev/null || true
        fi
    fi

    (( _had_errexit )) && set -e
    return 0
}

_cleanup_external_bins_cache_transaction() {
    local _had_errexit=0
    [[ $- == *e* ]] && _had_errexit=1
    set +e

    if [[ "${_EXTERNAL_BINS_ACTIVE_OWNER_PID:-}" == "${BASHPID}" ]]; then
        if [[ -n "${_EXTERNAL_BINS_ACTIVE_CP_PID:-}" ]]; then
            local _cp_pid="${_EXTERNAL_BINS_ACTIVE_CP_PID}"
            _EXTERNAL_BINS_ACTIVE_CP_PID=""
            _kill_and_reap_pid_tree "${_cp_pid}"
        fi

        if [[ -n "${_EXTERNAL_BINS_ACTIVE_TMP_LINK:-}" ]]; then
            local _tmp_link="${_EXTERNAL_BINS_ACTIVE_TMP_LINK}"
            local _croot_tmp="${_EXTERNAL_BINS_ACTIVE_CACHE_ROOT:-}"
            _EXTERNAL_BINS_ACTIVE_TMP_LINK=""
            if [[ -n "${_croot_tmp}" && "$(basename -- "${_tmp_link}")" == .current.tmp.* && "${_tmp_link}" == "${_croot_tmp}/"* ]]; then
                if [[ -L "${_tmp_link}" || -f "${_tmp_link}" ]]; then
                    rm -f -- "${_tmp_link}" 2>/dev/null || true
                fi
            fi
        fi

        if [[ -n "${_EXTERNAL_BINS_ACTIVE_LEGACY_BACKUP:-}" ]]; then
            local _leg="${_EXTERNAL_BINS_ACTIVE_LEGACY_BACKUP}"
            local _leg_moved="${_EXTERNAL_BINS_LEGACY_MOVED:-false}"
            local _croot_leg="${_EXTERNAL_BINS_ACTIVE_CACHE_ROOT:-}"
            _EXTERNAL_BINS_ACTIVE_LEGACY_BACKUP=""
            _EXTERNAL_BINS_LEGACY_MOVED=false
            if [[ -n "${_croot_leg}" && "$(basename -- "${_leg}")" == .legacy.* && "${_leg}" == "${_croot_leg}/"* ]]; then
                if [[ "${_leg_moved}" == true && -n "${EXTERNAL_BINS_CURRENT:-}" && ! -e "${EXTERNAL_BINS_CURRENT}" && ! -L "${EXTERNAL_BINS_CURRENT}" && -e "${_leg}" && ! -L "${_leg}" ]]; then
                    mv -T -- "${_leg}" "${EXTERNAL_BINS_CURRENT}" 2>/dev/null || true
                elif [[ "${_EXTERNAL_BINS_GEN_PROMOTED_TO_CURRENT:-false}" == true && ! -L "${_leg}" && -d "${_leg}" ]]; then
                    rm -rf -- "${_leg}" 2>/dev/null || true
                fi
            fi
        fi

        if [[ -n "${_EXTERNAL_BINS_ACTIVE_STAGING_DIR:-}" ]]; then
            local _stg="${_EXTERNAL_BINS_ACTIVE_STAGING_DIR}"
            local _croot="${_EXTERNAL_BINS_ACTIVE_CACHE_ROOT:-}"
            _EXTERNAL_BINS_ACTIVE_STAGING_DIR=""
            if [[ ! -L "${_stg}" && -d "${_stg}" && -n "${_croot}" ]]; then
                local _stg_bname="" _stg_real=""
                _stg_bname="$(basename -- "${_stg}")"
                _stg_real="$(realpath -- "${_stg}" 2>/dev/null || true)"
                if [[ "${_stg_bname}" == .staging.* && -n "${_stg_real}" && "${_stg_real}" == "${_croot}/${_stg_bname}" ]]; then
                    rm -rf -- "${_stg_real}" 2>/dev/null || true
                fi
            fi
        fi

        if [[ -n "${_EXTERNAL_BINS_ACTIVE_GEN_DIR:-}" ]]; then
            local _gdir="${_EXTERNAL_BINS_ACTIVE_GEN_DIR}"
            local _groot="${_EXTERNAL_BINS_ACTIVE_GENS_ROOT:-}"
            local _promoted="${_EXTERNAL_BINS_GEN_PROMOTED_TO_CURRENT:-false}"
            local _moved="${_EXTERNAL_BINS_STAGING_MOVED_TO_GEN:-false}"
            _EXTERNAL_BINS_ACTIVE_GEN_DIR=""
            if [[ "${_promoted}" != true && ! -L "${_gdir}" && -d "${_gdir}" && -n "${_groot}" ]]; then
                local _gdir_real="" _live_cur=""
                _gdir_real="$(realpath -- "${_gdir}" 2>/dev/null || true)"
                if [[ -n "${EXTERNAL_BINS_CURRENT:-}" && -L "${EXTERNAL_BINS_CURRENT}" ]]; then
                    _live_cur="$(realpath -e -- "${EXTERNAL_BINS_CURRENT}" 2>/dev/null || true)"
                fi
                if [[ -n "${_gdir_real}" && "${_gdir_real}" == "${_groot}/"* && ( -z "${_live_cur}" || "${_gdir_real}" != "${_live_cur}" ) ]]; then
                    if [[ "${_moved}" == true ]]; then
                        rm -rf -- "${_gdir_real}" 2>/dev/null || true
                    else
                        # Before staging moves in, only remove an empty directory created by us
                        rmdir -- "${_gdir_real}" 2>/dev/null || true
                    fi
                fi
            fi
        fi

        _EXTERNAL_BINS_ACTIVE_OWNER_PID=""
        _EXTERNAL_BINS_ACTIVE_CACHE_ROOT=""
        _EXTERNAL_BINS_ACTIVE_GENS_ROOT=""
        _EXTERNAL_BINS_STAGING_MOVED_TO_GEN=false
        _EXTERNAL_BINS_GEN_PROMOTED_TO_CURRENT=false
    fi

    if [[ -n "${_EXTERNAL_BINS_PINNED_OWNER_PID:-}" && "${_EXTERNAL_BINS_PINNED_OWNER_PID:-}" == "${BASHPID}" ]]; then
        declare -F _unpin_external_bins_generation_for_consumer >/dev/null 2>&1 && _unpin_external_bins_generation_for_consumer || true
    fi

    if [[ -n "${_EXTERNAL_BINS_ACTIVE_PENDING_LEASE_FD:-}" && "${_EXTERNAL_BINS_ACTIVE_PENDING_LEASE_PID:-}" == "${BASHPID}" ]]; then
        local _plfd="${_EXTERNAL_BINS_ACTIVE_PENDING_LEASE_FD}"
        _EXTERNAL_BINS_ACTIVE_PENDING_LEASE_FD=""
        _EXTERNAL_BINS_ACTIVE_PENDING_LEASE_PID=""
        flock -u "${_plfd}" 2>/dev/null || true
        { exec {_plfd}>&-; } 2>/dev/null || true
    fi

    local _lgdir="" _lgfd=""
    for _lgdir in "${!_EXTERNAL_BINS_LEASE_FDS[@]}"; do
        if [[ "${_EXTERNAL_BINS_LEASE_OWNER_PID[$_lgdir]:-}" == "${BASHPID}" ]]; then
            _lgfd="${_EXTERNAL_BINS_LEASE_FDS[$_lgdir]:-}"
            _EXTERNAL_BINS_LEASE_FDS["${_lgdir}"]=""
            _EXTERNAL_BINS_LEASE_DEPTH["${_lgdir}"]=0
            _EXTERNAL_BINS_LEASE_OWNER_PID["${_lgdir}"]=""
            if [[ -n "${_lgfd}" ]]; then
                flock -u "${_lgfd}" 2>/dev/null || true
                { exec {_lgfd}>&-; } 2>/dev/null || true
            fi
        fi
    done

    if [[ "${_EXTERNAL_BINS_ACTIVE_PENDING_LOCK_PID:-}" == "${BASHPID}" ]]; then
        if [[ -n "${_EXTERNAL_BINS_ACTIVE_PENDING_LOCK_CHILD_PID:-}" ]]; then
            local _pl_cpid="${_EXTERNAL_BINS_ACTIVE_PENDING_LOCK_CHILD_PID}"
            _EXTERNAL_BINS_ACTIVE_PENDING_LOCK_CHILD_PID=""
            _kill_and_reap_pid_tree "${_pl_cpid}"
        fi
        local _pfd="${_EXTERNAL_BINS_ACTIVE_PENDING_LOCK_FD:-}"
        _EXTERNAL_BINS_ACTIVE_PENDING_LOCK_FD=""
        _EXTERNAL_BINS_ACTIVE_PENDING_LOCK_PID=""
        if [[ -n "${_pfd}" ]]; then
            flock -u "${_pfd}" 2>/dev/null || true
            { exec {_pfd}>&-; } 2>/dev/null || true
        fi
    fi

    if [[ -n "${_EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_FD:-}" && "${_EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_PID:-}" == "${BASHPID}" ]]; then
        local _prune_fd="${_EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_FD}"
        _EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_FD=""
        _EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_PID=""
        flock -u "${_prune_fd}" 2>/dev/null || true
        { exec {_prune_fd}>&-; } 2>/dev/null || true
    fi

    local _lroot="" _lfd=""
    for _lroot in "${!_EXTERNAL_BINS_LOCK_FDS[@]}"; do
        if [[ "${_EXTERNAL_BINS_LOCK_OWNER_PID[$_lroot]:-}" == "${BASHPID}" ]]; then
            _lfd="${_EXTERNAL_BINS_LOCK_FDS[$_lroot]:-}"
            _EXTERNAL_BINS_LOCK_FDS["${_lroot}"]=""
            _EXTERNAL_BINS_LOCK_DEPTH["${_lroot}"]=0
            _EXTERNAL_BINS_LOCK_OWNER_PID["${_lroot}"]=""
            if [[ -n "${_lfd}" ]]; then
                flock -u "${_lfd}" 2>/dev/null || true
                { exec {_lfd}>&-; } 2>/dev/null || true
            fi
        fi
    done

    (( _had_errexit )) && set -e
    return 0
}

# show_tmpdir_dry_run_info
#   Prints temporary workspace plan during dry-run (no directories created).
show_tmpdir_dry_run_info() {
    local total_in
    total_in="$(get_canonical_reads_bytes)"
    local factor="${REASSEMBLY_CONCAT_SPACE_FACTOR:-1.10}"
    local est_bytes
    est_bytes="$(awk -v b="${total_in}" -v f="${factor}" 'BEGIN {
        val = b * f
        ival = int(val)
        if (val > ival) ival++
        printf "%.0f", ival
    }')"

    local check_path="${PIPELINE_TMPDIR_BASE}"
    local parent
    parent="$(find_existing_parent "${check_path}")"
    local cap_info avail_bytes_str="unknown"
    cap_info="$(get_filesystem_capacity "${parent}")"
    local a_bytes
    a_bytes="$(awk '{print $3}' <<< "${cap_info}")"
    if [[ "${a_bytes}" != "NA" ]]; then
        avail_bytes_str="${a_bytes}"
    fi

    local avail_inodes_str="unknown"
    local a_inodes
    a_inodes="$(get_available_inodes "${parent}")"
    if [[ "${a_inodes}" != "NA" ]]; then
        avail_inodes_str="${a_inodes}"
    fi

    log_info "[DRY-RUN] Temporary workspace plan:"
    log_info "  Temporary base                   : ${PIPELINE_TMPDIR_BASE:-<unresolved>}"
    log_info "  Temporary source                 : ${PIPELINE_TMPDIR_SOURCE:-<unresolved>}"
    log_info "  Run temporary directory         : would create ${PIPELINE_RUN_TMPDIR:-<unresolved>}"
    log_info "  Reassembly temp strategy         : ${REASSEMBLY_TEMP_READS_STRATEGY}"
    log_info "  Strategy version                 : ${REASSEMBLY_TEMP_READS_STRATEGY_VERSION}"
    log_info "  Temporary validation             : ${REASSEMBLY_TEMP_READS_VALIDATION}"
    log_info "  Estimated concatenation bytes    : ${est_bytes}"
    log_info "  Available temporary bytes        : ${avail_bytes_str}"
    log_info "  Required free inodes             : ${REQUIRED_FREE_INODES:-16}"
    log_info "  Available free inodes            : ${avail_inodes_str}"
    log_info "  MetaWRAP workspace estimate      : not included"
    log_info "  Keep temporary                   : ${KEEP_TEMPORARY}"
    log_info "  Reassembly bind                  : would bind read-write ${PIPELINE_RUN_TMPDIR:-<unresolved>}"
}

# prepare_reassembly_tmpdir R1_RESULT_VAR R2_RESULT_VAR
#   Validates inputs, checks space, and concatenates paired-end reads into REASSEMBLY_TMPDIR.
#   Uses binary (gzip multi-member) concatenation with .part + gzip -t.
#   Sets the named result variables to the final paths.
prepare_reassembly_tmpdir() {
    local _r1_var="$1"
    local _r2_var="$2"

    local r1_out="${REASSEMBLY_TMPDIR}/concatenated_R1.fastq.gz"
    local r2_out="${REASSEMBLY_TMPDIR}/concatenated_R2.fastq.gz"
    local r1_part="${r1_out}.part"
    local r2_part="${r2_out}.part"

    # Step 1: Validate active sample arrays from manifest
    local n_ids="${#ACTIVE_SAMPLE_IDS[@]}"
    local n_r1="${#ACTIVE_R1_FILES[@]}"
    local n_r2="${#ACTIVE_R2_FILES[@]}"
    if (( n_ids == 0 )); then
        log_error "[Step 07] No active samples found in manifest for reassembly."
        return 1
    fi
    if ! (( n_ids == n_r1 && n_ids == n_r2 )); then
        log_error "[Step 07] Sample count mismatch in active manifest: ${n_ids} IDs, ${n_r1} R1s, ${n_r2} R2s."
        return 1
    fi

    local i r1_f r2_f
    for (( i=0; i<${#ACTIVE_SAMPLE_IDS[@]}; i++ )); do
        r1_f="${ACTIVE_R1_FILES[i]}"
        r2_f="${ACTIVE_R2_FILES[i]}"
        if [[ ! -f "${r1_f}" || ! -r "${r1_f}" ]]; then
            log_error "[Step 07] Active R1 file missing or unreadable: ${r1_f}"
            return 1
        fi
        if [[ ! -f "${r2_f}" || ! -r "${r2_f}" ]]; then
            log_error "[Step 07] Active R2 file missing or unreadable: ${r2_f}"
            return 1
        fi
        if [[ "${r1_f}" == "${r2_f}" ]]; then
            log_error "[Step 07] R1 and R2 are identical path for sample ${ACTIVE_SAMPLE_IDS[i]}: ${r1_f}"
            return 1
        fi
    done

    # Step 2: Check that final files do not already exist (no accidental reuse)
    if [[ -e "${r1_out}" || -e "${r2_out}" ]]; then
        log_error "[Step 07] Reassembly temporary file already exists — refusing to overwrite."
        log_error "         R1: ${r1_out}"
        log_error "         R2: ${r2_out}"
        return 1
    fi

    # Step 3: Space pre-flight
    check_tmpdir_space ACTIVE_R1_FILES ACTIVE_R2_FILES || return 1

    # Step 4: Concatenate R1 in manifest order to .part
    log_info "[Step 07] Concatenating ${#ACTIVE_R1_FILES[@]} R1 reads into temporary ${r1_part}..."
    rm -f -- "${r1_part}"
    if ! cat -- "${ACTIVE_R1_FILES[@]}" > "${r1_part}"; then
        log_error "[Step 07] Failed during R1 concatenation."
        rm -f -- "${r1_part}" 2>/dev/null || true
        return 1
    fi

    # Step 5: Concatenate R2 in manifest order to .part
    log_info "[Step 07] Concatenating ${#ACTIVE_R2_FILES[@]} R2 reads into temporary ${r2_part}..."
    rm -f -- "${r2_part}"
    if ! cat -- "${ACTIVE_R2_FILES[@]}" > "${r2_part}"; then
        log_error "[Step 07] Failed during R2 concatenation."
        rm -f -- "${r1_part}" "${r2_part}" 2>/dev/null || true
        return 1
    fi

    # Step 6: Verify both part files are non-empty
    if [[ ! -s "${r1_part}" ]]; then
        log_error "[Step 07] Concatenated R1 part file is empty: ${r1_part}"
        rm -f -- "${r1_part}" "${r2_part}" 2>/dev/null || true
        return 1
    fi
    if [[ ! -s "${r2_part}" ]]; then
        log_error "[Step 07] Concatenated R2 part file is empty: ${r2_part}"
        rm -f -- "${r1_part}" "${r2_part}" 2>/dev/null || true
        return 1
    fi

    # Step 7: Validate gzip integrity via gzip -t
    log_info "[Step 07] Validating R1 gzip integrity..."
    if ! gzip -t -- "${r1_part}" 2>/dev/null; then
        log_error "[Step 07] gzip integrity check failed for concatenated R1."
        log_error "          Note: gzip -t checks file integrity only; it does not"
        log_error "          validate that R1 and R2 reads are correctly paired."
        rm -f -- "${r1_part}" "${r2_part}" 2>/dev/null || true
        return 1
    fi
    log_info "[Step 07] Validating R2 gzip integrity..."
    if ! gzip -t -- "${r2_part}" 2>/dev/null; then
        log_error "[Step 07] gzip integrity check failed for concatenated R2."
        log_error "          Note: gzip -t checks file integrity only; it does not"
        log_error "          validate that R1 and R2 reads are correctly paired."
        rm -f -- "${r1_part}" "${r2_part}" 2>/dev/null || true
        return 1
    fi

    # Step 8: Atomic rename within same directory
    mv -- "${r1_part}" "${r1_out}" || {
        log_error "[Step 07] Cannot rename R1 part to final path: ${r1_out}"
        rm -f -- "${r1_part}" "${r2_part}" 2>/dev/null || true
        return 1
    }
    mv -- "${r2_part}" "${r2_out}" || {
        log_error "[Step 07] Cannot rename R2 part to final path: ${r2_out}"
        rm -f -- "${r1_out}" "${r2_part}" 2>/dev/null || true
        return 1
    }

    # Step 9: Final product check
    if [[ ! -f "${r1_out}" || ! -s "${r1_out}" || ! -f "${r2_out}" || ! -s "${r2_out}" ]]; then
        log_error "[Step 07] Concatenated final files failed final existence/non-empty check."
        return 1
    fi

    printf -v "${_r1_var}" '%s' "${r1_out}"
    printf -v "${_r2_var}" '%s' "${r2_out}"
    log_info "[Step 07] Concatenated reads ready in temporary workspace:"
    log_info "          R1: ${r1_out}"
    log_info "          R2: ${r2_out}"
    return 0
}

_exec_with_optional_gnu_time() {
    if [[ "${GNU_TIME_AVAILABLE:-false}" == true && \
          "${_IN_GNU_TIME:-false}" != true && \
          -n "${CURRENT_STAGE_METRICS_DIR:-}" && \
          -d "${CURRENT_STAGE_METRICS_DIR:-}" && \
          "$(type -t "${1:-}" 2>/dev/null || true)" == "file" ]]; then
        local time_out="${CURRENT_STAGE_METRICS_DIR}/time_${RANDOM}_$$.txt"
        _IN_GNU_TIME=true "${GNU_TIME_BIN}" -v -o "${time_out}" "$@"
        return $?
    fi
    "$@"
}

# ── Utility Functions & Wrappers ─────────────────────────────────────────────
run_cmd() {
    CURRENT_COMMAND_SOURCE_FILE="${BASH_SOURCE[1]:-unknown}"
    CURRENT_COMMAND_SOURCE_LINE="${BASH_LINENO[0]:-0}"
    CURRENT_STAGE_RUNTIME="${CURRENT_STAGE_RUNTIME:-host}"
    CURRENT_STAGE_COMMAND="$(sanitize_command "$@")"

    if [[ "${DRY_RUN}" == true ]]; then
        printf '[DRY-RUN] %s\n' "${CURRENT_STAGE_COMMAND}"
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
        return 0
    fi

    local cmd_display
    printf -v cmd_display '%q ' "$@"
    log_info "Running: ${cmd_display}"

    local had_errexit=0
    local rc=0
    [[ $- == *e* ]] && had_errexit=1

    set +e
    _exec_with_optional_gnu_time "$@"
    rc=$?
    (( had_errexit )) && set -e

    if (( rc == 0 )); then
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
    fi

    return "${rc}"
}

run_cmd_redirect() {
    local output="$1"
    shift
    CURRENT_COMMAND_SOURCE_FILE="${BASH_SOURCE[1]:-unknown}"
    CURRENT_COMMAND_SOURCE_LINE="${BASH_LINENO[0]:-0}"
    CURRENT_STAGE_RUNTIME="${CURRENT_STAGE_RUNTIME:-host}"
    CURRENT_STAGE_COMMAND="$(sanitize_command "$@") > $(printf '%q' "${output}")"

    if [[ "${DRY_RUN}" == true ]]; then
        printf '[DRY-RUN] %s\n' "${CURRENT_STAGE_COMMAND}"
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
        return 0
    fi

    local cmd_display
    printf -v cmd_display '%q ' "$@"
    log_info "Running: ${cmd_display}> $(printf '%q' "${output}")"

    local had_errexit=0
    local rc=0
    [[ $- == *e* ]] && had_errexit=1

    set +e
    "$@" > "${output}"
    rc=$?
    (( had_errexit )) && set -e

    if (( rc == 0 )); then
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
    fi

    return "${rc}"
}

run_cmd_with_tee() {
    local log="$1"
    shift
    [[ "${1:-}" == "--" ]] && shift

    CURRENT_STAGE_LOG="${log}"
    CURRENT_COMMAND_SOURCE_FILE="${BASH_SOURCE[1]:-unknown}"
    CURRENT_COMMAND_SOURCE_LINE="${BASH_LINENO[0]:-0}"
    CURRENT_STAGE_RUNTIME="${CURRENT_STAGE_RUNTIME:-host}"
    CURRENT_STAGE_COMMAND="$(sanitize_command "$@")"

    if [[ "${DRY_RUN}" == true ]]; then
        printf '[DRY-RUN] %s 2>&1 | tee %q\n' "${CURRENT_STAGE_COMMAND}" "${log}"
        "$@"
        local mock_rc=$?
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
        return "${mock_rc}"
    fi

    mkdir -p "$(dirname "${log}")"

    local had_errexit=0
    local pipe_rc=0
    [[ $- == *e* ]] && had_errexit=1

    # Stream via FIFO + background wait so signals interrupt wait immediately
    # and the LHS subshell clears ERR traps before executing the stage tool.
    local fifo_dir="${PIPELINE_RUN_TMPDIR:-}"
    if [[ -z "${fifo_dir}" || ! -d "${fifo_dir}" || ! -w "${fifo_dir}" ]]; then
        fifo_dir="${TMPDIR:-/tmp}"
    fi
    local tmp_fifo=""
    tmp_fifo="$(mktemp -u "${fifo_dir}/.metanexus_tee_fifo.XXXXXX" 2>/dev/null || true)"
    if [[ -n "${tmp_fifo}" ]] && mkfifo -m 0600 "${tmp_fifo}" 2>/dev/null; then
        local tee_pid="" worker_pid="" tee_rc=0
        set +e
        _PIPELINE_ACTIVE_TEE_FIFO="${tmp_fifo}"
        _PIPELINE_ACTIVE_TEE_OWNER_PID="${BASHPID}"

        tee "${log}" < "${tmp_fifo}" &
        tee_pid=$!
        _PIPELINE_ACTIVE_TEE_PID="${tee_pid}"

        (
            trap - ERR
            _exec_with_optional_gnu_time "$@"
        ) > "${tmp_fifo}" 2>&1 &
        worker_pid=$!
        _PIPELINE_ACTIVE_CHILD_PID="${worker_pid}"
        _PIPELINE_ACTIVE_CHILD_OWNER_PID="${BASHPID}"

        wait "${worker_pid}"
        pipe_rc=$?
        _PIPELINE_ACTIVE_CHILD_PID=""
        _PIPELINE_ACTIVE_CHILD_OWNER_PID=""

        wait "${tee_pid}"
        tee_rc=$?
        _PIPELINE_ACTIVE_TEE_PID=""
        _PIPELINE_ACTIVE_TEE_FIFO=""
        _PIPELINE_ACTIVE_TEE_OWNER_PID=""
        rm -f -- "${tmp_fifo}" 2>/dev/null || true
        if (( pipe_rc == 0 && tee_rc != 0 )); then
            pipe_rc="${tee_rc}"
        fi
    else
        set +e
        (
            trap - ERR
            _exec_with_optional_gnu_time "$@"
        ) 2>&1 | tee "${log}"
        pipe_rc="${PIPESTATUS[0]}"
    fi

    (( had_errexit )) && set -e

    if (( pipe_rc == 0 )); then
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
    fi

    return "${pipe_rc}"
}

# ── run_tool(step_label, sif_path, uri, command...) ───────────────────────────
# Runs a direct binary in its SIF image in Apptainer mode, preserving the
# original direct command path in mamba mode.
run_tool() {
    local step_label="$1"
    local sif_path="$2"
    local uri="$3"
    shift 3

    CURRENT_COMMAND_SOURCE_FILE="${BASH_SOURCE[1]:-unknown}"
    CURRENT_COMMAND_SOURCE_LINE="${BASH_LINENO[0]:-0}"
    CURRENT_STAGE_COMMAND="$(sanitize_command "$@")"

    if [[ "${EXEC_MODE}" == "mamba" ]]; then
        CURRENT_STAGE_RUNTIME="host"
        run_cmd "$@"
        return $?
    fi

    ensure_sif_image "${sif_path}" "${uri}" || return 1
    local runtime="apptainer"
    command -v apptainer &>/dev/null || runtime="singularity"
    local -a bind_args=()
    build_bind_mounts bind_args

    local abs_sif
    abs_sif="$(realpath -m "${sif_path}" 2>/dev/null || echo "${sif_path}")"
    CURRENT_STAGE_RUNTIME="apptainer:${abs_sif}"

    log_info "[Step ${step_label}] Engine: Apptainer | Image: ${sif_path}"
    if [[ "${DRY_RUN}" == true ]]; then
        printf '[DRY-RUN] %q ' "${runtime}" exec --cleanenv "${bind_args[@]}" "${sif_path}" "$@"
        printf '\n'
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
        return 0
    fi

    local had_errexit=0
    local rc=0
    [[ $- == *e* ]] && had_errexit=1

    set +e
    _exec_with_optional_gnu_time "${runtime}" exec --cleanenv "${bind_args[@]}" "${sif_path}" "$@"
    rc=$?
    (( had_errexit )) && set -e

    if (( rc == 0 )); then
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
    fi

    return "${rc}"
}

# ── run_tool_shell(step_label, sif_path, uri, command) ─────────────────────────
# Runs compound commands (such as the mapping pipeline) inside one SIF image.
run_tool_shell() {
    local step_label="$1"
    local sif_path="$2"
    local uri="$3"
    local command="$4"

    CURRENT_COMMAND_SOURCE_FILE="${BASH_SOURCE[1]:-unknown}"
    CURRENT_COMMAND_SOURCE_LINE="${BASH_LINENO[0]:-0}"
    CURRENT_STAGE_COMMAND="$(sanitize_shell_command "${command}")"

    if [[ "${EXEC_MODE}" == "mamba" ]]; then
        CURRENT_STAGE_RUNTIME="host"
        if [[ "${DRY_RUN}" == true ]]; then
            printf '[DRY-RUN] bash -o pipefail -c %q\n' "${command}"
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
            return 0
        fi

        local had_errexit=0
        local rc=0
        [[ $- == *e* ]] && had_errexit=1

        set +e
        bash -o pipefail -c "${command}"
        rc=$?
        (( had_errexit )) && set -e

        if (( rc == 0 )); then
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
        fi

        return "${rc}"
    fi

    ensure_sif_image "${sif_path}" "${uri}" || return 1
    local runtime="apptainer"
    command -v apptainer &>/dev/null || runtime="singularity"
    local -a bind_args=()
    build_bind_mounts bind_args

    local abs_sif
    abs_sif="$(realpath -m "${sif_path}" 2>/dev/null || echo "${sif_path}")"
    CURRENT_STAGE_RUNTIME="apptainer:${abs_sif}"

    log_info "[Step ${step_label}] Engine: Apptainer | Image: ${sif_path}"
    if [[ "${DRY_RUN}" == true ]]; then
        printf '[DRY-RUN] %q ' "${runtime}" exec --cleanenv "${bind_args[@]}" "${sif_path}" bash -o pipefail -c "${command}"
        printf '\n'
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
        return 0
    fi

    local had_errexit=0
    local rc=0
    [[ $- == *e* ]] && had_errexit=1

    set +e
    "${runtime}" exec --cleanenv "${bind_args[@]}" "${sif_path}" bash -o pipefail -c "${command}"
    rc=$?
    (( had_errexit )) && set -e

    if (( rc == 0 )); then
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
    fi

    return "${rc}"
}

# ── ensure_sif_image(sif_path, [uri]) ────────────────────────────────────────
# Verifies that a readable, non-empty local .sif image exists before execution.
# Automatic container pulling is retired; missing/invalid images fail fast.
ensure_sif_image() {
    local sif_path="$1"

    if [[ -f "${sif_path}" && -r "${sif_path}" && -s "${sif_path}" ]]; then
        log_info "[Container] Image verified: ${sif_path}"
        return 0
    fi

    if [[ -L "${sif_path}" && ! -e "${sif_path}" ]]; then
        log_error "[Container] [runtime-unavailable] Container image symlink is broken: ${sif_path}"
    elif [[ ! -e "${sif_path}" ]]; then
        log_error "[Container] [runtime-unavailable] Container image not found: ${sif_path}"
    elif [[ ! -f "${sif_path}" ]]; then
        log_error "[Container] [runtime-unavailable] Container image path is not a regular file: ${sif_path}"
    elif [[ ! -r "${sif_path}" ]]; then
        log_error "[Container] [runtime-unavailable] Container image is not readable: ${sif_path}"
    else
        log_error "[Container] [runtime-unavailable] Container image is empty (0 bytes): ${sif_path}"
    fi
    log_error "[Container] Prepare required container images explicitly before running: make pull-containers"
    return 1
}

run_in_sif_exec() {
    local sif_file="$1"
    shift
    CURRENT_COMMAND_SOURCE_FILE="${BASH_SOURCE[1]:-unknown}"
    CURRENT_COMMAND_SOURCE_LINE="${BASH_LINENO[0]:-0}"
    local abs_sif
    abs_sif="$(realpath -m "${sif_file}" 2>/dev/null || echo "${sif_file}")"
    CURRENT_STAGE_RUNTIME="apptainer:${abs_sif}"
    CURRENT_STAGE_COMMAND="$(sanitize_command "$@")"

    if [[ "${DRY_RUN}" == true ]]; then
        echo -e "${YELLOW}[DRY-RUN]${NC} [$(basename "${sif_file}")] $*"
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
        return 0
    fi
    if [[ "${EXEC_MODE}" == "apptainer" ]]; then
        local apptainer_bin
        apptainer_bin=$(command -v apptainer 2>/dev/null || command -v singularity 2>/dev/null)
        local -a bind_args=()
        build_bind_mounts bind_args

        local had_errexit=0
        local rc=0
        [[ $- == *e* ]] && had_errexit=1

        set +e
        "${apptainer_bin}" exec --cleanenv "${bind_args[@]}" "${sif_file}" "$@"
        rc=$?
        (( had_errexit )) && set -e

        if (( rc == 0 )); then
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
        fi
        return "${rc}"
    else
        run_cmd "$@"
    fi
}

run_in_sif_shell() {
    local sif_file="$1"
    local command_str="$2"
    CURRENT_COMMAND_SOURCE_FILE="${BASH_SOURCE[1]:-unknown}"
    CURRENT_COMMAND_SOURCE_LINE="${BASH_LINENO[0]:-0}"
    local abs_sif
    abs_sif="$(realpath -m "${sif_file}" 2>/dev/null || echo "${sif_file}")"
    CURRENT_STAGE_RUNTIME="apptainer:${abs_sif}"
    CURRENT_STAGE_COMMAND="$(sanitize_shell_command "${command_str}")"

    if [[ "${DRY_RUN}" == true ]]; then
        echo -e "${YELLOW}[DRY-RUN]${NC} [$(basename "${sif_file}")] ${command_str}"
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
        return 0
    fi
    if [[ "${EXEC_MODE}" == "apptainer" ]]; then
        local apptainer_bin
        apptainer_bin=$(command -v apptainer 2>/dev/null || command -v singularity 2>/dev/null)
        local -a bind_args=()
        build_bind_mounts bind_args

        local had_errexit=0
        local rc=0
        [[ $- == *e* ]] && had_errexit=1

        set +e
        "${apptainer_bin}" exec --cleanenv "${bind_args[@]}" "${sif_file}" bash -o pipefail -c "${command_str}"
        rc=$?
        (( had_errexit )) && set -e

        if (( rc == 0 )); then
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
        fi
        return "${rc}"
    else
        local had_errexit=0
        local rc=0
        [[ $- == *e* ]] && had_errexit=1

        set +e
        bash -o pipefail -c "${command_str}"
        rc=$?
        (( had_errexit )) && set -e

        if (( rc == 0 )); then
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
        fi
        return "${rc}"
    fi
}

run_in_sif() {
    run_in_sif_shell "$1" "${*:2}"
}


build_bind_mounts() {
    local output_name="$1"
    local -n output_args="${output_name}"
    local -a bind_paths=()
    local -A bind_modes=()

    _add_bind() {
        local raw_path="$1" mode="${2:-rw}"
        [[ -z "${raw_path}" ]] && return
        # realpath -m resolves even if the path does not yet exist
        local abs
        abs=$(realpath -m "${raw_path}" 2>/dev/null || echo "${raw_path}")
        # Avoid duplicates
        local path
        for path in "${bind_paths[@]+"${bind_paths[@]}"}"; do
            if [[ "${path}" == "${abs}" ]]; then
                [[ "${mode}" == ro ]] && bind_modes["${path}"]=ro
                return
            fi
        done
        bind_paths+=("${abs}")
        bind_modes["${abs}"]="${mode}"
    }

    _add_bind "${OUTDIR}"
    if [[ "${NEEDS_READS}" == true ]]; then
        local read_file
        if [[ "${RUN_FASTP}" == true && ${#INPUT_R1_FILES[@]} -gt 0 ]]; then
            for read_file in "${INPUT_R1_FILES[@]}" "${INPUT_R2_FILES[@]}"; do
                _add_bind "${read_file}" ro
            done
        elif [[ "${ACTIVE_READS_SOURCE}" == raw || "${ACTIVE_READS_SOURCE}" == external-clean ]]; then
            for read_file in "${ACTIVE_R1_FILES[@]}" "${ACTIVE_R2_FILES[@]}"; do
                _add_bind "${read_file}" ro
            done
        fi
    fi
    [[ "${RUN_CHECKM2}" == true && -n "${CHECKM2_DB}" ]] && stage_in_scope 08_checkm2 && _add_bind "${CHECKM2_DB}" ro
    [[ "${RUN_KRAKEN2}" == true ]] && stage_in_scope 03_kraken2 && [[ -d "${KRAKEN2_DB}" ]] && _add_bind "${KRAKEN2_DB}" ro
    [[ "${RUN_GTDBTK}" == true ]] && stage_in_scope 10_gtdbtk && \
        [[ -d "${GTDBTK_DATA_PATH}" ]] && _add_bind "${GTDBTK_DATA_PATH}" ro
    [[ "${RUN_BINNING}" == true ]] && binner_selected metabinner && stage_in_scope 05b_metabinner && \
        [[ -d "${METABINNER_SCRIPTS_DIR}" ]] && _add_bind "${METABINNER_SCRIPTS_DIR}" ro
    [[ "${NEEDS_ASSEMBLY}" == true && -n "${ASSEMBLY_IN}" ]] && _add_bind "${ASSEMBLY_IN}" ro
    local binner binner_stage_id external_bam
    if [[ "${RUN_BINNING}" == true && "${COVERAGE_SOURCE}" == external ]]; then
        for binner in "${SELECTED_BINNER_ARRAY[@]}"; do
            binner_stage_id=""
            case "${binner}" in
                vamb) binner_stage_id="05a_vamb" ;;
                metabinner) binner_stage_id="05b_metabinner" ;;
                comebin) binner_stage_id="05c_comebin" ;;
            esac
            if [[ -z "${binner_stage_id}" ]] || ! stage_in_scope "${binner_stage_id}"; then
                continue
            fi
            if binner_requires_input "${binner}" jgi-depth && [[ -n "${JGI_DEPTH_FILE_ACTIVE}" ]]; then
                _add_bind "${JGI_DEPTH_FILE_ACTIVE}" ro
            fi
            if binner_requires_input "${binner}" bam; then
                for external_bam in "${ACTIVE_BAMS[@]}" "${ACTIVE_BAM_INDEXES[@]}"; do
                    [[ -n "${external_bam}" ]] && _add_bind "${external_bam}" ro
                done
            fi
        done
    fi

    local path
    for path in "${bind_paths[@]+"${bind_paths[@]}"}"; do
        if [[ "${bind_modes[$path]}" == ro ]]; then
            output_args+=("-B" "${path}:${path}:ro")
        else
            output_args+=("-B" "${path}:${path}")
        fi
    done
    return 0
}

# ── _env_to_sif(env_name) → sif_path / uri ───────────────────────────────────
# Maps a mamba environment name to its SIF_* variable pair.
_env_to_sif() {
    local env_name="$1"
    case "${env_name}" in
        "${ENV_VAMB}") echo "${SIF_VAMB}" "${SIF_VAMB_URI}" ;;
        "${ENV_METABINNER}") echo "${SIF_METABINNER}" "${SIF_METABINNER_URI}" ;;
        "${ENV_COMEBIN}") echo "${SIF_COMEBIN}" "${SIF_COMEBIN_URI}" ;;
        "${ENV_METAWRAP}") echo "${SIF_METAWRAP}" "${SIF_METAWRAP_URI}" ;;
        "${ENV_CHECKM2}") echo "${SIF_CHECKM2}" "${SIF_CHECKM2_URI}" ;;
        "${ENV_GTDBTK}") echo "${SIF_GTDBTK}" "${SIF_GTDBTK_URI}" ;;
        *)
            log_error "[Container] No SIF mapping for environment: ${env_name}"
            return 1 ;;
    esac
}

# ── _has_gpu() ────────────────────────────────────────────────────────────────
# Returns 0 (true) if at least one NVIDIA GPU is visible on the host.
_has_gpu() {
    command -v nvidia-smi &>/dev/null && nvidia-smi --query-gpu=name \
        --format=csv,noheader &>/dev/null
}

validate_comebin_device() {
    if [[ "${COMEBIN_DEVICE}" == cpu || "${COMEBIN_DEVICE}" == cuda || \
          "${COMEBIN_DEVICE}" =~ ^cuda:[0-9]+$ ]]; then
        return 0
    fi

    log_error "Invalid COMEBin device: ${COMEBIN_DEVICE}"
    log_error "Allowed values: cpu, cuda, cuda:N"
    return 1
}

validate_comebin_preflight() {
    local runtime="apptainer" wrapper_path="" runtime_info="" python_check="" wrapper_check="" version_output=""
    local torch_cuda_requested=false device_index=""
    local -a bind_args=() runtime_args=() visible_inputs=()
    local input

    [[ "${RUN_BINNING}" == true ]] && binner_selected comebin || return 0
    stage_in_scope 05c_comebin || return 0
    stage_action_will_execute 05c_comebin || return 0
    validate_comebin_device || return 1

    if [[ "${COMEBIN_DEVICE}" == cuda || "${COMEBIN_DEVICE}" == cuda:* ]]; then
        torch_cuda_requested=true
    fi
    COMEBIN_APPTAINER_NV=false
    if [[ "${EXEC_MODE}" == apptainer ]]; then
        if [[ "${torch_cuda_requested}" == true ]]; then
            COMEBIN_APPTAINER_NV=true
            runtime_args+=(--nv)
        fi
        command -v apptainer &>/dev/null || runtime="singularity"
        ensure_sif_image "${SIF_COMEBIN}" "${SIF_COMEBIN_URI}" || return 1
        build_bind_mounts bind_args
        if [[ ! -d "${OUTDIR}" ]]; then
            local outdir_abs
            outdir_abs="$(realpath -m "${OUTDIR}")"
            local -a existing_binds=()
            local bind_index
            for (( bind_index=0; bind_index<${#bind_args[@]}; bind_index++ )); do
                if [[ "${bind_args[$bind_index]}" == -B && \
                      "${bind_args[$((bind_index + 1))]:-}" == "${outdir_abs}:${outdir_abs}" ]]; then
                    bind_index=$((bind_index + 1))
                    continue
                fi
                existing_binds+=("${bind_args[$bind_index]}")
            done
            bind_args=("${existing_binds[@]}")
        fi
    else
        runtime="mamba"
    fi
    wrapper_check="$(cat <<'SH_COMEBIN_WRAPPER'
runner=$(command -v "$1") || exit 1
test -x "$runner" || exit 1
help_output=$(bash "$runner" -h 2>&1) || exit 1
grep -Eq "^[[:space:]]*-d[[:space:]]" <<< "$help_output" || exit 1
printf "%s\n" "$runner"
SH_COMEBIN_WRAPPER
)"
    if [[ "${EXEC_MODE}" == apptainer ]]; then
        if ! wrapper_path="$("${runtime}" exec --cleanenv "${bind_args[@]}" \
                "${SIF_COMEBIN}" bash -c "${wrapper_check}" _ "${COMEBIN_SCRIPT}" 2>&1)"; then
            log_error "[COMEBin] run_comebin.sh is missing, not executable, or does not accept -d in ${SIF_COMEBIN}."
            log_error "${wrapper_path}"
            return 1
        fi
    else
        if ! wrapper_path="$(mamba run -n "${ENV_COMEBIN}" \
                bash -c "${wrapper_check}" _ "${COMEBIN_SCRIPT}" 2>&1)"; then
            log_error "[COMEBin] run_comebin.sh is missing, not executable, or does not accept -d in ${ENV_COMEBIN}."
            log_error "${wrapper_path}"
            return 1
        fi
    fi
    if [[ "${EXEC_MODE}" == apptainer ]]; then
        if ! version_output="$("${runtime}" exec --cleanenv "${bind_args[@]}" \
                "${SIF_COMEBIN}" "${wrapper_path}" -V 2>&1)"; then
            log_error "[COMEBin] Could not query the version from ${SIF_COMEBIN}."
            log_error "${version_output}"
            return 1
        fi
    else
        if ! version_output="$(mamba run -n "${ENV_COMEBIN}" "${wrapper_path}" -V 2>&1)"; then
            log_error "[COMEBin] Could not query the version from ${ENV_COMEBIN}."
            log_error "${version_output}"
            return 1
        fi
    fi
    if [[ "${version_output}" =~ COMEBin[[:space:]]version:[[:space:]]*([^[:space:]]+) ]]; then
        COMEBIN_VERSION="${BASH_REMATCH[1]}"
    else
        log_error "[COMEBin] Could not parse the version reported by run_comebin.sh."
        log_error "${version_output}"
        return 1
    fi

    [[ -s "${CONTIGS}" ]] && visible_inputs+=("${CONTIGS}")
    if [[ "${COVERAGE_SOURCE}" == external ]]; then
        visible_inputs+=("${ACTIVE_BAMS[@]}" "${ACTIVE_BAM_INDEXES[@]}")
    elif [[ -d "${MAPPING_DIR}" ]]; then
        while IFS= read -r input; do
            [[ -s "${input}" ]] && visible_inputs+=("${input}")
        done < <(find "${MAPPING_DIR}" -maxdepth 1 -type f -name '*_sorted.bam' -print | sort)
    fi

    python_check="$(cat <<'PY_COMEBIN_RUNTIME'
import os
import sys
import torch
import Bio
import click
import hnswlib
import igraph
import leidenalg
import numpy
import pandas
import sklearn
import tensorboard
import yaml
from torch.utils.tensorboard import SummaryWriter

runner = os.path.realpath(sys.argv[1])
sys.path.insert(0, os.path.dirname(runner))
import cluster
import simclr
import train_CLmodel
import utils

torch.tensor([1], device="cpu")
for path in sys.argv[2:]:
    if not os.path.exists(path):
        raise SystemExit("COMEBin input is not visible in its runtime: " + path)
print("\t".join((
    torch.__version__,
    torch.version.cuda or "none",
    "true" if torch.cuda.is_available() else "false",
    str(torch.cuda.device_count()),
)))
PY_COMEBIN_RUNTIME
)"
    if [[ "${EXEC_MODE}" == apptainer ]]; then
        if ! runtime_info="$("${runtime}" exec --cleanenv "${runtime_args[@]}" \
                "${bind_args[@]}" "${SIF_COMEBIN}" \
                /opt/env/bin/python -c "${python_check}" "${wrapper_path}" "${visible_inputs[@]}" 2>&1)"; then
            log_error "[COMEBin] PyTorch/dependency/input preflight failed in ${SIF_COMEBIN}."
            log_error "${runtime_info}"
            if [[ "${torch_cuda_requested}" == true ]]; then
                log_error "COMEBin device '${COMEBIN_DEVICE}' was requested, but the selected runtime does not provide a usable CUDA-enabled PyTorch environment. Use --comebin-device cpu or provide a CUDA-enabled COMEBin image."
            fi
            return 1
        fi
    else
        if ! runtime_info="$(mamba run -n "${ENV_COMEBIN}" \
                python -c "${python_check}" "${wrapper_path}" "${visible_inputs[@]}" 2>&1)"; then
            log_error "[COMEBin] PyTorch/dependency/input preflight failed in ${ENV_COMEBIN}."
            log_error "${runtime_info}"
            if [[ "${torch_cuda_requested}" == true ]]; then
                log_error "COMEBin device '${COMEBIN_DEVICE}' was requested, but the selected runtime does not provide a usable CUDA-enabled PyTorch environment. Use --comebin-device cpu or provide a CUDA-enabled COMEBin image."
            fi
            return 1
        fi
    fi

    runtime_info="${runtime_info##*$'\n'}"
    IFS=$'\t' read -r COMEBIN_PYTORCH_VERSION COMEBIN_PYTORCH_CUDA_BUILD \
        COMEBIN_PYTORCH_CUDA_AVAILABLE COMEBIN_CUDA_DEVICE_COUNT <<< "${runtime_info}"
    if [[ -z "${COMEBIN_PYTORCH_VERSION}" || \
          ( "${COMEBIN_PYTORCH_CUDA_AVAILABLE}" != true && \
            "${COMEBIN_PYTORCH_CUDA_AVAILABLE}" != false ) || \
          ! "${COMEBIN_CUDA_DEVICE_COUNT}" =~ ^[0-9]+$ ]]; then
        log_error "[COMEBin] Could not parse PyTorch runtime inspection output."
        log_error "${runtime_info}"
        return 1
    fi
    if [[ "${torch_cuda_requested}" == true ]]; then
        if [[ "${COMEBIN_PYTORCH_CUDA_BUILD}" == none || \
             "${COMEBIN_PYTORCH_CUDA_AVAILABLE}" != true || \
             ! "${COMEBIN_CUDA_DEVICE_COUNT}" =~ ^[1-9][0-9]*$ ]]; then
            log_error "COMEBin device '${COMEBIN_DEVICE}' was requested, but the selected runtime does not provide a usable CUDA-enabled PyTorch environment. Use --comebin-device cpu or provide a CUDA-enabled COMEBin image."
            return 1
        fi
        if [[ "${COMEBIN_DEVICE}" == cuda:* ]]; then
            device_index="${COMEBIN_DEVICE#cuda:}"
            if ! python3 -c 'import sys; raise SystemExit(int(sys.argv[1]) >= int(sys.argv[2]))' \
                    "${device_index}" "${COMEBIN_CUDA_DEVICE_COUNT}"; then
                log_error "COMEBin device index ${device_index} is out of range; CUDA device count is ${COMEBIN_CUDA_DEVICE_COUNT}."
                return 1
            fi
        fi
    fi

    log_info "COMEBin selected       : true"
    log_info "COMEBin version        : ${COMEBIN_VERSION}"
    log_info "COMEBin device         : ${COMEBIN_DEVICE}"
    log_info "COMEBin seed           : ${COMEBIN_SEED}"
    log_info "PyTorch version        : ${COMEBIN_PYTORCH_VERSION}"
    log_info "PyTorch CUDA build     : ${COMEBIN_PYTORCH_CUDA_BUILD}"
    log_info "CUDA available         : ${COMEBIN_PYTORCH_CUDA_AVAILABLE}"
    log_info "CUDA device count      : ${COMEBIN_CUDA_DEVICE_COUNT}"
    log_info "Apptainer --nv         : ${COMEBIN_APPTAINER_NV}"
    if [[ -s "${CONTIGS}" ]]; then
        log_info "[COMEBin] Assembly is present and readable in the selected runtime."
    else
        log_info "[COMEBin] Assembly visibility check deferred until upstream assembly completes."
    fi
    if (( ${#visible_inputs[@]} == 1 )) && [[ -s "${CONTIGS}" ]]; then
        log_info "[COMEBin] BAM visibility check deferred until mapping completes."
    elif (( ${#visible_inputs[@]} > 1 )); then
        log_info "[COMEBin] Existing BAM inputs are visible in the selected runtime."
    fi
    [[ "${DRY_RUN}" == true ]] && show_comebin_command
    return 0
}

# ── run_mamba_file(step_label, env_name, script_file) ────────────────────────
# Hybrid dispatcher: routes execution through Apptainer or mamba depending on
# EXEC_MODE. Signature is unchanged so all step functions work without edits.
run_mamba_file() {
    local step_label="$1"
    local env_name="$2"
    local script_file="$3"

    CURRENT_COMMAND_SOURCE_FILE="${BASH_SOURCE[1]:-unknown}"
    CURRENT_COMMAND_SOURCE_LINE="${BASH_LINENO[0]:-0}"
    CURRENT_STAGE_COMMAND="bash $(printf '%q' "${script_file}")"

    if [[ "${EXEC_MODE}" == "apptainer" ]]; then
        local sif_path uri
        read -r sif_path uri < <(_env_to_sif "${env_name}")
        local abs_sif
        abs_sif="$(realpath -m "${sif_path}" 2>/dev/null || echo "${sif_path}")"
        CURRENT_STAGE_RUNTIME="apptainer:${abs_sif}"

        log_info "[Step ${step_label}] Engine: Apptainer | Image: ${sif_path}"
        log_info "[Step ${step_label}] Script: ${script_file}"

        ensure_sif_image "${sif_path}" "${uri}" || return 1
        local -a bind_args=()
        build_bind_mounts bind_args

        local -a gpu_args=()
        if [[ "${env_name}" == "${ENV_VAMB}" ]] && _has_gpu; then
            gpu_args=(--nv)
            log_info "[Step ${step_label}] GPU detected — adding --nv flag."
        elif [[ "${env_name}" == "${ENV_COMEBIN}" && \
                ( "${COMEBIN_DEVICE}" == cuda || "${COMEBIN_DEVICE}" == cuda:* ) ]]; then
            gpu_args=(--nv)
            log_info "[Step ${step_label}] COMEBin CUDA requested — adding --nv flag."
        fi

        local runtime="apptainer"
        command -v apptainer &>/dev/null || runtime="singularity"

        if [[ "${DRY_RUN}" == true ]]; then
            printf '[DRY-RUN] %q ' "${runtime}" exec --cleanenv "${gpu_args[@]}" "${bind_args[@]}" "${sif_path}" bash "${script_file}"
            printf '\n'
            echo -e "${YELLOW}[DRY-RUN]${NC} --- script contents ---"
            cat "${script_file}"
            echo -e "${YELLOW}[DRY-RUN]${NC} --- end of script ---"
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
            return 0
        fi

        local had_errexit=0
        local rc=0
        [[ $- == *e* ]] && had_errexit=1

        set +e
        "${runtime}" exec --cleanenv "${gpu_args[@]}" "${bind_args[@]}" \
            "${sif_path}" bash "${script_file}"
        rc=$?
        (( had_errexit )) && set -e

        if (( rc == 0 )); then
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
        fi

        return "${rc}"

    else
        CURRENT_STAGE_RUNTIME="mamba:${env_name}"
        log_info "[Step ${step_label}] Engine: mamba | Env: ${BOLD}${env_name}${NC}"
        log_info "[Step ${step_label}] Script: ${script_file}"
        if [[ "${DRY_RUN}" == true ]]; then
            echo -e "${YELLOW}[DRY-RUN]${NC} mamba run -n ${env_name} bash ${script_file}"
            echo -e "${YELLOW}[DRY-RUN]${NC} --- script contents ---"
            cat "${script_file}"
            echo -e "${YELLOW}[DRY-RUN]${NC} --- end of script ---"
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
            return 0
        fi

        local had_errexit=0
        local rc=0
        [[ $- == *e* ]] && had_errexit=1

        set +e
        mamba run -n "${env_name}" bash "${script_file}"
        rc=$?
        (( had_errexit )) && set -e

        if (( rc == 0 )); then
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
        fi

        return "${rc}"
    fi
}

check_tool() {
    if ! command -v "$1" &>/dev/null; then
        log_error "Required tool not found in PATH: $1"
        return 1
    fi
}

# ── Checkpoint Helpers ────────────────────────────────────────────────────────
CHECKPOINT_DIR=""  # initialized after OUTDIR is created

require_nonempty_file() {
    local path="$1"
    local description="$2"
    if [[ ! -s "${path}" ]]; then
        log_error "[Validation] ${description} is missing or empty: ${path}"
        return 1
    fi
}

require_directory() {
    local path="$1"
    local description="$2"
    if [[ ! -d "${path}" ]]; then
        log_error "[Validation] ${description} directory is missing: ${path}"
        return 1
    fi
}

collect_files_by_suffix() {
    local directory="$1"
    local suffix="$2"
    local output_name="$3"
    # shellcheck disable=SC2178,SC2034
    local -n result_ref="${output_name}"
    result_ref=()
    [[ -d "${directory}" ]] || return 0
    # shellcheck disable=SC2034
    mapfile -d '' -t result_ref < <(
        find "${directory}" -maxdepth 1 -type f -name "*${suffix}" -print0 | sort -z
    )
}

compute_file_fingerprint() {
    local path="$1"
    python3 - "$path" <<'PY'
import hashlib, os, sys
path = sys.argv[1]
st = os.stat(path)
print(f"{st.st_size}:{st.st_mtime_ns}")
PY
}

validate_sample_id() {
    local sample_id="$1"
    if [[ -z "${sample_id}" ]]; then
        log_error "Sample ID is empty."
        return 1
    fi
    if [[ ! "${sample_id}" =~ ^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$ ]]; then
        log_error "Invalid sample ID '${sample_id}'. It must match ^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$ and contain no spaces or reserved characters."
        return 1
    fi
    local lower="${sample_id,,}"
    case "${lower}" in
        na|null|none|true|false|unknown)
            log_error "Sample ID '${sample_id}' is reserved and cannot be used."
            return 1
            ;;
    esac
    return 0
}

discover_paired_reads() {
    local source_dir="$1"
    local out_sample_name="$2"
    local out_r1_name="$3"
    local out_r2_name="$4"
    local -n out_sample_ref="${out_sample_name}"
    local -n out_r1_ref="${out_r1_name}"
    local -n out_r2_ref="${out_r2_name}"
    out_sample_ref=()
    out_r1_ref=()
    out_r2_ref=()
    local -a files=()
    local -A seen_exact=()
    local -A seen_case=()
    local file sample_id r1 r2 lower

    [[ -d "${source_dir}" ]] || {
        log_error "Read directory does not exist: ${source_dir}"
        return 1
    }
    mapfile -d '' -t files < <(find "${source_dir}" -maxdepth 1 -type f -name "*${READ_SUFFIX_R1}" -print0 | LC_ALL=C sort -z)

    for file in "${files[@]}"; do
        if [[ -L "${file}" ]]; then
            log_error "Symbolic links for read files are not supported in this version: ${file}"
            return 1
        fi
        sample_id="$(basename "${file}" "${READ_SUFFIX_R1}")"
        if ! validate_sample_id "${sample_id}"; then
            return 1
        fi
        lower="${sample_id,,}"
        if [[ -n "${seen_exact[${sample_id}]:-}" ]]; then
            log_error "Duplicate sample identifier: ${sample_id}"
            return 1
        fi
        if [[ -n "${seen_case[${lower}]:-}" ]]; then
            log_error "Sample IDs must also be unique when compared case-insensitively: '${sample_id}' conflicts with '${seen_case[${lower}]}'."
            return 1
        fi
        seen_exact["${sample_id}"]=1
        seen_case["${lower}"]="${sample_id}"

        r1="${file}"
        r2="${file/${READ_SUFFIX_R1}/${READ_SUFFIX_R2}}"
        if [[ "${r1}" == "${r2}" ]]; then
            log_error "Read pair resolution failed for sample ${sample_id}: ${r1}"
            return 1
        fi
        if [[ ! -f "${r1}" || ! -s "${r1}" ]]; then
            log_error "R1 read is missing or empty: ${r1}"
            return 1
        fi
        if [[ ! -f "${r2}" || ! -s "${r2}" ]]; then
            log_error "Matching R2 read is missing or empty: ${r2}"
            return 1
        fi
        if [[ -L "${r2}" ]]; then
            log_error "Symbolic links for read files are not supported in this version: ${r2}"
            return 1
        fi
        out_sample_ref+=("${sample_id}")
        out_r1_ref+=("${r1}")
        out_r2_ref+=("${r2}")
    done

    if (( ${#out_sample_ref[@]} == 0 )); then
        log_error "No reads matching *${READ_SUFFIX_R1} found in ${source_dir}."
        return 1
    fi
}

build_sample_manifest_candidate() {
    local source_dir="$1"
    local reads_source="$2"
    local tmp_path="$3"
    local -a sample_ids=() r1_files=() r2_files=()
    discover_paired_reads "${source_dir}" sample_ids r1_files r2_files || return 1
    local sample_id r1 r2 resolved_r1 resolved_r2 size1 size2 fp1 fp2
    : > "${tmp_path}"
    {
        printf '%s\n' "sample_id	reads_layout	reads_source	read1_path	read1_resolved_path	read2_path	read2_resolved_path	read1_size_bytes	read2_size_bytes	read1_fingerprint	read2_fingerprint	fingerprint_method	input_read1_name	input_read2_name"
        for i in "${!sample_ids[@]}"; do
            sample_id="${sample_ids[$i]}"
            r1="${r1_files[$i]}"
            r2="${r2_files[$i]}"
            resolved_r1="$(realpath "${r1}")"
            resolved_r2="$(realpath "${r2}")"
            [[ -n "${resolved_r1}" && -n "${resolved_r2}" ]] || {
                log_error "Resolved read paths are empty for ${sample_id}."
                return 1
            }
            size1="$(stat -c '%s' "${resolved_r1}")"
            size2="$(stat -c '%s' "${resolved_r2}")"
            fp1="$(compute_file_fingerprint "${resolved_r1}")"
            fp2="$(compute_file_fingerprint "${resolved_r2}")"
            printf '%s\tpaired\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tsize-mtime-ns\t%s\t%s\n' \
                "${sample_id}" "${reads_source}" "${r1}" "${resolved_r1}" "${r2}" "${resolved_r2}" "${size1}" "${size2}" "${fp1}" "${fp2}" "$(basename "${r1}")" "$(basename "${r2}")"
        done
    } >> "${tmp_path}"
}

validate_sample_manifest() {
    local manifest_path="$1"
    local expected_source="$2"
    local header expected_line
    expected_line="sample_id	reads_layout	reads_source	read1_path	read1_resolved_path	read2_path	read2_resolved_path	read1_size_bytes	read2_size_bytes	read1_fingerprint	read2_fingerprint	fingerprint_method	input_read1_name	input_read2_name"
    [[ -s "${manifest_path}" ]] || {
        log_error "Sample manifest is missing or empty: ${manifest_path}"
        return 1
    }
    header="$(head -n 1 "${manifest_path}")"
    [[ "${header}" == "${expected_line}" ]] || {
        log_error "Sample manifest header mismatch in ${manifest_path}."
        return 1
    }
    local row expected_rows=0 sample_id reads_layout reads_source read1_path read1_resolved_path read2_path read2_resolved_path fingerprint_method input_read1_name input_read2_name
    local -A seen_paths=() seen_samples=() seen_case=()
    while IFS=$'\t' read -r sample_id reads_layout reads_source read1_path read1_resolved_path read2_path read2_resolved_path _ _ _ _ fingerprint_method input_read1_name input_read2_name; do
        [[ -n "${sample_id}" ]] || { log_error "Empty sample_id in ${manifest_path}"; return 1; }
        if ! validate_sample_id "${sample_id}"; then
            log_error "Invalid sample_id '${sample_id}' in ${manifest_path}."
            return 1
        fi
        [[ "${reads_layout}" == "paired" ]] || { log_error "reads_layout must be paired in ${manifest_path}"; return 1; }
        [[ "${reads_source}" == "${expected_source}" ]] || { log_error "reads_source mismatch in ${manifest_path}: expected ${expected_source}, found ${reads_source}"; return 1; }
        [[ "${fingerprint_method}" == "size-mtime-ns" ]] || { log_error "Unsupported fingerprint_method in ${manifest_path}: ${fingerprint_method}"; return 1; }
        [[ -n "${input_read1_name}" && -n "${input_read2_name}" ]] || { log_error "input names cannot be empty in ${manifest_path}"; return 1; }
        [[ "${read1_path}" == /* && "${read2_path}" == /* ]] || { log_error "Read paths must be absolute in ${manifest_path}"; return 1; }
        [[ "${read1_path}" != "${read2_path}" ]] || { log_error "R1 and R2 paths must differ for sample ${sample_id}."; return 1; }
        [[ -f "${read1_resolved_path}" && -f "${read2_resolved_path}" ]] || { log_error "Resolved read paths must point to regular files for ${sample_id}."; return 1; }
        [[ -n "${seen_paths[${read1_resolved_path}]:-}" ]] && { log_error "Duplicate read1_resolved_path in ${manifest_path}: ${read1_resolved_path}"; return 1; }
        [[ -n "${seen_paths[${read2_resolved_path}]:-}" ]] && { log_error "Duplicate read2_resolved_path in ${manifest_path}: ${read2_resolved_path}"; return 1; }
        seen_paths["${read1_resolved_path}"]=1
        seen_paths["${read2_resolved_path}"]=1
        [[ -n "${seen_samples[${sample_id}]:-}" ]] && { log_error "Duplicate sample_id in ${manifest_path}: ${sample_id}"; return 1; }
        local sample_lower="${sample_id,,}"
        [[ -n "${seen_case[${sample_lower}]:-}" ]] && { log_error "Sample IDs must also be unique when compared case-insensitively: '${sample_id}' conflicts with '${seen_case[${sample_lower}]}'"; return 1; }
        seen_samples["${sample_id}"]=1
        seen_case["${sample_lower}"]="${sample_id}"
        (( expected_rows += 1 ))
    done < <(tail -n +2 "${manifest_path}")
    (( expected_rows > 0 )) || {
        log_error "Sample manifest contains no rows: ${manifest_path}"
        return 1
    }
    return 0
}

publish_sample_manifest() {
    local candidate_path="$1"
    local target_manifest="$2"
    local target_metadata="$3"
    local reads_source="$4"
    validate_sample_manifest "${candidate_path}" "${reads_source}" || return 1
    local dir
    dir="$(dirname "${target_manifest}")"
    mkdir -p "${dir}"
    local tmp_manifest
    tmp_manifest="$(mktemp "${dir}/.$(basename "${target_manifest}").XXXXXX")"
    cp "${candidate_path}" "${tmp_manifest}"
    mv -f "${tmp_manifest}" "${target_manifest}"
    write_sample_manifest_metadata "${target_manifest}" "${target_metadata}" "${reads_source}"
}

write_sample_manifest_metadata() {
    local manifest_path="$1"
    local metadata_path="$2"
    local reads_source="$3"
    local parent_manifest=""
    local parent_fingerprint=""
    local sample_manifest_fingerprint sample_manifest_location_fingerprint created_at
    created_at="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    if [[ "${reads_source}" == "fastp-clean" ]]; then
        parent_manifest="${RAW_SAMPLE_MANIFEST}"
        parent_fingerprint="$(python3 - "$parent_manifest" <<'PY'
import hashlib, pathlib, sys
p = pathlib.Path(sys.argv[1])
if not p.exists():
    print('missing')
    raise SystemExit(0)
text = p.read_text(encoding='utf-8')
# logical fingerprint based on manifest rows excluding paths and metadata fields
lines = [ln for ln in text.splitlines() if ln and not ln.startswith('sample_id\t')]
parts = []
for ln in lines:
    fields = ln.split('\t')
    if len(fields) < 14:
        continue
    sample_id, reads_layout, reads_source, _, _, _, _, _, _, read1_fp, read2_fp, fp_method, _, _ = fields[:14]
    parts.append("\t".join([sample_id, reads_layout, reads_source, read1_fp, read2_fp, fp_method]))
print(hashlib.sha256(('schema_version=1\n' + '\n'.join(sorted(parts)) + '\n').encode('utf-8')).hexdigest())
PY
)"
    else
        parent_manifest="null"
        parent_fingerprint="null"
    fi
    sample_manifest_fingerprint="$(python3 - "$manifest_path" <<'PY'
import hashlib, sys
from pathlib import Path
p = Path(sys.argv[1])
lines = p.read_text(encoding='utf-8').splitlines()
if not lines: raise SystemExit('missing')
header = lines[0]
rows = []
for line in lines[1:]:
    if not line.strip():
        continue
    fields = line.split('\t')
    if len(fields) < 14:
        continue
    sample_id, reads_layout, reads_source, _, _, _, _, _, _, read1_fp, read2_fp, fp_method, _, _ = fields[:14]
    rows.append((sample_id, reads_layout, reads_source, read1_fp, read2_fp, fp_method))
body = '\n'.join('|' .join((sample_id, reads_layout, reads_source, read1_fp, read2_fp, fp_method)) for sample_id, reads_layout, reads_source, read1_fp, read2_fp, fp_method in sorted(rows))
print(hashlib.sha256(("schema_version=1\n" + body + "\n").encode('utf-8')).hexdigest())
PY
)"
    sample_manifest_location_fingerprint="$(python3 - "$manifest_path" <<'PY'
import hashlib, sys
from pathlib import Path
p = Path(sys.argv[1])
lines = p.read_text(encoding='utf-8').splitlines()
if not lines:
    raise SystemExit('missing')
result = []
for line in lines[1:]:
    if not line.strip():
        continue
    fields = line.split('\t')
    if len(fields) < 14:
        continue
    sample_id, _, _, read1_path, read1_resolved_path, read2_path, read2_resolved_path, _, _, _, _, _, input_read1_name, input_read2_name = fields[:14]
    if len(fields) >= 14:
        input_read1_name = fields[12]
        input_read2_name = fields[13]
    result.append('|'.join([sample_id, read1_path, read1_resolved_path, read2_path, read2_resolved_path, input_read1_name, input_read2_name]))
print(hashlib.sha256(('location\n' + '\n'.join(sorted(result)) + '\n').encode('utf-8')).hexdigest())
PY
)"
    python3 - "$manifest_path" "$metadata_path" "$reads_source" "$created_at" "$sample_manifest_fingerprint" "$sample_manifest_location_fingerprint" "$parent_manifest" "$parent_fingerprint" <<'PY'
import json, os, sys
manifest_path, metadata_path, reads_source, created_at, sample_manifest_fingerprint, sample_manifest_location_fingerprint, parent_manifest, parent_fingerprint = sys.argv[1:9]
obj = {
    'schema_version': '1',
    'created_at': created_at,
    'reads_layout': 'paired',
    'reads_source': reads_source,
    'sample_count': sum(1 for line in open(manifest_path, encoding='utf-8') if line.strip() and not line.startswith('sample_id\t')),
    'fingerprint_method': 'size-mtime-ns',
    'sample_manifest_fingerprint': sample_manifest_fingerprint,
    'sample_manifest_location_fingerprint': sample_manifest_location_fingerprint,
    'parent_manifest': parent_manifest if parent_manifest != 'null' else None,
    'parent_manifest_fingerprint': parent_fingerprint if parent_fingerprint != 'null' else None,
    'generator': 'run_metagenomics_pipeline.sh',
    'generator_version': os.environ.get('PIPELINE_VERSION', 'unknown')
}
with open(metadata_path, 'w', encoding='utf-8') as fh:
    json.dump(obj, fh, indent=2, sort_keys=True)
    fh.write('\n')
PY
}

load_sample_manifest() {
    local manifest_path="$1"
    local expected_source="$2"
    local sample_name="$3"
    local r1_name="$4"
    local r2_name="$5"
    local -n sample_ref="${sample_name}"
    local -n r1_ref="${r1_name}"
    local -n r2_ref="${r2_name}"
    sample_ref=()
    r1_ref=()
    r2_ref=()
    local line sample_id reads_layout reads_source read1_path read2_path
    if [[ ! -s "${manifest_path}" ]]; then
        log_error "Sample manifest not found or empty: ${manifest_path}"
        return 1
    fi
    validate_sample_manifest "${manifest_path}" "${expected_source}" || return 1
    while IFS=$'\t' read -r sample_id reads_layout reads_source read1_path _ read2_path _ _ _ _ _ _ _ _; do
        [[ "${sample_id}" == "sample_id" ]] && continue
        [[ -n "${sample_id}" ]] || continue
        if ! validate_sample_id "${sample_id}"; then
            log_error "Manifest contains an invalid sample_id '${sample_id}' in ${manifest_path}."
            return 1
        fi
        sample_ref+=("${sample_id}")
        r1_ref+=("${read1_path}")
        r2_ref+=("${read2_path}")
    done < "${manifest_path}"
    (( ${#sample_ref[@]} > 0 )) || {
        log_error "Sample manifest loaded no samples: ${manifest_path}"
        return 1
    }
}

collect_files_by_pattern() {
    local directory="$1"
    local pattern="$2"
    local output_name="$3"
    # shellcheck disable=SC2178,SC2034
    local -n result_ref="${output_name}"
    result_ref=()
    [[ -d "${directory}" ]] || return 0
    # shellcheck disable=SC2034
    mapfile -d '' -t result_ref < <(
        find "${directory}" -maxdepth 1 -type f -name "${pattern}" -print0 | sort -z
    )
}

require_files_matching() {
    local directory="$1"
    local pattern="$2"
    local description="$3"
    local -a matches=()
    local file

    if [[ ! -d "${directory}" ]]; then
        log_error "[Validation] ${description} directory is missing: ${directory}"
        return 1
    fi
    collect_files_by_pattern "${directory}" "${pattern}" matches
    for file in "${matches[@]}"; do
        [[ -s "${file}" ]] && return 0
    done
    log_error "[Validation] No non-empty ${description} matching '${pattern}' in ${directory}"
    return 1
}

sample_names() {
    printf '%s\n' "${ACTIVE_SAMPLE_IDS[@]}"
}

expected_sample_names() {
    sample_names
}

stage_rank() {
    (( ${#STAGE_DISPLAY_ORDER_MAP[@]} > 0 )) || init_stage_registry
    local cid=""
    cid="$(resolve_stage_id "$1" 2>/dev/null)" || return 1
    local ord="${STAGE_DISPLAY_ORDER_MAP[$cid]:-}"
    [[ -n "${ord}" ]] || return 1
    printf '%s\n' "${ord}"
}

resolve_execution_range() {
    (( ${#STAGE_DISPLAY_ORDER_MAP[@]} > 0 )) || init_stage_registry
    START_FROM_CANONICAL=""
    STOP_AFTER_CANONICAL=""
    START_FROM_ORDER=0
    STOP_AFTER_ORDER=0
    STAGE_RANGE_STATUS=()

    if [[ -n "${START_FROM}" ]]; then
        START_FROM_CANONICAL="$(resolve_stage_id "${START_FROM}")" || return 1
        START_FROM_ORDER="${STAGE_DISPLAY_ORDER_MAP[${START_FROM_CANONICAL}]:-0}"
        if [[ "${START_FROM_ORDER}" -le 0 ]]; then
            log_error "Missing display order for --start-from stage '${START_FROM_CANONICAL}'."
            return 1
        fi
    fi
    if [[ -n "${STOP_AFTER}" ]]; then
        STOP_AFTER_CANONICAL="$(resolve_stage_id "${STOP_AFTER}")" || return 1
        STOP_AFTER_ORDER="${STAGE_DISPLAY_ORDER_MAP[${STOP_AFTER_CANONICAL}]:-0}"
        if [[ "${STOP_AFTER_ORDER}" -le 0 ]]; then
            log_error "Missing display order for --stop-after stage '${STOP_AFTER_CANONICAL}'."
            return 1
        fi
    fi
    if (( START_FROM_ORDER > 0 && STOP_AFTER_ORDER > 0 && START_FROM_ORDER > STOP_AFTER_ORDER )); then
        log_error "Invalid execution range: --start-from '${START_FROM}' (${START_FROM_CANONICAL}, order ${START_FROM_ORDER}) must not come after --stop-after '${STOP_AFTER}' (${STOP_AFTER_CANONICAL}, order ${STOP_AFTER_ORDER})."
        return 1
    fi

    local id ord
    for id in "${STAGE_IDS[@]}"; do
        ord="${STAGE_DISPLAY_ORDER_MAP[$id]:-0}"
        if (( START_FROM_ORDER > 0 && ord < START_FROM_ORDER )); then
            STAGE_RANGE_STATUS["${id}"]="before-start"
        elif (( STOP_AFTER_ORDER > 0 && ord > STOP_AFTER_ORDER )); then
            STAGE_RANGE_STATUS["${id}"]="after-stop"
        else
            STAGE_RANGE_STATUS["${id}"]="in-range"
        fi
    done
    return 0
}

_stage_range_status_into() {
    (( ${#STAGE_DISPLAY_ORDER_MAP[@]} > 0 )) || init_stage_registry
    local _srs_key="$1" _srs_cid=""
    local -n _srs_out="$2"
    _resolve_stage_id_fast "${_srs_key}" _srs_cid || return 1
    if [[ -n "${STAGE_RANGE_STATUS[$_srs_cid]:-}" ]]; then
        _srs_out="${STAGE_RANGE_STATUS[$_srs_cid]}"
        return 0
    fi
    local ord="${STAGE_DISPLAY_ORDER_MAP[$_srs_cid]:-0}"
    local s_ord="${START_FROM_ORDER:-0}" e_ord="${STOP_AFTER_ORDER:-0}"
    if [[ "${s_ord}" == 0 && -n "${START_FROM}" ]]; then
        s_ord="$(stage_rank "${START_FROM}" 2>/dev/null || echo 0)"
    fi
    if [[ "${e_ord}" == 0 && -n "${STOP_AFTER}" ]]; then
        e_ord="$(stage_rank "${STOP_AFTER}" 2>/dev/null || echo 0)"
    fi
    if (( s_ord > 0 && ord < s_ord )); then
        _srs_out="before-start"
    elif (( e_ord > 0 && ord > e_ord )); then
        _srs_out="after-stop"
    else
        _srs_out="in-range"
    fi
}

stage_range_status() {
    local _st=""
    _stage_range_status_into "$1" _st || return 1
    printf '%s\n' "${_st}"
}

stage_in_scope() {
    local _rstatus=""
    _stage_range_status_into "$1" _rstatus || return 1
    [[ "${_rstatus}" == "in-range" ]]
}

stop_after_reached() {
    local target="${STOP_AFTER_CANONICAL:-}"
    if [[ -z "${target}" && -n "${STOP_AFTER}" ]]; then
        _resolve_stage_id_fast "${STOP_AFTER}" target || return 1
    fi
    [[ -n "${target}" ]] || return 1
    local cid=""
    _resolve_stage_id_fast "$1" cid || return 1
    [[ "${cid}" == "${target}" ]]
}

stage_requires_evaluation() {
    local sid="$1"
    if [[ -z "${STAGE_DISPLAY_ORDER_MAP[$sid]:-}" ]]; then
        _resolve_stage_id_fast "$1" sid || return 1
    fi
    local enabled="${STAGE_CONFIGURED_ENABLED[$sid]:-true}"
    local appl="${STAGE_APPLICABILITY[$sid]:-applicable}"
    local rstat="${STAGE_RANGE_STATUS[$sid]:-}"
    if [[ -z "${rstat}" ]]; then
        _stage_range_status_into "${sid}" rstat || rstat="in-range"
    fi
    [[ "${enabled}" == "true" && "${appl}" == "applicable" && "${rstat}" == "in-range" ]]
}

validate_stage_dependencies() {
    local errors=0

    if ! resolve_execution_range; then
        errors=$((errors + 1))
    fi

    if [[ "${errors}" -gt 0 ]]; then
        log_error "Stage configuration is incompatible (${errors} issue(s))."
        return 1
    fi
    return 0
}

append_reads_manifest() {
    local step="$1" i file size mtime
    local -a r1_files=("${ACTIVE_R1_FILES[@]}")
    local -a r2_files=("${ACTIVE_R2_FILES[@]}")

    if [[ "${step}" == 01_fastp ]]; then
        r1_files=()
        r2_files=()
        if [[ "${STAGE_RANGE_STATUS[01_fastp]:-in-range}" != before-start || "${NEEDS_READS:-false}" == true ]] && [[ -n "${RAW_READS_DIR:-}" && -d "${RAW_READS_DIR}" ]]; then
            local raw_r1
            collect_files_by_suffix "${RAW_READS_DIR}" "${READ_SUFFIX_R1}" r1_files
            for raw_r1 in "${r1_files[@]}"; do
                r2_files+=("${raw_r1/${READ_SUFFIX_R1}/${READ_SUFFIX_R2}}")
            done
        fi
    fi
    printf 'active_reads_source=%s\nactive_reads_dir=%s\nr1_suffix=%s\nr2_suffix=%s\n' \
        "${ACTIVE_READS_SOURCE}" "$(realpath -m "${ACTIVE_READS_DIR}")" \
        "${READ_SUFFIX_R1}" "${READ_SUFFIX_R2}"
    printf 'sample_ids=%s\n' "$(IFS=,; echo "${ACTIVE_SAMPLE_IDS[*]}")"
    for i in "${!r1_files[@]}"; do
        for file in "${r1_files[$i]}" "${r2_files[$i]}"; do
            file="$(realpath -m "${file}")"
            size="$(stat -c '%s' "${file}" 2>/dev/null || printf missing)"
            mtime="$(stat -c '%y' "${file}" 2>/dev/null || printf missing)"
            printf 'read_file=%s|%s|%s\n' "${file}" "${size}" "${mtime}"
        done
    done
}

append_assembly_manifest() {
    local size mtime
    [[ "${RUN_MEGAHIT}" == false && "${NEEDS_ASSEMBLY}" == true && \
       -n "${ASSEMBLY_IN}" ]] || return 0
    size="$(stat -c '%s' "${ASSEMBLY_IN}")"
    mtime="$(stat -c '%y' "${ASSEMBLY_IN}")"
    printf 'external_assembly=%s|%s|%s\n' "${ASSEMBLY_IN}" "${size}" "${mtime}"
}

append_file_fingerprint() {
    local label="$1" path="$2" size mtime
    if [[ -f "${path}" ]]; then
        path="$(realpath "${path}")"
        size="$(stat -c '%s' "${path}")"
        mtime="$(stat -c '%y' "${path}")"
        printf '%s=%s|%s|%s\n' "${label}" "${path}" "${size}" "${mtime}"
    elif [[ -d "${path}" ]]; then
        path="$(realpath "${path}")"
        mtime="$(stat -c '%y' "${path}")"
        printf '%s=%s|directory|%s\n' "${label}" "${path}" "${mtime}"
    else
        printf '%s=missing\n' "${label}"
    fi
}

collect_binner_output_files() {
    local method="$1" output_name="$2" source_dir
    local -n output_files="${output_name}"
    output_files=()
    case "${method}" in
        vamb) source_dir="${VAMB_DIR}/vamb_out/bins" ;;
        metabinner) source_dir="${METABINNER_DIR}/metabinner_out/result_bins" ;;
        comebin) source_dir="${COMEBIN_DIR}/comebin_res/comebin_res_bins" ;;
        *) log_error "Unknown binner: ${method}"; return 1 ;;
    esac
    [[ -d "${source_dir}" ]] || return 0
    case "${method}" in
        vamb)
            # shellcheck disable=SC2034
            mapfile -d '' -t output_files < <(
                find "${source_dir}" -mindepth 1 -maxdepth 1 -type f \
                    \( -name '*.fa' -o -name '*.fna' \) -print0 | sort -z
            ) ;;
        metabinner|comebin)
            # shellcheck disable=SC2034
            mapfile -d '' -t output_files < <(
                find "${source_dir}" -mindepth 1 -maxdepth 1 -type f \
                    \( -name '*.fa' -o -name '*.fasta' \) -print0 | sort -z
            ) ;;
    esac
}

validate_bins_dir() {
    local bins_dir="$1" label="${2:-bins}" entry count=0
    local -A seen_names=()
    local -a entries=()
    if [[ ! -d "${bins_dir}" ]]; then
        log_error "[Validation] ${label} directory not found: ${bins_dir}"
        return 1
    fi
    if [[ ( -n "${EXTERNAL_FINAL_BINS_DIR:-}" && "${bins_dir}" == "${EXTERNAL_FINAL_BINS_DIR}" ) || \
          ( -n "${_EXTERNAL_BINS_PINNED_FINAL_DIR:-}" && "${_EXTERNAL_BINS_PINNED_OWNER_PID:-}" == "${BASHPID}" && "${bins_dir}" == "${_EXTERNAL_BINS_PINNED_FINAL_DIR}" ) ]]; then
        validate_external_bins_cache "${bins_dir}" "${label}"
        return $?
    fi
    mapfile -d '' -t entries < <(find "${bins_dir}" -mindepth 1 -maxdepth 1 -print0 | sort -z)
    for entry in "${entries[@]}"; do
        if [[ "$(basename "${entry}")" != *.fa ]]; then
            log_error "[Validation] Unexpected non-bin entry in ${label}: ${entry}"
            return 1
        fi
        if [[ ! -f "${entry}" || ! -s "${entry}" ]]; then
            log_error "[Validation] Missing, broken, or empty bin in ${label}: ${entry}"
            return 1
        fi
        if ! awk '/^>/ { header=1; next } header && /[^[:space:]]/ { sequence=1 } END { exit !(header && sequence) }' "${entry}"; then
            log_error "[Validation] Invalid FASTA bin in ${label}: ${entry}"
            return 1
        fi
        local bin_name
        bin_name="$(basename "${entry}")"
        if [[ -n "${seen_names[$bin_name]:-}" ]]; then
            log_error "[Validation] Duplicate bin name in ${label}: ${bin_name}"
            return 1
        fi
        seen_names["${bin_name}"]=1
        count=$((count + 1))
    done
    if (( count == 0 )); then
        log_error "[Validation] No FASTA bins found in ${label}: ${bins_dir}"
        return 1
    fi
}

normalize_binner_bins() {
    local method="$1" source_dir="$2" destination_dir original stem name relative
    local -a files=()
    local -A seen_names=()
    destination_dir="$(get_binner_bins_dir "${method}")" || return 1
    collect_binner_output_files "${method}" files
    if (( ${#files[@]} == 0 )); then
        log_error "[Binning: ${method}] No final bin FASTA files found in ${source_dir}."
        return 1
    fi
    mkdir -p "${destination_dir}"
    for original in "${files[@]}"; do
        stem="$(basename "${original}")"
        stem="${stem%.*}"
        name="${stem}.fa"
        if [[ -n "${seen_names[$name]:-}" ]]; then
            log_error "[Binning: ${method}] Multiple source files normalize to ${name}."
            return 1
        fi
        seen_names["${name}"]=1
        relative="$(realpath --relative-to="${destination_dir}" "${original}")"
        ln -s -- "${relative}" "${destination_dir}/${name}"
    done
    validate_bins_dir "${destination_dir}" "${method} normalized bins"
}

append_bins_manifest() {
    local bins_dir="$1" bin origin size mtime
    local -a bins=()
    mapfile -d '' -t bins < <(find "${bins_dir}" -mindepth 1 -maxdepth 1 \
        \( -type f -o -type l \) -print0 2>/dev/null | sort -z)
    for bin in "${bins[@]}"; do
        origin="$(realpath "${bin}" 2>/dev/null || printf broken)"
        if [[ -f "${origin}" ]]; then
            size="$(stat -c '%s' "${origin}")"
            mtime="$(stat -c '%y' "${origin}")"
        else
            size=missing
            mtime=missing
        fi
        printf 'bin=%s|%s|%s|%s\n' "$(realpath -m "${bin}")" "${origin}" "${size}" "${mtime}"
    done
}

append_fasta_bins_manifest() {
    local label="$1" bins_dir="$2" bin target size mtime
    local -a bins=()
    mapfile -d '' -t bins < <(find "${bins_dir}" -mindepth 1 -maxdepth 1 \
        \( -type f -o -type l \) -name '*.fa' -print0 2>/dev/null | sort -z)
    for bin in "${bins[@]}"; do
        target="$(realpath "${bin}" 2>/dev/null || printf broken)"
        if [[ -f "${target}" ]]; then
            size="$(stat -c '%s' "${target}")"
            mtime="$(stat -c '%y' "${target}")"
        else
            size=missing
            mtime=missing
        fi
        printf '%s=%s|%s|%s|%s\n' "${label}" "$(realpath -m "${bin}")" \
            "${target}" "${size}" "${mtime}"
    done
}

append_vamb_abundance_manifest() {
    local header
    if [[ -s "${VAMB_ABUNDANCE_TSV}" ]]; then
        IFS= read -r header < "${VAMB_ABUNDANCE_TSV}"
        printf 'abundance_header=%q\n' "${header}"
        python3 - "${VAMB_ABUNDANCE_TSV}" <<'PY_VAMB_MANIFEST'
import json
import sys
with open(sys.argv[1], encoding="utf-8") as stream:
    columns = stream.readline().rstrip("\r\n").split("\t")
print("abundance_samples_json=" + json.dumps(columns[1:], ensure_ascii=True, separators=(",", ":")))
PY_VAMB_MANIFEST
    else
        printf 'abundance_header=missing\n'
        printf 'abundance_samples_json=[]\n'
    fi
}

tsv_value() {
    local value="${1:-}"
    value="${value//$'\t'/_}"
    value="${value//$'\r'/_}"
    value="${value//$'\n'/_}"
    printf '%s' "${value}"
}

inventory_stage_tools() {
    case "$1" in
        01_fastp) printf '%s\n' fastp ;;
        02_megahit) printf '%s\n' megahit ;;
        03_kraken2) printf '%s\n' kraken2 bracken ;;
        04_mapping) printf '%s\n' bowtie2 samtools ;;
        05a_vamb) printf '%s\n' vamb ;;
        05b_metabinner) printf '%s\n' metabinner ;;
        05c_comebin) printf '%s\n' comebin ;;
        06_refinement|07_reassembly) printf '%s\n' metawrap ;;
        08_checkm2) printf '%s\n' checkm2 ;;
        10_gtdbtk) printf '%s\n' gtdbtk ;;
        11_coverm) printf '%s\n' coverm ;;
    esac
}

tool_runtime_spec() {
    local stage="$1" tool="$2"
    case "${stage}:${tool}" in
        01_fastp:fastp) printf '%s\t%s\t%s\t%s\n' "${SIF_FASTP}" "${SIF_FASTP_URI}" fastp "" ;;
        02_megahit:megahit) printf '%s\t%s\t%s\t%s\n' "${SIF_MEGAHIT}" "${SIF_MEGAHIT_URI}" megahit "" ;;
        03_kraken2:kraken2|03_kraken2:bracken) printf '%s\t%s\t%s\t%s\n' "${SIF_KRAKEN2}" "${SIF_KRAKEN2_URI}" "${tool}" "" ;;
        04_mapping:bowtie2|04_mapping:samtools) printf '%s\t%s\t%s\t%s\n' "${SIF_MAPPING}" "${SIF_MAPPING_URI}" "${tool}" "" ;;
        05a_vamb:vamb) printf '%s\t%s\t%s\t%s\n' "${SIF_VAMB}" "${SIF_VAMB_URI}" vamb "${ENV_VAMB}" ;;
        05b_metabinner:metabinner) printf '%s\t%s\t%s\t%s\n' "${SIF_METABINNER}" "${SIF_METABINNER_URI}" metabinner "${ENV_METABINNER}" ;;
        05c_comebin:comebin) printf '%s\t%s\t%s\t%s\n' "${SIF_COMEBIN}" "${SIF_COMEBIN_URI}" run_comebin.sh "${ENV_COMEBIN}" ;;
        06_refinement:metawrap|07_reassembly:metawrap) printf '%s\t%s\t%s\t%s\n' "${SIF_METAWRAP}" "${SIF_METAWRAP_URI}" metawrap "${ENV_METAWRAP}" ;;
        08_checkm2:checkm2) printf '%s\t%s\t%s\t%s\n' "${SIF_CHECKM2}" "${SIF_CHECKM2_URI}" checkm2 "${ENV_CHECKM2}" ;;
        10_gtdbtk:gtdbtk) printf '%s\t%s\t%s\t%s\n' "${SIF_GTDBTK}" "${SIF_GTDBTK_URI}" gtdbtk "${ENV_GTDBTK}" ;;
        11_coverm:coverm) printf '%s\t%s\t%s\t%s\n' "${SIF_COVERM}" "${SIF_COVERM_URI}" coverm "" ;;
    esac
}

tool_version_query() {
    case "$1" in
        fastp) printf '%s\n' '--version' ;;
        megahit|kraken2|bowtie2|samtools|vamb|checkm2|gtdbtk|coverm|Rscript) printf '%s\n' '--version' ;;
        bracken) printf '%s\n' '-v' ;;
        metabinner) printf '%s\n' '--version' ;;
        run_comebin.sh) printf '%s\n' '-V' ;;
        metawrap) printf '%s\n' '--version' ;;
        *) printf '%s\n' '--version' ;;
    esac
}

extract_reported_version() {
    python3 -c '
import re, sys
text = sys.stdin.read()
version = re.search(r"(?<![A-Za-z0-9])v?([0-9]+(?:\.[0-9A-Za-z][0-9A-Za-z+_-]*)+)", text)
print(version.group(1) if version else "unknown")
'
}

mamba_environment_snapshot() {
    python3 - "$1" <<'PY'
import os, sys
root = os.path.join(sys.argv[1], "conda-meta")
rows = []
try:
    for name in os.listdir(root):
        if not name.endswith(".json"):
            continue
        try:
            s = os.stat(os.path.join(root, name))
            rows.append((name.encode().hex(), s.st_size, s.st_mtime_ns, s.st_ctime_ns, s.st_dev, s.st_ino))
        except OSError:
            continue
except OSError:
    pass
for row in sorted(rows):
    print("\t".join(map(str, row)))
PY
}

_read_sif_stat_fields() {
    local target_path="$1"
    local -n _out_size="$2"
    local -n _out_mtime="$3"
    local -n _out_ctime="$4"
    local -n _out_dev="$5"
    local -n _out_ino="$6"
    local raw_stat extra_field=""

    if ! raw_stat="$(python3 -c 'import os,sys; s=os.stat(sys.argv[1]); print(f"{s.st_size}\t{s.st_mtime_ns}\t{s.st_ctime_ns}\t{s.st_dev}\t{s.st_ino}")' "${target_path}" 2>/dev/null)"; then
        log_error "[Lifecycle] Internal identity-resolution error: failed to stat runtime image '${target_path}'."
        exit 3
    fi
    if [[ "${raw_stat}" == *$'\n'* ]] || ! awk -F'\t' 'END { exit !(NR == 1 && NF == 5) }' <<< "${raw_stat}"; then
        log_error "[Lifecycle] Internal identity-resolution error: malformed stat field count for runtime image '${target_path}'."
        exit 3
    fi
    IFS=$'\t' read -r _out_size _out_mtime _out_ctime _out_dev _out_ino extra_field <<< "${raw_stat}"
    if [[ -n "${extra_field}" ]] || \
       [[ ! "${_out_size}" =~ ^[0-9]+$ ]] || \
       [[ ! "${_out_mtime}" =~ ^[0-9]+$ ]] || \
       [[ ! "${_out_ctime}" =~ ^[0-9]+$ ]] || \
       [[ ! "${_out_dev}" =~ ^[0-9]+$ ]] || \
       [[ ! "${_out_ino}" =~ ^[0-9]+$ ]] || \
       [[ "${_out_size}${_out_mtime}${_out_ctime}${_out_dev}${_out_ino}" == *[$'\t\n']* ]]; then
        log_error "[Lifecycle] Internal identity-resolution error: non-integer or delimiter-corrupted stat fields for runtime image '${target_path}'."
        exit 3
    fi
}

runtime_identity_for_tool() {
    local stage="$1" tool="$2" spec sif uri executable env_name query command_used
    local mode="${EXEC_MODE}" runtime_name runtime_uri="not-applicable" runtime_path="unknown"
    local runtime_size="not-applicable" runtime_mtime="not-applicable"
    local method="unknown" fingerprint="unknown" version="unknown" version_source="unknown"
    local status=unknown output="" prefix="" key="" cache_value="" runtime_bin
    local command_presence="command -v \"\$1\" >/dev/null 2>&1"
    spec="$(tool_runtime_spec "${stage}" "${tool}")"
    IFS=$'\t' read -r sif uri executable env_name <<< "${spec}"
    query="$(tool_version_query "${executable}")"
    command_used="${executable} ${query}"
    runtime_name="${env_name:-${CONDA_DEFAULT_ENV:-host}}"

    if [[ "${mode}" == apptainer ]]; then
        runtime_name="${tool}"
        runtime_uri="${uri:-unknown}"
        if [[ ! -f "${sif}" || ! -r "${sif}" || ! -s "${sif}" ]]; then
            status=unavailable
        elif ! runtime_bin="$(command -v apptainer 2>/dev/null || command -v singularity 2>/dev/null)"; then
            status=unavailable
        else
            runtime_path="$(realpath "${sif}")"
            local runtime_ctime="" runtime_device="" runtime_inode=""
            _read_sif_stat_fields "${runtime_path}" runtime_size runtime_mtime runtime_ctime runtime_device runtime_inode
            SIF_OBJECT_CACHE["${runtime_path}"]="${runtime_ctime}"$'\t'"${runtime_device}"$'\t'"${runtime_inode}"
            if [[ -z "${SIF_IDENTITY_CACHE[$runtime_path]:-}" ]]; then
                SIF_IDENTITY_CACHE["${runtime_path}"]="$(sha256sum "${runtime_path}" | awk '{print tolower($1)}')"
            fi
            method=sha256-file
            fingerprint="${SIF_IDENTITY_CACHE[$runtime_path]}"
            key="${mode}|${fingerprint}|${tool}|${command_used}"
            local is_present=false
            if [[ "${tool}" == metabinner || "${tool}" == comebin ]]; then
                if "${runtime_bin}" exec --cleanenv "${runtime_path}" bash -c \
                     "command -v \"${executable}\" >/dev/null 2>&1 || python3 -c \"import ${tool}\" >/dev/null 2>&1"; then
                    is_present=true
                fi
            elif "${runtime_bin}" exec --cleanenv "${runtime_path}" bash -c \
                     "${command_presence}" bash "${executable}"; then
                is_present=true
            fi

            if [[ "${is_present}" != true ]]; then
                status=unavailable
            elif [[ -n "${VERSION_CACHE[$key]:-}" ]]; then
                cache_value="${VERSION_CACHE[$key]}"
            else
                output="$("${runtime_bin}" exec --cleanenv "${runtime_path}" "${executable}" "${query}" 2>&1 || true)"
                version="$(printf '%s' "${output}" | extract_reported_version)"
                version_source="runtime-command"
                if [[ "${version}" == unknown && ( "${tool}" == metabinner || "${tool}" == comebin ) ]]; then
                    local package_names
                    package_names="$([[ "${tool}" == metabinner ]] && printf 'MetaBinner,metabinner' || printf 'COMEBin,comebin')"
                    local const_output
                    const_output="$("${runtime_bin}" exec --cleanenv "${runtime_path}" python3 -c '
import sys
for n in sys.argv[1].split(","):
    try:
        mod = __import__(n)
        v = getattr(mod, "__version__", None) or getattr(mod, "VERSION", None)
        if v:
            print(str(v))
            sys.exit(0)
    except Exception:
        pass
    try:
        import importlib.metadata as m
        v = m.version(n)
        if v:
            print(str(v))
            sys.exit(0)
    except Exception:
        pass
print("unknown")
' "${package_names}" 2>/dev/null || true)"
                    version="$(printf '%s' "${const_output}" | extract_reported_version)"
                    [[ "${version}" != unknown ]] && command_used="python3 -c import ${tool}"
                fi
                if [[ "${version}" == unknown ]]; then
                    version_source="unknown"
                    local label_json
                    label_json="$("${runtime_bin}" inspect --json "${runtime_path}" 2>/dev/null || true)"
                    local label_identity
                    label_identity="$(printf '%s' "${label_json}" | python3 -c '
import json,sys
try:
 d=json.load(sys.stdin)
 labels=d.get("data",{}).get("attributes",{}).get("labels",{})
 v=next((str(labels[k]) for k in ("org.opencontainers.image.version","VERSION","version") if labels.get(k)), "")
 c=next((str(labels[k]) for k in ("org.opencontainers.image.revision","org.opencontainers.image.vcs-ref","VCS_REF","COMMIT","GIT_COMMIT") if labels.get(k)), "")
 print(v + "\timage-label" if v else (c + "\tcommit" if c else "unknown\tunknown"))
except Exception: print("unknown\tunknown")
')"
                    IFS=$'\t' read -r version version_source <<< "${label_identity}"
                    if [[ "${version}" != unknown ]]; then
                        command_used="${runtime_bin} inspect --json"
                    elif [[ "${tool}" == metabinner || "${tool}" == comebin ]]; then
                        local commit_val
                        commit_val="$("${runtime_bin}" exec --cleanenv "${runtime_path}" sh -c 'cat /.commit /commit 2>/dev/null | head -n1' 2>/dev/null || true)"
                        commit_val="$(tr -d " \r\n\t" <<< "${commit_val}")"
                        if [[ -n "${commit_val}" && "${commit_val}" =~ ^[0-9a-fA-F]{7,40}$ ]]; then
                            version="${commit_val}"
                            version_source="commit"
                            command_used="cat /.commit"
                        fi
                    fi
                fi
                [[ "${version}" == unknown ]] && version_source="unknown"
                cache_value="${version}|${version_source}"
                VERSION_CACHE["$key"]="${cache_value}"
            fi
            if [[ "${status}" != unavailable ]]; then
                IFS='|' read -r version version_source <<< "${cache_value}"
                status=available
                [[ "${version}" == unknown ]] && status=unknown
            fi
        fi
    else
        if [[ -n "${env_name}" ]]; then
            runtime_name="${env_name}"
            if ! command -v mamba >/dev/null 2>&1; then
                status=unavailable
            else
                prefix="$(mamba run -n "${env_name}" python -c 'import sys; print(sys.prefix)' 2>/dev/null || true)"
                [[ -n "${prefix}" && -d "${prefix}" ]] || status=unavailable
            fi
        else
            prefix="${CONDA_PREFIX:-}"
            command -v "${executable}" >/dev/null 2>&1 || status=unavailable
        fi
        if [[ "${status}" != unavailable ]]; then
            [[ -z "${prefix}" ]] || runtime_path="$(realpath "${prefix}")"
            if [[ -n "${prefix}" && -d "${prefix}/conda-meta" ]]; then
                if [[ -z "${MAMBA_IDENTITY_CACHE[$runtime_path]:-}" ]]; then
                    MAMBA_IDENTITY_CACHE["${runtime_path}"]="$(python3 - "${runtime_path}" <<'PY'
import hashlib, json, os, sys
root = os.path.join(sys.argv[1], "conda-meta")
rows = []
invalid = False
for name in os.listdir(root):
    if not name.endswith(".json"):
        continue
    try:
        with open(os.path.join(root, name), encoding="utf-8") as stream:
            p = json.load(stream)
        channel = str(p.get("channel") or "")
        if channel and "://" in channel:
            from urllib.parse import urlsplit
            u = urlsplit(channel)
            channel = (u.hostname or "") + u.path.rstrip("/")
        if not channel and p.get("channel_url"):
            from urllib.parse import urlsplit
            u = urlsplit(str(p["channel_url"]))
            channel = (u.hostname or "") + (u.path.rstrip("/").rsplit("/", 1)[-1] if u.path else "")
        channel = channel.split("?", 1)[0].split("#", 1)[0]
        rows.append("\t".join(str(p.get(k) or "") for k in ("name", "version", "build")) + "\t" + channel)
    except (OSError, ValueError, TypeError):
        invalid = True
        continue
payload = ("\n".join(sorted(rows, key=lambda x: x.encode("utf-8"))) + "\n").encode()
print(hashlib.sha256(payload).hexdigest() if rows and not invalid else "unknown")
PY
)"
                fi
                fingerprint="${MAMBA_IDENTITY_CACHE[$runtime_path]}"
                method=conda-meta-v1
                [[ "${fingerprint}" != unknown ]] || method=unknown
                if [[ -z "${MAMBA_OBJECT_CACHE[$runtime_path]:-}" ]]; then
                    MAMBA_OBJECT_CACHE["${runtime_path}"]="$(mamba_environment_snapshot "${runtime_path}")"
                fi
            fi
            if [[ -n "${prefix}" || -z "${env_name}" ]]; then
                key="${mode}|${fingerprint}|${tool}|${command_used}"
                local is_present=false
                if [[ -n "${env_name}" ]]; then
                    if [[ "${tool}" == metabinner || "${tool}" == comebin ]]; then
                        if mamba run -n "${env_name}" bash -c \
                             "command -v \"${executable}\" >/dev/null 2>&1 || python -c \"import ${tool}\" >/dev/null 2>&1"; then
                            is_present=true
                        fi
                    elif mamba run -n "${env_name}" bash -c "${command_presence}" bash "${executable}"; then
                        is_present=true
                    fi
                else
                    local bin_resolved=""
                    if bin_resolved="$(command -v "${executable}" 2>/dev/null)" && [[ -n "${bin_resolved}" && -e "${bin_resolved}" ]]; then
                        is_present=true
                        local bin_stat=""
                        bin_stat="$(python3 -c 'import os,sys; p=os.path.realpath(sys.argv[1]); s=os.stat(p); print(f"{p}\t{s.st_size}\t{s.st_mtime_ns}")' "${bin_resolved}")"
                        BIN_OBJECT_CACHE["${stage}|${tool}"]="${bin_stat}"
                        if [[ "${runtime_path}" == unknown ]]; then
                            IFS=$'\t' read -r runtime_path runtime_size runtime_mtime <<< "${bin_stat}"
                            if [[ "${fingerprint}" == unknown ]]; then
                                fingerprint="$(sha256sum "${runtime_path}" | awk '{print tolower($1)}')"
                                method=sha256-file
                                key="${mode}|${fingerprint}|${tool}|${command_used}"
                            fi
                        fi
                    fi
                fi

                if [[ "${is_present}" != true ]]; then
                    status=unavailable
                elif [[ -n "${VERSION_CACHE[$key]:-}" ]]; then
                    cache_value="${VERSION_CACHE[$key]}"
                else
                    if [[ -n "${env_name}" ]]; then
                        output="$(mamba run -n "${env_name}" "${executable}" "${query}" 2>&1 || true)"
                    else
                        output="$("${executable}" "${query}" 2>&1 || true)"
                    fi
                    version="$(printf '%s' "${output}" | extract_reported_version)"
                    version_source="runtime-command"
                    if [[ "${version}" == unknown && ( "${tool}" == metabinner || "${tool}" == comebin ) ]]; then
                        local package_names
                        package_names="$([[ "${tool}" == metabinner ]] && printf 'MetaBinner,metabinner' || printf 'COMEBin,comebin')"
                        local py_query='
import sys
for n in sys.argv[1].split(","):
    try:
        mod = __import__(n)
        v = getattr(mod, "__version__", None) or getattr(mod, "VERSION", None)
        if v:
            print(str(v))
            sys.exit(0)
    except Exception:
        pass
    try:
        import importlib.metadata as m
        v = m.version(n)
        if v:
            print(str(v))
            sys.exit(0)
    except Exception:
        pass
print("unknown")
'
                        if [[ -n "${env_name}" ]]; then
                            output="$(mamba run -n "${env_name}" python -c "${py_query}" "${package_names}" 2>/dev/null || true)"
                        else
                            output="$(python3 -c "${py_query}" "${package_names}" 2>/dev/null || true)"
                        fi
                        version="$(printf '%s' "${output}" | extract_reported_version)"
                        [[ "${version}" != unknown ]] && command_used="python -c import ${tool}"
                    fi
                    if [[ "${version}" == unknown && ( "${tool}" == metabinner || "${tool}" == comebin ) && -n "${prefix}" ]]; then
                        local commit_val
                        commit_val="$(python3 - "${prefix}" "${tool}" <<'PY_COMMIT'
import glob, json, os, sys
prefix, tool = sys.argv[1], sys.argv[2].lower()
found = ""
for f in glob.glob(os.path.join(prefix, "conda-meta", f"*{tool}*.json")):
    try:
        with open(f, encoding="utf-8") as stream:
            d = json.load(stream)
            c = d.get("commit") or d.get("git_url") or ""
            if c:
                found = str(c).split("#")[-1].split("/")[-1]
                break
    except Exception:
        pass
print(found if len(found) in (7, 40) else "")
PY_COMMIT
)"
                        if [[ -n "${commit_val}" ]]; then
                            version="${commit_val}"
                            version_source="commit"
                            command_used="conda-meta git revision"
                        fi
                    fi
                    [[ "${version}" == unknown ]] && version_source="unknown"
                    cache_value="${version}|${version_source}"
                    VERSION_CACHE["$key"]="${cache_value}"
                fi
                if [[ "${status}" != unavailable ]]; then
                    IFS='|' read -r version version_source <<< "${cache_value}"
                    status=available
                    [[ "${version}" == unknown ]] && status=unknown
                fi
            fi
            [[ "${runtime_path}" == unknown ]] && runtime_path=unknown
        fi
    fi

    if [[ "${status}" == unavailable ]]; then
        version=unavailable
        version_source="unknown"
    fi
    local identity_key="${stage}|${tool}"
    ID_VERSION["${identity_key}"]="$(tsv_value "${version}")"
    ID_VERSION_SOURCE["${identity_key}"]="${version_source}"
    ID_EXECUTION_MODE["${identity_key}"]="${mode}"
    ID_RUNTIME_NAME["${identity_key}"]="$(tsv_value "${runtime_name}")"
    ID_RUNTIME_URI["${identity_key}"]="$(tsv_value "${runtime_uri}")"
    ID_RUNTIME_PATH["${identity_key}"]="$(tsv_value "${runtime_path}")"
    ID_RUNTIME_SIZE["${identity_key}"]="${runtime_size}"
    ID_RUNTIME_MTIME["${identity_key}"]="${runtime_mtime}"
    ID_RUNTIME_METHOD["${identity_key}"]="${method}"
    ID_RUNTIME_FINGERPRINT["${identity_key}"]="${fingerprint}"
    ID_COMMAND["${identity_key}"]="$(tsv_value "${command_used}")"
    ID_STATUS["${identity_key}"]="${status}"
    local _scalar_val
    for _scalar_val in \
        "${ID_VERSION[$identity_key]}" "${ID_VERSION_SOURCE[$identity_key]}" \
        "${ID_EXECUTION_MODE[$identity_key]}" "${ID_RUNTIME_NAME[$identity_key]}" \
        "${ID_RUNTIME_URI[$identity_key]}" "${ID_RUNTIME_PATH[$identity_key]}" \
        "${ID_RUNTIME_SIZE[$identity_key]}" "${ID_RUNTIME_MTIME[$identity_key]}" \
        "${ID_RUNTIME_METHOD[$identity_key]}" "${ID_RUNTIME_FINGERPRINT[$identity_key]}" \
        "${ID_COMMAND[$identity_key]}" "${ID_STATUS[$identity_key]}"; do
        if [[ "${_scalar_val}" == *[$'\t\n']* ]]; then
            log_error "[Lifecycle] Internal identity-resolution error: scalar runtime identity field for ${identity_key} contains a tab or newline."
            exit 3
        fi
    done
}

resolve_tool_identity() {
    runtime_identity_for_tool "$@"
}

database_keyfile_rows() {
    local kind="$1" root="$2" output warning
    output="$(python3 - "${kind}" "${root}" <<'PY'
import os, sys
kind, root = sys.argv[1:]
candidates = {
 "kraken2-bracken": [
  "hash.k2d", "opts.k2d", "taxo.k2d", "seqid2taxid.map",
  "taxonomy/nodes.dmp", "taxonomy/names.dmp", "taxonomy/merged.dmp",
  "taxonomy/delnodes.dmp", "database.kraken",
 ]
}
paths = set(candidates.get(kind, []))
if kind == "kraken2-bracken":
    try:
        paths.update(n for n in os.listdir(root) if n.endswith(".kmer_distrib") or n.endswith(".kraken"))
    except OSError:
        pass
elif kind == "gtdbtk":
    paths.update([
      "VERSION", "release.txt", "gtdbtk.package_version",
      "metadata/metadata.tsv", "metadata/metadata.txt",
      "metadata/genome_metadata.tsv", "metadata/taxonomy.tsv",
      "taxonomy/gtdb_taxonomy.tsv",
    ])
rows = []
present = set()
for rel in paths:
    path = os.path.join(root, rel)
    try:
        st = os.stat(path)
        if os.path.isfile(path):
            rows.append((rel, st.st_size, st.st_mtime_ns))
            present.add(rel)
    except OSError:
        continue
for rel, size, mtime in sorted(rows, key=lambda x: x[0].encode("utf-8")):
    print(f"{rel}\t{size}\t{mtime}")
missing = sorted(set(candidates.get(kind, [])) - present)
if missing:
    print("#WARN\toptional keyfiles omitted: " + ", ".join(missing))
PY
)"
    warning="$(sed -n 's/^#WARN	//p' <<< "${output}")"
    if [[ -n "${warning}" && "${3:-}" != "quiet" ]]; then
        log_warn "[Inventory] ${kind} database: ${warning}." >&2
    fi
    sed '/^#WARN	/d' <<< "${output}"
}

resolve_database_identity() {
    local stage="$1" kind="$2" path="$3"
    local key="${stage}|${kind}" resolved version=unknown version_source=unknown method=unknown fingerprint=unknown
    local size=0 mtime=0 status=unavailable rows="" release_file="" first_row
    if [[ -z "${path}" ]]; then
        ID_DATABASE_PATH["$key"]="not-configured"
        ID_DATABASE_RELEASE["$key"]=unknown
        ID_DATABASE_VERSION_SOURCE["$key"]=unknown
        ID_DATABASE_SIZE["$key"]=not-applicable
        ID_DATABASE_MTIME["$key"]=not-applicable
        ID_DATABASE_METHOD["$key"]=unknown
        ID_DATABASE_FINGERPRINT["$key"]=unknown
        ID_DATABASE_STATUS["$key"]=not-configured
        return 0
    fi
    if [[ ! -e "${path}" ]]; then
        ID_DATABASE_PATH["$key"]="$(tsv_value "$(realpath -m "${path}")")"
        ID_DATABASE_RELEASE["$key"]=unknown
        ID_DATABASE_VERSION_SOURCE["$key"]=unknown
        ID_DATABASE_SIZE["$key"]=not-applicable
        ID_DATABASE_MTIME["$key"]=not-applicable
        ID_DATABASE_METHOD["$key"]=unknown
        ID_DATABASE_FINGERPRINT["$key"]=unknown
        ID_DATABASE_STATUS["$key"]=unavailable
        return 0
    fi
    resolved="$(realpath "${path}")"
    if [[ "${kind}" == checkm2 ]]; then
        method=sha256-file
    else
        method=metadata-keyfiles-v1
    fi
    local cache_key="${kind}|${resolved}|${method}"
    if [[ -n "${DB_IDENTITY_CACHE[$cache_key]:-}" ]]; then
        IFS='|' read -r version version_source size mtime method fingerprint status <<< "${DB_IDENTITY_CACHE[$cache_key]}"
    elif [[ "${kind}" == checkm2 ]]; then
        if [[ -f "${resolved}" && -s "${resolved}" ]]; then
            local stat_fields
            stat_fields="$(python3 -c 'import os,sys; s=os.stat(sys.argv[1]); print(f"{s.st_size}\t{s.st_mtime_ns}")' "${resolved}")"
            DB_SNAPSHOT["$cache_key"]="${stat_fields}"
            IFS=$'\t' read -r size mtime <<< "${stat_fields}"
            fingerprint="$(sha256sum "${resolved}" | awk '{print tolower($1)}')"
            method=sha256-file
            status=available
        else
            size=not-applicable
            mtime=not-applicable
            method=unknown
            fingerprint=unknown
            status=unavailable
        fi
        DB_IDENTITY_CACHE["$cache_key"]="${version}|${version_source}|${size}|${mtime}|${method}|${fingerprint}|${status}"
    elif [[ -d "${resolved}" && ( "${kind}" == kraken2-bracken || "${kind}" == gtdbtk ) ]]; then
        if [[ "${kind}" == kraken2-bracken && ( ! -f "${resolved}/hash.k2d" || ! -f "${resolved}/opts.k2d" || ! -f "${resolved}/taxo.k2d" ) ]]; then
            size=not-applicable
            mtime=not-applicable
            method=unknown
            fingerprint=unknown
            status=invalid
            DB_SNAPSHOT["$cache_key"]=""
            DB_IDENTITY_CACHE["$cache_key"]="${version}|${version_source}|${size}|${mtime}|${method}|${fingerprint}|${status}"
        else
            rows="$(database_keyfile_rows "${kind}" "${resolved}")"
            DB_SNAPSHOT["$cache_key"]="${rows}"
            if [[ -n "${rows}" ]]; then
                size=0
                mtime=0
                while IFS=$'\t' read -r _relative _size _mtime; do
                    size=$((size + _size))
                    (( _mtime > mtime )) && mtime="${_mtime}"
                done <<< "${rows}"
                fingerprint="$(printf '%s\n' "${rows}" | sha256sum | awk '{print tolower($1)}')"
                method=metadata-keyfiles-v1
                status=available
                local metadata_name
                for metadata_name in VERSION release.txt gtdbtk.package_version; do
                    if [[ -f "${resolved}/${metadata_name}" ]]; then
                        release_file="${resolved}/${metadata_name}"
                        break
                    fi
                done
                if [[ -n "${release_file}" ]]; then
                    first_row="$(head -n 1 "${release_file}" | tr -d '\r\n')"
                    if [[ -n "${first_row}" ]]; then
                        version="$(tsv_value "${first_row}")"
                        version_source=metadata
                    fi
                fi
                DB_IDENTITY_CACHE["$cache_key"]="${version}|${version_source}|${size}|${mtime}|${method}|${fingerprint}|${status}"
            else
                status=unknown
                method=unknown
                fingerprint=unknown
                log_warn "[Inventory] No trusted keyfiles found for ${kind} database at ${resolved}."
                DB_IDENTITY_CACHE["$cache_key"]="${version}|${version_source}|${size}|${mtime}|${method}|${fingerprint}|${status}"
            fi
        fi
    else
        size=not-applicable
        mtime=not-applicable
        status=unavailable
        method=unknown
        fingerprint=unknown
        DB_IDENTITY_CACHE["$cache_key"]="${version}|${version_source}|${size}|${mtime}|${method}|${fingerprint}|${status}"
    fi
    ID_DATABASE_PATH["$key"]="$(tsv_value "${resolved}")"
    ID_DATABASE_RELEASE["$key"]="$(tsv_value "${version}")"
    ID_DATABASE_VERSION_SOURCE["$key"]="${version_source}"
    ID_DATABASE_SIZE["$key"]="${size}"
    ID_DATABASE_MTIME["$key"]="${mtime}"
    ID_DATABASE_METHOD["$key"]="${method}"
    ID_DATABASE_FINGERPRINT["$key"]="${fingerprint}"
    ID_DATABASE_STATUS["$key"]="${status}"
}

init_identity_caches() {
    SIF_IDENTITY_CACHE=()
    MAMBA_IDENTITY_CACHE=()
    VERSION_CACHE=()
    DB_IDENTITY_CACHE=()
    DB_SNAPSHOT=()
    VAMB_METADATA_CACHE=()
    VAMB_VERSION=""
    VAMB_INTERNAL_MIN_CONTIG_LEN=""
    VAMB_DEFAULT_THREADS=""
    SIF_OBJECT_CACHE=()
    MAMBA_OBJECT_CACHE=()
    BIN_OBJECT_CACHE=()
    ID_VERSION=()
    ID_VERSION_SOURCE=()
    ID_EXECUTION_MODE=()
    ID_RUNTIME_NAME=()
    ID_RUNTIME_URI=()
    ID_RUNTIME_PATH=()
    ID_RUNTIME_SIZE=()
    ID_RUNTIME_MTIME=()
    ID_RUNTIME_METHOD=()
    ID_RUNTIME_FINGERPRINT=()
    ID_COMMAND=()
    ID_STATUS=()
    ID_DATABASE_RELEASE=()
    ID_DATABASE_VERSION_SOURCE=()
    ID_DATABASE_PATH=()
    ID_DATABASE_SIZE=()
    ID_DATABASE_MTIME=()
    ID_DATABASE_METHOD=()
    ID_DATABASE_FINGERPRINT=()
    ID_DATABASE_STATUS=()
    STAGE_EXTERNAL_STATUS=()
    STAGE_EXTERNAL_METHOD=()
    STAGE_EXTERNAL_FINGERPRINT=()
    STAGE_EXTERNAL_COUNT=()
    STAGE_EXTERNAL_DIAGNOSTIC=()
    STAGE_EXTERNAL_ERROR_MESSAGE=()
}

_set_stage_skipped_identity() {
    local stage="$1" status_val="${2:-not-applicable}" db_kind=""
    STAGE_EXTERNAL_STATUS["${stage}"]="${status_val}"
    STAGE_EXTERNAL_METHOD["${stage}"]=""
    STAGE_EXTERNAL_FINGERPRINT["${stage}"]=""
    STAGE_EXTERNAL_COUNT["${stage}"]=0
    STAGE_EXTERNAL_DIAGNOSTIC["${stage}"]=""
    STAGE_EXTERNAL_ERROR_MESSAGE["${stage}"]=""
    case "${stage}" in
        03_kraken2) db_kind="kraken2-bracken" ;;
        08_checkm2) db_kind="checkm2" ;;
        10_gtdbtk) db_kind="gtdbtk" ;;
        *) db_kind="" ;;
    esac
    if [[ -n "${db_kind}" ]]; then
        ID_DATABASE_STATUS["${stage}|${db_kind}"]="${status_val}"
        ID_DATABASE_PATH["${stage}|${db_kind}"]="${status_val}"
        ID_DATABASE_RELEASE["${stage}|${db_kind}"]="${status_val}"
        ID_DATABASE_VERSION_SOURCE["${stage}|${db_kind}"]="unknown"
        ID_DATABASE_SIZE["${stage}|${db_kind}"]="${status_val}"
        ID_DATABASE_MTIME["${stage}|${db_kind}"]="${status_val}"
        ID_DATABASE_METHOD["${stage}|${db_kind}"]="unknown"
        ID_DATABASE_FINGERPRINT["${stage}|${db_kind}"]="unknown"
    fi
}

resolve_stage_external_identity() {
    local stage="$1"
    local ext_st="" ext_fp="" ext_meth="" ext_cnt="" ext_diag="" ext_msg=""
    resolve_stage_external_input "${stage}" ext_st ext_fp ext_meth ext_cnt ext_diag ext_msg
    STAGE_EXTERNAL_STATUS["${stage}"]="${ext_st}"
    STAGE_EXTERNAL_METHOD["${stage}"]="${ext_meth}"
    STAGE_EXTERNAL_FINGERPRINT["${stage}"]="${ext_fp}"
    STAGE_EXTERNAL_COUNT["${stage}"]="${ext_cnt}"
    STAGE_EXTERNAL_DIAGNOSTIC["${stage}"]="${ext_diag}"
    STAGE_EXTERNAL_ERROR_MESSAGE["${stage}"]="${ext_msg}"
}

resolve_stage_runtime_and_db_identity() {
    local stage="$1" tool
    local -a tools=()
    mapfile -t tools < <(inventory_stage_tools "${stage}")
    for tool in "${tools[@]}"; do
        resolve_tool_identity "${stage}" "${tool}"
    done
    if [[ "${stage}" == 05a_vamb && "${ID_STATUS["05a_vamb|vamb"]:-unavailable}" != unavailable ]]; then
        if ! resolve_vamb_functional_metadata true; then
            ID_STATUS["05a_vamb|vamb"]="unavailable"
        fi
    fi
    case "${stage}" in
        03_kraken2) resolve_database_identity "${stage}" kraken2-bracken "${KRAKEN2_DB}" ;;
        08_checkm2) resolve_database_identity "${stage}" checkm2 "${CHECKM2_DB}" ;;
        10_gtdbtk) resolve_database_identity "${stage}" gtdbtk "${GTDBTK_DATA_PATH}" ;;
    esac
}

resolve_all_current_identities() {
    local stage skip_st=""
    init_identity_caches

    for stage in "${STAGE_IDS[@]}"; do
        if ! stage_requires_evaluation "${stage}"; then
            if [[ "${STAGE_RANGE_STATUS[$stage]:-in-range}" != in-range ]]; then
                skip_st="not-checked"
            else
                skip_st="not-applicable"
            fi
            _set_stage_skipped_identity "${stage}" "${skip_st}"
            continue
        fi
        resolve_stage_runtime_and_db_identity "${stage}"
        resolve_stage_external_identity "${stage}"
    done
}

append_checkpoint_identity() {
    local stage="$1" tool key tools_joined="" source_joined="" mode="" name="" uri=""
    local path="" size="" mtime="" method="" fingerprint="" database_key=""
    local -a tools=()
    mapfile -t tools < <(inventory_stage_tools "${stage}")
    for tool in "${tools[@]}"; do
        key="${stage}|${tool}"
        [[ -n "${ID_STATUS[$key]:-}" ]] || continue
        [[ -n "${tools_joined}" ]] && tools_joined+=","
        [[ -n "${source_joined}" ]] && source_joined+=","
        tools_joined+="${tool}=${ID_VERSION[$key]}"
        source_joined+="${tool}=${ID_VERSION_SOURCE[$key]}"
        mode="${ID_EXECUTION_MODE[$key]}"
        name="${ID_RUNTIME_NAME[$key]}"
        uri="${ID_RUNTIME_URI[$key]}"
        path="${ID_RUNTIME_PATH[$key]}"
        size="${ID_RUNTIME_SIZE[$key]}"
        mtime="${ID_RUNTIME_MTIME[$key]}"
        method="${ID_RUNTIME_METHOD[$key]}"
        fingerprint="${ID_RUNTIME_FINGERPRINT[$key]}"
        printf 'resource_%s_version=%s\nresource_%s_version_source=%s\nresource_%s_runtime_fingerprint_method=%s\nresource_%s_runtime_fingerprint=%s\n' \
            "${tool}" "${ID_VERSION[$key]}" "${tool}" "${ID_VERSION_SOURCE[$key]}" \
            "${tool}" "${method}" "${tool}" "${fingerprint}"
        printf 'resource_%s_command_used=%s\n' "${tool}" "${ID_COMMAND[$key]}"
    done
    [[ -z "${tools_joined}" ]] || printf 'effective_tool_version=%s\ntool_version_source=%s\nexecution_mode=%s\nruntime_name=%s\nruntime_uri=%s\nruntime_path=%s\nruntime_size_bytes=%s\nruntime_mtime_ns=%s\nruntime_fingerprint_method=%s\nruntime_fingerprint=%s\n' \
        "${tools_joined}" "${source_joined}" "${mode}" "${name}" "${uri}" "${path}" "${size}" "${mtime}" "${method}" "${fingerprint}"
    case "${stage}" in
        03_kraken2) database_key="${stage}|kraken2-bracken" ;;
        08_checkm2) database_key="${stage}|checkm2" ;;
        10_gtdbtk) database_key="${stage}|gtdbtk" ;;
    esac
    if [[ -n "${database_key}" && -n "${ID_DATABASE_STATUS[$database_key]:-}" ]]; then
        printf 'database_release_or_version=%s\ndatabase_version_source=%s\ndatabase_path=%s\ndatabase_fingerprint_method=%s\ndatabase_fingerprint=%s\n' \
            "${ID_DATABASE_RELEASE[$database_key]}" "${ID_DATABASE_VERSION_SOURCE[$database_key]}" \
            "${ID_DATABASE_PATH[$database_key]}" "${ID_DATABASE_METHOD[$database_key]}" \
            "${ID_DATABASE_FINGERPRINT[$database_key]}"
    fi
}

build_inventory_rows() {
    local stage tool key role dbkey producer_file producer_version producer_method producer_fingerprint row
    local producer_name producer_uri producer_path producer_size producer_mtime producer_mode producer_command
    local producer_release producer_dbpath producer_dbmethod producer_dbfingerprint producer_dbsize producer_dbmtime
    SOFTWARE_INVENTORY_ROWS=()
    DATABASE_INVENTORY_ROWS=()
    INVENTORY_UNKNOWN_COUNT=0
    INVENTORY_UNAVAILABLE_COUNT=0
    for stage in "${STAGE_IDS[@]}"; do
        if [[ -n "${STAGE_APPLICABILITY[$stage]:-}" ]]; then
            stage_requires_evaluation "${stage}" || continue
        elif ! stage_is_active "${stage}" || ! stage_in_scope "$(get_stage_public_name "${stage}")"; then
            continue
        fi
        case "${STAGE_ACTION[$stage]:-}" in
            run|force|restart|reuse|blocked) role="current-runtime" ;;
            *) continue ;;
        esac
        while IFS= read -r tool; do
            [[ -n "${tool}" ]] || continue
            key="${stage}|${tool}"
            [[ -n "${ID_STATUS[$key]:-}" ]] || continue
            row="$(printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s' \
                "${stage}" "${tool}" "${role}" "${ID_VERSION[$key]}" "${ID_VERSION_SOURCE[$key]}" \
                "${ID_EXECUTION_MODE[$key]}" "${ID_RUNTIME_NAME[$key]}" "${ID_RUNTIME_URI[$key]}" \
                "${ID_RUNTIME_PATH[$key]}" "${ID_RUNTIME_SIZE[$key]}" "${ID_RUNTIME_MTIME[$key]}" \
                "${ID_RUNTIME_METHOD[$key]}" "${ID_RUNTIME_FINGERPRINT[$key]}" "${ID_COMMAND[$key]}")"
            SOFTWARE_INVENTORY_ROWS+=("${row}"$'\t'"${ID_STATUS[$key]}")
            if [[ "${ID_STATUS[$key]}" == unknown ]]; then
                INVENTORY_UNKNOWN_COUNT=$((INVENTORY_UNKNOWN_COUNT + 1))
            elif [[ "${ID_STATUS[$key]}" == unavailable || "${ID_STATUS[$key]}" == not-configured ]]; then
                INVENTORY_UNAVAILABLE_COUNT=$((INVENTORY_UNAVAILABLE_COUNT + 1))
            fi
        done < <(inventory_stage_tools "${stage}")
        if [[ "${STAGE_ACTION[$stage]}" == reuse ]]; then
            producer_file="${CHECKPOINT_DIR}/${stage}.config"
            producer_mode="$(awk -F= '$1=="engine" {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
            [[ "${producer_mode}" == apptainer || "${producer_mode}" == mamba ]] || producer_mode="${EXEC_MODE}"
            producer_name="$(awk -F= '$1=="runtime_name" {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
            producer_uri="$(awk -F= '$1=="runtime_uri" {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
            producer_path="$(awk -F= '$1=="runtime_path" {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
            producer_size="$(awk -F= '$1=="runtime_size_bytes" {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
            producer_mtime="$(awk -F= '$1=="runtime_mtime_ns" {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
            [[ -n "${producer_name}" ]] || producer_name=unknown
            [[ -n "${producer_uri}" ]] || producer_uri=unknown
            [[ -n "${producer_path}" ]] || producer_path=unknown
            [[ -n "${producer_size}" ]] || producer_size=unknown
            [[ -n "${producer_mtime}" ]] || producer_mtime=unknown
            while IFS= read -r tool; do
                [[ -n "${tool}" ]] || continue
                producer_version="$(awk -F= -v key="resource_${tool}_version" '$1==key {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
                producer_method="$(awk -F= -v key="resource_${tool}_runtime_fingerprint_method" '$1==key {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
                producer_fingerprint="$(awk -F= -v key="resource_${tool}_runtime_fingerprint" '$1==key {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
                producer_command="$(awk -F= -v key="resource_${tool}_command_used" '$1==key {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
                [[ -n "${producer_version}" ]] || producer_version=unknown
                [[ -n "${producer_method}" ]] || producer_method=unknown
                [[ -n "${producer_fingerprint}" ]] || producer_fingerprint=unknown
                [[ -n "${producer_command}" ]] || producer_command=unknown
                producer_version="$(tsv_value "${producer_version}")"
                producer_command="$(tsv_value "${producer_command}")"
                SOFTWARE_INVENTORY_ROWS+=("$(printf '%s\t%s\tproducer\t%s\tcheckpoint-manifest\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\treused' \
                    "${stage}" "${tool}" "${producer_version}" "${producer_mode}" \
                    "$(tsv_value "${producer_name}")" "$(tsv_value "${producer_uri}")" "$(tsv_value "${producer_path}")" "${producer_size}" \
                    "${producer_mtime}" "${producer_method}" "${producer_fingerprint}" "${producer_command}")")
                if [[ "${producer_version}" == unknown || "${producer_method}" == unknown || "${producer_fingerprint}" == unknown ]]; then
                    INVENTORY_UNKNOWN_COUNT=$((INVENTORY_UNKNOWN_COUNT + 1))
                fi
            done < <(inventory_stage_tools "${stage}")
        fi
        case "${stage}" in
            03_kraken2) dbkey="${stage}|kraken2-bracken" ;;
            08_checkm2) dbkey="${stage}|checkm2" ;;
            10_gtdbtk) dbkey="${stage}|gtdbtk" ;;
            *) dbkey="" ;;
        esac
        if [[ -n "${dbkey}" && -n "${ID_DATABASE_STATUS[$dbkey]:-}" ]]; then
            DATABASE_INVENTORY_ROWS+=("$(printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s' \
                "${stage}" "${dbkey#*|}" "${role}" "${ID_DATABASE_PATH[$dbkey]}" \
                "${ID_DATABASE_RELEASE[$dbkey]}" "${ID_DATABASE_VERSION_SOURCE[$dbkey]}" \
                "${ID_DATABASE_SIZE[$dbkey]}" "${ID_DATABASE_MTIME[$dbkey]}" \
                "${ID_DATABASE_METHOD[$dbkey]}" "${ID_DATABASE_FINGERPRINT[$dbkey]}" \
                "${ID_DATABASE_STATUS[$dbkey]}")")
            if [[ "${ID_DATABASE_STATUS[$dbkey]}" == unknown ]]; then
                INVENTORY_UNKNOWN_COUNT=$((INVENTORY_UNKNOWN_COUNT + 1))
            elif [[ "${ID_DATABASE_STATUS[$dbkey]}" == unavailable || "${ID_DATABASE_STATUS[$dbkey]}" == not-configured || "${ID_DATABASE_STATUS[$dbkey]}" == invalid ]]; then
                INVENTORY_UNAVAILABLE_COUNT=$((INVENTORY_UNAVAILABLE_COUNT + 1))
            fi
            if [[ "${STAGE_ACTION[$stage]}" == reuse ]]; then
                producer_file="${CHECKPOINT_DIR}/${stage}.config"
                producer_release="$(awk -F= '$1=="database_release_or_version" {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
                producer_dbpath="$(awk -F= '$1=="database_path" {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
                producer_dbmethod="$(awk -F= '$1=="database_fingerprint_method" {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
                producer_dbfingerprint="$(awk -F= '$1=="database_fingerprint" {sub(/^[^=]*=/,""); print; exit}' "${producer_file}" 2>/dev/null)"
                [[ -n "${producer_release}" ]] || producer_release=unknown
                [[ -n "${producer_dbpath}" ]] || producer_dbpath=unknown
                [[ -n "${producer_dbmethod}" ]] || producer_dbmethod=unknown
                [[ -n "${producer_dbfingerprint}" ]] || producer_dbfingerprint=unknown
                producer_release="$(tsv_value "${producer_release}")"
                producer_dbpath="$(tsv_value "${producer_dbpath}")"
                producer_dbsize=unknown
                producer_dbmtime=unknown
                DATABASE_INVENTORY_ROWS+=("$(printf '%s\t%s\tproducer\t%s\t%s\tcheckpoint-manifest\t%s\t%s\t%s\t%s\treused' \
                    "${stage}" "${dbkey#*|}" "${producer_dbpath}" "${producer_release}" \
                    "${producer_dbsize}" "${producer_dbmtime}" "${producer_dbmethod}" "${producer_dbfingerprint}")")
                if [[ "${producer_release}" == unknown || "${producer_dbmethod}" == unknown || "${producer_dbfingerprint}" == unknown ]]; then
                    INVENTORY_UNKNOWN_COUNT=$((INVENTORY_UNKNOWN_COUNT + 1))
                fi
            fi
        fi
    done
}

validate_current_identity_plan() {
    local stage tool key dbkey check_runtime_db=true
    for stage in "${STAGE_IDS[@]}"; do
        if [[ -z "${STAGE_APPLICABILITY[$stage]:-}" ]]; then
            log_error "[Lifecycle] Stage applicability missing for ${stage} during identity validation."
            exit 3
        fi
        if ! stage_requires_evaluation "${stage}"; then
            if [[ "${STAGE_RANGE_STATUS[$stage]:-in-range}" != in-range ]]; then
                if [[ "${STAGE_EXTERNAL_STATUS[$stage]:-}" != not-checked && "${STAGE_EXTERNAL_STATUS[$stage]:-}" != not-applicable ]]; then
                    log_error "[Lifecycle] Out-of-range stage ${stage} has unexpected external-input status '${STAGE_EXTERNAL_STATUS[$stage]:-}'."
                    exit 3
                fi
            elif [[ "${STAGE_EXTERNAL_STATUS[$stage]:-}" != not-applicable ]]; then
                log_error "[Lifecycle] Non-applicable/disabled stage ${stage} has unexpected external-input status '${STAGE_EXTERNAL_STATUS[$stage]:-}'."
                exit 3
            fi
            continue
        fi
        if [[ -z "${STAGE_EXTERNAL_STATUS[$stage]:-}" ]]; then
            log_error "[Lifecycle] External-input status missing for applicable stage ${stage}."
            exit 3
        fi
        if [[ "${STAGE_EXTERNAL_STATUS[$stage]}" == resolved && -z "${STAGE_EXTERNAL_FINGERPRINT[$stage]:-}" ]]; then
            log_error "[Lifecycle] External-input fingerprint empty despite resolved status for stage ${stage}."
            exit 3
        fi
        check_runtime_db=true
        if [[ "${STAGE_ACTION[$stage]:-}" == blocked && "${STAGE_RUNTIME_STATUS[$stage]:-not-checked}" == not-checked ]]; then
            check_runtime_db=false
        fi
        if [[ "${check_runtime_db}" == true ]]; then
            while IFS= read -r tool; do
                [[ -n "${tool}" ]] || continue
                key="${stage}|${tool}"
                if [[ -z "${ID_STATUS[$key]:-}" ]]; then
                    log_error "[Lifecycle] Required tool identity registry unexpectedly empty for ${key}."
                    exit 3
                fi
            done < <(inventory_stage_tools "${stage}")
            case "${stage}" in
                03_kraken2) dbkey="${stage}|kraken2-bracken" ;;
                08_checkm2) dbkey="${stage}|checkm2" ;;
                10_gtdbtk) dbkey="${stage}|gtdbtk" ;;
                *) dbkey="" ;;
            esac
            if [[ -n "${dbkey}" && -z "${ID_DATABASE_STATUS[$dbkey]:-}" ]]; then
                log_error "[Lifecycle] Required database identity registry unexpectedly empty for ${dbkey}."
                exit 3
            fi
        fi
    done
    return 0
}

software_inventory_header() {
    printf 'stage_id\ttool\trole\tversion\tversion_source\texecution_mode\truntime_name\truntime_uri\truntime_path\truntime_size_bytes\truntime_mtime_ns\truntime_fingerprint_method\truntime_fingerprint\tcommand_used\tstatus\n'
}

database_inventory_header() {
    printf 'stage_id\tdatabase\trole\tpath\trelease_or_version\tversion_source\tsize_bytes\tmtime_ns\tfingerprint_method\tfingerprint\tstatus\n'
}

validate_inventory_file() {
    local file="$1" kind="$2" header expected
    if [[ "${kind}" == software ]]; then
        expected="$(software_inventory_header)"
        awk -F'\t' 'NR>1 && NF!=15 {exit 1}' "${file}" || return 1
        awk -F'\t' 'NR>1 && ($3 !~ /^(producer|current-runtime)$/ || $5 !~ /^(runtime-command|checkpoint-manifest|image-label|commit|unknown)$/ || $6 !~ /^(apptainer|mamba)$/ || $12 !~ /^(sha256-file|conda-meta-v1|unknown)$/ || $15 !~ /^(available|unknown|unavailable|not-configured|not-applicable|reused)$/) {exit 1}' "${file}" || return 1
        awk -F'\t' 'NR>1 {k=$1 FS $2 FS $3; if(seen[k]++) exit 1}' "${file}" || return 1
    else
        expected="$(database_inventory_header)"
        awk -F'\t' 'NR>1 && NF!=11 {exit 1}' "${file}" || return 1
        awk -F'\t' 'NR>1 && ($2 !~ /^(kraken2-bracken|checkm2|gtdbtk)$/ || $3 !~ /^(producer|current-runtime)$/ || $6 !~ /^(metadata|checkpoint-manifest|unknown)$/ || $9 !~ /^(sha256-file|metadata-keyfiles-v1|unknown)$/ || $11 !~ /^(available|unknown|unavailable|not-configured|not-applicable|invalid|reused)$/) {exit 1}' "${file}" || return 1
        awk -F'\t' 'NR>1 {k=$1 FS $2 FS $3; if(seen[k]++) exit 1}' "${file}" || return 1
    fi
    IFS= read -r header < "${file}"
    [[ "${header}" == "${expected%$'\n'}" ]]
}

publish_inventory_generation() {
    local logs root build previous public target temp outdir_abs
    logs="$(realpath -m "${LOGS_DIR}")"
    outdir_abs="$(realpath -m "${OUTDIR}")"
    [[ "${logs}" == "${outdir_abs}/logs" || "${logs}" == "${outdir_abs}/logs/"* ]] || {
        log_error "Inventory logs path resolves outside OUTDIR: ${logs}"
        return 1
    }
    root="$(realpath -m "${logs}/inventory")"
    [[ "${root}" == "${logs}/inventory" || "${root}" == "${logs}/inventory/"* || \
       "${root}" == "${logs}/"* ]] || {
        log_error "Inventory directory resolves outside logs: ${root}"
        return 1
    }
    build="${root}/.build.$$"
    previous="${root}/.previous.$$"
    if [[ "${DRY_RUN}" == true ]]; then
        log_info "Software inventory      : ${logs}/software_versions.tsv (would write)"
        log_info "Database inventory      : ${logs}/database_versions.tsv (would write)"
        log_info "Software entries        : ${#SOFTWARE_INVENTORY_ROWS[@]}"
        log_info "Database entries        : ${#DATABASE_INVENTORY_ROWS[@]}"
        log_info "Unknown identities      : ${INVENTORY_UNKNOWN_COUNT}"
        log_info "Unavailable resources   : ${INVENTORY_UNAVAILABLE_COUNT}"
        local _inv_row
        for _inv_row in "${SOFTWARE_INVENTORY_ROWS[@]}"; do
            log_info "  [Software] ${_inv_row}"
        done
        for _inv_row in "${DATABASE_INVENTORY_ROWS[@]}"; do
            log_info "  [Database] ${_inv_row}"
        done
        return 0
    fi
    mkdir -p "${root}"
    [[ ! -e "${build}" && ! -e "${previous}" ]] || {
        log_error "Inventory generation path already exists for PID $$."
        return 1
    }
    mkdir "${build}"
    {
        software_inventory_header
        (( ${#SOFTWARE_INVENTORY_ROWS[@]} == 0 )) || printf '%s\n' "${SOFTWARE_INVENTORY_ROWS[@]}"
    } > "${build}/software_versions.tsv"
    {
        database_inventory_header
        (( ${#DATABASE_INVENTORY_ROWS[@]} == 0 )) || printf '%s\n' "${DATABASE_INVENTORY_ROWS[@]}"
    } > "${build}/database_versions.tsv"
    if ! validate_inventory_file "${build}/software_versions.tsv" software || \
       ! validate_inventory_file "${build}/database_versions.tsv" database; then
        rm -rf -- "${build}"
        log_error "Refusing to publish an invalid inventory generation."
        return 1
    fi
    if [[ -e "${root}/current" ]]; then
        mv -- "${root}/current" "${previous}" || return 1
    fi
    if ! mv -- "${build}" "${root}/current"; then
        [[ -e "${previous}" ]] && mv -- "${previous}" "${root}/current"
        return 1
    fi
    for public in software_versions.tsv database_versions.tsv; do
        target="inventory/current/${public}"
        temp="${logs}/.${public}.$$"
        rm -f -- "${temp}"
        ln -s "${target}" "${temp}" || {
            [[ -e "${previous}" ]] && { rm -rf -- "${root}/current"; mv -- "${previous}" "${root}/current"; }
            return 1
        }
        mv -Tf -- "${temp}" "${logs}/${public}" || {
            rm -f -- "${temp}"
            [[ -e "${previous}" ]] && { rm -rf -- "${root}/current"; mv -- "${previous}" "${root}/current"; }
            return 1
        }
        [[ "$(realpath -m "${logs}/${public}")" == "${root}/current/${public}" ]] || {
            log_error "Public inventory link escapes logs directory: ${logs}/${public}"
            return 1
        }
    done
    if ! validate_inventory_file "${root}/current/software_versions.tsv" software || \
       ! validate_inventory_file "${root}/current/database_versions.tsv" database; then
        log_error "Post-publication validation failed for inventory generation."
        if [[ -e "${previous}" ]]; then
            rm -rf -- "${root}/current"
            mv -- "${previous}" "${root}/current"
            for public in software_versions.tsv database_versions.tsv; do
                target="inventory/current/${public}"
                temp="${logs}/.${public}.$$"
                rm -f -- "${temp}"
                ln -s "${target}" "${temp}" && mv -Tf -- "${temp}" "${logs}/${public}" || true
            done
        fi
        return 1
    fi
    [[ -e "${previous}" ]] && rm -rf -- "${previous}"
    log_info "Software inventory      : ${logs}/software_versions.tsv"
    log_info "Database inventory      : ${logs}/database_versions.tsv"
    log_info "Software entries        : ${#SOFTWARE_INVENTORY_ROWS[@]}"
    log_info "Database entries        : ${#DATABASE_INVENTORY_ROWS[@]}"
    log_info "Unknown identities      : ${INVENTORY_UNKNOWN_COUNT}"
    log_info "Unavailable resources   : ${INVENTORY_UNAVAILABLE_COUNT}"
}

assert_runtime_identity_frozen() {
    local stage="$1" tool spec sif uri executable env_name path stat_fields size mtime object key bin_resolved cur_bin_stat
    local -a tools=()
    mapfile -t tools < <(inventory_stage_tools "${stage}")
    for tool in "${tools[@]}"; do
        key="${stage}|${tool}"
        if [[ -z "${ID_STATUS[$key]:-}" ]]; then
            log_error "[Lifecycle] Missing runtime identity registry entry for ${key}."
            exit 3
        fi
        [[ "${ID_STATUS[$key]}" == unavailable ]] && {
            log_error "[Precondition:runtime-unavailable] Runtime for ${stage}/${tool} is unavailable."
            return 1
        }
        spec="$(tool_runtime_spec "${stage}" "${tool}")"
        IFS=$'\t' read -r sif uri executable env_name <<< "${spec}"
        if [[ "${EXEC_MODE}" == mamba ]]; then
            if [[ -n "${BIN_OBJECT_CACHE[$key]:-}" ]]; then
                if ! bin_resolved="$(command -v "${executable}" 2>/dev/null)" || [[ -z "${bin_resolved}" || ! -e "${bin_resolved}" ]]; then
                    log_error "[Precondition:runtime-changed] Direct executable '${executable}' disappeared after planning for ${stage}/${tool}."
                    return 1
                fi
                cur_bin_stat="$(python3 -c 'import os,sys; p=os.path.realpath(sys.argv[1]); s=os.stat(p); print(f"{p}\t{s.st_size}\t{s.st_mtime_ns}")' "${bin_resolved}")"
                if [[ "${cur_bin_stat}" != "${BIN_OBJECT_CACHE[$key]}" ]]; then
                    log_error "[Precondition:runtime-changed] Direct executable '${executable}' changed after the plan was frozen for ${stage}/${tool}."
                    return 1
                fi
            fi
            path="${ID_RUNTIME_PATH[$key]:-unknown}"
            [[ "${path}" == unknown ]] && continue
            if [[ -n "${MAMBA_OBJECT_CACHE[$path]:-}" ]]; then
                [[ -d "${path}" ]] || {
                    log_error "[Precondition:runtime-changed] Mamba runtime prefix disappeared after planning for ${stage}/${tool}."
                    return 1
                }
                object="$(mamba_environment_snapshot "${path}")"
                if [[ "${object}" != "${MAMBA_OBJECT_CACHE[$path]:-}" ]]; then
                    log_error "[Precondition:runtime-changed] Mamba environment changed after the plan was frozen for ${stage}/${tool}."
                    return 1
                fi
            elif [[ ! -e "${path}" ]]; then
                log_error "[Precondition:runtime-changed] Runtime path disappeared after planning for ${stage}/${tool}: ${path}"
                return 1
            fi
            continue
        fi
        [[ -f "${sif}" && -r "${sif}" && -s "${sif}" ]] || {
            log_error "[Precondition:runtime-changed] Runtime image became unavailable after planning for ${stage}/${tool}."
            return 1
        }
        path="$(realpath "${sif}")"
        local ctime="" dev="" ino=""
        _read_sif_stat_fields "${path}" size mtime ctime dev ino
        object="${ctime}"$'\t'"${dev}"$'\t'"${ino}"
        if [[ "${path}" != "${ID_RUNTIME_PATH[$key]}" || \
              "${size}" != "${ID_RUNTIME_SIZE[$key]}" || \
              "${mtime}" != "${ID_RUNTIME_MTIME[$key]}" || \
              "${object}" != "${SIF_OBJECT_CACHE[$path]:-}" ]]; then
            log_error "[Precondition:runtime-changed] Runtime image identity changed after the plan was frozen for ${stage}/${tool}; refusing to replan."
            return 1
        fi
    done
}

assert_database_identity_frozen() {
    local stage="$1" kind="" path="" key="" resolved="" cache_key="" snapshot="" current=""
    case "${stage}" in
        03_kraken2) kind=kraken2-bracken; path="${KRAKEN2_DB}" ;;
        08_checkm2) kind=checkm2; path="${CHECKM2_DB}" ;;
        10_gtdbtk) kind=gtdbtk; path="${GTDBTK_DATA_PATH}" ;;
        *) return 0 ;;
    esac
    key="${stage}|${kind}"
    if [[ -z "${ID_DATABASE_STATUS[$key]:-}" ]]; then
        log_error "[Lifecycle] Missing database identity registry entry for ${key}."
        exit 3
    fi
    if [[ "${ID_DATABASE_STATUS[$key]}" != available && "${ID_DATABASE_STATUS[$key]}" != unknown ]]; then
        log_error "[Precondition:database-unavailable] Database for ${stage} has non-executable status '${ID_DATABASE_STATUS[$key]}'."
        return 1
    fi
    [[ -n "${path}" && -e "${path}" ]] || {
        log_error "[Precondition:database-changed] Database became unavailable after planning for ${stage}."
        return 1
    }
    resolved="$(realpath "${path}")"
    [[ "${resolved}" == "${ID_DATABASE_PATH[$key]}" ]] || {
        log_error "[Precondition:database-changed] Database path changed after the plan was frozen for ${stage}."
        return 1
    }
    case "${kind}" in
        kraken2-bracken)
            if [[ ! -d "${resolved}" || ! -f "${resolved}/hash.k2d" || ! -f "${resolved}/opts.k2d" || ! -f "${resolved}/taxo.k2d" ]]; then
                log_error "[Precondition:database-changed] Kraken2 database minimum structure became invalid after planning for ${stage}."
                return 1
            fi ;;
        checkm2)
            if [[ ! -f "${resolved}" || ! -s "${resolved}" ]]; then
                log_error "[Precondition:database-changed] CheckM2 database file became invalid or empty after planning for ${stage}."
                return 1
            fi ;;
        gtdbtk)
            if [[ ! -d "${resolved}" ]]; then
                log_error "[Precondition:database-changed] GTDB-Tk database directory disappeared after planning for ${stage}."
                return 1
            fi ;;
    esac
    cache_key="${kind}|${resolved}|${ID_DATABASE_METHOD[$key]:-unknown}"
    snapshot="${DB_SNAPSHOT[$cache_key]:-}"
    if [[ "${kind}" == checkm2 ]]; then
        current="$(python3 -c 'import os,sys; s=os.stat(sys.argv[1]); print(f"{s.st_size}\t{s.st_mtime_ns}")' "${resolved}")"
    elif [[ -d "${resolved}" ]]; then
        current="$(database_keyfile_rows "${kind}" "${resolved}" quiet)"
    fi
    if [[ "${current}" != "${snapshot}" ]]; then
        log_error "[Precondition:database-changed] Database identity changed after the plan was frozen for ${stage}; refusing to replan."
        return 1
    fi
}

checkpoint_config_manifest() {
    local step="$1"
    {
        printf 'step=%s\nengine=%s\n' "${step}" "${EXEC_MODE}"
        printf 'threads_requested=%s\nthreads_effective=%s\nthreads_source=%s\n' \
            "${THREADS_REQUESTED:-}" "${THREADS_EFFECTIVE:-}" "${THREADS_SOURCE:-}"
        printf 'memory_requested=%s\nmemory_effective=%s\nmemory_source=%s\n' \
            "${MEMORY_REQUESTED:-}" "${MEMORY_EFFECTIVE:-}" "${MEMORY_SOURCE:-}"
        printf 'external_input_status=%s\nexternal_input_method=%s\nexternal_input_fingerprint=%s\nexternal_input_member_count=%s\n' \
            "${STAGE_EXTERNAL_STATUS[$step]:-unknown}" "${STAGE_EXTERNAL_METHOD[$step]:-}" \
            "${STAGE_EXTERNAL_FINGERPRINT[$step]:-}" "${STAGE_EXTERNAL_COUNT[$step]:-0}"
        append_checkpoint_identity "${step}"
        case "${step}" in
            01_fastp|02_megahit|03_kraken2|04_mapping|07_reassembly|11_coverm)
                append_reads_manifest "${step}" ;;
        esac
        case "${step}" in
            04_mapping|05a_vamb|05b_metabinner|05c_comebin)
                append_assembly_manifest ;;
        esac
        case "${step}" in
            01_fastp)
                printf 'enabled=%s\nthreads=%s\nparams=-5 20 -3 20 -r 20 -M 20 -e 20 -n 50\nimage=%s\n' \
                    "${RUN_FASTP}" "${THREADS}" "${SIF_FASTP_URI}" ;;
            02_megahit)
                printf 'threads=%s\nmemory=%s\nmin_contig_len=%s\nimage=%s\n' \
                    "${THREADS}" "${MEMORY}" "${MIN_CONTIG_LEN}" "${SIF_MEGAHIT_URI}" ;;
            03_kraken2)
                printf 'db=%s\nthreads=%s\nread_len=%s\ntax_level=%s\nthreshold=%s\nimage=%s\n' \
                    "$(realpath -m "${KRAKEN2_DB}")" "${THREADS}" "${BRACKEN_READ_LEN}" \
                    "${BRACKEN_TAX_LEVEL}" "${BRACKEN_THRESHOLD}" "${SIF_KRAKEN2_URI}" ;;
            04_mapping)
                printf 'enabled=%s\ncontigs=%s\nthreads=%s\nimage=%s\n' \
                    "${RUN_MAPPING}" "${CONTIGS}" "${THREADS}" "${SIF_MAPPING_URI}"
                append_file_fingerprint contigs "${CONTIGS}" ;;
            05a_vamb)
                # Functional configuration and upstream product identities
                printf 'coverage_source=%s\ncontigs=%s\ndepth=%s\nabundance_tsv=%s\noutput_dir=%s\nfinal_bins=%s\n' \
                    "${COVERAGE_SOURCE}" \
                    "${CONTIGS}" "${DEPTH_FILE}" "${VAMB_ABUNDANCE_TSV}" \
                    "${VAMB_DIR}/vamb_out/bins" "$(realpath -m "${VAMB_FINAL_BINS_DIR}")"
                printf 'vamb_binsplit_separator=%q\nbinsplitting=%s\n' \
                    "${VAMB_BINSPLIT_SEPARATOR}" \
                    "$([[ -n "${VAMB_BINSPLIT_SEPARATOR}" ]] && printf enabled || printf disabled)"
                printf 'vamb_minfasta=%s\nvamb_minfasta_meaning=minimum_bin_fasta_size_bp\n' \
                    "${VAMB_MINFASTA}"
                printf 'vamb_internal_min_contig_len=%s\nvamb_internal_min_contig_parameter=default_-m\n' \
                    "${VAMB_INTERNAL_MIN_CONTIG_LEN}"
                printf 'vamb_cuda=false\nvamb_norefcheck=false\nvamb_seed=unset\n'
                printf 'vamb_parameters=bin_default,--minfasta=%s; no_explicit_-m_or_-p; no_cuda; no_seed\n' \
                    "${VAMB_MINFASTA}"
                # Operational/diagnostic metadata (recorded for provenance; excluded from functional compatibility)
                printf 'vamb_default_threads=%s\n' "${VAMB_DEFAULT_THREADS}"
                printf 'vamb_version=%s\nvamb_runtime=%s\nimage_uri=%s\n' \
                    "${VAMB_VERSION}" "${EXEC_MODE}" "${SIF_VAMB_URI}"
                if [[ "${EXEC_MODE}" != apptainer ]]; then
                    printf 'mamba_environment=%s\n' "${ENV_VAMB}"
                fi
                append_file_fingerprint contigs "${CONTIGS}"
                append_file_fingerprint depth "${DEPTH_FILE}"
                append_file_fingerprint abundance_tsv "${VAMB_ABUNDANCE_TSV}"
                append_vamb_abundance_manifest
                append_assembly_manifest
                append_bins_manifest "${VAMB_FINAL_BINS_DIR}" ;;
            05b_metabinner)
                printf 'coverage_source=%s\ncontigs=%s\ndepth=%s\noutput_dir=%s\nfinal_bins=%s\nthreads=%s\nmin_contig_len=%s\nscripts=%s\nrunner=%s\nimage=%s\n' \
                    "${COVERAGE_SOURCE}" "${CONTIGS}" "${DEPTH_FILE}" "${METABINNER_DIR}/metabinner_out" "${METABINNER_FINAL_BINS_DIR}" \
                    "${THREADS}" "${MIN_CONTIG_LEN}" "${METABINNER_SCRIPTS_DIR}" "${METABINNER_RUNNER}" "${SIF_METABINNER_URI}"
                append_file_fingerprint contigs "${CONTIGS}"
                append_file_fingerprint depth "${DEPTH_FILE}"
                append_assembly_manifest
                append_bins_manifest "${METABINNER_FINAL_BINS_DIR}" ;;
            05c_comebin)
                local comebin_bam_dir="${BAM_DIR_ACTIVE}"
                local comebin_output_dir
                comebin_output_dir="$(realpath -m "${COMEBIN_DIR}")"
                [[ "${COVERAGE_SOURCE}" == external ]] && comebin_bam_dir="${COMEBIN_DIR}/external_bams"
                [[ -n "${COMEBIN_BAM_DIR}" ]] && comebin_bam_dir="${COMEBIN_BAM_DIR}"
                [[ -n "${comebin_bam_dir}" ]] && \
                    comebin_bam_dir="$(realpath -m "${comebin_bam_dir}")"
                # Functional configuration and upstream product identities
                printf 'coverage_source=%s\ncontigs=%s\nbam_dir=%s\noutput_dir=%s\nfinal_bins=%s\n' \
                    "${COVERAGE_SOURCE}" "${CONTIGS}" "${comebin_bam_dir}" "${comebin_output_dir}/comebin_res/comebin_res_bins" \
                    "${COMEBIN_FINAL_BINS_DIR}"
                printf 'comebin_device=%s\ncomebin_seed=%s\nthreads=%s\n' \
                    "${COMEBIN_DEVICE}" "${COMEBIN_SEED}" "${THREADS}"
                printf 'comebin_parameters=%q\n' \
                    "-a ${CONTIGS} -o ${comebin_output_dir} -p ${comebin_bam_dir} -s ${COMEBIN_SEED} -t ${THREADS} -d ${COMEBIN_DEVICE}; wrapper defaults: -n 6 -w same_as_-t -m 100 -E 1e-5 -l 0.07_if_N50_gt_10000_else_0.15 -e 2048 -c 2048 -b 1024"
                # Diagnostic execution metadata (populated post-plan only when executing; authoritative runtime identity is in resource_comebin_*)
                printf 'comebin_version=%s\nruntime=%s\nimage_uri=%s\n' \
                    "${COMEBIN_VERSION}" "${EXEC_MODE}" "${SIF_COMEBIN_URI}"
                printf 'pytorch_version=%s\npytorch_cuda_build=%s\npytorch_cuda_available=%s\ncuda_device_count=%s\n' \
                    "${COMEBIN_PYTORCH_VERSION}" "${COMEBIN_PYTORCH_CUDA_BUILD}" \
                    "${COMEBIN_PYTORCH_CUDA_AVAILABLE}" "${COMEBIN_CUDA_DEVICE_COUNT}"
                if [[ "${EXEC_MODE}" != apptainer ]]; then
                    printf 'mamba_environment=%s\n' "${ENV_COMEBIN}"
                fi
                append_file_fingerprint contigs "${CONTIGS}"
                append_assembly_manifest
                if [[ "${COVERAGE_SOURCE}" == external ]]; then
                    local coverage_index
                    for (( coverage_index=0; coverage_index<${#ACTIVE_BAMS[@]}; coverage_index++ )); do
                        printf 'external_bam_sample=%s\n' "${ACTIVE_BAM_SAMPLE_IDS[$coverage_index]}"
                        append_file_fingerprint external_bam "${ACTIVE_BAMS[$coverage_index]}"
                        append_file_fingerprint external_bam_index "${ACTIVE_BAM_INDEXES[$coverage_index]}"
                    done
                else
                    local bam
                    while IFS= read -r bam; do
                        append_file_fingerprint mapping "${bam}"
                        if [[ -f "${bam}.bai" ]]; then
                            append_file_fingerprint mapping_index "${bam}.bai"
                        elif [[ -f "${bam}.csi" ]]; then
                            append_file_fingerprint mapping_index "${bam}.csi"
                        fi
                    done \
                        < <(find "${MAPPING_DIR}" -maxdepth 1 -type f -name '*_sorted.bam' -print | sort)
                fi
                append_bins_manifest "${COMEBIN_FINAL_BINS_DIR}" ;;
            06_refinement)
                printf 'refinement_mode=%s\nrefinement_effective=%s\nselected_binners=%s\nthreads=%s\ncompleteness=%s\ncontamination=%s\nimage=%s\n' \
                    "${REFINEMENT_MODE}" "${RUN_REFINEMENT_EFFECTIVE}" "${SELECTED_BINNERS_CANONICAL:-${SELECTED_BINNERS}}" "${THREADS}" "${METAWRAP_COMPLETENESS}" \
                    "${METAWRAP_CONTAMINATION}" "${SIF_METAWRAP_URI}"
                local method bins_dir
                for method in "${SELECTED_BINNER_ARRAY[@]}"; do
                    bins_dir="$(get_binner_bins_dir "${method}")"
                    printf 'input_binner=%s\n' "${method}"
                    append_bins_manifest "${bins_dir}"
                done
                append_bins_manifest "${REFINED_BINS_DIR}" ;;
            07_reassembly)
                local _ckpt_bins_for_reassembly="${BINS_FOR_REASSEMBLY}"
                if [[ "${BINS_SOURCE_RESOLVED}" == external && -n "${EXTERNAL_FINAL_BINS_DIR:-}" ]]; then
                    _ckpt_bins_for_reassembly="${EXTERNAL_FINAL_BINS_DIR}"
                fi
                printf 'enabled=%s\nbins_for_reassembly=%s\nbins_for_qc=%s\nthreads=%s\nmemory=%s\nimage=%s\n' \
                    "${RUN_REASSEMBLY}" "${_ckpt_bins_for_reassembly}" "${BINS_FOR_QC}" "${THREADS}" "${MEMORY}" "${SIF_METAWRAP_URI}"
                printf 'temporary_reads_strategy=%s\ntemporary_reads_strategy_version=%s\n' \
                    "${REASSEMBLY_TEMP_READS_STRATEGY}" "${REASSEMBLY_TEMP_READS_STRATEGY_VERSION}"
                printf 'temporary_reads_validation=%s\ntemporary_reads_validation_version=%s\n' \
                    "${REASSEMBLY_TEMP_READS_VALIDATION}" "${REASSEMBLY_TEMP_READS_VALIDATION_VERSION}"
                printf 'active_sample_manifest_fingerprint=%s\n' \
                    "$(sha256sum "${SAMPLE_MANIFEST_ACTIVE:-${FASTP_CLEAN_SAMPLE_MANIFEST:-${RAW_SAMPLE_MANIFEST}}}" 2>/dev/null | awk '{print $1}')"
                printf 'active_sample_ids=%s\n' "${ACTIVE_SAMPLE_IDS[*]:-}"
                local _src_r1_count=0 _src_r1_bytes=0 _src_r2_count=0 _src_r2_bytes=0 _rsf
                for _rsf in "${ACTIVE_R1_FILES[@]}"; do
                    _src_r1_count=$(( _src_r1_count + 1 ))
                    _src_r1_bytes=$(( _src_r1_bytes + $(stat -c '%s' -- "${_rsf}" 2>/dev/null || echo 0) ))
                done
                for _rsf in "${ACTIVE_R2_FILES[@]}"; do
                    _src_r2_count=$(( _src_r2_count + 1 ))
                    _src_r2_bytes=$(( _src_r2_bytes + $(stat -c '%s' -- "${_rsf}" 2>/dev/null || echo 0) ))
                done
                printf 'source_read_pair_count=%s\nread1_total_size_bytes=%s\nread2_total_size_bytes=%s\n' \
                    "${_src_r1_count}" "${_src_r1_bytes}" "${_src_r2_bytes}"
                if [[ "${BINS_SOURCE_RESOLVED}" != external ]]; then
                    append_bins_manifest "${BINS_FOR_REASSEMBLY}"
                fi ;;
            08_checkm2)
                local _ckpt_bins_for_qc=""
                if [[ "${BINS_SOURCE_RESOLVED}" == external && -n "${EXTERNAL_FINAL_BINS_DIR:-}" && "${RUN_REASSEMBLY:-false}" != true ]]; then
                    if [[ "${BINS_FOR_QC}" == "${EXTERNAL_FINAL_BINS_DIR}" || \
                          ( -n "${_EXTERNAL_BINS_PINNED_FINAL_DIR:-}" && "${BINS_FOR_QC}" == "${_EXTERNAL_BINS_PINNED_FINAL_DIR}" ) || \
                          ( -n "${EXTERNAL_BINS_GENERATIONS_DIR:-}" && "${BINS_FOR_QC}" == "${EXTERNAL_BINS_GENERATIONS_DIR}/"*"/final_bins" ) ]]; then
                        _ckpt_bins_for_qc="${EXTERNAL_FINAL_BINS_DIR}"
                    fi
                fi
                if [[ -z "${_ckpt_bins_for_qc}" ]]; then
                    _ckpt_bins_for_qc="$(realpath -m "${BINS_FOR_QC}")"
                fi
                printf 'selected_binners=%s\nrefinement_mode=%s\nrefinement_effective=%s\nbins_source_requested=%s\nbins_source_resolved=%s\nbins=%s\ndb=%s\nthreads=%s\nimage=%s\n' \
                    "${SELECTED_BINNERS_CANONICAL:-${SELECTED_BINNERS}}" "${REFINEMENT_MODE}" "${RUN_REFINEMENT_EFFECTIVE}" \
                    "${BINS_SOURCE}" "${BINS_SOURCE_RESOLVED}" "${_ckpt_bins_for_qc}" \
                    "$(realpath -m "${CHECKM2_DB}")" "${THREADS}" "${SIF_CHECKM2_URI}"
                if [[ "${BINS_SOURCE_RESOLVED}" != external ]]; then
                    append_bins_manifest "${BINS_FOR_QC}"
                fi ;;
            09_filter_mags)
                printf 'enabled=%s\nmin_completeness=%s\nmax_contamination=%s\ncomparison_completeness=>=\ncomparison_contamination=<=\n' \
                    "${RUN_MAG_FILTERING}" "${MIN_COMPLETENESS}" "${MAX_CONTAMINATION}"
                printf 'checkm2_report_fingerprint=%s\ninput_bins_fingerprint=%s\nretained_mags_fingerprint=%s\nfilter_manifest_fingerprint=%s\n' \
                    "$(sha256sum "${CHECKM2_DIR}/quality_report.tsv" 2>/dev/null | awk '{print $1}')" \
                    "$(append_fasta_bins_manifest input_bin "${BINS_FOR_QC}" | sha256sum | awk '{print $1}')" \
                    "$(append_fasta_bins_manifest retained_mag "${MAGS_DIR}" | sha256sum | awk '{print $1}')" \
                    "$(sha256sum "${MAG_FILTER_MANIFEST}" 2>/dev/null | awk '{print $1}')" ;;
            10_gtdbtk)
                printf 'enabled=%s\nmags=%s\ndata=%s\nthreads=%s\nimage=%s\n' \
                    "${RUN_GTDBTK}" "${HQ_BINS_DIR}" "${GTDBTK_DATA_PATH}" "${THREADS}" "${SIF_GTDBTK_URI}" ;;
            11_coverm)
                printf 'enabled=%s\nmags=%s\nmethods=%s\nmin_covered_fraction=%s\nthreads=%s\nimage=%s\n' \
                    "${RUN_COVERM}" "${HQ_BINS_DIR}" "${COVERM_METHODS}" "${COVERM_MIN_COVERED_FRACTION}" "${THREADS}" "${SIF_COVERM_URI}" ;;
            12a_taxonomy_summary)
                printf 'schema_version=1\n'
                printf 'generator_version=%s\n' "$(sha256sum "${SUMMARY_GENERATOR}" 2>/dev/null | awk '{print $1}')"
                printf 'sample_manifest_fingerprint=%s\n' "$(sha256sum "${SAMPLE_MANIFEST_ACTIVE:-${FASTP_CLEAN_SAMPLE_MANIFEST:-${RAW_SAMPLE_MANIFEST}}}" 2>/dev/null | awk '{print $1}')"
                printf 'kraken2_enabled=%s\n' "${RUN_KRAKEN2}"
                printf 'bracken_enabled=%s\n' "${RUN_BRACKEN:-true}"
                printf 'bracken_read_len=%s\n' "${BRACKEN_READ_LEN}"
                printf 'bracken_tax_level=%s\n' "${BRACKEN_TAX_LEVEL}"
                printf 'bracken_threshold=%s\n' "${BRACKEN_THRESHOLD}"
                if [[ "${RUN_KRAKEN2}" == true ]]; then
                    local sample
                    for sample in "${ACTIVE_SAMPLE_IDS[@]}"; do
                        append_file_fingerprint "kraken_report_${sample}" "${KRAKEN2_DIR}/kraken_report_${sample}.txt"
                        if [[ "${RUN_BRACKEN:-true}" == true ]]; then
                            append_file_fingerprint "bracken_${sample}" "${KRAKEN2_DIR}/bracken_${sample}.txt"
                        fi
                    done
                fi ;;
            12b_mag_summary)
                printf 'schema_version=1\n'
                printf 'generator_version=%s\n' "$(sha256sum "${SUMMARY_GENERATOR}" 2>/dev/null | awk '{print $1}')"
                printf 'checkm2_enabled=%s\n' "${RUN_CHECKM2}"
                printf 'filtering_enabled=%s\n' "${RUN_MAG_FILTERING}"
                printf 'gtdbtk_enabled=%s\n' "${RUN_GTDBTK}"
                printf 'coverm_enabled=%s\n' "${RUN_COVERM}"
                printf 'min_completeness=%s\nmax_contamination=%s\n' "${MIN_COMPLETENESS}" "${MAX_CONTAMINATION}"
                printf 'coverm_methods=%s\n' "${COVERM_METHODS}"
                if [[ "${RUN_CHECKM2}" == true ]]; then
                    append_file_fingerprint checkm2_report "${CHECKM2_DIR}/quality_report.tsv"
                fi
                if [[ "${RUN_MAG_FILTERING}" == true ]]; then
                    append_file_fingerprint mag_filter_manifest "${MAG_FILTER_MANIFEST}"
                    append_fasta_bins_manifest retained_mag "${MAGS_DIR}"
                fi
                if [[ "${RUN_GTDBTK}" == true ]]; then
                    append_file_fingerprint gtdbtk_bac "${GTDBTK_DIR}/gtdbtk.bac120.summary.tsv"
                    append_file_fingerprint gtdbtk_ar "${GTDBTK_DIR}/gtdbtk.ar53.summary.tsv"
                fi
                if [[ "${RUN_COVERM}" == true ]]; then
                    local sample
                    for sample in "${ACTIVE_SAMPLE_IDS[@]}"; do
                        append_file_fingerprint "coverm_abundance_${sample}" "${ABUNDANCE_DIR}/abundance_${sample}.tsv"
                    done
                    printf 'sample_manifest_fingerprint=%s\n' "$(sha256sum "${SAMPLE_MANIFEST_ACTIVE:-${FASTP_CLEAN_SAMPLE_MANIFEST:-${RAW_SAMPLE_MANIFEST}}}" 2>/dev/null | awk '{print $1}')"
                fi ;;
            12c_run_overview)
                # Decision 5 (F-03): Include only stable functional inputs consumed by
                # step_12c_run_overview / generate_pipeline_summaries.py:run_overview.
                # Mutable per-run bookkeeping (resume_plan.tsv, run_status.tsv) and regenerated
                # diagnostic inventories (software_versions.tsv, database_versions.tsv) are excluded.
                printf 'schema_version=1\n'
                printf 'generator_version=%s\n' "$(sha256sum "${SUMMARY_GENERATOR}" 2>/dev/null | awk '{print $1}')"
                printf 'pipeline_version=%s\n' "${PIPELINE_VERSION}"
                printf 'profile=%s\nthreads=%s\n' "${REQUESTED_PROFILE:-custom}" "${THREADS}"
                printf 'min_completeness=%s\nmax_contamination=%s\n' "${MIN_COMPLETENESS}" "${MAX_CONTAMINATION}"
                printf 'comebin_device=%s\nrefinement_mode=%s\nreassembly_enabled=%s\n' \
                    "${COMEBIN_DEVICE:-cpu}" "${REFINEMENT_MODE:-auto}" "${RUN_REASSEMBLY}"
                printf 'reads_source=%s\nassembly_source=%s\nbins_source_resolved=%s\n' \
                    "${ACTIVE_READS_SOURCE:-raw}" \
                    "$([[ -n "${ASSEMBLY_IN}" ]] && echo external || echo megahit)" \
                    "${BINS_SOURCE_RESOLVED:-}"
                printf 'sample_manifest_fingerprint=%s\n' \
                    "$(sha256sum "${SAMPLE_MANIFEST_ACTIVE:-${FASTP_CLEAN_SAMPLE_MANIFEST:-${RAW_SAMPLE_MANIFEST}}}" 2>/dev/null | awk '{print $1}')"
                if [[ -n "${CONTIGS:-}" && -s "${CONTIGS}" ]]; then
                    append_file_fingerprint assembly "${CONTIGS}"
                fi
                local _tax_stat="not-applicable" _mag_stat="not-applicable"
                [[ -s "${SUMMARY_DIR}/taxonomy_summary.tsv" ]] && _tax_stat="available"
                [[ -s "${SUMMARY_DIR}/mag_summary.tsv" ]] && _mag_stat="available"
                printf 'taxonomy_summary_status=%s\nmag_summary_status=%s\n' "${_tax_stat}" "${_mag_stat}"
                if [[ "${_tax_stat}" == available ]]; then
                    append_file_fingerprint taxonomy_summary "${SUMMARY_DIR}/taxonomy_summary.tsv"
                fi
                if [[ "${_mag_stat}" == available ]]; then
                    append_file_fingerprint mag_summary "${SUMMARY_DIR}/mag_summary.tsv"
                fi ;;
        esac
    }
}

_resolve_validation_sample_names() {
    local step="$1" _out_var="$2"
    local -n _out_samples="${_out_var}"
    _out_samples=()

    local -a _raw_samples=()
    local _s=""
    mapfile -t _raw_samples < <(expected_sample_names)
    for _s in "${_raw_samples[@]}"; do
        [[ -n "${_s}" ]] && _out_samples+=("${_s}")
    done
    if [[ ${#_out_samples[@]} -eq 0 && ${#ACTIVE_SAMPLE_IDS[@]} -gt 0 ]]; then
        _out_samples=("${ACTIVE_SAMPLE_IDS[@]}")
    fi
    if [[ ${#_out_samples[@]} -eq 0 && -s "${FASTP_CLEAN_SAMPLE_MANIFEST:-}" ]]; then
        local -a _m_r1=() _m_r2=()
        load_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" _out_samples _m_r1 _m_r2 >/dev/null 2>&1 || _out_samples=()
    fi
    if [[ ${#_out_samples[@]} -eq 0 && -s "${EXTERNAL_CLEAN_SAMPLE_MANIFEST:-}" ]]; then
        local -a _e_r1=() _e_r2=()
        load_sample_manifest "${EXTERNAL_CLEAN_SAMPLE_MANIFEST}" "external-clean" _out_samples _e_r1 _e_r2 >/dev/null 2>&1 || _out_samples=()
    fi
    if [[ ${#_out_samples[@]} -eq 0 && -s "${RAW_SAMPLE_MANIFEST:-}" ]]; then
        local -a _r_r1=() _r_r2=()
        load_sample_manifest "${RAW_SAMPLE_MANIFEST}" "raw" _out_samples _r_r1 _r_r2 >/dev/null 2>&1 || _out_samples=()
    fi
    if [[ ${#_out_samples[@]} -eq 0 && -s "${CHECKPOINT_DIR}/${step}.config" ]]; then
        local _csv_ids=""
        _csv_ids="$(awk -F= '$1=="sample_ids" {sub(/^[^=]*=/,""); print; exit}' "${CHECKPOINT_DIR}/${step}.config" 2>/dev/null || true)"
        if [[ -n "${_csv_ids}" ]]; then
            IFS=',' read -r -a _out_samples <<< "${_csv_ids}"
        fi
    fi
}

_invoke_product_validator() {
    local product_type="$1" path="$2" label="${3:-$1}"
    local helper="${PIPELINE_SCRIPTS_DIR:-}/execution_plan.py"
    if [[ ! -f "${helper}" ]]; then
        log_error "[Validation] Canonical execution_plan validator missing: ${helper}"
        PIPELINE_TERMINATION_RECORDED=true
        exit 3
    fi
    if ! command -v python3 >/dev/null 2>&1; then
        log_error "[Validation] python3 is required for ${label} validation."
        PIPELINE_TERMINATION_RECORDED=true
        exit 3
    fi
    local err_msg="" rc=0
    if err_msg="$(PYTHONDONTWRITEBYTECODE=1 python3 "${helper}" validate-product --type="${product_type}" --path="${path}" 2>&1 >/dev/null)"; then
        return 0
    else
        rc=$?
    fi
    if (( rc == 3 )); then
        log_error "[Validation] Internal validator failure for ${label} (${path}): ${err_msg:-exit 3}"
        PIPELINE_TERMINATION_RECORDED=true
        exit 3
    fi
    if [[ -n "${err_msg}" ]]; then
        log_error "[Validation] ${label} failed ${product_type} validation (${path}): ${err_msg}"
    else
        log_error "[Validation] ${label} is missing or invalid (${product_type}): ${path}"
    fi
    return 1
}

validate_fastq_file() {
    local path="$1" label="${2:-FASTQ file}"
    _invoke_product_validator "fastq" "${path}" "${label}"
}

validate_fasta_file() {
    local path="$1" label="${2:-FASTA file}"
    require_nonempty_file "${path}" "${label}" || return 1
    if ! awk '
        {
            sub(/\r$/, "", $0)
            if ($0 ~ /^[[:space:]]*$/) next
            if ($0 ~ /^>/) {
                if ($0 !~ /^>[^[:space:]]/) exit 1
                if (in_hdr && seq_for_hdr == 0) exit 1
                headers++
                in_hdr = 1
                seq_for_hdr = 0
                next
            }
            if (!in_hdr) exit 1
            if ($0 !~ /^[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+$/) exit 1
            seq_for_hdr = 1
            seqs++
        }
        END {
            if (headers < 1 || seqs < 1 || (in_hdr && seq_for_hdr == 0)) exit 1
        }
    ' "${path}"; then
        log_error "[Validation] ${label} is not a valid non-empty FASTA: ${path}"
        return 1
    fi
}

_validate_bins_dir_fastas() {
    local dir="$1" label="$2"
    validate_bins_dir "${dir}" "${label}" || return 1
    local f="" count=0
    while IFS= read -r -d '' f; do
        count=$((count + 1))
        validate_fasta_file "${f}" "${label} ($(basename "${f}"))" || return 1
    done < <(find -L "${dir}" -maxdepth 1 -type f \( -name '*.fa' -o -name '*.fna' -o -name '*.fasta' \) -print0 | sort -z)
    (( count > 0 ))
}

validate_kraken_output_tsv() {
    local path="$1" label="${2:-Kraken2 output}"
    _invoke_product_validator "kraken-output" "${path}" "${label}"
}

validate_kraken_report_tsv() {
    local path="$1" label="${2:-Kraken2 report}"
    _invoke_product_validator "kraken-report" "${path}" "${label}"
}

validate_bracken_tsv() {
    local path="$1" label="${2:-Bracken output}"
    _invoke_product_validator "bracken" "${path}" "${label}"
}

validate_jgi_depth_tsv() {
    local path="$1" label="${2:-JGI depth matrix}"
    _invoke_product_validator "jgi-depth" "${path}" "${label}"
}

validate_checkm2_tsv() {
    local path="$1" label="${2:-CheckM2 quality report}"
    require_nonempty_file "${path}" "${label}" || return 1
    if ! awk -F'\t' '
        NR == 1 {
            sub(/\r$/, "", $0)
            hdr_nf = NF
            for (i = 1; i <= NF; i++) {
                if ($i == "Name") name_col = i
                else if ($i == "Completeness") comp_col = i
                else if ($i == "Contamination") cont_col = i
            }
            if (hdr_nf < 3 || !name_col || !comp_col || !cont_col) exit 1
            next
        }
        {
            sub(/\r$/, "", $0)
            if ($0 ~ /^[[:space:]]*$/) next
            if (NF != hdr_nf || $name_col == "") exit 1
            if ($comp_col !~ /^[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?$/) exit 1
            if ($cont_col !~ /^[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?$/) exit 1
            rows++
        }
        END { if (rows < 1) exit 1 }
    ' "${path}"; then
        log_error "[Validation] ${label} has invalid or truncated TSV structure: ${path}"
        return 1
    fi
}

validate_mag_filter_manifest_tsv() {
    local path="$1" label="${2:-MAG filtering manifest}"
    require_nonempty_file "${path}" "${label}" || return 1
    if ! awk -F'\t' '
        NR == 1 {
            sub(/\r$/, "", $0)
            hdr_nf = NF
            for (i = 1; i <= NF; i++) {
                if ($i == "mag_id") mag_col = i
                else if ($i == "completeness") comp_col = i
                else if ($i == "contamination") cont_col = i
                else if ($i == "retained") ret_col = i
            }
            if (hdr_nf < 9 || !mag_col || !comp_col || !cont_col || !ret_col) exit 1
            next
        }
        {
            sub(/\r$/, "", $0)
            if ($0 ~ /^[[:space:]]*$/) next
            if (NF != hdr_nf || $mag_col == "") exit 1
            if ($ret_col != "true" && $ret_col != "false") exit 1
            rows++
            if ($ret_col == "true") retained++
        }
        END { if (rows < 1 || retained < 1) exit 1 }
    ' "${path}"; then
        log_error "[Validation] ${label} has invalid or truncated manifest structure: ${path}"
        return 1
    fi
}

validate_gtdbtk_tsv() {
    local path="$1"
    [[ -s "${path}" ]] || return 1
    awk -F'\t' '
        NR == 1 {
            sub(/\r$/, "", $0)
            hdr_nf = NF
            for (i = 1; i <= NF; i++) {
                if ($i == "user_genome") ug_col = i
                else if ($i == "classification") cls_col = i
            }
            if (hdr_nf < 2 || !ug_col || !cls_col) exit 1
            next
        }
        {
            sub(/\r$/, "", $0)
            if ($0 ~ /^[[:space:]]*$/) next
            if (NF != hdr_nf || $ug_col == "") exit 1
            rows++
        }
        END { if (rows < 1) exit 1 }
    ' "${path}"
}

validate_tsv_table_nonempty() {
    local path="$1" label="${2:-TSV table}"
    require_nonempty_file "${path}" "${label}" || return 1
    if ! awk -F'\t' '
        NR == 1 {
            sub(/\r$/, "", $0)
            hdr_nf = NF
            if (hdr_nf < 2) exit 1
            next
        }
        {
            sub(/\r$/, "", $0)
            if ($0 ~ /^[[:space:]]*$/) next
            if (NF != hdr_nf || $1 == "") exit 1
            rows++
        }
        END { if (rows < 1) exit 1 }
    ' "${path}"; then
        log_error "[Validation] ${label} has invalid or truncated TSV structure: ${path}"
        return 1
    fi
}

validate_bam_file() {
    local path="$1" label="${2:-sorted BAM}"
    _invoke_product_validator "bam" "${path}" "${label}"
}

validate_bai_file() {
    local path="$1" label="${2:-BAM index}"
    _invoke_product_validator "bai" "${path}" "${label}"
}

validate_csi_file() {
    local path="$1" label="${2:-BAM CSI index}"
    _invoke_product_validator "csi" "${path}" "${label}"
}

_f09d_check_stage_empty_marker() {
    local step="$1"
    local unit_dir=""
    case "${step}" in
        01_fastp) unit_dir="${QC_DIR}" ;;
        02_megahit) unit_dir="${ASSEMBLY_DIR}" ;;
        03_kraken2) unit_dir="${KRAKEN2_DIR}" ;;
        04_mapping) unit_dir="${MAPPING_DIR}" ;;
        05a_vamb) unit_dir="${VAMB_DIR}" ;;
        05b_metabinner) unit_dir="${METABINNER_DIR}" ;;
        05c_comebin) unit_dir="${COMEBIN_DIR}" ;;
        06_refinement) unit_dir="${REFINEMENT_DIR}" ;;
        07_reassembly) unit_dir="${REASSEMBLY_DIR}" ;;
        08_checkm2) unit_dir="${CHECKM2_DIR}" ;;
        09_filter_mags) unit_dir="${MAGS_DIR}" ;;
        10_gtdbtk) unit_dir="${GTDBTK_DIR}" ;;
        11_coverm) unit_dir="${ABUNDANCE_DIR}" ;;
        *) return 2 ;;
    esac
    [[ -n "${unit_dir}" ]] || return 2
    local marker_file="${unit_dir}/.metanexus-empty-result.json"
    if [[ ! -e "${marker_file}" && ! -L "${marker_file}" ]]; then
        return 2
    fi
    local tpl_json=""
    tpl_json="$(_f09b_stage_template_values_json "${step}" 2>/dev/null || true)"
    local -a cmd=(
        python3 -B "${PIPELINE_SCRIPTS_DIR:-./scripts}/execution_plan.py"
        empty-policy-inspect
        --stage "${step}"
        --outdir "${OUTDIR}"
    )
    [[ -n "${tpl_json}" ]] && cmd+=(--template-values "${tpl_json}")
    local insp_out="" insp_rc=0
    insp_out="$(PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" 2>&1)" || insp_rc=$?
    if (( insp_rc != 0 )); then
        log_error "[Validation] F-09D empty-result inspection failed for ${step}: ${insp_out}"
        return 1
    fi
    if ! PYTHONDONTWRITEBYTECODE=1 python3 -B -c '
import json, sys
doc = json.load(sys.stdin)
sys.exit(0 if doc.get("marker_validity") == "valid" and doc.get("stage_outcome") in ("VALID_EMPTY", "NOT_APPLICABLE") else 1)
' <<< "${insp_out}"; then
        log_error "[Validation] F-09D empty-result marker or supporting evidence is invalid for ${step} (${marker_file})."
        return 1
    fi
    if [[ -f "${CHECKPOINT_DIR}/${step}.done" && -f "${CHECKPOINT_DIR}/${step}.config" ]]; then
        if grep -q '^f09d_empty_marker_fingerprint=' "${CHECKPOINT_DIR}/${step}.config" 2>/dev/null; then
            local -a reuse_cmd=(
                python3 -B "${OUTPUT_PUBLICATION_SCRIPT}"
                validate-empty-reuse
                --outdir "${OUTDIR}"
                --stage "${step}"
            )
            [[ -n "${tpl_json}" ]] && reuse_cmd+=(--template-values "${tpl_json}")
            if ! PYTHONDONTWRITEBYTECODE=1 "${reuse_cmd[@]}" >/dev/null 2>&1; then
                log_error "[Validation] F-09D empty-result checkpoint reconciliation failed for ${step}."
                return 1
            fi
        fi
    fi
    return 0
}

validate_step_products() {
    local step="$1"
    local -a samples=()
    local -a paths=()
    local sample path bam
    local found_data=0
    local _f09d_rc=0
    _f09d_check_stage_empty_marker "${step}" || _f09d_rc=$?
    if (( _f09d_rc == 0 )); then
        return 0
    elif (( _f09d_rc == 1 )); then
        return 1
    fi

    case "${step}" in
        01_fastp)
            _resolve_validation_sample_names "${step}" samples
            [[ ${#samples[@]} -gt 0 ]] || {
                log_error "[Validation] No samples available for fastp clean reads."
                return 1
            }
            require_nonempty_file "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp clean sample manifest" || return 1
            validate_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" || return 1
            for sample in "${samples[@]}"; do
                validate_fastq_file "${QC_DIR}/trimmed/${sample}${READ_SUFFIX_R1}" "clean R1 read" || return 1
                validate_fastq_file "${QC_DIR}/trimmed/${sample}${READ_SUFFIX_R2}" "matching clean R2 read" || return 1
            done ;;
        02_megahit)
            validate_fasta_file "${ASSEMBLY_DIR}/final.contigs.fa" "MEGAHIT assembly" ;;
        03_kraken2)
            _resolve_validation_sample_names "${step}" samples
            [[ ${#samples[@]} -gt 0 ]] || {
                log_error "[Validation] No samples available for Kraken2."
                return 1
            }
            for sample in "${samples[@]}"; do
                validate_kraken_output_tsv "${KRAKEN2_DIR}/kraken_output_${sample}.txt" "Kraken2 output for ${sample}" || return 1
                validate_kraken_report_tsv "${KRAKEN2_DIR}/kraken_report_${sample}.txt" "Kraken2 report for ${sample}" || return 1
                validate_bracken_tsv "${KRAKEN2_DIR}/bracken_${sample}.txt" "Bracken output for ${sample}" || return 1
            done ;;
        04_mapping)
            collect_files_by_pattern "${MAPPING_DIR}" "*_sorted.bam" paths
            _resolve_validation_sample_names "${step}" samples
            [[ ${#samples[@]} -gt 0 && ${#paths[@]} -gt 0 ]] || {
                log_error "[Validation] No sorted BAM files found in ${MAPPING_DIR}."
                return 1
            }
            for sample in "${samples[@]}"; do
                bam="${MAPPING_DIR}/${sample}_sorted.bam"
                validate_bam_file "${bam}" "sorted BAM (${sample})" || return 1
                if [[ -e "${bam}.bai" || -L "${bam}.bai" ]]; then
                    validate_bai_file "${bam}.bai" "BAM index (${sample})" || return 1
                elif [[ -e "${bam%.bam}.bai" || -L "${bam%.bam}.bai" ]]; then
                    validate_bai_file "${bam%.bam}.bai" "BAM index (${sample})" || return 1
                elif [[ -e "${bam}.csi" || -L "${bam}.csi" ]]; then
                    validate_csi_file "${bam}.csi" "BAM CSI index (${sample})" || return 1
                elif [[ -e "${bam%.bam}.csi" || -L "${bam%.bam}.csi" ]]; then
                    validate_csi_file "${bam%.bam}.csi" "BAM CSI index (${sample})" || return 1
                else
                    log_error "[Validation] BAM index (.bai or .csi) missing for ${bam}"
                    return 1
                fi
            done
            validate_jgi_depth_tsv "${BINNING_DIR}/depth_matrix.txt" "JGI depth matrix" ;;
        05a_vamb)
            validate_vamb_fasta "${CONTIGS}" || return 1
            validate_fasta_file "${CONTIGS}" "contigs FASTA" || return 1
            validate_vamb_abundance_tsv "${VAMB_ABUNDANCE_TSV}" "${CONTIGS}" || return 1
            _validate_bins_dir_fastas "${VAMB_FINAL_BINS_DIR}" "Vamb normalized bins" ;;
        05b_metabinner)
            validate_fasta_file "${METABINNER_DIR}/assembly_${MIN_CONTIG_LEN}.fa" "MetaBinner filtered assembly" || return 1
            require_nonempty_file "${METABINNER_DIR}/assembly_${MIN_CONTIG_LEN}_kmer_4_f${MIN_CONTIG_LEN}.csv" "MetaBinner k-mer table" || return 1
            _validate_bins_dir_fastas "${METABINNER_FINAL_BINS_DIR}" "MetaBinner normalized bins" ;;
        05c_comebin)
            _validate_bins_dir_fastas "${COMEBIN_FINAL_BINS_DIR}" "COMEBin normalized bins" ;;
        06_refinement)
            _validate_bins_dir_fastas "${REFINED_BINS_DIR}" "refined bins" ;;
        07_reassembly)
            _validate_bins_dir_fastas "${REASSEMBLY_DIR}/reassembled_bins" "reassembled bins" ;;
        08_checkm2)
            validate_checkm2_tsv "${CHECKM2_DIR}/quality_report.tsv" "CheckM2 quality report" ;;
        09_filter_mags)
            require_files_matching "${MAGS_DIR}" "*.fa" "retained MAG FASTA" || return 1
            while IFS= read -r -d '' path; do
                validate_fasta_file "${path}" "retained MAG ($(basename "${path}"))" || return 1
            done < <(find -L "${MAGS_DIR}" -maxdepth 1 -type f -name '*.fa' -print0 | sort -z)
            validate_mag_filter_manifest_tsv "${MAG_FILTER_MANIFEST}" "MAG filtering manifest" || return 1
            if ! PYTHONDONTWRITEBYTECODE=1 python3 - "${MAG_FILTER_MANIFEST}" "${MAGS_DIR}" <<'PY_MAG_CHK'
import csv, os, sys
manifest_path, mags_dir = sys.argv[1:]
try:
    with open(manifest_path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None or len(set(reader.fieldnames)) != len(reader.fieldnames):
            sys.exit(1)
        retained_rows = 0
        seen_mag_ids = set()
        seen_retained_names = set()
        for row in reader:
            if None in row:
                sys.exit(1)
            mag_id = (row.get("mag_id") or "").strip()
            if not mag_id or mag_id in seen_mag_ids:
                sys.exit(1)
            seen_mag_ids.add(mag_id)
            if (row.get("retained") or "").strip() == "true":
                retained_rows += 1
                out_path = (row.get("output_path") or "").strip()
                expected_name = os.path.basename(out_path) if out_path else (mag_id if mag_id.endswith(".fa") else f"{mag_id}.fa")
                if not expected_name or expected_name in seen_retained_names or not os.path.isfile(os.path.join(mags_dir, expected_name)):
                    sys.exit(1)
                seen_retained_names.add(expected_name)
    sys.exit(0 if retained_rows > 0 else 1)
except Exception:
    sys.exit(1)
PY_MAG_CHK
            then
                log_error "[Validation] Retained MAG listed in ${MAG_FILTER_MANIFEST} is missing, duplicate, or invalid in ${MAGS_DIR}."
                return 1
            fi ;;
        10_gtdbtk)
            for path in "${GTDBTK_DIR}/gtdbtk.bac120.summary.tsv" "${GTDBTK_DIR}/gtdbtk.ar53.summary.tsv"; do
                if validate_gtdbtk_tsv "${path}"; then
                    found_data=1
                fi
            done
            if [[ "${found_data}" -ne 1 ]]; then
                log_error "[Validation] GTDB-Tk produced no valid non-empty summary with data rows."
                return 1
            fi ;;
        11_coverm)
            _resolve_validation_sample_names "${step}" samples
            [[ ${#samples[@]} -gt 0 ]] || {
                log_error "[Validation] No samples available for CoverM."
                return 1
            }
            for sample in "${samples[@]}"; do
                validate_tsv_table_nonempty "${ABUNDANCE_DIR}/abundance_${sample}.tsv" "CoverM abundance for ${sample}" || return 1
            done ;;
        12a_taxonomy_summary)
            require_nonempty_file "${SUMMARY_DIR}/taxonomy_summary.tsv" "taxonomy summary" || return 1
            require_nonempty_file "${SUMMARY_DIR}/taxonomy_summary.meta.json" "taxonomy metadata" || return 1
            if ! awk 'NR > 1 && NF { found=1 } END { exit !found }' "${SUMMARY_DIR}/taxonomy_summary.tsv"; then
                log_error "[Validation] taxonomy_summary.tsv has no data rows."
                return 1
            fi ;;
        12b_mag_summary)
            require_nonempty_file "${SUMMARY_DIR}/mag_summary.tsv" "MAG summary" || return 1
            require_nonempty_file "${SUMMARY_DIR}/mag_summary.meta.json" "MAG metadata" || return 1
            if ! awk 'NR > 1 && NF { found=1 } END { exit !found }' "${SUMMARY_DIR}/mag_summary.tsv"; then
                log_error "[Validation] mag_summary.tsv has no data rows."
                return 1
            fi ;;
        12c_run_overview)
            require_nonempty_file "${SUMMARY_DIR}/run_overview.tsv" "run overview" || return 1
            require_nonempty_file "${SUMMARY_DIR}/run_overview.meta.json" "run overview metadata" || return 1
            if ! awk 'NR > 1 && NF { found=1 } END { exit !found }' "${SUMMARY_DIR}/run_overview.tsv"; then
                log_error "[Validation] run_overview.tsv has no data rows."
                return 1
            fi ;;
        *)
            log_error "[Validation] Unknown pipeline step: ${step}"
            return 1 ;;
    esac
}

_validate_step_products_quiet() {
    local step="$1"
    local val_err="" val_rc=0
    if val_err="$(validate_step_products "${step}" 2>&1 >/dev/null)"; then
        return 0
    else
        val_rc=$?
    fi
    if (( val_rc == 3 )); then
        if [[ -n "${val_err}" ]]; then
            printf '%s\n' "${val_err}" >&2
        else
            log_error "[Validation] Internal validator failure for stage ${step} (exit 3)."
        fi
        PIPELINE_TERMINATION_RECORDED=true
        exit 3
    fi
    return "${val_rc}"
}

describe_step_validations() {
    case "$1" in
        01_fastp) log_info "[Validation] Would require clean R1 files and matching non-empty clean R2 files." ;;
        02_megahit) log_info "[Validation] Would require a non-empty final.contigs.fa." ;;
        03_kraken2) log_info "[Validation] Would require non-empty Kraken2 output/report and Bracken output for every sample." ;;
        04_mapping) log_info "[Validation] Would require non-empty sorted BAMs, their indexes, and the JGI depth matrix." ;;
        05a_vamb) log_info "[Validation] Would require valid normalized Vamb bins in ${VAMB_FINAL_BINS_DIR}." ;;
        05b_metabinner) log_info "[Validation] Would require valid normalized MetaBinner bins in ${METABINNER_FINAL_BINS_DIR}." ;;
        05c_comebin) log_info "[Validation] Would require valid normalized COMEBin bins in ${COMEBIN_FINAL_BINS_DIR}." ;;
        06_refinement) log_info "[Validation] Would require valid refined bins in ${REFINED_BINS_DIR}." ;;
        07_reassembly) log_info "[Validation] Would require at least one non-empty reassembled *.fa bin." ;;
        08_checkm2) log_info "[Validation] Would require a non-empty quality_report.tsv with at least one data row." ;;
        09_filter_mags) log_info "[Validation] Would require retained MAG FASTAs and ${MAG_FILTER_MANIFEST}." ;;
        10_gtdbtk) log_info "[Validation] Would require a non-empty GTDB-Tk summary containing a data row." ;;
        11_coverm) log_info "[Validation] Would require a non-empty abundance TSV for every sample." ;;
        12a_taxonomy_summary) log_info "[Validation] Would require a non-empty taxonomy_summary.tsv and metadata." ;;
        12b_mag_summary) log_info "[Validation] Would require a non-empty mag_summary.tsv and metadata." ;;
        12c_run_overview) log_info "[Validation] Would require a non-empty run_overview.tsv and metadata." ;;
        *) log_error "[Validation] Unknown pipeline step: $1"; return 1 ;;
    esac
}

_checkpoint_dependents() {
    get_direct_dependents "$1"
}

comparable_prior_checkpoint_manifest() {
    local step="$1" manifest="${2:-}"
    printf '%s\n' "${manifest}" | awk -v include_reads="${NEEDS_READS:-false}" '
        /^$/ { next }
        /^step=/ { next }
        /^engine=/ { next }
        /^enabled=/ { next }
        /^threads=/ { next }
        /^memory=/ { next }
        /^threads_requested=/ { next }
        /^threads_effective=/ { next }
        /^threads_source=/ { next }
        /^memory_requested=/ { next }
        /^memory_effective=/ { next }
        /^memory_source=/ { next }
        /^execution_mode=/ { next }
        /^effective_tool_version=/ { next }
        /^tool_version_source=/ { next }
        /^resource_/ { next }
        /^runtime_/ { next }
        /^database_/ { next }
        /^db=/ { next }
        /^database=/ { next }
        /^image=/ { next }
        /^image_uri=/ { next }
        /^mamba_environment=/ { next }
        /^external_input_/ { next }
        /^vamb_version=/ { next }
        /^vamb_runtime=/ { next }
        /^vamb_default_threads=/ { next }
        /^vamb_internal_min_contig_len=/ { next }
        /^vamb_internal_min_contig_parameter=/ { next }
        /^comebin_parameters=/ { next }
        /^temporary_reads_/ { next }
        /^active_sample_manifest_fingerprint=/ { next }
        /^active_sample_ids=/ { next }
        /^source_read_pair_count=/ { next }
        /^read1_total_size_bytes=/ { next }
        /^read2_total_size_bytes=/ { next }
        /^read_file=/ { next }
        /^f09b_/ { next }
        /^f09d_/ { next }
        {
            if (include_reads != "true") {
                if ($0 ~ /^(active_reads_source|active_reads_dir|r1_suffix|r2_suffix|sample_ids)=/) next
            }
            print $0
        }
    ' | LC_ALL=C sort
}

_manifest_get_kv() {
    local key="$1" manifest="${2:-}"
    awk -F= -v k="${key}" '$1==k {sub(/^[^=]*=/,""); print; exit}' <<< "${manifest}"
}

validate_prior_stage_product() {
    local step="$1"
    local done_file="${CHECKPOINT_DIR}/${step}.done"
    local cfg_file="${CHECKPOINT_DIR}/${step}.config"

    [[ -f "${done_file}" && -s "${cfg_file}" ]] || return 1

    local step_lines=""
    step_lines="$(grep -E '^step=' "${cfg_file}" 2>/dev/null || true)"
    [[ "${step_lines}" == "step=${step}" ]] || return 1

    local rec_manifest=""
    rec_manifest="$(cat "${cfg_file}" 2>/dev/null || true)"
    [[ -n "${rec_manifest}" ]] || return 1

    # Reject truncated or synthetic .config stubs lacking canonical contract headers.
    grep -q '^engine=' <<< "${rec_manifest}" || return 1
    grep -q '^threads_requested=' <<< "${rec_manifest}" || return 1
    grep -q '^memory_requested=' <<< "${rec_manifest}" || return 1
    grep -q '^external_input_status=' <<< "${rec_manifest}" || return 1

    # Verify external-input identity compatibility without probing runtime or database.
    local rec_ext_st rec_ext_meth rec_ext_fp rec_ext_cnt
    local cur_ext_st="" cur_ext_fp="" cur_ext_meth="" cur_ext_cnt=""
    rec_ext_st="$(_manifest_get_kv external_input_status "${rec_manifest}")"
    rec_ext_meth="$(_manifest_get_kv external_input_method "${rec_manifest}")"
    rec_ext_fp="$(_manifest_get_kv external_input_fingerprint "${rec_manifest}")"
    rec_ext_cnt="$(_manifest_get_kv external_input_member_count "${rec_manifest}")"

    if [[ "${step}" == "01_fastp" && -z "${RAW_READS_DIR:-}" ]]; then
        [[ "${rec_ext_st}" == "resolved" && "${rec_ext_fp}" =~ ^[0-9a-f]{64}$ ]] || return 1
        [[ -s "${FASTP_CLEAN_SAMPLE_MANIFEST}" ]] || return 1
        validate_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" >/dev/null 2>&1 || return 1
    else
        local _RSE_IGNORE_DISABLED=1
        resolve_stage_external_input "${step}" cur_ext_st cur_ext_fp cur_ext_meth cur_ext_cnt >/dev/null 2>&1 || true
        if [[ "${NEEDS_READS:-false}" != true && "${STAGE_RANGE_STATUS[$step]:-in-range}" == before-start && \
              "${cur_ext_st}" == none && "${rec_ext_st}" == resolved && \
              "${rec_ext_fp}" =~ ^[0-9a-f]{64}$ ]] && \
           { [[ "${step}" == "02_megahit" || "${step}" == "03_kraken2" || "${step}" == "11_coverm" ]] || \
             [[ "${step}" == "04_mapping" && "${COVERAGE_SOURCE:-internal}" != external && -z "${ASSEMBLY_IN:-}" && "${RUN_MEGAHIT}" == true ]] || \
             [[ "${step}" == "07_reassembly" && "${BINS_SOURCE_RESOLVED:-${BINS_SOURCE}}" != external ]]; }; then
            : # Historical stage used external/raw reads; no reachable in-range consumer requires reads in this run.
        else
            [[ "${cur_ext_st}" != "unavailable" && "${cur_ext_st}" != "invalid" ]] || return 1
            [[ "${rec_ext_st}" == "${cur_ext_st}" ]] || return 1
            if [[ "${cur_ext_st}" == "resolved" ]]; then
                [[ "${rec_ext_meth}" == "${cur_ext_meth}" ]] || return 1
                [[ -n "${cur_ext_fp}" && "${rec_ext_fp}" == "${cur_ext_fp}" ]] || return 1
                if [[ -n "${cur_ext_cnt}" ]]; then
                    [[ "${rec_ext_cnt:-}" == "${cur_ext_cnt}" ]] || return 1
                fi
            fi
        fi
    fi

    # Verify stage-specific functional checkpoint contract without validating runtime or DB.
    local cur_manifest="" cmp_rec="" cmp_cur=""
    local _had_empty_samples=0
    if [[ ${#ACTIVE_SAMPLE_IDS[@]} -eq 0 ]]; then
        _had_empty_samples=1
        _resolve_validation_sample_names "${step}" ACTIVE_SAMPLE_IDS
    fi
    cur_manifest="$(checkpoint_config_manifest "${step}" 2>/dev/null || true)"
    if (( _had_empty_samples == 1 )); then
        ACTIVE_SAMPLE_IDS=()
    fi
    cmp_rec="$(comparable_prior_checkpoint_manifest "${step}" "${rec_manifest}")"
    cmp_cur="$(comparable_prior_checkpoint_manifest "${step}" "${cur_manifest}")"
    [[ -n "${cmp_rec}" && -n "${cmp_cur}" && "${cmp_rec}" == "${cmp_cur}" ]] || return 1

    _validate_step_products_quiet "${step}"
}

checkpoint_stage_enabled() {
    case "$1" in
        01_fastp) [[ "${RUN_FASTP}" == true ]] ;;
        02_megahit) [[ "${RUN_MEGAHIT}" == true ]] ;;
        03_kraken2) [[ "${RUN_KRAKEN2}" == true ]] ;;
        04_mapping) [[ "${RUN_MAPPING}" == true ]] ;;
        05a_vamb) [[ "${RUN_BINNING}" == true ]] && binner_selected vamb ;;
        05b_metabinner) [[ "${RUN_BINNING}" == true ]] && binner_selected metabinner ;;
        05c_comebin) [[ "${RUN_BINNING}" == true ]] && binner_selected comebin ;;
        06_refinement) [[ "${RUN_REFINEMENT_EFFECTIVE}" == true ]] ;;
        07_reassembly) [[ "${RUN_REASSEMBLY}" == true ]] ;;
        08_checkm2) [[ "${RUN_CHECKM2}" == true ]] ;;
        09_filter_mags) [[ "${RUN_MAG_FILTERING}" == true ]] ;;
        10_gtdbtk) [[ "${RUN_GTDBTK}" == true ]] ;;
        11_coverm) [[ "${RUN_COVERM}" == true ]] ;;
        12a_taxonomy_summary) [[ "${RUN_SUMMARY}" == true && "${RUN_TAXONOMY_SUMMARY}" == true && "${RUN_KRAKEN2}" == true ]] ;;
        12b_mag_summary) [[ "${RUN_SUMMARY}" == true && "${RUN_MAG_SUMMARY}" == true && ( "${RUN_CHECKM2}" == true || "${RUN_MAG_FILTERING}" == true || "${RUN_GTDBTK}" == true || "${RUN_COVERM}" == true ) ]] ;;
        12c_run_overview) [[ "${RUN_SUMMARY}" == true && "${RUN_RUN_OVERVIEW}" == true ]] ;;
        *) return 1 ;;
    esac
}

stage_action_will_execute() {
    local action="${STAGE_ACTION[$1]:-disabled}"
    [[ "${action}" == run || "${action}" == force || "${action}" == restart ]]
}

stage_action_may_write() {
    stage_action_will_execute "$1"
}

stage_action_is_reusable() {
    local action="${STAGE_ACTION[$1]:-disabled}"
    [[ "${action}" == reuse ]]
}

stage_action_requires_resource_validation() {
    local id="$1"
    local action="${STAGE_ACTION[$id]:-disabled}"
    stage_action_will_execute "${id}" || \
        [[ "${action}" == blocked && "${STAGE_REQUIRED[$id]:-false}" == true ]]
}

# Transitional compatibility alias: delegates to stage_action_will_execute.
stage_action_requires_execution() {
    stage_action_will_execute "$1"
}

invalidate_checkpoint() {
    local step="$1"
    local reason="$2"
    local item
    local -a affected=("${step}")
    local -a _descendants=()
    mapfile -t _descendants < <(get_transitive_dependents "${step}")
    affected+=("${_descendants[@]}")
    local -A invalidated=()
    for item in "${affected[@]}"; do
        stage_is_active "${item}" || continue
        [[ -n "${invalidated[$item]:-}" ]] && continue
        invalidated["${item}"]=1
        if [[ "${DRY_RUN}" == true ]]; then
            log_warn "[Checkpoint] Dry-run: would invalidate ${item} because: ${reason}"
        else
            _f09c_execute_stage_cleanup "${item}" "stage-only" "invalidate-checkpoint:${reason}" || return 1
            log_warn "[Checkpoint] Invalidated ${item}: ${reason}"
        fi
    done
}

is_done() {
    local step="$1"
    if [[ -z "${STAGE_FROZEN_EXTERNAL_STATUS[$step]:-}" ]]; then
        log_error "[Lifecycle] Frozen external-input state is missing for ${step} in is_done."
        exit 3
    fi
    if ! stage_action_is_reusable "${step}"; then
        if [[ -z "${PREPARED_STAGES[$step]:-}" ]]; then
            prepare_stage_execution "${step}"
            PREPARED_STAGES["${step}"]=1
        else
            materialize_stage_directories "${step}"
        fi
        return 1
    fi
    verify_stage_preconditions "${step}" || exit 1
    if ! validate_step_products "${step}"; then
        log_error "Checkpoint products changed after the resume plan was frozen for ${step}."
        exit 1
    fi
    log_info "[Checkpoint] Step ${step} configuration and products validated."
    STAGE_FINAL_STATUS["${step}"]=reused
    update_run_status "${step}" reused
    return 0
}

comparable_checkpoint_manifest() {
    local step="$1" manifest="$2"
    # Decision 2 (F-02): vamb_default_threads (-p default) only controls worker thread count
    # because build_vamb_args passes no -p; vamb_internal_min_contig_len (-m) stays compared.
    # Decision 3 (F-02): COMEBin runtime compatibility is governed by authoritative runtime
    # identity (ID_RUNTIME_FINGERPRINT / ID_VERSION); PyTorch/CUDA host observations are
    # post-plan diagnostic metadata and must not invalidate checkpoints independently.
    # F-05: Exclude requested, effective, and provenance fields from global header comparison;
    # stage-specific manifests compare concrete operational resources where functionally relevant.
    printf '%s\n' "${manifest}" | sed \
        -e '/^threads_requested=/d' \
        -e '/^threads_effective=/d' \
        -e '/^threads_source=/d' \
        -e '/^memory_requested=/d' \
        -e '/^memory_effective=/d' \
        -e '/^memory_source=/d' \
        -e '/^external_input_status=/d' \
        -e '/^external_input_fingerprint=/d' \
        -e '/^effective_tool_version=/d' \
        -e '/^tool_version_source=/d' \
        -e '/^execution_mode=/d' \
        -e '/^runtime_name=/d' \
        -e '/^runtime_uri=/d' \
        -e '/^runtime_path=/d' \
        -e '/^runtime_size_bytes=/d' \
        -e '/^runtime_mtime_ns=/d' \
        -e '/^runtime_fingerprint_method=/d' \
        -e '/^runtime_fingerprint=/d' \
        -e '/^database_release_or_version=/d' \
        -e '/^database_version_source=/d' \
        -e '/^database_path=/d' \
        -e '/^database_fingerprint_method=/d' \
        -e '/^database_fingerprint=/d' \
        -e '/^resource_[^=]*=/d' \
        -e '/^image=/d' \
        -e '/^image_uri=/d' \
        -e '/^[[:alnum:]_]*_image=/d' \
        -e '/^vamb_version=/d' \
        -e '/^vamb_runtime=/d' \
        -e '/^vamb_default_threads=/d' \
        -e '/^comebin_version=/d' \
        -e '/^pytorch_version=/d' \
        -e '/^pytorch_cuda_build=/d' \
        -e '/^pytorch_cuda_available=/d' \
        -e '/^cuda_device_count=/d' \
        -e '/^runtime=/d' \
        -e '/^mamba_environment=/d' \
        -e '/^db=/d' \
        -e '/^data=/d' \
        -e '/^kraken_db=/d' \
        -e '/^checkm2_db=/d' \
        -e '/^gtdbtk_data=/d' \
        -e '/^refinement_mode=/d' \
        -e '/^selected_binners=/d' \
        -e '/^bins_source_requested=/d' \
        -e '/^f09b_/d' \
        -e '/^f09d_/d'
}

checkpoint_runtime_compatible() {
    local step="$1" current="$2" recorded="$3" tool key previous_version previous_method previous_fingerprint
    local current_method current_fingerprint previous_mode
    local -a tools=()
    mapfile -t tools < <(inventory_stage_tools "${step}")
    if (( ${#tools[@]} == 0 )); then
        return 0
    fi
    if ! grep -q '^resource_[^=]*_version=' <<< "${recorded}"; then
        log_warn "[Checkpoint] ${step} predates required runtime identity metadata; rejecting unverified runtime reuse."
        return 1
    fi
    previous_mode="$(awk -F= '$1=="execution_mode" {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
    [[ -z "${previous_mode}" || "${previous_mode}" == "${EXEC_MODE}" ]] || return 1
    for tool in "${tools[@]}"; do
        key="${step}|${tool}"
        if [[ -z "${ID_STATUS[$key]:-}" ]]; then
            log_error "[Lifecycle] Missing current tool identity for ${key} during checkpoint comparison."
            exit 3
        fi
        if [[ "${ID_STATUS[$key]}" == unavailable ]]; then
            return 1
        fi
        previous_version="$(awk -F= -v key="resource_${tool}_version" '$1==key {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
        previous_method="$(awk -F= -v key="resource_${tool}_runtime_fingerprint_method" '$1==key {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
        previous_fingerprint="$(awk -F= -v key="resource_${tool}_runtime_fingerprint" '$1==key {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
        current_method="${ID_RUNTIME_METHOD[$key]:-unknown}"
        current_fingerprint="${ID_RUNTIME_FINGERPRINT[$key]:-unknown}"
        if [[ -n "${previous_fingerprint}" && "${previous_fingerprint}" != unknown && \
              "${current_fingerprint}" != unknown ]]; then
            [[ "${previous_method}" == "${current_method}" && \
               "${previous_fingerprint}" == "${current_fingerprint}" ]] || return 1
        elif [[ -n "${previous_version}" && "${previous_version}" != unknown && \
                "${ID_VERSION[$key]:-unknown}" != unknown ]]; then
            [[ "${previous_version}" == "${ID_VERSION[$key]}" ]] || return 1
        else
            log_warn "[Checkpoint] ${step}/${tool} has no comparable known runtime identity."
            return 1
        fi
        if [[ -n "${previous_version}" && "${previous_version}" != unknown && \
              "${ID_VERSION[$key]:-unknown}" != unknown && \
              "${previous_version}" != "${ID_VERSION[$key]}" ]]; then
            return 1
        fi
    done
    return 0
}

checkpoint_database_compatible() {
    local step="$1" current="$2" recorded="$3" key=""
    local previous_fingerprint previous_method previous_release
    local current_fingerprint current_method current_release
    case "${step}" in
        03_kraken2) key="${step}|kraken2-bracken" ;;
        08_checkm2) key="${step}|checkm2" ;;
        10_gtdbtk) key="${step}|gtdbtk" ;;
        *) return 0 ;;
    esac
    if [[ -z "${ID_DATABASE_STATUS[$key]:-}" ]]; then
        log_error "[Lifecycle] Missing current database identity for ${key} during checkpoint comparison."
        exit 3
    fi
    if [[ "${ID_DATABASE_STATUS[$key]}" != available && "${ID_DATABASE_STATUS[$key]}" != unknown ]]; then
        return 1
    fi
    if ! grep -q '^database_fingerprint=' <<< "${recorded}" && ! grep -q '^database_release_or_version=' <<< "${recorded}"; then
        log_warn "[Checkpoint] ${step} predates database identity metadata; rejecting unverified database reuse."
        return 1
    fi
    previous_fingerprint="$(awk -F= '$1=="database_fingerprint" {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
    previous_method="$(awk -F= '$1=="database_fingerprint_method" {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
    previous_release="$(awk -F= '$1=="database_release_or_version" {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
    current_fingerprint="${ID_DATABASE_FINGERPRINT[$key]:-unknown}"
    current_method="${ID_DATABASE_METHOD[$key]:-unknown}"
    current_release="${ID_DATABASE_RELEASE[$key]:-unknown}"
    if [[ -n "${previous_fingerprint}" && "${previous_fingerprint}" != unknown && \
          "${current_fingerprint}" != unknown ]]; then
        [[ "${previous_method}" == "${current_method}" && \
           "${previous_fingerprint}" == "${current_fingerprint}" ]] || return 1
    elif [[ -n "${previous_release}" && "${previous_release}" != unknown && \
            "${current_release}" != unknown ]]; then
        [[ "${previous_release}" == "${current_release}" ]] || return 1
    else
        log_warn "[Checkpoint] ${step} has no comparable known database identity."
        return 1
    fi
    [[ "${previous_release}" == unknown || "${current_release}" == unknown || \
       "${previous_release}" == "${current_release}" ]]
}

checkpoint_identity_compatible() {
    local step="$1" current="$2" recorded="$3"
    checkpoint_runtime_compatible "${step}" "${current}" "${recorded}" && \
        checkpoint_database_compatible "${step}" "${current}" "${recorded}"
}

_run_external_input_helper() {
    local _rei_kind="$1" _rei_target="$2" _rei_out_arr_name="$3" _rei_out_err_var="${4:-}"
    local -n _rei_out_ref="${_rei_out_arr_name}"
    _rei_out_ref=()
    [[ -n "${_rei_out_err_var}" ]] && printf -v "${_rei_out_err_var}" '%s' ""

    local _rei_helper="${PIPELINE_SCRIPTS_DIR:-}/execution_plan.py"
    local _rei_decoder="${PIPELINE_DIR:-}/scripts/execution_plan.py"
    [[ -f "${_rei_decoder}" ]] || _rei_decoder="${_rei_helper}"

    if [[ ! -f "${_rei_helper}" || ! -f "${_rei_decoder}" ]]; then
        printf '[ERROR] Canonical execution_plan helper missing: %s\n' "${_rei_helper}" >&2
        return 3
    fi
    if ! command -v python3 >/dev/null 2>&1; then
        printf '[ERROR] python3 is required for canonical external-input validation.\n' >&2
        return 3
    fi

    local _rei_out_tmp="" _rei_err_tmp="" _rei_nul_tmp="" _rei_dec_err_tmp=""
    _rei_out_tmp="$(mktemp "${TMPDIR:-/tmp}/metanexus_ext_out.XXXXXX")" || return 3
    _rei_err_tmp="$(mktemp "${TMPDIR:-/tmp}/metanexus_ext_err.XXXXXX")" || { rm -f -- "${_rei_out_tmp}"; return 3; }
    _rei_nul_tmp="$(mktemp "${TMPDIR:-/tmp}/metanexus_ext_nul.XXXXXX")" || { rm -f -- "${_rei_out_tmp}" "${_rei_err_tmp}"; return 3; }
    _rei_dec_err_tmp="$(mktemp "${TMPDIR:-/tmp}/metanexus_ext_derr.XXXXXX")" || { rm -f -- "${_rei_out_tmp}" "${_rei_err_tmp}" "${_rei_nul_tmp}"; return 3; }

    local _rei_py_rc=0 _rei_dec_rc=0 _rei_py_err="" _rei_dec_err=""
    case "${_rei_kind}" in
        bam-manifest)
            if PYTHONDONTWRITEBYTECODE=1 python3 -B "${_rei_helper}" parse-bam-manifest --json --manifest="${_rei_target}" >"${_rei_out_tmp}" 2>"${_rei_err_tmp}"; then
                _rei_py_rc=0
            else
                _rei_py_rc=$?
            fi ;;
        external-bins)
            if PYTHONDONTWRITEBYTECODE=1 python3 -B "${_rei_helper}" discover-bins --json --bins-dir="${_rei_target}" >"${_rei_out_tmp}" 2>"${_rei_err_tmp}"; then
                _rei_py_rc=0
            else
                _rei_py_rc=$?
            fi ;;
        *)
            rm -f -- "${_rei_out_tmp}" "${_rei_err_tmp}" "${_rei_nul_tmp}" "${_rei_dec_err_tmp}"
            return 3 ;;
    esac

    [[ -f "${_rei_err_tmp}" ]] && _rei_py_err="$(cat "${_rei_err_tmp}" 2>/dev/null || true)"

    if (( _rei_py_rc != 0 && _rei_py_rc != 1 && _rei_py_rc != 2 )); then
        [[ -n "${_rei_py_err}" ]] && printf '%s\n' "${_rei_py_err}" >&2
        printf '[ERROR] Canonical %s helper failed internally with exit code %s.\n' "${_rei_kind}" "${_rei_py_rc}" >&2
        rm -f -- "${_rei_out_tmp}" "${_rei_err_tmp}" "${_rei_nul_tmp}" "${_rei_dec_err_tmp}"
        return 3
    fi

    if PYTHONDONTWRITEBYTECODE=1 python3 -B "${_rei_decoder}" decode-external-input --kind "${_rei_kind}" --exit-code "${_rei_py_rc}" <"${_rei_out_tmp}" >"${_rei_nul_tmp}" 2>"${_rei_dec_err_tmp}"; then
        _rei_dec_rc=0
    else
        _rei_dec_rc=$?
    fi
    [[ -f "${_rei_dec_err_tmp}" ]] && _rei_dec_err="$(cat "${_rei_dec_err_tmp}" 2>/dev/null || true)"

    if (( _rei_dec_rc != 0 )); then
        [[ -n "${_rei_py_err}" ]] && printf '%s\n' "${_rei_py_err}" >&2
        [[ -n "${_rei_dec_err}" ]] && printf '%s\n' "${_rei_dec_err}" >&2
        printf '[ERROR] Canonical %s JSON transport decoder failed (exit=%s).\n' "${_rei_kind}" "${_rei_dec_rc}" >&2
        rm -f -- "${_rei_out_tmp}" "${_rei_err_tmp}" "${_rei_nul_tmp}" "${_rei_dec_err_tmp}"
        return 3
    fi

    if [[ ! -s "${_rei_nul_tmp}" ]] || [[ "$(tail -c 1 -- "${_rei_nul_tmp}" | LC_ALL=C od -An -tx1 | tr -d ' \n\r\t')" != "00" ]]; then
        printf '[ERROR] Canonical %s transport stream missing trailing NUL delimiter.\n' "${_rei_kind}" >&2
        rm -f -- "${_rei_out_tmp}" "${_rei_err_tmp}" "${_rei_nul_tmp}" "${_rei_dec_err_tmp}"
        _rei_out_ref=()
        return 3
    fi

    mapfile -d '' -t _rei_out_ref < "${_rei_nul_tmp}"
    rm -f -- "${_rei_out_tmp}" "${_rei_err_tmp}" "${_rei_nul_tmp}" "${_rei_dec_err_tmp}"

    if (( ${#_rei_out_ref[@]} < 8 )) || [[ ! "${_rei_out_ref[7]}" =~ ^[0-9]+$ ]]; then
        printf '[ERROR] Canonical %s transport header malformed.\n' "${_rei_kind}" >&2
        _rei_out_ref=()
        return 3
    fi

    local _rei_stride=3
    [[ "${_rei_kind}" == external-bins ]] && _rei_stride=5
    local _rei_expected_len=$(( 8 + _rei_stride * _rei_out_ref[7] ))
    if (( ${#_rei_out_ref[@]} != _rei_expected_len )); then
        printf '[ERROR] Canonical %s decoded field count mismatch (got %s, expected %s).\n' \
            "${_rei_kind}" "${#_rei_out_ref[@]}" "${_rei_expected_len}" >&2
        _rei_out_ref=()
        return 3
    fi

    [[ -n "${_rei_out_err_var}" ]] && printf -v "${_rei_out_err_var}" '%s' "${_rei_py_err}"
    return 0
}

parse_external_bam_manifest() {
    local manifest_path="$1"
    local out_status_var="${2:-}"
    local out_method_var="${3:-}"
    local out_fp_var="${4:-}"
    local out_cnt_var="${5:-}"
    local out_reason_var="${6:-}"
    local out_diag_var="${7:-}"
    local out_msg_var="${8:-}"

    local _peb_py_err="" _peb_rc=0
    local _peb_st="internal-error" _peb_meth="" _peb_fp="" _peb_cnt="0" _peb_reason="internal-error" _peb_diag="helper-transport-error" _peb_msg="Failed to invoke canonical BAM manifest helper"
    local _peb_item_cnt=0 _peb_i=0 _peb_base=0
    local -a _peb_fields=()

    ACTIVE_BAM_SAMPLE_IDS=()
    ACTIVE_BAMS=()
    ACTIVE_BAM_INDEXES=()

    if _run_external_input_helper "bam-manifest" "${manifest_path}" _peb_fields _peb_py_err; then
        _peb_rc=0
    else
        _peb_rc=$?
    fi

    if (( _peb_rc == 0 )); then
        _peb_st="${_peb_fields[0]}"
        _peb_meth="${_peb_fields[1]}"
        _peb_fp="${_peb_fields[2]}"
        _peb_cnt="${_peb_fields[3]}"
        _peb_reason="${_peb_fields[4]}"
        _peb_diag="${_peb_fields[5]}"
        _peb_msg="${_peb_fields[6]}"
        _peb_item_cnt="${_peb_fields[7]}"

        if [[ -n "${_peb_py_err}" && "${_peb_st}" != resolved ]]; then
            printf '%s\n' "${_peb_py_err}" >&2
        fi

        if [[ "${_peb_st}" == resolved ]]; then
            for (( _peb_i=0; _peb_i<_peb_item_cnt; _peb_i++ )); do
                _peb_base=$(( 8 + _peb_i * 3 ))
                ACTIVE_BAM_SAMPLE_IDS+=("${_peb_fields[$_peb_base]}")
                ACTIVE_BAMS+=("${_peb_fields[$((_peb_base + 1))]}")
                ACTIVE_BAM_INDEXES+=("${_peb_fields[$((_peb_base + 2))]}")
            done
        fi
    fi

    [[ -n "${out_status_var}" ]] && printf -v "${out_status_var}" '%s' "${_peb_st}"
    [[ -n "${out_method_var}" ]] && printf -v "${out_method_var}" '%s' "${_peb_meth}"
    [[ -n "${out_fp_var}" ]] && printf -v "${out_fp_var}" '%s' "${_peb_fp}"
    [[ -n "${out_cnt_var}" ]] && printf -v "${out_cnt_var}" '%s' "${_peb_cnt}"
    [[ -n "${out_reason_var}" ]] && printf -v "${out_reason_var}" '%s' "${_peb_reason}"
    [[ -n "${out_diag_var}" ]] && printf -v "${out_diag_var}" '%s' "${_peb_diag}"
    [[ -n "${out_msg_var}" ]] && printf -v "${out_msg_var}" '%s' "${_peb_msg}"

    if (( _peb_rc != 0 )); then
        return 3
    fi
    if [[ "${_peb_st}" == resolved ]]; then
        return 0
    fi
    return 1
}

discover_external_bins() {
    local bins_dir="$1"
    local out_status_var="${2:-}"
    local out_method_var="${3:-}"
    local out_fp_var="${4:-}"
    local out_cnt_var="${5:-}"
    local out_reason_var="${6:-}"
    local out_diag_var="${7:-}"
    local out_msg_var="${8:-}"
    local out_logical_var="${9:-}"
    local out_physical_var="${10:-}"
    local out_types_var="${11:-}"
    local out_sizes_var="${12:-}"
    local out_mtimes_var="${13:-}"

    local _deb_py_err="" _deb_rc=0
    local _deb_st="internal-error" _deb_meth="" _deb_fp="" _deb_cnt="0" _deb_reason="internal-error" _deb_diag="helper-transport-error" _deb_msg="Failed to invoke canonical external-bins helper"
    local _deb_item_cnt=0 _deb_i=0 _deb_base=0
    local -a _deb_fields=() _deb_logicals=() _deb_physicals=() _deb_types=() _deb_sizes=() _deb_mtimes=()

    if _run_external_input_helper "external-bins" "${bins_dir}" _deb_fields _deb_py_err; then
        _deb_rc=0
    else
        _deb_rc=$?
    fi

    if (( _deb_rc == 0 )); then
        _deb_st="${_deb_fields[0]}"
        _deb_meth="${_deb_fields[1]}"
        _deb_fp="${_deb_fields[2]}"
        _deb_cnt="${_deb_fields[3]}"
        _deb_reason="${_deb_fields[4]}"
        _deb_diag="${_deb_fields[5]}"
        _deb_msg="${_deb_fields[6]}"
        _deb_item_cnt="${_deb_fields[7]}"

        if [[ -n "${_deb_py_err}" && "${_deb_st}" != resolved ]]; then
            printf '%s\n' "${_deb_py_err}" >&2
        fi

        if [[ "${_deb_st}" == resolved ]]; then
            for (( _deb_i=0; _deb_i<_deb_item_cnt; _deb_i++ )); do
                _deb_base=$(( 8 + _deb_i * 5 ))
                _deb_logicals+=("${_deb_fields[$_deb_base]}")
                _deb_physicals+=("${_deb_fields[$((_deb_base + 1))]}")
                _deb_types+=("${_deb_fields[$((_deb_base + 2))]}")
                _deb_sizes+=("${_deb_fields[$((_deb_base + 3))]}")
                _deb_mtimes+=("${_deb_fields[$((_deb_base + 4))]}")
            done
        fi
    fi

    [[ -n "${out_status_var}" ]] && printf -v "${out_status_var}" '%s' "${_deb_st}"
    [[ -n "${out_method_var}" ]] && printf -v "${out_method_var}" '%s' "${_deb_meth}"
    [[ -n "${out_fp_var}" ]] && printf -v "${out_fp_var}" '%s' "${_deb_fp}"
    [[ -n "${out_cnt_var}" ]] && printf -v "${out_cnt_var}" '%s' "${_deb_cnt}"
    [[ -n "${out_reason_var}" ]] && printf -v "${out_reason_var}" '%s' "${_deb_reason}"
    [[ -n "${out_diag_var}" ]] && printf -v "${out_diag_var}" '%s' "${_deb_diag}"
    [[ -n "${out_msg_var}" ]] && printf -v "${out_msg_var}" '%s' "${_deb_msg}"
    if [[ -n "${out_logical_var}" ]]; then
        local -n _deb_logical_ref="${out_logical_var}"
        _deb_logical_ref=("${_deb_logicals[@]}")
    fi
    if [[ -n "${out_physical_var}" ]]; then
        local -n _deb_physical_ref="${out_physical_var}"
        _deb_physical_ref=("${_deb_physicals[@]}")
    fi
    if [[ -n "${out_types_var}" ]]; then
        local -n _deb_types_ref="${out_types_var}"
        _deb_types_ref=("${_deb_types[@]}")
    fi
    if [[ -n "${out_sizes_var}" ]]; then
        local -n _deb_sizes_ref="${out_sizes_var}"
        _deb_sizes_ref=("${_deb_sizes[@]}")
    fi
    if [[ -n "${out_mtimes_var}" ]]; then
        local -n _deb_mtimes_ref="${out_mtimes_var}"
        _deb_mtimes_ref=("${_deb_mtimes[@]}")
    fi

    if (( _deb_rc != 0 )); then
        return 3
    fi
    if [[ "${_deb_st}" == resolved ]]; then
        return 0
    fi
    return 1
}

checkpoint_external_compatible() {
    local step="$1" recorded="${3:-${2:-}}"
    local cur_st="${STAGE_EXTERNAL_STATUS[$step]:-}"
    local cur_meth="${STAGE_EXTERNAL_METHOD[$step]:-}"
    local cur_fp="${STAGE_EXTERNAL_FINGERPRINT[$step]:-}"
    local cur_cnt="${STAGE_EXTERNAL_COUNT[$step]:-0}"
    if [[ -z "${cur_st}" ]]; then
        log_error "[Lifecycle] Missing current external-input status for ${step} during checkpoint comparison."
        exit 3
    fi
    if [[ "${cur_st}" == unknown || "${cur_st}" == unavailable || "${cur_st}" == invalid ]]; then
        return 1
    fi
    if ! grep -q '^external_input_status=' <<< "${recorded}"; then
        log_warn "[Checkpoint] ${step} predates external-input identity metadata; rejecting unverified external-input reuse."
        return 1
    fi
    local rec_st rec_meth rec_fp rec_cnt
    rec_st="$(awk -F= '$1=="external_input_status" {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
    rec_meth="$(awk -F= '$1=="external_input_method" {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
    rec_fp="$(awk -F= '$1=="external_input_fingerprint" {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
    rec_cnt="$(awk -F= '$1=="external_input_member_count" {sub(/^[^=]*=/,""); print; exit}' <<< "${recorded}")"
    if [[ -z "${rec_st}" || "${rec_st}" == unknown || "${rec_st}" == unavailable || "${rec_st}" == invalid ]]; then
        return 1
    fi
    if [[ "${cur_st}" == none && "${rec_st}" == none ]]; then
        [[ -z "${cur_fp}" && -z "${rec_fp}" ]]
        return $?
    fi
    if [[ "${cur_st}" == resolved && "${rec_st}" == resolved ]]; then
        if [[ "${cur_meth}" != "${rec_meth}" ]]; then
            return 1
        fi
        if [[ -z "${cur_fp}" || -z "${rec_fp}" || "${cur_fp}" == unknown ]]; then
            return 1
        fi
        if [[ "${cur_fp}" == "${rec_fp}" ]]; then
            if [[ -n "${cur_cnt}" && -n "${rec_cnt}" && "${cur_cnt}" != "${rec_cnt}" ]]; then
                log_error "[Lifecycle] Internal lifecycle inconsistency: external-input fingerprint for ${step} matched but member count differed (cur=${cur_cnt}, rec=${rec_cnt})."
                exit 3
            fi
            return 0
        fi
        return 1
    fi
    return 1
}

stage_external_fingerprint() {
    local step="$1" path file
    local -a paths=()
    case "${step}" in
        01_fastp)
            if [[ -n "${RAW_READS_DIR}" && -d "${RAW_READS_DIR}" ]]; then
                paths+=("${RAW_READS_DIR}")
                while IFS= read -r -d '' path; do paths+=("${path}"); done \
                    < <(find "${RAW_READS_DIR}" -maxdepth 1 -type f \
                        \( -name "*${READ_SUFFIX_R1}" -o -name "*${READ_SUFFIX_R2}" \) -print0 | sort -z)
            fi ;;
        03_kraken2|02_megahit|07_reassembly|11_coverm)
            if [[ "${ACTIVE_READS_SOURCE}" == external-clean || ( "${RUN_FASTP}" != true && "${ACTIVE_READS_SOURCE}" == raw ) ]]; then
                [[ -n "${ACTIVE_READS_DIR}" ]] && paths+=("${ACTIVE_READS_DIR}")
                if (( ${#ACTIVE_R1_FILES[@]} > 0 )); then
                    paths+=("${ACTIVE_R1_FILES[@]}" "${ACTIVE_R2_FILES[@]}")
                elif [[ -n "${ACTIVE_READS_DIR}" && -d "${ACTIVE_READS_DIR}" ]]; then
                    while IFS= read -r -d '' path; do paths+=("${path}"); done \
                        < <(find "${ACTIVE_READS_DIR}" -maxdepth 1 -type f \
                            \( -name "*${READ_SUFFIX_R1}" -o -name "*${READ_SUFFIX_R2}" \) -print0 | sort -z)
                fi
            fi ;;
        04_mapping)
            if [[ "${ACTIVE_READS_SOURCE}" == external-clean || ( "${RUN_FASTP}" != true && "${ACTIVE_READS_SOURCE}" == raw ) ]]; then
                [[ -n "${ACTIVE_READS_DIR}" ]] && paths+=("${ACTIVE_READS_DIR}")
                if (( ${#ACTIVE_R1_FILES[@]} > 0 )); then
                    paths+=("${ACTIVE_R1_FILES[@]}" "${ACTIVE_R2_FILES[@]}")
                elif [[ -n "${ACTIVE_READS_DIR}" && -d "${ACTIVE_READS_DIR}" ]]; then
                    while IFS= read -r -d '' path; do paths+=("${path}"); done \
                        < <(find "${ACTIVE_READS_DIR}" -maxdepth 1 -type f \
                            \( -name "*${READ_SUFFIX_R1}" -o -name "*${READ_SUFFIX_R2}" \) -print0 | sort -z)
                fi
            fi
            [[ -n "${ASSEMBLY_IN}" ]] && paths+=("${ASSEMBLY_IN}") ;;
        05a_vamb|05b_metabinner)
            [[ -n "${ASSEMBLY_IN}" ]] && paths+=("${ASSEMBLY_IN}")
            [[ "${COVERAGE_SOURCE}" == external && -n "${JGI_DEPTH_FILE_ACTIVE:-${JGI_DEPTH_FILE_INPUT:-}}" ]] && \
                paths+=("${JGI_DEPTH_FILE_ACTIVE:-${JGI_DEPTH_FILE_INPUT}}") ;;
        05c_comebin)
            [[ -n "${ASSEMBLY_IN}" ]] && paths+=("${ASSEMBLY_IN}")
            if [[ "${COVERAGE_SOURCE}" == external && -z "${BAM_MANIFEST_INPUT:-}" ]]; then
                (( ${#ACTIVE_BAMS[@]} > 0 )) && paths+=("${ACTIVE_BAMS[@]}" "${ACTIVE_BAM_INDEXES[@]}")
                [[ -n "${BAM_DIR_ACTIVE:-${BAM_DIR_INPUT:-}}" ]] && paths+=("${BAM_DIR_ACTIVE:-${BAM_DIR_INPUT}}")
            fi ;;
        08_checkm2)
            ;;
    esac
    for path in "${paths[@]}"; do
        if [[ -e "${path}" ]]; then
            file="$(realpath "${path}")"
            if [[ -f "${file}" ]]; then
                printf '%s|%s|%s\n' "${file}" "$(stat -c '%s' "${file}")" "$(stat -c '%y' "${file}")"
            else
                printf '%s|dir|%s\n' "${file}" "$(stat -c '%y' "${file}")"
            fi
        fi
    done | LC_ALL=C sort -u
}

resolve_stage_external_input() {
    local _rse_step="$1" _rse_out_st_var="$2" _rse_out_fp_var="$3"
    local _rse_out_meth_var="${4:-}" _rse_out_cnt_var="${5:-}" _rse_out_diag_var="${6:-}" _rse_out_msg_var="${7:-}"
    local -n _rse_ext_st_ref="${_rse_out_st_var}"
    local -n _rse_ext_fp_ref="${_rse_out_fp_var}"
    _rse_ext_st_ref="unknown"
    _rse_ext_fp_ref=""

    if [[ "${_RSE_IGNORE_DISABLED:-0}" != 1 && "${STAGE_RANGE_STATUS[$_rse_step]:-in-range}" != in-range ]]; then
        _rse_ext_st_ref="not-checked"
        [[ -n "${_rse_out_meth_var}" ]] && printf -v "${_rse_out_meth_var}" '%s' ""
        [[ -n "${_rse_out_cnt_var}" ]] && printf -v "${_rse_out_cnt_var}" '%s' "0"
        [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' ""
        [[ -n "${_rse_out_msg_var}" ]] && printf -v "${_rse_out_msg_var}" '%s' ""
        return 0
    fi
    if [[ "${_RSE_IGNORE_DISABLED:-0}" != 1 ]] && ! stage_requires_evaluation "${_rse_step}"; then
        _rse_ext_st_ref="not-applicable"
        [[ -n "${_rse_out_meth_var}" ]] && printf -v "${_rse_out_meth_var}" '%s' ""
        [[ -n "${_rse_out_cnt_var}" ]] && printf -v "${_rse_out_cnt_var}" '%s' "0"
        [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' ""
        [[ -n "${_rse_out_msg_var}" ]] && printf -v "${_rse_out_msg_var}" '%s' ""
        return 0
    fi

    local _rse_requires_external=false _rse_ext_dir="" _rse_r1="" _rse_r2=""
    local -a _rse_ext_r1=()
    case "${_rse_step}" in
        01_fastp)
            _rse_requires_external=true
            if [[ -z "${RAW_READS_DIR:-}" || ! -d "${RAW_READS_DIR}" ]]; then
                _rse_ext_st_ref="unavailable"
                [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' "external-input-missing"
                return 0
            fi
            mapfile -d '' -t _rse_ext_r1 < <(find "${RAW_READS_DIR}" -maxdepth 1 -type f -name "*${READ_SUFFIX_R1}" -print0 2>/dev/null | LC_ALL=C sort -z)
            if (( ${#_rse_ext_r1[@]} == 0 )); then
                _rse_ext_st_ref="unavailable"
                return 0
            fi
            for _rse_r1 in "${_rse_ext_r1[@]}"; do
                _rse_r2="${_rse_r1%"${READ_SUFFIX_R1}"}${READ_SUFFIX_R2}"
                if [[ ! -f "${_rse_r1}" || ! -s "${_rse_r1}" || ! -f "${_rse_r2}" || ! -s "${_rse_r2}" ]]; then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
            done ;;
        03_kraken2|02_megahit|11_coverm)
            if [[ ( "${STAGE_RANGE_STATUS[$_rse_step]:-in-range}" != before-start || "${NEEDS_READS:-false}" == true ) && \
                  ( "${ACTIVE_READS_SOURCE:-}" == external-clean || "${RUN_FASTP}" != true ) ]]; then
                _rse_requires_external=true
                _rse_ext_dir="${CLEAN_READS_DIR:-${RAW_READS_DIR:-}}"
                if [[ -z "${_rse_ext_dir}" || ! -d "${_rse_ext_dir}" ]]; then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
                mapfile -d '' -t _rse_ext_r1 < <(find "${_rse_ext_dir}" -maxdepth 1 -type f -name "*${READ_SUFFIX_R1}" -print0 2>/dev/null | LC_ALL=C sort -z)
                if (( ${#_rse_ext_r1[@]} == 0 )); then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
                for _rse_r1 in "${_rse_ext_r1[@]}"; do
                    _rse_r2="${_rse_r1%"${READ_SUFFIX_R1}"}${READ_SUFFIX_R2}"
                    if [[ ! -f "${_rse_r1}" || ! -s "${_rse_r1}" || ! -f "${_rse_r2}" || ! -s "${_rse_r2}" ]]; then
                        _rse_ext_st_ref="unavailable"
                        return 0
                    fi
                done
            fi ;;
        07_reassembly)
            if [[ ( "${STAGE_RANGE_STATUS[07_reassembly]:-in-range}" != before-start || "${NEEDS_READS:-false}" == true ) && \
                  ( "${ACTIVE_READS_SOURCE:-}" == external-clean || "${RUN_FASTP}" != true ) ]]; then
                _rse_requires_external=true
                _rse_ext_dir="${CLEAN_READS_DIR:-${RAW_READS_DIR:-}}"
                if [[ -z "${_rse_ext_dir}" || ! -d "${_rse_ext_dir}" ]]; then
                    _rse_ext_st_ref="unavailable"
                    [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' "reads-missing"
                    return 0
                fi
                mapfile -d '' -t _rse_ext_r1 < <(find "${_rse_ext_dir}" -maxdepth 1 -type f -name "*${READ_SUFFIX_R1}" -print0 2>/dev/null | LC_ALL=C sort -z)
                if (( ${#_rse_ext_r1[@]} == 0 )); then
                    _rse_ext_st_ref="unavailable"
                    [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' "reads-missing"
                    return 0
                fi
                for _rse_r1 in "${_rse_ext_r1[@]}"; do
                    _rse_r2="${_rse_r1%"${READ_SUFFIX_R1}"}${READ_SUFFIX_R2}"
                    if [[ ! -f "${_rse_r1}" || ! -s "${_rse_r1}" || ! -f "${_rse_r2}" || ! -s "${_rse_r2}" ]]; then
                        _rse_ext_st_ref="unavailable"
                        [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' "reads-missing"
                        return 0
                    fi
                done
            fi
            if [[ "${BINS_SOURCE_RESOLVED:-${BINS_SOURCE}}" == external ]]; then
                _rse_requires_external=true
                if [[ -z "${BINS_DIR_INPUT:-}" ]]; then
                    _rse_ext_st_ref="unavailable"
                    [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' "bins-directory-missing"
                    return 0
                fi
                local b_st="" b_meth="" b_fp="" b_cnt="" b_rsn="" b_diag="" b_msg="" b_rc=0
                if discover_external_bins "${BINS_DIR_INPUT}" b_st b_meth b_fp b_cnt b_rsn b_diag b_msg; then
                    b_rc=0
                else
                    b_rc=$?
                fi
                if (( b_rc == 3 )); then
                    PIPELINE_TERMINATION_RECORDED=true
                    exit 3
                fi
                : "${b_rsn}"
                _rse_ext_st_ref="${b_st}"
                _rse_ext_fp_ref="${b_fp}"
                [[ -n "${_rse_out_meth_var}" ]] && printf -v "${_rse_out_meth_var}" '%s' "${b_meth}"
                [[ -n "${_rse_out_cnt_var}" ]] && printf -v "${_rse_out_cnt_var}" '%s' "${b_cnt}"
                [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' "${b_diag}"
                [[ -n "${_rse_out_msg_var}" ]] && printf -v "${_rse_out_msg_var}" '%s' "${b_msg}"
                return 0
            fi ;;
        04_mapping)
            if [[ ( "${STAGE_RANGE_STATUS[04_mapping]:-in-range}" != before-start || "${NEEDS_READS:-false}" == true ) && \
                  "${COVERAGE_SOURCE:-internal}" == internal && \
                  ( "${ACTIVE_READS_SOURCE:-}" == external-clean || "${RUN_FASTP}" != true ) ]]; then
                _rse_requires_external=true
                _rse_ext_dir="${CLEAN_READS_DIR:-${RAW_READS_DIR:-}}"
                if [[ -z "${_rse_ext_dir}" || ! -d "${_rse_ext_dir}" ]]; then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
                mapfile -d '' -t _rse_ext_r1 < <(find "${_rse_ext_dir}" -maxdepth 1 -type f -name "*${READ_SUFFIX_R1}" -print0 2>/dev/null | LC_ALL=C sort -z)
                if (( ${#_rse_ext_r1[@]} == 0 )); then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
                for _rse_r1 in "${_rse_ext_r1[@]}"; do
                    _rse_r2="${_rse_r1%"${READ_SUFFIX_R1}"}${READ_SUFFIX_R2}"
                    if [[ ! -f "${_rse_r1}" || ! -s "${_rse_r1}" || ! -f "${_rse_r2}" || ! -s "${_rse_r2}" ]]; then
                        _rse_ext_st_ref="unavailable"
                        return 0
                    fi
                done
            fi
            if [[ -n "${ASSEMBLY_IN:-}" || ( "${RUN_MEGAHIT}" == false && "${STAGE_RANGE_STATUS[02_megahit]:-in-range}" != "before-start" ) ]]; then
                _rse_requires_external=true
                if [[ -z "${ASSEMBLY_IN:-}" || ! -f "${ASSEMBLY_IN}" || ! -s "${ASSEMBLY_IN}" ]]; then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
            fi ;;
        05a_vamb|05b_metabinner)
            if [[ -n "${ASSEMBLY_IN:-}" || ( "${RUN_MEGAHIT}" == false && "${STAGE_RANGE_STATUS[02_megahit]:-in-range}" != "before-start" ) ]]; then
                _rse_requires_external=true
                if [[ -z "${ASSEMBLY_IN:-}" || ! -f "${ASSEMBLY_IN}" || ! -s "${ASSEMBLY_IN}" ]]; then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
            fi
            if [[ "${COVERAGE_SOURCE:-internal}" == external ]]; then
                _rse_requires_external=true
                local depth_cand="${JGI_DEPTH_FILE_ACTIVE:-${JGI_DEPTH_FILE_INPUT:-}}"
                if [[ -z "${depth_cand}" || ! -f "${depth_cand}" || ! -s "${depth_cand}" ]]; then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
            fi ;;
        05c_comebin)
            if [[ -n "${ASSEMBLY_IN:-}" || ( "${RUN_MEGAHIT}" == false && "${STAGE_RANGE_STATUS[02_megahit]:-in-range}" != "before-start" ) ]]; then
                _rse_requires_external=true
                if [[ -z "${ASSEMBLY_IN:-}" || ! -f "${ASSEMBLY_IN}" || ! -s "${ASSEMBLY_IN}" ]]; then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
            fi
            if [[ "${COVERAGE_SOURCE:-internal}" == external ]]; then
                _rse_requires_external=true
                local manifest_cand="${BAM_MANIFEST_ACTIVE:-${BAM_MANIFEST_INPUT:-}}"
                local bam_cand="${BAM_DIR_ACTIVE:-${BAM_DIR_INPUT:-}}"
                if [[ -n "${manifest_cand}" ]]; then
                    local p_st="" p_meth="" p_fp="" p_cnt="" p_rsn="" p_diag="" p_msg="" p_rc=0
                    if parse_external_bam_manifest "${manifest_cand}" p_st p_meth p_fp p_cnt p_rsn p_diag p_msg; then
                        p_rc=0
                    else
                        p_rc=$?
                    fi
                    if (( p_rc == 3 )); then
                        PIPELINE_TERMINATION_RECORDED=true
                        exit 3
                    fi
                    : "${p_rsn}"
                    _rse_ext_st_ref="${p_st}"
                    _rse_ext_fp_ref="${p_fp}"
                    [[ -n "${_rse_out_meth_var}" ]] && printf -v "${_rse_out_meth_var}" '%s' "${p_meth}"
                    [[ -n "${_rse_out_cnt_var}" ]] && printf -v "${_rse_out_cnt_var}" '%s' "${p_cnt}"
                    [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' "${p_diag}"
                    [[ -n "${_rse_out_msg_var}" ]] && printf -v "${_rse_out_msg_var}" '%s' "${p_msg}"
                    return 0
                fi
                if [[ -z "${bam_cand}" && ${#ACTIVE_BAMS[@]} -eq 0 ]]; then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
                if [[ -n "${bam_cand}" && ! -d "${bam_cand}" ]]; then
                    _rse_ext_st_ref="unavailable"
                    return 0
                fi
            fi ;;
        08_checkm2)
            if [[ "${BINS_SOURCE_RESOLVED:-${BINS_SOURCE}}" == external ]]; then
                if [[ "${RUN_REASSEMBLY}" == true && "${STAGE_APPLICABILITY["07_reassembly"]:-}" == applicable ]]; then
                    _rse_requires_external=false
                else
                    _rse_requires_external=true
                    if [[ -z "${BINS_DIR_INPUT:-}" ]]; then
                        _rse_ext_st_ref="unavailable"
                        [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' "bins-directory-missing"
                        return 0
                    fi
                    local b_st="" b_meth="" b_fp="" b_cnt="" b_rsn="" b_diag="" b_msg="" b_rc=0
                    if discover_external_bins "${BINS_DIR_INPUT}" b_st b_meth b_fp b_cnt b_rsn b_diag b_msg; then
                        b_rc=0
                    else
                        b_rc=$?
                    fi
                    if (( b_rc == 3 )); then
                        PIPELINE_TERMINATION_RECORDED=true
                        exit 3
                    fi
                    : "${b_rsn}"
                    _rse_ext_st_ref="${b_st}"
                    _rse_ext_fp_ref="${b_fp}"
                    [[ -n "${_rse_out_meth_var}" ]] && printf -v "${_rse_out_meth_var}" '%s' "${b_meth}"
                    [[ -n "${_rse_out_cnt_var}" ]] && printf -v "${_rse_out_cnt_var}" '%s' "${b_cnt}"
                    [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' "${b_diag}"
                    [[ -n "${_rse_out_msg_var}" ]] && printf -v "${_rse_out_msg_var}" '%s' "${b_msg}"
                    return 0
                fi
            fi ;;
    esac

    if [[ "${_rse_requires_external}" != true ]]; then
        _rse_ext_st_ref="none"
        _rse_ext_fp_ref=""
        [[ -n "${_rse_out_meth_var}" ]] && printf -v "${_rse_out_meth_var}" '%s' ""
        [[ -n "${_rse_out_cnt_var}" ]] && printf -v "${_rse_out_cnt_var}" '%s' "0"
        [[ -n "${_rse_out_diag_var}" ]] && printf -v "${_rse_out_diag_var}" '%s' ""
        [[ -n "${_rse_out_msg_var}" ]] && printf -v "${_rse_out_msg_var}" '%s' ""
        return 0
    fi

    local raw_lines="" digest=""
    raw_lines="$(stage_external_fingerprint "${_rse_step}")"
    if [[ -z "${raw_lines}" ]]; then
        _rse_ext_st_ref="unknown"
        _rse_ext_fp_ref=""
        return 0
    fi
    digest="$(printf '%s\n' "${raw_lines}" | sha256sum | awk '{print tolower($1)}')"
    if [[ -z "${digest}" ]]; then
        _rse_ext_st_ref="unknown"
        _rse_ext_fp_ref=""
        return 0
    fi
    _rse_ext_st_ref="resolved"
    _rse_ext_fp_ref="${digest}"
    return 0
}

verify_stage_external_input_frozen() {
    local step="$1"
    local frozen_st="${STAGE_FROZEN_EXTERNAL_STATUS[$step]:-}"
    local frozen_fp="${STAGE_FROZEN_EXTERNAL[$step]:-}"
    local frozen_meth="${STAGE_FROZEN_EXTERNAL_METHOD[$step]:-}"
    local frozen_cnt="${STAGE_FROZEN_EXTERNAL_COUNT[$step]:-0}"
    if [[ -z "${frozen_st}" ]]; then
        log_error "[Lifecycle] Frozen external-input status missing for stage ${step}."
        exit 3
    fi
    local cur_st="" cur_fp="" cur_meth="" cur_cnt=""
    resolve_stage_external_input "${step}" cur_st cur_fp cur_meth cur_cnt
    case "${frozen_st}" in
        none)
            if [[ "${cur_st}" != none || -n "${cur_fp}" ]]; then
                log_error "[Precondition:external-input-changed] External-input state for ${step} changed from none to ${cur_st}; refusing to continue without replanning."
                return 1
            fi
            return 0 ;;
        resolved)
            if [[ -z "${frozen_fp}" || "${frozen_fp}" == unknown ]]; then
                log_error "[Lifecycle] Frozen external-input fingerprint is empty or unknown despite resolved status for ${step}."
                exit 3
            fi
            if [[ "${cur_st}" == unavailable ]]; then
                log_error "[Precondition:external-input-missing] Previously observed external input disappeared after planning for ${step}; refusing to continue without replanning."
                return 1
            fi
            if [[ -n "${frozen_meth}" && -n "${cur_meth}" && "${cur_meth}" != "${frozen_meth}" ]]; then
                log_error "[Precondition:external-input-changed] External input method changed for ${step} (frozen=${frozen_meth}, observed=${cur_meth}); refusing to continue without replanning."
                return 1
            fi
            if [[ "${cur_st}" != resolved || -z "${cur_fp}" || "${cur_fp}" != "${frozen_fp}" ]]; then
                log_error "[Precondition:external-input-changed] External inputs changed after planning for ${step} (frozen=${frozen_fp}, observed=${cur_fp:-none}); refusing to continue without replanning."
                return 1
            fi
            if [[ -n "${cur_cnt}" && -n "${frozen_cnt}" && "${cur_cnt}" != "${frozen_cnt}" ]]; then
                log_error "[Lifecycle] Internal lifecycle inconsistency: external-input fingerprint for ${step} matched but member count differed after planning (frozen=${frozen_cnt}, observed=${cur_cnt})."
                exit 3
            fi
            return 0 ;;
        *)
            log_error "[Precondition:external-input-unresolved] Stage ${step} has non-executable frozen external-input status '${frozen_st}'."
            return 1 ;;
    esac
}

stage_materialization_plan() {
    local step="$1"
    case "${step}" in
        01_fastp)
            printf '%s\n' "${QC_DIR}" "${QC_DIR}/trimmed" "${QC_DIR}/reports/html" "${QC_DIR}/reports/json"
            ;;
        02_megahit)
            printf '%s\n' "${ASSEMBLY_DIR}"
            ;;
        03_kraken2)
            printf '%s\n' "${KRAKEN2_DIR}"
            ;;
        04_mapping)
            printf '%s\n' "${MAPPING_DIR}" "${BINNING_DIR}"
            ;;
        05a_vamb)
            printf '%s\n' "${BINNING_DIR}" "${VAMB_DIR}"
            ;;
        05b_metabinner)
            printf '%s\n' "${BINNING_DIR}" "${METABINNER_DIR}"
            ;;
        05c_comebin)
            printf '%s\n' "${BINNING_DIR}" "${COMEBIN_DIR}"
            ;;
        06_refinement)
            printf '%s\n' "${REFINEMENT_DIR}"
            ;;
        07_reassembly)
            printf '%s\n' "${REASSEMBLY_DIR}"
            ;;
        08_checkm2)
            printf '%s\n' "${CHECKM2_DIR}"
            ;;
        09_filter_mags)
            printf '%s\n' "${MAGS_DIR}"
            ;;
        10_gtdbtk)
            printf '%s\n' "${GTDBTK_DIR}" "${GTDBTK_DIR}/tmp"
            ;;
        11_coverm)
            printf '%s\n' "${ABUNDANCE_DIR}"
            ;;
        12a_taxonomy_summary|12b_mag_summary|12c_run_overview|12_summary)
            printf '%s\n' "${SUMMARY_DIR}"
            ;;
        *)
            log_error "Unknown stage ID for materialization plan: ${step}"
            return 1
            ;;
    esac
}

materialize_stage_directories() {
    local step="$1"
    [[ "${DRY_RUN:-false}" != true ]] || return 0
    stage_action_may_write "${step}" || return 0

    local dir
    while IFS= read -r dir; do
        [[ -n "${dir}" ]] || continue
        mkdir -p "${dir}"
    done < <(stage_materialization_plan "${step}")
}

prepare_stage_execution() {
    local step="$1"
    verify_stage_external_input_frozen "${step}" || exit 1
    [[ -n "${PREPARED_STAGES[$step]:-}" ]] && return 0
    if [[ "${DRY_RUN}" == true ]]; then
        log_info "[Plan] ${STAGE_ACTION[$step]} ${step}: remove stale checkpoint and clean stage outputs immediately before execution."
        clean_stage_outputs "${step}"
        return 0
    fi
    if [[ "${_F09B_STAGING_ACTIVE_STAGE:-}" == "${step}" ]]; then
        # F-09B: Preserve previous finals and checkpoints untouched while executing into isolated staging.
        PREPARED_STAGES["${step}"]=1
        return 0
    fi
    clean_stage_outputs "${step}" || exit 1
    materialize_stage_directories "${step}"
}

_f09c_all_template_values_json() {
    printf '{"min_contig_len": "%s", "completeness": "%s", "contamination": "%s"}\n' \
        "${MIN_CONTIG_LEN:-1000}" "${METAWRAP_COMPLETENESS:-50}" "${METAWRAP_CONTAMINATION:-10}"
}

_f09c_execute_stage_cleanup() {
    local step="$1" mode="${2:-stage-only}" reason="${3:-stage-cleanup}"
    [[ "${DRY_RUN:-false}" == true ]] && return 0
    local tpl_json="" cln_rc=0
    tpl_json="$(_f09c_all_template_values_json)"
    local -a cmd=(
        python3 -B "${OUTPUT_CLEANUP_SCRIPT}" execute
        --outdir "${OUTDIR}"
        --stage "${step}"
        --run-id "${RUN_ID}"
        --cleanup-mode "${mode}"
        --reason "${reason}"
        --template-values "${tpl_json}"
    )
    if [[ -n "${_PIPELINE_RUN_LOCK_FD:-}" ]]; then
        cmd+=(--lock-fd 3)
        PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" 3<&"${_PIPELINE_RUN_LOCK_FD}" >/dev/null || cln_rc=$?
    else
        cmd+=(--acquire-lock)
        PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" >/dev/null || cln_rc=$?
    fi
    return "${cln_rc}"
}

_f09c_execute_restart_cleanup() {
    local step="$1"
    [[ "${DRY_RUN:-false}" == true ]] && return 0
    local tpl_json="" cln_rc=0
    tpl_json="$(_f09c_all_template_values_json)"
    local -a cmd=(
        python3 -B "${OUTPUT_CLEANUP_SCRIPT}" restart
        --outdir "${OUTDIR}"
        --stage "${step}"
        --run-id "${RUN_ID}"
        --reason "restart-from"
        --template-values "${tpl_json}"
    )
    if [[ -n "${_PIPELINE_RUN_LOCK_FD:-}" ]]; then
        cmd+=(--lock-fd 3)
        PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" 3<&"${_PIPELINE_RUN_LOCK_FD}" >/dev/null || cln_rc=$?
    else
        cmd+=(--acquire-lock)
        PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" >/dev/null || cln_rc=$?
    fi
    if (( cln_rc != 0 )); then
        log_error "[F-09C] Safe restart cleanup did not reach COMPLETE for stage ${step} (exit ${cln_rc}); refusing to execute restart."
        return "${cln_rc}"
    fi
    return 0
}

apply_restart_cleanup() {
    local id
    for id in "${STAGE_IDS[@]}"; do
        [[ "${STAGE_ACTION[$id]}" == restart ]] || continue
        verify_stage_external_input_frozen "${id}" || exit 1
    done
    for id in "${STAGE_IDS[@]}"; do
        [[ "${STAGE_ACTION[$id]}" == restart ]] || continue
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Plan] Restart would invalidate and clean ${id}."
            clean_stage_outputs "${id}"
            continue
        fi
        if ! _f09c_execute_restart_cleanup "${id}"; then
            PIPELINE_TERMINATION_RECORDED=true
            exit 1
        fi
        PREPARED_STAGES["${id}"]=1
        STAGE_FINAL_STATUS["${id}"]=not-reached
        update_run_status "${id}" not-reached
    done
}

stage_display_name() {
    local id="$1"
    case "${id}" in
        01_fastp) echo "Quality Control (fastp)" ;;
        02_megahit) echo "Assembly (MEGAHIT)" ;;
        03_kraken2) echo "Taxonomy (Kraken2/Bracken)" ;;
        04_mapping) echo "Read Mapping & Contig Depth" ;;
        05a_vamb) echo "Binning (Vamb)" ;;
        05b_metabinner) echo "Binning (MetaBinner)" ;;
        05c_comebin) echo "Binning (COMEBin)" ;;
        06_refinement) echo "Bin Refinement (MetaWRAP)" ;;
        07_reassembly) echo "Bin Reassembly" ;;
        08_checkm2) echo "Quality Assessment (CheckM2)" ;;
        09_filter_mags) echo "MAG Filtering" ;;
        10_gtdbtk) echo "Taxonomic Classification (GTDB-Tk)" ;;
        11_coverm) echo "MAG Coverage (CoverM)" ;;
        12a_taxonomy_summary) echo "Taxonomy Summary" ;;
        12b_mag_summary) echo "MAG Summary" ;;
        12c_run_overview) echo "Run Overview" ;;
        12_summary) echo "Consolidated Summary" ;;
        pipeline) echo "Preflight" ;;
        *) echo "${id}" ;;
    esac
}

stage_primary_log() {
    local id="$1"
    local log="unknown"
    if [[ -n "${LOGS_DIR:-}" ]]; then
        case "${id}" in
            01_fastp) log="${LOGS_DIR}/step_01_fastp.log" ;;
            02_megahit) log="${LOGS_DIR}/step_02_megahit.log" ;;
            03_kraken2) log="${LOGS_DIR}/step_03_kraken2.log" ;;
            04_mapping) log="${LOGS_DIR}/step_04_mapping.log" ;;
            05a_vamb) log="${LOGS_DIR}/step_05a_vamb.log" ;;
            05b_metabinner) log="${LOGS_DIR}/step_05b_metabinner_run.log" ;;
            05c_comebin) log="${LOGS_DIR}/step_05c_comebin.log" ;;
            06_refinement) log="${LOGS_DIR}/step_06_bin_refinement.log" ;;
            07_reassembly) log="${LOGS_DIR}/step_07_reassembly.log" ;;
            08_checkm2) log="${LOGS_DIR}/step_08_checkm2.log" ;;
            09_filter_mags) log="${LOGS_DIR}/step_09_filter_mags.log" ;;
            10_gtdbtk) log="${LOGS_DIR}/step_10_gtdbtk.log" ;;
            11_coverm) log="${LOGS_DIR}/step_11_coverm.log" ;;
            12a_taxonomy_summary) log="${LOGS_DIR}/step_12a_taxonomy_summary.log" ;;
            12b_mag_summary) log="${LOGS_DIR}/step_12b_mag_summary.log" ;;
            12c_run_overview) log="${LOGS_DIR}/step_12c_run_overview.log" ;;
            pipeline) log="${LOGS_DIR}/pipeline.log" ;;
            *) log="unknown" ;;
        esac
    fi
    echo "${log}"
}

stage_primary_output() {
    local id="$1"
    case "${id}" in
        01_fastp) echo "${FASTP_CLEAN_SAMPLE_MANIFEST:-${QC_DIR}/trimmed}" ;;
        02_megahit) echo "${CONTIGS:-${ASSEMBLY_DIR}/final.contigs.fa}" ;;
        03_kraken2) echo "${KRAKEN2_DIR}" ;;
        04_mapping) echo "${DEPTH_FILE:-${BINNING_DIR}/depth_matrix.txt}" ;;
        05a_vamb) echo "${VAMB_FINAL_BINS_DIR}" ;;
        05b_metabinner) echo "${METABINNER_FINAL_BINS_DIR}" ;;
        05c_comebin) echo "${COMEBIN_FINAL_BINS_DIR}" ;;
        06_refinement) echo "${REFINED_BINS_DIR:-${REFINEMENT_DIR}}" ;;
        07_reassembly) echo "${REASSEMBLY_DIR}" ;;
        08_checkm2) echo "${CHECKM2_DIR}/quality_report.tsv" ;;
        09_filter_mags) echo "${MAGS_DIR}" ;;
        10_gtdbtk) echo "${GTDBTK_DIR}" ;;
        11_coverm) echo "${ABUNDANCE_DIR}" ;;
        12a_taxonomy_summary) echo "${SUMMARY_DIR}/taxonomy_summary.tsv" ;;
        12b_mag_summary) echo "${SUMMARY_DIR}/mag_summary.tsv" ;;
        12c_run_overview) echo "${SUMMARY_DIR}/run_overview.tsv" ;;
        *) echo "NA" ;;
    esac
}

stage_primary_output_fingerprint() {
    local out
    out="$(stage_primary_output "$1")"
    if [[ -f "${out}" ]]; then
        sha256sum "${out}" 2>/dev/null | awk '{print $1}' || echo "NA"
    elif [[ -d "${out}" ]]; then
        find "${out}" -maxdepth 2 -type f -exec stat -c '%n %s' {} + 2>/dev/null | sort | sha256sum 2>/dev/null | awk '{print $1}' || echo "NA"
    else
        echo "NA"
    fi
}

stage_primary_tool_version() {
    local stage="$1" tool
    local -a tools=()
    mapfile -t tools < <(inventory_stage_tools "${stage}" 2>/dev/null || true)
    for tool in "${tools[@]}"; do
        local v="${ID_VERSION[${stage}|${tool}]:-unknown}"
        [[ "${v}" != "unknown" && -n "${v}" ]] && { echo "${v}"; return 0; }
    done
    echo "NA"
}

stage_primary_runtime_fingerprint() {
    local stage="$1" tool
    local -a tools=()
    mapfile -t tools < <(inventory_stage_tools "${stage}" 2>/dev/null || true)
    for tool in "${tools[@]}"; do
        local fp="${ID_RUNTIME_FINGERPRINT[${stage}|${tool}]:-unknown}"
        [[ "${fp}" != "unknown" && -n "${fp}" ]] && { echo "${fp}"; return 0; }
    done
    echo "NA"
}

stage_primary_database_fingerprint() {
    local stage="$1" dbkey=""
    case "${stage}" in
        03_kraken2) dbkey="${stage}|kraken2-bracken" ;;
        08_checkm2) dbkey="${stage}|checkm2" ;;
        10_gtdbtk) dbkey="${stage}|gtdbtk" ;;
        *) echo "NA"; return 0 ;;
    esac
    local dfp="${ID_DATABASE_FINGERPRINT[${dbkey}]:-unknown}"
    if [[ "${dfp}" != "unknown" && -n "${dfp}" ]]; then
        echo "${dfp}"
    else
        echo "NA"
    fi
}

set_last_valid_checkpoint() {
    local chk_id="$1"
    local chk_path="${2:-none}"
    local prod="${3:-none}"
    local prod_fp="${4:-none}"
    local ts
    ts="$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || echo "unknown-time")"

    LAST_VALID_CHECKPOINT="${chk_id}"
    LAST_VALID_CHECKPOINT_PATH="${chk_path}"
    LAST_VALID_PRODUCT="${prod}"
    LAST_VALID_PRODUCT_FINGERPRINT="${prod_fp}"

    [[ "${DRY_RUN:-false}" == true ]] && return 0
    [[ -z "${OUTDIR:-}" || ! -d "${OUTDIR}" ]] && return 0

    local chk_state_dir="${LOGS_DIR}/checkpoint_state"
    mkdir -p "${chk_state_dir}"
    local run_chk_file="${chk_state_dir}/${RUN_ID}.tsv"
    local last_state_file="${LOGS_DIR}/last_valid_checkpoint.state"

    if [[ ! -s "${run_chk_file}" ]]; then
        printf 'run_id\tcheckpoint_id\tcheckpoint_path\tproduct\tproduct_fingerprint\ttimestamp_utc\n' > "${run_chk_file}"
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${RUN_ID}" "${chk_id}" "${chk_path}" "${prod}" "${prod_fp}" "${ts}" >> "${run_chk_file}"

    local tmp_state
    tmp_state="$(mktemp "${LOGS_DIR}/.last_chk_state.XXXXXX")"
    printf 'run_id=%s\ncheckpoint_id=%s\ncheckpoint_path=%s\nproduct=%s\nproduct_fingerprint=%s\ntimestamp_utc=%s\n' \
        "${RUN_ID}" "${chk_id}" "${chk_path}" "${prod}" "${prod_fp}" "${ts}" > "${tmp_state}"
    mv -f "${tmp_state}" "${last_state_file}"
}

set_last_valid_product() {
    local prod="$1"
    local prod_fp="${2:-none}"
    LAST_VALID_PRODUCT="${prod}"
    LAST_VALID_PRODUCT_FINGERPRINT="${prod_fp}"
}

run_stage() {
    local id="$1" function_name="$2" action="${STAGE_ACTION[$1]:-disabled}"
    case "${action}" in
        out-of-range|disabled|not-applicable)
            return 0
            ;;
    esac
    stage_is_active "${id}" || return 0
    if [[ "${PLAN_IS_FROZEN:-false}" != true ]]; then
        log_error "[Lifecycle] Attempted to run stage ${id} before execution plan was frozen."
        exit 3
    fi
    verify_stage_preconditions "${id}" || return 1
    if stage_action_will_execute "${id}"; then
        assert_runtime_identity_frozen "${id}" || return 1
        assert_database_identity_frozen "${id}" || return 1
    elif ! stage_action_is_reusable "${id}"; then
        log_error "[Step ${id}] Stage action is '${action}'; cannot execute."
        return 1
    fi
    CURRENT_STAGE="${id}"
    CURRENT_STAGE_NAME="$(stage_display_name "${id}")"
    CURRENT_STAGE_ACTION="${action}"
    CURRENT_STAGE_LOG="$(stage_primary_log "${id}")"
    CURRENT_STAGE_RUNTIME="unknown"
    CURRENT_STAGE_COMMAND=""
    CURRENT_COMMAND_SOURCE_FILE=""
    CURRENT_COMMAND_SOURCE_LINE=""

    STAGE_START_TIME["${id}"]="$(date -Is)"
    STAGE_FINAL_STATUS["${id}"]=not-reached

    if stage_action_is_reusable "${id}"; then
        if ! _f09b_check_stage_recovery_readonly "${id}"; then
            log_error "[Step ${id}] Recovery required or invalid publication state detected; false reuse prohibited."
            return 1
        fi
        if ! is_done "${id}"; then
            log_error "[Step ${id}] Action is reuse but checkpoint is not valid or complete."
            return 1
        fi
        if ! validate_step_products "${id}"; then
            log_error "[Step ${id}] Action is reuse but products failed validation."
            return 1
        fi
        local chk_path="${CHECKPOINT_DIR}/${id}.done"
        local reuse_prod reuse_fp
        reuse_prod="$(stage_primary_output "${id}")"
        reuse_fp="$(stage_primary_output_fingerprint "${id}")"
        [[ -z "${reuse_fp}" || "${reuse_fp}" == "NA" ]] && reuse_fp="none"
        set_last_valid_checkpoint "${id}" "${chk_path}" "${reuse_prod:-reused}" "${reuse_fp}"
        STAGE_START_TIME["${id}"]="NA"
        STAGE_END_TIME["${id}"]="NA"
        STAGE_EXIT_CODE["${id}"]=0
        STAGE_FINAL_STATUS["${id}"]=reused
        if [[ "${DRY_RUN}" != true && "${RUN_STATUS_INITIALIZED:-false}" == true ]]; then
            PYTHONDONTWRITEBYTECODE=1 python3 -B "${BENCHMARK_WRITER}" stage-finish \
                --stage-status-path "${STAGE_STATUS_FILE}" \
                --compat-run-status-path "${RUN_STATUS_FILE}" \
                --run-id "${RUN_ID}" \
                --stage-id "${id}" \
                --planned-action "reuse" \
                --checkpoint-path "${chk_path}" \
                --checkpoint-reason "${STAGE_REASON[$id]:-checkpoint_reused}" \
                --validation-status "passed" \
                --primary-log "${CURRENT_STAGE_LOG}" \
                --primary-output "$(stage_primary_output "${id}")" \
                --output-fingerprint "$(stage_primary_output_fingerprint "${id}")" \
                --runtime "${CURRENT_STAGE_RUNTIME:-${EXEC_MODE}}" \
                --tool-version "$(stage_primary_tool_version "${id}")" \
                --runtime-fingerprint "$(stage_primary_runtime_fingerprint "${id}")" \
                --database-fingerprint "$(stage_primary_database_fingerprint "${id}")" \
                --message "reused from valid checkpoint" >/dev/null 2>&1 || true
        fi
    else
        local stage_start_utc stage_end_utc stage_start_mono stage_end_mono wall_seconds="NA"
        local stage_metrics_dir="${OUTDIR}/logs/.metrics_${id}_${RUN_ID}"
        CURRENT_STAGE_METRICS_DIR="${stage_metrics_dir}"

        stage_start_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
        stage_start_mono="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")' 2>/dev/null || echo "0.0")"
        STAGE_START_TIME["${id}"]="${stage_start_utc}"

        if [[ "${DRY_RUN}" != true && "${RUN_STATUS_INITIALIZED:-false}" == true ]]; then
            mkdir -p "${stage_metrics_dir}"
            PYTHONDONTWRITEBYTECODE=1 python3 -B "${BENCHMARK_WRITER}" stage-start \
                --stage-status-path "${STAGE_STATUS_FILE}" \
                --compat-run-status-path "${RUN_STATUS_FILE}" \
                --run-id "${RUN_ID}" \
                --stage-id "${id}" \
                --start-time-utc "${stage_start_utc}" >/dev/null 2>&1 || true
        fi

        # Immediate stage precheck for stages in DISK_PRECHECK_STAGES
        local is_precheck_stg=false stg_elem
        for stg_elem in "${DISK_PRECHECK_STAGES[@]}"; do
            if [[ "${stg_elem}" == "${id}" ]]; then is_precheck_stg=true; break; fi
        done
        if [[ "${is_precheck_stg}" == true ]]; then
            if ! run_stage_precheck "${id}"; then
                log_error "[Stage Precheck] Halting before execution of ${id} due to insufficient disk space."
                return 1
            fi
        fi

        if [[ "${DRY_RUN}" != true ]]; then
            _f09b_enter_stage_staging "${id}" || return $?
        fi

        local func_rc=0
        "$function_name"
        if [[ "${_F09B_STAGING_ACTIVE_STAGE:-}" == "${id}" ]]; then
            _f09b_restore_stage_vars "${id}"
        fi

        # Record post-stage observation
        record_post_stage_observation "${id}"

        stage_end_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
        stage_end_mono="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")' 2>/dev/null || echo "0.0")"
        wall_seconds="$(python3 -c "print(f'{(float(\"${stage_end_mono}\") - float(\"${stage_start_mono}\")):.3f}')" 2>/dev/null || echo "NA")"

        STAGE_END_TIME["${id}"]="${stage_end_utc}"
        STAGE_EXIT_CODE["${id}"]="${func_rc}"
        if [[ "${DRY_RUN}" == true ]]; then
            STAGE_FINAL_STATUS["${id}"]=dry-run-success
        else
            STAGE_FINAL_STATUS["${id}"]=success
        fi

        local chk_act="executed"
        [[ "${action}" == force ]] && chk_act="forced"
        [[ "${action}" == restart ]] && chk_act="restarted"

        if [[ "${DRY_RUN}" != true && "${RUN_STATUS_INITIALIZED:-false}" == true ]]; then
            local stg_finish_msg="stage completed successfully"
            if [[ -n "${CURRENT_STAGE_DISK_STATUS:-}" ]]; then
                stg_finish_msg="${stg_finish_msg};disk_check=${CURRENT_STAGE_DISK_STATUS};disk_required_bytes=${CURRENT_STAGE_DISK_REQ:-NA};disk_available_bytes=${CURRENT_STAGE_DISK_AVAIL:-NA}"
            fi
            PYTHONDONTWRITEBYTECODE=1 python3 -B "${BENCHMARK_WRITER}" stage-finish \
                --stage-status-path "${STAGE_STATUS_FILE}" \
                --compat-run-status-path "${RUN_STATUS_FILE}" \
                --run-id "${RUN_ID}" \
                --stage-id "${id}" \
                --planned-action "${action}" \
                --checkpoint-action "${chk_act}" \
                --final-status "${STAGE_FINAL_STATUS[$id]}" \
                --start-time-utc "${stage_start_utc}" \
                --end-time-utc "${stage_end_utc}" \
                --wall-time-seconds "${wall_seconds}" \
                --metrics-dir "${stage_metrics_dir}" \
                --exit-code "${func_rc}" \
                --checkpoint-path "${CHECKPOINT_DIR}/${id}.done" \
                --checkpoint-status "$([[ "${STAGE_CHECKPOINT_WRITTEN[$id]:-false}" == true ]] && echo written || echo missing)" \
                --checkpoint-reason "${STAGE_REASON[$id]:-run_executed}" \
                --validation-status "passed" \
                --primary-log "${CURRENT_STAGE_LOG}" \
                --primary-output "$(stage_primary_output "${id}")" \
                --output-fingerprint "$(stage_primary_output_fingerprint "${id}")" \
                --runtime "${CURRENT_STAGE_RUNTIME:-apptainer}" \
                --tool-version "$(stage_primary_tool_version "${id}")" \
                --runtime-fingerprint "$(stage_primary_runtime_fingerprint "${id}")" \
                --database-fingerprint "$(stage_primary_database_fingerprint "${id}")" \
                --message "${stg_finish_msg}" >/dev/null 2>&1 || true
        fi
        rm -rf "${stage_metrics_dir}" 2>/dev/null || true
    fi

    CURRENT_STAGE=""
    CURRENT_STAGE_NAME=""
    CURRENT_STAGE_ACTION=""
    CURRENT_STAGE_LOG=""
    CURRENT_STAGE_RUNTIME="unknown"
    CURRENT_STAGE_COMMAND=""
    CURRENT_COMMAND_SOURCE_FILE=""
    CURRENT_COMMAND_SOURCE_LINE=""
}

record_pipeline_termination_state() {
    local status="$1"
    local exit_code="$2"
    local error_id="$3"

    local current_stg="${CURRENT_STAGE:-pipeline}"
    local end_ts
    end_ts="$(date -u +%Y-%m-%dT%H:%M:%SZ 2>/dev/null || echo "")"

    STAGE_FINAL_STATUS["${current_stg}"]="${status}"
    STAGE_END_TIME["${current_stg}"]="${end_ts}"
    STAGE_EXIT_CODE["${current_stg}"]="${exit_code}"

    local id
    for id in "${STAGE_IDS[@]+"${STAGE_IDS[@]}"}"; do
        if [[ "${STAGE_FINAL_STATUS[$id]:-}" == not-reached || -z "${STAGE_FINAL_STATUS[$id]:-}" ]]; then
            STAGE_FINAL_STATUS["${id}"]=not-reached
        fi
    done

    if [[ "${DRY_RUN:-false}" == true || "${RUN_STATUS_INITIALIZED:-false}" != true || ( ! -f "${RUN_STATUS_FILE:-}" && ! -f "${STAGE_STATUS_FILE:-}" ) ]]; then
        return 2
    fi

    if [[ -f "${RUN_STATUS_FILE:-}" ]]; then
        python3 - "${RUN_STATUS_FILE}" "${current_stg}" "${status}" "${end_ts}" "${exit_code}" "${error_id}" "${RUN_ID}" "${LAST_VALID_CHECKPOINT:-none}" "${OUTDIR:-.}/logs/last_error.json" "${CURRENT_STAGE_ACTION:-unknown}" <<'PY_STATUS_TERM'
import csv, sys
path, stage, status, end_time, exit_code, error_id, run_id, last_chk, err_rep, stg_action = sys.argv[1:11]
try:
    with open(path, newline='', encoding='utf-8') as f:
        reader = csv.reader(f, delimiter='\t')
        rows = list(reader)
    if not rows:
        sys.exit(1)
    headers = rows[0]
    extra_cols = ["run_id", "error_id", "last_valid_checkpoint", "error_report", "failed_stage", "failed_stage_action"]
    for col in extra_cols:
        if col not in headers:
            headers.append(col)

    stg_idx = headers.index("stage_internal_id") if "stage_internal_id" in headers else 0
    status_idx = headers.index("final_status") if "final_status" in headers else 3
    end_idx = headers.index("end_time") if "end_time" in headers else 5
    code_idx = headers.index("exit_code") if "exit_code" in headers else 6

    out_rows = [headers]
    found = False
    for row in rows[1:]:
        if not row:
            continue
        while len(row) < len(headers):
            row.append("")
        stg_id = row[stg_idx]
        if stg_id == stage:
            found = True
            row[status_idx] = status
            row[end_idx] = end_time
            row[code_idx] = str(exit_code)
        elif row[status_idx] == "not-reached" or not row[status_idx]:
            row[status_idx] = "not-reached"

        if "run_id" in headers: row[headers.index("run_id")] = run_id
        if "error_id" in headers: row[headers.index("error_id")] = error_id
        if "last_valid_checkpoint" in headers: row[headers.index("last_valid_checkpoint")] = last_chk
        if "error_report" in headers: row[headers.index("error_report")] = err_rep
        if "failed_stage" in headers: row[headers.index("failed_stage")] = stage
        if "failed_stage_action" in headers: row[headers.index("failed_stage_action")] = stg_action
        out_rows.append(row)

    if not found and stage == "pipeline":
        new_row = ["" for _ in headers]
        new_row[stg_idx] = "pipeline"
        if "stage_public_name" in headers: new_row[headers.index("stage_public_name")] = "Preflight"
        if "planned_action" in headers: new_row[headers.index("planned_action")] = stg_action
        new_row[status_idx] = status
        new_row[end_idx] = end_time
        new_row[code_idx] = str(exit_code)
        if "run_id" in headers: new_row[headers.index("run_id")] = run_id
        if "error_id" in headers: new_row[headers.index("error_id")] = error_id
        if "last_valid_checkpoint" in headers: new_row[headers.index("last_valid_checkpoint")] = last_chk
        if "error_report" in headers: new_row[headers.index("error_report")] = err_rep
        if "failed_stage" in headers: new_row[headers.index("failed_stage")] = stage
        if "failed_stage_action" in headers: new_row[headers.index("failed_stage_action")] = stg_action
        out_rows.append(new_row)

    with open(path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerows(out_rows)
except Exception:
    sys.exit(1)
PY_STATUS_TERM
    fi

    local b_writer="${BENCHMARK_WRITER:-${PIPELINE_SCRIPTS_DIR:-./scripts}/write_benchmark_manifest.py}"
    if [[ -f "${STAGE_STATUS_FILE:-}" && -f "${b_writer}" ]]; then
        local end_mono
        end_mono="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")' 2>/dev/null || echo "0.0")"
        local wall_sec="NA"
        if [[ -n "${PIPELINE_START_MONOTONIC:-}" ]]; then
            wall_sec="$(python3 -c "print(f'{(float(\"${end_mono}\") - float(\"${PIPELINE_START_MONOTONIC}\")):.3f}')" 2>/dev/null || echo "NA")"
        fi

        local manifest_status="failed"
        case "${status}" in
            interrupted) manifest_status="interrupted" ;;
            terminated) manifest_status="terminated" ;;
            *) manifest_status="failed" ;;
        esac

        if [[ "${status}" == "interrupted" || "${status}" == "terminated" ]]; then
            PYTHONDONTWRITEBYTECODE=1 python3 -B "${b_writer}" stage-signal \
                --stage-status-path "${STAGE_STATUS_FILE}" \
                --run-id "${RUN_ID}" \
                --stage-id "${current_stg}" \
                --signal "$([[ "${status}" == interrupted ]] && echo INT || echo TERM)" \
                --exit-code "${exit_code}" \
                --end-time-utc "${end_ts}" \
                --error-id "${error_id}" \
                --message "Pipeline interrupted by signal: ${status}" >/dev/null 2>&1 || true
        else
            PYTHONDONTWRITEBYTECODE=1 python3 -B "${b_writer}" stage-fail \
                --stage-status-path "${STAGE_STATUS_FILE}" \
                --run-id "${RUN_ID}" \
                --stage-id "${current_stg}" \
                --planned-action "${CURRENT_STAGE_ACTION:-run}" \
                --exit-code "${exit_code}" \
                --end-time-utc "${end_ts}" \
                --primary-log "${CURRENT_STAGE_LOG:-NA}" \
                --error-id "${error_id}" \
                --message "Pipeline stage failure in ${current_stg}" >/dev/null 2>&1 || true
        fi

        if [[ -f "${RUN_MANIFEST_FILE:-}" ]]; then
            local err_count=1
            if [[ -f "${LOGS_DIR:-}/errors.tsv" ]]; then
                err_count="$(awk 'NR>1 {count++} END {print count+0}' "${LOGS_DIR}/errors.tsv" 2>/dev/null || echo 1)"
            fi

            PYTHONDONTWRITEBYTECODE=1 python3 -B "${b_writer}" finalize-run \
                --run-manifest-path "${RUN_MANIFEST_FILE}" \
                --run-id "${RUN_ID}" \
                --final-status "${manifest_status}" \
                --exit-code "${exit_code}" \
                --end-time-utc "${end_ts}" \
                --wall-time-seconds "${wall_sec}" \
                --warning-count "0" \
                --error-count "${err_count}" >/dev/null 2>&1 || true
        fi
    fi

    return 0
}

_owns_pipeline_run_lock() {
    [[ -n "${_PIPELINE_RUN_LOCK_FD:-}" && \
       -n "${_PIPELINE_RUN_LOCK_OUTDIR:-}" && \
       "${_PIPELINE_RUN_LOCK_OWNER_PID:-}" == "${BASHPID}" ]] || return 1
    if [[ -n "${OUTDIR:-}" ]]; then
        local outdir_real=""
        outdir_real="$(realpath -m -- "${OUTDIR}" 2>/dev/null || true)"
        [[ -n "${outdir_real}" && "${_PIPELINE_RUN_LOCK_OUTDIR}" == "${outdir_real}" ]] || return 1
    fi
    return 0
}

_is_read_only_pipeline_mode() {
    [[ "${PLAN_MODE:-false}" == true || \
       "${IS_PLAN_MODE:-false}" == true || \
       "${DRY_RUN:-false}" == true || \
       "${PRINT_CONFIG:-false}" == true || \
       "${VERSIONS_MODE:-false}" == true ]]
}

_can_persist_error_records() {
    local pre_owned_lock="${1:-false}"
    if _is_read_only_pipeline_mode; then
        return 1
    fi
    if [[ "${_PIPELINE_RUN_LOCK_CONTENTION:-false}" == true ]]; then
        return 1
    fi
    if [[ "${pre_owned_lock}" != true ]] && ! _owns_pipeline_run_lock; then
        return 1
    fi
    if [[ -z "${OUTDIR:-}" || -L "${OUTDIR}" || ! -d "${OUTDIR}" ]]; then
        return 1
    fi
    return 0
}

_rollback_owned_pending_error_record() {
    local target_outdir="${1:-}" run_id="${2:-}" owner_pid="${3:-${BASHPID}}"
    [[ -n "${target_outdir}" && -n "${run_id}" && -n "${owner_pid}" ]] || return 0
    local marker_path="${target_outdir}/logs/.error_recorded.${run_id}"
    [[ ! -L "${marker_path}" && -f "${marker_path}" ]] || return 0
    local m_state="" m_pid="" k="" v=""
    while IFS='=' read -r k v; do
        case "${k}" in
            state) m_state="${v}" ;;
            writer_pid) m_pid="${v}" ;;
        esac
    done < "${marker_path}" 2>/dev/null || return 0
    if [[ "${m_state}" == "pending" && "${m_pid}" == "${owner_pid}" ]]; then
        rm -f -- "${marker_path}" 2>/dev/null || true
    fi
    return 0
}

_commit_or_rollback_error_record() {
    local stg="$1" stg_name="$2" stg_action="$3" rc="$4" sig="$5"
    local trap_src_file="$6" trap_src_line="$7" call_src_file="$8" call_src_line="$9"
    local func_name="${10}" final_cmd="${11}" stg_log="${12}" runtime="${13}"
    local status="${14}" message="${15}" tmp_context="${16}"
    local _had_errexit=0
    [[ $- == *e* ]] && _had_errexit=1
    set +e

    if [[ ! -f "${WRITE_ERROR_RECORD}" ]]; then
        printf '[FATAL] %s [%s] stage=%s | action=%s | exit=%s | signal=%s | line=%s (error record manager unavailable)\n' \
            "${RUN_ID}" "${BASHPID}" "${stg}" "${stg_action}" "${rc}" "${sig}" "${trap_src_line}" >&2
        PIPELINE_TERMINATION_RECORDED=true
        if (( _had_errexit )); then set -e; fi
        return 0
    fi

    local caller_pid="${BASHPID}"
    local is_primary=false err_id="" err_key="" state=""
    if [[ "${_ACTIVE_ERROR_RECORD_PENDING:-false}" == true && \
          -n "${_ACTIVE_ERROR_RECORD_ID:-}" && \
          "${_ACTIVE_ERROR_RECORD_OUTDIR:-}" == "${OUTDIR}" ]]; then
        is_primary=true
        err_id="${_ACTIVE_ERROR_RECORD_ID}"
        err_key="${_ACTIVE_ERROR_RECORD_KEY}"
        state="pending"
    else
        while IFS='=' read -r k v; do
            case "${k}" in
                IS_PRIMARY) is_primary="${v}" ;;
                ERROR_ID) err_id="${v}" ;;
                ERROR_KEY) err_key="${v}" ;;
                STATE) state="${v}" ;;
            esac
        done < <(PYTHONDONTWRITEBYTECODE=1 python3 -B "${WRITE_ERROR_RECORD}" reserve \
            --outdir "${OUTDIR}" \
            --run-id "${RUN_ID}" \
            --stage-id "${stg}" \
            --stage-name "${stg_name}" \
            --stage-action "${stg_action}" \
            --exit-code "${rc}" \
            --trap-source-file "${trap_src_file}" \
            --trap-source-line "${trap_src_line}" \
            --call-source-file "${call_src_file}" \
            --call-source-line "${call_src_line}" \
            --command "${final_cmd}" \
            --pid "${caller_pid}" 2>/dev/null || true)
        if [[ "${is_primary}" == true && -n "${err_id}" ]]; then
            _ACTIVE_ERROR_RECORD_PENDING=true
            _ACTIVE_ERROR_RECORD_ID="${err_id}"
            _ACTIVE_ERROR_RECORD_KEY="${err_key}"
            _ACTIVE_ERROR_RECORD_OUTDIR="${OUTDIR}"
        fi
    fi

    if [[ "${is_primary}" == true && -n "${err_id}" ]]; then
        local run_status_update_status="not-available"
        local rec_rc=0
        if record_pipeline_termination_state "${status}" "${rc}" "${err_id}"; then
            rec_rc=0
        else
            rec_rc=$?
        fi
        if (( rec_rc == 0 )); then
            run_status_update_status="updated"
        elif (( rec_rc == 1 )); then
            run_status_update_status="failed"
        else
            run_status_update_status="not-available"
        fi

        cleanup_safe_temporaries "${tmp_context}" || true

        local commit_out="" commit_rc=0 commit_state="" ck="" cv=""
        commit_out="$(PYTHONDONTWRITEBYTECODE=1 python3 -B "${WRITE_ERROR_RECORD}" commit \
            --outdir "${OUTDIR}" \
            --run-id "${RUN_ID}" \
            --error-id "${err_id}" \
            --error-key "${err_key}" \
            --stage-id "${stg}" \
            --stage-name "${stg_name}" \
            --stage-action "${stg_action}" \
            --exit-code "${rc}" \
            --signal "${sig}" \
            --trap-source-file "${trap_src_file}" \
            --trap-source-line "${trap_src_line}" \
            --call-source-file "${call_src_file}" \
            --call-source-line "${call_src_line}" \
            --function-name "${func_name}" \
            --command "${final_cmd}" \
            --log-path "${stg_log}" \
            --runtime "${runtime}" \
            --last-valid-checkpoint "${LAST_VALID_CHECKPOINT:-none}" \
            --last-valid-checkpoint-path "${LAST_VALID_CHECKPOINT_PATH:-none}" \
            --last-valid-product "${LAST_VALID_PRODUCT:-none}" \
            --last-valid-product-fingerprint "${LAST_VALID_PRODUCT_FINGERPRINT:-none}" \
            --message "${message}" \
            --status "${status}" \
            --run-status-update-status "${run_status_update_status}" \
            --pipeline-version "${PIPELINE_VERSION}" \
            --hostname "${PIPELINE_HOSTNAME}" \
            --pid "${caller_pid}" \
            --temporary-directory "${PIPELINE_RUN_TMPDIR:-none}" \
            --temporary-files-preserved "${TEMPORARY_FILES_PRESERVED:-false}" \
            --temporary-cleanup-status "${TEMPORARY_CLEANUP_STATUS:-not-applicable}" 2>/dev/null)" || commit_rc=$?

        while IFS='=' read -r ck cv; do
            [[ "${ck}" == "STATE" ]] && commit_state="${cv}"
        done <<< "${commit_out}"

        local fatal_line=""
        if [[ "${sig}" != "none" ]]; then
            printf -v fatal_line '[FATAL] %s | stage=%s | action=%s | exit=%s | signal=%s | line=%s | log=%s | last_checkpoint=%s' \
                "${err_id}" "${stg}" "${stg_action}" "${rc}" "${sig}" "${trap_src_line}" "${stg_log}" "${LAST_VALID_CHECKPOINT:-none}"
        else
            printf -v fatal_line '[FATAL] %s | stage=%s | action=%s | exit=%s | line=%s | log=%s | last_checkpoint=%s' \
                "${err_id}" "${stg}" "${stg_action}" "${rc}" "${trap_src_line}" "${stg_log}" "${LAST_VALID_CHECKPOINT:-none}"
        fi

        if (( commit_rc == 0 )) && [[ "${commit_state}" == "committed" ]]; then
            _ACTIVE_ERROR_RECORD_PENDING=false
            ERROR_ALREADY_RECORDED=1
            PIPELINE_TERMINATION_RECORDED=true
            printf '%s\n' "${fatal_line}" >&2
            if [[ "${tmp_context}" != "signal" && -n "${stg_log:-}" && "${stg_log}" != "unknown" && -f "${stg_log}" && ! -L "${stg_log}" ]]; then
                printf '%s\n' "${fatal_line}" >> "${stg_log}" 2>/dev/null || true
            fi
        else
            _rollback_owned_pending_error_record "${OUTDIR}" "${RUN_ID}" "${caller_pid}" || true
            _ACTIVE_ERROR_RECORD_PENDING=false
            printf '%s | persistence=rolled-back\n' "${fatal_line}" >&2
        fi
    else
        if [[ "${state}" == "pending" ]]; then
            _rollback_owned_pending_error_record "${OUTDIR}" "${RUN_ID}" "${caller_pid}" || true
        fi
        printf '[FATAL] %s | stage=%s | action=%s | exit=%s | signal=%s | line=%s | log=%s | last_checkpoint=%s\n' \
            "${err_id:-${RUN_ID}}" "${stg}" "${stg_action}" "${rc}" "${sig}" "${trap_src_line}" "${stg_log}" "${LAST_VALID_CHECKPOINT:-none}" >&2
    fi
    if (( _had_errexit )); then set -e; fi
    return 0
}

record_fallback_error() {
    local rc="$1"
    local owns_run_lock="${2:-false}"
    if (( rc == 0 )); then
        return 0
    fi
    if ! _can_persist_error_records "${owns_run_lock}"; then
        printf '[FATAL] [PRE-LOCK] stage=%s | action=%s | exit=%s | command=%s\n' \
            "${CURRENT_STAGE:-pipeline}" "${CURRENT_STAGE_ACTION:-unknown}" "${rc}" "${CURRENT_STAGE_COMMAND:-unknown}" >&2
        return 0
    fi

    local stg="${CURRENT_STAGE:-pipeline}"
    local stg_name="${CURRENT_STAGE_NAME:-$(stage_display_name "${stg}")}"
    local stg_action="${CURRENT_STAGE_ACTION:-unknown}"
    local stg_log="${CURRENT_STAGE_LOG:-$(stage_primary_log "${stg}")}"
    local runtime="${CURRENT_STAGE_RUNTIME:-unknown}"
    local final_cmd="${CURRENT_STAGE_COMMAND:-unknown}"

    local trap_src_file="${BASH_SOURCE[0]:-unknown}"
    local trap_src_line="${LINENO:-0}"
    local call_src_file="${CURRENT_COMMAND_SOURCE_FILE:-${trap_src_file}}"
    local call_src_line="${CURRENT_COMMAND_SOURCE_LINE:-${trap_src_line}}"

    _commit_or_rollback_error_record \
        "${stg}" "${stg_name}" "${stg_action}" "${rc}" "none" \
        "${trap_src_file}" "${trap_src_line}" "${call_src_file}" "${call_src_line}" \
        "record_fallback_error" "${final_cmd}" "${stg_log}" "${runtime}" \
        "failed" "Uncaught script termination fallback" "failure"
}

pipeline_error_handler() {
    local rc="$1"
    local line="$2"
    local trap_cmd="$3"

    # Never let subshells (including pipeline LHS subshells) run top-level ERR persistence
    if (( BASH_SUBSHELL > 0 )) || [[ -n "${_PIPELINE_ROOT_PID:-}" && "${BASHPID}" != "${_PIPELINE_ROOT_PID}" ]]; then
        return "${rc}"
    fi

    trap - ERR
    set +e
    local _owns_lock=false
    if _owns_pipeline_run_lock; then
        _owns_lock=true
    fi
    declare -F _cleanup_active_stage_children >/dev/null 2>&1 && _cleanup_active_stage_children || true
    declare -F _cleanup_external_bins_cache_transaction >/dev/null 2>&1 && _cleanup_external_bins_cache_transaction || true
    if [[ -n "${_F09B_STAGING_ACTIVE_STAGE:-}" ]] && declare -F _f09b_abort_stage_staging >/dev/null 2>&1; then
        _f09b_abort_stage_staging "${_F09B_STAGING_ACTIVE_STAGE}" "signal-${sig:-error-or-exit}" || true
    fi

    if (( ERROR_HANDLER_ACTIVE == 1 || ERROR_ALREADY_RECORDED == 1 )) || [[ "${PIPELINE_TERMINATION_RECORDED:-false}" == true ]]; then
        exit "${rc}"
    fi
    ERROR_HANDLER_ACTIVE=1

    local trap_src_file="${BASH_SOURCE[0]:-unknown}"
    local trap_src_line="${line}"
    local call_src_file="${CURRENT_COMMAND_SOURCE_FILE:-${trap_src_file}}"
    local call_src_line="${CURRENT_COMMAND_SOURCE_LINE:-${trap_src_line}}"
    local func_name="${FUNCNAME[1]:-${FUNCNAME[0]:-unknown}}"

    local stg="${CURRENT_STAGE:-pipeline}"
    local stg_name="${CURRENT_STAGE_NAME:-$(stage_display_name "${stg}")}"
    local stg_action="${CURRENT_STAGE_ACTION:-unknown}"
    local stg_log="${CURRENT_STAGE_LOG:-$(stage_primary_log "${stg}")}"
    local runtime="${CURRENT_STAGE_RUNTIME:-unknown}"

    local final_cmd="${CURRENT_STAGE_COMMAND:-}"
    if [[ -z "${final_cmd}" ]]; then
        final_cmd="$(sanitize_command "${trap_cmd}")"
    fi
    [[ -z "${final_cmd}" ]] && final_cmd="unknown"

    local status="failed"
    if [[ "${stg_action}" == "preflight" || "${stg}" == "pipeline" ]]; then
        status="preflight-failed"
    fi

    if ! _can_persist_error_records "${_owns_lock}"; then
        if [[ "${PLAN_MODE:-false}" == true || "${IS_PLAN_MODE:-false}" == true ]]; then
            printf '[FATAL] [PLAN] stage=%s | action=%s | exit=%s | line=%s | command=%s\n' \
                "${stg}" "${stg_action}" "${rc}" "${trap_src_line}" "${final_cmd}" >&2
        elif [[ "${DRY_RUN:-false}" == true ]]; then
            printf '[FATAL] [DRY-RUN] stage=%s | action=%s | exit=%s | line=%s | command=%s | would write errors.tsv in %s/logs/\n' \
                "${stg}" "${stg_action}" "${rc}" "${trap_src_line}" "${final_cmd}" "${OUTDIR}" >&2
        else
            printf '[FATAL] [PRE-LOCK] stage=%s | action=%s | exit=%s | line=%s | command=%s\n' \
                "${stg}" "${stg_action}" "${rc}" "${trap_src_line}" "${final_cmd}" >&2
        fi
        PIPELINE_TERMINATION_RECORDED=true
        declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true
        exit "${rc}"
    fi

    _commit_or_rollback_error_record \
        "${stg}" "${stg_name}" "${stg_action}" "${rc}" "none" \
        "${trap_src_file}" "${trap_src_line}" "${call_src_file}" "${call_src_line}" \
        "${func_name}" "${final_cmd}" "${stg_log}" "${runtime}" \
        "${status}" "Pipeline stage failure in ${stg}" "failure"

    declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true
    exit "${rc}"
}

pipeline_signal_handler() {
    local sig="$1"
    local rc="$2"

    trap - ERR
    # Absorb re-entrant signals during error commit/rollback and lock release (not SIG_IGN, so children reset on exec)
    trap ':' INT TERM HUP
    set +e
    local _owns_lock=false
    if _owns_pipeline_run_lock; then
        _owns_lock=true
    fi

    declare -F _cleanup_active_stage_children >/dev/null 2>&1 && _cleanup_active_stage_children || true
    declare -F _cleanup_external_bins_cache_transaction >/dev/null 2>&1 && _cleanup_external_bins_cache_transaction || true
    if [[ -n "${_F09B_STAGING_ACTIVE_STAGE:-}" ]] && declare -F _f09b_abort_stage_staging >/dev/null 2>&1; then
        _f09b_abort_stage_staging "${_F09B_STAGING_ACTIVE_STAGE}" "signal-${sig:-error-or-exit}" || true
    fi

    local status="terminated"
    [[ "${sig}" == "INT" ]] && status="interrupted"

    local stg="${CURRENT_STAGE:-pipeline}"
    local stg_name="${CURRENT_STAGE_NAME:-$(stage_display_name "${stg}")}"
    local stg_action="${CURRENT_STAGE_ACTION:-unknown}"
    local stg_log="${CURRENT_STAGE_LOG:-$(stage_primary_log "${stg}")}"
    local runtime="${CURRENT_STAGE_RUNTIME:-unknown}"
    local final_cmd="${CURRENT_STAGE_COMMAND:-unknown}"

    local trap_src_file="${BASH_SOURCE[0]:-unknown}"
    local trap_src_line="${LINENO:-0}"
    local call_src_file="${CURRENT_COMMAND_SOURCE_FILE:-${trap_src_file}}"
    local call_src_line="${CURRENT_COMMAND_SOURCE_LINE:-${trap_src_line}}"

    if [[ "${_PIPELINE_RUN_LOCK_CONTENTION:-false}" == true ]]; then
        printf '[FATAL] [LOCK-CONTENTION] stage=%s | action=%s | exit=%s | signal=%s | line=%s\n' \
            "${stg}" "${stg_action}" "${rc}" "${sig}" "${trap_src_line}" >&2
        PIPELINE_TERMINATION_RECORDED=true
        declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true
        exit "${rc}"
    fi

    if (( ERROR_ALREADY_RECORDED == 1 )); then
        declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true
        exit "${rc}"
    fi
    ERROR_HANDLER_ACTIVE=1

    if ! _can_persist_error_records "${_owns_lock}"; then
        if [[ "${PLAN_MODE:-false}" == true || "${IS_PLAN_MODE:-false}" == true ]]; then
            printf '[FATAL] [PLAN] stage=%s | action=%s | exit=%s | signal=%s | line=%s\n' \
                "${stg}" "${stg_action}" "${rc}" "${sig}" "${trap_src_line}" >&2
        elif [[ "${DRY_RUN:-false}" == true ]]; then
            printf '[FATAL] [DRY-RUN] stage=%s | action=%s | exit=%s | signal=%s | line=%s\n' \
                "${stg}" "${stg_action}" "${rc}" "${sig}" "${trap_src_line}" >&2
        else
            printf '[FATAL] [PRE-LOCK] stage=%s | action=%s | exit=%s | signal=%s | line=%s\n' \
                "${stg}" "${stg_action}" "${rc}" "${sig}" "${trap_src_line}" >&2
        fi
        PIPELINE_TERMINATION_RECORDED=true
        declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true
        exit "${rc}"
    fi

    _commit_or_rollback_error_record \
        "${stg}" "${stg_name}" "${stg_action}" "${rc}" "${sig}" \
        "${trap_src_file}" "${trap_src_line}" "${call_src_file}" "${call_src_line}" \
        "pipeline_signal_handler" "${final_cmd}" "${stg_log}" "${runtime}" \
        "${status}" "Pipeline interrupted by signal ${sig}" "signal"

    declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true
    exit "${rc}"
}

pipeline_exit_handler() {
    local rc="$1"
    trap - ERR
    set +e
    local _owns_lock=false
    if _owns_pipeline_run_lock; then
        _owns_lock=true
    fi
    declare -F _cleanup_active_stage_children >/dev/null 2>&1 && _cleanup_active_stage_children || true
    declare -F _cleanup_external_bins_cache_transaction >/dev/null 2>&1 && _cleanup_external_bins_cache_transaction || true
    if [[ -n "${_F09B_STAGING_ACTIVE_STAGE:-}" ]] && declare -F _f09b_abort_stage_staging >/dev/null 2>&1; then
        _f09b_abort_stage_staging "${_F09B_STAGING_ACTIVE_STAGE}" "signal-${sig:-error-or-exit}" || true
    fi

    if (( rc == 0 )); then
        declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true
        return 0
    fi
    if _is_read_only_pipeline_mode || [[ "${_PIPELINE_RUN_LOCK_CONTENTION:-false}" == true || "${_owns_lock}" != true ]] || [[ -z "${OUTDIR:-}" || ! -d "${OUTDIR}" ]]; then
        if [[ "${_ACTIVE_ERROR_RECORD_PENDING:-false}" == true ]]; then
            _rollback_owned_pending_error_record "${_ACTIVE_ERROR_RECORD_OUTDIR:-${OUTDIR:-}}" "${RUN_ID:-}" "${BASHPID}"
            _ACTIVE_ERROR_RECORD_PENDING=false
        fi
        declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true
        exit "${rc}"
    fi
    if (( ERROR_ALREADY_RECORDED == 1 )) || [[ "${PIPELINE_TERMINATION_RECORDED}" == true ]]; then
        if [[ "${_ACTIVE_ERROR_RECORD_PENDING:-false}" == true ]]; then
            _rollback_owned_pending_error_record "${_ACTIVE_ERROR_RECORD_OUTDIR:-${OUTDIR:-}}" "${RUN_ID:-}" "${BASHPID}"
            _ACTIVE_ERROR_RECORD_PENDING=false
        fi
        declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true
        exit "${rc}"
    fi

    record_fallback_error "${rc}" "${_owns_lock}"
    declare -F _release_pipeline_run_lock >/dev/null 2>&1 && _release_pipeline_run_lock || true
    exit "${rc}"
}

install_pipeline_traps() {
    _PIPELINE_ROOT_PID="${BASHPID}"
    trap 'pipeline_error_handler "$?" "$LINENO" "$BASH_COMMAND"' ERR
    trap 'pipeline_signal_handler INT 130' INT
    trap 'pipeline_signal_handler TERM 143' TERM
    trap 'pipeline_signal_handler HUP 129' HUP
    trap 'pipeline_exit_handler "$?"' EXIT
}

_f09b_stage_template_values_json() {
    local step="$1"
    case "${step}" in
        05b_metabinner)
            printf '{"min_contig_len": "%s"}\n' "${MIN_CONTIG_LEN}" ;;
        06_refinement)
            printf '{"completeness": "%s", "contamination": "%s"}\n' "${METAWRAP_COMPLETENESS}" "${METAWRAP_CONTAMINATION}" ;;
        *)
            printf '' ;;
    esac
}

_f09b_check_stage_recovery_readonly() {
    local step="$1"
    [[ -n "${OUTDIR:-}" && -d "${OUTDIR}/.staging" ]] || return 0
    local tpl_json="" insp_out="" cls=""
    local -a cmd=(python3 -B "${OUTPUT_PUBLICATION_SCRIPT}" inspect --outdir "${OUTDIR}" --stage "${step}" --run-id "${RUN_ID}")
    tpl_json="$(_f09b_stage_template_values_json "${step}")"
    [[ -n "${tpl_json}" ]] && cmd+=(--template-values "${tpl_json}")
    insp_out="$(PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" 2>/dev/null)" || return 1
    cls="$(PYTHONDONTWRITEBYTECODE=1 python3 -B -c 'import json, sys; print(json.load(sys.stdin).get("classification", "invalid-state"))' <<< "${insp_out}" 2>/dev/null || echo "invalid-state")"
    case "${cls}" in
        clean|staging-residual) return 0 ;;
        *) return 1 ;;
    esac
}

_f09b_enter_stage_staging() {
    local step="$1"
    [[ "${DRY_RUN:-false}" == true ]] && return 0
    local tpl_json="" prep_json="" prep_rc=0
    local -a cmd=(python3 -B "${OUTPUT_PUBLICATION_SCRIPT}" prepare --outdir "${OUTDIR}" --stage "${step}" --run-id "${RUN_ID}")
    tpl_json="$(_f09b_stage_template_values_json "${step}")"
    [[ -n "${tpl_json}" ]] && cmd+=(--template-values "${tpl_json}")

    if [[ -n "${_PIPELINE_RUN_LOCK_FD:-}" ]]; then
        cmd+=(--lock-fd 3)
        prep_json="$(PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" 3<&"${_PIPELINE_RUN_LOCK_FD}")" || prep_rc=$?
    else
        prep_json="$(PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}")" || prep_rc=$?
    fi
    if (( prep_rc != 0 )); then
        log_error "[F-09B] Failed to prepare isolated staging for stage ${step} (exit ${prep_rc})."
        return "${prep_rc}"
    fi

    local parsed_paths=""
    parsed_paths="$(PYTHONDONTWRITEBYTECODE=1 python3 -B -c '
import json, sys
doc = json.load(sys.stdin)
plan = doc["plan"]
units = plan["units"]
u1 = units[0]["staged_unit_dir_abs"]
u2 = units[1]["staged_unit_dir_abs"] if len(units) > 1 else ""
print("\t".join([plan["temp_root_abs"], u1, u2]))
' <<< "${prep_json}")" || return 3

    local tmp_root="" u1_dir="" u2_dir=""
    IFS=$'\t' read -r tmp_root u1_dir u2_dir <<< "${parsed_paths}"
    _F09B_STAGING_ACTIVE_STAGE="${step}"
    _F09B_STAGING_TEMP_ROOT="${tmp_root}"
    _F09B_STAGING_UNIT1_DIR="${u1_dir}"
    _F09B_STAGING_UNIT2_DIR="${u2_dir}"

    case "${step}" in
        01_fastp)
            _F09B_FINAL_QC_DIR="${QC_DIR}"
            QC_DIR="${u1_dir}"
            FASTP_CLEAN_SAMPLE_MANIFEST="${QC_DIR}/fastp_clean_samples.tsv"
            FASTP_CLEAN_SAMPLE_METADATA="${QC_DIR}/fastp_clean_samples.meta.json"
            ;;
        02_megahit)
            _F09B_FINAL_ASSEMBLY_DIR="${ASSEMBLY_DIR}"
            ASSEMBLY_DIR="${u1_dir}"
            ;;
        03_kraken2)
            _F09B_FINAL_KRAKEN2_DIR="${KRAKEN2_DIR}"
            KRAKEN2_DIR="${u1_dir}"
            ;;
        04_mapping)
            _F09B_FINAL_MAPPING_DIR="${MAPPING_DIR}"
            _F09B_FINAL_BINNING_DIR="${BINNING_DIR}"
            MAPPING_DIR="${u1_dir}"
            BINNING_DIR="${u2_dir}"
            ;;
        05a_vamb)
            _F09B_FINAL_VAMB_DIR="${VAMB_DIR}"
            VAMB_DIR="${u1_dir}"
            VAMB_ABUNDANCE_TSV="${VAMB_DIR}/vamb_abundance.tsv"
            VAMB_FINAL_BINS_DIR="${VAMB_DIR}/final_bins"
            ;;
        05b_metabinner)
            _F09B_FINAL_METABINNER_DIR="${METABINNER_DIR}"
            METABINNER_DIR="${u1_dir}"
            METABINNER_FINAL_BINS_DIR="${METABINNER_DIR}/final_bins"
            ;;
        05c_comebin)
            _F09B_FINAL_COMEBIN_DIR="${COMEBIN_DIR}"
            _F09B_FINAL_COMEBIN_BAM_DIR="${COMEBIN_BAM_DIR:-}"
            COMEBIN_DIR="${u1_dir}"
            COMEBIN_FINAL_BINS_DIR="${COMEBIN_DIR}/final_bins"
            ;;
        06_refinement)
            _F09B_FINAL_REFINEMENT_DIR="${REFINEMENT_DIR}"
            _F09B_FINAL_REFINED_BINS_DIR="${REFINED_BINS_DIR}"
            _F09B_FINAL_BINS_FOR_REASSEMBLY="${BINS_FOR_REASSEMBLY}"
            _F09B_FINAL_BINS_FOR_QC="${BINS_FOR_QC}"
            REFINEMENT_DIR="${u1_dir}"
            REFINED_BINS_DIR="${REFINEMENT_DIR}/metawrap_${METAWRAP_COMPLETENESS}_${METAWRAP_CONTAMINATION}_bins"
            [[ "${BINS_FOR_REASSEMBLY}" == "${_F09B_FINAL_REFINED_BINS_DIR}" ]] && BINS_FOR_REASSEMBLY="${REFINED_BINS_DIR}"
            [[ "${BINS_FOR_QC}" == "${_F09B_FINAL_REFINED_BINS_DIR}" ]] && BINS_FOR_QC="${REFINED_BINS_DIR}"
            ;;
        07_reassembly)
            _F09B_FINAL_REASSEMBLY_DIR="${REASSEMBLY_DIR}"
            REASSEMBLY_DIR="${u1_dir}"
            ;;
        08_checkm2)
            _F09B_FINAL_CHECKM2_DIR="${CHECKM2_DIR}"
            CHECKM2_DIR="${u1_dir}"
            ;;
        09_filter_mags)
            _F09B_FINAL_MAGS_DIR="${MAGS_DIR}"
            MAGS_DIR="${u1_dir}"
            MAG_FILTER_MANIFEST="${MAGS_DIR}/mag_filter_manifest.tsv"
            ;;
        10_gtdbtk)
            _F09B_FINAL_GTDBTK_DIR="${GTDBTK_DIR}"
            GTDBTK_DIR="${u1_dir}"
            ;;
        11_coverm)
            _F09B_FINAL_ABUNDANCE_DIR="${ABUNDANCE_DIR}"
            ABUNDANCE_DIR="${u1_dir}"
            ;;
        12a_taxonomy_summary|12b_mag_summary|12c_run_overview)
            _F09B_FINAL_SUMMARY_DIR="${SUMMARY_DIR}"
            SUMMARY_DIR="${tmp_root}/12_summary"
            mkdir -p "${SUMMARY_DIR}"
            ;;
    esac
    return 0
}

_f09b_prepare_stage_for_freeze() {
    local step="$1"
    case "${step}" in
        01_fastp)
            if [[ -f "${FASTP_CLEAN_SAMPLE_MANIFEST}" && -n "${_F09B_FINAL_QC_DIR}" ]]; then
                local staged_real final_real
                staged_real="$(realpath -m "${QC_DIR}")"
                final_real="$(realpath -m "${_F09B_FINAL_QC_DIR}")"
                PYTHONDONTWRITEBYTECODE=1 python3 -B - "${FASTP_CLEAN_SAMPLE_MANIFEST}" "${QC_DIR}" "${staged_real}" "${_F09B_FINAL_QC_DIR}" "${final_real}" <<'PY_REBASE_FASTP'
import os, sys
manifest_path, staged_dir, staged_real, final_dir, final_real = sys.argv[1:]
with open(manifest_path, "r", encoding="utf-8") as fh:
    lines = fh.read().splitlines()
out = [lines[0]] if lines else []
for ln in lines[1:]:
    if not ln.strip():
        continue
    cols = ln.split("\t")
    if len(cols) >= 7:
        for idx in (3, 5):
            val = cols[idx]
            if val.startswith(staged_dir + "/"):
                cols[idx] = final_dir + val[len(staged_dir):]
            elif val.startswith(staged_real + "/"):
                cols[idx] = final_dir + val[len(staged_real):]
        for idx in (4, 6):
            val = cols[idx]
            if val.startswith(staged_real + "/"):
                cols[idx] = final_real + val[len(staged_real):]
            elif val.startswith(staged_dir + "/"):
                cols[idx] = final_real + val[len(staged_dir):]
    out.append("\t".join(cols))
tmp_p = manifest_path + ".f09b_rebase"
with open(tmp_p, "w", encoding="utf-8") as fh:
    fh.write("\n".join(out) + "\n")
os.replace(tmp_p, manifest_path)
PY_REBASE_FASTP
                write_sample_manifest_metadata "${FASTP_CLEAN_SAMPLE_MANIFEST}" "${FASTP_CLEAN_SAMPLE_METADATA}" "fastp-clean" || return 1
            fi
            ;;
        02_megahit)
            if [[ -e "${ASSEMBLY_DIR}/megahit_raw" ]]; then
                mv -- "${ASSEMBLY_DIR}/megahit_raw" "${_F09B_STAGING_TEMP_ROOT}/megahit_raw"
            fi
            ;;
        05b_metabinner)
            [[ -e "${METABINNER_DIR}/synced_kmer_no_header.csv" ]] && mv -- "${METABINNER_DIR}/synced_kmer_no_header.csv" "${_F09B_STAGING_TEMP_ROOT}/synced_kmer_no_header.csv"
            [[ -L "${METABINNER_DIR}/assembly.fa" ]] && mv -- "${METABINNER_DIR}/assembly.fa" "${_F09B_STAGING_TEMP_ROOT}/assembly.fa"
            ;;
        05c_comebin)
            [[ -e "${COMEBIN_DIR}/external_bams" ]] && mv -- "${COMEBIN_DIR}/external_bams" "${_F09B_STAGING_TEMP_ROOT}/external_bams"
            ;;
        06_refinement)
            [[ -e "${REFINEMENT_DIR}/work_files" ]] && mv -- "${REFINEMENT_DIR}/work_files" "${_F09B_STAGING_TEMP_ROOT}/work_files"
            ;;
        07_reassembly)
            [[ -e "${REASSEMBLY_DIR}/work_files" ]] && mv -- "${REASSEMBLY_DIR}/work_files" "${_F09B_STAGING_TEMP_ROOT}/work_files"
            ;;
        09_filter_mags)
            if [[ -f "${MAG_FILTER_MANIFEST}" && -n "${_F09B_FINAL_MAGS_DIR}" ]]; then
                PYTHONDONTWRITEBYTECODE=1 python3 -B - "${MAG_FILTER_MANIFEST}" "${MAGS_DIR}" "${_F09B_FINAL_MAGS_DIR}" <<'PY_REBASE_MAG'
import csv, os, sys
mpath, sdir, fdir = sys.argv[1:]
with open(mpath, "r", newline="", encoding="utf-8") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    fnames = reader.fieldnames or []
    rows = list(reader)
for row in rows:
    op = row.get("output_path", "")
    if op and op.startswith(sdir + "/"):
        row["output_path"] = os.path.join(fdir, os.path.basename(op))
tmp_p = mpath + ".f09b_rebase"
with open(tmp_p, "w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=fnames, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
os.replace(tmp_p, mpath)
PY_REBASE_MAG
            fi
            ;;
        10_gtdbtk)
            [[ -e "${GTDBTK_DIR}/tmp" ]] && mv -- "${GTDBTK_DIR}/tmp" "${_F09B_STAGING_TEMP_ROOT}/tmp"
            ;;
        12a_taxonomy_summary)
            [[ -f "${SUMMARY_DIR}/taxonomy_summary.meta.json" ]] && mv -- "${SUMMARY_DIR}/taxonomy_summary.meta.json" "${_F09B_STAGING_UNIT1_DIR}/taxonomy_summary.meta.json"
            [[ -f "${SUMMARY_DIR}/taxonomy_summary.tsv" ]] && mv -- "${SUMMARY_DIR}/taxonomy_summary.tsv" "${_F09B_STAGING_UNIT2_DIR}/taxonomy_summary.tsv"
            ;;
        12b_mag_summary)
            [[ -f "${SUMMARY_DIR}/mag_summary.meta.json" ]] && mv -- "${SUMMARY_DIR}/mag_summary.meta.json" "${_F09B_STAGING_UNIT1_DIR}/mag_summary.meta.json"
            [[ -f "${SUMMARY_DIR}/mag_summary.tsv" ]] && mv -- "${SUMMARY_DIR}/mag_summary.tsv" "${_F09B_STAGING_UNIT2_DIR}/mag_summary.tsv"
            ;;
        12c_run_overview)
            [[ -f "${SUMMARY_DIR}/run_overview.meta.json" ]] && mv -- "${SUMMARY_DIR}/run_overview.meta.json" "${_F09B_STAGING_UNIT1_DIR}/run_overview.meta.json"
            [[ -f "${SUMMARY_DIR}/run_overview.tsv" ]] && mv -- "${SUMMARY_DIR}/run_overview.tsv" "${_F09B_STAGING_UNIT2_DIR}/run_overview.tsv"
            ;;
    esac
    return 0
}

_f09b_restore_stage_vars() {
    local step="$1"
    case "${step}" in
        01_fastp)
            if [[ -n "${_F09B_FINAL_QC_DIR}" ]]; then
                QC_DIR="${_F09B_FINAL_QC_DIR}"
                FASTP_CLEAN_SAMPLE_MANIFEST="${QC_DIR}/fastp_clean_samples.tsv"
                FASTP_CLEAN_SAMPLE_METADATA="${QC_DIR}/fastp_clean_samples.meta.json"
                ACTIVE_READS_DIR="$(realpath -m "${QC_DIR}/trimmed")"
                if [[ -s "${FASTP_CLEAN_SAMPLE_MANIFEST}" ]]; then
                    load_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES >/dev/null 2>&1 || true
                    CLEAN_R1_FILES=("${ACTIVE_R1_FILES[@]}")
                    CLEAN_R2_FILES=("${ACTIVE_R2_FILES[@]}")
                fi
                _F09B_FINAL_QC_DIR=""
            fi
            ;;
        02_megahit)
            if [[ -n "${_F09B_FINAL_ASSEMBLY_DIR}" ]]; then
                ASSEMBLY_DIR="${_F09B_FINAL_ASSEMBLY_DIR}"
                CONTIGS="${ASSEMBLY_DIR}/final.contigs.fa"
                _F09B_FINAL_ASSEMBLY_DIR=""
            fi
            ;;
        03_kraken2)
            [[ -n "${_F09B_FINAL_KRAKEN2_DIR}" ]] && KRAKEN2_DIR="${_F09B_FINAL_KRAKEN2_DIR}"
            _F09B_FINAL_KRAKEN2_DIR=""
            ;;
        04_mapping)
            if [[ -n "${_F09B_FINAL_MAPPING_DIR}" ]]; then
                MAPPING_DIR="${_F09B_FINAL_MAPPING_DIR}"
                BINNING_DIR="${_F09B_FINAL_BINNING_DIR}"
                DEPTH_FILE="${BINNING_DIR}/depth_matrix.txt"
                BAM_DIR_ACTIVE="${MAPPING_DIR}"
                JGI_DEPTH_FILE_ACTIVE="${DEPTH_FILE}"
                if [[ -d "${MAPPING_DIR}" ]]; then
                    collect_files_by_pattern "${MAPPING_DIR}" "*_sorted.bam" SORTED_BAMS 2>/dev/null || true
                fi
                _F09B_FINAL_MAPPING_DIR=""
                _F09B_FINAL_BINNING_DIR=""
            fi
            ;;
        05a_vamb)
            if [[ -n "${_F09B_FINAL_VAMB_DIR}" ]]; then
                VAMB_DIR="${_F09B_FINAL_VAMB_DIR}"
                VAMB_ABUNDANCE_TSV="${VAMB_DIR}/vamb_abundance.tsv"
                VAMB_FINAL_BINS_DIR="${VAMB_DIR}/final_bins"
                _F09B_FINAL_VAMB_DIR=""
            fi
            ;;
        05b_metabinner)
            if [[ -n "${_F09B_FINAL_METABINNER_DIR}" ]]; then
                METABINNER_DIR="${_F09B_FINAL_METABINNER_DIR}"
                METABINNER_FINAL_BINS_DIR="${METABINNER_DIR}/final_bins"
                _F09B_FINAL_METABINNER_DIR=""
            fi
            ;;
        05c_comebin)
            if [[ -n "${_F09B_FINAL_COMEBIN_DIR}" ]]; then
                COMEBIN_DIR="${_F09B_FINAL_COMEBIN_DIR}"
                COMEBIN_FINAL_BINS_DIR="${COMEBIN_DIR}/final_bins"
                COMEBIN_BAM_DIR="${_F09B_FINAL_COMEBIN_BAM_DIR:-}"
                _F09B_FINAL_COMEBIN_DIR=""
                _F09B_FINAL_COMEBIN_BAM_DIR=""
            fi
            ;;
        06_refinement)
            if [[ -n "${_F09B_FINAL_REFINEMENT_DIR}" ]]; then
                REFINEMENT_DIR="${_F09B_FINAL_REFINEMENT_DIR}"
                REFINED_BINS_DIR="${_F09B_FINAL_REFINED_BINS_DIR}"
                BINS_FOR_REASSEMBLY="${_F09B_FINAL_BINS_FOR_REASSEMBLY}"
                BINS_FOR_QC="${_F09B_FINAL_BINS_FOR_QC}"
                _F09B_FINAL_REFINEMENT_DIR=""
                _F09B_FINAL_REFINED_BINS_DIR=""
                _F09B_FINAL_BINS_FOR_REASSEMBLY=""
                _F09B_FINAL_BINS_FOR_QC=""
            fi
            ;;
        07_reassembly)
            [[ -n "${_F09B_FINAL_REASSEMBLY_DIR}" ]] && REASSEMBLY_DIR="${_F09B_FINAL_REASSEMBLY_DIR}"
            _F09B_FINAL_REASSEMBLY_DIR=""
            ;;
        08_checkm2)
            [[ -n "${_F09B_FINAL_CHECKM2_DIR}" ]] && CHECKM2_DIR="${_F09B_FINAL_CHECKM2_DIR}"
            _F09B_FINAL_CHECKM2_DIR=""
            ;;
        09_filter_mags)
            if [[ -n "${_F09B_FINAL_MAGS_DIR}" ]]; then
                MAGS_DIR="${_F09B_FINAL_MAGS_DIR}"
                MAG_FILTER_MANIFEST="${MAGS_DIR}/mag_filter_manifest.tsv"
                HQ_BINS_DIR="${MAGS_DIR}"
                _F09B_FINAL_MAGS_DIR=""
            fi
            ;;
        10_gtdbtk)
            [[ -n "${_F09B_FINAL_GTDBTK_DIR}" ]] && GTDBTK_DIR="${_F09B_FINAL_GTDBTK_DIR}"
            _F09B_FINAL_GTDBTK_DIR=""
            ;;
        11_coverm)
            [[ -n "${_F09B_FINAL_ABUNDANCE_DIR}" ]] && ABUNDANCE_DIR="${_F09B_FINAL_ABUNDANCE_DIR}"
            _F09B_FINAL_ABUNDANCE_DIR=""
            ;;
        12a_taxonomy_summary|12b_mag_summary|12c_run_overview)
            [[ -n "${_F09B_FINAL_SUMMARY_DIR}" ]] && SUMMARY_DIR="${_F09B_FINAL_SUMMARY_DIR}"
            _F09B_FINAL_SUMMARY_DIR=""
            ;;
    esac
    _F09B_STAGING_ACTIVE_STAGE=""
    _F09B_STAGING_TEMP_ROOT=""
    _F09B_STAGING_UNIT1_DIR=""
    _F09B_STAGING_UNIT2_DIR=""
}

_f09b_abort_stage_staging() {
    local step="$1" reason="${2:-stage-failed}"
    if [[ -n "${OUTDIR:-}" && -d "${OUTDIR}" ]]; then
        PYTHONDONTWRITEBYTECODE=1 python3 -B "${OUTPUT_PUBLICATION_SCRIPT}" abort \
            --outdir "${OUTDIR}" --stage "${step}" --run-id "${RUN_ID}" --reason "${reason}" >/dev/null 2>&1 || true
    fi
    _f09b_restore_stage_vars "${step}"
}

_f09b_publish_stage_units() {
    local step="$1"
    _f09b_prepare_stage_for_freeze "${step}" || return 1
    local tpl_json="" pub_rc=0
    local -a cmd=(python3 -B "${OUTPUT_PUBLICATION_SCRIPT}" publish --outdir "${OUTDIR}" --stage "${step}" --run-id "${RUN_ID}")
    tpl_json="$(_f09b_stage_template_values_json "${step}")"
    [[ -n "${tpl_json}" ]] && cmd+=(--template-values "${tpl_json}")
    if [[ -n "${_PIPELINE_RUN_LOCK_FD:-}" ]]; then
        cmd+=(--lock-fd 3)
        PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" 3<&"${_PIPELINE_RUN_LOCK_FD}" >/dev/null || pub_rc=$?
    else
        PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" >/dev/null || pub_rc=$?
    fi
    return "${pub_rc}"
}

_f09b_publish_stage_checkpoints() {
    local step="$1" cfg_payload="$2"
    if [[ "${_F09B_STAGING_ACTIVE_STAGE:-}" == "${step}" || -f "${OUTDIR}/.staging/${RUN_ID}/${step}/publication-state.json" ]]; then
        local ck_rc=0
        local -a cmd=(python3 -B "${OUTPUT_PUBLICATION_SCRIPT}" publish-checkpoints --outdir "${OUTDIR}" --stage "${step}" --run-id "${RUN_ID}" --config-file - --cleanup-staging)
        if [[ -n "${_PIPELINE_RUN_LOCK_FD:-}" ]]; then
            cmd+=(--lock-fd 3)
            PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" 3<&"${_PIPELINE_RUN_LOCK_FD}" <<< "${cfg_payload}" >/dev/null || ck_rc=$?
        else
            PYTHONDONTWRITEBYTECODE=1 "${cmd[@]}" <<< "${cfg_payload}" >/dev/null || ck_rc=$?
        fi
        return "${ck_rc}"
    fi
    # Standalone atomic .config -> fsync -> .done -> fsync fallback when mark_done is invoked outside run_stage
    PYTHONDONTWRITEBYTECODE=1 python3 -B -c '
import os, sys
sys.path.insert(0, sys.argv[4])
import output_publication as op
ckpt_dir, step, outdir = sys.argv[1:4]
cfg_data = sys.stdin.buffer.read()
os.makedirs(ckpt_dir, exist_ok=True)
outdir_real = os.path.realpath(os.path.abspath(outdir))
op.atomic_write_bytes(os.path.join(ckpt_dir, f"{step}.config"), cfg_data, outdir_real=outdir_real)
op.atomic_write_bytes(os.path.join(ckpt_dir, f"{step}.done"), b"", outdir_real=outdir_real)
' "${CHECKPOINT_DIR}" "${step}" "${OUTDIR}" "${PIPELINE_SCRIPTS_DIR}" <<< "${cfg_payload}"
}

mark_done() {
    local step="$1" tool key dbkey=""
    local -a stage_tools=()

    if [[ "${DRY_RUN}" == true ]]; then
        describe_step_validations "${step}"
        log_info "[Step ${step}] Dry-run: checkpoint not written."
        STAGE_FINAL_STATUS["${step}"]=dry-run
        return 0
    fi

    if [[ "${PLAN_IS_FROZEN:-false}" != true || -z "${STAGE_FROZEN_EXTERNAL_STATUS[$step]:-}" ]]; then
        log_error "[Lifecycle] Refusing to write checkpoint for ${step}: frozen lifecycle state is missing."
        exit 3
    fi

    case "${STAGE_FROZEN_EXTERNAL_STATUS[$step]}" in
        none)
            if [[ -n "${STAGE_FROZEN_EXTERNAL[$step]:-}" ]]; then
                log_error "[Lifecycle] Refusing to write checkpoint for ${step}: external-input status is none but frozen fingerprint is non-empty."
                exit 3
            fi ;;
        resolved)
            if [[ -z "${STAGE_FROZEN_EXTERNAL[$step]:-}" || "${STAGE_FROZEN_EXTERNAL[$step]}" == unknown ]]; then
                log_error "[Lifecycle] Refusing to write checkpoint for ${step}: external-input status is resolved but frozen fingerprint is missing."
                exit 3
            fi ;;
        *)
            log_error "[Lifecycle] Refusing to write checkpoint for ${step}: unresolved external-input status '${STAGE_FROZEN_EXTERNAL_STATUS[$step]}'."
            exit 3 ;;
    esac

    mapfile -t stage_tools < <(inventory_stage_tools "${step}")
    for tool in "${stage_tools[@]}"; do
        key="${step}|${tool}"
        if [[ -z "${ID_STATUS[$key]:-}" ]]; then
            log_error "[Lifecycle] Refusing to write checkpoint for ${step}: tool identity registry entry missing for ${key}."
            exit 3
        fi
        if [[ "${ID_STATUS[$key]}" == unavailable || "${ID_STATUS[$key]}" == not-configured || "${ID_STATUS[$key]}" == not-applicable ]]; then
            log_error "[Lifecycle] Refusing to write checkpoint for ${step}: ${tool} identity status is '${ID_STATUS[$key]}'."
            exit 3
        fi
        if [[ "${ID_VERSION[$key]:-unknown}" == unknown && \
              "${ID_RUNTIME_FINGERPRINT[$key]:-unknown}" == unknown ]]; then
            log_error "[Lifecycle] Refusing to write checkpoint for ${step}: ${tool} has neither a reliable version nor a functional fingerprint."
            exit 3
        fi
    done

    case "${step}" in
        03_kraken2) dbkey="${step}|kraken2-bracken" ;;
        08_checkm2) dbkey="${step}|checkm2" ;;
        10_gtdbtk) dbkey="${step}|gtdbtk" ;;
    esac
    if [[ -n "${dbkey}" ]]; then
        if [[ -z "${ID_DATABASE_STATUS[$dbkey]:-}" ]]; then
            log_error "[Lifecycle] Refusing to write checkpoint for ${step}: database identity registry entry missing for ${dbkey}."
            exit 3
        fi
        if [[ "${ID_DATABASE_STATUS[$dbkey]}" != available ]]; then
            log_error "[Lifecycle] Refusing to write checkpoint for ${step}: database status is '${ID_DATABASE_STATUS[$dbkey]}'."
            exit 3
        fi
        if [[ "${ID_DATABASE_FINGERPRINT[$dbkey]:-unknown}" == unknown && \
              "${ID_DATABASE_RELEASE[$dbkey]:-unknown}" == unknown ]]; then
            log_error "[Lifecycle] Refusing to write checkpoint for ${step}: database has neither a resolved fingerprint nor a release identifier."
            exit 3
        fi
    fi

    verify_stage_preconditions "${step}" || return 1

    if [[ "${_F09B_STAGING_ACTIVE_STAGE:-}" == "${step}" ]]; then
        local _f09b_pub_rc=0
        _f09b_publish_stage_units "${step}" || _f09b_pub_rc=$?
        _f09b_restore_stage_vars "${step}"
        if (( _f09b_pub_rc != 0 )); then
            log_error "[Step ${step}] Staged validation or atomic publication failed (exit ${_f09b_pub_rc}); checkpoint not written."
            return "${_f09b_pub_rc}"
        fi
    fi

    validate_step_products "${step}" || return 1

    local _f09b_cfg_manifest=""
    _f09b_cfg_manifest="$(checkpoint_config_manifest "${step}")" || return 1
    _f09b_publish_stage_checkpoints "${step}" "${_f09b_cfg_manifest}" || return $?
    STAGE_CHECKPOINT_WRITTEN["${step}"]=true

    local main_prod="none" prod_fp="none"
    case "${step}" in
        01_fastp) main_prod="${FASTP_CLEAN_SAMPLE_MANIFEST:-none}" ;;
        02_megahit) main_prod="${CONTIGS:-none}" ;;
        03_kraken2) main_prod="${KRAKEN2_DIR}" ;;
        04_mapping) main_prod="${DEPTH_FILE:-none}" ;;
        05a_vamb) main_prod="${VAMB_DIR}/final_bins" ;;
        05b_metabinner) main_prod="${METABINNER_DIR}/final_bins" ;;
        05c_comebin) main_prod="${COMEBIN_DIR}/final_bins" ;;
        06_refinement) main_prod="${REFINED_BINS_DIR:-none}" ;;
        07_reassembly) main_prod="${REASSEMBLY_DIR}" ;;
        08_checkm2) main_prod="${CHECKM2_DIR}/quality_report.tsv" ;;
        09_filter_mags) main_prod="${MAGS_DIR}" ;;
        10_gtdbtk) main_prod="${GTDBTK_DIR}" ;;
        11_coverm) main_prod="${ABUNDANCE_DIR}" ;;
        12a_taxonomy_summary) main_prod="${SUMMARY_DIR}/taxonomy_summary.tsv" ;;
        12b_mag_summary) main_prod="${SUMMARY_DIR}/mag_summary.tsv" ;;
        12c_run_overview) main_prod="${SUMMARY_DIR}/run_overview.tsv" ;;
        *) main_prod="none" ;;
    esac
    if [[ -n "${main_prod}" && -f "${main_prod}" ]]; then
        prod_fp="$(sha256sum "${main_prod}" 2>/dev/null | awk '{print $1}')"
    elif [[ -n "${main_prod}" && -d "${main_prod}" ]]; then
        prod_fp="$(stage_primary_output_fingerprint "${step}")"
        [[ -z "${prod_fp}" || "${prod_fp}" == "NA" ]] && prod_fp="none"
    fi

    set_last_valid_checkpoint "${step}" "${CHECKPOINT_DIR}/${step}.done" "${main_prod}" "${prod_fp:-none}"
    set_last_valid_product "${main_prod}" "${prod_fp:-none}"
    log_info "[Step ${step}] Checkpoint written."
}

# ── Directory Layout ──────────────────────────────────────────────────────────
QC_DIR="${OUTDIR}/01_qc"
ASSEMBLY_DIR="${OUTDIR}/02_assembly"
KRAKEN2_DIR="${OUTDIR}/03_kraken2"
MAPPING_DIR="${OUTDIR}/04_mapping"
BINNING_DIR="${OUTDIR}/05_binning"
VAMB_DIR="${BINNING_DIR}/vamb"
VAMB_ABUNDANCE_TSV="${VAMB_DIR}/vamb_abundance.tsv"
METABINNER_DIR="${BINNING_DIR}/metabinner"
COMEBIN_DIR="${BINNING_DIR}/comebin"
REFINEMENT_DIR="${OUTDIR}/06_refinement"
VAMB_FINAL_BINS_DIR="${VAMB_DIR}/final_bins"
METABINNER_FINAL_BINS_DIR="${METABINNER_DIR}/final_bins"
COMEBIN_FINAL_BINS_DIR="${COMEBIN_DIR}/final_bins"
REFINED_BINS_DIR="${REFINEMENT_DIR}/metawrap_${METAWRAP_COMPLETENESS}_${METAWRAP_CONTAMINATION}_bins"
EXTERNAL_BINS_CACHE_ROOT="${OUTDIR}/00_inputs/external_bins"
EXTERNAL_BINS_CURRENT="${EXTERNAL_BINS_CACHE_ROOT}/current"
EXTERNAL_FINAL_BINS_DIR="${EXTERNAL_BINS_CURRENT}/final_bins"
EXTERNAL_BINS_MANIFEST="${EXTERNAL_BINS_CURRENT}/external_bins_manifest.tsv"
REASSEMBLY_DIR="${OUTDIR}/07_reassembly"
CHECKM2_DIR="${OUTDIR}/08_checkm2"
MAGS_DIR="${OUTDIR}/09_mags"
MAG_FILTER_MANIFEST="${MAGS_DIR}/mag_filter_manifest.tsv"
GTDBTK_DIR="${OUTDIR}/10_gtdbtk"
ABUNDANCE_DIR="${OUTDIR}/11_abundance"
SUMMARY_DIR="${OUTDIR}/12_summary"
LOGS_DIR="${OUTDIR}/logs"
CHECKPOINT_DIR="${OUTDIR}/.checkpoints"
TMPSCRIPTS_DIR="${OUTDIR}/logs/mamba_scripts"
DISK_SPACE_CURRENT_TSV="${LOGS_DIR}/disk_space.current.tsv"
DISK_SPACE_TSV="${LOGS_DIR}/disk_space.tsv"
DISK_PREFLIGHT_STATUS="pending"
DISK_WARNING_COUNT=0
OUTDIR_FS_ID=""
TMPDIR_FS_ID=""
SHARED_CAPACITY_FS="unknown"

# Install full traps now that directories and error system are initialized
install_pipeline_traps

# ── Global State Variables ────────────────────────────────────────────────────
CONTIGS=""
CLEAN_R1_FILES=()
CLEAN_R2_FILES=()
SORTED_BAMS=()
ACTIVE_BAMS=()
ACTIVE_BAM_INDEXES=()
ACTIVE_BAM_SAMPLE_IDS=()
INPUT_SAMPLE_IDS=()
INPUT_R1_FILES=()
INPUT_R2_FILES=()
DEPTH_FILE=""
BINS_FOR_QC=""
BINS_FOR_REASSEMBLY=""
SAMPLE_MANIFESTS_DIR="${OUTDIR}/00_inputs/manifests"
RAW_SAMPLE_MANIFEST="${SAMPLE_MANIFESTS_DIR}/raw_samples.tsv"
RAW_SAMPLE_METADATA="${SAMPLE_MANIFESTS_DIR}/raw_samples.meta.json"
EXTERNAL_CLEAN_SAMPLE_MANIFEST="${SAMPLE_MANIFESTS_DIR}/external_clean_samples.tsv"
EXTERNAL_CLEAN_SAMPLE_METADATA="${SAMPLE_MANIFESTS_DIR}/external_clean_samples.meta.json"
FASTP_CLEAN_SAMPLE_MANIFEST="${QC_DIR}/fastp_clean_samples.tsv"
FASTP_CLEAN_SAMPLE_METADATA="${QC_DIR}/fastp_clean_samples.meta.json"
HQ_BINS_DIR=""
BINNING_RESOLUTION_ERRORS=0
# Resource detection state (populated by detect_resources)
_PHYS_CORES=0
_PHYS_MEM_GB=0

STAGE_IDS=(01_fastp 03_kraken2 02_megahit 04_mapping 05a_vamb 05b_metabinner 05c_comebin
           06_refinement 07_reassembly 08_checkm2 09_filter_mags 10_gtdbtk 11_coverm
           12a_taxonomy_summary 12b_mag_summary 12c_run_overview)

_reg_stage() {
    local sid="$1" ord="$2" fn="$3" en_src="$4" appl_res="$5" deps="$6" alts="$7" prods="$8" rt_req="$9" db_req="${10}" ckpt="${11}" ext_kind="${12}"
    STAGE_DISPLAY_ORDER_MAP["${sid}"]="${ord}"
    STAGE_REG_FUNC["${sid}"]="${fn}"
    STAGE_REG_ENABLE_SRC["${sid}"]="${en_src}"
    STAGE_REG_APPL_RESOLVER["${sid}"]="${appl_res}"
    STAGE_REG_STATIC_DEPS["${sid}"]="${deps}"
    STAGE_REG_ALT_INPUTS["${sid}"]="${alts}"
    STAGE_REG_PRODUCTS["${sid}"]="${prods}"
    STAGE_REG_RUNTIME_REQ["${sid}"]="${rt_req}"
    STAGE_REG_DB_REQ["${sid}"]="${db_req}"
    STAGE_REG_CKPT_SUPPORT["${sid}"]="${ckpt}"
    STAGE_REG_EXT_INPUT_KIND["${sid}"]="${ext_kind}"
}

init_stage_registry() {
    STAGE_DISPLAY_ORDER_MAP=()
    STAGE_REG_FUNC=()
    STAGE_REG_ENABLE_SRC=()
    STAGE_REG_APPL_RESOLVER=()
    STAGE_REG_STATIC_DEPS=()
    STAGE_REG_ALT_INPUTS=()
    STAGE_REG_PRODUCTS=()
    STAGE_REG_RUNTIME_REQ=()
    STAGE_REG_DB_REQ=()
    STAGE_REG_CKPT_SUPPORT=()
    STAGE_REG_EXT_INPUT_KIND=()

    _reg_stage 01_fastp              1  step_01_fastp              "RUN_FASTP"                      resolve_stage_applicability "none"                                          "clean_reads_dir"                                    "clean_reads,fastp_sample_manifest"   fastp      none       true reads_dir
    _reg_stage 03_kraken2            2  step_03_kraken2_bracken    "RUN_KRAKEN2"                    resolve_stage_applicability "01_fastp"                                      "clean_reads_dir,reads_dir"                          "kraken2_reports"                     kraken2    kraken2_db true clean_reads_dir
    _reg_stage 02_megahit            3  step_02_megahit            "RUN_MEGAHIT"                    resolve_stage_applicability "01_fastp"                                      "assembly_in,clean_reads_dir,reads_dir"              "contigs_fasta"                       megahit    none       true clean_reads_dir
    _reg_stage 04_mapping            4  step_04_mapping_depth      "RUN_MAPPING"                    resolve_stage_applicability "01_fastp,02_megahit"                           "bam_dir,bam_manifest,jgi_depth_file,assembly_in,clean_reads_dir" "bam_files,jgi_depth_tsv" mapping none true assembly_in
    _reg_stage 05a_vamb              5  step_05a_vamb              "RUN_BINNING+BINNER_VAMB"        resolve_stage_applicability "02_megahit,04_mapping"                         "assembly_in,jgi_depth_file,bam_dir,bins_dir"        "vamb_bins"                           vamb       none       true jgi_depth_file
    _reg_stage 05b_metabinner        6  step_05b_metabinner        "RUN_BINNING+BINNER_METABINNER"  resolve_stage_applicability "02_megahit,04_mapping"                         "assembly_in,jgi_depth_file,bam_dir,bins_dir"        "metabinner_bins"                     metabinner none       true jgi_depth_file
    _reg_stage 05c_comebin           7  step_05c_comebin           "RUN_BINNING+BINNER_COMEBIN"     resolve_stage_applicability "02_megahit,04_mapping"                         "assembly_in,bam_manifest,bam_dir,bins_dir"          "comebin_bins"                        comebin    none       true bam_manifest
    _reg_stage 06_refinement         8  step_06_bin_refinement     "RUN_BINNING+REFINEMENT_MODE"    resolve_stage_applicability "05a_vamb,05b_metabinner,05c_comebin"           "bins_dir"                                           "refined_bins"                        refinement none       true none
    _reg_stage 07_reassembly         9  step_07_reassembly         "RUN_REASSEMBLY"                 resolve_stage_applicability "01_fastp,06_refinement"                        "bins_dir,clean_reads_dir"                           "reassembled_bins"                    reassembly none       true bins_dir
    _reg_stage 08_checkm2            10 step_08_checkm2            "RUN_CHECKM2"                    resolve_stage_applicability "07_reassembly"                                 "bins_dir"                                           "checkm2_quality_report"              checkm2    checkm2_db true bins_dir
    _reg_stage 09_filter_mags        11 step_09_filter_mags        "RUN_MAG_FILTERING"              resolve_stage_applicability "08_checkm2"                                    "none"                                               "filtered_mags,mag_filter_manifest"   python     none       true none
    _reg_stage 10_gtdbtk             12 step_10_gtdbtk             "RUN_GTDBTK"                     resolve_stage_applicability "09_filter_mags"                                "none"                                               "gtdbtk_summary"                      gtdbtk     gtdbtk_db  true none
    _reg_stage 11_coverm             13 step_11_coverm             "RUN_COVERM"                     resolve_stage_applicability "01_fastp,09_filter_mags"                       "clean_reads_dir"                                    "coverm_abundance_tsv"                coverm     none       true clean_reads_dir
    _reg_stage 12a_taxonomy_summary  14 step_12a_taxonomy_summary  "RUN_SUMMARY+RUN_TAXONOMY_SUMMARY" resolve_stage_applicability "03_kraken2"                                  "none"                                               "taxonomy_summary_tsv"                python     none       true none
    _reg_stage 12b_mag_summary       15 step_12b_mag_summary       "RUN_SUMMARY+RUN_MAG_SUMMARY"    resolve_stage_applicability "08_checkm2,09_filter_mags,10_gtdbtk,11_coverm" "none"                                               "mag_summary_tsv"                     python     none       true none
    _reg_stage 12c_run_overview      16 step_12c_run_overview      "RUN_SUMMARY+RUN_RUN_OVERVIEW"   resolve_stage_applicability "12a_taxonomy_summary,12b_mag_summary"          "none"                                               "run_overview_tsv"                    python     none       true none
}

init_stage_registry

emit_bash_stage_registry_tsv() {
    (( ${#STAGE_DISPLAY_ORDER_MAP[@]} > 0 )) || init_stage_registry
    local id fn
    for id in "${STAGE_IDS[@]}"; do
        printf 'STAGE\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "${id}" \
            "${STAGE_DISPLAY_ORDER_MAP[$id]:-}" \
            "${STAGE_REG_FUNC[$id]:-}" \
            "${STAGE_REG_ENABLE_SRC[$id]:-}" \
            "${STAGE_REG_APPL_RESOLVER[$id]:-}" \
            "${STAGE_REG_STATIC_DEPS[$id]:-none}" \
            "${STAGE_REG_ALT_INPUTS[$id]:-none}" \
            "${STAGE_REG_PRODUCTS[$id]:-none}" \
            "${STAGE_REG_RUNTIME_REQ[$id]:-none}" \
            "${STAGE_REG_DB_REQ[$id]:-none}" \
            "${STAGE_REG_CKPT_SUPPORT[$id]:-false}" \
            "${STAGE_REG_EXT_INPUT_KIND[$id]:-none}"
        fn="${STAGE_REG_FUNC[$id]:-}"
        if [[ -n "${fn}" ]] && declare -F "${fn}" >/dev/null 2>&1; then
            printf 'FUNC\t%s\n' "${fn}"
        fi
        if [[ "${STAGE_REG_CKPT_SUPPORT[$id]:-false}" == true ]]; then
            printf 'CKPT\t%s\n' "${id}"
        fi
    done
    local extra_ckpt
    for extra_ckpt in ${STAGE_REG_EXTRA_CKPT_IDS:-}; do
        [[ -n "${extra_ckpt}" ]] && printf 'CKPT\t%s\n' "${extra_ckpt}"
    done
    local bins_owner="08_checkm2"
    [[ "${RUN_REASSEMBLY:-true}" == true ]] && bins_owner="07_reassembly"
    printf 'EXT_OWNER\tbins_dir\t%s\n' "${STAGE_REG_OVERRIDE_BINS_OWNER:-${bins_owner}}"
    printf 'EXT_OWNER\tbam_manifest\t%s\n' "${STAGE_REG_OVERRIDE_BAM_OWNER:-05c_comebin}"
    printf 'EXT_OWNER\tjgi_depth_file\t%s\n' "${STAGE_REG_OVERRIDE_JGI_OWNER:-05a_vamb}"
}

validate_stage_registry_and_graph() {
    (( ${#STAGE_DISPLAY_ORDER_MAP[@]} > 0 )) || init_stage_registry
    local _sig="${STAGE_IDS[*]}|${STAGE_REG_EXTRA_CKPT_IDS:-}|${STAGE_REG_OVERRIDE_BINS_OWNER:-}|${STAGE_REG_OVERRIDE_BAM_OWNER:-}|${STAGE_REG_OVERRIDE_JGI_OWNER:-}|${RUN_REASSEMBLY:-true}"
    local _rid
    for _rid in "${STAGE_IDS[@]}"; do
        _sig+="|${_rid}:${STAGE_DISPLAY_ORDER_MAP[$_rid]:-}:${STAGE_REG_FUNC[$_rid]:-}:${STAGE_REG_STATIC_DEPS[$_rid]:-}:${STAGE_REG_CKPT_SUPPORT[$_rid]:-}:${STAGE_REG_EXT_INPUT_KIND[$_rid]:-}"
    done
    if [[ "${STAGE_REGISTRY_VALIDATED:-false}" == true && "${_sig}" == "${_LAST_VALIDATED_REG_SIG:-}" ]]; then
        return 0
    fi
    local reg_tsv rc=0
    local -a script_args=()
    [[ -n "${BASH_SOURCE[0]:-}" && -f "${BASH_SOURCE[0]}" ]] && script_args=(--pipeline-script "${BASH_SOURCE[0]}")
    reg_tsv="$(emit_bash_stage_registry_tsv)"
    PYTHONDONTWRITEBYTECODE=1 python3 -B "${PIPELINE_SCRIPTS_DIR}/execution_plan.py" validate-registry --input - "${script_args[@]}" <<< "${reg_tsv}" || rc=$?
    if (( rc != 0 )); then
        STAGE_REGISTRY_VALIDATED=false
        _LAST_VALIDATED_REG_SIG=""
        log_error "Internal stage registry/graph validation failed (exit ${rc})."
        return 3
    fi
    _LAST_VALIDATED_REG_SIG="${_sig}"
    STAGE_REGISTRY_VALIDATED=true
    return 0
}

get_stage_public_name() {
    case "$1" in
        01_fastp) printf '%s\n' fastp ;;
        03_kraken2) printf '%s\n' kraken2 ;;
        02_megahit) printf '%s\n' megahit ;;
        04_mapping) printf '%s\n' mapping ;;
        05a_vamb) printf '%s\n' vamb ;;
        05b_metabinner) printf '%s\n' metabinner ;;
        05c_comebin) printf '%s\n' comebin ;;
        06_refinement) printf '%s\n' refinement ;;
        07_reassembly) printf '%s\n' reassembly ;;
        08_checkm2) printf '%s\n' checkm2 ;;
        09_filter_mags) printf '%s\n' mag-filtering ;;
        10_gtdbtk) printf '%s\n' gtdbtk ;;
        11_coverm) printf '%s\n' coverm ;;
        12a_taxonomy_summary) printf '%s\n' taxonomy-summary ;;
        12b_mag_summary) printf '%s\n' mag-summary ;;
        12c_run_overview) printf '%s\n' run-overview ;;
        12_summary) printf '%s\n' summary ;;
        *) return 1 ;;
    esac
}

get_stage_display_name() {
    case "$1" in
        01_fastp) printf '%s\n' "Read quality control with fastp" ;;
        03_kraken2) printf '%s\n' "Read taxonomic profiling with Kraken2/Bracken" ;;
        02_megahit) printf '%s\n' "Metagenome assembly with MEGAHIT" ;;
        04_mapping) printf '%s\n' "Read mapping and coverage estimation" ;;
        05a_vamb) printf '%s\n' "Genome binning with Vamb" ;;
        05b_metabinner) printf '%s\n' "Genome binning with MetaBinner" ;;
        05c_comebin) printf '%s\n' "Genome binning with COMEBin" ;;
        06_refinement) printf '%s\n' "Consensus bin refinement with MetaWRAP" ;;
        07_reassembly) printf '%s\n' "MAG reassembly with MetaWRAP" ;;
        08_checkm2) printf '%s\n' "MAG quality assessment with CheckM2" ;;
        09_filter_mags) printf '%s\n' "MAG quality filtering" ;;
        10_gtdbtk) printf '%s\n' "Taxonomic classification with GTDB-Tk" ;;
        11_coverm) printf '%s\n' "MAG abundance estimation with CoverM" ;;
        12a_taxonomy_summary) printf '%s\n' "Read-based taxonomic summary" ;;
        12b_mag_summary) printf '%s\n' "MAG quality, taxonomy, and abundance summary" ;;
        12c_run_overview) printf '%s\n' "Pipeline run overview and execution metrics" ;;
        12_summary) printf '%s\n' "Legacy summary" ;;
        *) return 1 ;;
    esac
}

stage_is_active() {
    [[ "${STAGE_STATE[$1]:-}" == active ]]
}

binner_requires_input() {
    local binner="$1" input="$2"
    case "${binner}:${input}" in
        vamb:assembly|vamb:jgi-depth) return 0 ;;
        metabinner:assembly|metabinner:jgi-depth) return 0 ;;
        comebin:assembly|comebin:bam|comebin:bam-index) return 0 ;;
        *) return 1 ;;
    esac
}

validate_binner_inputs() {
    local binner="$1" input
    for input in assembly bam bam-index jgi-depth vamb-abundance metabinner-abundance comebin-abundance; do
        binner_requires_input "${binner}" "${input}" || continue
        case "${input}" in
            assembly)
                [[ -n "${CONTIGS}" ]] || {
                    log_error "[Preflight] ${binner} requires an assembly; provide --assembly-in or enable MEGAHIT."
                    return 1
                } ;;
            bam|bam-index)
                if [[ "${COVERAGE_SOURCE}" == none || \
                      ( "${COVERAGE_SOURCE}" == external && ${#ACTIVE_BAMS[@]} -eq 0 ) ]]; then
                    log_error "[Preflight] ${binner} requires ${input} coverage; provide --bam-dir/--bam-manifest or enable internal mapping."
                    return 1
                fi ;;
            jgi-depth)
                if [[ "${COVERAGE_SOURCE}" == none || -z "${JGI_DEPTH_FILE_ACTIVE}" ]]; then
                    log_error "[Preflight] ${binner} requires JGI depth; provide --jgi-depth-file or enable internal mapping."
                    return 1
                fi ;;
        esac
    done
}

validate_vamb_fasta() {
    local fasta="$1"
    [[ -f "${fasta}" && -s "${fasta}" ]] || {
        log_error "[Vamb] Assembly FASTA does not exist or is empty: ${fasta}"
        return 1
    }
    python3 - "${fasta}" <<'PY_VAMB_FASTA'
import sys

path = sys.argv[1]
identifiers = set()
headers = 0
has_sequence = False
with open(path, encoding="utf-8") as fasta:
    for line_number, line in enumerate(fasta, 1):
        if line.startswith(">"):
            headers += 1
            fields = line[1:].split()
            if not fields:
                raise SystemExit(f"[Vamb] Empty FASTA identifier at line {line_number}: {path}")
            identifier = fields[0]
            if identifier in identifiers:
                raise SystemExit(f"[Vamb] Duplicate FASTA identifier '{identifier}': {path}")
            identifiers.add(identifier)
        elif headers > 0 and line.strip():
            has_sequence = True
if headers == 0:
    raise SystemExit(f"[Vamb] FASTA contains no headers: {path}")
if not has_sequence:
    raise SystemExit(f"[Vamb] FASTA contains no sequence: {path}")
print(f"[Vamb] FASTA validated: {headers} headers, at least one sequence.")
PY_VAMB_FASTA
}

validate_vamb_binsplit_headers() {
    local fasta="$1" separator="$2"
    python3 - "${fasta}" "${separator}" <<'PY_VAMB_BINSPLIT'
import sys

path, separator = sys.argv[1:]
if len(separator) != 1 or separator.isspace() or separator in "/>":
    raise SystemExit("[Vamb] Binsplit separator must be exactly one non-whitespace character other than '/' or '>'.")
checked = 0
first_invalid = None
with open(path, encoding="utf-8") as fasta:
    for line in fasta:
        if not line.startswith(">"):
            continue
        fields = line[1:].split()
        identifier = fields[0] if fields else ""
        checked += 1
        position = identifier.find(separator)
        if (position <= 0 or position == len(identifier) - 1) and first_invalid is None:
            first_invalid = identifier
if checked == 0:
    raise SystemExit(f"[Vamb] FASTA contains no headers; cannot validate binsplitting: {path}")
if first_invalid is not None:
    raise SystemExit(
        f"[Vamb] Invalid binsplit identifier '{first_invalid}': separator {separator!r} "
        f"must occur between non-empty sample and contig IDs; checked {checked} headers."
    )
print(f"[Vamb] Binsplit separator {separator!r} validated across {checked} FASTA headers.")
PY_VAMB_BINSPLIT
}

validate_vamb_abundance_tsv() {
    local tsv="$1" fasta="$2"
    [[ -f "${tsv}" && -s "${tsv}" ]] || {
        log_error "[Vamb] Abundance TSV does not exist or is empty: ${tsv}"
        return 1
    }
    python3 - "${tsv}" "${fasta}" <<'PY_VAMB_ABUNDANCE'
import math
import re
import sys

tsv_path, fasta_path = sys.argv[1:]
fasta_ids = []
seen_fasta = set()
with open(fasta_path, encoding="utf-8") as fasta:
    for line_number, line in enumerate(fasta, 1):
        if line.startswith(">"):
            fields = line[1:].split()
            if not fields:
                raise SystemExit(f"[Vamb] Empty FASTA identifier at line {line_number}: {fasta_path}")
            identifier = fields[0]
            if identifier in seen_fasta:
                raise SystemExit(f"[Vamb] Duplicate FASTA identifier '{identifier}': {fasta_path}")
            seen_fasta.add(identifier)
            fasta_ids.append(identifier)
if not fasta_ids:
    raise SystemExit(f"[Vamb] FASTA contains no headers: {fasta_path}")

with open(tsv_path, encoding="utf-8") as stream:
    header_line = stream.readline()
    if not header_line:
        raise SystemExit(f"[Vamb] Abundance TSV has no header: {tsv_path}")
    header = header_line.rstrip("\r\n").split("\t")
    if not header or header[0] != "contigname":
        raise SystemExit('[Vamb] Abundance TSV first column must be exactly "contigname".')
    if len(header) < 2:
        raise SystemExit("[Vamb] Abundance TSV must contain at least one sample column.")
    samples = header[1:]
    if any(sample == "" for sample in samples):
        raise SystemExit("[Vamb] Abundance TSV contains an empty sample name.")
    seen_samples = set()
    for sample in samples:
        if sample in seen_samples:
            raise SystemExit(f"[Vamb] Duplicate sample name in abundance TSV header: '{sample}'.")
        seen_samples.add(sample)

    abundance_ids = []
    seen_abundance = set()
    incompatible = []
    numeric_pattern = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?\Z")
    for line_number, line in enumerate(stream, 2):
        row = line.rstrip("\r\n").split("\t")
        if len(row) != len(header):
            raise SystemExit(
                f"[Vamb] Abundance TSV line {line_number} has {len(row)} columns; expected {len(header)}."
            )
        identifier = row[0]
        if not identifier:
            raise SystemExit(f"[Vamb] Empty contigname in abundance TSV line {line_number}.")
        if identifier in seen_abundance:
            raise SystemExit(f"[Vamb] Duplicate contig ID in abundance TSV: '{identifier}'.")
        seen_abundance.add(identifier)
        abundance_ids.append(identifier)
        if identifier not in seen_fasta:
            incompatible.append(identifier)
        for column, value in enumerate(row[1:], 2):
            if not numeric_pattern.fullmatch(value):
                raise SystemExit(
                    f"[Vamb] Non-numeric abundance at line {line_number}, column {column}: {value!r}."
                )
            number = float(value)
            if not math.isfinite(number):
                raise SystemExit(
                    f"[Vamb] Non-finite abundance at line {line_number}, column {column}: {value!r}."
                )
            if number < 0:
                raise SystemExit(
                    f"[Vamb] Negative abundance at line {line_number}, column {column}: {value!r}."
                )

if not abundance_ids:
    raise SystemExit(f"[Vamb] Abundance TSV has no data rows: {tsv_path}")
if incompatible:
    raise SystemExit(
        f"[Vamb] First abundance contig ID absent from FASTA: '{incompatible[0]}'; "
        f"total incompatible IDs: {len(incompatible)}."
    )

missing = [identifier for identifier in fasta_ids if identifier not in seen_abundance]
if missing:
    raise SystemExit(
        f"[Vamb] Vamb 5.0.4 requires abundance rows for the complete FASTA in the same order. "
        f"First FASTA ID absent from TSV: '{missing[0]}'; total missing IDs: {len(missing)}."
    )
if abundance_ids != fasta_ids:
    first = next(
        (index for index, (abundance_id, fasta_id) in enumerate(zip(abundance_ids, fasta_ids), 1)
         if abundance_id != fasta_id),
        None,
    )
    raise SystemExit(
        f"[Vamb] Abundance TSV contig order must match FASTA order; first mismatch at row {first}: "
        f"TSV='{abundance_ids[first - 1]}', FASTA='{fasta_ids[first - 1]}'."
    )
print(
    f"[Vamb] Abundance TSV validated: {len(abundance_ids)} contigs, "
    f"{len(samples)} samples; IDs match the complete FASTA in order."
)
PY_VAMB_ABUNDANCE
}

write_vamb_abundance_tsv() {
    local depth="$1" output="$2"
    awk 'BEGIN{OFS="\t"}
    NR==1{
        printf "contigname"
        for(i=4; i<=NF; i+=2) {
            n=$i; gsub(/.*\//,"",n); gsub(/_sorted\.bam$/,"",n)
            printf "\t%s", n
        }
        printf "\n"; next
    }
    {
        printf "%s", $1
        for(i=4; i<=NF; i+=2) printf "\t%s", $i
        printf "\n"
    }' "${depth}" > "${output}"
}

resolve_vamb_functional_metadata() {
    local quiet="${1:-false}"
    local output="" help_output="" runtime="apptainer"
    local vamb_tkey="05a_vamb|vamb"
    local cache_key="${EXEC_MODE}|${ID_RUNTIME_FINGERPRINT[$vamb_tkey]:-unknown}|${ID_RUNTIME_PATH[$vamb_tkey]:-unknown}"

    if [[ -n "${VAMB_METADATA_CACHE[$cache_key]:-}" ]]; then
        IFS=$'\t' read -r VAMB_VERSION VAMB_INTERNAL_MIN_CONTIG_LEN VAMB_DEFAULT_THREADS <<< "${VAMB_METADATA_CACHE[$cache_key]}"
        if [[ "${quiet}" != true ]]; then
            log_info "[Vamb] Effective version: ${VAMB_VERSION}."
            log_info "[Vamb] Help confirms --minfasta is minimum bin FASTA size; -m ignores contigs shorter than ${VAMB_INTERNAL_MIN_CONTIG_LEN} bp; -p defaults to ${VAMB_DEFAULT_THREADS} threads."
        fi
        return 0
    fi

    if [[ "${EXEC_MODE}" == "apptainer" ]]; then
        if [[ "${quiet}" == true ]]; then
            [[ -f "${SIF_VAMB}" && -r "${SIF_VAMB}" && -s "${SIF_VAMB}" ]] || return 1
        else
            ensure_sif_image "${SIF_VAMB}" "${SIF_VAMB_URI}" || return 1
        fi
        command -v apptainer &>/dev/null || runtime="singularity"
        output="$("${runtime}" exec --cleanenv "${SIF_VAMB}" vamb --version 2>&1)" || {
            [[ "${quiet}" == true ]] || log_error "[Vamb] Could not query Vamb version from ${SIF_VAMB}: ${output}"
            return 1
        }
        help_output="$("${runtime}" exec --cleanenv "${SIF_VAMB}" vamb bin default --help 2>&1)" || {
            [[ "${quiet}" == true ]] || log_error "[Vamb] Could not inspect 'vamb bin default --help' in ${SIF_VAMB}: ${help_output}"
            return 1
        }
    else
        output="$(mamba run -n "${ENV_VAMB}" vamb --version 2>&1)" || {
            [[ "${quiet}" == true ]] || log_error "[Vamb] Could not query Vamb version in Mamba environment ${ENV_VAMB}: ${output}"
            return 1
        }
        help_output="$(mamba run -n "${ENV_VAMB}" vamb bin default --help 2>&1)" || {
            [[ "${quiet}" == true ]] || log_error "[Vamb] Could not inspect 'vamb bin default --help' in ${ENV_VAMB}: ${help_output}"
            return 1
        }
    fi
    VAMB_VERSION="$(tr '\n' ' ' <<< "${output}" | sed 's/[[:space:]]*$//')"
    [[ -n "${VAMB_VERSION}" ]] || {
        [[ "${quiet}" == true ]] || log_error "[Vamb] Version query returned empty output."
        return 1
    }
    VAMB_INTERNAL_MIN_CONTIG_LEN="$(python3 -c '
import re, sys
for line in sys.stdin:
    match = re.match(r"^\s*-m\s+.*\[(\d+)\]", line)
    if match:
        print(match.group(1))
        break
' <<< "${help_output}")"
    VAMB_DEFAULT_THREADS="$(python3 -c '
import re, sys
for line in sys.stdin:
    match = re.match(r"^\s*-p\s+.*\[(\d+)\]", line)
    if match:
        print(match.group(1))
        break
' <<< "${help_output}")"
    if [[ -z "${VAMB_INTERNAL_MIN_CONTIG_LEN}" ]] || \
       [[ -z "${VAMB_DEFAULT_THREADS}" ]] || \
       ! grep -Eq -- '--minfasta[[:space:]]+.*Minimum bin size to output as fasta' <<< "${help_output}"; then
        [[ "${quiet}" == true ]] || log_error "[Vamb] Vamb help did not confirm the supported -m/-p defaults and --minfasta meaning."
        return 1
    fi
    VAMB_METADATA_CACHE["${cache_key}"]="${VAMB_VERSION}"$'\t'"${VAMB_INTERNAL_MIN_CONTIG_LEN}"$'\t'"${VAMB_DEFAULT_THREADS}"
    if [[ "${quiet}" != true ]]; then
        log_info "[Vamb] Effective version: ${VAMB_VERSION}."
        log_info "[Vamb] Help confirms --minfasta is minimum bin FASTA size; -m ignores contigs shorter than ${VAMB_INTERNAL_MIN_CONTIG_LEN} bp; -p defaults to ${VAMB_DEFAULT_THREADS} threads."
    fi
    return 0
}

resolve_vamb_version() {
    resolve_vamb_functional_metadata false
}

build_vamb_args() {
    local output_name="$1"
    local -n vamb_args_ref="${output_name}"
    vamb_args_ref=(
        bin default
        --outdir "${VAMB_DIR}/vamb_out"
        --fasta "${CONTIGS}"
        --abundance_tsv "${VAMB_ABUNDANCE_TSV}"
        --minfasta "${VAMB_MINFASTA}"
    )
    if [[ -n "${VAMB_BINSPLIT_SEPARATOR}" ]]; then
        vamb_args_ref+=(-o "${VAMB_BINSPLIT_SEPARATOR}")
    fi
}

write_vamb_script() {
    local script="$1" argument
    local -a vamb_args=()
    build_vamb_args vamb_args
    {
        printf '%s\n' '#!/usr/bin/env bash' 'set -euo pipefail' 'vamb_args=('
        for argument in "${vamb_args[@]}"; do
            printf '    %q\n' "${argument}"
        done
        printf '%s\n' ')' "vamb \"\${vamb_args[@]}\""
    } > "${script}"
    chmod +x "${script}"
}

validate_vamb_preflight() {
    local abundance_tmp="" argument
    local -a vamb_args=()
    [[ "${RUN_BINNING}" == true ]] && binner_selected vamb || return 0

    if [[ "${VAMB_BINSPLIT_SEPARATOR_WAS_SET}" == true && -z "${VAMB_BINSPLIT_SEPARATOR}" ]]; then
        log_error "[Vamb] An explicitly supplied binsplit separator cannot be empty."
        return 1
    fi
    if [[ -n "${VAMB_BINSPLIT_SEPARATOR}" ]]; then
        if ! python3 - "${VAMB_BINSPLIT_SEPARATOR}" <<'PY_VAMB_SEPARATOR'
import sys
separator = sys.argv[1]
if len(separator) != 1 or separator.isspace() or separator in "/>":
    raise SystemExit("[Vamb] Separator must be exactly one non-whitespace character other than '/' or '>'.")
PY_VAMB_SEPARATOR
        then
            return 1
        fi
    fi
    if [[ ! "${VAMB_MINFASTA}" =~ ^[0-9]+$ ]]; then
        log_error "[Vamb] VAMB_MINFASTA must be a non-negative integer (minimum output bin size in bp)."
        return 1
    fi
    stage_in_scope 05a_vamb || return 0
    stage_action_will_execute 05a_vamb || return 0

    if [[ -s "${CONTIGS}" ]]; then
        validate_vamb_fasta "${CONTIGS}" || return 1
        if [[ -n "${VAMB_BINSPLIT_SEPARATOR}" ]]; then
            validate_vamb_binsplit_headers "${CONTIGS}" "${VAMB_BINSPLIT_SEPARATOR}" || return 1
        fi
        if [[ -n "${DEPTH_FILE}" && -s "${DEPTH_FILE}" ]]; then
            abundance_tmp="$(mktemp "${TMPDIR:-/tmp}/vamb-abundance.XXXXXX")" || return 1
            if ! write_vamb_abundance_tsv "${DEPTH_FILE}" "${abundance_tmp}" || \
               ! validate_vamb_abundance_tsv "${abundance_tmp}" "${CONTIGS}"; then
                rm -f -- "${abundance_tmp}"
                return 1
            fi
            rm -f -- "${abundance_tmp}"
        elif [[ -s "${VAMB_ABUNDANCE_TSV}" ]]; then
            validate_vamb_abundance_tsv "${VAMB_ABUNDANCE_TSV}" "${CONTIGS}" || return 1
        else
            log_info "[Vamb] Abundance validation is deferred until the active mapping stage creates its depth matrix."
        fi
    else
        if [[ "${RUN_MEGAHIT}" == true && -z "${ASSEMBLY_IN:-}" ]]; then
            log_info "[Vamb] FASTA, binsplit headers, and abundance validation are deferred until upstream assembly/mapping completes."
        else
            log_error "[Vamb] Active assembly is missing or empty: ${CONTIGS}"
            return 1
        fi
    fi

    resolve_vamb_version || return 1
    build_vamb_args vamb_args
    if [[ "${DRY_RUN}" == true ]]; then
        if [[ -n "${VAMB_BINSPLIT_SEPARATOR}" ]]; then
            log_info "[Vamb] Binsplitting: enabled (separator=${VAMB_BINSPLIT_SEPARATOR})."
        else
            log_info "[Vamb] Binsplitting: disabled."
        fi
        printf '[DRY-RUN] Vamb command: vamb'
        for argument in "${vamb_args[@]}"; do printf ' %q' "${argument}"; done
        printf '\n'
    fi

    if [[ "${RUN_MEGAHIT}" == true ]]; then
        local delta=$(( VAMB_INTERNAL_MIN_CONTIG_LEN - MIN_CONTIG_LEN ))
        log_info "[Vamb] Pipeline assembly filter: contigs shorter than ${MIN_CONTIG_LEN} bp removed by MEGAHIT post-filter."
        log_info "[Vamb] Internal contig minimum: ${VAMB_INTERNAL_MIN_CONTIG_LEN} bp (default -m; separate from --minfasta=${VAMB_MINFASTA}, the minimum bin FASTA size)."
        log_info "[Vamb] Difference (Vamb internal minimum minus pipeline filter): ${delta} bp."
    else
        log_info "[Vamb] External assembly is used as supplied; no pipeline contig-length filter is recorded. Vamb internal minimum: ${VAMB_INTERNAL_MIN_CONTIG_LEN} bp."
    fi
}

build_comebin_args() {
    local output_name="$1"
    local output_dir
    # shellcheck disable=SC2178
    local -n output_args="${output_name}"
    local bam_dir="${COMEBIN_BAM_DIR:-${BAM_DIR_ACTIVE}}"
    output_dir="$(realpath -m "${COMEBIN_DIR}")"
    [[ "${COVERAGE_SOURCE}" == external && -z "${COMEBIN_BAM_DIR}" ]] && \
        bam_dir="${COMEBIN_DIR}/external_bams"
    [[ -n "${bam_dir}" ]] && bam_dir="$(realpath -m "${bam_dir}")"
    output_args=(
        -a "${CONTIGS}"
        -o "${output_dir}"
        -p "${bam_dir}"
        -s "${COMEBIN_SEED}"
        -t "${THREADS}"
        -d "${COMEBIN_DEVICE}"
    )
}

write_comebin_script() {
    local script="$1" argument quoted_wrapper
    local -a comebin_args=()
    build_comebin_args comebin_args
    printf -v quoted_wrapper '%q' "${COMEBIN_SCRIPT}"
    {
        printf '%s\n' '#!/usr/bin/env bash' 'set -euo pipefail' 'comebin_args=('
        for argument in "${comebin_args[@]}"; do
            printf '    %q\n' "${argument}"
        done
        printf '%s\n' ')' "bash ${quoted_wrapper} \"\${comebin_args[@]}\""
    } > "${script}"
    chmod +x "${script}"
}

show_comebin_command() {
    local argument
    local -a comebin_args=()
    build_comebin_args comebin_args
    printf '[DRY-RUN] COMEBin command: bash %q' "${COMEBIN_SCRIPT}"
    for argument in "${comebin_args[@]}"; do
        printf ' %q' "${argument}"
    done
    printf '\n'
}

resolve_coverage_inputs() {
    local errors=0
    BAM_DIR_ACTIVE=""
    BAM_MANIFEST_ACTIVE=""
    JGI_DEPTH_FILE_ACTIVE=""
    ACTIVE_BAMS=()
    ACTIVE_BAM_INDEXES=()
    ACTIVE_BAM_SAMPLE_IDS=()

    if [[ -n "${BAM_DIR_INPUT}" || -n "${BAM_MANIFEST_INPUT}" || -n "${JGI_DEPTH_FILE_INPUT}" ]]; then
        COVERAGE_SOURCE=external
        if [[ -n "${BAM_DIR_INPUT}" && -n "${BAM_MANIFEST_INPUT}" ]]; then
            log_error "Use either --bam-dir or --bam-manifest, not both."
            errors=$((errors + 1))
        fi
        local need_bam_check=false need_depth_check=false
        if [[ "${RUN_BINNING}" == true && "${BINS_SOURCE_RESOLVED:-}" != external ]]; then
            binner_selected comebin && stage_in_scope 05c_comebin && need_bam_check=true
            if { binner_selected vamb && stage_in_scope 05a_vamb; } || \
               { binner_selected metabinner && stage_in_scope 05b_metabinner; }; then
                need_depth_check=true
            fi
        fi
        if [[ -n "${BAM_DIR_INPUT}" ]]; then
            if [[ -d "${BAM_DIR_INPUT}" ]]; then
                BAM_DIR_ACTIVE="$(realpath "${BAM_DIR_INPUT}")"
            elif [[ "${need_bam_check}" == true ]]; then
                log_error "External BAM directory not found: ${BAM_DIR_INPUT}"
                errors=$((errors + 1))
            fi
        fi
        if [[ -n "${BAM_MANIFEST_INPUT}" ]]; then
            if [[ -f "${BAM_MANIFEST_INPUT}" && -s "${BAM_MANIFEST_INPUT}" ]]; then
                BAM_MANIFEST_ACTIVE="$(realpath "${BAM_MANIFEST_INPUT}")"
            elif [[ "${need_bam_check}" == true ]]; then
                log_error "External BAM manifest not found or empty: ${BAM_MANIFEST_INPUT}"
                errors=$((errors + 1))
            fi
        fi
        if [[ -n "${JGI_DEPTH_FILE_INPUT}" ]]; then
            if [[ -f "${JGI_DEPTH_FILE_INPUT}" && -s "${JGI_DEPTH_FILE_INPUT}" ]]; then
                JGI_DEPTH_FILE_ACTIVE="$(realpath "${JGI_DEPTH_FILE_INPUT}")"
            elif [[ "${need_depth_check}" == true ]]; then
                log_error "External JGI depth file not found or empty: ${JGI_DEPTH_FILE_INPUT}"
                errors=$((errors + 1))
            fi
        fi
        (( errors == 0 ))
        return $?
    fi

    if [[ "${RUN_MAPPING}" == true ]]; then
        COVERAGE_SOURCE=internal
        BAM_DIR_ACTIVE="${MAPPING_DIR}"
        JGI_DEPTH_FILE_ACTIVE="${BINNING_DIR}/depth_matrix.txt"
        return 0
    fi

    COVERAGE_SOURCE=none
    return 0
}

resolve_active_assembly() {
    if [[ -n "${ASSEMBLY_IN}" ]]; then
        if [[ -f "${ASSEMBLY_IN}" && -s "${ASSEMBLY_IN}" ]]; then
            ASSEMBLY_IN="$(realpath "${ASSEMBLY_IN}")"
            CONTIGS="${ASSEMBLY_IN}"
            return 0
        fi
        CONTIGS="$(realpath -m "${ASSEMBLY_IN}")"
        if [[ "${NEEDS_ASSEMBLY:-true}" == true ]]; then
            log_error "External assembly file not found or empty: ${ASSEMBLY_IN}"
            return 1
        fi
        return 0
    elif [[ "${RUN_MEGAHIT}" == true || "${NEEDS_ASSEMBLY:-false}" == true ]]; then
        CONTIGS="${ASSEMBLY_DIR}/final.contigs.fa"
    else
        CONTIGS=""
    fi
}

_samtools_validation() {
    local mode="$1" bam="$2" output="" runtime="apptainer" parent
    if command -v samtools >/dev/null 2>&1; then
        if [[ "${mode}" == quickcheck ]]; then
            if output="$(samtools quickcheck -v "${bam}" 2>&1)"; then
                [[ -z "${output}" ]] || printf '%s\n' "${output}"
                return 0
            fi
        else
            if output="$(samtools view -H "${bam}" 2>&1)"; then
                printf '%s\n' "${output}"
                return 0
            fi
        fi
        log_warn "Host samtools could not validate ${bam}; trying the auxiliary mapping image."
    fi
    if ! command -v apptainer >/dev/null 2>&1 && ! command -v singularity >/dev/null 2>&1; then
        log_error "External BAM validation requires samtools on the host or the mapping container runtime."
        return 1
    fi
    command -v apptainer >/dev/null 2>&1 || runtime=singularity
    parent="$(dirname "$(realpath "${bam}")")"
    if [[ "${DRY_RUN}" == true && ! -f "${SIF_MAPPING}" ]]; then
        log_error "Cannot deeply validate external BAM during dry-run: host samtools failed and the mapping image is unavailable."
        return 1
    fi
    ensure_sif_image "${SIF_MAPPING}" "${SIF_MAPPING_URI}" || return 1
    log_info "[Validation] Using mapping image as auxiliary samtools validator; 04_mapping remains disabled."
    if [[ "${mode}" == quickcheck ]]; then
        output="$("${runtime}" exec --cleanenv -B "${parent}:${parent}" "${SIF_MAPPING}" samtools quickcheck -v "${bam}")"
    else
        output="$("${runtime}" exec --cleanenv -B "${parent}:${parent}" "${SIF_MAPPING}" samtools view -H "${bam}")"
    fi
    printf '%s\n' "${output}"
}

validate_external_bams() {
    local sample bam index line
    local -A seen_sample=()
    local -a required_samples=("${ACTIVE_SAMPLE_IDS[@]}")
    [[ "${COVERAGE_SOURCE}" == external && ( -n "${BAM_DIR_ACTIVE}" || -n "${BAM_MANIFEST_ACTIVE}" ) ]] || return 0
    [[ "${RUN_BINNING}" == true ]] && binner_selected comebin || return 0
    local manifest_target="${BAM_MANIFEST_ACTIVE:-${BAM_MANIFEST_INPUT:-}}"
    if [[ -n "${manifest_target}" ]]; then
        local st="" meth="" fp="" cnt="" reason="" diag="" msg="" peb_rc=0
        if parse_external_bam_manifest "${manifest_target}" st meth fp cnt reason diag msg; then
            peb_rc=0
        else
            peb_rc=$?
        fi
        if (( peb_rc == 3 )); then
            PIPELINE_TERMINATION_RECORDED=true
            exit 3
        fi
        : "${meth}" "${fp}" "${cnt}" "${reason}"
        if [[ "${st}" != resolved ]]; then
            log_error "[Validation] BAM manifest validation failed (${diag}): ${msg:-unspecified error}"
            return 1
        fi
        for sample in "${required_samples[@]}"; do
            local found=false s
            for s in "${ACTIVE_BAM_SAMPLE_IDS[@]}"; do
                if [[ "${s}" == "${sample}" ]]; then found=true; break; fi
            done
            if [[ "${found}" != true ]]; then
                log_error "BAM manifest has no BAM for active sample ${sample}."
                return 1
            fi
        done
        if (( ${#required_samples[@]} > 0 && ${#ACTIVE_BAMS[@]} != ${#required_samples[@]} )); then
            log_error "BAM manifest contains extra or missing sample BAMs."
            return 1
        fi
        log_warn "External BAM files cannot be proven automatically to match the active assembly. Compatibility is the user's responsibility."
        return 0
    else
        local -a files=()
        mapfile -d '' -t files < <(find "${BAM_DIR_ACTIVE}" -maxdepth 1 -type f -name '*.sorted.bam' -print0 | sort -z)
        if (( ${#files[@]} == 0 )); then
            log_error "No external <sample_id>.sorted.bam files found in ${BAM_DIR_ACTIVE}."
            return 1
        fi
        for bam in "${files[@]}"; do
            sample="$(basename "${bam}" .sorted.bam)"
            if [[ -n "${seen_sample[$sample]:-}" ]]; then
                log_error "Ambiguous external BAM association for sample ${sample}."
                return 1
            fi
            seen_sample["${sample}"]=1
            index=""
            if [[ -s "${bam}.bai" ]]; then index="${bam}.bai"
            elif [[ -s "${bam}.csi" ]]; then index="${bam}.csi"
            else
                log_error "External BAM has no BAI/CSI index: ${bam}"
                return 1
            fi
            ACTIVE_BAM_SAMPLE_IDS+=("${sample}")
            ACTIVE_BAMS+=("$(realpath "${bam}")")
            ACTIVE_BAM_INDEXES+=("$(realpath "${index}")")
        done
        for sample in "${required_samples[@]}"; do
            [[ -n "${seen_sample[$sample]:-}" ]] || {
                log_error "External BAM directory has no unambiguous BAM for active sample ${sample}."
                return 1
            }
        done
        if (( ${#required_samples[@]} > 0 && ${#ACTIVE_BAMS[@]} != ${#required_samples[@]} )); then
            log_error "External BAM directory contains extra or missing sample BAMs."
            return 1
        fi
    fi
    for (( line=0; line<${#ACTIVE_BAMS[@]}; line++ )); do
        bam="${ACTIVE_BAMS[$line]}"; index="${ACTIVE_BAM_INDEXES[$line]}"
        [[ -s "${bam}" && -s "${index}" ]] || { log_error "External BAM or index is empty: ${bam}"; return 1; }
        _samtools_validation quickcheck "${bam}" || { log_error "External BAM failed samtools quickcheck: ${bam}"; return 1; }
        local bam_header
        bam_header="$(_samtools_validation header "${bam}")" || return 1
        grep -Eq '^@HD.*SO:coordinate' <<< "${bam_header}" || {
            log_error "External BAM must be coordinate-sorted: ${bam}"
            return 1
        }
    done
    if [[ -z "${BAM_MANIFEST_INPUT}" ]]; then
        BAM_MANIFEST_ACTIVE="${OUTDIR}/logs/external_bam_manifest.tsv"
    fi
    log_warn "External BAM files cannot be proven automatically to match the active assembly. Compatibility is the user's responsibility."
}

persist_external_bam_manifest() {
    local index
    [[ -n "${ACTIVE_BAMS[*]:-}" && "${DRY_RUN}" != true ]] || return 0
    [[ -n "${BAM_MANIFEST_INPUT}" ]] && return 0
    mkdir -p "${LOGS_DIR}"
    {
        printf 'sample_id\tbam\tindex\n'
        for (( index=0; index<${#ACTIVE_BAMS[@]}; index++ )); do
            printf '%s\t%s\t%s\n' "${ACTIVE_BAM_SAMPLE_IDS[$index]}" \
                "${ACTIVE_BAMS[$index]}" "${ACTIVE_BAM_INDEXES[$index]}"
        done
    } > "${BAM_MANIFEST_ACTIVE}"
}

validate_external_jgi_depth() {
    local file="${JGI_DEPTH_FILE_ACTIVE}" assembly="${CONTIGS}" shared=0
    [[ "${COVERAGE_SOURCE}" == external && -n "${file}" ]] || return 0
    [[ -s "${file}" ]] || { log_error "External JGI depth file is empty: ${file}"; return 1; }
    awk -F '\t' '
        NR == 1 {
            if (NF < 4 || $1 != "contigName" || $2 != "contigLen" || $3 != "totalAvgDepth") exit 2
            columns=NF
            next
        }
        NF != columns || $1 == "" || seen[$1]++ { exit 3 }
        $2 !~ /^[0-9]+([.][0-9]+)?$/ || $3 !~ /^[0-9]+([.][0-9]+)?$/ { exit 4 }
        { for (i=4; i<=NF; i++) if ($i !~ /^[-+]?[0-9]*([.][0-9]+)?([eE][-+]?[0-9]+)?$/) exit 5 }
        END { if (NR < 2) exit 6 }
    ' "${file}" || { log_error "Malformed JGI depth table (header, duplicate IDs, columns, or numeric values): ${file}"; return 1; }
    if [[ ! -s "${assembly}" ]]; then
        log_info "[Preflight] JGI depth contig comparison deferred until the active assembly exists."
        return 0
    fi
    local missing_count shared
    missing_count="$(comm -23 <(cut -f1 "${file}" | tail -n +2 | sort -u) \
        <(awk '/^>/ { id=substr($0,2); sub(/[[:space:]].*/,"",id); print id }' "${assembly}" | sort -u) | wc -l)"
    if (( missing_count > 0 )); then
        log_error "JGI depth contains contig IDs absent from the active assembly."
        return 1
    fi
    local uncovered_count
    uncovered_count="$(comm -23 <(awk '/^>/ { id=substr($0,2); sub(/[[:space:]].*/,"",id); print id }' "${assembly}" | sort -u) \
        <(cut -f1 "${file}" | tail -n +2 | sort -u) | wc -l)"
    if (( uncovered_count > 0 )); then
        log_error "External JGI depth is missing active assembly contigs required by Vamb/MetaBinner."
        return 1
    fi
    shared="$(comm -12 <(cut -f1 "${file}" | tail -n +2 | sort -u) \
        <(awk '/^>/ { id=substr($0,2); sub(/[[:space:]].*/,"",id); print id }' "${assembly}" | sort -u) | wc -l)"
    if (( shared == 0 )); then
        log_error "External JGI depth and active assembly share zero contig IDs."
        return 1
    fi
}

stage_configured_enabled() {
    case "$1" in
        01_fastp) [[ "${RUN_FASTP}" == true ]] && echo true || echo false ;;
        02_megahit) [[ "${RUN_MEGAHIT}" == true ]] && echo true || echo false ;;
        03_kraken2) [[ "${RUN_KRAKEN2}" == true ]] && echo true || echo false ;;
        04_mapping) [[ "${RUN_MAPPING}" == true ]] && echo true || echo false ;;
        05a_vamb) [[ "${RUN_BINNING}" == true ]] && binner_selected vamb && echo true || echo false ;;
        05b_metabinner) [[ "${RUN_BINNING}" == true ]] && binner_selected metabinner && echo true || echo false ;;
        05c_comebin) [[ "${RUN_BINNING}" == true ]] && binner_selected comebin && echo true || echo false ;;
        06_refinement) [[ "${RUN_BINNING}" == true ]] && echo true || echo false ;;
        07_reassembly) [[ "${RUN_REASSEMBLY}" == true ]] && echo true || echo false ;;
        08_checkm2) [[ "${RUN_CHECKM2}" == true ]] && echo true || echo false ;;
        09_filter_mags) [[ "${RUN_MAG_FILTERING}" == true ]] && echo true || echo false ;;
        10_gtdbtk) [[ "${RUN_GTDBTK}" == true ]] && echo true || echo false ;;
        11_coverm) [[ "${RUN_COVERM}" == true ]] && echo true || echo false ;;
        12a_taxonomy_summary) [[ "${RUN_SUMMARY}" == true && "${RUN_TAXONOMY_SUMMARY}" == true ]] && echo true || echo false ;;
        12b_mag_summary) [[ "${RUN_SUMMARY}" == true && "${RUN_MAG_SUMMARY}" == true ]] && echo true || echo false ;;
        12c_run_overview) [[ "${RUN_SUMMARY}" == true && "${RUN_RUN_OVERVIEW}" == true ]] && echo true || echo false ;;
        *) echo false ;;
    esac
}

resolve_stage_applicability() {
    local id="$1"
    case "${id}" in
        01_fastp)
            if [[ -n "${CLEAN_READS_DIR:-}" ]]; then echo not-applicable
            else echo applicable; fi ;;
        02_megahit)
            if [[ -n "${ASSEMBLY_IN:-}" ]]; then echo not-applicable
            else echo applicable; fi ;;
        03_kraken2)
            echo applicable ;;
        04_mapping)
            if [[ "${COVERAGE_SOURCE:-internal}" == external ]]; then echo not-applicable
            else echo applicable; fi ;;
        05a_vamb|05b_metabinner|05c_comebin)
            if [[ "${BINS_SOURCE_RESOLVED:-}" == external ]]; then echo not-applicable
            else echo applicable; fi ;;
        06_refinement)
            if [[ "${BINS_SOURCE_RESOLVED:-}" == external || "${RUN_REFINEMENT_EFFECTIVE:-false}" != true ]]; then
                echo not-applicable
            else
                echo applicable
            fi ;;
        07_reassembly)
            echo applicable ;;
        08_checkm2|09_filter_mags|10_gtdbtk|11_coverm)
            echo applicable ;;
        12a_taxonomy_summary)
            if [[ "${RUN_KRAKEN2}" == true ]]; then echo applicable
            else echo not-applicable; fi ;;
        12b_mag_summary)
            if [[ "${RUN_CHECKM2}" == true || "${RUN_MAG_FILTERING}" == true || "${RUN_GTDBTK}" == true || "${RUN_COVERM}" == true ]]; then
                echo applicable
            else
                echo not-applicable
            fi ;;
        12c_run_overview)
            echo applicable ;;
        *)
            echo not-applicable ;;
    esac
}

classify_stages() {
    (( ${#STAGE_RANGE_STATUS[@]} > 0 )) || resolve_execution_range || return 1
    local id enabled_st appl_st r_st state
    for id in "${STAGE_IDS[@]}"; do
        enabled_st="$(stage_configured_enabled "${id}")"
        appl_st="$(resolve_stage_applicability "${id}")"
        r_st="${STAGE_RANGE_STATUS[$id]:-in-range}"
        STAGE_CONFIGURED_ENABLED["${id}"]="${enabled_st}"
        STAGE_APPLICABILITY["${id}"]="${appl_st}"
        STAGE_RANGE_STATUS["${id}"]="${r_st}"
        if [[ "${r_st}" != in-range ]]; then
            state="out-of-range"
        elif [[ "${enabled_st}" != true ]]; then
            state="disabled"
        elif [[ "${appl_st}" != applicable ]]; then
            state="not-applicable"
        else
            state="active"
        fi
        STAGE_STATE["${id}"]="${state}"
        STAGE_ACTION["${id}"]="${state}"
        STAGE_REASON["${id}"]="${state}"
        STAGE_FINAL_STATUS["${id}"]="${state}"
    done
}

build_effective_dependency_graph() {
    local id binner source_id
    GRAPH_CHILDREN=()
    GRAPH_PARENTS=()
    _graph_add_edge() {
        local upstream="$1" downstream="$2"
        stage_requires_evaluation "${downstream}" || return 0
        [[ "${STAGE_RANGE_STATUS[$upstream]:-in-range}" != "after-stop" ]] || return 0
        [[ " ${GRAPH_CHILDREN[$upstream]:-} " == *" ${downstream} "* ]] && return 0
        GRAPH_CHILDREN["${upstream}"]+="${downstream} "
        GRAPH_PARENTS["${downstream}"]+="${upstream} "
    }

    if [[ "${ACTIVE_READS_SOURCE:-}" == fastp-clean || ( "${RUN_FASTP}" == true && -z "${CLEAN_READS_DIR:-}" ) ]]; then
        _graph_add_edge 01_fastp 03_kraken2
        _graph_add_edge 01_fastp 02_megahit
        [[ "${COVERAGE_SOURCE:-internal}" == internal ]] && _graph_add_edge 01_fastp 04_mapping
        _graph_add_edge 01_fastp 07_reassembly
        _graph_add_edge 01_fastp 11_coverm
    fi

    if [[ -z "${ASSEMBLY_IN:-}" ]]; then
        _graph_add_edge 02_megahit 04_mapping
        if [[ "${RUN_BINNING}" == true && "${BINS_SOURCE_RESOLVED:-}" != external ]]; then
            for binner in "${SELECTED_BINNER_ARRAY[@]}"; do
                id="$(resolve_stage_id "${binner}")"
                _graph_add_edge 02_megahit "${id}"
            done
        fi
    fi

    if [[ "${RUN_BINNING}" == true && "${BINS_SOURCE_RESOLVED:-}" != external ]]; then
        for binner in "${SELECTED_BINNER_ARRAY[@]}"; do
            id="$(resolve_stage_id "${binner}")"
            if [[ "${COVERAGE_SOURCE:-internal}" != external ]] && \
                { binner_requires_input "${binner}" bam || binner_requires_input "${binner}" jgi-depth; }; then
                _graph_add_edge 04_mapping "${id}"
            fi
            [[ "${RUN_REFINEMENT_EFFECTIVE}" == true ]] && _graph_add_edge "${id}" 06_refinement
        done
    fi

    if [[ "${BINS_SOURCE_RESOLVED:-}" != external ]]; then
        if [[ "${RUN_BINNING}" == true ]]; then
            local bins_consumer="08_checkm2"
            local source_id=""
            if [[ "${RUN_REASSEMBLY}" == true ]]; then
                bins_consumer="07_reassembly"
            fi
            case "${BINS_SOURCE_RESOLVED:-}" in
                vamb|05a_vamb)
                    source_id="05a_vamb"
                    ;;
                metabinner|05b_metabinner)
                    source_id="05b_metabinner"
                    ;;
                comebin|05c_comebin)
                    source_id="05c_comebin"
                    ;;
                refined|metawrap_refinement|06_refinement)
                    source_id="06_refinement"
                    ;;
                *)
                    if [[ "${RUN_REFINEMENT_EFFECTIVE}" == true ]]; then
                        source_id="06_refinement"
                    elif (( ${#SELECTED_BINNER_ARRAY[@]} == 1 )); then
                        source_id="$(resolve_stage_id "${SELECTED_BINNER_ARRAY[0]}")"
                    fi
                    ;;
            esac
            if [[ -n "${source_id}" ]]; then
                _graph_add_edge "${source_id}" "${bins_consumer}"
            fi
        else
            # Binning is disabled with no external --bins-dir: block enabled MAG consumers cleanly
            if (( ${#SELECTED_BINNER_ARRAY[@]} >= 2 )); then
                source_id="06_refinement"
            elif (( ${#SELECTED_BINNER_ARRAY[@]} == 1 )); then
                source_id="$(resolve_stage_id "${SELECTED_BINNER_ARRAY[0]}")"
            else
                source_id="06_refinement"
            fi
            if [[ "${RUN_REASSEMBLY}" == true ]]; then _graph_add_edge "${source_id}" 07_reassembly
            else _graph_add_edge "${source_id}" 08_checkm2; fi
        fi
    fi

    if [[ "${RUN_REASSEMBLY}" == true ]]; then
        _graph_add_edge 07_reassembly 08_checkm2
    fi
    _graph_add_edge 08_checkm2 09_filter_mags
    _graph_add_edge 09_filter_mags 10_gtdbtk
    _graph_add_edge 09_filter_mags 11_coverm
    if [[ "${RUN_KRAKEN2}" == true ]]; then
        _graph_add_edge 03_kraken2 12a_taxonomy_summary
    fi
    [[ "${RUN_CHECKM2}" == true ]] && _graph_add_edge 08_checkm2 12b_mag_summary
    [[ "${RUN_MAG_FILTERING}" == true ]] && _graph_add_edge 09_filter_mags 12b_mag_summary
    [[ "${RUN_GTDBTK}" == true ]] && _graph_add_edge 10_gtdbtk 12b_mag_summary
    [[ "${RUN_COVERM}" == true ]] && _graph_add_edge 11_coverm 12b_mag_summary

    if [[ "${STAGE_APPLICABILITY[12a_taxonomy_summary]:-not-applicable}" == applicable && "${STAGE_CONFIGURED_ENABLED[12a_taxonomy_summary]:-false}" == true ]]; then
        _graph_add_edge 12a_taxonomy_summary 12c_run_overview
    fi
    if [[ "${STAGE_APPLICABILITY[12b_mag_summary]:-not-applicable}" == applicable && "${STAGE_CONFIGURED_ENABLED[12b_mag_summary]:-false}" == true ]]; then
        _graph_add_edge 12b_mag_summary 12c_run_overview
    fi
}

get_direct_dependents() {
    printf '%s\n' "${GRAPH_CHILDREN[$1]:-}" | xargs -r -n1
}

get_transitive_dependents() {
    local root="$1" node child
    local -a queue=() result=()
    local -A visited=()
    read -r -a queue <<< "${GRAPH_CHILDREN[$root]:-}"
    while (( ${#queue[@]} > 0 )); do
        node="${queue[0]}"; queue=("${queue[@]:1}")
        [[ -n "${visited[$node]:-}" ]] && continue
        visited["$node"]=1
        result+=("$node")
        for child in ${GRAPH_CHILDREN[$node]:-}; do queue+=("$child"); done
    done
    printf '%s\n' "${result[@]}"
}

stage_depends_on() {
    local downstream="$1" upstream="$2"
    [[ " ${GRAPH_PARENTS[$downstream]:-} " == *" ${upstream} "* ]]
}

assert_plan_mutable() {
    local helper_name="$1"
    if [[ "${COLLECTING_PLAN:-false}" != true || "${PLAN_IS_FROZEN:-false}" == true ]]; then
        echo "[ERROR] ${helper_name} may only be called inside collect_execution_plan before freeze." >&2
        exit 3
    fi
}

_csv_join_into() {
    local _cj_raw="$1" _cj_part _cj_res=""
    local -n _cj_out="$2"
    for _cj_part in ${_cj_raw}; do
        [[ -n "${_cj_part}" ]] || continue
        _cj_res+="${_cj_res:+,}${_cj_part}"
    done
    _cj_out="${_cj_res}"
}

emit_plan_tsv() {
    (( ${#STAGE_DISPLAY_ORDER_MAP[@]} > 0 )) || init_stage_registry
    local id
    for id in "${STAGE_IDS[@]}"; do
        local in_by="" diag="" deps="" down=""
        _csv_join_into "${STAGE_INVALIDATED_BY[$id]:-}" in_by
        _csv_join_into "${STAGE_DIAGNOSTIC_CODES[$id]:-}" diag
        _csv_join_into "${STAGE_DEPENDENCIES[$id]:-}" deps
        _csv_join_into "${STAGE_DOWNSTREAM[$id]:-}" down

        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "${id}" \
            "${STAGE_STAGE_NAME[$id]:-$(get_stage_public_name "$id")}" \
            "${STAGE_CONFIGURED_ENABLED[$id]:-false}" \
            "${STAGE_REQUIRED[$id]:-false}" \
            "${STAGE_REQUESTED_ACTION[$id]:-normal}" \
            "${STAGE_APPLICABILITY[$id]:-not-applicable}" \
            "${STAGE_ACTION[$id]:-disabled}" \
            "${STAGE_CHECKPOINT_PATH[$id]:-${CHECKPOINT_DIR}/${id}.done}" \
            "${STAGE_CHECKPOINT_STATUS[$id]:-not-applicable}" \
            "${STAGE_CHECKPOINT_REASON[$id]:-}" \
            "${STAGE_INPUT_STATUS[$id]:-not-applicable}" \
            "${STAGE_RUNTIME_STATUS[$id]:-not-applicable}" \
            "${STAGE_DATABASE_STATUS[$id]:-not-applicable}" \
            "${STAGE_OUTPUT_STATUS[$id]:-not-applicable}" \
            "${STAGE_VALIDATION_STATUS[$id]:-not-applicable}" \
            "${in_by}" \
            "${STAGE_BLOCKING_STAGE[$id]:-}" \
            "${STAGE_REASON_CODE[$id]:-stage-disabled}" \
            "${STAGE_REASON_DETAIL[$id]:-}" \
            "${diag}" \
            "${deps}" \
            "${down}" \
            "${STAGE_PRIMARY_OUTPUT[$id]:-}" \
            "${STAGE_PRIMARY_LOG[$id]:-}" \
            "${STAGE_RANGE_STATUS[$id]:-in-range}" \
            "${STAGE_DISPLAY_ORDER_MAP[$id]:-0}"
    done
}

serialize_execution_plan_json() {
    emit_plan_tsv | PYTHONDONTWRITEBYTECODE=1 python3 -B "${PIPELINE_SCRIPTS_DIR}/execution_plan.py" assemble --profile "${REQUESTED_PROFILE:-full}"
}

sync_plan_input_context_readonly() {
    [[ "${RUN_MAG_FILTERING}" == true ]] && HQ_BINS_DIR="${MAGS_DIR}"
    RESUME_PLAN_FILE="${OUTDIR}/resume_plan.tsv"
    RUN_STATUS_FILE="${OUTDIR}/run_status.tsv"

    if [[ -n "${ASSEMBLY_IN:-}" ]]; then
        if [[ -e "${ASSEMBLY_IN}" ]]; then
            ASSEMBLY_IN="$(realpath "${ASSEMBLY_IN}")"
        else
            ASSEMBLY_IN="$(realpath -m "${ASSEMBLY_IN}")"
        fi
        CONTIGS="${ASSEMBLY_IN}"
    elif [[ "${RUN_MEGAHIT}" == true ]]; then
        CONTIGS="${ASSEMBLY_DIR}/final.contigs.fa"
    fi

    if [[ -z "${COVERAGE_SOURCE:-}" ]]; then
        resolve_coverage_inputs >/dev/null 2>&1 || true
    fi
    if [[ "${COVERAGE_SOURCE:-}" == internal || "${COVERAGE_SOURCE:-}" == external || "${COVERAGE_SOURCE:-}" == none ]]; then
        DEPTH_FILE="${JGI_DEPTH_FILE_ACTIVE:-${DEPTH_FILE:-}}"
    fi
    if [[ "${COVERAGE_SOURCE:-}" == external && ${#ACTIVE_BAMS[@]} -eq 0 ]]; then
        if [[ -n "${BAM_MANIFEST_ACTIVE:-${BAM_MANIFEST_INPUT:-}}" ]]; then
            local _p_st="" _p_meth="" _p_fp="" _p_cnt="" _p_rsn="" _p_dg="" _p_msg="" _p_rc=0
            if parse_external_bam_manifest "${BAM_MANIFEST_ACTIVE:-${BAM_MANIFEST_INPUT}}" _p_st _p_meth _p_fp _p_cnt _p_rsn _p_dg _p_msg >/dev/null; then
                _p_rc=0
            else
                _p_rc=$?
            fi
            if (( _p_rc == 3 )); then
                PIPELINE_TERMINATION_RECORDED=true
                exit 3
            fi
        elif [[ -n "${BAM_DIR_ACTIVE:-}" && -d "${BAM_DIR_ACTIVE}" ]]; then
            local _plan_bam _plan_sample _plan_idx
            while IFS= read -r -d '' _plan_bam; do
                _plan_sample="$(basename "${_plan_bam}" .sorted.bam)"
                _plan_idx=""
                if [[ -s "${_plan_bam}.bai" ]]; then _plan_idx="${_plan_bam}.bai"
                elif [[ -s "${_plan_bam}.csi" ]]; then _plan_idx="${_plan_bam}.csi"
                fi
                if [[ -n "${_plan_idx}" ]]; then
                    ACTIVE_BAM_SAMPLE_IDS+=("${_plan_sample}")
                    ACTIVE_BAMS+=("$(realpath "${_plan_bam}")")
                    ACTIVE_BAM_INDEXES+=("$(realpath "${_plan_idx}")")
                fi
            done < <(find "${BAM_DIR_ACTIVE}" -maxdepth 1 -type f -name '*.sorted.bam' -print0 | sort -z)
        fi
    fi

    _PLAN_READS_DISCOVERED=false
    if [[ "${NEEDS_READS:-true}" != true ]]; then
        ACTIVE_READS_DIR=""
        ACTIVE_READS_SOURCE=""
        ACTIVE_SAMPLE_IDS=()
        ACTIVE_R1_FILES=()
        ACTIVE_R2_FILES=()
        INPUT_SAMPLE_IDS=()
        INPUT_R1_FILES=()
        INPUT_R2_FILES=()
        SAMPLE_MANIFEST_ACTIVE=""
        return 0
    fi

    if [[ -n "${CLEAN_READS_DIR:-}" && -z "${RAW_READS_DIR:-}" ]]; then
        ACTIVE_READS_SOURCE="external-clean"
        ACTIVE_READS_DIR="$(realpath -m "${CLEAN_READS_DIR}")"
        SAMPLE_MANIFEST_ACTIVE="${EXTERNAL_CLEAN_SAMPLE_MANIFEST}"
    elif [[ -n "${RAW_READS_DIR:-}" && -z "${CLEAN_READS_DIR:-}" ]]; then
        RAW_READS_DIR="$(realpath -m "${RAW_READS_DIR}")"
        READS_DIR="${RAW_READS_DIR}"
        if [[ "${RUN_FASTP}" == true ]]; then
            ACTIVE_READS_SOURCE="fastp-clean"
            ACTIVE_READS_DIR="$(realpath -m "${QC_DIR}/trimmed")"
            SAMPLE_MANIFEST_ACTIVE="${FASTP_CLEAN_SAMPLE_MANIFEST}"
            if [[ -s "${FASTP_CLEAN_SAMPLE_MANIFEST}" ]]; then
                load_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES >/dev/null 2>&1 || true
            fi
        else
            ACTIVE_READS_SOURCE="raw"
            ACTIVE_READS_DIR="${RAW_READS_DIR}"
            SAMPLE_MANIFEST_ACTIVE="${RAW_SAMPLE_MANIFEST}"
        fi
    elif [[ -z "${RAW_READS_DIR:-}" && -z "${CLEAN_READS_DIR:-}" && "${START_FROM_ORDER:-0}" -gt 1 && "${RUN_FASTP}" == true && -s "${FASTP_CLEAN_SAMPLE_MANIFEST}" ]]; then
        ACTIVE_READS_SOURCE="fastp-clean"
        ACTIVE_READS_DIR="$(realpath -m "${QC_DIR}/trimmed")"
        SAMPLE_MANIFEST_ACTIVE="${FASTP_CLEAN_SAMPLE_MANIFEST}"
        load_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES >/dev/null 2>&1 || true
    fi
}

_ensure_plan_reads_discovered() {
    [[ "${_PLAN_READS_DISCOVERED:-false}" == true ]] && return 0
    _PLAN_READS_DISCOVERED=true
    if [[ -n "${CLEAN_READS_DIR:-}" && -z "${RAW_READS_DIR:-}" ]]; then
        if (( ${#ACTIVE_SAMPLE_IDS[@]} == 0 )) && [[ -d "${ACTIVE_READS_DIR}" ]]; then
            discover_paired_reads "${ACTIVE_READS_DIR}" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES >/dev/null 2>&1 || true
        fi
    elif [[ -n "${RAW_READS_DIR:-}" && -z "${CLEAN_READS_DIR:-}" ]]; then
        if [[ "${RUN_FASTP}" == true ]]; then
            if (( ${#INPUT_SAMPLE_IDS[@]} == 0 )) && [[ -d "${RAW_READS_DIR}" ]]; then
                discover_paired_reads "${RAW_READS_DIR}" INPUT_SAMPLE_IDS INPUT_R1_FILES INPUT_R2_FILES >/dev/null 2>&1 || true
            fi
            if [[ -s "${FASTP_CLEAN_SAMPLE_MANIFEST}" ]]; then
                load_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES >/dev/null 2>&1 || true
            elif (( ${#ACTIVE_SAMPLE_IDS[@]} == 0 && ${#INPUT_SAMPLE_IDS[@]} > 0 )); then
                ACTIVE_SAMPLE_IDS=("${INPUT_SAMPLE_IDS[@]}")
            fi
        else
            if (( ${#ACTIVE_SAMPLE_IDS[@]} == 0 )) && [[ -d "${ACTIVE_READS_DIR}" ]]; then
                discover_paired_reads "${ACTIVE_READS_DIR}" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES >/dev/null 2>&1 || true
            fi
        fi
    elif [[ -z "${RAW_READS_DIR:-}" && -z "${CLEAN_READS_DIR:-}" && "${START_FROM_ORDER:-0}" -gt 1 && "${RUN_FASTP}" == true && -s "${FASTP_CLEAN_SAMPLE_MANIFEST}" ]]; then
        load_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES >/dev/null 2>&1 || true
    fi
}

collect_preliminary_execution_plan() {
    assert_plan_mutable "collect_preliminary_execution_plan"
    resolve_execution_range || return 2
    sync_plan_input_context_readonly
    check_legacy_summary_checkpoint
    classify_stages || return 1
    build_effective_dependency_graph

    local id pub req_act f_name canon_match r_st appl_st enabled_st
    for id in "${STAGE_IDS[@]}"; do
        pub="$(get_stage_public_name "${id}")"
        STAGE_STAGE_NAME["${id}"]="${pub}"
        STAGE_CHECKPOINT_PATH["${id}"]="${CHECKPOINT_DIR}/${id}.done"
        STAGE_PRIMARY_OUTPUT["${id}"]="$(stage_primary_output "${id}")"
        STAGE_PRIMARY_LOG["${id}"]="$(stage_primary_log "${id}")"
        STAGE_INVALIDATED_BY["${id}"]=""
        STAGE_BLOCKING_STAGE["${id}"]=""
        STAGE_DIAGNOSTIC_CODES["${id}"]=""
        STAGE_REASON_DETAIL["${id}"]=""

        enabled_st="${STAGE_CONFIGURED_ENABLED[$id]:-false}"
        appl_st="${STAGE_APPLICABILITY[$id]:-not-applicable}"
        r_st="${STAGE_RANGE_STATUS[$id]:-in-range}"

        STAGE_DEPENDENCIES["${id}"]="${GRAPH_PARENTS[$id]:-}"
        STAGE_DOWNSTREAM["${id}"]="${GRAPH_CHILDREN[$id]:-}"

        req_act="normal"
        if [[ "${RESTART_REQUESTED}" == true ]]; then
            canon_match="$(resolve_stage_id "${RESTART_FROM_NAME}" 2>/dev/null || true)"
            [[ "${canon_match}" == "${id}" ]] && req_act="restart"
        fi
        if [[ "${req_act}" == "normal" ]] && (( ${#FORCE_STAGE_NAMES[@]} > 0 )); then
            for f_name in "${FORCE_STAGE_NAMES[@]}"; do
                canon_match="$(resolve_stage_id "${f_name}" 2>/dev/null || true)"
                if [[ "${canon_match}" == "${id}" ]]; then
                    req_act="force"
                    break
                fi
            done
        elif [[ "${req_act}" == "normal" && "${RESUME_CONTROL}" == force ]]; then
            req_act="force"
        fi
        STAGE_REQUESTED_ACTION["${id}"]="${req_act}"

        if [[ "${r_st}" != in-range ]]; then
            STAGE_REQUIRED["${id}"]=false
            STAGE_ACTION["${id}"]="out-of-range"
            if [[ "${r_st}" == before-start ]]; then
                STAGE_REASON_CODE["${id}"]="before-start-stage"
                STAGE_REASON_DETAIL["${id}"]="Stage is before --start-from ${START_FROM:-${START_FROM_CANONICAL}}"
            else
                STAGE_REASON_CODE["${id}"]="after-stop-stage"
                STAGE_REASON_DETAIL["${id}"]="Stage is after --stop-after ${STOP_AFTER:-${STOP_AFTER_CANONICAL}}"
            fi
            STAGE_CHECKPOINT_STATUS["${id}"]="not-checked"
            STAGE_CHECKPOINT_REASON["${id}"]=""
            STAGE_CHECKPOINT_COMPAT["${id}"]="not-checked"
            STAGE_INPUT_STATUS["${id}"]="not-checked"
            STAGE_RUNTIME_STATUS["${id}"]="not-checked"
            STAGE_DATABASE_STATUS["${id}"]="not-checked"
            STAGE_OUTPUT_STATUS["${id}"]="not-checked"
            STAGE_VALIDATION_STATUS["${id}"]="not-checked"
            STAGE_DEPENDENCIES["${id}"]=""
            if [[ "${req_act}" == force ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" forced-by-user "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }forced-by-user"
            elif [[ "${req_act}" == restart ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" restart-boundary "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }restart-boundary"
            fi
            continue
        fi

        if [[ "${enabled_st}" == false ]]; then
            STAGE_REQUIRED["${id}"]=false
            STAGE_ACTION["${id}"]="disabled"
            STAGE_REASON_CODE["${id}"]="stage-disabled"
            STAGE_REASON_DETAIL["${id}"]="Stage is disabled in configuration"
            STAGE_CHECKPOINT_STATUS["${id}"]="not-applicable"
            STAGE_CHECKPOINT_REASON["${id}"]=""
            STAGE_CHECKPOINT_COMPAT["${id}"]="not-applicable"
            STAGE_INPUT_STATUS["${id}"]="not-applicable"
            STAGE_RUNTIME_STATUS["${id}"]="not-applicable"
            STAGE_DATABASE_STATUS["${id}"]="not-applicable"
            STAGE_OUTPUT_STATUS["${id}"]="not-applicable"
            STAGE_VALIDATION_STATUS["${id}"]="not-applicable"
            STAGE_DEPENDENCIES["${id}"]=""
            if [[ "${req_act}" == force ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" forced-by-user "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }forced-by-user"
            elif [[ "${req_act}" == restart ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" restart-boundary "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }restart-boundary"
            fi
            continue
        fi

        if [[ "${appl_st}" != applicable ]]; then
            STAGE_REQUIRED["${id}"]=false
            STAGE_ACTION["${id}"]="not-applicable"
            STAGE_REASON_CODE["${id}"]="stage-not-applicable"
            case "${id}" in
                01_fastp) STAGE_REASON_DETAIL["${id}"]="External clean reads provided; fastp is not applicable" ;;
                02_megahit) STAGE_REASON_DETAIL["${id}"]="External assembly provided; MEGAHIT is not applicable" ;;
                04_mapping) STAGE_REASON_DETAIL["${id}"]="External coverage provided; internal mapping is not applicable" ;;
                05a_vamb|05b_metabinner|05c_comebin) STAGE_REASON_DETAIL["${id}"]="External bins provided; binning stage is not applicable" ;;
                06_refinement) STAGE_REASON_DETAIL["${id}"]="Refinement is not effective with selected binners or external bins" ;;
                12a_taxonomy_summary) STAGE_REASON_DETAIL["${id}"]="Kraken2 is disabled; taxonomy summary not applicable" ;;
                12b_mag_summary) STAGE_REASON_DETAIL["${id}"]="No MAG analytical stages are enabled; MAG summary not applicable" ;;
                *) STAGE_REASON_DETAIL["${id}"]="Stage is not applicable for current configuration" ;;
            esac
            STAGE_CHECKPOINT_STATUS["${id}"]="not-applicable"
            STAGE_CHECKPOINT_REASON["${id}"]=""
            STAGE_CHECKPOINT_COMPAT["${id}"]="not-applicable"
            STAGE_INPUT_STATUS["${id}"]="not-applicable"
            STAGE_RUNTIME_STATUS["${id}"]="not-applicable"
            STAGE_DATABASE_STATUS["${id}"]="not-applicable"
            STAGE_OUTPUT_STATUS["${id}"]="not-applicable"
            STAGE_VALIDATION_STATUS["${id}"]="not-applicable"
            STAGE_DEPENDENCIES["${id}"]=""
            STAGE_DOWNSTREAM["${id}"]=""
            if [[ "${req_act}" == force ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" forced-by-user "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }forced-by-user"
            elif [[ "${req_act}" == restart ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" restart-boundary "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }restart-boundary"
            fi
            continue
        fi

        STAGE_REQUIRED["${id}"]=true
        STAGE_CHECKPOINT_COMPAT["${id}"]="pending"
    done
}

evaluate_checkpoints_and_assign_actions() {
    assert_plan_mutable "evaluate_checkpoints_and_assign_actions"
    local id req_act in_st run_st db_st out_st blk_cause blk_detail tool tkey db_kind dbkey parent joined
    local -a tools=() _blocked_parents=() _disabled_parents=() _missing_prior_parents=()

    for id in "${STAGE_IDS[@]}"; do
        if ! stage_requires_evaluation "${id}"; then
            if [[ "${STAGE_RANGE_STATUS[$id]:-in-range}" != in-range ]]; then
                _set_stage_skipped_identity "${id}" "not-checked"
            else
                _set_stage_skipped_identity "${id}" "not-applicable"
            fi
            continue
        fi

        req_act="${STAGE_REQUESTED_ACTION[$id]}"
        in_st="available"
        run_st="available"
        db_st="not-applicable"
        out_st="available"
        blk_cause=""
        blk_detail=""
        _blocked_parents=()
        _disabled_parents=()
        _missing_prior_parents=()

        # Precedence Step 6: Functional dependency satisfaction
        for parent in ${GRAPH_PARENTS[$id]:-}; do
            if [[ "${STAGE_RANGE_STATUS[$parent]:-in-range}" == before-start ]]; then
                if ! validate_prior_stage_product "${parent}"; then
                    _missing_prior_parents+=("${parent}")
                fi
            elif [[ "${STAGE_ACTION[$parent]:-}" == blocked ]]; then
                _blocked_parents+=("${parent}")
            elif [[ "${STAGE_CONFIGURED_ENABLED[$parent]:-true}" == false || "${STAGE_ACTION[$parent]:-}" == disabled ]]; then
                _disabled_parents+=("${parent}")
            fi
        done

        if (( ${#_blocked_parents[@]} > 0 || ${#_disabled_parents[@]} > 0 )); then
            local -a _dep_blk=("${_blocked_parents[@]}" "${_disabled_parents[@]}")
            joined="$(printf '%s\n' "${_dep_blk[@]}" | awk '!seen[$0]++' | paste -sd, -)"
            STAGE_ACTION["${id}"]="blocked"
            STAGE_REASON_CODE["${id}"]="dependency-blocked"
            STAGE_BLOCKING_STAGE["${id}"]="${joined}"
            STAGE_REASON_DETAIL["${id}"]="Required upstream stage(s) blocked or disabled: ${joined}"
            STAGE_INPUT_STATUS["${id}"]="not-checked"
            STAGE_RUNTIME_STATUS["${id}"]="not-checked"
            STAGE_DATABASE_STATUS["${id}"]="not-checked"
            STAGE_OUTPUT_STATUS["${id}"]="not-checked"
            STAGE_CHECKPOINT_STATUS["${id}"]="not-inspected"
            STAGE_CHECKPOINT_REASON["${id}"]=""
            STAGE_CHECKPOINT_COMPAT["${id}"]="not-inspected"
            STAGE_VALIDATION_STATUS["${id}"]="not-performed"
            STAGE_EXTERNAL_STATUS["${id}"]="not-checked"
            STAGE_EXTERNAL_METHOD["${id}"]=""
            STAGE_EXTERNAL_FINGERPRINT["${id}"]=""
            STAGE_EXTERNAL_COUNT["${id}"]=0
            STAGE_EXTERNAL_DIAGNOSTIC["${id}"]=""
            STAGE_EXTERNAL_ERROR_MESSAGE["${id}"]=""
            if [[ "${req_act}" == force ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" forced-by-user "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }forced-by-user"
            elif [[ "${req_act}" == restart ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" restart-boundary "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }restart-boundary"
            fi
            continue
        elif (( ${#_missing_prior_parents[@]} > 0 )); then
            joined="$(printf '%s\n' "${_missing_prior_parents[@]}" | awk '!seen[$0]++' | paste -sd, -)"
            STAGE_ACTION["${id}"]="blocked"
            STAGE_REASON_CODE["${id}"]="missing-prior-stage-output"
            STAGE_BLOCKING_STAGE["${id}"]="${joined}"
            STAGE_REASON_DETAIL["${id}"]="Missing or incompatible prior-stage output/checkpoint for before-start dependency: ${joined}"
            STAGE_INPUT_STATUS["${id}"]="unavailable"
            STAGE_RUNTIME_STATUS["${id}"]="not-checked"
            STAGE_DATABASE_STATUS["${id}"]="not-checked"
            STAGE_OUTPUT_STATUS["${id}"]="not-checked"
            STAGE_CHECKPOINT_STATUS["${id}"]="not-inspected"
            STAGE_CHECKPOINT_REASON["${id}"]=""
            STAGE_CHECKPOINT_COMPAT["${id}"]="not-inspected"
            STAGE_VALIDATION_STATUS["${id}"]="not-performed"
            STAGE_EXTERNAL_STATUS["${id}"]="not-checked"
            STAGE_EXTERNAL_METHOD["${id}"]=""
            STAGE_EXTERNAL_FINGERPRINT["${id}"]=""
            STAGE_EXTERNAL_COUNT["${id}"]=0
            STAGE_EXTERNAL_DIAGNOSTIC["${id}"]=""
            STAGE_EXTERNAL_ERROR_MESSAGE["${id}"]=""
            if [[ "${req_act}" == force ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" forced-by-user "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }forced-by-user"
            elif [[ "${req_act}" == restart ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" restart-boundary "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }restart-boundary"
            fi
            continue
        fi

        # Precedence Step 7: Required external/input satisfaction
        case "${id}" in
            01_fastp|02_megahit|03_kraken2|07_reassembly|11_coverm)
                _ensure_plan_reads_discovered ;;
            04_mapping)
                if [[ "${COVERAGE_SOURCE:-internal}" == internal ]]; then
                    _ensure_plan_reads_discovered
                fi ;;
        esac
        resolve_stage_external_identity "${id}"

        case "${id}" in
            01_fastp)
                if [[ -z "${RAW_READS_DIR:-}" ]]; then
                    in_st="not-configured"; blk_cause="external-input-missing"; blk_detail="Raw reads directory (--reads-dir) not configured"
                elif [[ ! -d "${RAW_READS_DIR}" ]]; then
                    in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="Raw reads directory does not exist: ${RAW_READS_DIR}"
                elif [[ "${STAGE_EXTERNAL_STATUS[$id]:-}" != resolved ]]; then
                    in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="No valid paired fastq/fq reads found in ${RAW_READS_DIR}"
                fi ;;
            02_megahit|03_kraken2|07_reassembly|11_coverm)
                if [[ "${ACTIVE_READS_SOURCE:-}" == external-clean || "${RUN_FASTP}" != true ]]; then
                    if [[ -n "${CLEAN_READS_DIR:-}" ]]; then
                        if [[ ! -d "${CLEAN_READS_DIR}" ]]; then
                            in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="Clean reads directory does not exist: ${CLEAN_READS_DIR}"
                        elif [[ "${STAGE_EXTERNAL_STATUS[$id]:-}" != invalid && "${STAGE_EXTERNAL_STATUS[$id]:-}" != resolved && ( "${id}" != 07_reassembly || "${BINS_SOURCE_RESOLVED:-${BINS_SOURCE}}" != external || "${STAGE_EXTERNAL_DIAGNOSTIC[$id]:-}" == reads-missing ) ]]; then
                            in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="No valid paired reads found in ${CLEAN_READS_DIR}"
                        fi
                    elif [[ -n "${RAW_READS_DIR:-}" ]]; then
                        if [[ ! -d "${RAW_READS_DIR}" ]]; then
                            in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="Raw reads directory does not exist: ${RAW_READS_DIR}"
                        elif [[ "${STAGE_EXTERNAL_STATUS[$id]:-}" != invalid && "${STAGE_EXTERNAL_STATUS[$id]:-}" != resolved && ( "${id}" != 07_reassembly || "${BINS_SOURCE_RESOLVED:-${BINS_SOURCE}}" != external || "${STAGE_EXTERNAL_DIAGNOSTIC[$id]:-}" == reads-missing ) ]]; then
                            in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="No valid paired reads found in ${RAW_READS_DIR}"
                        fi
                    else
                        in_st="not-configured"; blk_cause="external-input-missing"; blk_detail="No reads directory provided"
                    fi
                fi
                if [[ -z "${blk_cause}" && "${id}" == 07_reassembly && "${BINS_SOURCE_RESOLVED:-${BINS_SOURCE}}" == external ]]; then
                    if [[ -z "${BINS_DIR_INPUT:-}" ]]; then
                        in_st="not-configured"; blk_cause="external-input-missing"; blk_detail="External bins directory not configured"
                    elif [[ ! -e "${BINS_DIR_INPUT}" ]]; then
                        in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="External bins directory does not exist: ${BINS_DIR_INPUT}"
                    fi
                fi ;;
            04_mapping)
                if [[ "${COVERAGE_SOURCE:-internal}" == internal && ( "${ACTIVE_READS_SOURCE:-}" == external-clean || "${RUN_FASTP}" != true ) ]]; then
                    if [[ -n "${CLEAN_READS_DIR:-}" ]]; then
                        if [[ ! -d "${CLEAN_READS_DIR}" ]]; then
                            in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="Clean reads directory does not exist: ${CLEAN_READS_DIR}"
                        elif [[ "${STAGE_EXTERNAL_STATUS[$id]:-}" != resolved ]]; then
                            in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="No valid paired reads found in ${CLEAN_READS_DIR}"
                        fi
                    elif [[ -n "${RAW_READS_DIR:-}" ]]; then
                        if [[ ! -d "${RAW_READS_DIR}" ]]; then
                            in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="Raw reads directory does not exist: ${RAW_READS_DIR}"
                        elif [[ "${STAGE_EXTERNAL_STATUS[$id]:-}" != resolved ]]; then
                            in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="No valid paired reads found in ${RAW_READS_DIR}"
                        fi
                    else
                        in_st="not-configured"; blk_cause="external-input-missing"; blk_detail="No reads directory provided for mapping"
                    fi
                fi
                if [[ -z "${blk_cause}" && ( -n "${ASSEMBLY_IN:-}" || ( "${RUN_MEGAHIT}" == false && "${STAGE_RANGE_STATUS[02_megahit]:-in-range}" != "before-start" ) ) ]]; then
                    if [[ -z "${ASSEMBLY_IN:-}" ]]; then
                        in_st="not-configured"; blk_cause="external-input-missing"; blk_detail="External assembly (--assembly-in) not configured while MEGAHIT is disabled"
                    elif [[ ! -f "${ASSEMBLY_IN}" || ! -s "${ASSEMBLY_IN}" ]]; then
                        in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="External assembly file not found or empty: ${ASSEMBLY_IN}"
                    fi
                fi ;;
            05a_vamb|05b_metabinner|05c_comebin)
                if [[ -n "${ASSEMBLY_IN:-}" || ( "${RUN_MEGAHIT}" == false && "${STAGE_RANGE_STATUS[02_megahit]:-in-range}" != "before-start" ) ]]; then
                    if [[ -z "${ASSEMBLY_IN:-}" ]]; then
                        in_st="not-configured"; blk_cause="external-input-missing"; blk_detail="External assembly (--assembly-in) not configured while MEGAHIT is disabled"
                    elif [[ ! -f "${ASSEMBLY_IN}" || ! -s "${ASSEMBLY_IN}" ]]; then
                        in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="External assembly file not found or empty: ${ASSEMBLY_IN}"
                    fi
                fi
                if [[ -z "${blk_cause}" && "${COVERAGE_SOURCE:-internal}" == external ]]; then
                    if [[ ( "${id}" == 05a_vamb || "${id}" == 05b_metabinner ) && ( -z "${JGI_DEPTH_FILE_ACTIVE:-${JGI_DEPTH_FILE_INPUT:-}}" || ! -s "${JGI_DEPTH_FILE_ACTIVE:-${JGI_DEPTH_FILE_INPUT}}" ) ]]; then
                        in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="External JGI depth file required for ${id} is missing or empty"
                    elif [[ "${id}" == 05c_comebin && -z "${BAM_DIR_ACTIVE:-${BAM_DIR_INPUT:-}}" && -z "${BAM_MANIFEST_ACTIVE:-${BAM_MANIFEST_INPUT:-}}" && ${#ACTIVE_BAMS[@]} -eq 0 ]]; then
                        in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="External BAM coverage inputs required for ${id} are missing"
                    fi
                fi ;;
            08_checkm2)
                if [[ "${BINS_SOURCE_RESOLVED:-${BINS_SOURCE}}" == external && ( "${RUN_REASSEMBLY}" != true || "${STAGE_APPLICABILITY[07_reassembly]:-}" != applicable ) ]]; then
                    if [[ -z "${BINS_DIR_INPUT:-}" ]]; then
                        in_st="not-configured"; blk_cause="external-input-missing"; blk_detail="External bins directory (--bins-dir) not configured"
                    elif [[ ! -e "${BINS_DIR_INPUT}" ]]; then
                        in_st="unavailable"; blk_cause="external-input-missing"; blk_detail="External bins directory does not exist: ${BINS_DIR_INPUT}"
                    fi
                fi ;;
        esac

        if [[ -z "${blk_cause}" && "${STAGE_EXTERNAL_STATUS[$id]:-}" == invalid ]]; then
            in_st="invalid"
            blk_cause="external-input-invalid"
            blk_detail="Required external input for ${id} is invalid"
            if [[ -n "${STAGE_EXTERNAL_DIAGNOSTIC[$id]:-}" ]]; then
                blk_detail+=": ${STAGE_EXTERNAL_DIAGNOSTIC[$id]}"
                if [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" ${STAGE_EXTERNAL_DIAGNOSTIC[$id]} "* ]]; then
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }${STAGE_EXTERNAL_DIAGNOSTIC[$id]}"
                fi
            fi
            if [[ -n "${STAGE_EXTERNAL_ERROR_MESSAGE[$id]:-}" ]]; then
                blk_detail+=" (${STAGE_EXTERNAL_ERROR_MESSAGE[$id]})"
            fi
        elif [[ -z "${blk_cause}" && ( "${STAGE_EXTERNAL_STATUS[$id]:-}" == unavailable || "${STAGE_EXTERNAL_STATUS[$id]:-}" == unknown ) ]]; then
            in_st="unavailable"
            blk_cause="external-input-missing"
            blk_detail="Required external input for ${id} is unavailable or unresolved"
            if [[ -n "${STAGE_EXTERNAL_DIAGNOSTIC[$id]:-}" ]]; then
                blk_detail+=": ${STAGE_EXTERNAL_DIAGNOSTIC[$id]}"
            fi
        fi

        if [[ -n "${blk_cause}" ]]; then
            STAGE_INPUT_STATUS["${id}"]="${in_st}"
            STAGE_RUNTIME_STATUS["${id}"]="not-checked"
            STAGE_DATABASE_STATUS["${id}"]="not-checked"
            STAGE_OUTPUT_STATUS["${id}"]="not-checked"
            STAGE_ACTION["${id}"]="blocked"
            STAGE_REASON_CODE["${id}"]="${blk_cause}"
            STAGE_REASON_DETAIL["${id}"]="${blk_detail}"
            STAGE_CHECKPOINT_STATUS["${id}"]="not-inspected"
            STAGE_CHECKPOINT_REASON["${id}"]=""
            STAGE_CHECKPOINT_COMPAT["${id}"]="not-inspected"
            STAGE_VALIDATION_STATUS["${id}"]="not-performed"
            if [[ "${req_act}" == force ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" forced-by-user "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }forced-by-user"
            elif [[ "${req_act}" == restart ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" restart-boundary "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }restart-boundary"
            fi
            continue
        fi

        # Precedence Step 8: Relevant runtime and database availability
        resolve_stage_runtime_and_db_identity "${id}"

        mapfile -t tools < <(inventory_stage_tools "${id}")
        if [[ "${EXEC_MODE}" == apptainer ]]; then
            local sif_img=""
            case "${id}" in
                01_fastp) sif_img="fastp.sif" ;;
                02_megahit) sif_img="megahit.sif" ;;
                03_kraken2) sif_img="kraken2_bracken.sif" ;;
                04_mapping) sif_img="mapping_depth.sif" ;;
                05a_vamb) sif_img="vamb.sif" ;;
                05b_metabinner) sif_img="metabinner.sif" ;;
                05c_comebin) sif_img="comebin.sif" ;;
                06_refinement|07_reassembly) sif_img="metawrap.sif" ;;
                08_checkm2) sif_img="checkm2.sif" ;;
                10_gtdbtk) sif_img="gtdbtk.sif" ;;
                11_coverm) sif_img="coverm.sif" ;;
            esac
            if [[ -n "${sif_img}" ]]; then
                if ! command -v apptainer >/dev/null 2>&1 && ! command -v singularity >/dev/null 2>&1; then
                    run_st="unavailable"
                    [[ -z "${blk_cause}" ]] && { blk_cause="runtime-unavailable"; blk_detail="Apptainer or Singularity executable not found on host"; }
                else
                    local s_path="${SIF_DIR:-./containers}/${sif_img}"
                    if [[ -L "${s_path}" && ! -e "${s_path}" ]]; then
                        run_st="unavailable"
                        [[ -z "${blk_cause}" ]] && { blk_cause="runtime-unavailable"; blk_detail="Container image '${sif_img}' is a broken symlink at ${s_path} (runtime-unavailable). Prepare required container images with: make pull-containers"; }
                    elif [[ ! -e "${s_path}" ]]; then
                        run_st="unavailable"
                        [[ -z "${blk_cause}" ]] && { blk_cause="runtime-unavailable"; blk_detail="Container image '${sif_img}' not found at ${s_path} (runtime-unavailable). Prepare required container images with: make pull-containers"; }
                    elif [[ ! -f "${s_path}" ]]; then
                        run_st="unavailable"
                        [[ -z "${blk_cause}" ]] && { blk_cause="runtime-unavailable"; blk_detail="Container image '${sif_img}' at ${s_path} is not a regular file (runtime-unavailable). Prepare required container images with: make pull-containers"; }
                    elif [[ ! -r "${s_path}" ]]; then
                        run_st="unavailable"
                        [[ -z "${blk_cause}" ]] && { blk_cause="runtime-unavailable"; blk_detail="Container image '${sif_img}' is not readable at ${s_path} (runtime-unavailable). Check permissions or stage images with: make pull-containers"; }
                    elif [[ ! -s "${s_path}" ]]; then
                        run_st="unavailable"
                        [[ -z "${blk_cause}" ]] && { blk_cause="runtime-unavailable"; blk_detail="Container image '${sif_img}' is empty (0 bytes) at ${s_path} (runtime-unavailable). Re-stage required container images with: make pull-containers"; }
                    fi
                fi
            fi
        fi

        if [[ "${run_st}" == available ]]; then
            for tool in "${tools[@]}"; do
                [[ -n "${tool}" ]] || continue
                tkey="${id}|${tool}"
                if [[ "${ID_STATUS[$tkey]:-unavailable}" == unavailable ]]; then
                    run_st="unavailable"
                    if [[ -z "${blk_cause}" ]]; then
                        blk_cause="runtime-unavailable"
                        if [[ "${EXEC_MODE}" == apptainer && -n "${sif_img:-}" ]]; then
                            blk_detail="Required tool runtime '${tool}' is unavailable in container image ${SIF_DIR:-./containers}/${sif_img} for ${id} (runtime-unavailable). Prepare required container images with: make pull-containers"
                        else
                            blk_detail="Required tool runtime '${tool}' is unavailable for ${id} in ${EXEC_MODE} mode"
                        fi
                    fi
                    break
                fi
                if [[ "${ID_VERSION[$tkey]:-unknown}" == unknown && "${ID_RUNTIME_FINGERPRINT[$tkey]:-unknown}" == unknown ]]; then
                    run_st="unknown"
                    [[ -z "${blk_cause}" ]] && { blk_cause="runtime-unavailable"; blk_detail="Required tool '${tool}' has neither a resolved version nor a runtime fingerprint"; }
                    break
                fi
            done
        fi

        if [[ "${run_st}" == available && "${EXEC_MODE}" == mamba ]]; then
            if [[ "${id}" == 04_mapping ]]; then
                local aux_bin
                for aux_bin in bowtie2-build jgi_summarize_bam_contig_depths; do
                    if ! command -v "${aux_bin}" >/dev/null 2>&1; then
                        run_st="unavailable"
                        [[ -z "${blk_cause}" ]] && { blk_cause="runtime-unavailable"; blk_detail="Required binary '${aux_bin}' not found in PATH for ${id}"; }
                        break
                    fi
                done
            elif [[ "${id}" == 05b_metabinner && ( -z "${METABINNER_SCRIPTS_DIR:-}" || ! -d "${METABINNER_SCRIPTS_DIR}" ) ]]; then
                run_st="unavailable"
                [[ -z "${blk_cause}" ]] && { blk_cause="runtime-unavailable"; blk_detail="METABINNER_SCRIPTS_DIR not set or not found on host: ${METABINNER_SCRIPTS_DIR:-<unset>}"; }
            fi
        fi

        db_kind=""
        case "${id}" in
            03_kraken2) db_kind="kraken2-bracken" ;;
            08_checkm2) db_kind="checkm2" ;;
            10_gtdbtk) db_kind="gtdbtk" ;;
        esac
        if [[ -n "${db_kind}" ]]; then
            dbkey="${id}|${db_kind}"
            db_st="${ID_DATABASE_STATUS[$dbkey]:-not-configured}"
            case "${db_st}" in
                not-configured)
                    [[ -z "${blk_cause}" ]] && { blk_cause="database-not-configured"; blk_detail="${db_kind} database path is not configured for ${id}"; } ;;
                unavailable)
                    [[ -z "${blk_cause}" ]] && { blk_cause="database-not-configured"; blk_detail="${db_kind} database path does not exist or is unreadable: ${ID_DATABASE_PATH[$dbkey]:-unknown}"; } ;;
                invalid)
                    [[ -z "${blk_cause}" ]] && { blk_cause="database-not-configured"; blk_detail="${db_kind} database failed minimum structural validation: ${ID_DATABASE_PATH[$dbkey]:-unknown}"; } ;;
                unknown)
                    if [[ "${ID_DATABASE_FINGERPRINT[$dbkey]:-unknown}" == unknown && "${ID_DATABASE_RELEASE[$dbkey]:-unknown}" == unknown ]]; then
                        [[ -z "${blk_cause}" ]] && { blk_cause="database-not-configured"; blk_detail="${db_kind} database has no trusted keyfiles or release metadata: ${ID_DATABASE_PATH[$dbkey]:-unknown}"; }
                    fi ;;
            esac
        fi

        local cur_p="${OUTDIR}"
        while [[ ! -d "${cur_p}" && "${cur_p}" != "/" && "${cur_p}" != "." ]]; do
            cur_p="$(dirname "${cur_p}")"
        done
        if [[ ! -w "${cur_p}" ]]; then
            out_st="invalid"
            [[ -z "${blk_cause}" ]] && { blk_cause="output-parent-not-writable"; blk_detail="Nearest parent directory '${cur_p}' is not writable"; }
        else
            if [[ -d "${OUTDIR}" && -e "${STAGE_PRIMARY_OUTPUT[$id]}" ]]; then
                out_st="available"
            else
                out_st="missing"
            fi
        fi

        STAGE_INPUT_STATUS["${id}"]="${in_st}"
        STAGE_RUNTIME_STATUS["${id}"]="${run_st}"
        STAGE_DATABASE_STATUS["${id}"]="${db_st}"
        STAGE_OUTPUT_STATUS["${id}"]="${out_st}"

        if [[ -n "${blk_cause}" ]]; then
            STAGE_ACTION["${id}"]="blocked"
            STAGE_REASON_CODE["${id}"]="${blk_cause}"
            STAGE_REASON_DETAIL["${id}"]="${blk_detail}"
            STAGE_CHECKPOINT_STATUS["${id}"]="not-inspected"
            STAGE_CHECKPOINT_REASON["${id}"]=""
            STAGE_CHECKPOINT_COMPAT["${id}"]="not-inspected"
            STAGE_VALIDATION_STATUS["${id}"]="not-performed"
            if [[ "${req_act}" == force ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" forced-by-user "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }forced-by-user"
            elif [[ "${req_act}" == restart ]]; then
                [[ " ${STAGE_DIAGNOSTIC_CODES[$id]:-} " != *" restart-boundary "* ]] && \
                    STAGE_DIAGNOSTIC_CODES["${id}"]+="${STAGE_DIAGNOSTIC_CODES[$id]:+ }restart-boundary"
            fi
            continue
        fi

        local chk="${CHECKPOINT_DIR}/${id}.done"
        local cfg="${CHECKPOINT_DIR}/${id}.config"
        if [[ -d "${OUTDIR}/.staging" ]] && ! _f09b_check_stage_recovery_readonly "${id}"; then
            STAGE_CHECKPOINT_STATUS["${id}"]="invalid"
            STAGE_CHECKPOINT_REASON["${id}"]="recovery required"
            STAGE_CHECKPOINT_COMPAT["${id}"]="invalid-products"
            STAGE_VALIDATION_STATUS["${id}"]="failed"
            STAGE_ACTION["${id}"]="blocked"
            STAGE_REASON_CODE["${id}"]="checkpoint-invalid"
            STAGE_REASON_DETAIL["${id}"]="Stage publication requires recovery (recovery-required); false reuse prohibited"
        elif [[ ! -d "${OUTDIR}" || ! -f "${chk}" ]]; then
            STAGE_CHECKPOINT_STATUS["${id}"]="missing"
            STAGE_CHECKPOINT_REASON["${id}"]=""
            STAGE_CHECKPOINT_COMPAT["${id}"]="missing"
            STAGE_VALIDATION_STATUS["${id}"]="not-performed"
            STAGE_ACTION["${id}"]="run"
            STAGE_REASON_CODE["${id}"]="checkpoint-missing"
            STAGE_REASON_DETAIL["${id}"]="Checkpoint does not exist"
        elif [[ ! -f "${cfg}" ]]; then
            STAGE_CHECKPOINT_STATUS["${id}"]="legacy"
            STAGE_CHECKPOINT_REASON["${id}"]="manifest missing"
            STAGE_CHECKPOINT_COMPAT["${id}"]="legacy"
            STAGE_VALIDATION_STATUS["${id}"]="not-performed"
            STAGE_ACTION["${id}"]="run"
            STAGE_REASON_CODE["${id}"]="checkpoint-legacy"
            STAGE_REASON_DETAIL["${id}"]="Checkpoint manifest missing"
        else
            local cur_manifest rec_manifest
            cur_manifest="$(checkpoint_config_manifest "${id}" 2>/dev/null || true)"
            rec_manifest="$(cat "${cfg}" 2>/dev/null || true)"
            if ! checkpoint_external_compatible "${id}" "${cur_manifest}" "${rec_manifest}"; then
                STAGE_CHECKPOINT_STATUS["${id}"]="stale"
                STAGE_CHECKPOINT_REASON["${id}"]="external input changed"
                STAGE_CHECKPOINT_COMPAT["${id}"]="incompatible-external-input"
                STAGE_VALIDATION_STATUS["${id}"]="not-performed"
                STAGE_ACTION["${id}"]="run"
                STAGE_REASON_CODE["${id}"]="input-fingerprint-changed"
                STAGE_REASON_DETAIL["${id}"]="External input fingerprint differs from recorded checkpoint"
            elif ! checkpoint_runtime_compatible "${id}" "${cur_manifest}" "${rec_manifest}" 2>/dev/null; then
                STAGE_CHECKPOINT_STATUS["${id}"]="stale"
                STAGE_CHECKPOINT_REASON["${id}"]="runtime identity changed"
                STAGE_CHECKPOINT_COMPAT["${id}"]="incompatible-runtime"
                STAGE_VALIDATION_STATUS["${id}"]="not-performed"
                STAGE_ACTION["${id}"]="run"
                STAGE_REASON_CODE["${id}"]="runtime-fingerprint-changed"
                STAGE_REASON_DETAIL["${id}"]="Tool or runtime identity differs from recorded checkpoint"
            elif ! checkpoint_database_compatible "${id}" "${cur_manifest}" "${rec_manifest}" 2>/dev/null; then
                STAGE_CHECKPOINT_STATUS["${id}"]="stale"
                STAGE_CHECKPOINT_REASON["${id}"]="database identity changed"
                STAGE_CHECKPOINT_COMPAT["${id}"]="incompatible-database"
                STAGE_VALIDATION_STATUS["${id}"]="not-performed"
                STAGE_ACTION["${id}"]="run"
                STAGE_REASON_CODE["${id}"]="database-fingerprint-changed"
                STAGE_REASON_DETAIL["${id}"]="Database identity differs from recorded checkpoint"
            elif [[ "$(comparable_checkpoint_manifest "${id}" "${cur_manifest}")" != "$(comparable_checkpoint_manifest "${id}" "${rec_manifest}")" ]]; then
                STAGE_CHECKPOINT_STATUS["${id}"]="stale"
                STAGE_CHECKPOINT_REASON["${id}"]="manifest changed"
                STAGE_CHECKPOINT_COMPAT["${id}"]="incompatible-config"
                STAGE_VALIDATION_STATUS["${id}"]="not-performed"
                STAGE_ACTION["${id}"]="run"
                STAGE_REASON_CODE["${id}"]="configuration-changed"
                STAGE_REASON_DETAIL["${id}"]="Checkpoint configuration differs from current configuration"
            elif ! _validate_step_products_quiet "${id}"; then
                STAGE_CHECKPOINT_STATUS["${id}"]="invalid"
                STAGE_CHECKPOINT_REASON["${id}"]="products invalid or missing"
                STAGE_CHECKPOINT_COMPAT["${id}"]="invalid-products"
                STAGE_VALIDATION_STATUS["${id}"]="failed"
                STAGE_ACTION["${id}"]="run"
                STAGE_REASON_CODE["${id}"]="product-validation-failed"
                STAGE_REASON_DETAIL["${id}"]="Checkpoint products failed validation or are missing"
            else
                STAGE_CHECKPOINT_STATUS["${id}"]="valid"
                STAGE_CHECKPOINT_REASON["${id}"]="valid"
                STAGE_CHECKPOINT_COMPAT["${id}"]="compatible"
                STAGE_VALIDATION_STATUS["${id}"]="valid"
                STAGE_ACTION["${id}"]="reuse"
                STAGE_REASON_CODE["${id}"]="checkpoint-valid"
                STAGE_REASON_DETAIL["${id}"]="Checkpoint manifest and products are valid"
            fi
        fi
    done
}

apply_force_stage_to_plan() {
    assert_plan_mutable "apply_force_stage_to_plan"
    local id pub node child
    local -a queue=()
    local -A visited=()

    if [[ "${RESUME_CONTROL}" == force ]]; then
        for id in "${STAGE_IDS[@]}"; do
            stage_requires_evaluation "${id}" || continue
            if [[ "${STAGE_ACTION[$id]}" != blocked ]]; then
                STAGE_ACTION["${id}"]="force"
                STAGE_REASON_CODE["${id}"]="forced-by-user"
                STAGE_REASON_DETAIL["${id}"]="Global force rerun requested"
            else
                STAGE_DIAGNOSTIC_CODES["${id}"]="forced-by-user"
            fi
        done
        return 0
    fi

    if (( ${#FORCE_STAGE_NAMES[@]} > 0 )); then
        for pub in "${FORCE_STAGE_NAMES[@]}"; do
            id="$(resolve_stage_id "${pub}")" || exit 2
            if stage_requires_evaluation "${id}"; then
                if [[ "${STAGE_ACTION[$id]}" != blocked ]]; then
                    STAGE_ACTION["${id}"]="force"
                    STAGE_REASON_CODE["${id}"]="forced-by-user"
                    STAGE_REASON_DETAIL["${id}"]="Stage forced by user"
                    queue+=("${id}")
                else
                    STAGE_DIAGNOSTIC_CODES["${id}"]="forced-by-user"
                fi
            fi
        done

        while (( ${#queue[@]} > 0 )); do
            node="${queue[0]}"
            queue=("${queue[@]:1}")
            [[ -n "${visited[$node]:-}" ]] && continue
            visited["${node}"]=1
            for child in ${GRAPH_CHILDREN[$node]:-}; do
                stage_requires_evaluation "${child}" || continue
                if [[ "${STAGE_ACTION[$child]}" != blocked && "${STAGE_ACTION[$child]}" != force ]]; then
                    STAGE_ACTION["${child}"]="run"
                    STAGE_REASON_CODE["${child}"]="upstream-forced"
                    STAGE_REASON_DETAIL["${child}"]="Upstream stage ${node} was forced by user"
                    if [[ -z "${STAGE_INVALIDATED_BY[$child]}" ]]; then
                        STAGE_INVALIDATED_BY["${child}"]="${node}"
                    elif [[ " ${STAGE_INVALIDATED_BY[$child]} " != *" ${node} "* ]]; then
                        STAGE_INVALIDATED_BY["${child}"]+=" ${node}"
                    fi
                    queue+=("${child}")
                fi
            done
        done
    fi
}

apply_restart_from_to_plan() {
    assert_plan_mutable "apply_restart_from_to_plan"
    [[ "${RESTART_REQUESTED}" == true ]] || return 0

    local root node child
    local -a queue=()
    local -A visited=()

    root="$(resolve_stage_id "${RESTART_FROM_NAME}")" || exit 2
    if stage_requires_evaluation "${root}"; then
        if [[ "${STAGE_ACTION[$root]}" != blocked ]]; then
            STAGE_ACTION["${root}"]="restart"
            STAGE_REASON_CODE["${root}"]="restart-boundary"
            STAGE_REASON_DETAIL["${root}"]="Restart boundary requested by user"
            queue+=("${root}")
        else
            STAGE_DIAGNOSTIC_CODES["${root}"]="restart-boundary"
        fi
    fi

    while (( ${#queue[@]} > 0 )); do
        node="${queue[0]}"
        queue=("${queue[@]:1}")
        [[ -n "${visited[$node]:-}" ]] && continue
        visited["${node}"]=1
        for child in ${GRAPH_CHILDREN[$node]:-}; do
            stage_requires_evaluation "${child}" || continue
            if [[ "${STAGE_ACTION[$child]}" != blocked ]]; then
                STAGE_ACTION["${child}"]="run"
                STAGE_REASON_CODE["${child}"]="downstream-of-restart"
                STAGE_REASON_DETAIL["${child}"]="Descendant of restart boundary ${RESTART_FROM_NAME}"
                if [[ -z "${STAGE_INVALIDATED_BY[$child]}" ]]; then
                    STAGE_INVALIDATED_BY["${child}"]="${root}"
                elif [[ " ${STAGE_INVALIDATED_BY[$child]} " != *" ${root} "* ]]; then
                    STAGE_INVALIDATED_BY["${child}"]+=" ${root}"
                fi
                queue+=("${child}")
            fi
        done
    done
}

propagate_plan_invalidation() {
    assert_plan_mutable "propagate_plan_invalidation"
    local node child
    local -a queue=()
    local -A visited=()

    # 1. Propagate blockages along effective graph
    for node in "${STAGE_IDS[@]}"; do
        if [[ "${STAGE_ACTION[$node]}" == blocked ]]; then
            queue+=("${node}")
        fi
    done

    while (( ${#queue[@]} > 0 )); do
        node="${queue[0]}"
        queue=("${queue[@]:1}")
        [[ -n "${visited[$node]:-}" ]] && continue
        visited["${node}"]=1
        for child in ${GRAPH_CHILDREN[$node]:-}; do
            stage_requires_evaluation "${child}" || continue
            if [[ "${STAGE_ACTION[$child]}" != blocked ]]; then
                STAGE_ACTION["${child}"]="blocked"
                STAGE_REASON_CODE["${child}"]="dependency-blocked"
                STAGE_BLOCKING_STAGE["${child}"]="${node}"
                STAGE_REASON_DETAIL["${child}"]="Upstream dependency ${node} is blocked"
                queue+=("${child}")
            fi
        done
    done

    # 2. Propagate rebuilds (run/force/restart invalidates downstream reuse)
    queue=()
    visited=()
    for node in "${STAGE_IDS[@]}"; do
        if [[ "${STAGE_ACTION[$node]}" == run || "${STAGE_ACTION[$node]}" == force || "${STAGE_ACTION[$node]}" == restart ]]; then
            queue+=("${node}")
        fi
    done

    while (( ${#queue[@]} > 0 )); do
        node="${queue[0]}"
        queue=("${queue[@]:1}")
        [[ -n "${visited[$node]:-}" ]] && continue
        visited["${node}"]=1
        for child in ${GRAPH_CHILDREN[$node]:-}; do
            stage_requires_evaluation "${child}" || continue
            if [[ "${STAGE_ACTION[$child]}" == reuse ]]; then
                STAGE_ACTION["${child}"]="run"
                STAGE_REASON_CODE["${child}"]="upstream-invalidated"
                STAGE_REASON_DETAIL["${child}"]="Upstream stage ${node} will be rebuilt"
                if [[ -z "${STAGE_INVALIDATED_BY[$child]}" ]]; then
                    STAGE_INVALIDATED_BY["${child}"]="${node}"
                elif [[ " ${STAGE_INVALIDATED_BY[$child]} " != *" ${node} "* ]]; then
                    STAGE_INVALIDATED_BY["${child}"]+=" ${node}"
                fi
                queue+=("${child}")
            fi
        done
    done
}

validate_execution_plan() {
    assert_plan_mutable "validate_execution_plan"
    local tmp_val
    tmp_val="$(mktemp "${TMPDIR:-/tmp}/metanexus_val.XXXXXX.json")"
    if ! serialize_execution_plan_json > "${tmp_val}"; then
        rm -f "${tmp_val}"
        echo "[ERROR] Failed to serialize plan for validation" >&2
        exit 3
    fi
    local val_rc=0
    PYTHONDONTWRITEBYTECODE=1 python3 -B "${PIPELINE_SCRIPTS_DIR}/execution_plan.py" validate --input "${tmp_val}" || val_rc=$?
    rm -f "${tmp_val}"
    if (( val_rc != 0 )); then
        exit 3
    fi
    return 0
}

_format_stage_precondition_snapshot() {
    local id="$1" tool tkey tools_snap="" db_kind="" dbkey="" db_snap="not-applicable"
    local -a tools=()
    if [[ "${STAGE_RANGE_STATUS[$id]:-in-range}" != in-range ]]; then
        tools_snap="not-checked"
        db_snap="not-checked"
    elif ! stage_requires_evaluation "${id}"; then
        tools_snap="not-applicable"
        db_snap="not-applicable"
    elif [[ "${STAGE_ACTION[$id]:-}" == blocked && "${STAGE_RUNTIME_STATUS[$id]:-not-checked}" == not-checked ]]; then
        tools_snap="not-checked"
        db_snap="not-checked"
    else
        mapfile -t tools < <(inventory_stage_tools "${id}")
        for tool in "${tools[@]}"; do
            [[ -n "${tool}" ]] || continue
            tkey="${id}|${tool}"
            [[ -n "${tools_snap}" ]] && tools_snap+=","
            tools_snap+="${tool}:${ID_STATUS[$tkey]:-missing}:${ID_VERSION[$tkey]:-missing}:${ID_RUNTIME_FINGERPRINT[$tkey]:-missing}"
        done
        case "${id}" in
            03_kraken2) db_kind="kraken2-bracken" ;;
            08_checkm2) db_kind="checkm2" ;;
            10_gtdbtk) db_kind="gtdbtk" ;;
        esac
        if [[ -n "${db_kind}" ]]; then
            dbkey="${id}|${db_kind}"
            db_snap="${ID_DATABASE_STATUS[$dbkey]:-missing}:${ID_DATABASE_RELEASE[$dbkey]:-missing}:${ID_DATABASE_FINGERPRINT[$dbkey]:-missing}"
        fi
    fi

    printf 'action=%s|reason=%s|requested=%s|input=%s|runtime=%s|database=%s|tools=%s|db=%s|ext_status=%s|ext_meth=%s|ext_fp=%s|ext_cnt=%s|ckpt_compat=%s' \
        "${STAGE_ACTION[$id]:-}" \
        "${STAGE_REASON[$id]:-${STAGE_REASON_CODE[$id]:-}}" \
        "${STAGE_REQUESTED_ACTION[$id]:-}" \
        "${STAGE_INPUT_STATUS[$id]:-}" \
        "${STAGE_RUNTIME_STATUS[$id]:-}" \
        "${STAGE_DATABASE_STATUS[$id]:-}" \
        "${tools_snap}" \
        "${db_snap}" \
        "${STAGE_FROZEN_EXTERNAL_STATUS[$id]:-}" \
        "${STAGE_FROZEN_EXTERNAL_METHOD[$id]:-}" \
        "${STAGE_FROZEN_EXTERNAL[$id]:-}" \
        "${STAGE_FROZEN_EXTERNAL_COUNT[$id]:-0}" \
        "${STAGE_CHECKPOINT_COMPAT[$id]:-}"
}

freeze_execution_plan() {
    assert_plan_mutable "freeze_execution_plan"
    if [[ "${STAGE_REGISTRY_VALIDATED:-false}" != true ]]; then
        log_error "[Lifecycle] Cannot freeze execution plan before stage registry validation passes."
        return 3
    fi
    local id tool tkey db_kind dbkey
    local -a tools=()
    STAGE_FROZEN_EXTERNAL_STATUS=()
    STAGE_FROZEN_EXTERNAL_METHOD=()
    STAGE_FROZEN_EXTERNAL=()
    STAGE_FROZEN_EXTERNAL_COUNT=()
    STAGE_PRECONDITIONS=()
    PLAN_EXECUTABLE=true

    for id in "${STAGE_IDS[@]}"; do
        if [[ -z "${STAGE_ACTION[$id]:-}" || -z "${STAGE_REASON_CODE[$id]:-}" ]]; then
            log_error "[Lifecycle] Refusing to freeze unresolved stage action or reason for ${id}."
            exit 3
        fi
        STAGE_REASON["${id}"]="${STAGE_REASON_CODE[$id]}"
        if [[ -z "${STAGE_EXTERNAL_STATUS[$id]:-}" ]]; then
            log_error "[Lifecycle] Refusing to freeze missing external-input status for ${id}."
            exit 3
        fi
        STAGE_FROZEN_EXTERNAL_STATUS["${id}"]="${STAGE_EXTERNAL_STATUS[$id]}"
        STAGE_FROZEN_EXTERNAL_METHOD["${id}"]="${STAGE_EXTERNAL_METHOD[$id]:-}"
        STAGE_FROZEN_EXTERNAL["${id}"]="${STAGE_EXTERNAL_FINGERPRINT[$id]:-}"
        STAGE_FROZEN_EXTERNAL_COUNT["${id}"]="${STAGE_EXTERNAL_COUNT[$id]:-0}"

        if stage_action_will_execute "${id}" || stage_action_is_reusable "${id}"; then
            case "${STAGE_FROZEN_EXTERNAL_STATUS[$id]}" in
                none)
                    if [[ -n "${STAGE_FROZEN_EXTERNAL[$id]}" ]]; then
                        log_error "[Lifecycle] Stage ${id} has external-input status 'none' with non-empty fingerprint."
                        exit 3
                    fi ;;
                resolved)
                    if [[ -z "${STAGE_FROZEN_EXTERNAL[$id]}" || "${STAGE_FROZEN_EXTERNAL[$id]}" == unknown ]]; then
                        log_error "[Lifecycle] Stage ${id} requires external input but resolved fingerprint is empty or unknown."
                        exit 3
                    fi ;;
                *)
                    log_error "[Lifecycle] Stage ${id} cannot freeze executable/reusable action '${STAGE_ACTION[$id]}' with external-input status '${STAGE_FROZEN_EXTERNAL_STATUS[$id]}'."
                    exit 3 ;;
            esac

            mapfile -t tools < <(inventory_stage_tools "${id}")
            for tool in "${tools[@]}"; do
                [[ -n "${tool}" ]] || continue
                tkey="${id}|${tool}"
                if [[ -z "${ID_STATUS[$tkey]:-}" || "${ID_STATUS[$tkey]}" == unavailable ]]; then
                    log_error "[Lifecycle] Stage ${id} cannot freeze action '${STAGE_ACTION[$id]}' with unavailable tool identity for ${tool}."
                    exit 3
                fi
                if [[ "${ID_VERSION[$tkey]:-unknown}" == unknown && "${ID_RUNTIME_FINGERPRINT[$tkey]:-unknown}" == unknown ]]; then
                    log_error "[Lifecycle] Stage ${id} cannot freeze action '${STAGE_ACTION[$id]}' with unresolved version and runtime fingerprint for ${tool}."
                    exit 3
                fi
            done

            db_kind=""
            case "${id}" in
                03_kraken2) db_kind="kraken2-bracken" ;;
                08_checkm2) db_kind="checkm2" ;;
                10_gtdbtk) db_kind="gtdbtk" ;;
            esac
            if [[ -n "${db_kind}" ]]; then
                dbkey="${id}|${db_kind}"
                if [[ "${ID_DATABASE_STATUS[$dbkey]:-}" != available ]]; then
                    log_error "[Lifecycle] Stage ${id} cannot freeze action '${STAGE_ACTION[$id]}' with database status '${ID_DATABASE_STATUS[$dbkey]:-missing}'."
                    exit 3
                fi
            fi
        fi

        if [[ "${STAGE_REQUIRED[$id]:-false}" == true && "${STAGE_ACTION[$id]}" == blocked ]]; then
            PLAN_EXECUTABLE=false
        fi
        STAGE_PRECONDITIONS["${id}"]="$(_format_stage_precondition_snapshot "${id}")"
    done
    PLAN_IS_FROZEN=true
}

_recompute_stage_needs_from_plan() {
    NEEDS_READS=false
    local id needs_it=false
    for id in 01_fastp 02_megahit 03_kraken2 04_mapping 07_reassembly 11_coverm; do
        needs_it=false
        case "${id}" in
            01_fastp) [[ "${RUN_FASTP}" == true && -z "${CLEAN_READS_DIR:-}" ]] && needs_it=true ;;
            02_megahit) [[ "${RUN_MEGAHIT}" == true && -z "${ASSEMBLY_IN:-}" ]] && needs_it=true ;;
            03_kraken2) [[ "${RUN_KRAKEN2}" == true ]] && needs_it=true ;;
            04_mapping) [[ "${RUN_MAPPING}" == true && "${COVERAGE_SOURCE:-internal}" == internal ]] && needs_it=true ;;
            07_reassembly) [[ "${RUN_REASSEMBLY}" == true ]] && needs_it=true ;;
            11_coverm) [[ "${RUN_COVERM}" == true ]] && needs_it=true ;;
        esac
        [[ "${needs_it}" == true ]] || continue
        stage_requires_evaluation "${id}" || continue
        if [[ "${STAGE_ACTION[$id]:-}" == blocked && \
              ( "${STAGE_REASON_CODE[$id]:-}" == dependency-blocked || "${STAGE_REASON_CODE[$id]:-}" == missing-prior-stage-output ) ]]; then
            continue
        fi
        NEEDS_READS=true
        break
    done
    if [[ "${NEEDS_READS}" != true ]]; then
        ACTIVE_READS_DIR=""
        ACTIVE_READS_SOURCE=""
        ACTIVE_SAMPLE_IDS=()
        ACTIVE_R1_FILES=()
        ACTIVE_R2_FILES=()
        INPUT_SAMPLE_IDS=()
        INPUT_R1_FILES=()
        INPUT_R2_FILES=()
        SAMPLE_MANIFEST_ACTIVE=""
    fi
}

collect_execution_plan() {
    verify_effective_configuration_frozen || return 3
    validate_stage_registry_and_graph || return 3
    COLLECTING_PLAN=true
    PLAN_IS_FROZEN=false
    PLAN_EXECUTABLE=false

    init_identity_caches
    collect_preliminary_execution_plan || { local _cep_rc=$?; COLLECTING_PLAN=false; return "${_cep_rc}"; }
    evaluate_checkpoints_and_assign_actions || { COLLECTING_PLAN=false; return 1; }
    validate_current_identity_plan || { COLLECTING_PLAN=false; return 3; }
    apply_force_stage_to_plan || { COLLECTING_PLAN=false; return 1; }
    apply_restart_from_to_plan || { COLLECTING_PLAN=false; return 1; }
    propagate_plan_invalidation || { COLLECTING_PLAN=false; return 1; }
    _recompute_stage_needs_from_plan
    validate_execution_plan || { COLLECTING_PLAN=false; return 3; }
    freeze_execution_plan || { COLLECTING_PLAN=false; return 3; }

    COLLECTING_PLAN=false
    return 0
}

enforce_plan_executability() {
    if [[ "${PLAN_IS_FROZEN}" != true ]]; then
        log_error "[Lifecycle] Cannot enforce plan executability before the execution plan is frozen."
        exit 3
    fi
    if [[ "${PLAN_EXECUTABLE}" == true ]]; then
        return 0
    fi
    local id pub blocked_count=0
    for id in "${STAGE_IDS[@]}"; do
        if [[ "${STAGE_REQUIRED[$id]:-false}" == true && "${STAGE_ACTION[$id]:-}" == blocked ]]; then
            pub="$(get_stage_public_name "${id}")"
            log_error "[Blocked:${STAGE_REASON_CODE[$id]:-unknown}] Required stage ${id} (${pub}) is blocked: ${STAGE_REASON_DETAIL[$id]:-${STAGE_REASON_CODE[$id]:-resource unavailable}}"
            blocked_count=$((blocked_count + 1))
        fi
    done
    if [[ "${DRY_RUN}" == true ]]; then
        log_error "[DRY-RUN] Execution plan is non-executable (${blocked_count} required stage(s) blocked). Resolve blocked resources above and retry."
    else
        log_error "Execution plan is non-executable (${blocked_count} required stage(s) blocked). Aborting before persistent OUTDIR initialization."
    fi
    PIPELINE_TERMINATION_RECORDED=true
    exit 1
}

verify_stage_preconditions() {
    local id="$1"
    if [[ "${PLAN_IS_FROZEN}" != true ]]; then
        log_error "[Lifecycle] verify_stage_preconditions called before execution plan was frozen (${id})."
        exit 3
    fi
    local recorded="${STAGE_PRECONDITIONS[$id]:-}"
    if [[ -z "${recorded}" ]]; then
        log_error "[Lifecycle] Frozen precondition snapshot missing for stage ${id}."
        exit 3
    fi
    if [[ -z "${STAGE_FROZEN_EXTERNAL_STATUS[$id]:-}" ]]; then
        log_error "[Lifecycle] Frozen external-input status missing for stage ${id}."
        exit 3
    fi
    local current_snapshot
    current_snapshot="$(_format_stage_precondition_snapshot "${id}")"
    if [[ "${recorded}" != "${current_snapshot}" ]]; then
        log_error "[Lifecycle] Frozen stage state or planned_action was mutated after freeze for ${id} (frozen='${recorded}', current='${current_snapshot}')."
        exit 3
    fi

    if ! stage_action_will_execute "${id}" && ! stage_action_is_reusable "${id}"; then
        return 0
    fi

    verify_stage_external_input_frozen "${id}" || return 1
    assert_runtime_identity_frozen "${id}" || return 1
    assert_database_identity_frozen "${id}" || return 1

    if stage_action_is_reusable "${id}"; then
        local chk="${CHECKPOINT_DIR}/${id}.done"
        local cfg="${CHECKPOINT_DIR}/${id}.config"
        if [[ ! -f "${chk}" || ! -r "${chk}" || ! -f "${cfg}" || ! -r "${cfg}" ]]; then
            log_error "[Precondition:checkpoint-missing] Checkpoint or manifest disappeared after planning for reusable stage ${id}; full replanning required."
            return 1
        fi
        local cur_manifest rec_manifest
        cur_manifest="$(checkpoint_config_manifest "${id}")"
        rec_manifest="$(cat "${cfg}")"
        if [[ "$(comparable_checkpoint_manifest "${id}" "${cur_manifest}")" != "$(comparable_checkpoint_manifest "${id}" "${rec_manifest}")" ]] || \
           ! checkpoint_identity_compatible "${id}" "${cur_manifest}" "${rec_manifest}" || \
           ! checkpoint_external_compatible "${id}" "${cur_manifest}" "${rec_manifest}"; then
            log_error "[Precondition:checkpoint-incompatible] Checkpoint compatibility became invalid after planning for reusable stage ${id}; full replanning required."
            return 1
        fi
    fi
    return 0
}

write_resume_plan() {
    local id public display action active checkpoint manifest reason
    RESUME_PLAN_FILE="${OUTDIR}/resume_plan.tsv"
    printf 'stage_internal_id\tstage_public_name\tstage_display_name\tactive\tplanned_action\treason\tcheckpoint_path\tmanifest_path\n'
    for id in "${STAGE_IDS[@]}"; do
        public="$(get_stage_public_name "${id}")"
        display="$(get_stage_display_name "${id}")"
        active="${STAGE_STATE[$id]}"
        action="${STAGE_ACTION[$id]}"
        checkpoint="${CHECKPOINT_DIR}/${id}.done"
        manifest="${CHECKPOINT_DIR}/${id}.config"
        reason="${STAGE_REASON[$id]}"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${id}" "${public}" "${display}" \
            "${active}" "${action}" "${reason}" "${checkpoint}" "${manifest}"
    done
}

persist_resume_plan() {
    if [[ "${DRY_RUN}" == true ]]; then
        log_info "[Plan] Dry-run: resume_plan.tsv will not be written."
        return 0
    fi
    mkdir -p "${OUTDIR}"
    write_resume_plan > "${OUTDIR}/resume_plan.tsv"
    RESUME_PLAN_FILE="${OUTDIR}/resume_plan.tsv"
    log_info "Resume plan written to ${RESUME_PLAN_FILE}."
}

initialize_run_status() {
    RUN_MANIFEST_FILE="${LOGS_DIR}/run_manifest.tsv"
    STAGE_STATUS_FILE="${LOGS_DIR}/stage_status.tsv"
    RUN_STATUS_FILE="${OUTDIR}/run_status.tsv"

    [[ "${DRY_RUN}" == true ]] && return 0
    mkdir -p "${LOGS_DIR}" "${OUTDIR}"

    local cpu_req="NA"
    if [[ -n "${SLURM_CPUS_PER_TASK:-}" ]]; then
        cpu_req="${SLURM_CPUS_PER_TASK}"
    elif [[ -n "${PBS_NP:-}" ]]; then
        cpu_req="${PBS_NP}"
    fi

    local mem_lim="NA"
    if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
        mem_lim="${SLURM_MEM_PER_NODE}"
    fi

    local -a keep_tmp_args=()
    [[ "${KEEP_TEMPORARY}" == true ]] && keep_tmp_args=(--keep-temporary)

    PYTHONDONTWRITEBYTECODE=1 python3 -B "${BENCHMARK_WRITER}" init \
        --run-manifest-path "${RUN_MANIFEST_FILE}" \
        --stage-status-path "${STAGE_STATUS_FILE}" \
        --compat-run-status-path "${RUN_STATUS_FILE}" \
        --resume-plan-path "${RESUME_PLAN_FILE}" \
        --checkpoint-dir "${CHECKPOINT_DIR}" \
        --run-id "${RUN_ID}" \
        --pipeline-version "${PIPELINE_VERSION}" \
        --profile "${REQUESTED_PROFILE:-custom}" \
        --execution-mode "${EXEC_MODE}" \
        --start-time-utc "${PIPELINE_START_TIME_UTC}" \
        --outdir "${OUTDIR}" \
        --command-line "${PIPELINE_INVOCATION_COMMAND}" \
        --hostname "${PIPELINE_HOSTNAME:-unknown}" \
        --cpu-requested "${cpu_req}" \
        --threads-effective "${THREADS}" \
        --memory-limit-bytes "${mem_lim}" \
        --active-sample-count "${#ACTIVE_SAMPLE_IDS[@]}" \
        --active-reads-source "${ACTIVE_READS_SOURCE:-none}" \
        --sample-manifest-path "${SAMPLE_MANIFEST_ACTIVE:-NA}" \
        --sample-manifest-fingerprint "${ACTIVE_SAMPLE_MANIFEST_FINGERPRINT:-NA}" \
        --assembly-source "$([[ -n "${ASSEMBLY_IN}" ]] && echo external || echo megahit)" \
        --assembly-path "${CONTIGS:-NA}" \
        --assembly-fingerprint "${ASSEMBLY_FINGERPRINT:-NA}" \
        --bins-source-requested "${BINS_SOURCE:-NA}" \
        --bins-source-resolved "${BINS_SOURCE_RESOLVED:-NA}" \
        --bins-fingerprint "${EXTERNAL_BINS_FINGERPRINT:-NA}" \
        --min-completeness "${MIN_COMPLETENESS}" \
        --max-contamination "${MAX_CONTAMINATION}" \
        --tmpdir-source "${PIPELINE_TMPDIR_SOURCE:-fallback}" \
        --tmpdir-base "${PIPELINE_TMPDIR_BASE:-NA}" \
        "${keep_tmp_args[@]}" \
        --software-inventory-path "${LOGS_DIR}/software_versions.tsv" \
        --database-inventory-path "${LOGS_DIR}/database_versions.tsv" \
        --error-history-path "${LOGS_DIR}/errors.tsv" \
        --last-error-path "${LOGS_DIR}/last_error.json" \
        --taxonomy-summary-path "${SUMMARY_DIR}/taxonomy_summary.tsv" \
        --mag-summary-path "${SUMMARY_DIR}/mag_summary.tsv" \
        --run-overview-path "${SUMMARY_DIR}/run_overview.tsv" \
        --warning-count "0" \
        --error-count "0"

    RUN_STATUS_INITIALIZED=true
}

update_run_status() {
    local id="$1" status="$2"
    [[ "${DRY_RUN}" == true || "${RUN_STATUS_INITIALIZED}" != true ]] && return 0
    STAGE_FINAL_STATUS["${id}"]="${status}"
    : "${STAGE_START_TIME[$id]:-}" "${STAGE_END_TIME[$id]:-}" "${STAGE_EXIT_CODE[$id]:-}"
    PYTHONDONTWRITEBYTECODE=1 python3 -B "${BENCHMARK_WRITER}" sync-compat \
        --stage-status-path "${STAGE_STATUS_FILE}" \
        --compat-run-status-path "${RUN_STATUS_FILE}" \
        --run-id "${RUN_ID}" >/dev/null 2>&1 || true
}

assert_path_within_outdir() {
    local path="$1" base resolved
    base="$(realpath -m "${OUTDIR}")"
    resolved="$(realpath -m "${path}")"
    [[ "${resolved}" == "${base}" || "${resolved}" == "${base}/"* ]] || {
        log_error "Refusing to modify path outside OUTDIR: ${path}"
        return 1
    }
}

clean_stage_outputs() {
    local id="$1" path
    local -a paths=()
    case "${id}" in
        01_fastp) paths=("${QC_DIR}") ;;
        03_kraken2) paths=("${KRAKEN2_DIR}") ;;
        02_megahit) paths=("${ASSEMBLY_DIR}") ;;
        04_mapping) paths=("${MAPPING_DIR}" "${BINNING_DIR}/depth_matrix.txt") ;;
        05a_vamb) paths=("${VAMB_DIR}/vamb_out" "${VAMB_FINAL_BINS_DIR}" "${VAMB_ABUNDANCE_TSV}") ;;
        05b_metabinner) paths=("${METABINNER_DIR}") ;;
        05c_comebin) paths=("${COMEBIN_DIR}") ;;
        06_refinement) paths=("${REFINEMENT_DIR}") ;;
        07_reassembly) paths=("${REASSEMBLY_DIR}") ;;
        08_checkm2) paths=("${CHECKM2_DIR}") ;;
        09_filter_mags) paths=("${MAGS_DIR}") ;;
        10_gtdbtk) paths=("${GTDBTK_DIR}") ;;
        11_coverm) paths=("${ABUNDANCE_DIR}") ;;
        12a_taxonomy_summary) paths=("${SUMMARY_DIR}/taxonomy_summary.tsv" "${SUMMARY_DIR}/taxonomy_summary.meta.json") ;;
        12b_mag_summary) paths=("${SUMMARY_DIR}/mag_summary.tsv" "${SUMMARY_DIR}/mag_summary.meta.json") ;;
        12c_run_overview) paths=("${SUMMARY_DIR}/run_overview.tsv" "${SUMMARY_DIR}/run_overview.meta.json") ;;
        12_summary) paths=("${SUMMARY_DIR}/final_summary.tsv") ;;
        *) log_error "Cannot clean unknown stage ID: ${id}"; return 1 ;;
    esac
    for path in "${paths[@]}"; do
        assert_path_within_outdir "${path}" || return 1
        local protected_path
        protected_path="$(realpath -m "${path}")"
        case "${protected_path}" in
            "$(realpath -m "${LOGS_DIR}/inventory")"|\
            "$(realpath -m "${LOGS_DIR}/inventory")"/*|\
            "$(realpath -m "${LOGS_DIR}/disk_space.current.tsv")"|\
            "$(realpath -m "${LOGS_DIR}/disk_space.tsv")"|\
            "$(realpath -m "${LOGS_DIR}/run_manifest.tsv")"|\
            "$(realpath -m "${LOGS_DIR}/stage_status.tsv")"|\
            "$(realpath -m "${OUTDIR}/run_status.tsv")"|\
            "$(realpath -m "${LOGS_DIR}/software_versions.tsv")"|\
            "$(realpath -m "${LOGS_DIR}/database_versions.tsv")"|\
            "$(realpath -m "${LOGS_DIR}/errors.tsv")"|\
            "$(realpath -m "${LOGS_DIR}/last_error.json")"|\
            "$(realpath -m "${LOGS_DIR}/checkpoint_state")"|\
            "$(realpath -m "${LOGS_DIR}/checkpoint_state")"/*|\
            "$(realpath -m "${LOGS_DIR}/last_valid_checkpoint.state")"|\
            "$(realpath -m "${LOGS_DIR}")"/.error_recorded.*)
                log_error "Refusing to clean protected persistent error or inventory path: ${path}"
                return 1 ;;
        esac
        if [[ "${id}" == 05a_vamb ]]; then
            local external_input external_input_abs output_abs
            for external_input in "${ASSEMBLY_IN}" "${JGI_DEPTH_FILE_ACTIVE}"; do
                [[ -n "${external_input}" && -e "${external_input}" ]] || continue
                external_input_abs="$(realpath -m "${external_input}")"
                output_abs="$(realpath -m "${path}")"
                if [[ "${external_input_abs}" == "${output_abs}" || \
                      "${external_input_abs}" == "${output_abs}/"* ]]; then
                    log_error "Refusing to clean Vamb outputs because an external input is inside a controlled output path: ${external_input}"
                    return 1
                fi
            done
        fi
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Plan] Would clean controlled output: ${path}"
        elif [[ -e "${path}" || -L "${path}" || -e "${CHECKPOINT_DIR}/${id}.done" || -L "${CHECKPOINT_DIR}/${id}.done" || -e "${CHECKPOINT_DIR}/${id}.config" || -L "${CHECKPOINT_DIR}/${id}.config" || -e "${OUTDIR}/.staging/${RUN_ID}/${id}" || -L "${OUTDIR}/.staging/${RUN_ID}/${id}" ]]; then
            if [[ "${id}" != "12_summary" ]]; then
                _f09c_execute_stage_cleanup "${id}" "stage-only" "clean-stage-outputs" || return 1
                break
            fi
        fi
    done
}

calculate_stage_needs() {
    NEEDS_READS=false
    NEEDS_ASSEMBLY=false
    NEEDS_MAGS=false

    if { [[ "${RUN_FASTP}" == true && -z "${CLEAN_READS_DIR:-}" ]] && stage_in_scope 01_fastp; } || \
       { [[ "${RUN_KRAKEN2}" == true ]] && stage_in_scope 03_kraken2; } || \
       { [[ "${RUN_MEGAHIT}" == true && -z "${ASSEMBLY_IN:-}" ]] && stage_in_scope 02_megahit; } || \
       { [[ "${RUN_MAPPING}" == true && "${COVERAGE_SOURCE:-internal}" == internal ]] && stage_in_scope 04_mapping; } || \
       { [[ "${RUN_REASSEMBLY}" == true ]] && stage_in_scope 07_reassembly; } || \
       { [[ "${RUN_COVERM}" == true ]] && stage_in_scope 11_coverm; }; then
        NEEDS_READS=true
    fi
    if { [[ "${RUN_MEGAHIT}" == true && -z "${ASSEMBLY_IN:-}" ]] && stage_in_scope 02_megahit; } || \
       { [[ "${RUN_MAPPING}" == true && "${COVERAGE_SOURCE:-internal}" == internal ]] && stage_in_scope 04_mapping; } || \
       { [[ "${RUN_BINNING}" == true && -z "${BINS_DIR_INPUT:-}" ]] && \
         { { binner_selected vamb && stage_in_scope 05a_vamb; } || \
           { binner_selected metabinner && stage_in_scope 05b_metabinner; } || \
           { binner_selected comebin && stage_in_scope 05c_comebin; }; }; }; then
        NEEDS_ASSEMBLY=true
    fi
    if { [[ "${RUN_MAG_FILTERING}" == true ]] && stage_in_scope 09_filter_mags; } || \
       { [[ "${RUN_GTDBTK}" == true ]] && stage_in_scope 10_gtdbtk; } || \
       { [[ "${RUN_COVERM}" == true ]] && stage_in_scope 11_coverm; } || \
       { [[ "${RUN_SUMMARY}" == true && "${RUN_MAG_SUMMARY}" == true ]] && stage_in_scope 12b_mag_summary; }; then
        NEEDS_MAGS=true
    fi
}

binner_selected() {
    local requested="$1" selected
    for selected in "${SELECTED_BINNER_ARRAY[@]}"; do
        [[ "${selected}" == "${requested}" ]] && return 0
    done
    return 1
}

get_binner_bins_dir() {
    case "$1" in
        vamb) printf '%s\n' "${VAMB_FINAL_BINS_DIR}" ;;
        metabinner) printf '%s\n' "${METABINNER_FINAL_BINS_DIR}" ;;
        comebin) printf '%s\n' "${COMEBIN_FINAL_BINS_DIR}" ;;
        *) log_error "Unknown binner: $1"; return 1 ;;
    esac
}

_check_external_bins_outdir_cycle() {
    local source_dir="$1" outdir_real="" external_real=""

    if [[ -z "${source_dir}" ]]; then
        log_error "--bins-dir requires a directory value."
        return 1
    fi
    if [[ ! -d "${source_dir}" ]]; then
        log_error "External bins directory not found: ${source_dir}"
        return 1
    fi

    outdir_real="$(realpath -m "${OUTDIR}")"
    external_real="$(realpath -- "${source_dir}")"

    if [[ "${external_real}" == "/" ]]; then
        log_error "External bins directory cannot be the filesystem root."
        return 1
    fi
    if [[ "${external_real}" == "${outdir_real}" || "${external_real}" == "${outdir_real}/"* || "${outdir_real}" == "${external_real}" || "${outdir_real}" == "${external_real}/"* ]]; then
        log_error "External bins directory cannot be OUTDIR or be inside/outside of each other in a way that cycles inputs and outputs: ${source_dir}"
        return 1
    fi
    return 0
}

_resolve_external_bins_direct_consumer() {
    local _rebc_out_var="${1:-}" _rebc_consumer=""
    if [[ -z "${BINS_DIR_INPUT}" || "${BINS_SOURCE_RESOLVED:-}" != "external" ]]; then
        return 1
    fi
    if [[ "${RUN_REASSEMBLY}" == true && "${STAGE_APPLICABILITY[07_reassembly]:-not-applicable}" == applicable ]]; then
        if [[ "${STAGE_RANGE_STATUS[07_reassembly]:-in-range}" == "in-range" ]]; then
            _rebc_consumer="07_reassembly"
        else
            return 1
        fi
    elif [[ "${RUN_CHECKM2}" == true && "${STAGE_APPLICABILITY[08_checkm2]:-not-applicable}" == applicable && "${STAGE_RANGE_STATUS[08_checkm2]:-in-range}" == "in-range" ]]; then
        _rebc_consumer="08_checkm2"
    else
        return 1
    fi
    if [[ "${STAGE_ACTION[$_rebc_consumer]:-}" == "blocked" ]] && \
       [[ "${STAGE_REASON_CODE[$_rebc_consumer]:-}" == "dependency-blocked" || "${STAGE_REASON_CODE[$_rebc_consumer]:-}" == "missing-prior-stage-output" ]]; then
        return 1
    fi
    [[ -n "${_rebc_out_var}" ]] && printf -v "${_rebc_out_var}" '%s' "${_rebc_consumer}"
    return 0
}

_canonical_stat_member() {
    local target="$1"
    local out_type_var="${2:-}" out_size_var="${3:-}" out_mtime_var="${4:-}"
    local out_lraw_var="${5:-}" out_lreal_var="${6:-}" out_dev_var="${7:-}" out_ino_var="${8:-}"

    local raw_kind="" deref_line="" deref_kind="" sz="" raw_mtime="" dev="" ino=""
    local ftype="" lraw="" lreal="" mtime_ns=""

    raw_kind="$(LC_ALL=C stat -c '%F' -- "${target}" 2>/dev/null)" || return 1
    case "${raw_kind}" in
        "regular file")
            ftype="regular"
            deref_line="$(LC_ALL=C stat -c '%F|%s|%.9Y|%d|%i' -- "${target}" 2>/dev/null)" || return 1
            ;;
        "symbolic link")
            ftype="symlink"
            lraw="$(readlink -- "${target}" 2>/dev/null)" || return 1
            lreal="$(realpath -- "${target}" 2>/dev/null)" || return 1
            deref_line="$(LC_ALL=C stat -L -c '%F|%s|%.9Y|%d|%i' -- "${target}" 2>/dev/null)" || return 1
            ;;
        *)
            return 1
            ;;
    esac

    IFS='|' read -r deref_kind sz raw_mtime dev ino <<< "${deref_line}"
    if [[ "${deref_kind}" != "regular file" ]] || [[ ! "${sz}" =~ ^[0-9]+$ ]] || (( sz <= 0 )); then
        return 1
    fi
    if [[ "${raw_mtime}" =~ ^([0-9]+)\.([0-9]{9})$ ]]; then
        mtime_ns=$(( 10#${BASH_REMATCH[1]} * 1000000000 + 10#${BASH_REMATCH[2]} ))
    else
        mtime_ns="$(PYTHONDONTWRITEBYTECODE=1 python3 -c 'import os,sys; print(os.stat(sys.argv[1]).st_mtime_ns)' "${target}" 2>/dev/null)" || return 1
    fi

    [[ -n "${out_type_var}" ]] && printf -v "${out_type_var}" '%s' "${ftype}"
    [[ -n "${out_size_var}" ]] && printf -v "${out_size_var}" '%s' "${sz}"
    [[ -n "${out_mtime_var}" ]] && printf -v "${out_mtime_var}" '%s' "${mtime_ns}"
    [[ -n "${out_lraw_var}" ]] && printf -v "${out_lraw_var}" '%s' "${lraw}"
    [[ -n "${out_lreal_var}" ]] && printf -v "${out_lreal_var}" '%s' "${lreal}"
    [[ -n "${out_dev_var}" ]] && printf -v "${out_dev_var}" '%s' "${dev}"
    [[ -n "${out_ino_var}" ]] && printf -v "${out_ino_var}" '%s' "${ino}"
    return 0
}

_parse_external_bins_manifest_kv() {
    local _pebm_manifest_path="$1"
    local _pebm_out_gen_id_var="$2" _pebm_out_meth_var="$3" _pebm_out_fp_var="$4" \
          _pebm_out_cnt_var="$5" _pebm_out_status_var="$6" _pebm_out_src_var="$7" \
          _pebm_out_utc_var="$8" _pebm_out_bins_var="$9"

    if [[ -L "${_pebm_manifest_path}" || ! -f "${_pebm_manifest_path}" || ! -s "${_pebm_manifest_path}" ]]; then
        return 1
    fi

    local _pebm_gen_id="" _pebm_meth="" _pebm_fp="" _pebm_cnt="" _pebm_comp="" _pebm_src="" _pebm_utc=""
    local _pebm_line="" _pebm_key="" _pebm_val=""
    local _pebm_seen_gen_id=false _pebm_seen_meth=false _pebm_seen_fp=false _pebm_seen_cnt=false \
          _pebm_seen_comp=false _pebm_seen_src=false _pebm_seen_utc=false
    local -a _pebm_member_bins=()
    local -A _pebm_seen_bins=()

    while IFS= read -r _pebm_line || [[ -n "${_pebm_line}" ]]; do
        [[ -z "${_pebm_line}" ]] && continue
        [[ "${_pebm_line}" == *=* ]] || return 1
        _pebm_key="${_pebm_line%%=*}"
        _pebm_val="${_pebm_line#*=}"
        case "${_pebm_key}" in
            generation_id)
                [[ "${_pebm_seen_gen_id}" == true ]] && return 1
                _pebm_seen_gen_id=true
                if [[ -z "${_pebm_val}" || "${_pebm_val}" == */* || "${_pebm_val}" == .* ]]; then
                    return 1
                fi
                _pebm_gen_id="${_pebm_val}" ;;
            method)
                [[ "${_pebm_seen_meth}" == true ]] && return 1
                _pebm_seen_meth=true
                [[ -z "${_pebm_val}" ]] && return 1
                _pebm_meth="${_pebm_val}" ;;
            source_fingerprint)
                [[ "${_pebm_seen_fp}" == true ]] && return 1
                _pebm_seen_fp=true
                [[ -z "${_pebm_val}" ]] && return 1
                _pebm_fp="${_pebm_val}" ;;
            member_count)
                [[ "${_pebm_seen_cnt}" == true ]] && return 1
                _pebm_seen_cnt=true
                [[ "${_pebm_val}" =~ ^[1-9][0-9]*$ ]] || return 1
                _pebm_cnt="${_pebm_val}" ;;
            completion_status)
                [[ "${_pebm_seen_comp}" == true ]] && return 1
                _pebm_seen_comp=true
                [[ -z "${_pebm_val}" ]] && return 1
                _pebm_comp="${_pebm_val}" ;;
            source_dir)
                [[ "${_pebm_seen_src}" == true ]] && return 1
                _pebm_seen_src=true
                [[ -z "${_pebm_val}" ]] && return 1
                _pebm_src="${_pebm_val}" ;;
            created_at_utc)
                [[ "${_pebm_seen_utc}" == true ]] && return 1
                _pebm_seen_utc=true
                [[ -z "${_pebm_val}" ]] && return 1
                _pebm_utc="${_pebm_val}" ;;
            member_bin)
                if [[ -z "${_pebm_val}" || "${_pebm_val}" == */* || "${_pebm_val}" != *.fa || \
                      "${_pebm_val}" == ".fa" || "${_pebm_val}" == "." || "${_pebm_val}" == ".." ]]; then
                    return 1
                fi
                if [[ -n "${_pebm_seen_bins[$_pebm_val]:-}" ]]; then
                    return 1
                fi
                _pebm_seen_bins["${_pebm_val}"]=1
                _pebm_member_bins+=("${_pebm_val}") ;;
            *)
                return 1 ;;
        esac
    done < "${_pebm_manifest_path}"

    if [[ "${_pebm_seen_gen_id}" != true || "${_pebm_seen_meth}" != true || "${_pebm_seen_fp}" != true || \
          "${_pebm_seen_cnt}" != true || "${_pebm_seen_comp}" != true || "${_pebm_seen_src}" != true || \
          "${_pebm_seen_utc}" != true ]]; then
        return 1
    fi
    if (( ${#_pebm_member_bins[@]} == 0 )); then
        return 1
    fi

    [[ -n "${_pebm_out_gen_id_var}" ]] && printf -v "${_pebm_out_gen_id_var}" '%s' "${_pebm_gen_id}"
    [[ -n "${_pebm_out_meth_var}" ]] && printf -v "${_pebm_out_meth_var}" '%s' "${_pebm_meth}"
    [[ -n "${_pebm_out_fp_var}" ]] && printf -v "${_pebm_out_fp_var}" '%s' "${_pebm_fp}"
    [[ -n "${_pebm_out_cnt_var}" ]] && printf -v "${_pebm_out_cnt_var}" '%s' "${_pebm_cnt}"
    [[ -n "${_pebm_out_status_var}" ]] && printf -v "${_pebm_out_status_var}" '%s' "${_pebm_comp}"
    [[ -n "${_pebm_out_src_var}" ]] && printf -v "${_pebm_out_src_var}" '%s' "${_pebm_src}"
    [[ -n "${_pebm_out_utc_var}" ]] && printf -v "${_pebm_out_utc_var}" '%s' "${_pebm_utc}"
    if [[ -n "${_pebm_out_bins_var}" ]]; then
        local -n _pebm_bins_ref="${_pebm_out_bins_var}"
        _pebm_bins_ref=("${_pebm_member_bins[@]}")
    fi
    return 0
}

# Exclusive per-OUTDIR run lock policy (F-06V):
# - Normal execution holds an exclusive non-blocking flock on <OUTDIR>/.metanexus-run.lock
#   until pipeline termination. Read-only inspection/plan/dry-run modes do not acquire it.
# - Lock file creation creates only OUTDIR on demand when needed, rejects symlinks, and never
#   unlinks the lock file while another process may reference the path.
_acquire_pipeline_run_lock() {
    local outdir_target="${1:-${OUTDIR:-}}"
    if [[ -z "${outdir_target}" ]]; then
        log_error "[Lock] Cannot acquire pipeline run lock: OUTDIR is empty."
        return 1
    fi

    local outdir_check="${outdir_target}"
    while [[ "${outdir_check}" != "/" && "${outdir_check}" == */ ]]; do
        outdir_check="${outdir_check%/}"
    done
    if [[ -L "${outdir_check}" ]]; then
        log_error "[Lock] Refusing to use symlinked output directory for pipeline run lock: ${outdir_target}"
        return 1
    fi
    if [[ -e "${outdir_check}" && ! -d "${outdir_check}" ]]; then
        log_error "[Lock] Output path exists and is not a directory: ${outdir_target}"
        return 1
    fi
    if [[ ! -d "${outdir_check}" ]]; then
        mkdir -p -- "${outdir_check}" || {
            log_error "[Lock] Failed to create output directory for pipeline run lock: ${outdir_target}"
            return 1
        }
    fi

    local outdir_real=""
    outdir_real="$(realpath -e -- "${outdir_check}" 2>/dev/null)" || {
        log_error "[Lock] Failed to resolve canonical output directory for pipeline run lock: ${outdir_target}"
        return 1
    }
    if [[ ! -d "${outdir_real}" ]]; then
        log_error "[Lock] Canonical output path is not a directory: ${outdir_real}"
        return 1
    fi

    if [[ "${_PIPELINE_RUN_LOCK_OWNER_PID:-}" == "${BASHPID}" && -n "${_PIPELINE_RUN_LOCK_FD:-}" && "${_PIPELINE_RUN_LOCK_OUTDIR:-}" == "${outdir_real}" ]]; then
        return 0
    fi

    local lock_file="${outdir_real}/.metanexus-run.lock"
    if [[ -L "${lock_file}" ]]; then
        log_error "[Lock] Refusing to use symlinked pipeline run lock file: ${lock_file}"
        return 1
    fi
    if [[ -e "${lock_file}" && ! -f "${lock_file}" ]]; then
        log_error "[Lock] Pipeline run lock path exists and is not a regular file: ${lock_file}"
        return 1
    fi

    local run_lock_fd=""
    if ! { exec {run_lock_fd}<>"${lock_file}"; } 2>/dev/null; then
        log_error "[Lock] Failed to open pipeline run lock file: ${lock_file}"
        return 1
    fi
    _PIPELINE_RUN_LOCK_PENDING_FD="${run_lock_fd}"
    _PIPELINE_RUN_LOCK_PENDING_OWNER_PID="${BASHPID}"
    if [[ -L "${lock_file}" || ! -f "${lock_file}" ]]; then
        _PIPELINE_RUN_LOCK_PENDING_FD=""
        _PIPELINE_RUN_LOCK_PENDING_OWNER_PID=""
        { exec {run_lock_fd}>&-; } 2>/dev/null || true
        log_error "[Lock] Pipeline run lock file became a symlink or non-regular file: ${lock_file}"
        return 1
    fi

    if ! flock -x -n "${run_lock_fd}"; then
        _PIPELINE_RUN_LOCK_PENDING_FD=""
        _PIPELINE_RUN_LOCK_PENDING_OWNER_PID=""
        { exec {run_lock_fd}>&-; } 2>/dev/null || true
        log_error "[Lock] Contention on output directory '${outdir_target}': another MetaNexus execution currently owns '${outdir_target}'. Wait for the active execution to finish or select another --outdir."
        return 1
    fi

    if [[ -L "${lock_file}" || ! -f "${lock_file}" ]]; then
        _PIPELINE_RUN_LOCK_PENDING_FD=""
        _PIPELINE_RUN_LOCK_PENDING_OWNER_PID=""
        flock -u "${run_lock_fd}" 2>/dev/null || true
        { exec {run_lock_fd}>&-; } 2>/dev/null || true
        log_error "[Lock] Pipeline run lock file was replaced during acquisition: ${lock_file}"
        return 1
    fi
    if [[ -e "/proc/${BASHPID}/fd/${run_lock_fd}" ]]; then
        local _fd_id="" _path_id=""
        _fd_id="$(stat -L -c '%d:%i' "/proc/${BASHPID}/fd/${run_lock_fd}" 2>/dev/null || echo "")"
        _path_id="$(stat -c '%d:%i' "${lock_file}" 2>/dev/null || echo "")"
        if [[ -z "${_fd_id}" || "${_fd_id}" != "${_path_id}" ]]; then
            _PIPELINE_RUN_LOCK_PENDING_FD=""
            _PIPELINE_RUN_LOCK_PENDING_OWNER_PID=""
            flock -u "${run_lock_fd}" 2>/dev/null || true
            { exec {run_lock_fd}>&-; } 2>/dev/null || true
            log_error "[Lock] Pipeline run lock inode mismatch during acquisition: ${lock_file}"
            return 1
        fi
    fi

    _PIPELINE_RUN_LOCK_PENDING_FD=""
    _PIPELINE_RUN_LOCK_PENDING_OWNER_PID=""
    _PIPELINE_RUN_LOCK_FD="${run_lock_fd}"
    _PIPELINE_RUN_LOCK_FILE="${lock_file}"
    _PIPELINE_RUN_LOCK_OUTDIR="${outdir_real}"
    _PIPELINE_RUN_LOCK_OWNER_PID="${BASHPID}"
    _PIPELINE_RUN_LOCK_METADATA_WRITTEN=false
    return 0
}

# _publish_pipeline_run_lock_ownership
#   Writes the mandatory F-06 ownership metadata (run_id, pid) onto the already-locked
#   descriptor. Deferred until preflight succeeds so that blocked/non-executable runs
#   remain zero-write (lock file content and mtime unchanged). Fails closed when the
#   held descriptor no longer matches the lock path inode. All F-09B/F-09C destructive
#   operations verify this metadata and fail closed when it is absent.
_publish_pipeline_run_lock_ownership() {
    [[ -n "${_PIPELINE_RUN_LOCK_FD:-}" && "${_PIPELINE_RUN_LOCK_OWNER_PID:-}" == "${BASHPID}" ]] || return 0
    [[ "${_PIPELINE_RUN_LOCK_METADATA_WRITTEN:-false}" == true ]] && return 0
    local lock_fd="${_PIPELINE_RUN_LOCK_FD}" lock_file="${_PIPELINE_RUN_LOCK_FILE}"
    local _fd_id="" _path_id=""
    if [[ -L "${lock_file}" || ! -f "${lock_file}" ]]; then
        log_error "[Lock] Pipeline run lock file is a symlink or non-regular file: ${lock_file}"
        return 1
    fi
    _fd_id="$(stat -L -c '%d:%i' "/proc/${BASHPID}/fd/${lock_fd}" 2>/dev/null || echo "")"
    _path_id="$(stat -c '%d:%i' "${lock_file}" 2>/dev/null || echo "")"
    if [[ -z "${_fd_id}" || "${_fd_id}" != "${_path_id}" ]]; then
        log_error "[Lock] Pipeline run lock inode mismatch before ownership publication: ${lock_file}"
        return 1
    fi
    if ! truncate -s 0 "/proc/${BASHPID}/fd/${lock_fd}" || ! printf 'run_id=%s\npid=%s\n' "${RUN_ID:-unknown}" "${BASHPID}" >&"${lock_fd}"; then
        log_error "[Lock] Failed to write mandatory ownership metadata to pipeline run lock: ${lock_file}"
        return 1
    fi
    _PIPELINE_RUN_LOCK_METADATA_WRITTEN=true
    return 0
}

_release_pipeline_run_lock() {
    if [[ -n "${_PIPELINE_RUN_LOCK_PENDING_FD:-}" && "${_PIPELINE_RUN_LOCK_PENDING_OWNER_PID:-}" == "${BASHPID}" ]]; then
        local pending_lock_fd="${_PIPELINE_RUN_LOCK_PENDING_FD}"
        _PIPELINE_RUN_LOCK_PENDING_FD=""
        _PIPELINE_RUN_LOCK_PENDING_OWNER_PID=""
        flock -u "${pending_lock_fd}" 2>/dev/null || true
        { exec {pending_lock_fd}>&-; } 2>/dev/null || true
    fi
    if [[ "${_PIPELINE_RUN_LOCK_OWNER_PID:-}" != "${BASHPID}" ]]; then
        return 0
    fi
    local lock_fd="${_PIPELINE_RUN_LOCK_FD:-}"
    _PIPELINE_RUN_LOCK_FD=""
    _PIPELINE_RUN_LOCK_FILE=""
    _PIPELINE_RUN_LOCK_OUTDIR=""
    _PIPELINE_RUN_LOCK_OWNER_PID=""
    if [[ -n "${lock_fd}" ]]; then
        flock -u "${lock_fd}" 2>/dev/null || true
        { exec {lock_fd}>&-; } 2>/dev/null || true
    fi
    return 0
}

# Shared generation leases (<gen_dir>/.in-use.lock) protect an actively validated or
# consumer-pinned generation against concurrent pruning without holding .cache.lock across stages.
_acquire_external_bins_generation_lease() {
    local gen_dir_real="$1" gens_root_real="$2"
    if [[ -z "${gen_dir_real}" || -z "${gens_root_real}" || -L "${gens_root_real}" || ! -d "${gens_root_real}" ]]; then
        log_error "[Lease] Invalid generations root for lease: ${gens_root_real:-<empty>}"
        return 1
    fi
    if [[ "${gen_dir_real}" != "${gens_root_real}/"* ]]; then
        log_error "[Lease] Generation '${gen_dir_real}' lies outside canonical generations root '${gens_root_real}'."
        return 1
    fi
    local gen_rel="${gen_dir_real#"${gens_root_real}/"}"
    if [[ -z "${gen_rel}" || "${gen_rel}" == */* || "${gen_rel}" == .* ]]; then
        log_error "[Lease] Generation '${gen_dir_real}' is not a direct generation directory under '${gens_root_real}'."
        return 1
    fi
    if [[ -L "${gen_dir_real}" || ! -d "${gen_dir_real}" ]]; then
        log_error "[Lease] Generation directory missing or symlinked: ${gen_dir_real}"
        return 1
    fi

    if [[ "${_EXTERNAL_BINS_LEASE_OWNER_PID[$gen_dir_real]:-}" == "${BASHPID}" ]] && \
       (( ${_EXTERNAL_BINS_LEASE_DEPTH[$gen_dir_real]:-0} > 0 )); then
        _EXTERNAL_BINS_LEASE_DEPTH["${gen_dir_real}"]=$(( ${_EXTERNAL_BINS_LEASE_DEPTH[$gen_dir_real]} + 1 ))
        return 0
    fi

    local lease_file="${gen_dir_real}/.in-use.lock"
    if [[ -L "${lease_file}" ]]; then
        log_error "[Lease] Refusing to use symlinked generation lease file: ${lease_file}"
        return 1
    fi
    if [[ -e "${lease_file}" && ! -f "${lease_file}" ]]; then
        log_error "[Lease] Generation lease path is not a regular file: ${lease_file}"
        return 1
    fi

    local new_lease_fd=""
    if [[ -f "${lease_file}" ]]; then
        if ! { exec {new_lease_fd}<"${lease_file}"; } 2>/dev/null; then
            log_error "[Lease] Failed to open generation lease file: ${lease_file}"
            return 1
        fi
    else
        if ! { exec {new_lease_fd}>>"${lease_file}"; } 2>/dev/null; then
            log_error "[Lease] Failed to create generation lease file: ${lease_file}"
            return 1
        fi
    fi

    if [[ -L "${lease_file}" || ! -f "${lease_file}" ]]; then
        { exec {new_lease_fd}>&-; } 2>/dev/null || true
        log_error "[Lease] Generation lease file became a symlink or non-regular file: ${lease_file}"
        return 1
    fi

    _EXTERNAL_BINS_ACTIVE_PENDING_LEASE_FD="${new_lease_fd}"
    _EXTERNAL_BINS_ACTIVE_PENDING_LEASE_PID="${BASHPID}"

    local flock_rc=0
    if flock -s -n "${new_lease_fd}"; then
        flock_rc=0
    else
        flock_rc=$?
    fi

    _EXTERNAL_BINS_ACTIVE_PENDING_LEASE_FD=""
    _EXTERNAL_BINS_ACTIVE_PENDING_LEASE_PID=""

    if (( flock_rc != 0 )); then
        { exec {new_lease_fd}>&-; } 2>/dev/null || true
        return 2
    fi

    if [[ -L "${gen_dir_real}" || ! -d "${gen_dir_real}" || -L "${lease_file}" || ! -f "${lease_file}" ]]; then
        flock -u "${new_lease_fd}" 2>/dev/null || true
        { exec {new_lease_fd}>&-; } 2>/dev/null || true
        return 2
    fi

    _EXTERNAL_BINS_LEASE_FDS["${gen_dir_real}"]="${new_lease_fd}"
    _EXTERNAL_BINS_LEASE_DEPTH["${gen_dir_real}"]=1
    _EXTERNAL_BINS_LEASE_OWNER_PID["${gen_dir_real}"]="${BASHPID}"
    return 0
}

_release_external_bins_generation_lease() {
    local gen_dir_real="$1"
    [[ -z "${gen_dir_real}" ]] && return 0
    if [[ "${_EXTERNAL_BINS_LEASE_OWNER_PID[$gen_dir_real]:-}" != "${BASHPID}" ]]; then
        return 0
    fi
    local -i cur_depth=0
    cur_depth=${_EXTERNAL_BINS_LEASE_DEPTH[$gen_dir_real]:-0}
    if (( cur_depth > 1 )); then
        _EXTERNAL_BINS_LEASE_DEPTH["${gen_dir_real}"]=$(( cur_depth - 1 ))
        return 0
    fi
    local lease_fd="${_EXTERNAL_BINS_LEASE_FDS[$gen_dir_real]:-}"
    _EXTERNAL_BINS_LEASE_FDS["${gen_dir_real}"]=""
    _EXTERNAL_BINS_LEASE_DEPTH["${gen_dir_real}"]=0
    _EXTERNAL_BINS_LEASE_OWNER_PID["${gen_dir_real}"]=""
    if [[ -n "${lease_fd}" ]]; then
        flock -u "${lease_fd}" 2>/dev/null || true
        { exec {lease_fd}>&-; } 2>/dev/null || true
    fi
    return 0
}

_resolve_and_lease_current_external_bins_generation() {
    local _rl_label="${1:-external bins cache}"
    local _rl_out_gen_var="$2"
    local _rl_cache_root="${EXTERNAL_BINS_CACHE_ROOT:-}"
    local _rl_current_root="${EXTERNAL_BINS_CURRENT:-}"

    if [[ -z "${_rl_cache_root}" || -z "${_rl_current_root}" ]]; then
        log_error "[Validation] ${_rl_label} external bins cache paths are unset."
        return 1
    fi
    if [[ -L "${_rl_cache_root}" || ! -d "${_rl_cache_root}" ]]; then
        log_error "[Validation] ${_rl_label} cache root must be a non-symlink directory: ${_rl_cache_root}"
        return 1
    fi
    local _rl_gens_root="${_rl_cache_root}/generations"
    if [[ -L "${_rl_gens_root}" || ! -d "${_rl_gens_root}" ]]; then
        log_error "[Validation] ${_rl_label} generations directory missing or symlinked: ${_rl_gens_root}"
        return 1
    fi
    local _rl_cache_root_real="" _rl_gens_real=""
    _rl_cache_root_real="$(realpath -e -- "${_rl_cache_root}" 2>/dev/null)" || {
        log_error "[Validation] ${_rl_label} failed to resolve cache root: ${_rl_cache_root}"
        return 1
    }
    _rl_gens_real="$(realpath -e -- "${_rl_gens_root}" 2>/dev/null)" || {
        log_error "[Validation] ${_rl_label} failed to resolve generations directory: ${_rl_gens_root}"
        return 1
    }
    if [[ "${_rl_gens_real}" != "${_rl_cache_root_real}/generations" || "${_rl_gens_real}" == "/" ]]; then
        log_error "[Validation] ${_rl_label} generations directory escapes canonical cache root: ${_rl_gens_real}"
        return 1
    fi

    local _rl_attempt=0 _rl_resolved_current="" _rl_gen_rel="" _rl_recheck_current="" _rl_lease_rc=0
    for (( _rl_attempt=0; _rl_attempt<8; _rl_attempt++ )); do
        if [[ ! -L "${_rl_current_root}" ]]; then
            log_error "[Validation] ${_rl_label} current cache pointer must be a symlink: ${_rl_current_root}"
            return 1
        fi
        _rl_resolved_current="$(realpath -e -- "${_rl_current_root}" 2>/dev/null)" || {
            log_error "[Validation] ${_rl_label} current cache symlink is broken or unresolvable: ${_rl_current_root}"
            return 1
        }
        if [[ ! -d "${_rl_resolved_current}" || "${_rl_resolved_current}" != "${_rl_gens_real}/"* ]]; then
            log_error "[Validation] ${_rl_label} current cache target '${_rl_resolved_current}' lies outside canonical generations directory '${_rl_gens_real}'."
            return 1
        fi
        _rl_gen_rel="${_rl_resolved_current#"${_rl_gens_real}/"}"
        if [[ -z "${_rl_gen_rel}" || "${_rl_gen_rel}" == */* || "${_rl_gen_rel}" == .* ]]; then
            log_error "[Validation] ${_rl_label} current cache target '${_rl_resolved_current}' is not a valid direct generation directory under '${_rl_gens_real}'."
            return 1
        fi

        if _acquire_external_bins_generation_lease "${_rl_resolved_current}" "${_rl_gens_real}"; then
            _rl_lease_rc=0
        else
            _rl_lease_rc=$?
        fi
        if (( _rl_lease_rc == 1 )); then
            return 1
        elif (( _rl_lease_rc == 2 )); then
            sleep 0.02 2>/dev/null || true
            continue
        fi

        _rl_recheck_current="$(realpath -e -- "${_rl_current_root}" 2>/dev/null || true)"
        if [[ "${_rl_recheck_current}" == "${_rl_resolved_current}" && -d "${_rl_resolved_current}" ]]; then
            printf -v "${_rl_out_gen_var}" '%s' "${_rl_resolved_current}"
            return 0
        fi
        _release_external_bins_generation_lease "${_rl_resolved_current}"
    done

    log_error "[Validation] ${_rl_label} failed to acquire stable generation lease during concurrent cache rotation."
    return 1
}

_pin_external_bins_generation_for_consumer() {
    local _pin_consumer="$1" _pin_label="${2:-external bins cache}" _pin_var_name="$3"
    if [[ -z "${_pin_consumer}" || -z "${_pin_var_name}" ]]; then
        log_error "[Pin] Consumer stage or target variable missing."
        return 1
    fi
    if [[ "${PLAN_IS_FROZEN:-false}" != true ]]; then
        log_error "[Pin] Cannot pin external bins generation for ${_pin_consumer} without a frozen execution plan."
        return 1
    fi
    if [[ -n "${_EXTERNAL_BINS_PINNED_GEN_DIR:-}" && "${_EXTERNAL_BINS_PINNED_OWNER_PID:-}" == "${BASHPID}" ]]; then
        _unpin_external_bins_generation_for_consumer
    fi

    local _pin_gen=""
    if ! _resolve_and_lease_current_external_bins_generation "${_pin_label}" _pin_gen; then
        return 1
    fi
    local _pin_final="${_pin_gen}/final_bins"
    local _pin_orig_val="${!_pin_var_name:-}"

    _EXTERNAL_BINS_PINNED_GEN_DIR="${_pin_gen}"
    _EXTERNAL_BINS_PINNED_FINAL_DIR="${_pin_final}"
    _EXTERNAL_BINS_PINNED_CONSUMER="${_pin_consumer}"
    _EXTERNAL_BINS_PINNED_ORIG_VAR="${_pin_var_name}"
    _EXTERNAL_BINS_PINNED_ORIG_VALUE="${_pin_orig_val}"
    _EXTERNAL_BINS_PINNED_OWNER_PID="${BASHPID}"

    printf -v "${_pin_var_name}" '%s' "${_pin_final}"

    if ! validate_external_bins_cache "${_pin_final}" "${_pin_label}"; then
        _unpin_external_bins_generation_for_consumer
        return 1
    fi
    return 0
}

_unpin_external_bins_generation_for_consumer() {
    if [[ "${_EXTERNAL_BINS_PINNED_OWNER_PID:-}" != "${BASHPID}" ]]; then
        return 0
    fi
    local pinned_gen="${_EXTERNAL_BINS_PINNED_GEN_DIR:-}"
    local orig_var="${_EXTERNAL_BINS_PINNED_ORIG_VAR:-}"
    local orig_val="${_EXTERNAL_BINS_PINNED_ORIG_VALUE:-}"

    _EXTERNAL_BINS_PINNED_GEN_DIR=""
    _EXTERNAL_BINS_PINNED_FINAL_DIR=""
    _EXTERNAL_BINS_PINNED_CONSUMER=""
    _EXTERNAL_BINS_PINNED_ORIG_VAR=""
    _EXTERNAL_BINS_PINNED_ORIG_VALUE=""
    _EXTERNAL_BINS_PINNED_OWNER_PID=""

    if [[ -n "${orig_var}" ]]; then
        printf -v "${orig_var}" '%s' "${orig_val}"
    fi
    if [[ -n "${pinned_gen}" ]]; then
        _release_external_bins_generation_lease "${pinned_gen}"
    fi
    return 0
}

_validate_external_bins_cache_body() {
    local bins_dir="$1" label="$2" resolved_current="$3" gens_real="$4" is_pinned="$5"
    local manifest_path="${EXTERNAL_BINS_MANIFEST:-}"

    if [[ ! -d "${resolved_current}" || "${resolved_current}" != "${gens_real}/"* ]]; then
        log_error "[Validation] ${label} generation target '${resolved_current}' lies outside canonical generations directory '${gens_real}'."
        return 1
    fi
    local gen_rel="${resolved_current#"${gens_real}/"}"
    if [[ -z "${gen_rel}" || "${gen_rel}" == */* || "${gen_rel}" == .* ]]; then
        log_error "[Validation] ${label} generation target '${resolved_current}' is not a valid direct generation directory under '${gens_real}'."
        return 1
    fi

    if [[ -L "${resolved_current}/.complete" || ! -f "${resolved_current}/.complete" ]]; then
        log_error "[Validation] ${label} cache generation is incomplete (missing or symlinked .complete marker in ${resolved_current})."
        return 1
    fi
    if [[ -L "${resolved_current}/final_bins" || ! -d "${resolved_current}/final_bins" ]]; then
        log_error "[Validation] ${label} generation final_bins must be a non-symlink directory: ${resolved_current}/final_bins"
        return 1
    fi
    if [[ -L "${bins_dir}" || ! -d "${bins_dir}" ]]; then
        log_error "[Validation] ${label} directory must be a non-symlink directory: ${bins_dir}"
        return 1
    fi
    local resolved_bins=""
    resolved_bins="$(realpath -e -- "${bins_dir}" 2>/dev/null)" || {
        log_error "[Validation] ${label} failed to resolve bins directory: ${bins_dir}"
        return 1
    }
    if [[ "${resolved_bins}" != "${resolved_current}/final_bins" ]]; then
        log_error "[Validation] ${label} bins directory '${resolved_bins}' does not match generation '${resolved_current}/final_bins'."
        return 1
    fi

    local gen_manifest="${resolved_current}/external_bins_manifest.tsv"
    if [[ "${is_pinned}" != true && -n "${manifest_path}" ]]; then
        local resolved_manifest=""
        if [[ -L "${manifest_path}" || ! -f "${manifest_path}" ]]; then
            log_error "[Validation] ${label} manifest missing or symlinked: ${manifest_path}"
            return 1
        fi
        resolved_manifest="$(realpath -e -- "${manifest_path}" 2>/dev/null)" || {
            log_error "[Validation] ${label} failed to resolve manifest path: ${manifest_path}"
            return 1
        }
        if [[ "${resolved_manifest}" != "${gen_manifest}" ]]; then
            log_error "[Validation] ${label} manifest path '${resolved_manifest}' escapes current generation '${resolved_current}'."
            return 1
        fi
    fi

    local m_gen_id="" m_meth="" m_fp="" m_cnt="" m_status="" m_src="" m_utc=""
    local -a m_bins=()
    if ! _parse_external_bins_manifest_kv "${gen_manifest}" m_gen_id m_meth m_fp m_cnt m_status m_src m_utc m_bins; then
        log_error "[Validation] ${label} manifest missing, symlinked, or malformed: ${gen_manifest}"
        return 1
    fi
    if [[ "${m_gen_id}" != "${gen_rel}" ]]; then
        log_error "[Validation] ${label} manifest generation_id '${m_gen_id}' mismatches generation '${gen_rel}'."
        return 1
    fi
    if [[ "${m_status}" != "complete" ]]; then
        log_error "[Validation] ${label} manifest completion_status is '${m_status:-<empty>}' (expected complete)."
        return 1
    fi
    if [[ "${m_meth}" != "metadata-v1" ]]; then
        log_error "[Validation] ${label} manifest method '${m_meth:-<empty>}' does not match metadata-v1."
        return 1
    fi
    if [[ ! "${m_fp}" =~ ^[0-9a-f]{64}$ ]] || [[ ! "${m_cnt}" =~ ^[1-9][0-9]*$ ]] || [[ -z "${m_src}" || -z "${m_utc}" ]]; then
        log_error "[Validation] ${label} manifest metadata is invalid (fp=${m_fp:-<empty>}, cnt=${m_cnt:-<empty>})."
        return 1
    fi
    local -i m_cnt_dec=0
    m_cnt_dec=$(( 10#${m_cnt} ))
    if (( m_cnt_dec <= 0 )) || (( ${#m_bins[@]} != m_cnt_dec )); then
        log_error "[Validation] ${label} manifest member_bin list count (${#m_bins[@]}) != member_count (${m_cnt})."
        return 1
    fi

    local consumer="" frozen_st="" frozen_meth="" frozen_fp="" frozen_cnt=""
    if ! _resolve_external_bins_direct_consumer consumer; then
        if [[ -n "${STAGE_FROZEN_EXTERNAL_STATUS[07_reassembly]:-}" && "${STAGE_FROZEN_EXTERNAL_STATUS[07_reassembly]}" == resolved ]]; then
            consumer="07_reassembly"
        elif [[ -n "${STAGE_FROZEN_EXTERNAL_STATUS[08_checkm2]:-}" && "${STAGE_FROZEN_EXTERNAL_STATUS[08_checkm2]}" == resolved ]]; then
            consumer="08_checkm2"
        fi
    fi
    if [[ -z "${consumer}" ]]; then
        log_error "[Validation] ${label} has no resolved direct consumer in frozen plan."
        return 1
    fi
    frozen_st="${STAGE_FROZEN_EXTERNAL_STATUS[$consumer]:-}"
    frozen_meth="${STAGE_FROZEN_EXTERNAL_METHOD[$consumer]:-}"
    frozen_fp="${STAGE_FROZEN_EXTERNAL[$consumer]:-}"
    frozen_cnt="${STAGE_FROZEN_EXTERNAL_COUNT[$consumer]:-0}"
    if [[ "${frozen_st}" != "resolved" || "${frozen_meth}" != "metadata-v1" || ! "${frozen_fp}" =~ ^[0-9a-f]{64}$ || ! "${frozen_cnt}" =~ ^[1-9][0-9]*$ ]]; then
        log_error "[Validation] ${label} frozen external input state invalid for ${consumer} (status=${frozen_st:-<empty>}, method=${frozen_meth:-<empty>}, cnt=${frozen_cnt:-<empty>})."
        return 1
    fi
    if [[ "${m_fp}" != "${frozen_fp}" || "${m_cnt}" != "${frozen_cnt}" ]]; then
        log_error "[Validation] ${label} cache manifest (fp=${m_fp}, cnt=${m_cnt}) mismatches frozen identity for ${consumer} (fp=${frozen_fp}, cnt=${frozen_cnt})."
        return 1
    fi

    local -a expected_sorted=()
    mapfile -d '' -t expected_sorted < <(printf '%s\0' "${m_bins[@]}" | LC_ALL=C sort -z)

    if [[ -n "${BINS_DIR_INPUT:-}" ]]; then
        local src_st="" src_meth="" src_fp="" src_cnt="" src_diag="" src_msg="" src_rc=0
        local -a src_logicals=() src_expected_raw=() src_expected_sorted=()
        if discover_external_bins "${BINS_DIR_INPUT}" src_st src_meth src_fp src_cnt "" src_diag src_msg src_logicals; then
            src_rc=0
        else
            src_rc=$?
        fi
        if (( src_rc == 3 )); then
            return 3
        fi
        if [[ "${src_st}" != "resolved" || "${src_meth}" != "metadata-v1" || "${src_fp}" != "${m_fp}" || "${src_cnt}" != "${m_cnt}" ]]; then
            log_error "[Validation] ${label} cache (fp=${m_fp}, cnt=${m_cnt}) does not match current source ${BINS_DIR_INPUT} (st=${src_st}, fp=${src_fp:-<none>}, cnt=${src_cnt:-0}, diag=${src_diag:-none}, msg=${src_msg:-none})."
            return 1
        fi
        local lp=""
        for lp in "${src_logicals[@]}"; do
            src_expected_raw+=("${lp%.*}.fa")
        done
        mapfile -d '' -t src_expected_sorted < <(printf '%s\0' "${src_expected_raw[@]}" | LC_ALL=C sort -z)
        if (( ${#src_expected_sorted[@]} != ${#expected_sorted[@]} )); then
            log_error "[Validation] ${label} expected bin count mismatch against manifest."
            return 1
        fi
        local k=0
        for (( k=0; k<${#expected_sorted[@]}; k++ )); do
            if [[ "${expected_sorted[$k]}" != "${src_expected_sorted[$k]}" ]]; then
                log_error "[Validation] ${label} manifest bin '${expected_sorted[$k]}' mismatches expected '${src_expected_sorted[$k]}'."
                return 1
            fi
        done
    fi

    local -a actual_entries=()
    mapfile -d '' -t actual_entries < <(LC_ALL=C find "${resolved_bins}" -mindepth 1 -maxdepth 1 -print0 | LC_ALL=C sort -z)
    if (( ${#actual_entries[@]} != m_cnt_dec )) || (( ${#actual_entries[@]} != ${#expected_sorted[@]} )); then
        log_error "[Validation] ${label} entry count (${#actual_entries[@]}) != expected member_count (${m_cnt})."
        return 1
    fi

    local idx=0 entry="" bname=""
    for (( idx=0; idx<${#actual_entries[@]}; idx++ )); do
        entry="${actual_entries[$idx]}"
        bname="$(basename -- "${entry}")"
        if [[ "${bname}" != "${expected_sorted[$idx]}" || "${bname}" != *.fa ]]; then
            log_error "[Validation] ${label} entry '${bname}' mismatches expected '${expected_sorted[$idx]}'."
            return 1
        fi
        if [[ -L "${entry}" || ! -f "${entry}" || ! -s "${entry}" ]]; then
            log_error "[Validation] ${label} entry must be a non-symlink regular non-empty file: ${entry}"
            return 1
        fi
    done

    local ext_st="" ext_meth="" ext_cnt="" ext_diag="" ext_msg="" deb_rc=0
    if discover_external_bins "${resolved_bins}" ext_st ext_meth "" ext_cnt "" ext_diag ext_msg; then
        deb_rc=0
    else
        deb_rc=$?
    fi
    if (( deb_rc == 3 )); then
        return 3
    fi
    if [[ "${ext_st}" != "resolved" || "${ext_meth}" != "metadata-v1" || "${ext_cnt}" != "${m_cnt}" ]]; then
        log_error "[Validation] ${label} failed canonical bin validation (${ext_diag:-unknown}, st=${ext_st}, cnt=${ext_cnt:-0}): ${ext_msg:-unspecified error}"
        return 1
    fi
    return 0
}

validate_external_bins_cache() {
    local bins_dir="$1" label="${2:-external bins cache}"
    local cache_root="${EXTERNAL_BINS_CACHE_ROOT:-}"
    local current_root="${EXTERNAL_BINS_CURRENT:-}"

    if [[ "${PLAN_IS_FROZEN:-false}" != true ]]; then
        log_error "[Lifecycle] ${label} cache validation requires a frozen execution plan (PLAN_IS_FROZEN=true)."
        return 1
    fi
    if [[ -z "${cache_root}" || -z "${current_root}" ]]; then
        log_error "[Validation] ${label} external bins cache paths are unset."
        return 1
    fi
    if [[ -L "${cache_root}" || ! -d "${cache_root}" ]]; then
        log_error "[Validation] ${label} cache root must be a non-symlink directory: ${cache_root}"
        return 1
    fi
    local gens_root="${cache_root}/generations"
    if [[ -L "${gens_root}" || ! -d "${gens_root}" ]]; then
        log_error "[Validation] ${label} generations directory missing or symlinked: ${gens_root}"
        return 1
    fi
    local cache_root_real="" gens_real=""
    cache_root_real="$(realpath -e -- "${cache_root}" 2>/dev/null)" || {
        log_error "[Validation] ${label} failed to resolve cache root: ${cache_root}"
        return 1
    }
    gens_real="$(realpath -e -- "${gens_root}" 2>/dev/null)" || {
        log_error "[Validation] ${label} failed to resolve generations directory: ${gens_root}"
        return 1
    }
    if [[ "${gens_real}" != "${cache_root_real}/generations" || "${gens_real}" == "/" ]]; then
        log_error "[Validation] ${label} generations directory escapes canonical cache root: ${gens_real}"
        return 1
    fi

    local resolved_current="" is_pinned=false
    if [[ -n "${_EXTERNAL_BINS_PINNED_FINAL_DIR:-}" && "${_EXTERNAL_BINS_PINNED_OWNER_PID:-}" == "${BASHPID}" && \
          "${bins_dir}" == "${_EXTERNAL_BINS_PINNED_FINAL_DIR}" && -n "${_EXTERNAL_BINS_PINNED_GEN_DIR:-}" ]]; then
        is_pinned=true
        resolved_current="${_EXTERNAL_BINS_PINNED_GEN_DIR}"
        if ! _acquire_external_bins_generation_lease "${resolved_current}" "${gens_real}"; then
            return 1
        fi
    else
        if ! _resolve_and_lease_current_external_bins_generation "${label}" resolved_current; then
            return 1
        fi
    fi

    local val_rc=0
    if _validate_external_bins_cache_body "${bins_dir}" "${label}" "${resolved_current}" "${gens_real}" "${is_pinned}"; then
        val_rc=0
    else
        val_rc=$?
    fi
    _release_external_bins_generation_lease "${resolved_current}"
    if (( val_rc == 3 )); then
        PIPELINE_TERMINATION_RECORDED=true
        exit 3
    fi
    return "${val_rc}"
}

# External bins cache locking policy (F-06U):
# - One exclusive kernel advisory lock (flock -x) per canonical EXTERNAL_BINS_CACHE_ROOT
#   at <cache_root_real>/.cache.lock. Different OUTDIR values use separate lock files and
#   never block each other.
# - Expensive copying into invocation-private .staging.XXXXXX executes unlocked.
# - The critical publication section holds the lock across:
#     1) final frozen-input verification (preventing stale promotion if inputs changed),
#     2) collision-safe generation reservation (mktemp -d),
#     3) manifest + .complete write and staging-to-generation promotion (mv -T),
#     4) atomic current symlink swap (mv -Tf),
#     5) concurrency-safe pruning of superseded generations.
# - Bounded wait via EXTERNAL_BINS_CACHE_LOCK_TIMEOUT (default 60s). Re-entrant calls in
#   the same BASHPID increment depth without deadlocking. Lock FDs are closed cleanly on
#   every success, failure, early return, or signal via _cleanup_external_bins_cache_transaction.
_acquire_external_bins_cache_lock() {
    local cache_root_real="$1"
    local lock_timeout="${EXTERNAL_BINS_CACHE_LOCK_TIMEOUT:-60}"
    if [[ ! "${lock_timeout}" =~ ^[1-9][0-9]*$ ]]; then
        log_error "[Cache] Invalid EXTERNAL_BINS_CACHE_LOCK_TIMEOUT '${lock_timeout}' (expected positive decimal integer)."
        return 1
    fi
    if [[ -z "${cache_root_real}" || -L "${cache_root_real}" || ! -d "${cache_root_real}" ]]; then
        log_error "[Cache] Invalid cache root for locking: ${cache_root_real:-<empty>}"
        return 1
    fi

    if [[ "${_EXTERNAL_BINS_LOCK_OWNER_PID[$cache_root_real]:-}" == "${BASHPID}" ]] && \
       (( ${_EXTERNAL_BINS_LOCK_DEPTH[$cache_root_real]:-0} > 0 )); then
        _EXTERNAL_BINS_LOCK_DEPTH["${cache_root_real}"]=$(( ${_EXTERNAL_BINS_LOCK_DEPTH[$cache_root_real]} + 1 ))
        return 0
    fi

    local lock_file="${cache_root_real}/.cache.lock"
    if [[ -L "${lock_file}" ]]; then
        log_error "[Cache] Refusing to use symlinked cache lock file: ${lock_file}"
        return 1
    fi

    local new_lock_fd=""
    if ! { exec {new_lock_fd}>>"${lock_file}"; } 2>/dev/null; then
        log_error "[Cache] Failed to open cache lock file: ${lock_file}"
        return 1
    fi
    if [[ -L "${lock_file}" ]]; then
        { exec {new_lock_fd}>&-; } 2>/dev/null || true
        log_error "[Cache] Cache lock file became a symlink: ${lock_file}"
        return 1
    fi

    _EXTERNAL_BINS_ACTIVE_PENDING_LOCK_FD="${new_lock_fd}"
    _EXTERNAL_BINS_ACTIVE_PENDING_LOCK_PID="${BASHPID}"
    _EXTERNAL_BINS_ACTIVE_PENDING_LOCK_CHILD_PID=""

    local flock_pid="" flock_rc=0
    flock -x -w "${lock_timeout}" "${new_lock_fd}" &
    flock_pid=$!
    _EXTERNAL_BINS_ACTIVE_PENDING_LOCK_CHILD_PID="${flock_pid}"
    if wait "${flock_pid}"; then
        flock_rc=0
    else
        flock_rc=$?
    fi
    _EXTERNAL_BINS_ACTIVE_PENDING_LOCK_CHILD_PID=""
    _EXTERNAL_BINS_ACTIVE_PENDING_LOCK_FD=""
    _EXTERNAL_BINS_ACTIVE_PENDING_LOCK_PID=""

    if (( flock_rc != 0 )); then
        { exec {new_lock_fd}>&-; } 2>/dev/null || true
        log_error "[Cache] Timed out waiting for external bins cache lock (${lock_timeout}s): ${lock_file}"
        return 1
    fi

    _EXTERNAL_BINS_LOCK_FDS["${cache_root_real}"]="${new_lock_fd}"
    _EXTERNAL_BINS_LOCK_DEPTH["${cache_root_real}"]=1
    _EXTERNAL_BINS_LOCK_OWNER_PID["${cache_root_real}"]="${BASHPID}"
    return 0
}

_release_external_bins_cache_lock() {
    local cache_root_real="$1"
    [[ -z "${cache_root_real}" ]] && return 0
    if [[ "${_EXTERNAL_BINS_LOCK_OWNER_PID[$cache_root_real]:-}" != "${BASHPID}" ]]; then
        return 0
    fi
    local -i cur_depth=0
    cur_depth=${_EXTERNAL_BINS_LOCK_DEPTH[$cache_root_real]:-0}
    if (( cur_depth > 1 )); then
        _EXTERNAL_BINS_LOCK_DEPTH["${cache_root_real}"]=$(( cur_depth - 1 ))
        return 0
    fi
    local lock_fd="${_EXTERNAL_BINS_LOCK_FDS[$cache_root_real]:-}"
    _EXTERNAL_BINS_LOCK_FDS["${cache_root_real}"]=""
    _EXTERNAL_BINS_LOCK_DEPTH["${cache_root_real}"]=0
    _EXTERNAL_BINS_LOCK_OWNER_PID["${cache_root_real}"]=""
    if [[ -n "${lock_fd}" ]]; then
        flock -u "${lock_fd}" 2>/dev/null || true
        { exec {lock_fd}>&-; } 2>/dev/null || true
    fi
    return 0
}

_prune_external_bins_generations() {
    local gens_root_real="$1" current_link="$2" own_gen_id="$3"
    if [[ -z "${gens_root_real}" || "${gens_root_real}" == "/" || -L "${gens_root_real}" || ! -d "${gens_root_real}" ]]; then
        log_error "[Cache] Refusing to prune invalid generations directory: ${gens_root_real:-<empty>}"
        return 1
    fi
    local gens_canon="" cache_root_real=""
    gens_canon="$(realpath -e -- "${gens_root_real}" 2>/dev/null)" || {
        log_error "[Cache] Refusing to prune: cannot resolve generations directory: ${gens_root_real}"
        return 1
    }
    cache_root_real="$(dirname -- "${gens_canon}")"
    if [[ -z "${cache_root_real}" || "${cache_root_real}" == "/" || -L "${cache_root_real}" || ! -d "${cache_root_real}" || "${gens_canon}" != "${cache_root_real}/generations" ]]; then
        log_error "[Cache] Refusing to prune: invalid canonical cache/generations hierarchy (${cache_root_real} vs ${gens_canon})."
        return 1
    fi
    gens_root_real="${gens_canon}"

    if ! _acquire_external_bins_cache_lock "${cache_root_real}"; then
        return 1
    fi

    local prune_rc=0
    _prune_external_bins_generations_locked "${gens_root_real}" "${current_link}" "${own_gen_id}" || prune_rc=$?
    _release_external_bins_cache_lock "${cache_root_real}"
    return "${prune_rc}"
}

_prune_external_bins_generations_locked() {
    local gens_root_real="$1" current_link="$2" own_gen_id="$3"
    if [[ ! -L "${current_link}" ]]; then
        log_error "[Cache] Refusing to prune: current cache pointer is missing or not a symlink: ${current_link}"
        return 1
    fi

    local live_current_real=""
    live_current_real="$(realpath -e -- "${current_link}" 2>/dev/null)" || {
        log_error "[Cache] Refusing to prune: current cache symlink is unresolvable: ${current_link}"
        return 1
    }
    if [[ ! -d "${live_current_real}" || "${live_current_real}" != "${gens_root_real}/"* ]]; then
        log_error "[Cache] Refusing to prune: live current target '${live_current_real}' is outside '${gens_root_real}'."
        return 1
    fi
    local live_rel="${live_current_real#"${gens_root_real}/"}"
    if [[ -z "${live_rel}" || "${live_rel}" == */* || "${live_rel}" == .* ]]; then
        log_error "[Cache] Refusing to prune: live current target '${live_current_real}' is not a direct generation under '${gens_root_real}'."
        return 1
    fi
    local live_current_bname="${live_rel}"

    local old_gen="" old_bname="" old_gen_real="" recheck_live="" lease_file="" prune_lease_fd=""
    while IFS= read -r -d '' old_gen; do
        old_bname="$(basename -- "${old_gen}")"
        [[ "${old_bname}" == .staging.* ]] && continue
        [[ -z "${old_bname}" || "${old_bname}" == "." || "${old_bname}" == ".." || "${old_bname}" == */* ]] && continue
        [[ -n "${own_gen_id}" && "${old_bname}" == "${own_gen_id}" ]] && continue
        [[ "${old_bname}" == "${live_current_bname}" ]] && continue
        if [[ -n "${_EXTERNAL_BINS_PINNED_GEN_DIR:-}" && "${_EXTERNAL_BINS_PINNED_OWNER_PID:-}" == "${BASHPID}" && "${old_gen}" == "${_EXTERNAL_BINS_PINNED_GEN_DIR}" ]]; then
            continue
        fi
        # Strict direct-child containment check before inspecting/removing
        if [[ "${old_gen}" != "${gens_root_real}/${old_bname}" ]]; then
            continue
        fi
        # Re-check live current target immediately before inspecting/deleting any candidate entry
        if [[ -L "${current_link}" ]]; then
            recheck_live="$(realpath -e -- "${current_link}" 2>/dev/null || true)"
            if [[ -n "${recheck_live}" && ( "${old_gen}" == "${recheck_live}" || "${old_bname}" == "$(basename -- "${recheck_live}")" ) ]]; then
                continue
            fi
        fi
        if [[ -L "${old_gen}" ]]; then
            rm -f -- "${old_gen}" 2>/dev/null || log_warn "[Cache] Failed to unlink stray symlink in generations: ${old_gen}"
            continue
        fi
        if [[ ! -d "${old_gen}" ]]; then
            rm -f -- "${old_gen}" 2>/dev/null || log_warn "[Cache] Failed to remove non-directory entry in generations: ${old_gen}"
            continue
        fi

        old_gen_real="$(realpath -e -- "${old_gen}" 2>/dev/null || true)"
        if [[ -z "${old_gen_real}" || ! -d "${old_gen_real}" || "${old_gen_real}" != "${gens_root_real}/${old_bname}" ]]; then
            log_warn "[Cache] Skipping pruning of generation outside canonical root: ${old_gen}"
            continue
        fi
        if [[ -n "${_EXTERNAL_BINS_PINNED_GEN_DIR:-}" && "${_EXTERNAL_BINS_PINNED_OWNER_PID:-}" == "${BASHPID}" && "${old_gen_real}" == "${_EXTERNAL_BINS_PINNED_GEN_DIR}" ]]; then
            continue
        fi

        lease_file="${old_gen_real}/.in-use.lock"
        if [[ -L "${lease_file}" ]]; then
            log_warn "[Cache] Skipping pruning of generation with symlinked lease file: ${old_gen_real}"
            continue
        fi
        if [[ -e "${lease_file}" && ! -f "${lease_file}" ]]; then
            log_warn "[Cache] Skipping pruning of generation with non-regular lease file: ${old_gen_real}"
            continue
        fi

        prune_lease_fd=""
        if [[ -f "${lease_file}" ]]; then
            if ! { exec {prune_lease_fd}<"${lease_file}"; } 2>/dev/null; then
                log_warn "[Cache] Skipping pruning of generation with unreadable lease file: ${old_gen_real}"
                continue
            fi
        else
            if ! { exec {prune_lease_fd}>>"${lease_file}"; } 2>/dev/null; then
                log_warn "[Cache] Skipping pruning of generation because lease file is absent and cannot be created: ${old_gen_real}"
                continue
            fi
        fi

        if [[ ! "${prune_lease_fd}" =~ ^[0-9]+$ ]] || [[ -L "${lease_file}" || ! -f "${lease_file}" ]]; then
            if [[ "${prune_lease_fd}" =~ ^[0-9]+$ ]]; then
                { exec {prune_lease_fd}>&-; } 2>/dev/null || true
            fi
            log_warn "[Cache] Skipping pruning of generation with invalid lease file or descriptor: ${old_gen_real}"
            continue
        fi

        _EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_FD="${prune_lease_fd}"
        _EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_PID="${BASHPID}"

        if ! flock -x -n "${prune_lease_fd}" 2>/dev/null; then
            _EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_FD=""
            _EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_PID=""
            { exec {prune_lease_fd}>&-; } 2>/dev/null || true
            log_info "[Cache] Preserving in-use generation protected by active lease: ${old_gen_real}"
            continue
        fi

        # Re-verify current target did not rotate to this generation before deletion
        if [[ -L "${current_link}" ]]; then
            recheck_live="$(realpath -e -- "${current_link}" 2>/dev/null || true)"
            if [[ -n "${recheck_live}" && "${old_gen_real}" == "${recheck_live}" ]]; then
                _EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_FD=""
                _EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_PID=""
                flock -u "${prune_lease_fd}" 2>/dev/null || true
                { exec {prune_lease_fd}>&-; } 2>/dev/null || true
                continue
            fi
        fi

        if ! rm -rf -- "${old_gen_real}" 2>/dev/null; then
            log_warn "[Cache] Failed to prune superseded generation: ${old_gen_real}"
        fi
        _EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_FD=""
        _EXTERNAL_BINS_ACTIVE_PRUNE_LEASE_PID=""
        flock -u "${prune_lease_fd}" 2>/dev/null || true
        { exec {prune_lease_fd}>&-; } 2>/dev/null || true
    done < <(LC_ALL=C find "${gens_root_real}" -mindepth 1 -maxdepth 1 -print0 2>/dev/null)

    # Verify current still resolves cleanly inside generations to a complete directory after pruning.
    local verify_live=""
    if [[ ! -L "${current_link}" ]]; then
        log_error "[Cache] Current cache symlink missing after pruning: ${current_link}"
        return 1
    fi
    verify_live="$(realpath -e -- "${current_link}" 2>/dev/null)" || {
        log_error "[Cache] Current cache symlink became dangling after pruning: ${current_link}"
        return 1
    }
    if [[ ! -d "${verify_live}" || "${verify_live}" != "${gens_root_real}/"* || -L "${verify_live}/.complete" || ! -f "${verify_live}/.complete" || -L "${verify_live}/final_bins" || ! -d "${verify_live}/final_bins" ]]; then
        log_error "[Cache] Current cache target invalid or incomplete after pruning: ${verify_live}"
        return 1
    fi
    return 0
}

_prepare_external_bins_cache_impl() {
    local source_dir="$1" consumer_step="${2:-}" external_real=""
    if [[ "${PLAN_IS_FROZEN:-false}" != true ]]; then
        log_error "[Lifecycle] prepare_external_bins_cache requires a frozen execution plan."
        return 3
    fi
    if [[ -z "${consumer_step}" ]]; then
        if ! _resolve_external_bins_direct_consumer consumer_step; then
            log_error "[Lifecycle] No applicable external-bins consumer resolved for materialization."
            return 1
        fi
    fi

    local frozen_st="${STAGE_FROZEN_EXTERNAL_STATUS[$consumer_step]:-}"
    local frozen_meth="${STAGE_FROZEN_EXTERNAL_METHOD[$consumer_step]:-}"
    local frozen_fp="${STAGE_FROZEN_EXTERNAL[$consumer_step]:-}"
    local frozen_cnt="${STAGE_FROZEN_EXTERNAL_COUNT[$consumer_step]:-0}"

    if [[ -z "${frozen_st}" ]]; then
        log_error "[Lifecycle] Frozen external-input status missing for ${consumer_step}."
        return 3
    fi
    if [[ "${frozen_st}" != "resolved" ]]; then
        log_error "[Precondition:external-input-unresolved] Direct consumer ${consumer_step} frozen status is '${frozen_st}'; refusing cache write."
        return 1
    fi
    if [[ "${frozen_meth}" != "metadata-v1" || ! "${frozen_fp}" =~ ^[0-9a-f]{64}$ || ! "${frozen_cnt}" =~ ^[1-9][0-9]*$ ]]; then
        log_error "[Lifecycle] Invalid frozen external-input identity for ${consumer_step} (method=${frozen_meth:-<empty>}, fp=${frozen_fp:-<empty>}, cnt=${frozen_cnt:-<empty>})."
        return 3
    fi
    local -i frozen_cnt_dec=0
    frozen_cnt_dec=$(( 10#${frozen_cnt} ))

    _check_external_bins_outdir_cycle "${source_dir}" || return 1
    external_real="$(realpath -e -- "${source_dir}" 2>/dev/null)" || {
        log_error "[Validation] Failed to resolve external bins directory: ${source_dir}"
        return 1
    }

    local b_st="" b_meth="" b_fp="" b_cnt="" b_diag="" b_msg="" deb_rc=0
    local -a ext_logicals=() ext_physicals=() ext_types=() ext_sizes=() ext_mtimes=()
    if discover_external_bins "${source_dir}" b_st b_meth b_fp b_cnt "" b_diag b_msg ext_logicals ext_physicals ext_types ext_sizes ext_mtimes; then
        deb_rc=0
    else
        deb_rc=$?
    fi
    if (( deb_rc == 3 )); then
        return 3
    fi
    if [[ "${b_st}" != "resolved" || "${b_meth}" != "metadata-v1" || -z "${b_fp}" || "${b_fp}" != "${frozen_fp}" ]]; then
        log_error "[Precondition:external-input-changed] External bins changed after plan freeze for ${consumer_step} (frozen=${frozen_fp}, observed=${b_fp:-${b_st}}, diag=${b_diag:-none}); replanning required."
        return 1
    fi
    if [[ "${b_cnt}" != "${frozen_cnt}" ]] || (( ${#ext_logicals[@]} != frozen_cnt_dec )); then
        log_error "[Precondition:external-input-changed] External bins count changed after plan freeze for ${consumer_step} (frozen=${frozen_cnt}, observed=${b_cnt:-0}/${#ext_logicals[@]}); replanning required."
        return 1
    fi

    local -a dest_names=()
    local -A seen_dest=()
    local idx=0 lpath="" ppath="" name=""
    for (( idx=0; idx<${#ext_logicals[@]}; idx++ )); do
        lpath="${ext_logicals[$idx]}"
        if [[ -z "${lpath}" || "${lpath}" == */* || "${lpath}" == "." || "${lpath}" == ".." ]]; then
            log_error "[Validation] Unsafe logical bin filename '${lpath}'."
            return 1
        fi
        name="${lpath%.*}.fa"
        if [[ -z "${name}" || "${name}" == ".fa" || "${name}" == */* ]]; then
            log_error "[Validation] Unsafe normalized destination filename '${name}' from '${lpath}'."
            return 1
        fi
        if [[ -n "${seen_dest[$name]:-}" ]]; then
            log_error "[Validation] External bin cache collision '${name}' between '${seen_dest[$name]}' and '${lpath}'"
            return 1
        fi
        seen_dest["${name}"]="${lpath}"
        dest_names+=("${name}")
    done

    local cache_root="${EXTERNAL_BINS_CACHE_ROOT}"
    local gens_root="${cache_root}/generations"
    if [[ -L "${cache_root}" || -L "${gens_root}" ]]; then
        log_error "[Cache] Refusing to use symlinked cache root or generations directory."
        return 1
    fi
    if ! mkdir -p -- "${cache_root}" "${gens_root}"; then
        log_error "[Cache] Failed to create external bins cache root: ${cache_root}"
        return 1
    fi
    if [[ -L "${cache_root}" || ! -d "${cache_root}" || -L "${gens_root}" || ! -d "${gens_root}" ]]; then
        log_error "[Cache] Cache root or generations directory is invalid or symlinked."
        return 1
    fi
    local cache_root_real="" gens_root_real=""
    cache_root_real="$(realpath -e -- "${cache_root}" 2>/dev/null)" || {
        log_error "[Cache] Failed to resolve canonical cache root: ${cache_root}"
        return 1
    }
    gens_root_real="$(realpath -e -- "${gens_root}" 2>/dev/null)" || {
        log_error "[Cache] Failed to resolve canonical generations directory: ${gens_root}"
        return 1
    }
    if [[ "${gens_root_real}" != "${cache_root_real}/generations" || "${gens_root_real}" == "/" ]]; then
        log_error "[Cache] Canonical generations directory escapes cache root."
        return 1
    fi

    _EXTERNAL_BINS_ACTIVE_OWNER_PID="${BASHPID}"
    _EXTERNAL_BINS_ACTIVE_CACHE_ROOT="${cache_root_real}"
    _EXTERNAL_BINS_ACTIVE_GENS_ROOT="${gens_root_real}"
    _EXTERNAL_BINS_ACTIVE_STAGING_DIR=""
    _EXTERNAL_BINS_ACTIVE_TMP_LINK=""
    _EXTERNAL_BINS_ACTIVE_LEGACY_BACKUP=""
    _EXTERNAL_BINS_LEGACY_MOVED=false
    _EXTERNAL_BINS_ACTIVE_GEN_DIR=""
    _EXTERNAL_BINS_STAGING_MOVED_TO_GEN=false
    _EXTERNAL_BINS_GEN_PROMOTED_TO_CURRENT=false

    local staging_dir=""
    staging_dir="$(mktemp -d "${cache_root_real}/.staging.XXXXXX" 2>/dev/null)" || {
        log_error "[Cache] Failed to create staging directory under ${cache_root_real}"
        return 1
    }
    _EXTERNAL_BINS_ACTIVE_STAGING_DIR="${staging_dir}"
    if [[ -L "${staging_dir}" || ! -d "${staging_dir}" ]]; then
        log_error "[Cache] Created staging path is invalid: ${staging_dir}"
        return 1
    fi

    local staging_bins="${staging_dir}/final_bins"
    local staging_manifest="${staging_dir}/external_bins_manifest.tsv"
    local staging_complete="${staging_dir}/.complete"
    if ! mkdir -p -- "${staging_bins}"; then
        log_error "[Cache] Failed to create staging final_bins directory."
        return 1
    fi

    local pre_type="" pre_size="" pre_mtime="" pre_lraw="" pre_lreal="" pre_dev="" pre_ino=""
    local post_type="" post_size="" post_mtime="" post_lraw="" post_lreal="" post_dev="" post_ino=""
    local dest_file="" dest_sz="" cp_pid="" cp_rc=0
    for (( idx=0; idx<${#ext_physicals[@]}; idx++ )); do
        ppath="${ext_physicals[$idx]}"
        name="${dest_names[$idx]}"
        dest_file="${staging_bins}/${name}"

        if ! _canonical_stat_member "${ppath}" pre_type pre_size pre_mtime pre_lraw pre_lreal pre_dev pre_ino; then
            log_error "[Precondition:external-input-changed] External bin disappeared or became unreadable before copy: ${ppath}"
            return 1
        fi
        if [[ "${pre_type}" != "${ext_types[$idx]}" || "${pre_size}" != "${ext_sizes[$idx]}" || "${pre_mtime}" != "${ext_mtimes[$idx]}" ]]; then
            log_error "[Precondition:external-input-changed] External bin metadata changed between discovery and copy for ${ppath} (expected ${ext_types[$idx]}/${ext_sizes[$idx]}/${ext_mtimes[$idx]}, got ${pre_type}/${pre_size}/${pre_mtime})."
            return 1
        fi

        cp -L -p -- "${ppath}" "${dest_file}" &
        cp_pid=$!
        _EXTERNAL_BINS_ACTIVE_CP_PID="${cp_pid}"
        if wait "${cp_pid}"; then
            cp_rc=0
        else
            cp_rc=$?
        fi
        _EXTERNAL_BINS_ACTIVE_CP_PID=""
        if (( cp_rc != 0 )); then
            log_error "[Cache] Failed to copy external bin '${ppath}' to '${dest_file}'."
            return 1
        fi

        if ! _canonical_stat_member "${ppath}" post_type post_size post_mtime post_lraw post_lreal post_dev post_ino; then
            log_error "[Precondition:external-input-changed] External bin disappeared or failed post-copy stat: ${ppath}"
            return 1
        fi
        if [[ "${post_type}" != "${pre_type}" || "${post_size}" != "${pre_size}" || "${post_mtime}" != "${pre_mtime}" || \
              "${post_lraw}" != "${pre_lraw}" || "${post_lreal}" != "${pre_lreal}" || \
              "${post_dev}" != "${pre_dev}" || "${post_ino}" != "${pre_ino}" ]]; then
            log_error "[Precondition:external-input-changed] External bin mutated during copy (TOCTOU detected): ${ppath}"
            return 1
        fi

        if [[ -L "${dest_file}" || ! -f "${dest_file}" || ! -s "${dest_file}" ]]; then
            log_error "[Cache] Staged bin file is missing, symlinked, or empty: ${dest_file}"
            return 1
        fi
        dest_sz="$(LC_ALL=C stat -c '%s' -- "${dest_file}" 2>/dev/null)" || {
            log_error "[Cache] Failed to stat staged bin file: ${dest_file}"
            return 1
        }
        if [[ "${dest_sz}" != "${pre_size}" ]]; then
            log_error "[Cache] Staged bin size mismatch for '${dest_file}' (expected ${pre_size}, got ${dest_sz})."
            return 1
        fi
    done

    local -a expected_sorted=() staged_entries=()
    mapfile -d '' -t expected_sorted < <(printf '%s\0' "${dest_names[@]}" | LC_ALL=C sort -z)
    mapfile -d '' -t staged_entries < <(LC_ALL=C find "${staging_bins}" -mindepth 1 -maxdepth 1 -print0 | LC_ALL=C sort -z)

    if (( ${#staged_entries[@]} != frozen_cnt_dec )) || (( ${#staged_entries[@]} != ${#expected_sorted[@]} )); then
        log_error "[Cache] Staged external bins count (${#staged_entries[@]}) != expected (${frozen_cnt})."
        return 1
    fi
    local staged_entry="" staged_bname=""
    for (( idx=0; idx<${#staged_entries[@]}; idx++ )); do
        staged_entry="${staged_entries[$idx]}"
        staged_bname="$(basename -- "${staged_entry}")"
        if [[ "${staged_bname}" != "${expected_sorted[$idx]}" || -L "${staged_entry}" || ! -f "${staged_entry}" || ! -s "${staged_entry}" ]]; then
            log_error "[Cache] Staged entry '${staged_entry}' failed final staging verification (expected '${expected_sorted[$idx]}')."
            return 1
        fi
    done

    # Enter per-cache-root exclusive lock for final verification, generation reservation,
    # generation-bound manifest write, promotion, atomic current swap, and pruning.
    _acquire_external_bins_cache_lock "${cache_root_real}" || return 1

    local re_st="" re_meth="" re_fp="" re_cnt="" re_diag="" re_msg="" re_rc=0
    if discover_external_bins "${source_dir}" re_st re_meth re_fp re_cnt "" re_diag re_msg; then
        re_rc=0
    else
        re_rc=$?
    fi
    if (( re_rc == 3 )); then
        return 3
    fi
    if [[ "${re_st}" != "resolved" || "${re_meth}" != "metadata-v1" || "${re_fp}" != "${frozen_fp}" || "${re_cnt}" != "${frozen_cnt}" ]]; then
        log_error "[Precondition:external-input-changed] External bins collection mutated during staging copy (frozen=${frozen_fp}/${frozen_cnt}, post=${re_fp:-${re_st}}/${re_cnt:-0}, diag=${re_diag:-none}, msg=${re_msg:-none})."
        return 1
    fi

    local live_cur_before=""
    if [[ -L "${EXTERNAL_BINS_CURRENT}" ]]; then
        live_cur_before="$(realpath -e -- "${EXTERNAL_BINS_CURRENT}" 2>/dev/null || true)"
    fi

    local gen_utc="" gen_prefix="" gen_dir="" gen_dir_real="" gen_id=""
    gen_utc="$(date -u +%Y%m%dT%H%M%SZ)" || {
        log_error "[Cache] Failed to compute UTC timestamp for generation ID."
        return 1
    }
    gen_prefix="${frozen_fp:0:16}_${gen_utc}_$$"
    gen_dir="$(mktemp -d "${gens_root_real}/${gen_prefix}.XXXXXX" 2>/dev/null)" || {
        log_error "[Cache] Failed to reserve unique generation directory under ${gens_root_real}."
        return 1
    }
    if [[ -z "${gen_dir}" || -L "${gen_dir}" || ! -d "${gen_dir}" ]]; then
        log_error "[Cache] Reserved generation path is invalid or symlinked: ${gen_dir:-<empty>}"
        return 1
    fi
    gen_dir_real="$(realpath -e -- "${gen_dir}" 2>/dev/null)" || {
        log_error "[Cache] Failed to resolve reserved generation path: ${gen_dir}"
        return 1
    }
    gen_id="$(basename -- "${gen_dir_real}")"
    if [[ "${gen_dir_real}" != "${gens_root_real}/${gen_id}" || -z "${gen_id}" || "${gen_id}" == .* ]]; then
        log_error "[Cache] Reserved generation path '${gen_dir_real}' escapes generations root '${gens_root_real}'."
        return 1
    fi
    if [[ -n "${live_cur_before}" && "${gen_dir_real}" == "${live_cur_before}" ]]; then
        log_error "[Cache] Reserved generation '${gen_dir_real}' collided with active current target; refusing to overwrite."
        return 1
    fi
    if [[ -n "$(LC_ALL=C find "${gen_dir_real}" -mindepth 1 -maxdepth 1 -print -quit 2>/dev/null)" ]]; then
        # Pre-existing populated destination collision: do NOT register for cleanup or delete!
        log_error "[Cache] Reserved generation directory '${gen_dir_real}' already contains entries; refusing to overwrite or delete destination."
        return 1
    fi

    _EXTERNAL_BINS_ACTIVE_GEN_DIR="${gen_dir_real}"
    _EXTERNAL_BINS_STAGING_MOVED_TO_GEN=false

    local created_utc="" exp_name=""
    created_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)" || {
        log_error "[Cache] Failed to compute UTC timestamp for external bins manifest."
        return 1
    }
    if ! {
        printf 'generation_id=%s\n' "${gen_id}"
        printf 'method=metadata-v1\n'
        printf 'source_fingerprint=%s\n' "${frozen_fp}"
        printf 'member_count=%s\n' "${frozen_cnt}"
        printf 'completion_status=complete\n'
        printf 'source_dir=%s\n' "${external_real}"
        printf 'created_at_utc=%s\n' "${created_utc}"
        for exp_name in "${expected_sorted[@]}"; do
            printf 'member_bin=%s\n' "${exp_name}"
        done
    } > "${staging_manifest}"; then
        log_error "[Cache] Failed to write staging external bins manifest: ${staging_manifest}"
        return 1
    fi
    if ! touch -- "${staging_complete}"; then
        log_error "[Cache] Failed to create staging completion marker: ${staging_complete}"
        return 1
    fi
    if ! : > "${staging_dir}/.in-use.lock"; then
        log_error "[Cache] Failed to create staging generation lease file: ${staging_dir}/.in-use.lock"
        return 1
    fi

    if ! mv -T -- "${staging_dir}" "${gen_dir_real}"; then
        log_error "[Cache] Failed to promote staging directory to generation ${gen_dir_real}."
        return 1
    fi
    _EXTERNAL_BINS_ACTIVE_STAGING_DIR=""
    _EXTERNAL_BINS_STAGING_MOVED_TO_GEN=true

    local tmp_link=""
    tmp_link="$(mktemp -u "${cache_root_real}/.current.tmp.XXXXXX" 2>/dev/null)" || {
        log_error "[Cache] Failed to allocate temporary symlink path for current cache."
        return 1
    }
    _EXTERNAL_BINS_ACTIVE_TMP_LINK="${tmp_link}"
    if ! ln -s -- "generations/${gen_id}" "${tmp_link}"; then
        rm -f -- "${tmp_link}" 2>/dev/null || true
        _EXTERNAL_BINS_ACTIVE_TMP_LINK=""
        log_error "[Cache] Failed to create temporary symlink for current cache."
        return 1
    fi

    if [[ -d "${EXTERNAL_BINS_CURRENT}" && ! -L "${EXTERNAL_BINS_CURRENT}" ]]; then
        local legacy_backup=""
        legacy_backup="$(mktemp -u "${cache_root_real}/.legacy.XXXXXX" 2>/dev/null)" || {
            log_error "[Cache] Failed to allocate legacy cache backup path."
            return 1
        }
        _EXTERNAL_BINS_ACTIVE_LEGACY_BACKUP="${legacy_backup}"
        _EXTERNAL_BINS_LEGACY_MOVED=false
        if ! mv -T -- "${EXTERNAL_BINS_CURRENT}" "${legacy_backup}"; then
            _EXTERNAL_BINS_ACTIVE_LEGACY_BACKUP=""
            log_error "[Cache] Failed to move aside legacy non-symlink cache directory."
            return 1
        fi
        _EXTERNAL_BINS_LEGACY_MOVED=true
        if ! mv -Tf -- "${tmp_link}" "${EXTERNAL_BINS_CURRENT}"; then
            if mv -T -- "${legacy_backup}" "${EXTERNAL_BINS_CURRENT}" 2>/dev/null; then
                _EXTERNAL_BINS_ACTIVE_LEGACY_BACKUP=""
                _EXTERNAL_BINS_LEGACY_MOVED=false
            fi
            log_error "[Cache] Failed to atomically swap current cache symlink."
            return 1
        fi
        _EXTERNAL_BINS_ACTIVE_TMP_LINK=""
        _EXTERNAL_BINS_GEN_PROMOTED_TO_CURRENT=true
        _EXTERNAL_BINS_ACTIVE_GEN_DIR=""
        rm -rf -- "${legacy_backup}" 2>/dev/null || true
        _EXTERNAL_BINS_ACTIVE_LEGACY_BACKUP=""
        _EXTERNAL_BINS_LEGACY_MOVED=false
    else
        if ! mv -Tf -- "${tmp_link}" "${EXTERNAL_BINS_CURRENT}"; then
            log_error "[Cache] Failed to atomically swap current cache symlink."
            return 1
        fi
        _EXTERNAL_BINS_ACTIVE_TMP_LINK=""
        _EXTERNAL_BINS_GEN_PROMOTED_TO_CURRENT=true
        _EXTERNAL_BINS_ACTIVE_GEN_DIR=""
    fi

    if ! _prune_external_bins_generations "${gens_root_real}" "${EXTERNAL_BINS_CURRENT}" "${gen_id}"; then
        return 1
    fi
    _release_external_bins_cache_lock "${cache_root_real}"

    BINS_FOR_REASSEMBLY="${EXTERNAL_FINAL_BINS_DIR}"
    if [[ "${RUN_REASSEMBLY}" == true ]]; then
        BINS_FOR_QC="${REASSEMBLY_DIR}/reassembled_bins"
    else
        BINS_FOR_QC="${EXTERNAL_FINAL_BINS_DIR}"
    fi
    BINS_SOURCE_RESOLVED="external"
    return 0
}

prepare_external_bins_cache() {
    if (( _EXTERNAL_BINS_TX_DEPTH > 0 )) && [[ "${_EXTERNAL_BINS_ACTIVE_OWNER_PID:-}" == "${BASHPID}" ]]; then
        log_error "[Cache] Recursive prepare_external_bins_cache invocation detected in process ${BASHPID}; aborting to prevent deadlock."
        return 1
    fi
    _EXTERNAL_BINS_TX_DEPTH=$(( _EXTERNAL_BINS_TX_DEPTH + 1 ))
    local rc=0
    if _prepare_external_bins_cache_impl "$@"; then
        rc=0
    else
        rc=$?
    fi
    _cleanup_external_bins_cache_transaction
    _EXTERNAL_BINS_TX_DEPTH=$(( _EXTERNAL_BINS_TX_DEPTH - 1 ))
    return "${rc}"
}

resolve_binning_configuration() {
    local errors=0 method token canonical=""
    local input="${SELECTED_BINNERS}"
    local -a parsed=()
    local -A selected=()

    case "${REFINEMENT_MODE}" in
        auto|always|never) ;;
        *) log_error "Invalid REFINEMENT_MODE '${REFINEMENT_MODE}' (expected auto, always, or never)."; errors=$((errors + 1)) ;;
    esac
    case "${BINS_SOURCE}" in
        auto|vamb|metabinner|comebin|refined|external) ;;
        *) log_error "Invalid BINS_SOURCE '${BINS_SOURCE}' (expected auto, vamb, metabinner, comebin, refined, or external)."; errors=$((errors + 1)) ;;
    esac

    SELECTED_BINNER_ARRAY=()
    if [[ -n "${input}" ]]; then
        if [[ "${input}" =~ ,[[:space:]]*$ || "${input}" =~ ^[[:space:]]*, ]]; then
            log_error "--binners contains an empty list item."
            errors=$((errors + 1))
        fi
        IFS=',' read -r -a parsed <<< "${input}"
        for token in "${parsed[@]}"; do
            token="${token#"${token%%[![:space:]]*}"}"
            token="${token%"${token##*[![:space:]]}"}"
            case "${token}" in
                vamb|metabinner|comebin) selected["${token}"]=1 ;;
                *) log_error "Unknown or empty binner in --binners: '${token}'."; errors=$((errors + 1)) ;;
            esac
        done
    elif [[ "${RUN_BINNING}" == true && -z "${BINS_DIR_INPUT}" ]]; then
        log_error "--binners cannot be empty when RUN_BINNING=true."
        errors=$((errors + 1))
    fi
    for method in vamb metabinner comebin; do
        if [[ -n "${selected[$method]:-}" ]]; then
            SELECTED_BINNER_ARRAY+=("${method}")
            [[ -z "${canonical}" ]] || canonical+=","
            canonical+="${method}"
        fi
    done
    SELECTED_BINNERS_CANONICAL="${canonical}"
    RUN_REFINEMENT_EFFECTIVE=false
    BINS_SOURCE_RESOLVED=""
    BINS_FOR_QC=""
    BINS_FOR_REASSEMBLY=""

    if [[ -n "${BINS_DIR_INPUT}" ]]; then
        if [[ "${BINS_SOURCE}" != auto && "${BINS_SOURCE}" != external ]]; then
            log_error "External bins supplied with --bins-dir require --bins-source auto or external."
            errors=$((errors + 1))
        fi
        if (( errors == 0 )); then
            BINS_SOURCE_RESOLVED="external"
            RUN_REFINEMENT_EFFECTIVE=false
            BINS_FOR_REASSEMBLY="${EXTERNAL_FINAL_BINS_DIR}"
            if [[ "${RUN_REASSEMBLY}" == true ]]; then
                BINS_FOR_QC="${REASSEMBLY_DIR}/reassembled_bins"
            else
                BINS_FOR_QC="${EXTERNAL_FINAL_BINS_DIR}"
            fi
        fi
        BINNING_RESOLUTION_ERRORS="${errors}"
        (( errors == 0 )) || return 1
        return 0
    fi

    if [[ "${BINS_SOURCE}" == external && -z "${BINS_DIR_INPUT}" ]]; then
        log_error "--bins-source external requires --bins-dir DIR."
        errors=$((errors + 1))
    fi
    if [[ "${RUN_BINNING}" != true ]]; then
        if [[ "${BINS_SOURCE}" != auto ]]; then
            log_error "A non-auto --bins-source requires RUN_BINNING=true; external bins are not supported."
            errors=$((errors + 1))
        fi
    elif (( ${#SELECTED_BINNER_ARRAY[@]} == 1 )); then
        if [[ "${REFINEMENT_MODE}" == always ]]; then
            log_error "Consensus refinement needs at least two bin collections; use --refinement-mode auto or never."
            errors=$((errors + 1))
        fi
        method="${SELECTED_BINNER_ARRAY[0]}"
        case "${BINS_SOURCE}" in
            auto) BINS_SOURCE_RESOLVED="${method}" ;;
            refined)
                log_error "--bins-source refined requires at least two selected binners and active refinement."
                errors=$((errors + 1)) ;;
            "${method}") BINS_SOURCE_RESOLVED="${method}" ;;
            *)
                log_error "BINS_SOURCE '${BINS_SOURCE}' is not the selected binner '${method}'."
                errors=$((errors + 1)) ;;
        esac
    elif (( ${#SELECTED_BINNER_ARRAY[@]} >= 2 )); then
        case "${REFINEMENT_MODE}" in
            auto)
                case "${BINS_SOURCE}" in
                    auto|refined)
                        RUN_REFINEMENT_EFFECTIVE=true
                        BINS_SOURCE_RESOLVED=refined ;;
                    vamb|metabinner|comebin)
                        if binner_selected "${BINS_SOURCE}"; then
                            BINS_SOURCE_RESOLVED="${BINS_SOURCE}"
                        else
                            log_error "BINS_SOURCE '${BINS_SOURCE}' is not included in --binners (${SELECTED_BINNERS_CANONICAL:-${SELECTED_BINNERS}})."
                            errors=$((errors + 1))
                        fi ;;
                esac ;;
            always)
                case "${BINS_SOURCE}" in
                    auto|refined)
                        RUN_REFINEMENT_EFFECTIVE=true
                        BINS_SOURCE_RESOLVED=refined ;;
                    *)
                        if binner_selected "${BINS_SOURCE}"; then
                            log_error "Refinement was requested explicitly, but BINS_SOURCE selects direct bins; use --refinement-mode auto or never."
                        else
                            log_error "BINS_SOURCE '${BINS_SOURCE}' is not included in --binners (${SELECTED_BINNERS_CANONICAL:-${SELECTED_BINNERS}})."
                        fi
                        errors=$((errors + 1)) ;;
                esac ;;
            never)
                case "${BINS_SOURCE}" in
                    auto)
                        log_error "Multiple binners make BINS_SOURCE=auto ambiguous when refinement is disabled; select a binner or use --refinement-mode auto." 
                        errors=$((errors + 1)) ;;
                    refined)
                        log_error "BINS_SOURCE=refined requires refinement; use --refinement-mode auto or select a direct binner."
                        errors=$((errors + 1)) ;;
                    *)
                        if binner_selected "${BINS_SOURCE}"; then
                            BINS_SOURCE_RESOLVED="${BINS_SOURCE}"
                        else
                            log_error "BINS_SOURCE '${BINS_SOURCE}' is not included in --binners (${SELECTED_BINNERS_CANONICAL:-${SELECTED_BINNERS}})."
                            errors=$((errors + 1))
                        fi ;;
                esac ;;
        esac
    elif [[ "${RUN_BINNING}" == true ]]; then
        log_error "At least one binner must be selected when RUN_BINNING=true."
        errors=$((errors + 1))
    fi

    case "${BINS_SOURCE_RESOLVED}" in
        vamb) BINS_FOR_QC="${VAMB_FINAL_BINS_DIR}" ;;
        metabinner) BINS_FOR_QC="${METABINNER_FINAL_BINS_DIR}" ;;
        comebin) BINS_FOR_QC="${COMEBIN_FINAL_BINS_DIR}" ;;
        refined) BINS_FOR_QC="${REFINED_BINS_DIR}" ;;
    esac
    BINS_FOR_REASSEMBLY="${BINS_FOR_QC}"
    if [[ "${RUN_REASSEMBLY}" == true ]]; then
        BINS_FOR_QC="${REASSEMBLY_DIR}/reassembled_bins"
    fi
    BINNING_RESOLUTION_ERRORS="${errors}"
    (( errors == 0 ))
}

resolve_active_reads() {
    local source_dir="" source_kind="" current_manifest="" current_metadata=""
    ACTIVE_R1_FILES=()
    ACTIVE_R2_FILES=()
    ACTIVE_SAMPLE_IDS=()
    INPUT_SAMPLE_IDS=()
    INPUT_R1_FILES=()
    INPUT_R2_FILES=()
    PENDING_SAMPLE_MANIFEST_DIR=""
    PENDING_SAMPLE_MANIFEST_KIND=""
    PENDING_SAMPLE_MANIFEST_TARGET=""
    PENDING_SAMPLE_MANIFEST_META=""

    if [[ -n "${RAW_READS_DIR}" && -n "${CLEAN_READS_DIR}" ]]; then
        log_error "--reads-dir and --clean-reads-dir are mutually exclusive."
        return 1
    fi

    if [[ "${NEEDS_READS}" != true ]]; then
        ACTIVE_READS_DIR=""
        ACTIVE_READS_SOURCE=""
        SAMPLE_MANIFEST_ACTIVE=""
        return 0
    fi

    if [[ -n "${CLEAN_READS_DIR}" ]]; then
        source_dir="$(realpath -m "${CLEAN_READS_DIR}")"
        source_kind="external-clean"
        ACTIVE_READS_DIR="${source_dir}"
        ACTIVE_READS_SOURCE="external-clean"
        current_manifest="${EXTERNAL_CLEAN_SAMPLE_MANIFEST}"
        current_metadata="${EXTERNAL_CLEAN_SAMPLE_METADATA}"
        SAMPLE_MANIFEST_ACTIVE="${EXTERNAL_CLEAN_SAMPLE_MANIFEST}"
    elif [[ -n "${RAW_READS_DIR}" ]]; then
        source_dir="$(realpath -m "${RAW_READS_DIR}")"
        source_kind="raw"
        RAW_READS_DIR="${source_dir}"
        READS_DIR="${source_dir}"
        if [[ "${RUN_FASTP}" == true ]]; then
            ACTIVE_READS_SOURCE="fastp-clean"
            ACTIVE_READS_DIR="$(realpath -m "${QC_DIR}/trimmed")"
            SAMPLE_MANIFEST_ACTIVE="${FASTP_CLEAN_SAMPLE_MANIFEST}"
        else
            ACTIVE_READS_SOURCE="raw"
            ACTIVE_READS_DIR="${source_dir}"
            current_manifest="${RAW_SAMPLE_MANIFEST}"
            current_metadata="${RAW_SAMPLE_METADATA}"
            SAMPLE_MANIFEST_ACTIVE="${RAW_SAMPLE_MANIFEST}"
        fi
    elif [[ "${NEEDS_READS}" == true && "${RUN_FASTP}" == true && -s "${FASTP_CLEAN_SAMPLE_MANIFEST}" && "${START_FROM_ORDER:-0}" -gt 1 ]]; then
        ACTIVE_READS_SOURCE="fastp-clean"
        ACTIVE_READS_DIR="$(realpath -m "${QC_DIR}/trimmed")"
        SAMPLE_MANIFEST_ACTIVE="${FASTP_CLEAN_SAMPLE_MANIFEST}"
        load_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES || return 1
        return 0
    elif [[ "${NEEDS_READS}" == true ]]; then
        log_error "An active stage requires reads; provide --reads-dir or --clean-reads-dir."
        return 1
    else
        ACTIVE_READS_DIR=""
        ACTIVE_READS_SOURCE=""
        return 0
    fi

    if [[ ! -d "${source_dir}" ]]; then
        log_error "Read directory does not exist: ${source_dir}"
        return 1
    fi

    if [[ "${RUN_FASTP}" == true && "${ACTIVE_READS_SOURCE}" == fastp-clean ]]; then
        local candidate_tmp
        candidate_tmp="$(mktemp "${TMPDIR:-/tmp}/.raw_sample_manifest.XXXXXX")"
        if ! build_sample_manifest_candidate "${source_dir}" "raw" "${candidate_tmp}"; then
            rm -f "${candidate_tmp}"
            return 1
        fi
        if ! validate_sample_manifest "${candidate_tmp}" "raw"; then
            rm -f "${candidate_tmp}"
            return 1
        fi
        load_sample_manifest "${candidate_tmp}" "raw" INPUT_SAMPLE_IDS INPUT_R1_FILES INPUT_R2_FILES || {
            rm -f "${candidate_tmp}"
            return 1
        }
        rm -f "${candidate_tmp}"
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[DRY-RUN] Candidate raw sample manifest validated for ${RAW_READS_DIR}."
        else
            PENDING_SAMPLE_MANIFEST_DIR="${source_dir}"
            PENDING_SAMPLE_MANIFEST_KIND="raw"
            PENDING_SAMPLE_MANIFEST_TARGET="${RAW_SAMPLE_MANIFEST}"
            PENDING_SAMPLE_MANIFEST_META="${RAW_SAMPLE_METADATA}"
        fi
        if [[ -s "${FASTP_CLEAN_SAMPLE_MANIFEST}" ]]; then
            load_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES || return 1
        else
            ACTIVE_SAMPLE_IDS=("${INPUT_SAMPLE_IDS[@]}")
        fi
        ACTIVE_READS_DIR="$(realpath -m "${QC_DIR}/trimmed")"
        return 0
    fi

    local candidate_tmp
    candidate_tmp="$(mktemp "${TMPDIR:-/tmp}/.${source_kind}_sample_manifest.XXXXXX")"
    if ! build_sample_manifest_candidate "${source_dir}" "${source_kind}" "${candidate_tmp}"; then
        rm -f "${candidate_tmp}"
        return 1
    fi
    if ! validate_sample_manifest "${candidate_tmp}" "${source_kind}"; then
        rm -f "${candidate_tmp}"
        return 1
    fi
    load_sample_manifest "${candidate_tmp}" "${source_kind}" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES || {
        rm -f "${candidate_tmp}"
        return 1
    }
    rm -f "${candidate_tmp}"
    if [[ "${DRY_RUN}" == true ]]; then
        log_info "[DRY-RUN] Candidate ${source_kind} sample manifest validated for ${source_dir}."
    else
        PENDING_SAMPLE_MANIFEST_DIR="${source_dir}"
        PENDING_SAMPLE_MANIFEST_KIND="${source_kind}"
        PENDING_SAMPLE_MANIFEST_TARGET="${current_manifest}"
        PENDING_SAMPLE_MANIFEST_META="${current_metadata}"
    fi
    if (( ${#ACTIVE_R1_FILES[@]} != ${#ACTIVE_SAMPLE_IDS[@]} || ${#ACTIVE_R2_FILES[@]} != ${#ACTIVE_SAMPLE_IDS[@]} )); then
        log_error "Manifest-loaded read arrays cannot be reconciled with sample IDs."
        return 1
    fi
    return 0
}

persist_active_reads_manifest() {
    [[ "${DRY_RUN}" != true ]] || return 0
    [[ -n "${PENDING_SAMPLE_MANIFEST_DIR:-}" && -n "${PENDING_SAMPLE_MANIFEST_TARGET:-}" ]] || return 0
    local candidate_tmp
    candidate_tmp="$(mktemp "${TMPDIR:-/tmp}/.persist_${PENDING_SAMPLE_MANIFEST_KIND}_manifest.XXXXXX")"
    if ! build_sample_manifest_candidate "${PENDING_SAMPLE_MANIFEST_DIR}" "${PENDING_SAMPLE_MANIFEST_KIND}" "${candidate_tmp}"; then
        rm -f "${candidate_tmp}"
        return 1
    fi
    if [[ ! -s "${PENDING_SAMPLE_MANIFEST_TARGET}" || ! -s "${PENDING_SAMPLE_MANIFEST_META}" ]] || \
       ! cmp -s "${candidate_tmp}" "${PENDING_SAMPLE_MANIFEST_TARGET}"; then
        publish_sample_manifest "${candidate_tmp}" "${PENDING_SAMPLE_MANIFEST_TARGET}" "${PENDING_SAMPLE_MANIFEST_META}" "${PENDING_SAMPLE_MANIFEST_KIND}" || {
            rm -f "${candidate_tmp}"
            return 1
        }
    fi
    rm -f "${candidate_tmp}"
    PENDING_SAMPLE_MANIFEST_DIR=""
    PENDING_SAMPLE_MANIFEST_KIND=""
    PENDING_SAMPLE_MANIFEST_TARGET=""
    PENDING_SAMPLE_MANIFEST_META=""
    return 0
}

# ── Resource Verification & Logging (Frozen) ──────────────────────────────────
detect_resources() {
    verify_effective_resources_frozen || exit 3
    log_info "[Resources] CPU: requested=${THREADS_REQUESTED}, effective=${THREADS_EFFECTIVE} (source=${THREADS_SOURCE}, reserve=${CPU_RESERVE})."
    log_info "[Resources] RAM: requested=${MEMORY_REQUESTED}, effective=${MEMORY_EFFECTIVE} GB (source=${MEMORY_SOURCE}, fraction=${MEM_FRACTION}%)."
}

# ── Pre-Flight Validation ─────────────────────────────────────────────────────
preflight_check() {
    log_info "Running pre-flight validation..."
    local errors="${BINNING_RESOLUTION_ERRORS}"
    local need_tools=false
    if ! validate_percentage_threshold MIN_COMPLETENESS "${MIN_COMPLETENESS}"; then
        errors=$((errors + 1))
    fi
    if ! validate_percentage_threshold MAX_CONTAMINATION "${MAX_CONTAMINATION}"; then
        errors=$((errors + 1))
    fi
    if ! resolve_coverage_inputs; then errors=$((errors + 1)); fi
    calculate_stage_needs
    if ! validate_stage_dependencies; then
        errors=$((errors + 1))
    fi
    if ! resolve_active_assembly; then errors=$((errors + 1)); fi
    if [[ -n "${RAW_READS_DIR}" && -n "${CLEAN_READS_DIR}" ]]; then
        log_error "--reads-dir and --clean-reads-dir are mutually exclusive."
        (( errors += 1 ))
    fi
    if [[ "${COVERAGE_SOURCE}" == internal || "${COVERAGE_SOURCE}" == external || \
          "${COVERAGE_SOURCE}" == none ]]; then
        DEPTH_FILE="${JGI_DEPTH_FILE_ACTIVE}"
    fi
    if [[ "${COMEBIN_DEVICE_CLI_SET}" == true ]]; then
        if ! validate_comebin_device; then
            errors=$((errors + 1))
        fi
    fi
    [[ "${RUN_MAG_FILTERING}" == true ]] && HQ_BINS_DIR="${MAGS_DIR}"
    local _plan_rc=0
    if collect_execution_plan; then
        _plan_rc=0
    else
        _plan_rc=$?
    fi
    if (( _plan_rc != 0 )); then
        PIPELINE_TERMINATION_RECORDED=true
        log_error "Failed to collect canonical execution plan."
        if (( _plan_rc == 3 )); then
            exit 3
        fi
        exit 1
    fi
    enforce_plan_executability
    if ! resolve_active_reads; then
        (( errors += 1 ))
    fi

    local _binner _binner_sid _need_jgi_depth_val=false
    if [[ "${COVERAGE_SOURCE}" == external ]]; then
        if [[ -n "${JGI_DEPTH_FILE_ACTIVE}" && "${RUN_BINNING}" == true ]]; then
            for _binner in "${SELECTED_BINNER_ARRAY[@]}"; do
                _binner_sid=""
                case "${_binner}" in
                    vamb) _binner_sid="05a_vamb" ;;
                    metabinner) _binner_sid="05b_metabinner" ;;
                esac
                if [[ -n "${_binner_sid}" ]] && stage_action_will_execute "${_binner_sid}" && binner_requires_input "${_binner}" jgi-depth; then
                    _need_jgi_depth_val=true
                    break
                fi
            done
            if [[ "${_need_jgi_depth_val}" == true ]]; then
                validate_external_jgi_depth || errors=$((errors + 1))
            fi
        fi
        if [[ "${RUN_BINNING}" == true ]] && binner_selected comebin && stage_action_will_execute 05c_comebin; then
            if ! validate_external_bams; then errors=$((errors + 1)); fi
        fi
    fi
    if [[ "${RUN_BINNING}" == true ]]; then
        for _binner in "${SELECTED_BINNER_ARRAY[@]}"; do
            _binner_sid=""
            case "${_binner}" in
                vamb) _binner_sid="05a_vamb" ;;
                metabinner) _binner_sid="05b_metabinner" ;;
                comebin) _binner_sid="05c_comebin" ;;
            esac
            if [[ -n "${_binner_sid}" ]] && stage_action_will_execute "${_binner_sid}"; then
                if ! validate_binner_inputs "${_binner}"; then errors=$((errors + 1)); fi
            fi
        done
        if binner_selected comebin && stage_action_will_execute 05c_comebin; then
            if [[ ! "${COMEBIN_SEED}" =~ ^[0-9]+$ ]]; then
                log_error "COMEBIN_SEED must be a non-negative integer."
                errors=$((errors + 1))
            fi
        fi
    fi

    if ! validate_vamb_preflight; then
        errors=$((errors + 1))
    fi
    if [[ "${RUN_BINNING}" == true ]] && binner_selected comebin; then
        if ! validate_comebin_preflight; then
            errors=$((errors + 1))
        fi
    fi

    # ── Temporary workspace: resolve base and freeze per-run paths ────────────
    # Must run after collect_execution_plan so we know the reassembly action.
    if ! resolve_pipeline_tmpdir_base; then
        (( errors += 1 ))
    else
        validate_pipeline_tmpdir_base || (( errors += 1 )) || true
        # Freeze the per-run paths (after plan is frozen)
        PIPELINE_RUN_TMPDIR="${PIPELINE_TMP_PARENT}/${RUN_ID}"
        REASSEMBLY_TMPDIR="${PIPELINE_RUN_TMPDIR}/reassembly"
        PIPELINE_TMP_MARKER="${PIPELINE_RUN_TMPDIR}/.pipeline_tmp_owner"
        if [[ "${DRY_RUN}" == true ]]; then
            show_tmpdir_dry_run_info
        elif [[ "${RUN_REASSEMBLY}" == true ]] && stage_action_requires_execution 07_reassembly; then
            if ! check_tmpdir_space ACTIVE_R1_FILES ACTIVE_R2_FILES; then
                (( errors += 1 ))
            fi
        fi
    fi

    # External assemblies are valid even when RUN_MEGAHIT=true (02_megahit becomes not-applicable).
    if [[ -n "${ASSEMBLY_IN}" ]]; then
        if stage_action_will_execute 04_mapping || stage_action_will_execute 05a_vamb || \
           stage_action_will_execute 05b_metabinner || stage_action_will_execute 05c_comebin; then
            if [[ ! -f "${ASSEMBLY_IN}" || ! -s "${ASSEMBLY_IN}" ]]; then
                log_error "External assembly file does not exist or is empty: ${ASSEMBLY_IN}"
                (( errors += 1 ))
            else
                ASSEMBLY_IN="$(realpath "${ASSEMBLY_IN}")"
                if ! awk '/^>/ { header=1; next } header && /[^[:space:]]/ { sequence=1 } END { exit !(header && sequence) }' \
                        "${ASSEMBLY_IN}"; then
                    log_error "External assembly is not a valid FASTA with at least one header and sequence: ${ASSEMBLY_IN}"
                    (( errors += 1 ))
                fi
            fi
        fi
    fi

    if [[ "${NEEDS_READS}" == true && -z "${ACTIVE_READS_DIR}" ]]; then
        if stage_action_will_execute 01_fastp || stage_action_will_execute 03_kraken2 || \
           stage_action_will_execute 02_megahit || stage_action_will_execute 04_mapping || \
           stage_action_will_execute 07_reassembly || stage_action_will_execute 11_coverm; then
            log_error "An active stage requires a resolved source of reads."
            (( errors += 1 ))
        fi
    fi

    # Kraken2 DB
    if [[ "${RUN_KRAKEN2}" == true ]] && stage_action_requires_execution 03_kraken2; then
        if [[ ! -d "${KRAKEN2_DB}" ]]; then
            log_error "KRAKEN2_DB not set or not found: ${KRAKEN2_DB}"
            (( errors += 1 ))
        fi
    fi

    # CheckM2 DB
    if [[ "${RUN_CHECKM2}" == true ]] && stage_in_scope 08_checkm2 && \
       stage_action_requires_execution 08_checkm2 && [[ ! -f "${CHECKM2_DB}" ]]; then
        log_error "CHECKM2_DB not set or not found: ${CHECKM2_DB}"
        (( errors += 1 ))
    fi

    # GTDB-Tk data
    if [[ "${RUN_GTDBTK}" == true ]] && stage_in_scope 10_gtdbtk && \
       stage_action_requires_execution 10_gtdbtk; then
        if [[ ! -d "${GTDBTK_DATA_PATH}" ]]; then
            log_error "GTDBTK_DATA_PATH not set or not found: ${GTDBTK_DATA_PATH}"
            (( errors += 1 ))
        fi
    fi

    # MetaBinner scripts directory — validation differs by engine
    if [[ "${RUN_BINNING}" == true ]] && binner_selected metabinner && \
       stage_in_scope 05b_metabinner && stage_action_requires_execution 05b_metabinner; then
        if [[ "${EXEC_MODE}" == "mamba" ]]; then
            if [[ -z "${METABINNER_SCRIPTS_DIR}" || ! -d "${METABINNER_SCRIPTS_DIR}" ]]; then
                log_error "METABINNER_SCRIPTS_DIR not set or not found on host: ${METABINNER_SCRIPTS_DIR}"
                (( errors += 1 ))
            fi
        else
            if [[ -z "${METABINNER_SCRIPTS_DIR}" ]]; then
                log_error "METABINNER_SCRIPTS_DIR is empty."
                log_error "For EXEC_MODE=apptainer use an in-container path (default: /opt/metabinner/scripts)."
                (( errors += 1 ))
            elif [[ -f "${SIF_METABINNER}" ]] && [[ "${DRY_RUN}" == false ]]; then
                local _rt="apptainer"
                command -v apptainer &>/dev/null || _rt="singularity"
                log_info "[Preflight] Verifying METABINNER_SCRIPTS_DIR inside container image..."
                if ! "${_rt}" exec --cleanenv "${SIF_METABINNER}" \
                        test -d "${METABINNER_SCRIPTS_DIR}" 2>/dev/null; then
                    log_error "METABINNER_SCRIPTS_DIR '${METABINNER_SCRIPTS_DIR}' not found inside ${SIF_METABINNER}."
                    log_error "Check the container's internal layout or adjust METABINNER_SCRIPTS_DIR."
                    (( errors += 1 ))
                else
                    log_info "[Preflight] METABINNER_SCRIPTS_DIR OK inside container: ${METABINNER_SCRIPTS_DIR}"
                fi
            fi
        fi
    fi

    # Required direct binaries are host dependencies only in mamba mode.
    local stage
    for stage in "${STAGE_IDS[@]}"; do
        if stage_in_scope "${stage}" && stage_action_requires_execution "${stage}"; then
            case "${stage}" in
                09_filter_mags|12a_taxonomy_summary|12b_mag_summary|12c_run_overview) ;;
                *) need_tools=true ;;
            esac
        fi
    done

    if [[ "${EXEC_MODE}" == "mamba" ]] && [[ "${need_tools}" == true ]]; then
        local required_bins=()
        if [[ "${RUN_MAPPING}" == true ]] && stage_in_scope 04_mapping && stage_action_requires_execution 04_mapping; then
            required_bins+=(bowtie2 bowtie2-build samtools jgi_summarize_bam_contig_depths)
        fi
        if [[ "${RUN_COVERM}" == true ]] && stage_in_scope 11_coverm && stage_action_requires_execution 11_coverm; then
            required_bins+=(coverm)
        fi
        if [[ "${RUN_FASTP}" == true ]] && stage_in_scope 01_fastp && stage_action_requires_execution 01_fastp; then required_bins+=(fastp); fi
        if [[ "${RUN_MEGAHIT}" == true ]] && stage_in_scope 02_megahit && stage_action_requires_execution 02_megahit; then required_bins+=(megahit); fi
        if [[ "${RUN_KRAKEN2}" == true ]] && stage_in_scope 03_kraken2 && stage_action_requires_execution 03_kraken2; then required_bins+=(kraken2 bracken); fi
        for tool in "${required_bins[@]}"; do
            if ! command -v "${tool}" &>/dev/null; then
                log_error "Required binary not found in PATH: ${tool}"
                (( errors += 1 ))
            fi
        done
    fi

    # Container / environment runtime
    if [[ "${EXEC_MODE}" == "apptainer" ]] && [[ "${need_tools}" == true ]]; then
        if ! command -v apptainer &>/dev/null && ! command -v singularity &>/dev/null; then
            log_error "EXEC_MODE=apptainer but neither 'apptainer' nor 'singularity' found in PATH."
            (( errors += 1 ))
        else
            local _rt="apptainer"
            command -v apptainer &>/dev/null || _rt="singularity"
            log_info "Container runtime detected: ${_rt}"
        fi
        # Require SIF_DIR to exist when Apptainer container images are needed
        if [[ ! -d "${SIF_DIR}" ]]; then
            log_error "SIF_DIR does not exist (${SIF_DIR}). Prepare required container images explicitly with: make pull-containers"
            (( errors += 1 ))
        fi
    elif [[ "${EXEC_MODE}" == "mamba" ]] && [[ "${need_tools}" == true ]]; then
        if ! command -v mamba &>/dev/null; then
            log_error "'mamba' not found in PATH."
            (( errors += 1 ))
        else
            local -a required_envs=()
            local env_name
            if [[ "${RUN_BINNING}" == true ]]; then
                binner_selected vamb && stage_in_scope 05a_vamb && stage_action_requires_execution 05a_vamb && required_envs+=("${ENV_VAMB}")
                binner_selected metabinner && stage_in_scope 05b_metabinner && stage_action_requires_execution 05b_metabinner && required_envs+=("${ENV_METABINNER}")
                binner_selected comebin && stage_in_scope 05c_comebin && stage_action_requires_execution 05c_comebin && required_envs+=("${ENV_COMEBIN}")
            fi
            if [[ "${RUN_REFINEMENT_EFFECTIVE}" == true ]] && stage_in_scope 06_refinement; then
                stage_action_requires_execution 06_refinement && required_envs+=("${ENV_METAWRAP}")
            fi
            if [[ "${RUN_REASSEMBLY}" == true ]] && stage_in_scope 07_reassembly; then
                stage_action_requires_execution 07_reassembly && required_envs+=("${ENV_METAWRAP}")
            fi
            if [[ "${RUN_CHECKM2}" == true ]] && stage_in_scope 08_checkm2; then
                stage_action_requires_execution 08_checkm2 && required_envs+=("${ENV_CHECKM2}")
            fi
            if [[ "${RUN_GTDBTK}" == true ]] && stage_in_scope 10_gtdbtk; then
                stage_action_requires_execution 10_gtdbtk && required_envs+=("${ENV_GTDBTK}")
            fi
            local env_list=""
            if (( ${#required_envs[@]} > 0 )); then
                if ! env_list="$(mamba env list 2>&1)"; then
                    log_error "Could not list Mamba environments: ${env_list}"
                    (( errors += 1 ))
                else
                    for env_name in "${required_envs[@]}"; do
                        if ! grep -Eq "^[[:space:]]*${env_name}[[:space:]]" <<< "${env_list}"; then
                            log_error "Required Mamba environment not found: ${env_name}"
                            (( errors += 1 ))
                        fi
                    done
                fi
            fi
        fi
    fi

    # Detect reads and verify each R1 has its matching R2.
    log_info "Requested profile: ${REQUESTED_PROFILE}; resulting profile: ${RESULTING_PROFILE}."
    log_info "Reads source: ${ACTIVE_READS_SOURCE:-<none>}; active reads directory: ${ACTIVE_READS_DIR:-<none>}."
    log_info "Coverage source: ${COVERAGE_SOURCE}; BAM directory: ${BAM_DIR_ACTIVE:-<none>}; JGI depth: ${JGI_DEPTH_FILE_ACTIVE:-<none>}."
    log_info "Selected binners: ${SELECTED_BINNERS_CANONICAL:-${SELECTED_BINNERS:-<none>}}."
    log_info "Refinement mode: ${REFINEMENT_MODE}; effective: ${RUN_REFINEMENT_EFFECTIVE}."
    log_info "Bins source requested: ${BINS_SOURCE}; resolved: ${BINS_SOURCE_RESOLVED:-<none>}."
    log_info "Bins directory for QC: ${BINS_FOR_QC:-<none>}."
    log_info "Minimum completeness  : ${MIN_COMPLETENESS}"
    log_info "Maximum contamination : ${MAX_CONTAMINATION}"
    log_info "Thresholds used       : ${MAG_FILTERING_APPLICABLE}"
    if [[ "${MAG_FILTERING_APPLICABLE}" == true ]]; then
        log_info "Retention rule        : completeness >= ${MIN_COMPLETENESS} AND contamination <= ${MAX_CONTAMINATION}"
    fi
    log_info "Derived requirements: NEEDS_READS=${NEEDS_READS}, NEEDS_ASSEMBLY=${NEEDS_ASSEMBLY}, NEEDS_MAGS=${NEEDS_MAGS}."
    if [[ "${RUN_KRAKEN2}" == true ]]; then
        if [[ "${NEEDS_ASSEMBLY}" == true ]]; then
            log_info "Active branches: taxonomy and assembly."
        else
            log_info "Active branches: taxonomy."
        fi
    elif [[ "${NEEDS_ASSEMBLY}" == true ]]; then
        log_info "Active branches: assembly."
    else
        log_info "Active branches: none."
    fi
    local -a stage_status=()
    local stage_name stage_flag
    for stage_name in fastp kraken2 megahit mapping binning refinement reassembly checkm2 mag-filtering gtdbtk coverm taxonomy-summary mag-summary run-overview; do
        case "${stage_name}" in
            fastp) stage_flag="${RUN_FASTP}" ;;
            kraken2) stage_flag="${RUN_KRAKEN2}" ;;
            megahit) stage_flag="${RUN_MEGAHIT}" ;;
            mapping) stage_flag="${RUN_MAPPING}" ;;
            binning) stage_flag="${RUN_BINNING}" ;;
            refinement) stage_flag="${RUN_REFINEMENT_EFFECTIVE}" ;;
            reassembly) stage_flag="${RUN_REASSEMBLY}" ;;
            checkm2) stage_flag="${RUN_CHECKM2}" ;;
            mag-filtering) stage_flag="${RUN_MAG_FILTERING}" ;;
            gtdbtk) stage_flag="${RUN_GTDBTK}" ;;
            coverm) stage_flag="${RUN_COVERM}" ;;
            taxonomy-summary) stage_flag=false; [[ "${RUN_SUMMARY}" == true && "${RUN_TAXONOMY_SUMMARY}" == true && "${RUN_KRAKEN2}" == true ]] && stage_flag=true ;;
            mag-summary) stage_flag=false; [[ "${RUN_SUMMARY}" == true && "${RUN_MAG_SUMMARY}" == true && ( "${RUN_CHECKM2}" == true || "${RUN_MAG_FILTERING}" == true || "${RUN_GTDBTK}" == true || "${RUN_COVERM}" == true ) ]] && stage_flag=true ;;
            run-overview) stage_flag=false; [[ "${RUN_SUMMARY}" == true && "${RUN_RUN_OVERVIEW}" == true ]] && stage_flag=true ;;
        esac
        if [[ "${stage_flag}" == true ]]; then
            stage_status+=("[RUN] ${stage_name}")
        else
            stage_status+=("[SKIP] ${stage_name}")
        fi
    done
    log_info "Final stage status: ${stage_status[*]}."
    if [[ "${errors}" -gt 0 ]]; then
        PIPELINE_TERMINATION_RECORDED=true
        log_error "Pre-flight failed with ${errors} error(s). Fix above and retry."
        exit 1
    fi
    if [[ "${PLAN_MODE:-false}" != true && "${DRY_RUN:-false}" != true ]]; then
        if ! _acquire_pipeline_run_lock "${OUTDIR}"; then
            _PIPELINE_RUN_LOCK_CONTENTION=true
            PIPELINE_TERMINATION_RECORDED=true
            exit 1
        fi
    fi
    if ! run_disk_preflight; then
        (( errors += 1 ))
    fi
    if [[ "${errors}" -gt 0 ]]; then
        log_error "Pre-flight failed with ${errors} error(s). Fix above and retry."
        exit 1
    fi
    if ! persist_active_reads_manifest; then
        log_error "Failed to persist active sample manifest."
        exit 1
    fi
    log_info "Effective dependency graph:"
    local graph_parent graph_child graph_parent_name graph_child_name
    for graph_parent in "${STAGE_IDS[@]}"; do
        for graph_child in ${GRAPH_CHILDREN[$graph_parent]:-}; do
            graph_parent_name="$(get_stage_public_name "${graph_parent}")"
            graph_child_name="$(get_stage_public_name "${graph_child}")"
            log_info "  ${graph_parent_name} -> ${graph_child_name}"
        done
    done
    log_info "Planned stage actions:"
    for graph_parent in "${STAGE_IDS[@]}"; do
        log_info "  $(get_stage_public_name "${graph_parent}") [${STAGE_STATE[$graph_parent]}]: ${STAGE_ACTION[$graph_parent]} (${STAGE_REASON[$graph_parent]})"
    done
    # Detect GNU time for resource metrics
    if /usr/bin/time --version 2>&1 | grep -q "GNU Time"; then
        GNU_TIME_BIN="/usr/bin/time"
        GNU_TIME_AVAILABLE=true
        log_info "[Benchmark] GNU time detected: ${GNU_TIME_BIN}."
    else
        GNU_TIME_BIN=""
        GNU_TIME_AVAILABLE=false
        log_info "[Benchmark] GNU time not detected; CPU/RSS metrics will be recorded as NA."
    fi
    PIPELINE_START_MONOTONIC="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")' 2>/dev/null || echo "0.0")"
    PIPELINE_INVOCATION_COMMAND="$(sanitize_command "${PIPELINE_INVOCATION_RAW[@]}")"

    if [[ "${DRY_RUN}" == true ]]; then
        log_info "[DRY-RUN] Benchmark manifests planned:"
        log_info "  Run manifest   : would record ${LOGS_DIR}/run_manifest.tsv"
        log_info "  Stage status   : would record ${LOGS_DIR}/stage_status.tsv"
        log_info "  Compatibility  : would mirror to ${OUTDIR}/run_status.tsv"
    fi

    persist_resume_plan
    initialize_run_status
    log_info "Pre-flight OK."
}

###############################################################################
#  STEP FUNCTIONS                                                              #
###############################################################################

# ── Step 01: fastp QC ─────────────────────────────────────────────────────────
step_01_fastp() {
    if [[ "${RUN_FASTP}" == false ]]; then
        log_info "[SKIP] fastp stage disabled."
        return 0
    fi
    log_step "01" "Read quality control with fastp"

    if is_done "01_fastp"; then
        log_info "[Step 01] Checkpoint found — repopulating CLEAN arrays from existing trimmed files."
        if [[ -s "${FASTP_CLEAN_SAMPLE_MANIFEST}" ]]; then
            ACTIVE_READS_SOURCE="fastp-clean"
            load_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES || return 1
        else
            collect_files_by_suffix "${QC_DIR}/trimmed" "${READ_SUFFIX_R1}" CLEAN_R1_FILES
            CLEAN_R2_FILES=()
            for r1 in "${CLEAN_R1_FILES[@]}"; do
                CLEAN_R2_FILES+=("${r1/${READ_SUFFIX_R1}/${READ_SUFFIX_R2}}")
            done
            ACTIVE_R1_FILES=("${CLEAN_R1_FILES[@]}")
            ACTIVE_R2_FILES=("${CLEAN_R2_FILES[@]}")
        fi
        log_info "[Step 01] Repopulated ${#ACTIVE_R1_FILES[@]} sample(s) from checkpoint."
        return 0
    fi

    mkdir -p "${QC_DIR}/trimmed" "${QC_DIR}/reports/html" "${QC_DIR}/reports/json"
    if [[ ${#INPUT_SAMPLE_IDS[@]} -eq 0 ]]; then
        load_sample_manifest "${RAW_SAMPLE_MANIFEST}" "raw" INPUT_SAMPLE_IDS INPUT_R1_FILES INPUT_R2_FILES || {
            discover_paired_reads "${RAW_READS_DIR}" INPUT_SAMPLE_IDS INPUT_R1_FILES INPUT_R2_FILES || exit 1
        }
    fi

    local fastp_threads=$(( THREADS > 16 ? 16 : THREADS ))
    CLEAN_R1_FILES=()
    CLEAN_R2_FILES=()
    ACTIVE_SAMPLE_IDS=()
    for i in "${!INPUT_SAMPLE_IDS[@]}"; do
        local sample="${INPUT_SAMPLE_IDS[$i]}"
        local r1="${INPUT_R1_FILES[$i]}"
        local r2="${INPUT_R2_FILES[$i]}"
        local out_r1="${QC_DIR}/trimmed/${sample}${READ_SUFFIX_R1}"
        local out_r2="${QC_DIR}/trimmed/${sample}${READ_SUFFIX_R2}"
        local html_report="${QC_DIR}/reports/html/${sample}.html"
        local json_report="${QC_DIR}/reports/json/${sample}.json"
        local step_log="${LOGS_DIR}/step_01_fastp_${sample}.log"

        log_info "[Step 01] Processing sample: ${sample}"
        run_cmd_with_tee "${step_log}" -- \
            run_tool "01" "${SIF_FASTP}" "${SIF_FASTP_URI}" fastp \
                -i "${r1}" \
                -I "${r2}" \
                -o "${out_r1}" \
                -O "${out_r2}" \
                -h "${html_report}" \
                -j "${json_report}" \
                -D \
                -5 20 \
                -3 20 \
                -r 20 \
                -M 20 \
                -e 20 \
                -n 50 \
                -w "${fastp_threads}"

        CLEAN_R1_FILES+=("${out_r1}")
        CLEAN_R2_FILES+=("${out_r2}")
        ACTIVE_SAMPLE_IDS+=("${sample}")
    done

    ACTIVE_R1_FILES=("${CLEAN_R1_FILES[@]}")
    ACTIVE_R2_FILES=("${CLEAN_R2_FILES[@]}")
    ACTIVE_READS_SOURCE="fastp-clean"
    ACTIVE_READS_DIR="$(realpath -m "${QC_DIR}/trimmed")"
    if [[ "${DRY_RUN}" == true ]]; then
        log_info "[DRY-RUN] Would write fastp-clean sample manifest to ${FASTP_CLEAN_SAMPLE_MANIFEST}."
        return 0
    fi
    local candidate_manifest
    candidate_manifest="$(mktemp "${QC_DIR}/.fastp_clean_samples.XXXXXX")"
    build_sample_manifest_candidate "${QC_DIR}/trimmed" "fastp-clean" "${candidate_manifest}" || exit 1
    publish_sample_manifest "${candidate_manifest}" "${FASTP_CLEAN_SAMPLE_MANIFEST}" "${FASTP_CLEAN_SAMPLE_METADATA}" "fastp-clean" || exit 1
    rm -f "${candidate_manifest}"
    load_sample_manifest "${FASTP_CLEAN_SAMPLE_MANIFEST}" "fastp-clean" ACTIVE_SAMPLE_IDS ACTIVE_R1_FILES ACTIVE_R2_FILES || exit 1
    mark_done "01_fastp"
}

# ── Step 02: MEGAHIT Assembly ─────────────────────────────────────────────────
step_02_megahit() {
    if [[ "${RUN_MEGAHIT}" != true ]]; then
        log_info "[SKIP] MEGAHIT stage disabled."
        if [[ "${NEEDS_ASSEMBLY}" == true && -n "${ASSEMBLY_IN}" ]]; then
            CONTIGS="$(realpath -m "${ASSEMBLY_IN}")"
        fi
        return 0
    fi
    log_step "02" "Metagenome assembly with MEGAHIT"

    # Run MEGAHIT
    if is_done "02_megahit"; then
        log_info "[Step 02] Checkpoint found — skipping MEGAHIT."
        CONTIGS="${ASSEMBLY_DIR}/final.contigs.fa"
        return 0
    fi

    local r1_list r2_list
    r1_list=$(IFS=','; echo "${ACTIVE_R1_FILES[*]}")
    r2_list=$(IFS=','; echo "${ACTIVE_R2_FILES[*]}")
    log_info "[Step 02] Using ${ACTIVE_READS_SOURCE} reads for assembly."

    local megahit_outdir="${ASSEMBLY_DIR}/megahit_raw"
    local mem_bytes=$(( MEMORY * 1073741824 ))
    local step_log="${LOGS_DIR}/step_02_megahit.log"

    # MEGAHIT will fail if output dir exists
    if [[ -d "${megahit_outdir}" ]]; then
        log_warn "[Step 02] Cleaning previous MEGAHIT output dir via F-09C: ${megahit_outdir}"
        _f09c_execute_stage_cleanup "02_megahit" "stage-only" "clean-megahit-raw" || exit 1
    fi

    run_cmd_with_tee "${step_log}" -- \
        run_tool "02" "${SIF_MEGAHIT}" "${SIF_MEGAHIT_URI}" megahit \
            -1 "${r1_list}" \
            -2 "${r2_list}" \
            -o "${megahit_outdir}" \
            -t "${THREADS}" \
            --min-contig-len "${MIN_CONTIG_LEN}" \
            -m "${mem_bytes}"

    local raw_contigs="${megahit_outdir}/final.contigs.fa"
    CONTIGS="${ASSEMBLY_DIR}/final.contigs.fa"
    if [[ ! -s "${raw_contigs}" ]]; then
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Step 02] Dry-run: FASTA filtering is deferred until MEGAHIT produces contigs."
            mark_done "02_megahit"
            return 0
        fi
        log_error "[Step 02] MEGAHIT contigs not found: ${raw_contigs}"
        exit 1
    fi

    log_info "[Step 02] Cleaning FASTA headers and filtering contigs < ${MIN_CONTIG_LEN} bp..."

    awk -v minlen="${MIN_CONTIG_LEN}" '
        BEGIN { header=""; seq="" }
        /^>/ {
            if (header != "" && length(seq) >= minlen) { print header; print seq }
            header = ">" $1; sub(/^>>/, ">", header); seq = ""; next
        }
        { seq = seq $0 }
        END { if (header != "" && length(seq) >= minlen) { print header; print seq } }
    ' "${raw_contigs}" > "${CONTIGS}"

    local contig_count
    contig_count=$(grep -c '^>' "${CONTIGS}" || true)
    log_info "[Step 02] Assembly complete. Contigs >= ${MIN_CONTIG_LEN} bp: ${contig_count}"

    mark_done "02_megahit"
}

# ── Step 03: Kraken2 + Bracken ────────────────────────────────────────────────
step_03_kraken2_bracken() {
    if [[ "${RUN_KRAKEN2}" == false ]]; then
        log_info "[SKIP] Kraken2/Bracken stage disabled."
        return 0
    fi
    log_step "03" "Read taxonomic profiling with Kraken2/Bracken"

    if is_done "03_kraken2"; then
        log_info "[Step 03] Checkpoint found — skipping Kraken2/Bracken."
        return 0
    fi

    local -a r1_sources=("${ACTIVE_R1_FILES[@]}")
    local -a r2_sources=("${ACTIVE_R2_FILES[@]}")
    log_info "[Step 03] Using ${ACTIVE_READS_SOURCE} reads for Kraken2."

    if [[ ${#r1_sources[@]} -eq 0 ]]; then
        log_error "[Step 03] No read files available for Kraken2."
        exit 1
    fi

    mkdir -p "${KRAKEN2_DIR}"

    for i in "${!r1_sources[@]}"; do
        local r1="${r1_sources[$i]}"
        local r2="${r2_sources[$i]}"
        local base
        base=$(basename "${r1}" "${READ_SUFFIX_R1}")
        local kraken_out="${KRAKEN2_DIR}/kraken_output_${base}.txt"
        local kraken_report="${KRAKEN2_DIR}/kraken_report_${base}.txt"
        local bracken_out="${KRAKEN2_DIR}/bracken_${base}.txt"
        local kraken_log="${LOGS_DIR}/step_03_kraken2_${base}.log"
        local bracken_log="${LOGS_DIR}/step_03_bracken_${base}.log"

        log_info "[Step 03] Running Kraken2 for sample: ${base}"
        run_cmd_with_tee "${kraken_log}" -- \
            run_tool "03" "${SIF_KRAKEN2}" "${SIF_KRAKEN2_URI}" kraken2 \
                --db "${KRAKEN2_DB}" \
                --threads "${THREADS}" \
                --paired "${r1}" "${r2}" \
                --output "${kraken_out}" \
                --report "${kraken_report}"

        log_info "[Step 03] Running Bracken for sample: ${base}"
        run_cmd_with_tee "${bracken_log}" -- \
            run_tool "03" "${SIF_KRAKEN2}" "${SIF_KRAKEN2_URI}" bracken \
                -d "${KRAKEN2_DB}" \
                -i "${kraken_report}" \
                -o "${bracken_out}" \
                -r "${BRACKEN_READ_LEN}" \
                -l "${BRACKEN_TAX_LEVEL}" \
                -t "${BRACKEN_THRESHOLD}"
    done

    mark_done "03_kraken2"
}

# ── Step 04: Bowtie2 Mapping + JGI Depth ─────────────────────────────────────
step_04_mapping_depth() {
    if [[ "${RUN_MAPPING}" != true ]]; then
        log_info "[SKIP] Mapping stage disabled."
        return 0
    fi
    log_step "04" "Mapping — Bowtie2 + SAMtools + JGI depth"

    if is_done "04_mapping"; then
        log_info "[Step 04] Checkpoint found — repopulating SORTED_BAMS and DEPTH_FILE."
        collect_files_by_pattern "${MAPPING_DIR}" "*_sorted.bam" SORTED_BAMS
        DEPTH_FILE="${BINNING_DIR}/depth_matrix.txt"
        BAM_DIR_ACTIVE="${MAPPING_DIR}"
        JGI_DEPTH_FILE_ACTIVE="${DEPTH_FILE}"
        log_info "[Step 04] Repopulated ${#SORTED_BAMS[@]} BAM(s) from checkpoint."
        return 0
    fi

    if [[ -z "${CONTIGS}" ]] || [[ ! -f "${CONTIGS}" ]]; then
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Step 04] Dry-run: mapping is deferred until an assembly is available."
            return 0
        fi
        log_error "[Step 04] CONTIGS file not found: ${CONTIGS}"
        exit 1
    fi

    mkdir -p "${MAPPING_DIR}"

    local bt2_index="${MAPPING_DIR}/contigs_idx"
    local build_log="${LOGS_DIR}/step_04_bowtie2_build.log"

    log_info "[Step 04] Building Bowtie2 index..."
    run_cmd_with_tee "${build_log}" -- \
        run_tool "04" "${SIF_MAPPING}" "${SIF_MAPPING_URI}" bowtie2-build \
            --threads "${THREADS}" \
            "${CONTIGS}" \
            "${bt2_index}"

    local -a r1_sources=("${ACTIVE_R1_FILES[@]}")
    local -a r2_sources=("${ACTIVE_R2_FILES[@]}")
    log_info "[Step 04] Using ${ACTIVE_READS_SOURCE} reads for mapping."

    if [[ ${#r1_sources[@]} -eq 0 ]]; then
        log_error "[Step 04] No read files available for mapping."
        exit 1
    fi

    SORTED_BAMS=()

    for i in "${!r1_sources[@]}"; do
        local r1="${r1_sources[$i]}"
        local r2="${r2_sources[$i]}"
        local base
        base=$(basename "${r1}" "${READ_SUFFIX_R1}")
        local bam_sorted="${MAPPING_DIR}/${base}_sorted.bam"
        local bt2_log="${LOGS_DIR}/step_04_bowtie2_${base}.log"
        local q_bt2_index q_r1 q_r2 q_bt2_log q_bam
        printf -v q_bt2_index '%q' "${bt2_index}"
        printf -v q_r1 '%q' "${r1}"
        printf -v q_r2 '%q' "${r2}"
        printf -v q_bt2_log '%q' "${bt2_log}"
        printf -v q_bam '%q' "${bam_sorted}"

        log_info "[Step 04] Mapping sample: ${base}"
        run_tool_shell "04" "${SIF_MAPPING}" "${SIF_MAPPING_URI}" "bowtie2 --very-sensitive-local -p ${THREADS} --time --reorder \
            -x ${q_bt2_index} \
            -1 ${q_r1} \
            -2 ${q_r2} \
            2>>${q_bt2_log} \
            | samtools view -@ ${THREADS} -bS - \
            | samtools sort -@ ${THREADS} -o ${q_bam} -"

        log_info "[Step 04] Indexing BAM: ${bam_sorted}"
        run_tool "04" "${SIF_MAPPING}" "${SIF_MAPPING_URI}" samtools index -@ "${THREADS}" "${bam_sorted}"

        SORTED_BAMS+=("${bam_sorted}")
    done

    DEPTH_FILE="${BINNING_DIR}/depth_matrix.txt"
    BAM_DIR_ACTIVE="${MAPPING_DIR}"
    JGI_DEPTH_FILE_ACTIVE="${DEPTH_FILE}"
    local jgi_log="${LOGS_DIR}/step_04_jgi_depth.log"

    log_info "[Step 04] Running jgi_summarize_bam_contig_depths..."
    run_cmd_with_tee "${jgi_log}" -- \
        run_tool "04" "${SIF_MAPPING}" "${SIF_MAPPING_URI}" jgi_summarize_bam_contig_depths \
            --outputDepth "${DEPTH_FILE}" \
            "${SORTED_BAMS[@]}"

    mark_done "04_mapping"
}

# ── Step 05a: Vamb Binning ────────────────────────────────────────────────────
step_05a_vamb() {
    if [[ "${RUN_BINNING}" != true ]]; then
        log_info "[Binning: Vamb] Binning disabled; skipping."
        return 0
    fi
    if ! binner_selected vamb; then
        log_info "[Binning: Vamb] Method not selected; skipping."
        return 0
    fi
    log_step "05a" "Binning — Vamb"
    [[ "${COVERAGE_SOURCE}" != external ]] || validate_external_jgi_depth || exit 1

    if is_done "05a_vamb"; then
        log_info "[Step 05a] Checkpoint found — skipping Vamb."
        return 0
    fi

    if [[ -z "${DEPTH_FILE}" ]] || [[ ! -f "${DEPTH_FILE}" ]]; then
        log_error "[Step 05a] Depth file not found: ${DEPTH_FILE}"
        exit 1
    fi

    validate_vamb_fasta "${CONTIGS}" || exit 1
    if [[ -n "${VAMB_BINSPLIT_SEPARATOR}" ]]; then
        validate_vamb_binsplit_headers "${CONTIGS}" "${VAMB_BINSPLIT_SEPARATOR}" || exit 1
    fi

    mkdir -p "${VAMB_DIR}"

    log_info "[Step 05a] Converting JGI depth matrix to Vamb abundance TSV..."
    write_vamb_abundance_tsv "${DEPTH_FILE}" "${VAMB_ABUNDANCE_TSV}"
    validate_vamb_abundance_tsv "${VAMB_ABUNDANCE_TSV}" "${CONTIGS}" || exit 1

    log_info "[Step 05a] Vamb abundance TSV created: ${VAMB_ABUNDANCE_TSV}"
    if [[ -n "${VAMB_BINSPLIT_SEPARATOR}" ]]; then
        log_info "[Step 05a] Binsplitting enabled with separator '${VAMB_BINSPLIT_SEPARATOR}'."
    else
        log_info "[Step 05a] Binsplitting disabled."
    fi

    local vamb_script="${TMPSCRIPTS_DIR}/step_05a_vamb.sh"
    write_vamb_script "${vamb_script}"

    run_cmd_with_tee "${LOGS_DIR}/step_05a_vamb.log" -- \
        run_mamba_file "05a" "${ENV_VAMB}" "${vamb_script}"

    local vamb_bins_dir="${VAMB_DIR}/vamb_out/bins"
    if [[ "${DRY_RUN}" == true ]]; then
        mark_done "05a_vamb"
        return 0
    fi
    normalize_binner_bins vamb "${vamb_bins_dir}"
    mark_done "05a_vamb"
}

# ── Step 05b: MetaBinner Binning ──────────────────────────────────────────────
step_05b_metabinner() {
    if [[ "${RUN_BINNING}" != true ]]; then
        log_info "[Binning: MetaBinner] Binning disabled; skipping."
        return 0
    fi
    if ! binner_selected metabinner; then
        log_info "[Binning: MetaBinner] Method not selected; skipping."
        return 0
    fi
    log_step "05b" "Binning — MetaBinner"
    [[ "${COVERAGE_SOURCE}" != external ]] || validate_external_jgi_depth || exit 1

    if is_done "05b_metabinner"; then
        log_info "[Step 05b] Checkpoint found — skipping MetaBinner."
        return 0
    fi

    if [[ -z "${DEPTH_FILE}" ]] || [[ ! -f "${DEPTH_FILE}" ]]; then
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Step 05b] Dry-run: MetaBinner is deferred until mapping produces a depth file."
            return 0
        fi
        log_error "[Step 05b] Depth file not found: ${DEPTH_FILE}"
        exit 1
    fi

    if [[ -d "${METABINNER_DIR}/metabinner_out" ]]; then
        _f09c_execute_stage_cleanup "05b_metabinner" "stage-only" "clean-metabinner-out" || exit 1
    fi
    mkdir -p "${METABINNER_DIR}"

    # Step 1: Convert JGI depth matrix to MetaBinner coverage_profile.tsv
    log_info "[Step 05b] Converting JGI depth matrix to MetaBinner coverage_profile.tsv..."
    awk 'BEGIN{OFS="\t"}
    NR==1{
        printf "contig_name"
        for(i=4; i<=NF; i+=2) {
            n=$i; gsub(/.*\//,"",n); gsub(/_sorted\.bam$/,"",n)
            printf "\t%s", n
        }
        printf "\n"; next
    }
    {
        printf "%s", $1
        for(i=4; i<=NF; i+=2) printf "\t%s", $i
        printf "\n"
    }' "${DEPTH_FILE}" > "${METABINNER_DIR}/coverage_profile.tsv"

    # Step 2: Symlink assembly
    log_info "[Step 05b] Symlinking assembly to MetaBinner directory..."
    ln -sf "${CONTIGS}" "${METABINNER_DIR}/assembly.fa"

    # Step 3: Write and run prep script
    local mb_prep_script="${TMPSCRIPTS_DIR}/step_05b_metabinner_prep.sh"
    cat > "${mb_prep_script}" <<MB_PREP_SCRIPT
#!/usr/bin/env bash
set -euo pipefail
cd "${METABINNER_DIR}"
echo "[MetaBinner] Filtering short contigs..."
python "${METABINNER_SCRIPTS_DIR}/Filter_tooshort.py" "${METABINNER_DIR}/assembly.fa" "${MIN_CONTIG_LEN}"
echo "[MetaBinner] Computing 4-mer frequencies..."
python "${METABINNER_SCRIPTS_DIR}/gen_kmer.py" "${METABINNER_DIR}/assembly.fa" "${MIN_CONTIG_LEN}" 4
MB_PREP_SCRIPT

    chmod +x "${mb_prep_script}"
    run_cmd_with_tee "${LOGS_DIR}/step_05b_metabinner_prep.log" -- \
        run_mamba_file "05b" "${ENV_METABINNER}" "${mb_prep_script}"

    # Step 4: Write embedded Python sync script
    log_info "[Step 05b] Writing sync_metabinner.py..."
    cat > "${METABINNER_DIR}/sync_metabinner.py" <<'SYNC_PYTHON'
#!/usr/bin/env python3
"""
sync_metabinner.py — Synchronise contig IDs across MetaBinner input files.

Usage:
    python sync_metabinner.py <base_dir> <filtered_fasta_basename> \
                              <coverage_basename> <kmer_basename>
"""

import sys
import os

def main():
    if len(sys.argv) != 5:
        print("Usage: sync_metabinner.py <base_dir> <filtered_fasta_basename> "
              "<coverage_basename> <kmer_basename>", file=sys.stderr)
        sys.exit(1)

    base_dir             = sys.argv[1]
    filtered_fasta_name  = sys.argv[2]
    coverage_name        = sys.argv[3]
    kmer_name            = sys.argv[4]

    filtered_fasta_path  = os.path.join(base_dir, filtered_fasta_name)
    coverage_path        = os.path.join(base_dir, coverage_name)
    kmer_path            = os.path.join(base_dir, kmer_name)

    # 1. Read k-mer IDs (skip header, first column comma-split)
    kmer_ids = []
    kmer_data = {}
    with open(kmer_path, 'r') as fh:
        header = fh.readline()  # skip header
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            parts = line.split(',')
            seq_id = parts[0]
            kmer_ids.append(seq_id)
            kmer_data[seq_id] = line

    # 2. Read coverage IDs (skip header, first column tab-split)
    coverage_header = None
    coverage_ids = []
    coverage_data = {}
    with open(coverage_path, 'r') as fh:
        coverage_header = fh.readline().rstrip('\n')
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            parts = line.split('\t')
            seq_id = parts[0]
            coverage_ids.append(seq_id)
            coverage_data[seq_id] = line

    # 3. Compute intersection preserving order from kmer_ids
    coverage_set = set(coverage_ids)
    valid_ids = [sid for sid in kmer_ids if sid in coverage_set]
    valid_set = set(valid_ids)

    print(f"[sync_metabinner] k-mer IDs     : {len(kmer_ids)}")
    print(f"[sync_metabinner] Coverage IDs  : {len(coverage_ids)}")
    print(f"[sync_metabinner] Intersection  : {len(valid_ids)}")

    # 4. Write synced_kmer_no_header.csv (without header, only valid IDs)
    out_kmer = os.path.join(base_dir, 'synced_kmer_no_header.csv')
    with open(out_kmer, 'w') as fh:
        for sid in valid_ids:
            fh.write(kmer_data[sid] + '\n')
    print(f"[sync_metabinner] Written: {out_kmer}")

    # 5. Write synced_coverage.tsv (with header, only valid IDs)
    out_cov = os.path.join(base_dir, 'synced_coverage.tsv')
    with open(out_cov, 'w') as fh:
        fh.write(coverage_header + '\n')
        for sid in valid_ids:
            fh.write(coverage_data[sid] + '\n')
    print(f"[sync_metabinner] Written: {out_cov}")

    # 6. Write synced_contigs.fa (only valid IDs, header stripped to >seq_id)
    out_fa = os.path.join(base_dir, 'synced_contigs.fa')
    write_seq = False
    with open(filtered_fasta_path, 'r') as fh_in, open(out_fa, 'w') as fh_out:
        for line in fh_in:
            if line.startswith('>'):
                seq_id = line[1:].strip().split()[0]
                if seq_id in valid_set:
                    fh_out.write(f'>{seq_id}\n')
                    write_seq = True
                else:
                    write_seq = False
            else:
                if write_seq:
                    fh_out.write(line)
    print(f"[sync_metabinner] Written: {out_fa}")
    print("[sync_metabinner] Sync complete.")

if __name__ == '__main__':
    main()
SYNC_PYTHON

    # Step 5: Write and run MetaBinner run script
    local mb_run_script="${TMPSCRIPTS_DIR}/step_05b_metabinner_run.sh"
    cat > "${mb_run_script}" <<MB_RUN_SCRIPT
#!/usr/bin/env bash
set -euo pipefail
cd "${METABINNER_DIR}"
echo "[MetaBinner] Syncing contig IDs..."
python "${METABINNER_DIR}/sync_metabinner.py" \\
    "${METABINNER_DIR}" \\
    "assembly_${MIN_CONTIG_LEN}.fa" \\
    "coverage_profile.tsv" \\
    "assembly_${MIN_CONTIG_LEN}_kmer_4_f${MIN_CONTIG_LEN}.csv"
echo "[MetaBinner] Re-attaching k-mer header..."
head -n 1 "assembly_${MIN_CONTIG_LEN}_kmer_4_f${MIN_CONTIG_LEN}.csv" > synced_kmer.csv
cat synced_kmer_no_header.csv >> synced_kmer.csv
rm synced_kmer_no_header.csv
echo "[MetaBinner] Running run_metabinner.sh..."
MBPATH=\$(dirname \$(which python))
bash "${METABINNER_RUNNER}" \\
    -a "${METABINNER_DIR}/synced_contigs.fa" \\
    -o "${METABINNER_DIR}/metabinner_out" \\
    -d "${METABINNER_DIR}/synced_coverage.tsv" \\
    -k "${METABINNER_DIR}/synced_kmer.csv" \\
    -p "\${MBPATH}" \\
    -t "${THREADS}"
MB_RUN_SCRIPT

    chmod +x "${mb_run_script}"
    run_cmd_with_tee "${LOGS_DIR}/step_05b_metabinner_run.log" -- \
        run_mamba_file "05b" "${ENV_METABINNER}" "${mb_run_script}"

    local mb_bins_dir="${METABINNER_DIR}/metabinner_out/result_bins"
    if [[ "${DRY_RUN}" == true ]]; then
        mark_done "05b_metabinner"
        return 0
    fi
    normalize_binner_bins metabinner "${mb_bins_dir}"
    mark_done "05b_metabinner"
}

prepare_comebin_bam_dir() {
    local sample bam bam_index i destination="${COMEBIN_DIR}/external_bams"
    [[ "${COVERAGE_SOURCE}" == external ]] || { printf '%s\n' "${BAM_DIR_ACTIVE}"; return 0; }
    mkdir -p "${destination}"
    for (( i=0; i<${#ACTIVE_BAMS[@]}; i++ )); do
        sample="${ACTIVE_BAM_SAMPLE_IDS[$i]}"
        bam="${ACTIVE_BAMS[$i]}"
        bam_index="${ACTIVE_BAM_INDEXES[$i]}"
        ln -sfn -- "${bam}" "${destination}/${sample}_sorted.bam"
        ln -sfn -- "${bam_index}" "${destination}/${sample}_sorted.bam.$([[ "${bam_index}" == *.csi ]] && printf csi || printf bai)"
    done
    printf '%s\n' "${destination}"
}

# ── Step 05c: COMEBin Binning ─────────────────────────────────────────────────
step_05c_comebin() {
    if [[ "${RUN_BINNING}" != true ]]; then
        log_info "[Binning: COMEBin] Binning disabled; skipping."
        return 0
    fi
    if ! binner_selected comebin; then
        log_info "[Binning: COMEBin] Method not selected; skipping."
        return 0
    fi
    log_step "05c" "Binning — COMEBin"

    if is_done "05c_comebin"; then
        log_info "[Step 05c] Checkpoint found — skipping COMEBin."
        return 0
    fi

    local req_depth=true
    [[ "${COVERAGE_SOURCE}" == external ]] && req_depth=false
    if [[ ! -f "${CONTIGS}" || ( "${req_depth}" == true && ! -f "${DEPTH_FILE}" ) ]]; then
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Step 05c] Dry-run: COMEBin is deferred until assembly and mapping outputs are available."
            return 0
        fi
        log_error "[Step 05c] Assembly or mapping output is missing (CONTIGS=${CONTIGS}, DEPTH_FILE=${DEPTH_FILE})."
        exit 1
    fi

    if [[ -d "${COMEBIN_DIR}/comebin_res" ]]; then
        _f09c_execute_stage_cleanup "05c_comebin" "stage-only" "clean-comebin-res" || exit 1
    fi
    mkdir -p "${COMEBIN_DIR}"

    local comebin_script="${TMPSCRIPTS_DIR}/step_05c_comebin.sh"
    COMEBIN_BAM_DIR="$(prepare_comebin_bam_dir)"
    write_comebin_script "${comebin_script}"
    run_cmd_with_tee "${LOGS_DIR}/step_05c_comebin.log" -- \
        run_mamba_file "05c" "${ENV_COMEBIN}" "${comebin_script}"

    local cb_bins_dir="${COMEBIN_DIR}/comebin_res/comebin_res_bins"
    if [[ "${DRY_RUN}" == true ]]; then
        mark_done "05c_comebin"
        return 0
    fi
    normalize_binner_bins comebin "${cb_bins_dir}"
    mark_done "05c_comebin"
}

# ── Step 06: MetaWrap Bin Refinement ──────────────────────────────────────────
step_06_bin_refinement() {
    if [[ "${RUN_REFINEMENT_EFFECTIVE}" != true ]]; then
        log_info "[SKIP] Refinement stage disabled."
        return 0
    fi
    log_step "06" "Refinement — MetaWrap bin_refinement"

    local method bins_dir
    local -a refinement_inputs=()
    for method in "${SELECTED_BINNER_ARRAY[@]}"; do
        bins_dir="$(get_binner_bins_dir "${method}")" || exit 1
        if [[ ! -d "${bins_dir}" ]]; then
            if [[ "${DRY_RUN}" == true ]]; then
                log_info "[Step 06] Dry-run: refinement is deferred until ${method} bins exist."
                return 0
            fi
            log_error "[Step 06] Selected ${method} bins are not available: ${bins_dir}"
            exit 1
        fi
        validate_bins_dir "${bins_dir}" "${method} normalized bins" || exit 1
        refinement_inputs+=("${bins_dir}")
    done

    if is_done "06_refinement"; then
        log_info "[Step 06] Checkpoint found — skipping bin refinement."
        return 0
    fi

    if [[ -d "${REFINED_BINS_DIR}" ]]; then
        _f09c_execute_stage_cleanup "06_refinement" "stage-only" "clean-refined-bins" || exit 1
    fi
    mkdir -p "${REFINEMENT_DIR}"
    local refinement_script="${TMPSCRIPTS_DIR}/step_06_bin_refinement.sh"
    local -a refinement_command=(metawrap bin_refinement -o "${REFINEMENT_DIR}"
        -t "${THREADS}" -c "${METAWRAP_COMPLETENESS}" -x "${METAWRAP_CONTAMINATION}")
    local index=0 input_flag
    for bins_dir in "${refinement_inputs[@]}"; do
        case "${index}" in
            0) input_flag=-A ;;
            1) input_flag=-B ;;
            2) input_flag=-C ;;
            *) log_error "[Step 06] More than three input collections are unsupported."; exit 1 ;;
        esac
        refinement_command+=("${input_flag}" "${bins_dir}")
        index=$((index + 1))
    done
    refinement_command+=(--quick)
    {
        printf '#!/usr/bin/env bash\nset -euo pipefail\n'
        printf '%q ' "${refinement_command[@]}"
        printf '\n'
    } > "${refinement_script}"

    chmod +x "${refinement_script}"
    run_cmd_with_tee "${LOGS_DIR}/step_06_bin_refinement.log" -- \
        run_mamba_file "06" "${ENV_METAWRAP}" "${refinement_script}"

    if [[ "${DRY_RUN}" == true ]]; then
        mark_done "06_refinement"
        return 0
    fi
    validate_bins_dir "${REFINED_BINS_DIR}" "refined bins" || exit 1
    local expected_bins_for_qc="${REFINED_BINS_DIR}"
    if [[ "${RUN_REASSEMBLY}" == true ]]; then
        expected_bins_for_qc="${REASSEMBLY_DIR}/reassembled_bins"
    fi
    if [[ "${BINS_SOURCE_RESOLVED}" != refined || \
          "${BINS_FOR_REASSEMBLY}" != "${REFINED_BINS_DIR}" || \
          "${BINS_FOR_QC}" != "${expected_bins_for_qc}" ]]; then
        log_error "[Step 06] Resolved bins source changed unexpectedly during refinement."
        exit 1
    fi
    mark_done "06_refinement"
}

# ── Step 07: MetaWrap Reassembly ──────────────────────────────────────────────
step_07_reassembly() {
    if [[ "${RUN_REASSEMBLY}" != true ]]; then
        log_info "[SKIP] Reassembly stage disabled."
        return 0
    fi
    log_step "07" "Reassembly — MetaWrap reassemble_bins"

    if is_done "07_reassembly"; then
        log_info "[Step 07] Checkpoint found — skipping reassembly."
        return 0
    fi

    if [[ "${DRY_RUN}" != true && "${BINS_SOURCE_RESOLVED}" == external ]]; then
        _pin_external_bins_generation_for_consumer "07_reassembly" "MetaWRAP reassembly input bins" "BINS_FOR_REASSEMBLY" || exit 1
    fi

    if [[ -z "${BINS_FOR_REASSEMBLY}" || ! -d "${BINS_FOR_REASSEMBLY}" ]]; then
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Step 07] Dry-run: reassembly is deferred until refined bins are available."
            return 0
        fi
        log_error "[Step 07] Selected bins directory not found: ${BINS_FOR_REASSEMBLY}"
        exit 1
    fi
    validate_bins_dir "${BINS_FOR_REASSEMBLY}" "MetaWRAP reassembly input bins" || exit 1

    mkdir -p "${REASSEMBLY_DIR}"

    # ── Create the per-run temporary workspace ────────────────────────────────
    if [[ -z "${REASSEMBLY_TMPDIR}" ]]; then
        log_error "[Step 07] REASSEMBLY_TMPDIR is not set. This is an internal error."
        exit 1
    fi
    create_pipeline_run_tmpdir || exit 1

    # ── Concatenate reads into REASSEMBLY_TMPDIR ──────────────────────────────
    local reassembly_r1="" reassembly_r2=""
    prepare_reassembly_tmpdir reassembly_r1 reassembly_r2 || exit 1

    log_info "[Step 07] Temporary reads:"
    log_info "          R1: ${reassembly_r1}"
    log_info "          R2: ${reassembly_r2}"
    log_info "[Step 07] Strategy      : ${REASSEMBLY_TEMP_READS_STRATEGY} v${REASSEMBLY_TEMP_READS_STRATEGY_VERSION}"
    log_info "[Step 07] Validation    : ${REASSEMBLY_TEMP_READS_VALIDATION} v${REASSEMBLY_TEMP_READS_VALIDATION_VERSION}"

    # ── Dispatch reassembly ───────────────────────────────────────────────────
    local reassembly_script="${TMPSCRIPTS_DIR}/step_07_reassembly.sh"

    if [[ "${EXEC_MODE}" == "apptainer" ]]; then
        # Build bind mounts; add the per-run tmpdir exclusively (read-write)
        local sif_path uri
        read -r sif_path uri < <(_env_to_sif "${ENV_METAWRAP}")
        local abs_sif
        abs_sif="$(realpath -m "${sif_path}" 2>/dev/null || echo "${sif_path}")"
        CURRENT_STAGE_RUNTIME="apptainer:${abs_sif}"

        ensure_sif_image "${sif_path}" "${uri}" || exit 1

        local -a bind_args=()
        build_bind_mounts bind_args
        # Add the isolated per-run tmpdir as an exclusive bind (same path inside)
        bind_args+=(-B "${PIPELINE_RUN_TMPDIR}:${PIPELINE_RUN_TMPDIR}:rw")

        local runtime="apptainer"
        command -v apptainer &>/dev/null || runtime="singularity"

        # Validate that the reads are visible and tmpdir is writable inside container
        log_info "[Step 07] Engine: Apptainer | Image: ${sif_path}"
        if [[ "${DRY_RUN}" != true ]]; then
            log_info "[Step 07] Validating container access to temporary workspace..."
            if ! "${runtime}" exec --cleanenv "${bind_args[@]}" "${sif_path}" test -w "${REASSEMBLY_TMPDIR}"; then
                log_error "[Step 07] Container cannot write to temporary workspace: ${REASSEMBLY_TMPDIR}"
                exit 1
            fi
            if ! "${runtime}" exec --cleanenv "${bind_args[@]}" "${sif_path}" test -r "${reassembly_r1}"; then
                log_error "[Step 07] Container cannot read temporary R1: ${reassembly_r1}"
                exit 1
            fi
            if ! "${runtime}" exec --cleanenv "${bind_args[@]}" "${sif_path}" test -r "${reassembly_r2}"; then
                log_error "[Step 07] Container cannot read temporary R2: ${reassembly_r2}"
                exit 1
            fi
        fi

        # Script references the in-container paths (identical due to same-path bind)
        cat > "${reassembly_script}" <<REASSEMBLY_SCRIPT
#!/usr/bin/env bash
set -euo pipefail
metawrap reassemble_bins \\
    -o "${REASSEMBLY_DIR}" \\
    -b "${BINS_FOR_REASSEMBLY}" \\
    -1 "${reassembly_r1}" \\
    -2 "${reassembly_r2}" \\
    -t "${THREADS}" \\
    -m "${MEMORY}"
REASSEMBLY_SCRIPT
        chmod +x "${reassembly_script}"
        log_info "[Step 07] Script: ${reassembly_script}"

        CURRENT_COMMAND_SOURCE_FILE="${BASH_SOURCE[0]}"
        CURRENT_COMMAND_SOURCE_LINE="${LINENO}"
        CURRENT_STAGE_COMMAND="${runtime} exec --cleanenv ${bind_args[*]} ${sif_path} bash ${reassembly_script}"

        if [[ "${DRY_RUN}" == true ]]; then
            printf '[DRY-RUN] %q ' "${runtime}" exec --cleanenv "${bind_args[@]}" \
                --env "TMPDIR=${REASSEMBLY_TMPDIR}" \
                --env "TMP=${REASSEMBLY_TMPDIR}" \
                --env "TEMP=${REASSEMBLY_TMPDIR}" \
                "${sif_path}" bash "${reassembly_script}"
            printf '\n'
            echo -e "${YELLOW}[DRY-RUN]${NC} --- script contents ---"
            cat "${reassembly_script}"
            echo -e "${YELLOW}[DRY-RUN]${NC} --- end of script ---"
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
            mark_done "07_reassembly"
            return 0
        fi

        local had_errexit=0 rc=0
        [[ $- == *e* ]] && had_errexit=1
        set +e
        run_cmd_with_tee "${LOGS_DIR}/step_07_reassembly.log" -- \
            env APPTAINERENV_TMPDIR="${REASSEMBLY_TMPDIR}" \
                APPTAINERENV_TMP="${REASSEMBLY_TMPDIR}" \
                APPTAINERENV_TEMP="${REASSEMBLY_TMPDIR}" \
                SINGULARITYENV_TMPDIR="${REASSEMBLY_TMPDIR}" \
                SINGULARITYENV_TMP="${REASSEMBLY_TMPDIR}" \
                SINGULARITYENV_TEMP="${REASSEMBLY_TMPDIR}" \
            "${runtime}" exec --cleanenv "${bind_args[@]}" \
                --env "TMPDIR=${REASSEMBLY_TMPDIR}" \
                --env "TMP=${REASSEMBLY_TMPDIR}" \
                --env "TEMP=${REASSEMBLY_TMPDIR}" \
                "${sif_path}" bash "${reassembly_script}"
        rc=$?
        (( had_errexit )) && set -e
        if (( rc != 0 )); then
            exit "${rc}"
        fi
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""

    else
        # Mamba mode: pass TMPDIR/TMP/TEMP only to the reassembly invocation
        CURRENT_STAGE_RUNTIME="mamba:${ENV_METAWRAP}"
        cat > "${reassembly_script}" <<REASSEMBLY_SCRIPT
#!/usr/bin/env bash
set -euo pipefail
metawrap reassemble_bins \\
    -o "${REASSEMBLY_DIR}" \\
    -b "${BINS_FOR_REASSEMBLY}" \\
    -1 "${reassembly_r1}" \\
    -2 "${reassembly_r2}" \\
    -t "${THREADS}" \\
    -m "${MEMORY}"
REASSEMBLY_SCRIPT
        chmod +x "${reassembly_script}"
        log_info "[Step 07] Engine: mamba | Env: ${BOLD}${ENV_METAWRAP}${NC}"
        log_info "[Step 07] Script: ${reassembly_script}"

        CURRENT_COMMAND_SOURCE_FILE="${BASH_SOURCE[0]}"
        CURRENT_COMMAND_SOURCE_LINE="${LINENO}"
        CURRENT_STAGE_COMMAND="env TMPDIR=${REASSEMBLY_TMPDIR} TMP=${REASSEMBLY_TMPDIR} TEMP=${REASSEMBLY_TMPDIR} mamba run -n ${ENV_METAWRAP} bash ${reassembly_script}"

        if [[ "${DRY_RUN}" == true ]]; then
            echo -e "${YELLOW}[DRY-RUN]${NC} env TMPDIR=${REASSEMBLY_TMPDIR} TMP=${REASSEMBLY_TMPDIR} TEMP=${REASSEMBLY_TMPDIR} mamba run -n ${ENV_METAWRAP} bash ${reassembly_script}"
            echo -e "${YELLOW}[DRY-RUN]${NC} --- script contents ---"
            cat "${reassembly_script}"
            echo -e "${YELLOW}[DRY-RUN]${NC} --- end of script ---"
            CURRENT_STAGE_COMMAND=""
            CURRENT_COMMAND_SOURCE_FILE=""
            CURRENT_COMMAND_SOURCE_LINE=""
            mark_done "07_reassembly"
            return 0
        fi

        local had_errexit=0 rc=0
        [[ $- == *e* ]] && had_errexit=1
        set +e
        run_cmd_with_tee "${LOGS_DIR}/step_07_reassembly.log" -- \
            env TMPDIR="${REASSEMBLY_TMPDIR}" TMP="${REASSEMBLY_TMPDIR}" TEMP="${REASSEMBLY_TMPDIR}" \
                mamba run -n "${ENV_METAWRAP}" bash "${reassembly_script}"
        rc=$?
        (( had_errexit )) && set -e
        if (( rc != 0 )); then
            exit "${rc}"
        fi
        CURRENT_STAGE_COMMAND=""
        CURRENT_COMMAND_SOURCE_FILE=""
        CURRENT_COMMAND_SOURCE_LINE=""
    fi

    mark_done "07_reassembly"
    # Controlled success cleanup (after checkpoint written)
    cleanup_safe_temporaries "success"
    _unpin_external_bins_generation_for_consumer
}

# ── Step 08: CheckM2 Quality Assessment ───────────────────────────────────────
step_08_checkm2() {
    if [[ "${RUN_CHECKM2}" != true ]]; then
        log_info "[SKIP] CheckM2 stage disabled."
        return 0
    fi
    log_step "08" "Quality — CheckM2 predict"

    local expected_bins_dir
    case "${BINS_SOURCE_RESOLVED}" in
        vamb) expected_bins_dir="${VAMB_FINAL_BINS_DIR}" ;;
        metabinner) expected_bins_dir="${METABINNER_FINAL_BINS_DIR}" ;;
        comebin) expected_bins_dir="${COMEBIN_FINAL_BINS_DIR}" ;;
        refined) expected_bins_dir="${REFINED_BINS_DIR}" ;;
        external) expected_bins_dir="${EXTERNAL_FINAL_BINS_DIR}" ;;
        *) log_error "[Step 08] Invalid resolved bins source: ${BINS_SOURCE_RESOLVED:-<empty>}"; exit 1 ;;
    esac
    [[ "${RUN_REASSEMBLY}" == true ]] && expected_bins_dir="${REASSEMBLY_DIR}/reassembled_bins"
    if [[ "${BINS_FOR_QC}" != "${expected_bins_dir}" ]]; then
        if [[ ! ( "${BINS_SOURCE_RESOLVED}" == external && "${RUN_REASSEMBLY}" != true && \
                 -n "${_EXTERNAL_BINS_PINNED_FINAL_DIR:-}" && "${_EXTERNAL_BINS_PINNED_OWNER_PID:-}" == "${BASHPID}" && \
                 "${BINS_FOR_QC}" == "${_EXTERNAL_BINS_PINNED_FINAL_DIR}" ) ]]; then
            log_error "[Step 08] BINS_FOR_QC does not match the resolved bins source."
            exit 1
        fi
    fi
    if [[ ! -d "${BINS_FOR_QC}" ]]; then
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Step 08] Dry-run: CheckM2 is deferred until selected bins are available."
            return 0
        fi
        log_error "[Step 08] Selected bins directory not found: ${BINS_FOR_QC}"
        exit 1
    fi
    if [[ "${DRY_RUN}" != true && "${BINS_SOURCE_RESOLVED}" == external && "${RUN_REASSEMBLY}" != true ]]; then
        _pin_external_bins_generation_for_consumer "08_checkm2" "CheckM2 input bins" "BINS_FOR_QC" || exit 1
    fi
    validate_bins_dir "${BINS_FOR_QC}" "CheckM2 input bins" || exit 1

    if is_done "08_checkm2"; then
        _unpin_external_bins_generation_for_consumer
        log_info "[Step 08] Checkpoint found — skipping CheckM2."
        return 0
    fi

    if [[ ! -f "${CHECKM2_DB}" ]]; then
        _unpin_external_bins_generation_for_consumer
        log_error "[Step 08] CHECKM2_DB file not found: ${CHECKM2_DB}"
        exit 1
    fi

    mkdir -p "${CHECKM2_DIR}"

    local checkm2_script="${TMPSCRIPTS_DIR}/step_08_checkm2.sh"
    cat > "${checkm2_script}" <<CHECKM2_SCRIPT
#!/usr/bin/env bash
set -euo pipefail
checkm2 predict \\
    --input "${BINS_FOR_QC}" \\
    -x fa \\
    --output-directory "${CHECKM2_DIR}" \\
    --threads "${THREADS}" \\
    --database_path "${CHECKM2_DB}"
CHECKM2_SCRIPT

    chmod +x "${checkm2_script}"
    run_cmd_with_tee "${LOGS_DIR}/step_08_checkm2.log" -- \
        run_mamba_file "08" "${ENV_CHECKM2}" "${checkm2_script}"

    if [[ ! -f "${CHECKM2_DIR}/quality_report.tsv" ]]; then
        log_error "[Step 08] CheckM2 quality_report.tsv not found. CheckM2 may have failed."
        exit 1
    fi

    log_info "[Step 08] CheckM2 quality report: ${CHECKM2_DIR}/quality_report.tsv"
    mark_done "08_checkm2"
    _unpin_external_bins_generation_for_consumer
}

# ── Step 09: Filter MAGs ──────────────────────────────────────────────────────
step_09_filter_mags() {
    if [[ "${RUN_MAG_FILTERING}" != true ]]; then
        log_info "[SKIP] MAG filtering stage disabled."
        return 0
    fi
    log_step "09" "MAG filtering (completeness >= ${MIN_COMPLETENESS}%, contamination <= ${MAX_CONTAMINATION}%)"

    if is_done "09_filter_mags"; then
        log_info "[Step 09] Checkpoint found — skipping MAG filtering."
        HQ_BINS_DIR="${MAGS_DIR}"
        return 0
    fi

    if [[ ! -f "${CHECKM2_DIR}/quality_report.tsv" ]]; then
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Step 09] Dry-run: MAG filtering is deferred until CheckM2 produces a quality report."
            return 0
        fi
        log_error "[Step 09] CheckM2 quality_report.tsv not found: ${CHECKM2_DIR}/quality_report.tsv"
        exit 1
    fi

    mkdir -p "${MAGS_DIR}"

    local retained_count
    if ! retained_count="$(python3 - "${CHECKM2_DIR}/quality_report.tsv" \
            "${BINS_FOR_QC}" "${MAGS_DIR}" "${MAG_FILTER_MANIFEST}" \
            "${MIN_COMPLETENESS}" "${MAX_CONTAMINATION}" <<'PY_MAG_FILTER'
import csv
import logging
import os
import shutil
import sys
from decimal import Decimal, InvalidOperation

report, input_dir, output_dir, manifest_path, min_text, max_text = sys.argv[1:]
logging.basicConfig(level=logging.INFO, format="[MAG filtering] %(message)s")
min_completeness = Decimal(min_text)
max_contamination = Decimal(max_text)
required = ("Name", "Completeness", "Contamination")
records = []

try:
    with open(report, newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        if reader.fieldnames is None or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError("CheckM2 quality report has a missing or duplicate header.")
        if any(name not in reader.fieldnames for name in required):
            raise ValueError("CheckM2 quality report must contain Name, Completeness, and Contamination columns.")
        for line_number, row in enumerate(reader, start=2):
            if None in row:
                raise ValueError(f"CheckM2 quality report has an inconsistent row at line {line_number}.")
            mag_id = (row.get("Name") or "").strip()
            comp_text = (row.get("Completeness") or "").strip()
            cont_text = (row.get("Contamination") or "").strip()
            completeness = None
            contamination = None
            reason = ""
            try:
                if not comp_text:
                    reason = "missing_completeness"
                elif not cont_text:
                    reason = "missing_contamination"
                else:
                    completeness = Decimal(comp_text)
                    contamination = Decimal(cont_text)
                    if (not completeness.is_finite() or not contamination.is_finite() or
                            completeness < 0 or completeness > 100 or
                            contamination < 0 or contamination > 100):
                        reason = "invalid_quality_values"
            except InvalidOperation:
                reason = "invalid_quality_values"

            if not reason:
                if completeness < min_completeness:
                    reason = "below_min_completeness"
                elif contamination > max_contamination:
                    reason = "above_max_contamination"
                else:
                    reason = "retained"

            source_path = os.path.join(input_dir, mag_id)
            if not source_path.endswith(".fa"):
                source_path += ".fa"
            retained = reason == "retained" and os.path.isfile(source_path)
            if reason == "retained" and not retained:
                reason = "missing_mag_file"
            output_path = os.path.join(output_dir, os.path.basename(source_path)) if retained else ""
            records.append({
                "mag_id": mag_id,
                "completeness": comp_text,
                "contamination": cont_text,
                "min_completeness": min_text,
                "max_contamination": max_text,
                "retained": "true" if retained else "false",
                "reason": reason,
                "source_path": source_path,
                "output_path": output_path,
            })
except (OSError, csv.Error, ValueError) as error:
    raise SystemExit(f"Invalid CheckM2 quality report: {error}")

if not records:
    raise SystemExit("Invalid CheckM2 quality report: no data rows.")

os.makedirs(output_dir, exist_ok=True)
retained_count = 0
for record in records:
    if record["retained"] == "true":
        shutil.copy2(record["source_path"], record["output_path"])
        retained_count += 1
    elif record["reason"] in ("missing_completeness", "missing_contamination", "invalid_quality_values", "missing_mag_file"):
        logging.warning("%s excluded: %s", record["mag_id"], record["reason"])

with open(manifest_path, "w", newline="", encoding="utf-8") as stream:
    writer = csv.DictWriter(stream, fieldnames=(
        "mag_id", "completeness", "contamination", "min_completeness",
        "max_contamination", "retained", "reason", "source_path", "output_path",
    ), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
print(retained_count)
PY_MAG_FILTER
    )"; then
        log_error "[Step 09] MAG filtering failed because the CheckM2 report structure or output operation is invalid."
        exit 1
    fi

    if [[ "${retained_count}" -eq 0 ]]; then
        log_error "[Step 09] Zero MAGs were retained (completeness >= ${MIN_COMPLETENESS}%, contamination <= ${MAX_CONTAMINATION}%). No successful filter checkpoint will be written."
        exit 1
    else
        log_info "[Step 09] ${retained_count} MAG(s) retained. Manifest: ${MAG_FILTER_MANIFEST}"
    fi

    HQ_BINS_DIR="${MAGS_DIR}"
    mark_done "09_filter_mags"
}

# ── Step 10: GTDB-Tk Taxonomy ─────────────────────────────────────────────────
step_10_gtdbtk() {
    if [[ "${RUN_GTDBTK}" != true ]]; then
        log_info "[SKIP] GTDB-Tk stage disabled."
        return 0
    fi
    log_step "10" "Taxonomy — GTDB-Tk classify_wf"

    if is_done "10_gtdbtk"; then
        log_info "[Step 10] Checkpoint found — skipping GTDB-Tk."
        return 0
    fi

    if [[ -z "${HQ_BINS_DIR}" || ! -d "${HQ_BINS_DIR}" ]]; then
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Step 10] Dry-run: GTDB-Tk is deferred until selected MAGs are available."
            return 0
        fi
        log_error "[Step 10] Selected MAG directory not found: ${HQ_BINS_DIR}"
        exit 1
    fi

    # Count MAGs
    local mag_count
    mag_count=$(find "${HQ_BINS_DIR}" -name '*.fa' 2>/dev/null | wc -l)
    if [[ "${mag_count}" -eq 0 ]]; then
        log_warn "[Step 10] No MAGs found in ${HQ_BINS_DIR} — skipping GTDB-Tk."
        return 0
    fi
    log_info "[Step 10] Running GTDB-Tk on ${mag_count} MAG(s)."

    mkdir -p "${GTDBTK_DIR}/tmp"

    local gtdbtk_script="${TMPSCRIPTS_DIR}/step_10_gtdbtk.sh"
    cat > "${gtdbtk_script}" <<GTDBTK_SCRIPT
#!/usr/bin/env bash
set -euo pipefail
export GTDBTK_DATA_PATH="${GTDBTK_DATA_PATH}"
gtdbtk classify_wf \\
    --genome_dir "${HQ_BINS_DIR}" \\
    --out_dir    "${GTDBTK_DIR}" \\
    --extension  fa \\
    --tmpdir     "${GTDBTK_DIR}/tmp" \\
    --cpus       "${THREADS}" \\
    --pplacer_cpus 1
GTDBTK_SCRIPT

    chmod +x "${gtdbtk_script}"
    run_cmd_with_tee "${LOGS_DIR}/step_10_gtdbtk.log" -- \
        run_mamba_file "10" "${ENV_GTDBTK}" "${gtdbtk_script}"

    mark_done "10_gtdbtk"
}

# ── Step 11: CoverM Abundance ─────────────────────────────────────────────────
step_11_coverm() {
    if [[ "${RUN_COVERM}" != true ]]; then
        log_info "[SKIP] CoverM stage disabled."
        return 0
    fi
    log_step "11" "Abundance — CoverM genome"

    if is_done "11_coverm"; then
        log_info "[Step 11] Checkpoint found — skipping CoverM."
        return 0
    fi

    if [[ -z "${HQ_BINS_DIR}" || ! -d "${HQ_BINS_DIR}" ]]; then
        if [[ "${DRY_RUN}" == true ]]; then
            log_info "[Step 11] Dry-run: CoverM is deferred until selected MAGs are available."
            return 0
        fi
        log_error "[Step 11] Selected MAG directory not found: ${HQ_BINS_DIR}"
        exit 1
    fi

    # Count MAGs
    local mag_count
    mag_count=$(find "${HQ_BINS_DIR}" -name '*.fa' 2>/dev/null | wc -l)
    if [[ "${mag_count}" -eq 0 ]]; then
        log_warn "[Step 11] No MAGs found in ${HQ_BINS_DIR} — skipping CoverM."
        return 0
    fi
    log_info "[Step 11] Running CoverM on ${mag_count} MAG(s)."

    mkdir -p "${ABUNDANCE_DIR}"

    local -a r1_sources=("${ACTIVE_R1_FILES[@]}")
    local -a r2_sources=("${ACTIVE_R2_FILES[@]}")

    if [[ ${#r1_sources[@]} -eq 0 ]]; then
        log_error "[Step 11] No read files available for CoverM."
        exit 1
    fi

    for i in "${!r1_sources[@]}"; do
        local r1="${r1_sources[$i]}"
        local r2="${r2_sources[$i]}"
        local base
        base=$(basename "${r1}" "${READ_SUFFIX_R1}")
        local out_tsv="${ABUNDANCE_DIR}/abundance_${base}.tsv"
        local coverm_log="${LOGS_DIR}/step_11_coverm_${base}.log"

        # Build optional flags
        local -a methods_args=()
        local -a min_cov_args=()
        if [[ -n "${COVERM_METHODS}" ]]; then
            methods_args=(--methods "${COVERM_METHODS}")
        fi
        if [[ -n "${COVERM_MIN_COVERED_FRACTION}" ]]; then
            min_cov_args=(--min-covered-fraction "${COVERM_MIN_COVERED_FRACTION}")
        fi

        log_info "[Step 11] Running CoverM for sample: ${base}"
        run_cmd_with_tee "${coverm_log}" -- \
            run_tool "11" "${SIF_COVERM}" "${SIF_COVERM_URI}" coverm genome \
                --read1 "${r1}" \
                --read2 "${r2}" \
                --genome-fasta-directory "${HQ_BINS_DIR}" \
                --genome-fasta-extension fa \
                --threads "${THREADS}" \
                "${methods_args[@]}" \
                "${min_cov_args[@]}" \
                -o "${out_tsv}"
    done

    mark_done "11_coverm"
}

check_legacy_summary_checkpoint() {
    if [[ -f "${CHECKPOINT_DIR}/12_summary.done" || -f "${CHECKPOINT_DIR}/12_summary.config" ]]; then
        log_info "[Migration] Legacy monolithic 12_summary checkpoint detected. Marking as legacy; new summaries (12a_taxonomy_summary, 12b_mag_summary, 12c_run_overview) will be built independently without reusing the legacy checkpoint."
        if [[ "${PLAN_MODE:-false}" != true && "${DRY_RUN:-false}" != true ]]; then
            touch "${CHECKPOINT_DIR}/12_summary.legacy" 2>/dev/null || true
        fi
    fi
}

# ── Step 12a: Taxonomy Summary ────────────────────────────────────────────────
step_12a_taxonomy_summary() {
    if [[ "${RUN_SUMMARY}" != true || "${RUN_TAXONOMY_SUMMARY}" != true ]]; then
        log_info "[SKIP] Taxonomy summary disabled."
        return 0
    fi
    if [[ "${RUN_KRAKEN2}" != true ]]; then
        log_info "[SKIP] Taxonomy summary not-applicable (Kraken2 disabled)."
        return 0
    fi
    log_step "12a" "Summary — Read-based taxonomy summary (Kraken2/Bracken)"

    if is_done "12a_taxonomy_summary"; then
        log_info "[Step 12a] Checkpoint found — skipping taxonomy summary."
        return 0
    fi

    mkdir -p "${SUMMARY_DIR}"
    local -a cmd=(
        python3 -B "${SUMMARY_GENERATOR}" taxonomy
        --outdir "${SUMMARY_DIR}"
        --pipeline-version "${PIPELINE_VERSION}"
        --sample-manifest "${SAMPLE_MANIFEST_ACTIVE:-${FASTP_CLEAN_SAMPLE_MANIFEST:-${RAW_SAMPLE_MANIFEST}}}"
        --kraken2-dir "${KRAKEN2_DIR}"
        --kraken2-enabled
        --bracken-level "${BRACKEN_TAX_LEVEL:-S}"
    )
    if [[ "${RUN_BRACKEN:-true}" == true ]]; then
        cmd+=(--bracken-enabled)
    fi
    if [[ "${DRY_RUN}" == true ]]; then
        cmd+=(--dry-run)
        "${cmd[@]}" || true
        return 0
    fi

    local exit_code=0
    local had_errexit=0
    [[ $- == *e* ]] && had_errexit=1
    set +e
    "${cmd[@]}"
    exit_code=$?
    (( had_errexit )) && set -e

    if [[ "${exit_code}" -eq 0 ]]; then
        mark_done "12a_taxonomy_summary"
    elif [[ "${exit_code}" -eq 4 ]]; then
        log_info "[Step 12a] Taxonomy summary determined as not-applicable."
    else
        log_error "[Step 12a] Failed to generate taxonomy summary (exit code ${exit_code})."
        return "${exit_code}"
    fi
}

# ── Step 12b: MAG Summary ─────────────────────────────────────────────────────
step_12b_mag_summary() {
    if [[ "${RUN_SUMMARY}" != true || "${RUN_MAG_SUMMARY}" != true ]]; then
        log_info "[SKIP] MAG summary disabled."
        return 0
    fi
    if [[ "${RUN_CHECKM2}" != true && "${RUN_MAG_FILTERING}" != true && \
          "${RUN_GTDBTK}" != true && "${RUN_COVERM}" != true ]]; then
        log_info "[SKIP] MAG summary not-applicable (no MAG stages active)."
        return 0
    fi
    log_step "12b" "Summary — MAG quality, taxonomy, and abundance summary"

    if is_done "12b_mag_summary"; then
        log_info "[Step 12b] Checkpoint found — skipping MAG summary."
        return 0
    fi

    mkdir -p "${SUMMARY_DIR}"
    local -a cmd=(
        python3 -B "${SUMMARY_GENERATOR}" mag
        --outdir "${SUMMARY_DIR}"
        --pipeline-version "${PIPELINE_VERSION}"
        --bins-dir "${HQ_BINS_DIR:-${MAGS_DIR}}"
        --min-completeness "${MIN_COMPLETENESS}"
        --max-contamination "${MAX_CONTAMINATION}"
    )
    if [[ "${RUN_CHECKM2}" == true ]]; then
        cmd+=(--checkm2-enabled --checkm2-report "${CHECKM2_DIR}/quality_report.tsv")
    fi
    if [[ "${RUN_MAG_FILTERING}" == true ]]; then
        cmd+=(--filtering-enabled --filter-manifest "${MAG_FILTER_MANIFEST}")
    fi
    if [[ "${RUN_GTDBTK}" == true ]]; then
        cmd+=(--gtdbtk-enabled --gtdbtk-dir "${GTDBTK_DIR}")
    fi
    if [[ "${RUN_COVERM}" == true ]]; then
        cmd+=(
            --coverm-enabled
            --coverm-dir "${ABUNDANCE_DIR}"
            --sample-manifest "${SAMPLE_MANIFEST_ACTIVE:-${FASTP_CLEAN_SAMPLE_MANIFEST:-${RAW_SAMPLE_MANIFEST}}}"
            --coverm-methods "${COVERM_METHODS:-relative_abundance}"
        )
    fi
    if [[ "${DRY_RUN}" == true ]]; then
        cmd+=(--dry-run)
        "${cmd[@]}" || true
        return 0
    fi

    local exit_code=0
    local had_errexit=0
    [[ $- == *e* ]] && had_errexit=1
    set +e
    "${cmd[@]}"
    exit_code=$?
    (( had_errexit )) && set -e

    if [[ "${exit_code}" -eq 0 ]]; then
        mark_done "12b_mag_summary"
    elif [[ "${exit_code}" -eq 4 ]]; then
        log_info "[Step 12b] MAG summary determined as not-applicable."
    else
        log_error "[Step 12b] Failed to generate MAG summary (exit code ${exit_code})."
        return "${exit_code}"
    fi
}

# ── Step 12c: Run Overview ────────────────────────────────────────────────────
step_12c_run_overview() {
    if [[ "${RUN_SUMMARY}" != true || "${RUN_RUN_OVERVIEW}" != true ]]; then
        log_info "[SKIP] Run overview disabled."
        return 0
    fi
    log_step "12c" "Summary — Pipeline run overview and execution metrics"

    if is_done "12c_run_overview"; then
        log_info "[Step 12c] Checkpoint found — skipping run overview."
        return 0
    fi

    mkdir -p "${SUMMARY_DIR}"
    local tax_stat="not-applicable"
    local mag_stat="not-applicable"
    local _sum_check_dir="${_F09B_FINAL_SUMMARY_DIR:-${SUMMARY_DIR}}"
    [[ -s "${_sum_check_dir}/taxonomy_summary.tsv" ]] && tax_stat="available"
    [[ -s "${_sum_check_dir}/mag_summary.tsv" ]] && mag_stat="available"

    local -a cmd=(
        python3 -B "${SUMMARY_GENERATOR}" overview
        --outdir "${SUMMARY_DIR}"
        --pipeline-outdir "${OUTDIR}"
        --pipeline-version "${PIPELINE_VERSION}"
        --run-id "${RUN_ID}"
        --profile "${REQUESTED_PROFILE:-custom}"
        --execution-mode "${EXEC_MODE}"
        --resume-plan "${OUTDIR}/resume_plan.tsv"
        --run-status "${OUTDIR}/run_status.tsv"
        --run-manifest "${RUN_MANIFEST_FILE:-${LOGS_DIR}/run_manifest.tsv}"
        --stage-status "${STAGE_STATUS_FILE:-${LOGS_DIR}/stage_status.tsv}"
        --sample-manifest "${SAMPLE_MANIFEST_ACTIVE:-${FASTP_CLEAN_SAMPLE_MANIFEST:-${RAW_SAMPLE_MANIFEST}}}"
        --reads-source "${ACTIVE_READS_SOURCE:-raw}"
        --assembly-path "${CONTIGS:-}"
        --assembly-source "$([[ -n "${ASSEMBLY_IN}" ]] && echo external || echo megahit)"
        --bins-source-requested "${BINS_SOURCE:-}"
        --bins-source-resolved "${BINS_SOURCE_RESOLVED:-}"
        --external-bins-fingerprint "${EXTERNAL_BINS_FINGERPRINT:-}"
        --threads "${THREADS}"
        --min-completeness "${MIN_COMPLETENESS}"
        --max-contamination "${MAX_CONTAMINATION}"
        --comebin-device "${COMEBIN_DEVICE:-cpu}"
        --enabled-stages "${STAGE_IDS[*]}"
        --refinement-mode "${REFINEMENT_MODE:-auto}"
        --reassembly-enabled "${RUN_REASSEMBLY}"
        --checkpoint-dir "${CHECKPOINT_DIR}"
        --taxonomy-summary-status "${tax_stat}"
        --mag-summary-status "${mag_stat}"
        --software-inventory "${LOGS_DIR}/software_versions.tsv"
        --database-inventory "${LOGS_DIR}/database_versions.tsv"
        --log-reference "${LOGS_DIR}"
        --final-status "completed"
    )
    if [[ "${DRY_RUN}" == true ]]; then
        cmd+=(--dry-run)
        "${cmd[@]}" || true
        return 0
    fi

    local exit_code=0
    local had_errexit=0
    [[ $- == *e* ]] && had_errexit=1
    set +e
    "${cmd[@]}"
    exit_code=$?
    (( had_errexit )) && set -e

    if [[ "${exit_code}" -eq 0 ]]; then
        mark_done "12c_run_overview"
    else
        log_error "[Step 12c] Failed to generate run overview (exit code ${exit_code})."
        return "${exit_code}"
    fi
}

###############################################################################
#  MAIN                                                                        #
###############################################################################

main() {
    verify_effective_configuration_frozen || exit $?
    validate_stage_registry_and_graph || exit 3
    resolve_execution_range || exit 2

    if [[ "${PLAN_MODE}" == true ]]; then
        resolve_binning_configuration || exit 2
        resolve_coverage_inputs >/dev/null 2>&1 || true
        calculate_stage_needs
        validate_percentage_threshold MIN_COMPLETENESS "${MIN_COMPLETENESS}" || exit 2
        validate_percentage_threshold MAX_CONTAMINATION "${MAX_CONTAMINATION}" || exit 2
        if [[ -n "${RAW_READS_DIR}" && -n "${CLEAN_READS_DIR}" ]]; then
            echo "[ERROR] --reads-dir and --clean-reads-dir are mutually exclusive." >&2
            exit 2
        fi

        collect_execution_plan || exit $?

        local tmp_plan
        tmp_plan="$(mktemp "${TMPDIR:-/tmp}/metanexus_plan.XXXXXX.json")"
        if ! serialize_execution_plan_json > "${tmp_plan}"; then
            rm -f "${tmp_plan}"
            echo "[ERROR] Failed to serialize execution plan to JSON." >&2
            exit 3
        fi

        local render_rc=0
        PYTHONDONTWRITEBYTECODE=1 python3 -B "${PIPELINE_SCRIPTS_DIR}/execution_plan.py" render \
            --format "${PLAN_FORMAT}" \
            --details "${PLAN_DETAILS}" \
            --input "${tmp_plan}" || render_rc=$?

        if (( render_rc != 0 )); then
            rm -f "${tmp_plan}"
            exit "${render_rc}"
        fi

        local is_exec_rc=0
        PYTHONDONTWRITEBYTECODE=1 python3 -B "${PIPELINE_SCRIPTS_DIR}/execution_plan.py" is-executable \
            --input "${tmp_plan}" || is_exec_rc=$?

        rm -f "${tmp_plan}"

        if [[ "${STRICT_PLAN}" == true ]]; then
            if (( is_exec_rc != 0 )); then
                exit 1
            fi
        fi
        exit 0
    fi

    resolve_binning_configuration || exit 2
    MAG_FILTERING_APPLICABLE=false
    if [[ "${RUN_MAG_FILTERING}" == true ]] && stage_in_scope 09_filter_mags; then
        MAG_FILTERING_APPLICABLE=true
    fi
    # Auto-detect / validate compute resources before printing the banner
    detect_resources

    # Print run configuration banner
    echo -e "\n${CYAN}${BOLD}╔══════════════════════════════════════════════════════════════╗${NC}"
    echo -e "${CYAN}${BOLD}║              METANEXUS — PIPELINE CONFIGURATION              ║${NC}"
    echo -e "${CYAN}${BOLD}╠══════════════════════════════════════════════════════════════╣${NC}"
    echo -e "${CYAN}${BOLD}║${NC}  Pipeline               : ${PIPELINE_NAME} v${PIPELINE_VERSION} (${PIPELINE_RELEASE_STATUS})"
    echo -e "${CYAN}${BOLD}║${NC}  PROFILE requested/result: ${REQUESTED_PROFILE} / ${RESULTING_PROFILE}"
    echo -e "${CYAN}${BOLD}║${NC}  READS_DIR (raw)        : ${READS_DIR:-<unset>}"
    echo -e "${CYAN}${BOLD}║${NC}  CLEAN_READS_DIR        : ${CLEAN_READS_DIR:-<unset>}"
    echo -e "${CYAN}${BOLD}║${NC}  ACTIVE_READS_SOURCE    : ${ACTIVE_READS_SOURCE:-<resolved in preflight>}"
    echo -e "${CYAN}${BOLD}║${NC}  OUTDIR                 : ${OUTDIR}"
    echo -e "${CYAN}${BOLD}║${NC}  EXTERNAL ASSEMBLY      : ${ASSEMBLY_IN:-<none>}"
    echo -e "${CYAN}${BOLD}║${NC}  THREADS                : ${THREADS} (de ${_PHYS_CORES} disponibles)"
    echo -e "${CYAN}${BOLD}║${NC}  MEMORY (GB)            : ${MEMORY} GB (de ${_PHYS_MEM_GB} GB disponibles)"
    echo -e "${CYAN}${BOLD}║${NC}  CPU_RESERVE            : ${CPU_RESERVE} cores"
    echo -e "${CYAN}${BOLD}║${NC}  MEM_FRACTION           : ${MEM_FRACTION}%"
    echo -e "${CYAN}${BOLD}║${NC}  EXEC_MODE              : ${EXEC_MODE}"
    echo -e "${CYAN}${BOLD}║${NC}  SIF_DIR                : ${SIF_DIR}"
    echo -e "${CYAN}${BOLD}║${NC}  MIN_CONTIG_LEN         : ${MIN_CONTIG_LEN} bp"
    echo -e "${CYAN}${BOLD}║${NC}  KRAKEN2_DB             : ${KRAKEN2_DB}"
    echo -e "${CYAN}${BOLD}║${NC}  CHECKM2_DB             : ${CHECKM2_DB}"
    echo -e "${CYAN}${BOLD}║${NC}  GTDBTK_DATA_PATH       : ${GTDBTK_DATA_PATH}"
    echo -e "${CYAN}${BOLD}║${NC}  Minimum completeness   : ${MIN_COMPLETENESS}"
    echo -e "${CYAN}${BOLD}║${NC}  Maximum contamination  : ${MAX_CONTAMINATION}"
    echo -e "${CYAN}${BOLD}║${NC}  Thresholds used        : ${MAG_FILTERING_APPLICABLE}"
    if [[ "${MAG_FILTERING_APPLICABLE}" == true ]]; then
        echo -e "${CYAN}${BOLD}║${NC}  Retention rule         : completeness >= ${MIN_COMPLETENESS} AND contamination <= ${MAX_CONTAMINATION}"
    fi
    echo -e "${CYAN}${BOLD}║${NC}  RUN_FASTP              : ${RUN_FASTP}"
    echo -e "${CYAN}${BOLD}║${NC}  RUN_MEGAHIT            : ${RUN_MEGAHIT}"
    echo -e "${CYAN}${BOLD}║${NC}  RUN_KRAKEN2            : ${RUN_KRAKEN2}"
    echo -e "${CYAN}${BOLD}║${NC}  RUN_REASSEMBLY         : ${RUN_REASSEMBLY}"
    echo -e "${CYAN}${BOLD}║${NC}  RUN_GTDBTK             : ${RUN_GTDBTK}"
    echo -e "${CYAN}${BOLD}║${NC}  RUN_MAPPING            : ${RUN_MAPPING}"
    echo -e "${CYAN}${BOLD}║${NC}  RUN_BINNING            : ${RUN_BINNING}"
    echo -e "${CYAN}${BOLD}║${NC}  SELECTED_BINNERS       : ${SELECTED_BINNERS_CANONICAL:-${SELECTED_BINNERS:-<none>}}"
    echo -e "${CYAN}${BOLD}║${NC}  REFINEMENT_MODE        : ${REFINEMENT_MODE}"
    echo -e "${CYAN}${BOLD}║${NC}  REFINEMENT_EFFECTIVE   : ${RUN_REFINEMENT_EFFECTIVE}"
    echo -e "${CYAN}${BOLD}║${NC}  BINS_SOURCE requested  : ${BINS_SOURCE}"
    echo -e "${CYAN}${BOLD}║${NC}  BINS_SOURCE resolved   : ${BINS_SOURCE_RESOLVED:-<none>}"
    echo -e "${CYAN}${BOLD}║${NC}  BINS_FOR_QC            : ${BINS_FOR_QC:-<none>}"
    echo -e "${CYAN}${BOLD}║${NC}  BINS_FOR_REASSEMBLY    : ${BINS_FOR_REASSEMBLY:-<none>}"
    echo -e "${CYAN}${BOLD}║${NC}  RUN_CHECKM2            : ${RUN_CHECKM2}"
    echo -e "${CYAN}${BOLD}║${NC}  RUN_MAG_FILTERING      : ${RUN_MAG_FILTERING}"
    echo -e "${CYAN}${BOLD}║${NC}  RUN_COVERM             : ${RUN_COVERM}"
    echo -e "${CYAN}${BOLD}║${NC}  RUN_SUMMARY            : ${RUN_SUMMARY}"
    echo -e "${CYAN}${BOLD}║${NC}  START_FROM             : ${START_FROM:-<none>}"
    echo -e "${CYAN}${BOLD}║${NC}  STOP_AFTER             : ${STOP_AFTER:-<none>}"
    echo -e "${CYAN}${BOLD}║${NC}  DRY_RUN                : ${DRY_RUN}"
    echo -e "${CYAN}${BOLD}║${NC}  FORCE_RERUN            : ${FORCE_RERUN}"
    echo -e "${CYAN}${BOLD}║${NC}  RESUME_CONTROL         : ${RESUME_CONTROL}"
    echo -e "${CYAN}${BOLD}║${NC}  TMPDIR_CLI             : ${PIPELINE_TMPDIR_CLI:-<unset>}"
    echo -e "${CYAN}${BOLD}║${NC}  KEEP_TEMPORARY         : ${KEEP_TEMPORARY}"
    if [[ "${DRY_RUN}" == true ]]; then
        echo -e "${CYAN}${BOLD}║${NC}  Error history          : would write on failure"
        echo -e "${CYAN}${BOLD}║${NC}  Last error report      : would write on failure"
        echo -e "${CYAN}${BOLD}║${NC}  Checkpoint state       : would track in normal execution"
        echo -e "${CYAN}${BOLD}║${NC}  Disk report            : would write"
    else
        echo -e "${CYAN}${BOLD}║${NC}  Error history          : ${LOGS_DIR}/errors.tsv"
        echo -e "${CYAN}${BOLD}║${NC}  Last error report      : ${LOGS_DIR}/last_error.json"
        echo -e "${CYAN}${BOLD}║${NC}  Checkpoint state       : ${LOGS_DIR}/checkpoint_state/${RUN_ID}.tsv"
        echo -e "${CYAN}${BOLD}║${NC}  Disk report            : pending"
        echo -e "${CYAN}${BOLD}║${NC}  Error log tail         : 20 lines"
        echo -e "${CYAN}${BOLD}║${NC}  Error schema           : 1"
    fi
    echo -e "${CYAN}${BOLD}╚══════════════════════════════════════════════════════════════╝${NC}\n"

    # Pre-flight check
    if [[ "${PLAN_MODE:-false}" != true && "${DRY_RUN:-false}" != true && -e "${OUTDIR}" ]]; then
        if ! _acquire_pipeline_run_lock "${OUTDIR}"; then
            _PIPELINE_RUN_LOCK_CONTENTION=true
            PIPELINE_TERMINATION_RECORDED=true
            exit 1
        fi
    fi
    preflight_check
    if [[ "${PLAN_MODE:-false}" != true && "${DRY_RUN:-false}" != true ]]; then
        if ! _publish_pipeline_run_lock_ownership; then
            PIPELINE_TERMINATION_RECORDED=true
            exit 1
        fi
    fi
    build_inventory_rows
    if [[ "${DRY_RUN}" != true ]]; then
        local _ext_bins_consumer=""
        if [[ -n "${BINS_DIR_INPUT}" ]] && \
           _resolve_external_bins_direct_consumer _ext_bins_consumer && \
           stage_action_will_execute "${_ext_bins_consumer}"; then
            _check_external_bins_outdir_cycle "${BINS_DIR_INPUT}" || { PIPELINE_TERMINATION_RECORDED=true; exit 1; }
        fi
        mkdir -p "${OUTDIR}" "${LOGS_DIR}" "${TMPSCRIPTS_DIR}" "${CHECKPOINT_DIR}"
        if [[ -n "${_ext_bins_consumer}" ]] && stage_action_will_execute "${_ext_bins_consumer}"; then
            if true; then
                local _prep_rc=0
                if prepare_external_bins_cache "${BINS_DIR_INPUT}" "${_ext_bins_consumer}"; then
                    _prep_rc=0
                else
                    _prep_rc=$?
                fi
                if (( _prep_rc != 0 )); then
                    PIPELINE_TERMINATION_RECORDED=true
                    (( _prep_rc == 3 )) && exit 3
                    exit 1
                fi
            fi
        fi
        persist_active_reads_manifest
        persist_external_bam_manifest
    fi
    publish_inventory_generation
    apply_restart_cleanup

    if [[ "${DRY_RUN}" == true ]]; then
        local planned_id planned_action display internal_number
        for planned_id in "${STAGE_IDS[@]}"; do
            if stage_is_active "${planned_id}"; then
                planned_action="${STAGE_ACTION[$planned_id]}"
                display="$(get_stage_display_name "${planned_id}")"
                case "${planned_id}" in
                    01_fastp) internal_number=01 ;;
                    03_kraken2) internal_number=03 ;;
                    02_megahit) internal_number=02 ;;
                    04_mapping) internal_number=04 ;;
                    05a_vamb) internal_number=05a ;;
                    05b_metabinner) internal_number=05b ;;
                    05c_comebin) internal_number=05c ;;
                    06_refinement) internal_number=06 ;;
                    07_reassembly) internal_number=07 ;;
                    08_checkm2) internal_number=08 ;;
                    09_filter_mags) internal_number=09 ;;
                    10_gtdbtk) internal_number=10 ;;
                    11_coverm) internal_number=11 ;;
                    12a_taxonomy_summary) internal_number=12a ;;
                    12b_mag_summary) internal_number=12b ;;
                    12c_run_overview) internal_number=12c ;;
                esac
                log_step "${internal_number}" "[${planned_action}] ${display}"
                if [[ "${planned_action}" == run || "${planned_action}" == force ]]; then
                    log_info "[DRY-RUN] Would remove checkpoint and manifest for ${planned_id} immediately before execution."
                    clean_stage_outputs "${planned_id}"
                fi
            fi
            if stop_after_reached "${planned_id}"; then
                log_info "Stopping successfully after ${planned_id}."
                break
            fi
        done
        log_info "[DRY-RUN] No stage commands will execute and no result, checkpoint, plan, or status files will be changed."
        return 0
    fi

    # Execute all steps in topological registry order
    local stage_id stage_fn
    for stage_id in "${STAGE_IDS[@]}"; do
        stage_fn="${STAGE_REG_FUNC[$stage_id]}"
        run_stage "${stage_id}" "${stage_fn}"
        if stop_after_reached "${stage_id}"; then
            log_info "Stopping successfully after ${stage_id}."
            break
        fi
    done

    # Print final summary
    if [[ -n "${STOP_AFTER}" ]]; then
        echo -e "\n${GREEN}${BOLD}PIPELINE STOPPED SUCCESSFULLY AFTER ${STOP_AFTER} 🎉${NC}"
    else
        echo -e "\n${GREEN}${BOLD}PIPELINE COMPLETE 🎉${NC}"
    fi
    echo "Output root    : ${OUTDIR}"
    echo "Assembly       : ${CONTIGS}"
    echo "Mapped samples : ${#SORTED_BAMS[@]}"
    echo "Vamb bins      : $(find "${VAMB_FINAL_BINS_DIR}" -maxdepth 1 -name '*.fa' 2>/dev/null | wc -l)"
    echo "MetaBinner bins: $(find "${METABINNER_FINAL_BINS_DIR}" -maxdepth 1 -name '*.fa' 2>/dev/null | wc -l)"
    echo "COMEBin bins   : $(find "${COMEBIN_FINAL_BINS_DIR}" -maxdepth 1 -name '*.fa' 2>/dev/null | wc -l)"
    echo "Refined bins   : $(find "${REFINEMENT_DIR}" -name '*.fa' 2>/dev/null | wc -l)"
    echo "Retained MAGs  : $(find "${MAGS_DIR}" -maxdepth 1 -name '*.fa' 2>/dev/null | wc -l)"
    
    local tax_status="not-applicable" mag_status="not-applicable" ov_status="pending"
    local tax_path="not-applicable" mag_path="not-applicable" ov_path="not-applicable"

    if [[ -s "${SUMMARY_DIR}/taxonomy_summary.tsv" ]]; then
        tax_status="available"
        tax_path="${SUMMARY_DIR}/taxonomy_summary.tsv"
    elif [[ "${STAGE_STATE[12a_taxonomy_summary]:-}" == "not-applicable" || "${RUN_TAXONOMY_SUMMARY}" != true || "${RUN_SUMMARY}" != true ]]; then
        tax_status="not-applicable"
        tax_path="not-applicable"
    elif [[ "${STAGE_FINAL_STATUS[12a_taxonomy_summary]:-}" == "failed" ]]; then
        tax_status="failed"
        tax_path="not-applicable"
    else
        tax_status="pending"
        tax_path="not-applicable"
    fi

    if [[ -s "${SUMMARY_DIR}/mag_summary.tsv" ]]; then
        mag_status="available"
        mag_path="${SUMMARY_DIR}/mag_summary.tsv"
    elif [[ "${STAGE_STATE[12b_mag_summary]:-}" == "not-applicable" || "${RUN_MAG_SUMMARY}" != true || "${RUN_SUMMARY}" != true ]]; then
        mag_status="not-applicable"
        mag_path="not-applicable"
    elif [[ "${STAGE_FINAL_STATUS[12b_mag_summary]:-}" == "failed" ]]; then
        mag_status="failed"
        mag_path="not-applicable"
    else
        mag_status="pending"
        mag_path="not-applicable"
    fi

    if [[ -s "${SUMMARY_DIR}/run_overview.tsv" ]]; then
        ov_status="available"
        ov_path="${SUMMARY_DIR}/run_overview.tsv"
    elif [[ "${STAGE_FINAL_STATUS[12c_run_overview]:-}" == "failed" ]]; then
        ov_status="failed"
        ov_path="${SUMMARY_DIR}/run_overview.tsv"
    else
        ov_status="pending"
        ov_path="${SUMMARY_DIR}/run_overview.tsv"
    fi

    echo "Taxonomy summary       : ${tax_status}"
    echo "MAG summary            : ${mag_status}"
    echo "Run overview           : ${ov_status}"
    echo "Taxonomy summary path  : ${tax_path}"
    echo "MAG summary path       : ${mag_path}"
    echo "Run overview path      : ${ov_path}"
    # Final disk space observations
    record_final_disk_observations

    local disk_sum_out
    disk_sum_out="$(get_latest_disk_status)"
    DISK_WARNING_COUNT="$(grep -E '^WARNING_COUNT=' <<< "${disk_sum_out}" | cut -d'=' -f2)"
    [[ -z "${DISK_WARNING_COUNT}" || ! "${DISK_WARNING_COUNT}" =~ ^[0-9]+$ ]] && DISK_WARNING_COUNT=0

    if [[ "${DRY_RUN}" != true && "${RUN_STATUS_INITIALIZED:-false}" == true ]]; then
        local total_end_mono
        total_end_mono="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")' 2>/dev/null || echo "0.0")"
        local total_wall="NA"
        if [[ -n "${PIPELINE_START_MONOTONIC:-}" ]]; then
            total_wall="$(python3 -c "print(f'{(float(\"${total_end_mono}\") - float(\"${PIPELINE_START_MONOTONIC}\")):.3f}')" 2>/dev/null || echo "NA")"
        fi
        local err_count=0
        if [[ -f "${LOGS_DIR}/errors.tsv" ]]; then
            err_count="$(awk 'NR>1 {count++} END {print count+0}' "${LOGS_DIR}/errors.tsv" 2>/dev/null || echo 0)"
        fi
        PYTHONDONTWRITEBYTECODE=1 python3 -B "${BENCHMARK_WRITER}" finalize-run \
            --run-manifest-path "${RUN_MANIFEST_FILE:-${LOGS_DIR}/run_manifest.tsv}" \
            --run-id "${RUN_ID}" \
            --final-status "success" \
            --exit-code 0 \
            --wall-time-seconds "${total_wall}" \
            --warning-count "${DISK_WARNING_COUNT}" \
            --error-count "${err_count}" \
            --taxonomy-summary-path "${SUMMARY_DIR}/taxonomy_summary.tsv" \
            --mag-summary-path "${SUMMARY_DIR}/mag_summary.tsv" \
            --run-overview-path "${SUMMARY_DIR}/run_overview.tsv" >/dev/null 2>&1 || true
    fi

    echo "Run manifest   : ${LOGS_DIR}/run_manifest.tsv"
    echo "Stage status   : ${LOGS_DIR}/stage_status.tsv"
    echo "Run status     : ${OUTDIR}/run_status.tsv"
    echo "Disk report    : ${DISK_SPACE_TSV}"
    echo "Logs           : ${LOGS_DIR}/"
    echo "Mamba scripts  : ${TMPSCRIPTS_DIR}/"
    echo "Error history  : ${LOGS_DIR}/errors.tsv"
    echo "Last error     : ${LOGS_DIR}/last_error.json"
    _release_pipeline_run_lock
}

if [[ "${BASH_SOURCE[0]}" == "${0}" ]]; then
    main "$@"
fi
