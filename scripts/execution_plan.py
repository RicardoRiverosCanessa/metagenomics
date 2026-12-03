#!/usr/bin/env python3
"""scripts/execution_plan.py - Canonical Execution Plan Validator, Summarizer, and Renderer.

MetaNexus 0.3.2 (development)
Adheres strictly to the execution plan contract:
- Validates schema, closed enums, types, and lists.
- Validates graph consistency and detects cycles (exits with code 3 on invariant violation).
- Calculates summary counts and executability.
- Renders deterministic JSON and plain-text outputs.
- DOES NOT decide stage applicability, actions, force, restart, compatibility, or invalidation.
"""

import argparse
import ast
import copy
import csv
import fnmatch
import gzip
import hashlib
import json
import math
import os
import re
import stat
import struct
import sys
import zlib
from typing import Any, Dict, FrozenSet, List, Optional, Sequence, Set, Tuple

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

SCHEMA_VERSION = "1"
PIPELINE_NAME = "MetaNexus"
PIPELINE_VERSION = "0.3.2"
PIPELINE_RELEASE_STATUS = "development"

STAGE_IDS: List[str] = [
    "01_fastp",
    "03_kraken2",
    "02_megahit",
    "04_mapping",
    "05a_vamb",
    "05b_metabinner",
    "05c_comebin",
    "06_refinement",
    "07_reassembly",
    "08_checkm2",
    "09_filter_mags",
    "10_gtdbtk",
    "11_coverm",
    "12a_taxonomy_summary",
    "12b_mag_summary",
    "12c_run_overview",
]

AUTHORITATIVE_STAGE_REGISTRY: List[Dict[str, Any]] = [
    {
        "stage_id": "01_fastp",
        "display_order": 1,
        "stage_name": "QC and trimming (fastp)",
        "public_alias": "fastp",
        "execution_function": "step_01_fastp",
        "enable_state_source": "RUN_FASTP",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": [],
        "alternative_input_sources": ["clean_reads_dir"],
        "required_product_kinds": ["clean_reads", "fastp_sample_manifest"],
        "runtime_requirement": "fastp",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "reads_dir",
    },
    {
        "stage_id": "03_kraken2",
        "display_order": 2,
        "stage_name": "Read taxonomy (Kraken2/Bracken)",
        "public_alias": "kraken2",
        "execution_function": "step_03_kraken2_bracken",
        "enable_state_source": "RUN_KRAKEN2",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["01_fastp"],
        "alternative_input_sources": ["clean_reads_dir", "reads_dir"],
        "required_product_kinds": ["kraken2_reports"],
        "runtime_requirement": "kraken2",
        "database_requirement": "kraken2_db",
        "checkpoint_support": True,
        "direct_external_input_kind": "clean_reads_dir",
    },
    {
        "stage_id": "02_megahit",
        "display_order": 3,
        "stage_name": "Co-assembly (MEGAHIT)",
        "public_alias": "megahit",
        "execution_function": "step_02_megahit",
        "enable_state_source": "RUN_MEGAHIT",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["01_fastp"],
        "alternative_input_sources": ["assembly_in", "clean_reads_dir", "reads_dir"],
        "required_product_kinds": ["contigs_fasta"],
        "runtime_requirement": "megahit",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "clean_reads_dir",
    },
    {
        "stage_id": "04_mapping",
        "display_order": 4,
        "stage_name": "Read mapping and depth (Bowtie2/Samtools/JGI)",
        "public_alias": "mapping",
        "execution_function": "step_04_mapping_depth",
        "enable_state_source": "RUN_MAPPING",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["01_fastp", "02_megahit"],
        "alternative_input_sources": ["bam_dir", "bam_manifest", "jgi_depth_file", "assembly_in", "clean_reads_dir"],
        "required_product_kinds": ["bam_files", "jgi_depth_tsv"],
        "runtime_requirement": "mapping",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "assembly_in",
    },
    {
        "stage_id": "05a_vamb",
        "display_order": 5,
        "stage_name": "Binning — VAMB",
        "public_alias": "vamb",
        "execution_function": "step_05a_vamb",
        "enable_state_source": "RUN_BINNING+BINNER_VAMB",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["02_megahit", "04_mapping"],
        "alternative_input_sources": ["assembly_in", "jgi_depth_file", "bam_dir", "bins_dir"],
        "required_product_kinds": ["vamb_bins"],
        "runtime_requirement": "vamb",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "jgi_depth_file",
    },
    {
        "stage_id": "05b_metabinner",
        "display_order": 6,
        "stage_name": "Binning — MetaBinner",
        "public_alias": "metabinner",
        "execution_function": "step_05b_metabinner",
        "enable_state_source": "RUN_BINNING+BINNER_METABINNER",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["02_megahit", "04_mapping"],
        "alternative_input_sources": ["assembly_in", "jgi_depth_file", "bam_dir", "bins_dir"],
        "required_product_kinds": ["metabinner_bins"],
        "runtime_requirement": "metabinner",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "jgi_depth_file",
    },
    {
        "stage_id": "05c_comebin",
        "display_order": 7,
        "stage_name": "Binning — COMEBin",
        "public_alias": "comebin",
        "execution_function": "step_05c_comebin",
        "enable_state_source": "RUN_BINNING+BINNER_COMEBIN",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["02_megahit", "04_mapping"],
        "alternative_input_sources": ["assembly_in", "bam_manifest", "bam_dir", "bins_dir"],
        "required_product_kinds": ["comebin_bins"],
        "runtime_requirement": "comebin",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "bam_manifest",
    },
    {
        "stage_id": "06_refinement",
        "display_order": 8,
        "stage_name": "Bin refinement (MetaWRAP)",
        "public_alias": "refinement",
        "execution_function": "step_06_bin_refinement",
        "enable_state_source": "RUN_BINNING+REFINEMENT_MODE",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["05a_vamb", "05b_metabinner", "05c_comebin"],
        "alternative_input_sources": ["bins_dir"],
        "required_product_kinds": ["refined_bins"],
        "runtime_requirement": "refinement",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "none",
    },
    {
        "stage_id": "07_reassembly",
        "display_order": 9,
        "stage_name": "Bin reassembly (MetaWRAP)",
        "public_alias": "reassembly",
        "execution_function": "step_07_reassembly",
        "enable_state_source": "RUN_REASSEMBLY",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["01_fastp", "06_refinement"],
        "alternative_input_sources": ["bins_dir", "clean_reads_dir"],
        "required_product_kinds": ["reassembled_bins"],
        "runtime_requirement": "reassembly",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "bins_dir",
    },
    {
        "stage_id": "08_checkm2",
        "display_order": 10,
        "stage_name": "Bin quality assessment (CheckM2)",
        "public_alias": "checkm2",
        "execution_function": "step_08_checkm2",
        "enable_state_source": "RUN_CHECKM2",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["07_reassembly"],
        "alternative_input_sources": ["bins_dir"],
        "required_product_kinds": ["checkm2_quality_report"],
        "runtime_requirement": "checkm2",
        "database_requirement": "checkm2_db",
        "checkpoint_support": True,
        "direct_external_input_kind": "bins_dir",
    },
    {
        "stage_id": "09_filter_mags",
        "display_order": 11,
        "stage_name": "MAG quality filtering",
        "public_alias": "mag-filtering",
        "execution_function": "step_09_filter_mags",
        "enable_state_source": "RUN_MAG_FILTERING",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["08_checkm2"],
        "alternative_input_sources": [],
        "required_product_kinds": ["filtered_mags", "mag_filter_manifest"],
        "runtime_requirement": "python",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "none",
    },
    {
        "stage_id": "10_gtdbtk",
        "display_order": 12,
        "stage_name": "MAG taxonomy (GTDB-Tk)",
        "public_alias": "gtdbtk",
        "execution_function": "step_10_gtdbtk",
        "enable_state_source": "RUN_GTDBTK",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["09_filter_mags"],
        "alternative_input_sources": [],
        "required_product_kinds": ["gtdbtk_summary"],
        "runtime_requirement": "gtdbtk",
        "database_requirement": "gtdbtk_db",
        "checkpoint_support": True,
        "direct_external_input_kind": "none",
    },
    {
        "stage_id": "11_coverm",
        "display_order": 13,
        "stage_name": "MAG relative abundance (CoverM)",
        "public_alias": "coverm",
        "execution_function": "step_11_coverm",
        "enable_state_source": "RUN_COVERM",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["01_fastp", "09_filter_mags"],
        "alternative_input_sources": ["clean_reads_dir"],
        "required_product_kinds": ["coverm_abundance_tsv"],
        "runtime_requirement": "coverm",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "clean_reads_dir",
    },
    {
        "stage_id": "12a_taxonomy_summary",
        "display_order": 14,
        "stage_name": "Read-based taxonomy summary",
        "public_alias": "taxonomy-summary",
        "execution_function": "step_12a_taxonomy_summary",
        "enable_state_source": "RUN_SUMMARY+RUN_TAXONOMY_SUMMARY",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["03_kraken2"],
        "alternative_input_sources": [],
        "required_product_kinds": ["taxonomy_summary_tsv"],
        "runtime_requirement": "python",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "none",
    },
    {
        "stage_id": "12b_mag_summary",
        "display_order": 15,
        "stage_name": "MAG quality, taxonomy, and abundance summary",
        "public_alias": "mag-summary",
        "execution_function": "step_12b_mag_summary",
        "enable_state_source": "RUN_SUMMARY+RUN_MAG_SUMMARY",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["08_checkm2", "09_filter_mags", "10_gtdbtk", "11_coverm"],
        "alternative_input_sources": [],
        "required_product_kinds": ["mag_summary_tsv"],
        "runtime_requirement": "python",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "none",
    },
    {
        "stage_id": "12c_run_overview",
        "display_order": 16,
        "stage_name": "Pipeline run overview",
        "public_alias": "run-overview",
        "execution_function": "step_12c_run_overview",
        "enable_state_source": "RUN_SUMMARY+RUN_RUN_OVERVIEW",
        "applicability_resolver": "resolve_stage_applicability",
        "direct_functional_dependencies": ["12a_taxonomy_summary", "12b_mag_summary"],
        "alternative_input_sources": [],
        "required_product_kinds": ["run_overview_tsv"],
        "runtime_requirement": "python",
        "database_requirement": "none",
        "checkpoint_support": True,
        "direct_external_input_kind": "none",
    },
]

STAGE_REGISTRY_BY_ID: Dict[str, Dict[str, Any]] = {
    entry["stage_id"]: entry for entry in AUTHORITATIVE_STAGE_REGISTRY
}

STAGE_DISPLAY_ORDER: Dict[str, int] = {
    entry["stage_id"]: entry["display_order"] for entry in AUTHORITATIVE_STAGE_REGISTRY
}

STAGE_ALIASES: Dict[str, str] = {}
for _entry in AUTHORITATIVE_STAGE_REGISTRY:
    STAGE_ALIASES[_entry["stage_id"]] = _entry["stage_id"]
    STAGE_ALIASES[_entry["public_alias"]] = _entry["stage_id"]

REQUIRED_REGISTRY_KEYS: Tuple[str, ...] = (
    "stage_id",
    "display_order",
    "execution_function",
    "enable_state_source",
    "applicability_resolver",
    "direct_functional_dependencies",
    "alternative_input_sources",
    "required_product_kinds",
    "runtime_requirement",
    "database_requirement",
    "checkpoint_support",
    "direct_external_input_kind",
)

# Closed enumerations
RANGE_STATUSES: Set[str] = {
    "before-start",
    "in-range",
    "after-stop",
}

CHECKPOINT_STATUSES: Set[str] = {
    "missing",
    "valid",
    "invalid",
    "stale",
    "legacy",
    "not-applicable",
    "not-inspected",
    "not-checked",
    "not-required",
}

RESOURCE_STATUSES: Set[str] = {
    "available",
    "unknown",
    "unavailable",
    "invalid",
    "not-configured",
    "not-applicable",
    "indeterminate",
    "not-checked",
    "not-required",
    "none",
}

OUTPUT_STATUSES: Set[str] = {
    "available",
    "missing",
    "invalid",
    "unknown",
    "not-applicable",
    "not-inspected",
    "not-checked",
    "not-required",
}

VALIDATION_STATUSES: Set[str] = {
    "valid",
    "valid-with-warnings",
    "invalid",
    "failed",
    "not-performed",
    "not-applicable",
    "not-inspected",
    "not-checked",
    "not-required",
}

PLANNED_ACTIONS: Set[str] = {
    "run",
    "reuse",
    "force",
    "restart",
    "disabled",
    "not-applicable",
    "blocked",
    "out-of-range",
}

REQUESTED_ACTIONS: Set[str] = {
    "normal",
    "force",
    "restart",
}

APPLICABILITY_VALUES: Set[str] = {
    "applicable",
    "not-applicable",
    "indeterminate",
}

KNOWN_REASON_CODES: Set[str] = {
    "checkpoint-valid",
    "checkpoint-missing",
    "checkpoint-invalid",
    "checkpoint-stale",
    "checkpoint-legacy",
    "checkpoint-not-inspected",
    "configuration-changed",
    "input-fingerprint-changed",
    "runtime-fingerprint-changed",
    "database-fingerprint-changed",
    "product-missing",
    "product-validation-failed",
    "upstream-invalidated",
    "forced-by-user",
    "upstream-forced",
    "restart-boundary",
    "downstream-of-restart",
    "stage-disabled",
    "stage-not-applicable",
    "external-input-missing",
    "external-input-invalid",
    "runtime-unavailable",
    "database-not-configured",
    "dependency-blocked",
    "applicability-indeterminate",
    "output-parent-not-writable",
    "output-writability-unknown",
    "before-start-stage",
    "after-stop-stage",
    "out-of-range",
    "missing-prior-stage-output",
    "condition-not-met",
    "indeterminate-applicability",
    "validation-failed",
    "input-missing",
}


# Exit codes
EXIT_OK = 0
EXIT_BLOCKED_OR_STRICT = 1
EXIT_USAGE_ERROR = 2
EXIT_INTERNAL_ERROR = 3


class ExecutionPlanError(Exception):
    """Base exception for execution plan errors."""
    pass


class ExecutionPlanValidationError(ExecutionPlanError):
    """Validation or configuration error (exit 2)."""
    pass


class ExecutionPlanInternalError(ExecutionPlanError):
    """Internal implementation or invariant failure (exit 3)."""
    pass


def fail_validation(message: str) -> None:
    """Raise validation error (exit code 2)."""
    raise ExecutionPlanValidationError(message)


def fail_invariant(message: str) -> None:
    """Raise invariant failure (exit code 3)."""
    raise ExecutionPlanInternalError(message)


def canonical_stat(path: str) -> Tuple[str, int, int, int, int]:
    """Canonical file-stat helper adhering to MetaNexus F-06R contract.

    Returns (file_type, size_bytes, mtime_ns, dev, ino).
    Allowed file_type: 'regular', 'symlink'.
    Rejects: directory as member, FIFO, socket, block device, character device, broken symlink.
    For valid symlink:
      file_type = 'symlink'
      size, mtime_ns, dev, ino belong to the resolved regular target.
    For regular file:
      file_type = 'regular'
      size, mtime_ns, dev, ino belong to the regular file.
    """
    if not os.path.lexists(path):
        raise FileNotFoundError(f"Path does not exist: {path}")

    l_stat = os.lstat(path)
    if stat.S_ISLNK(l_stat.st_mode):
        file_type = "symlink"
        try:
            t_stat = os.stat(path)
        except OSError as exc:
            raise ValueError(f"Broken symlink: {path}") from exc
        if not stat.S_ISREG(t_stat.st_mode):
            raise ValueError(f"Symlink target is not a regular file: {path}")
        return (file_type, t_stat.st_size, t_stat.st_mtime_ns, t_stat.st_dev, t_stat.st_ino)
    elif stat.S_ISREG(l_stat.st_mode):
        file_type = "regular"
        return (file_type, l_stat.st_size, l_stat.st_mtime_ns, l_stat.st_dev, l_stat.st_ino)
    elif stat.S_ISDIR(l_stat.st_mode):
        raise ValueError(f"Directory rejected as member: {path}")
    else:
        raise ValueError(f"Unsupported file type for member: {path}")


VALID_IUPAC_FASTA_CHARS = set("ACGTURYSWKMBDHVNacgturyswkmbdhvn")
ASCII_WHITESPACE_BYTES = b" \t\r\n\v\f"
ASCII_WHITESPACE_STR = " \t\r\n\v\f"
ASCII_WHITESPACE_SET = frozenset(ASCII_WHITESPACE_STR)


def validate_bounded_fasta(physical_path: str) -> Tuple[bool, str, str]:
    """Validate prefix of bin FASTA adhering to MetaNexus F-06S FASTA contract.

    Reads at most 65,536 bytes.
    Rules:
      - Read at most 65,536 bytes.
      - Ignore leading blank lines (ASCII whitespace only).
      - First non-empty line must begin with '>'.
      - At least one later non-empty non-header sequence line exists.
      - After removing strictly ASCII whitespace (space, tab, CR, LF, VT, FF),
        sequence characters must be in ACGTURYSWKMBDHVN (case-insensitive).
      - Reject Unicode whitespace (e.g. NBSP), digits, punctuation, and empty sequences.
      - Do not claim complete FASTA validation.
    """
    try:
        with open(physical_path, "rb") as f:
            prefix = f.read(65536)
    except OSError as exc:
        return False, "invalid-bin-fasta", f"Failed to read bin file: {exc}"

    if not prefix or not prefix.strip(ASCII_WHITESPACE_BYTES):
        return False, "invalid-bin-fasta", f"Empty or whitespace-only FASTA: {physical_path}"

    try:
        text = prefix.decode("utf-8", errors="replace")
    except Exception as exc:
        return False, "invalid-bin-fasta", f"Encoding error reading {physical_path}: {exc}"

    # Split strictly on ASCII CR/LF so non-ASCII line separators remain subject to alphabet validation.
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    non_empty_lines = [ln.strip(ASCII_WHITESPACE_STR) for ln in lines if ln.strip(ASCII_WHITESPACE_STR)]
    if not non_empty_lines:
        return False, "invalid-bin-fasta", f"No non-empty lines in {physical_path}"

    if not non_empty_lines[0].startswith(">"):
        return False, "invalid-bin-fasta", f"First non-empty line of {physical_path} does not begin with '>'"

    has_seq = False
    for ln in non_empty_lines[1:]:
        if ln.startswith(">"):
            continue
        cleaned = "".join(c for c in ln if c not in ASCII_WHITESPACE_SET)
        if not cleaned:
            continue
        for char in cleaned:
            if char not in VALID_IUPAC_FASTA_CHARS:
                return False, "invalid-bin-fasta", f"Invalid character '{char}' in FASTA sequence of {physical_path}"
        has_seq = True

    if not has_seq:
        return False, "invalid-bin-fasta", f"No sequence line found in {physical_path} within bounded 65536-byte prefix"

    return True, "", ""


PRODUCT_TYPES: Tuple[str, ...] = (
    "fastq",
    "bam",
    "bai",
    "csi",
    "kraken-output",
    "kraken-report",
    "bracken",
    "jgi-depth",
)

BGZF_EOF_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
BGZF_MAX_BLOCK_SIZE = 65536
BGZF_MIN_BLOCK_SIZE = 28
BAM_MAX_REF_NAME_LEN = 1048576
BAI_META_BIN = 37450
CSI_MAX_MIN_SHIFT = 31
CSI_MAX_DEPTH = 10
# 20 decimal digits accommodates 64-bit unsigned integer schema fields (up to 18,446,744,073,709,551,615)
# across Kraken, Bracken, and JGI depth tables while rejecting pathological tokens before int() conversion.
MAX_PRODUCT_INT_DIGITS = 20

_ASCII_UINT_RE = re.compile(r"\A[0-9]+\Z", re.ASCII)
_FINITE_DECIMAL_RE = re.compile(r"^(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+)$")
_FINITE_NONNEG_FLOAT_RE = re.compile(r"^\+?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$")


class _ProductUnavailableError(Exception):
    """Raised when a product file is missing or unreadable (validator exit code 1)."""


class _ProductInvalidError(Exception):
    """Raised when a product file violates structural or schema rules (validator exit code 2)."""


def _sanitize_diag_message(message: str, limit: int = 240) -> str:
    """Return a bounded, printable-ASCII diagnostic string free of binary payloads."""
    cleaned = "".join(ch if 0x20 <= ord(ch) <= 0x7E else " " for ch in str(message))
    collapsed = " ".join(cleaned.split())
    if len(collapsed) > limit:
        return collapsed[: limit - 3] + "..."
    return collapsed


def _check_product_file_access(path: str) -> None:
    """Verify product path exists as a readable, non-empty regular file (following symlinks)."""
    if not path:
        raise _ProductUnavailableError("product path is empty")
    if not os.path.lexists(path):
        raise _ProductUnavailableError("file does not exist")
    if os.path.islink(path) and not os.path.exists(path):
        raise _ProductUnavailableError("broken symlink target does not exist")
    try:
        st = os.stat(path)
    except PermissionError as exc:
        raise _ProductUnavailableError(f"permission denied: {exc}") from exc
    except OSError as exc:
        raise _ProductUnavailableError(f"file unavailable: {exc}") from exc
    if not stat.S_ISREG(st.st_mode):
        raise _ProductInvalidError("path is not a regular file")
    if st.st_size <= 0:
        raise _ProductInvalidError("file is empty (0 bytes)")


def _parse_nonneg_int(
    token: str,
    field_name: str,
    row_num: int,
    *,
    product_type: str = "",
    max_digits: int = MAX_PRODUCT_INT_DIGITS,
) -> int:
    """Parse a strict, bounded ASCII non-negative decimal integer token (base 10)."""
    scope = f"{product_type} " if product_type else ""
    if not isinstance(token, str) or not token:
        raise _ProductInvalidError(f"malformed empty integer for {scope}field {field_name} at line {row_num}")
    if max_digits <= 0:
        raise ValueError("max_digits must be positive")
    if len(token) > max_digits:
        raise _ProductInvalidError(
            f"integer token malformed or too long for {scope}field {field_name} "
            f"at line {row_num} ({len(token)} chars; max {max_digits} digits)"
        )
    if not _ASCII_UINT_RE.fullmatch(token):
        raise _ProductInvalidError(f"malformed non-negative integer for {scope}field {field_name} at line {row_num}")
    try:
        return int(token, 10)
    except ValueError as exc:
        raise _ProductInvalidError(f"malformed integer for {scope}field {field_name} at line {row_num}") from exc


def _parse_nonneg_finite_float(token: str, field_name: str, row_num: int) -> float:
    """Parse an ASCII finite non-negative floating-point token (rejects NaN, Inf, negatives)."""
    cleaned = token.strip(" ")
    if not _FINITE_NONNEG_FLOAT_RE.fullmatch(cleaned):
        raise _ProductInvalidError(f"invalid non-negative numeric value for {field_name} at line {row_num}")
    val = float(cleaned)
    if not math.isfinite(val) or val < 0.0:
        raise _ProductInvalidError(f"non-finite or negative value for {field_name} at line {row_num}")
    return val


class _RawFileStreamReader:
    """Bounded stream adapter over an uncompressed seekable binary file."""

    def __init__(self, fh: Any) -> None:
        self.fh = fh
        self.file_size = os.fstat(fh.fileno()).st_size

    def max_remaining_uncompressed_bytes(self) -> int:
        return max(0, self.file_size - self.fh.tell())

    def read_exact(self, n: int) -> bytes:
        if n < 0:
            raise _ProductInvalidError("negative read length")
        if n == 0:
            return b""
        if n > self.max_remaining_uncompressed_bytes():
            raise _ProductInvalidError("truncated binary structure exceeds remaining file size")
        data = self.fh.read(n)
        if len(data) != n:
            raise _ProductInvalidError("unexpected EOF reading binary structure")
        return data

    def skip_exact(self, n: int) -> None:
        if n < 0:
            raise _ProductInvalidError("negative skip length")
        if n == 0:
            return
        if n > self.max_remaining_uncompressed_bytes():
            raise _ProductInvalidError("truncated binary section exceeds remaining file size")
        self.fh.seek(n, os.SEEK_CUR)

    def read_up_to(self, limit: int) -> bytes:
        if limit <= 0:
            return b""
        return self.fh.read(limit)


class _BgzfStreamReader:
    """Constant-memory streaming validator and reader for BGZF-framed files."""

    def __init__(self, fh: Any) -> None:
        self.fh = fh
        self.file_size = os.fstat(fh.fileno()).st_size
        self.file_pos = fh.tell()
        self.buf = b""
        self.buf_pos = 0
        self.eof_reached = False
        self.block_count = 0

    def max_remaining_uncompressed_bytes(self) -> int:
        buf_rem = max(0, len(self.buf) - self.buf_pos)
        file_rem = max(0, self.file_size - self.file_pos)
        max_blocks = (file_rem // BGZF_MIN_BLOCK_SIZE) + 1
        return buf_rem + max_blocks * BGZF_MAX_BLOCK_SIZE

    def _read_next_block(self) -> bool:
        if self.eof_reached:
            return False

        hdr12 = self.fh.read(12)
        if len(hdr12) == 0:
            raise _ProductInvalidError("missing canonical 28-byte BGZF EOF marker")
        if len(hdr12) < 12:
            raise _ProductInvalidError("truncated BGZF block header")

        id1, id2, cm, flg, _mtime, _xfl, _os_byte, xlen = struct.unpack("<BBBBIBBH", hdr12)
        if id1 != 0x1F or id2 != 0x8B:
            raise _ProductInvalidError("invalid gzip/BGZF magic bytes")
        if cm != 8:
            raise _ProductInvalidError("unsupported gzip compression method in BGZF block")
        if (flg & 0xE0) != 0:
            raise _ProductInvalidError("reserved gzip header flags set in BGZF block")
        if (flg & 0x04) == 0:
            raise _ProductInvalidError("missing FEXTRA flag (ordinary gzip is not valid BGZF)")
        if xlen < 6:
            raise _ProductInvalidError("invalid BGZF extra-field length")

        extra = self.fh.read(xlen)
        if len(extra) != xlen:
            raise _ProductInvalidError("truncated BGZF extra subfields")

        pos = 0
        bsize: Optional[int] = None
        bc_count = 0
        while pos < xlen:
            if pos + 4 > xlen:
                raise _ProductInvalidError("truncated BGZF subfield header")
            si1, si2, slen = struct.unpack_from("<BBH", extra, pos)
            pos += 4
            if pos + slen > xlen:
                raise _ProductInvalidError("BGZF subfield length exceeds XLEN")
            if si1 == 66 and si2 == 67:  # 'BC'
                bc_count += 1
                if bc_count > 1:
                    raise _ProductInvalidError("duplicate BGZF BC subfield")
                if slen != 2:
                    raise _ProductInvalidError("invalid BGZF BC subfield length")
                bsize = struct.unpack_from("<H", extra, pos)[0]
            pos += slen

        if bsize is None:
            raise _ProductInvalidError("missing BGZF BC subfield")

        block_len = bsize + 1
        if block_len > BGZF_MAX_BLOCK_SIZE:
            raise _ProductInvalidError("BGZF block size exceeds 65536 bytes")
        consumed = 12 + xlen
        rem_block_len = block_len - consumed
        if rem_block_len < 10:
            raise _ProductInvalidError("invalid BGZF BSIZE smaller than minimum framing")

        rem_block = self.fh.read(rem_block_len)
        if len(rem_block) != rem_block_len:
            raise _ProductInvalidError("truncated BGZF block payload")

        block_bytes = hdr12 + extra + rem_block
        self.file_pos += block_len
        self.block_count += 1

        hdr_pos = consumed
        data_end = block_len - 8
        if (flg & 0x08) != 0:  # FNAME
            nul_idx = block_bytes.find(b"\x00", hdr_pos, data_end)
            if nul_idx < 0:
                raise _ProductInvalidError("unterminated FNAME in BGZF header")
            hdr_pos = nul_idx + 1
        if (flg & 0x10) != 0:  # FCOMMENT
            nul_idx = block_bytes.find(b"\x00", hdr_pos, data_end)
            if nul_idx < 0:
                raise _ProductInvalidError("unterminated FCOMMENT in BGZF header")
            hdr_pos = nul_idx + 1
        if (flg & 0x02) != 0:  # FHCRC
            if hdr_pos + 2 > data_end:
                raise _ProductInvalidError("truncated FHCRC in BGZF header")
            expected_hcrc = struct.unpack_from("<H", block_bytes, hdr_pos)[0]
            actual_hcrc = zlib.crc32(memoryview(block_bytes)[:hdr_pos]) & 0xFFFF
            if actual_hcrc != expected_hcrc:
                raise _ProductInvalidError("BGZF header CRC16 mismatch")
            hdr_pos += 2

        if hdr_pos >= data_end:
            raise _ProductInvalidError("missing deflate payload in BGZF block")

        cdata = memoryview(block_bytes)[hdr_pos:data_end]
        expected_crc, expected_isize = struct.unpack_from("<II", block_bytes, data_end)

        try:
            decomp = zlib.decompressobj(-zlib.MAX_WBITS)
            uncompressed = decomp.decompress(cdata, BGZF_MAX_BLOCK_SIZE + 1)
            if decomp.unconsumed_tail or len(uncompressed) > BGZF_MAX_BLOCK_SIZE:
                raise _ProductInvalidError("decompressed BGZF block exceeds 65536 bytes")
            if not decomp.eof or decomp.unused_data:
                raise _ProductInvalidError("incomplete or trailing deflate payload in BGZF block")
        except zlib.error as exc:
            raise _ProductInvalidError(f"corrupt BGZF deflate payload: {exc}") from exc

        actual_crc = zlib.crc32(uncompressed) & 0xFFFFFFFF
        if actual_crc != expected_crc:
            raise _ProductInvalidError("BGZF block CRC32 mismatch")
        if len(uncompressed) != expected_isize:
            raise _ProductInvalidError("BGZF block ISIZE mismatch")

        if block_bytes == BGZF_EOF_MARKER:
            if self.fh.read(1) != b"":
                raise _ProductInvalidError("trailing bytes after canonical BGZF EOF marker")
            self.eof_reached = True
            self.buf = b""
            self.buf_pos = 0
            return False

        self.buf = uncompressed
        self.buf_pos = 0
        return True

    def _ensure_data(self) -> bool:
        while self.buf_pos >= len(self.buf):
            if not self._read_next_block():
                return False
        return True

    def read_exact(self, n: int) -> bytes:
        if n < 0:
            raise _ProductInvalidError("negative read length")
        if n == 0:
            return b""
        if n > self.max_remaining_uncompressed_bytes():
            raise _ProductInvalidError("truncated uncompressed structure exceeds remaining stream bounds")
        chunks: List[bytes] = []
        remaining = n
        while remaining > 0:
            if not self._ensure_data():
                raise _ProductInvalidError("unexpected EOF in BGZF stream")
            avail = len(self.buf) - self.buf_pos
            take = avail if avail < remaining else remaining
            chunks.append(self.buf[self.buf_pos : self.buf_pos + take])
            self.buf_pos += take
            remaining -= take
        return b"".join(chunks)

    def skip_exact(self, n: int) -> None:
        if n < 0:
            raise _ProductInvalidError("negative skip length")
        if n == 0:
            return
        if n > self.max_remaining_uncompressed_bytes():
            raise _ProductInvalidError("truncated uncompressed section exceeds remaining stream bounds")
        remaining = n
        while remaining > 0:
            if not self._ensure_data():
                raise _ProductInvalidError("unexpected EOF skipping BGZF payload")
            avail = len(self.buf) - self.buf_pos
            take = avail if avail < remaining else remaining
            self.buf_pos += take
            remaining -= take

    def read_up_to(self, limit: int) -> bytes:
        if limit <= 0:
            return b""
        chunks: List[bytes] = []
        remaining = limit
        while remaining > 0:
            if not self._ensure_data():
                break
            avail = len(self.buf) - self.buf_pos
            take = avail if avail < remaining else remaining
            chunks.append(self.buf[self.buf_pos : self.buf_pos + take])
            self.buf_pos += take
            remaining -= take
        return b"".join(chunks)

    def drain_remaining_blocks(self) -> None:
        self.buf_pos = len(self.buf)
        if self.eof_reached:
            return
        while self._read_next_block():
            self.buf_pos = len(self.buf)
        if not self.eof_reached:
            raise _ProductInvalidError("missing canonical 28-byte BGZF EOF marker")


def _validate_fastq_impl(path: str) -> None:
    _check_product_file_access(path)
    with open(path, "rb") as probe:
        magic2 = probe.read(2)

    is_gz_ext = path.lower().endswith(".gz")
    is_gz_magic = magic2 == b"\x1f\x8b"
    if is_gz_ext and not is_gz_magic:
        raise _ProductInvalidError("file with .gz extension is not a valid gzip stream")

    stream_cm = None
    line_no = 0
    record_count = 0
    seq_len = 0
    try:
        stream_cm = gzip.GzipFile(filename=path, mode="rb") if is_gz_magic else open(path, "rb")
        with stream_cm as stream:
            for raw_line in stream:
                line_no += 1
                if raw_line.endswith(b"\r\n"):
                    line = raw_line[:-2]
                elif raw_line.endswith(b"\n"):
                    line = raw_line[:-1]
                else:
                    line = raw_line
                if b"\x00" in line or b"\r" in line:
                    raise _ProductInvalidError(f"control byte in FASTQ line {line_no}")
                try:
                    line.decode("utf-8")
                except UnicodeDecodeError as exc:
                    raise _ProductInvalidError(f"non-UTF-8 bytes in FASTQ line {line_no}") from exc

                mod = line_no % 4
                if mod == 1:
                    if not line.startswith(b"@") or len(line[1:].strip()) == 0:
                        raise _ProductInvalidError(f"invalid FASTQ header at line {line_no}")
                elif mod == 2:
                    if len(line.strip()) == 0:
                        raise _ProductInvalidError(f"empty FASTQ sequence at line {line_no}")
                    seq_len = len(line)
                elif mod == 3:
                    if not line.startswith(b"+"):
                        raise _ProductInvalidError(f"invalid FASTQ plus line at line {line_no}")
                else:
                    if len(line.strip()) == 0:
                        raise _ProductInvalidError(f"empty FASTQ quality at line {line_no}")
                    if len(line) != seq_len:
                        raise _ProductInvalidError(
                            f"sequence/quality length mismatch at line {line_no} ({seq_len} vs {len(line)})"
                        )
                    record_count += 1
    except (gzip.BadGzipFile, EOFError, zlib.error) as exc:
        raise _ProductInvalidError(f"corrupt or truncated gzip FASTQ stream: {exc}") from exc

    if line_no < 4 or (line_no % 4) != 0 or record_count < 1:
        raise _ProductInvalidError(f"incomplete FASTQ record structure (lines={line_no}, records={record_count})")


def _validate_bam_impl(path: str) -> None:
    _check_product_file_access(path)
    with open(path, "rb") as fh:
        head2 = fh.read(2)
        if head2 != b"\x1f\x8b":
            raise _ProductInvalidError("BAM file is not BGZF-compressed")
        fh.seek(0)
        reader = _BgzfStreamReader(fh)

        magic = reader.read_exact(4)
        if magic != b"BAM\x01":
            raise _ProductInvalidError("uncompressed stream does not start with BAM\\x01 magic")

        l_text = struct.unpack("<i", reader.read_exact(4))[0]
        if l_text < 0:
            raise _ProductInvalidError("negative BAM header text length")
        if l_text > reader.max_remaining_uncompressed_bytes():
            raise _ProductInvalidError("BAM header text length exceeds remaining stream bounds")
        reader.skip_exact(l_text)

        n_ref = struct.unpack("<i", reader.read_exact(4))[0]
        if n_ref < 0:
            raise _ProductInvalidError("negative BAM reference count")
        if n_ref * 9 > reader.max_remaining_uncompressed_bytes():
            raise _ProductInvalidError("BAM reference count exceeds remaining stream bounds")

        for _ in range(n_ref):
            l_name = struct.unpack("<i", reader.read_exact(4))[0]
            if l_name <= 0 or l_name > BAM_MAX_REF_NAME_LEN:
                raise _ProductInvalidError("invalid or unbounded BAM reference name length")
            if l_name + 4 > reader.max_remaining_uncompressed_bytes():
                raise _ProductInvalidError("BAM reference name exceeds remaining stream bounds")
            ref_name = reader.read_exact(l_name)
            if not ref_name.endswith(b"\x00"):
                raise _ProductInvalidError("BAM reference name is not NUL-terminated")
            l_ref = struct.unpack("<i", reader.read_exact(4))[0]
            if l_ref < 0:
                raise _ProductInvalidError("negative BAM reference length")

        reader.drain_remaining_blocks()


def _validate_bai_impl(path: str) -> None:
    _check_product_file_access(path)
    with open(path, "rb") as fh:
        reader = _RawFileStreamReader(fh)
        magic = reader.read_exact(4)
        if magic != b"BAI\x01":
            raise _ProductInvalidError("invalid BAI magic bytes")

        n_ref = struct.unpack("<i", reader.read_exact(4))[0]
        if n_ref < 0:
            raise _ProductInvalidError("negative BAI reference count")
        if n_ref * 8 > reader.max_remaining_uncompressed_bytes():
            raise _ProductInvalidError("BAI reference count exceeds remaining file bounds")

        for ref_idx in range(n_ref):
            rem_refs_bytes = (n_ref - ref_idx - 1) * 8
            n_bin = struct.unpack("<i", reader.read_exact(4))[0]
            if n_bin < 0:
                raise _ProductInvalidError("negative BAI bin count")
            if n_bin * 8 + 4 + rem_refs_bytes > reader.max_remaining_uncompressed_bytes():
                raise _ProductInvalidError("BAI bin count exceeds remaining file bounds")

            for _ in range(n_bin):
                bin_id, n_chunk = struct.unpack("<Ii", reader.read_exact(8))
                if not (0 <= bin_id <= 0xFFFFFFFF):
                    raise _ProductInvalidError("invalid BAI bin identifier")
                if n_chunk < 0:
                    raise _ProductInvalidError("negative BAI chunk count")
                if n_chunk * 16 + 4 + rem_refs_bytes > reader.max_remaining_uncompressed_bytes():
                    raise _ProductInvalidError("BAI chunk count exceeds remaining file bounds")
                for c_idx in range(n_chunk):
                    chunk_beg, chunk_end = struct.unpack("<QQ", reader.read_exact(16))
                    # BAI metadata pseudo-bin 37450 chunk 1 stores (n_mapped, n_unmapped) counts rather than offsets.
                    if not (bin_id == BAI_META_BIN and n_chunk == 2 and c_idx == 1):
                        if chunk_beg > chunk_end:
                            raise _ProductInvalidError("reversed BAI chunk offsets (chunk_beg > chunk_end)")

            n_intv = struct.unpack("<i", reader.read_exact(4))[0]
            if n_intv < 0:
                raise _ProductInvalidError("negative BAI linear-index interval count")
            if n_intv * 8 + rem_refs_bytes > reader.max_remaining_uncompressed_bytes():
                raise _ProductInvalidError("BAI interval count exceeds remaining file bounds")
            reader.skip_exact(n_intv * 8)

        trailing = reader.max_remaining_uncompressed_bytes()
        if trailing not in (0, 8):
            raise _ProductInvalidError(f"malformed trailing bytes in BAI ({trailing} bytes)")
        if trailing == 8:
            reader.read_exact(8)


def _validate_csi_impl(path: str) -> None:
    _check_product_file_access(path)
    with open(path, "rb") as fh:
        head4 = fh.read(4)
        fh.seek(0)
        is_bgzf = len(head4) >= 2 and head4[:2] == b"\x1f\x8b"
        if is_bgzf:
            reader: Any = _BgzfStreamReader(fh)
        elif head4 == b"CSI\x01":
            reader = _RawFileStreamReader(fh)
        else:
            raise _ProductInvalidError("invalid CSI magic bytes")

        magic = reader.read_exact(4)
        if magic != b"CSI\x01":
            raise _ProductInvalidError("uncompressed CSI payload does not start with CSI\\x01")

        min_shift, depth, l_aux = struct.unpack("<iii", reader.read_exact(12))
        if min_shift < 0 or min_shift > CSI_MAX_MIN_SHIFT:
            raise _ProductInvalidError("invalid CSI min_shift value")
        if depth < 0 or depth > CSI_MAX_DEPTH:
            raise _ProductInvalidError("invalid CSI depth value")
        if l_aux < 0:
            raise _ProductInvalidError("negative CSI auxiliary length")
        if l_aux + 4 > reader.max_remaining_uncompressed_bytes():
            raise _ProductInvalidError("CSI auxiliary block exceeds remaining stream bounds")
        reader.skip_exact(l_aux)

        n_ref = struct.unpack("<i", reader.read_exact(4))[0]
        if n_ref < 0:
            raise _ProductInvalidError("negative CSI reference count")
        if n_ref * 4 > reader.max_remaining_uncompressed_bytes():
            raise _ProductInvalidError("CSI reference count exceeds remaining stream bounds")

        meta_bin = ((1 << (3 * (depth + 1))) - 1) // 7 + 1
        for ref_idx in range(n_ref):
            rem_refs_bytes = (n_ref - ref_idx - 1) * 4
            n_bin = struct.unpack("<i", reader.read_exact(4))[0]
            if n_bin < 0:
                raise _ProductInvalidError("negative CSI bin count")
            if n_bin * 16 + rem_refs_bytes > reader.max_remaining_uncompressed_bytes():
                raise _ProductInvalidError("CSI bin count exceeds remaining stream bounds")

            for _ in range(n_bin):
                bin_id, _loffset, n_chunk = struct.unpack("<IQi", reader.read_exact(16))
                if not (0 <= bin_id <= 0xFFFFFFFF):
                    raise _ProductInvalidError("invalid CSI bin identifier")
                if n_chunk < 0:
                    raise _ProductInvalidError("negative CSI chunk count")
                if n_chunk * 16 + rem_refs_bytes > reader.max_remaining_uncompressed_bytes():
                    raise _ProductInvalidError("CSI chunk count exceeds remaining stream bounds")
                for c_idx in range(n_chunk):
                    chunk_beg, chunk_end = struct.unpack("<QQ", reader.read_exact(16))
                    if not (bin_id == meta_bin and n_chunk == 2 and c_idx == 1):
                        if chunk_beg > chunk_end:
                            raise _ProductInvalidError("reversed CSI chunk offsets (chunk_beg > chunk_end)")

        trailing_bytes = reader.read_up_to(9)
        if len(trailing_bytes) not in (0, 8):
            raise _ProductInvalidError("malformed trailing bytes in CSI")
        if is_bgzf:
            reader.drain_remaining_blocks()


def _iter_tsv_lines(path: str):
    """Stream validated UTF-8 lines stripped of trailing LF/CRLF without NUL or stray CR."""
    try:
        with open(path, "r", encoding="utf-8", errors="strict", newline="\n") as fh:
            for line_no, raw_line in enumerate(fh, start=1):
                line = raw_line[:-2] if raw_line.endswith("\r\n") else (raw_line[:-1] if raw_line.endswith("\n") else raw_line)
                if "\x00" in line or "\r" in line:
                    raise _ProductInvalidError(f"forbidden control character at line {line_no}")
                if line == "":
                    continue
                yield line_no, line
    except UnicodeDecodeError as exc:
        raise _ProductInvalidError(f"invalid UTF-8 encoding: {exc}") from exc


def _validate_kraken_output_impl(path: str) -> None:
    _check_product_file_access(path)
    rows = 0
    for line_no, line in _iter_tsv_lines(path):
        cols = line.split("\t")
        if len(cols) != 5:
            raise _ProductInvalidError(f"expected 5 tab-separated columns at line {line_no}, got {len(cols)}")
        cls_code, read_id, taxid_raw, len_raw, hit_list = cols
        if cls_code not in ("C", "U"):
            raise _ProductInvalidError(f"invalid classification code at line {line_no}")
        if not read_id.strip():
            raise _ProductInvalidError(f"empty read ID at line {line_no}")
        _parse_nonneg_int(taxid_raw, "taxonomy_id", line_no, product_type="kraken-output")
        if "|" in len_raw:
            len_parts = len_raw.split("|", 2)
            if len(len_parts) != 2:
                raise _ProductInvalidError(f"invalid read length field for kraken-output at line {line_no}")
            len1 = _parse_nonneg_int(len_parts[0], "read_length_1", line_no, product_type="kraken-output")
            len2 = _parse_nonneg_int(len_parts[1], "read_length_2", line_no, product_type="kraken-output")
        else:
            len1 = _parse_nonneg_int(len_raw, "read_length", line_no, product_type="kraken-output")
            len2 = None
        if len1 <= 0 or (len2 is not None and len2 <= 0):
            raise _ProductInvalidError(f"non-positive read length for kraken-output at line {line_no}")
        if not hit_list.strip():
            raise _ProductInvalidError(f"empty hit-list field at line {line_no}")
        rows += 1
    if rows < 1:
        raise _ProductInvalidError("Kraken output contains no data rows")


def _validate_kraken_report_impl(path: str) -> None:
    _check_product_file_access(path)
    rows = 0
    for line_no, line in _iter_tsv_lines(path):
        cols = line.split("\t")
        if len(cols) != 6:
            raise _ProductInvalidError(f"expected 6 tab-separated columns at line {line_no}, got {len(cols)}")
        pct_raw, clade_raw, direct_raw, rank_raw, taxid_raw, name_raw = cols
        pct_clean = pct_raw.strip(" ")
        if not _FINITE_DECIMAL_RE.fullmatch(pct_clean):
            raise _ProductInvalidError(f"invalid percentage at line {line_no}")
        pct = float(pct_clean)
        if not math.isfinite(pct) or pct < 0.0 or pct > 100.0:
            raise _ProductInvalidError(f"percentage out of [0, 100] range at line {line_no}")
        clade_reads = _parse_nonneg_int(clade_raw, "clade_reads", line_no, product_type="kraken-report")
        direct_reads = _parse_nonneg_int(direct_raw, "direct_reads", line_no, product_type="kraken-report")
        if direct_reads > clade_reads:
            raise _ProductInvalidError(f"direct_reads exceeds clade_reads at line {line_no}")
        if not rank_raw.strip():
            raise _ProductInvalidError(f"empty rank code at line {line_no}")
        _parse_nonneg_int(taxid_raw, "taxonomy_id", line_no, product_type="kraken-report")
        if not name_raw.strip():
            raise _ProductInvalidError(f"empty taxonomy name at line {line_no}")
        rows += 1
    if rows < 1:
        raise _ProductInvalidError("Kraken report contains no data rows")


def _validate_bracken_impl(path: str) -> None:
    _check_product_file_access(path)
    required_cols = (
        "name",
        "taxonomy_id",
        "taxonomy_lvl",
        "kraken_assigned_reads",
        "added_reads",
        "new_est_reads",
        "fraction_total_reads",
    )
    header: Optional[List[str]] = None
    col_idx: Dict[str, int] = {}
    rows = 0

    for line_no, line in _iter_tsv_lines(path):
        cols = line.split("\t")
        if header is None:
            header = cols
            if len(header) < len(required_cols):
                raise _ProductInvalidError("incomplete Bracken header")
            for idx, col_name in enumerate(header):
                if not col_name or col_name in col_idx:
                    raise _ProductInvalidError("empty or duplicate Bracken header column")
                col_idx[col_name] = idx
            missing = [req for req in required_cols if req not in col_idx]
            if missing:
                raise _ProductInvalidError(f"Bracken header missing required columns: {','.join(missing)}")
            continue

        if len(cols) != len(header):
            raise _ProductInvalidError(f"inconsistent Bracken row width at line {line_no}")
        if not cols[col_idx["name"]].strip():
            raise _ProductInvalidError(f"empty Bracken taxon name at line {line_no}")
        _parse_nonneg_int(cols[col_idx["taxonomy_id"]], "taxonomy_id", line_no, product_type="bracken")
        if not cols[col_idx["taxonomy_lvl"]].strip():
            raise _ProductInvalidError(f"empty Bracken taxonomy_lvl at line {line_no}")
        _parse_nonneg_int(cols[col_idx["kraken_assigned_reads"]], "kraken_assigned_reads", line_no, product_type="bracken")
        _parse_nonneg_int(cols[col_idx["added_reads"]], "added_reads", line_no, product_type="bracken")
        _parse_nonneg_int(cols[col_idx["new_est_reads"]], "new_est_reads", line_no, product_type="bracken")
        frac = _parse_nonneg_finite_float(cols[col_idx["fraction_total_reads"]], "fraction_total_reads", line_no)
        if frac > 1.0:
            raise _ProductInvalidError(f"Bracken fraction_total_reads exceeds 1.0 at line {line_no}")
        rows += 1

    if header is None or rows < 1:
        raise _ProductInvalidError("Bracken table contains no data rows")


def _validate_jgi_depth_impl(path: str) -> None:
    _check_product_file_access(path)
    header: Optional[List[str]] = None
    seen_contigs: Set[str] = set()
    rows = 0

    for line_no, line in _iter_tsv_lines(path):
        cols = line.split("\t")
        if header is None:
            header = cols
            if len(header) < 4:
                raise _ProductInvalidError("JGI depth header requires base columns and at least one sample depth column")
            if header[0] != "contigName" or header[1] != "contigLen" or header[2] != "totalAvgDepth":
                raise _ProductInvalidError("JGI depth header missing required base columns")
            seen_cols: Set[str] = set()
            for col_name in header:
                if not col_name.strip() or col_name in seen_cols:
                    raise _ProductInvalidError("empty or duplicate JGI depth header column")
                seen_cols.add(col_name)
            extra_cols = header[3:]
            if any(c.endswith("-var") for c in extra_cols):
                if len(extra_cols) % 2 != 0:
                    raise _ProductInvalidError("JGI depth variance columns must pair with sample depth columns")
                for i in range(0, len(extra_cols), 2):
                    if extra_cols[i].endswith("-var") or extra_cols[i + 1] != f"{extra_cols[i]}-var":
                        raise _ProductInvalidError("JGI depth paired sample/variance header mismatch")
            continue

        if len(cols) != len(header):
            raise _ProductInvalidError(f"inconsistent JGI depth row width at line {line_no}")
        contig_name = cols[0]
        if not contig_name.strip():
            raise _ProductInvalidError(f"empty contigName at line {line_no}")
        if contig_name in seen_contigs:
            raise _ProductInvalidError(f"duplicate contigName at line {line_no}")
        seen_contigs.add(contig_name)

        contig_len = _parse_nonneg_int(cols[1], "contigLen", line_no, product_type="jgi-depth")
        if contig_len <= 0:
            raise _ProductInvalidError(f"non-positive contigLen for jgi-depth at line {line_no}")
        _parse_nonneg_finite_float(cols[2], "totalAvgDepth", line_no)
        for col_pos in range(3, len(header)):
            _parse_nonneg_finite_float(cols[col_pos], header[col_pos], line_no)
        rows += 1

    if header is None or rows < 1:
        raise _ProductInvalidError("JGI depth matrix contains no data rows")


_PRODUCT_VALIDATOR_DISPATCH = {
    "fastq": _validate_fastq_impl,
    "bam": _validate_bam_impl,
    "bai": _validate_bai_impl,
    "csi": _validate_csi_impl,
    "kraken-output": _validate_kraken_output_impl,
    "kraken-report": _validate_kraken_report_impl,
    "bracken": _validate_bracken_impl,
    "jgi-depth": _validate_jgi_depth_impl,
}


def validate_product(product_type: str, path: str) -> Tuple[int, str]:
    """Validate a pipeline stage product and return (exit_code, diagnostic_message).

    Exit codes:
      0 = valid product
      1 = unavailable or missing product
      2 = invalid product
      3 = internal validator failure
    """
    validator = _PRODUCT_VALIDATOR_DISPATCH.get(product_type)
    if validator is None:
        return EXIT_INTERNAL_ERROR, _sanitize_diag_message(f"unknown product type: {product_type}")
    try:
        validator(path)
        return EXIT_OK, ""
    except _ProductUnavailableError as exc:
        return EXIT_BLOCKED_OR_STRICT, _sanitize_diag_message(str(exc))
    except _ProductInvalidError as exc:
        return EXIT_USAGE_ERROR, _sanitize_diag_message(str(exc))
    except OSError as exc:
        if isinstance(exc, (FileNotFoundError, PermissionError)):
            return EXIT_BLOCKED_OR_STRICT, _sanitize_diag_message(str(exc))
        return EXIT_INTERNAL_ERROR, _sanitize_diag_message(f"unexpected OS error: {exc}")
    except Exception as exc:
        return EXIT_INTERNAL_ERROR, _sanitize_diag_message(f"internal validator failure ({type(exc).__name__}): {exc}")


def validate_fastq_file(path: str) -> Tuple[int, str]:
    """Validate a complete uncompressed or gzip-compressed FASTQ stream."""
    return validate_product("fastq", path)


def validate_bam_file(path: str) -> Tuple[int, str]:
    """Validate a complete BGZF-framed BAM file and its binary BAM header."""
    return validate_product("bam", path)


def validate_bai_file(path: str) -> Tuple[int, str]:
    """Validate complete BAI index binary framing."""
    return validate_product("bai", path)


def validate_csi_file(path: str) -> Tuple[int, str]:
    """Validate complete CSI index binary framing."""
    return validate_product("csi", path)


def validate_kraken_output_file(path: str) -> Tuple[int, str]:
    """Validate every row of a Kraken2 output table."""
    return validate_product("kraken-output", path)


def validate_kraken_report_file(path: str) -> Tuple[int, str]:
    """Validate every row of a Kraken2 report table."""
    return validate_product("kraken-report", path)


def validate_bracken_file(path: str) -> Tuple[int, str]:
    """Validate a Bracken abundance output table."""
    return validate_product("bracken", path)


def validate_jgi_depth_file(path: str) -> Tuple[int, str]:
    """Validate a jgi_summarize_bam_contig_depths coverage matrix."""
    return validate_product("jgi-depth", path)


def parse_external_bam_manifest(manifest_path: str) -> Dict[str, Any]:
    """Parse and fingerprint an external BAM manifest adhering to MetaNexus F-06R contract."""
    if not manifest_path or not os.path.exists(manifest_path):
        return {
            "schema_version": "1.0",
            "status": "unavailable",
            "method": "",
            "input_kind": "bam-manifest",
            "fingerprint": "",
            "member_count": 0,
            "diagnostic_code": "manifest-missing",
            "diagnostic": "manifest-missing",
            "plan_reason": "external-input-missing",
            "error_message": f"External BAM manifest not found: {manifest_path}",
            "canonical_serialization": "",
            "members": [],
            "samples": [],
        }

    if not os.path.isfile(manifest_path):
        return {
            "schema_version": "1.0",
            "status": "invalid",
            "method": "",
            "input_kind": "bam-manifest",
            "fingerprint": "",
            "member_count": 0,
            "diagnostic_code": "manifest-invalid",
            "diagnostic": "manifest-invalid",
            "plan_reason": "external-input-invalid",
            "error_message": f"External BAM manifest is not a regular file: {manifest_path}",
            "canonical_serialization": "",
            "members": [],
            "samples": [],
        }

    try:
        with open(manifest_path, "r", encoding="utf-8") as f:
            content = f.read()
    except Exception as exc:
        return {
            "schema_version": "1.0",
            "status": "invalid",
            "method": "",
            "input_kind": "bam-manifest",
            "fingerprint": "",
            "member_count": 0,
            "diagnostic_code": "manifest-invalid",
            "diagnostic": "manifest-invalid",
            "plan_reason": "external-input-invalid",
            "error_message": f"Failed to read BAM manifest: {exc}",
            "canonical_serialization": "",
            "members": [],
            "samples": [],
        }

    raw_lines = content.splitlines()
    lines: List[str] = []
    for ln in raw_lines:
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        lines.append(ln.rstrip("\r\n\t "))

    if not lines:
        return {
            "schema_version": "1.0",
            "status": "invalid",
            "method": "",
            "input_kind": "bam-manifest",
            "fingerprint": "",
            "member_count": 0,
            "diagnostic_code": "manifest-empty",
            "diagnostic": "manifest-empty",
            "plan_reason": "external-input-invalid",
            "error_message": "BAM manifest is empty or contains only comments",
            "canonical_serialization": "",
            "members": [],
            "samples": [],
        }

    header_cols = lines[0].split("\t")
    has_index_col = False
    if len(header_cols) == 3 and header_cols[0].strip() == "sample_id" and header_cols[1].strip() == "bam" and header_cols[2].strip() == "index":
        has_index_col = True
    elif len(header_cols) == 2 and header_cols[0].strip() == "sample_id" and header_cols[1].strip() == "bam":
        has_index_col = False
    else:
        return {
            "schema_version": "1.0",
            "status": "invalid",
            "method": "",
            "input_kind": "bam-manifest",
            "fingerprint": "",
            "member_count": 0,
            "diagnostic_code": "manifest-header",
            "diagnostic": "manifest-header",
            "plan_reason": "external-input-invalid",
            "error_message": "BAM manifest header must be sample_id<TAB>bam[<TAB>index]",
            "canonical_serialization": "",
            "members": [],
            "samples": [],
        }

    if len(lines) < 2:
        return {
            "schema_version": "1.0",
            "status": "invalid",
            "method": "",
            "input_kind": "bam-manifest",
            "fingerprint": "",
            "member_count": 0,
            "diagnostic_code": "manifest-empty",
            "diagnostic": "manifest-empty",
            "plan_reason": "external-input-invalid",
            "error_message": "BAM manifest contains header but no data rows",
            "canonical_serialization": "",
            "members": [],
            "samples": [],
        }

    manifest_dir = os.path.dirname(os.path.abspath(manifest_path))
    seen_samples: Set[str] = set()
    seen_logical_bams: Set[str] = set()
    seen_logical_bais: Set[str] = set()
    seen_physical_bams: Set[Tuple[int, int]] = set()
    seen_physical_bais: Set[Tuple[int, int]] = set()
    records: List[Dict[str, Any]] = []

    for row_idx, ln in enumerate(lines[1:], start=2):
        cols = ln.split("\t")
        if has_index_col:
            if len(cols) not in (2, 3):
                return {
                    "schema_version": "1.0",
                    "status": "invalid",
                    "method": "",
                    "input_kind": "bam-manifest",
                    "fingerprint": "",
                    "member_count": 0,
                    "diagnostic_code": "manifest-invalid",
                    "diagnostic": "manifest-invalid",
                    "plan_reason": "external-input-invalid",
                    "error_message": f"Malformed row {row_idx}: expected 2 or 3 columns, got {len(cols)}",
                    "canonical_serialization": "",
                    "members": [],
                    "samples": [],
                }
            sample_id = cols[0].strip()
            bam_raw = cols[1].strip()
            index_raw = cols[2].strip() if len(cols) == 3 else ""
        else:
            if len(cols) != 2:
                return {
                    "schema_version": "1.0",
                    "status": "invalid",
                    "method": "",
                    "input_kind": "bam-manifest",
                    "fingerprint": "",
                    "member_count": 0,
                    "diagnostic_code": "manifest-invalid",
                    "diagnostic": "manifest-invalid",
                    "plan_reason": "external-input-invalid",
                    "error_message": f"Malformed row {row_idx}: expected 2 columns, got {len(cols)}",
                    "canonical_serialization": "",
                    "members": [],
                    "samples": [],
                }
            sample_id = cols[0].strip()
            bam_raw = cols[1].strip()
            index_raw = ""

        if not sample_id or not bam_raw:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "bam-manifest",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "manifest-invalid",
                "diagnostic": "manifest-invalid",
                "plan_reason": "external-input-invalid",
                "error_message": f"Malformed row {row_idx}: empty field encountered",
                "canonical_serialization": "",
                "members": [],
                "samples": [],
            }

        if sample_id in seen_samples:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "bam-manifest",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "manifest-invalid",
                "diagnostic": "manifest-invalid",
                "plan_reason": "external-input-invalid",
                "error_message": f"Duplicate sample ID in BAM manifest: {sample_id}",
                "canonical_serialization": "",
                "members": [],
                "samples": [],
            }
        seen_samples.add(sample_id)

        norm_bam = os.path.normpath(bam_raw)
        if os.path.isabs(norm_bam):
            logical_bam = norm_bam
            physical_bam = norm_bam
        else:
            logical_bam = norm_bam
            physical_bam = os.path.normpath(os.path.join(manifest_dir, norm_bam))

        if logical_bam in seen_logical_bams:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "bam-manifest",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "manifest-invalid",
                "diagnostic": "manifest-invalid",
                "plan_reason": "external-input-invalid",
                "error_message": f"Duplicate logical BAM path: {logical_bam}",
                "canonical_serialization": "",
                "members": [],
                "samples": [],
            }
        seen_logical_bams.add(logical_bam)

        try:
            bam_type, bam_size, bam_mtime_ns, bam_dev, bam_ino = canonical_stat(physical_bam)
        except FileNotFoundError:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "bam-manifest",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "bam-missing",
                "diagnostic": "bam-missing",
                "plan_reason": "external-input-invalid",
                "error_message": f"BAM file not found: {physical_bam}",
                "canonical_serialization": "",
                "members": [],
                "samples": [],
            }
        except ValueError as exc:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "bam-manifest",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "bam-invalid",
                "diagnostic": "bam-invalid",
                "plan_reason": "external-input-invalid",
                "error_message": str(exc),
                "canonical_serialization": "",
                "members": [],
                "samples": [],
            }

        if bam_size <= 0:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "bam-manifest",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "bam-invalid",
                "diagnostic": "bam-invalid",
                "plan_reason": "external-input-invalid",
                "error_message": f"BAM file has size 0: {physical_bam}",
                "canonical_serialization": "",
                "members": [],
                "samples": [],
            }

        if (bam_dev, bam_ino) in seen_physical_bams:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "bam-manifest",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "duplicate-physical-bam",
                "diagnostic": "manifest-invalid",
                "plan_reason": "external-input-invalid",
                "error_message": f"Duplicate physical BAM file resolved through different declarations: {physical_bam}",
                "canonical_serialization": "",
                "members": [],
                "samples": [],
            }
        seen_physical_bams.add((bam_dev, bam_ino))

        # Resolve index (declared or derived)
        if index_raw and index_raw != "-":
            norm_idx = os.path.normpath(index_raw)
            if os.path.isabs(norm_idx):
                logical_bai = norm_idx
                physical_bai = norm_idx
            else:
                logical_bai = norm_idx
                physical_bai = os.path.normpath(os.path.join(manifest_dir, norm_idx))

            if logical_bai.endswith(".bai"):
                index_format = "bai"
            elif logical_bai.endswith(".csi"):
                index_format = "csi"
            else:
                return {
                    "schema_version": "1.0",
                    "status": "invalid",
                    "method": "",
                    "input_kind": "bam-manifest",
                    "fingerprint": "",
                    "member_count": 0,
                    "diagnostic_code": "bai-invalid",
                    "diagnostic": "bai-invalid",
                    "plan_reason": "external-input-invalid",
                    "error_message": f"BAM index must use .bai or .csi: {logical_bai}",
                    "canonical_serialization": "",
                    "members": [],
                    "samples": [],
                }

            try:
                bai_type, bai_size, bai_mtime_ns, bai_dev, bai_ino = canonical_stat(physical_bai)
            except FileNotFoundError:
                return {
                    "schema_version": "1.0",
                    "status": "invalid",
                    "method": "",
                    "input_kind": "bam-manifest",
                    "fingerprint": "",
                    "member_count": 0,
                    "diagnostic_code": "bai-missing",
                    "diagnostic": "bai-missing",
                    "plan_reason": "external-input-invalid",
                    "error_message": f"Declared BAM index not found: {physical_bai}",
                    "canonical_serialization": "",
                    "members": [],
                    "samples": [],
                }
            except ValueError as exc:
                return {
                    "schema_version": "1.0",
                    "status": "invalid",
                    "method": "",
                    "input_kind": "bam-manifest",
                    "fingerprint": "",
                    "member_count": 0,
                    "diagnostic_code": "bai-invalid",
                    "diagnostic": "bai-invalid",
                    "plan_reason": "external-input-invalid",
                    "error_message": str(exc),
                    "canonical_serialization": "",
                    "members": [],
                    "samples": [],
                }
        else:
            # Deterministic derived index candidates in verified search order:
            # 1. <bam>.bai
            # 2. ${bam%.*}.bai
            # 3. <bam>.csi
            # 4. ${bam%.*}.csi
            bai_candidates: List[Tuple[str, str, str]] = []
            bai_candidates.append((norm_bam + ".bai", os.path.normpath(os.path.join(manifest_dir, norm_bam + ".bai")) if not os.path.isabs(norm_bam) else norm_bam + ".bai", "bai"))
            if norm_bam.endswith(".bam"):
                c2 = norm_bam[:-4] + ".bai"
                bai_candidates.append((c2, os.path.normpath(os.path.join(manifest_dir, c2)) if not os.path.isabs(norm_bam) else c2, "bai"))
            bai_candidates.append((norm_bam + ".csi", os.path.normpath(os.path.join(manifest_dir, norm_bam + ".csi")) if not os.path.isabs(norm_bam) else norm_bam + ".csi", "csi"))
            if norm_bam.endswith(".bam"):
                c4 = norm_bam[:-4] + ".csi"
                bai_candidates.append((c4, os.path.normpath(os.path.join(manifest_dir, c4)) if not os.path.isabs(norm_bam) else c4, "csi"))

            resolved_cand = None
            for l_cand, p_cand, fmt_cand in bai_candidates:
                if os.path.lexists(p_cand):
                    resolved_cand = (l_cand, p_cand, fmt_cand)
                    break

            if resolved_cand is None:
                return {
                    "schema_version": "1.0",
                    "status": "invalid",
                    "method": "",
                    "input_kind": "bam-manifest",
                    "fingerprint": "",
                    "member_count": 0,
                    "diagnostic_code": "bai-missing",
                    "diagnostic": "bai-missing",
                    "plan_reason": "external-input-invalid",
                    "error_message": f"Derived BAM index not found for {physical_bam}",
                    "canonical_serialization": "",
                    "members": [],
                    "samples": [],
                }

            logical_bai, physical_bai, index_format = resolved_cand
            try:
                bai_type, bai_size, bai_mtime_ns, bai_dev, bai_ino = canonical_stat(physical_bai)
            except FileNotFoundError:
                return {
                    "schema_version": "1.0",
                    "status": "invalid",
                    "method": "",
                    "input_kind": "bam-manifest",
                    "fingerprint": "",
                    "member_count": 0,
                    "diagnostic_code": "bai-missing",
                    "diagnostic": "bai-missing",
                    "plan_reason": "external-input-invalid",
                    "error_message": f"Derived BAM index not found: {physical_bai}",
                    "canonical_serialization": "",
                    "members": [],
                    "samples": [],
                }
            except ValueError as exc:
                return {
                    "schema_version": "1.0",
                    "status": "invalid",
                    "method": "",
                    "input_kind": "bam-manifest",
                    "fingerprint": "",
                    "member_count": 0,
                    "diagnostic_code": "bai-invalid",
                    "diagnostic": "bai-invalid",
                    "plan_reason": "external-input-invalid",
                    "error_message": str(exc),
                    "canonical_serialization": "",
                    "members": [],
                    "samples": [],
                }

        if logical_bai in seen_logical_bais:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "bam-manifest",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "manifest-invalid",
                "diagnostic": "manifest-invalid",
                "plan_reason": "external-input-invalid",
                "error_message": f"Duplicate logical BAI association: {logical_bai}",
                "canonical_serialization": "",
                "members": [],
                "samples": [],
            }
        seen_logical_bais.add(logical_bai)

        if bai_size <= 0:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "bam-manifest",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "bai-invalid",
                "diagnostic": "bai-invalid",
                "plan_reason": "external-input-invalid",
                "error_message": f"BAI file has size 0: {physical_bai}",
                "canonical_serialization": "",
                "members": [],
                "samples": [],
            }

        if (bai_dev, bai_ino) in seen_physical_bais:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "bam-manifest",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "duplicate-physical-index",
                "diagnostic": "duplicate-physical-index",
                "plan_reason": "external-input-invalid",
                "error_message": f"Duplicate physical index file resolved through different declarations: {physical_bai}",
                "canonical_serialization": "",
                "members": [],
                "samples": [],
            }
        seen_physical_bais.add((bai_dev, bai_ino))

        records.append({
            "sample_id": sample_id,
            "logical_bam": logical_bam,
            "physical_bam": physical_bam,
            "logical_bai": logical_bai,
            "physical_bai": physical_bai,
            "index_format": index_format,
            "bam_size": bam_size,
            "bam_mtime_ns": bam_mtime_ns,
            "bam_type": bam_type,
            "bai_size": bai_size,
            "bai_mtime_ns": bai_mtime_ns,
            "bai_type": bai_type,
        })

    records.sort(key=lambda r: (r["sample_id"], r["logical_bam"]))
    member_count = len(records) * 2

    lines_out = [
        "metadata-v1",
        "bam-manifest",
        f"member_count={member_count}",
    ]
    for r in records:
        lines_out.append(f"sample|id={r['sample_id']}|bam={r['logical_bam']}|index={r['logical_bai']}|format={r['index_format']}")
        lines_out.append(f"member|role=bam|path={r['logical_bam']}|size={r['bam_size']}|mtime_ns={r['bam_mtime_ns']}|type={r['bam_type']}")
        lines_out.append(f"member|role=index|index_format={r['index_format']}|path={r['logical_bai']}|size={r['bai_size']}|mtime_ns={r['bai_mtime_ns']}|type={r['bai_type']}")

    canonical_text = "\n".join(lines_out) + "\n"
    fingerprint = hashlib.sha256(canonical_text.encode("utf-8")).hexdigest()

    return {
        "schema_version": "1.0",
        "status": "resolved",
        "method": "metadata-v1",
        "input_kind": "bam-manifest",
        "fingerprint": fingerprint,
        "member_count": member_count,
        "diagnostic_code": "",
        "diagnostic": "",
        "plan_reason": "",
        "error_message": "",
        "canonical_serialization": canonical_text,
        "members": records,
        "samples": records,
    }


def discover_external_bins(bins_dir: str) -> Dict[str, Any]:
    """Discover and fingerprint external bin FASTA members under bins_dir adhering to MetaNexus F-06R contract."""
    if not bins_dir or not os.path.exists(bins_dir):
        return {
            "schema_version": "1.0",
            "status": "unavailable",
            "method": "",
            "input_kind": "external-bins",
            "fingerprint": "",
            "member_count": 0,
            "diagnostic_code": "bins-directory-missing",
            "diagnostic": "bins-directory-missing",
            "plan_reason": "external-input-missing",
            "error_message": f"External bins directory not found: {bins_dir}",
            "canonical_serialization": "",
            "members": [],
            "bins": [],
        }

    if not os.path.isdir(bins_dir):
        return {
            "schema_version": "1.0",
            "status": "invalid",
            "method": "",
            "input_kind": "external-bins",
            "fingerprint": "",
            "member_count": 0,
            "diagnostic_code": "invalid-bin-fasta",
            "diagnostic": "invalid-bin-fasta",
            "plan_reason": "external-input-invalid",
            "error_message": f"External bins path is not a directory: {bins_dir}",
            "canonical_serialization": "",
            "members": [],
            "bins": [],
        }

    supported_exts = (".fa", ".fna", ".fasta")
    try:
        entries = sorted(os.listdir(bins_dir))
    except OSError as exc:
        return {
            "schema_version": "1.0",
            "status": "invalid",
            "method": "",
            "input_kind": "external-bins",
            "fingerprint": "",
            "member_count": 0,
            "diagnostic_code": "invalid-bin-fasta",
            "diagnostic": "invalid-bin-fasta",
            "plan_reason": "external-input-invalid",
            "error_message": f"Failed to list external bins directory: {exc}",
            "canonical_serialization": "",
            "members": [],
            "bins": [],
        }

    candidates: List[str] = []
    for entry in entries:
        if entry.startswith("."):
            continue
        physical_path = os.path.join(bins_dir, entry)
        if os.path.isdir(physical_path) and not os.path.islink(physical_path):
            continue
        if any(entry.endswith(ext) for ext in supported_exts):
            candidates.append(entry)

    if not candidates:
        return {
            "schema_version": "1.0",
            "status": "unavailable",
            "method": "",
            "input_kind": "external-bins",
            "fingerprint": "",
            "member_count": 0,
            "diagnostic_code": "no-bin-fasta-files",
            "diagnostic": "no-bin-fasta-files",
            "plan_reason": "external-input-missing",
            "error_message": f"External bins directory contains no supported bin FASTA files: {bins_dir}",
            "canonical_serialization": "",
            "members": [],
            "bins": [],
        }

    seen_physical: Set[Tuple[int, int]] = set()
    seen_normalized: Dict[str, str] = {}
    records: List[Dict[str, Any]] = []
    candidates.sort()

    for entry in candidates:
        logical_path = os.path.basename(entry)
        physical_path = os.path.join(bins_dir, entry)

        try:
            bin_type, bin_size, bin_mtime_ns, bin_dev, bin_ino = canonical_stat(physical_path)
        except FileNotFoundError:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "external-bins",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "invalid-bin-fasta",
                "diagnostic": "invalid-bin-fasta",
                "plan_reason": "external-input-invalid",
                "error_message": f"Candidate bin file not found: {physical_path}",
                "canonical_serialization": "",
                "members": [],
                "bins": [],
            }
        except ValueError as exc:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "external-bins",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "invalid-bin-fasta",
                "diagnostic": "invalid-bin-fasta",
                "plan_reason": "external-input-invalid",
                "error_message": str(exc),
                "canonical_serialization": "",
                "members": [],
                "bins": [],
            }

        if bin_size <= 0:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "external-bins",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "invalid-bin-fasta",
                "diagnostic": "invalid-bin-fasta",
                "plan_reason": "external-input-invalid",
                "error_message": f"Bin file has size 0: {physical_path}",
                "canonical_serialization": "",
                "members": [],
                "bins": [],
            }

        if (bin_dev, bin_ino) in seen_physical:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "external-bins",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "duplicate-physical-bins",
                "diagnostic": "invalid-bin-fasta",
                "plan_reason": "external-input-invalid",
                "error_message": f"Duplicate physical bin resolved through multiple links: {physical_path}",
                "canonical_serialization": "",
                "members": [],
                "bins": [],
            }
        seen_physical.add((bin_dev, bin_ino))

        is_valid_fasta, fasta_diag, fasta_err = validate_bounded_fasta(physical_path)
        if not is_valid_fasta:
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "external-bins",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": fasta_diag,
                "diagnostic": fasta_diag,
                "plan_reason": "external-input-invalid",
                "error_message": fasta_err,
                "canonical_serialization": "",
                "members": [],
                "bins": [],
            }

        normalized_name = os.path.splitext(logical_path)[0] + ".fa"
        if normalized_name in seen_normalized:
            prior_logical = seen_normalized[normalized_name]
            return {
                "schema_version": "1.0",
                "status": "invalid",
                "method": "",
                "input_kind": "external-bins",
                "fingerprint": "",
                "member_count": 0,
                "diagnostic_code": "bin-cache-name-collision",
                "diagnostic": "bin-cache-name-collision",
                "plan_reason": "external-input-invalid",
                "error_message": (
                    f"External bin cache destination collision '{normalized_name}' "
                    f"between '{prior_logical}' and '{logical_path}'"
                ),
                "canonical_serialization": "",
                "members": [],
                "bins": [],
            }
        seen_normalized[normalized_name] = logical_path

        records.append({
            "logical_path": logical_path,
            "physical_path": physical_path,
            "size": bin_size,
            "mtime_ns": bin_mtime_ns,
            "type": bin_type,
        })

    records.sort(key=lambda r: r["logical_path"])
    member_count = len(records)

    lines_out = [
        "metadata-v1",
        "external-bins",
        f"member_count={member_count}",
    ]
    for r in records:
        lines_out.append(f"member|role=bin|path={r['logical_path']}|size={r['size']}|mtime_ns={r['mtime_ns']}|type={r['type']}")

    canonical_text = "\n".join(lines_out) + "\n"
    fingerprint = hashlib.sha256(canonical_text.encode("utf-8")).hexdigest()

    return {
        "schema_version": "1.0",
        "status": "resolved",
        "method": "metadata-v1",
        "input_kind": "external-bins",
        "fingerprint": fingerprint,
        "member_count": member_count,
        "diagnostic_code": "",
        "diagnostic": "",
        "plan_reason": "",
        "error_message": "",
        "canonical_serialization": canonical_text,
        "members": records,
        "bins": records,
    }


def _reject_json_constant(token: str) -> Any:
    """Reject non-standard JSON constants such as NaN and Infinity."""
    raise ExecutionPlanInternalError(f"Non-standard JSON constant not allowed: {token!r}")


def _format_external_input_summary(res: Dict[str, Any]) -> str:
    """Render concise human-readable summary for non---json invocations."""
    lines = [
        f"status: {res.get('status', '')}",
        f"input_kind: {res.get('input_kind', '')}",
        f"method: {res.get('method', '')}",
        f"fingerprint: {res.get('fingerprint', '')}",
        f"member_count: {res.get('member_count', 0)}",
    ]
    if res.get("diagnostic_code"):
        lines.append(f"diagnostic_code: {res['diagnostic_code']}")
    if res.get("plan_reason"):
        lines.append(f"plan_reason: {res['plan_reason']}")
    if res.get("error_message"):
        lines.append(f"error_message: {res['error_message']}")
    return "\n".join(lines) + "\n"


def _reject_duplicate_json_keys(pairs: list) -> Dict[str, object]:
    """Reject duplicate JSON object keys during strict external-input decoding."""
    obj: Dict[str, object] = {}
    for key, value in pairs:
        if key in obj:
            fail_invariant(f"Duplicate JSON key '{key}' in external-input helper output")
        obj[key] = value
    return obj


def decode_external_input_payload(raw_bytes: bytes, expected_kind: str, exit_code: int) -> bytes:
    """Strictly validate external-input helper JSON + exit code and emit NUL-delimited Bash records.

    For bam-manifest, consumes ONLY 'samples' (never 'members').
    For external-bins, emits 5 NUL-delimited fields per resolved bin:
    logical_path, physical_path, type, size, mtime_ns.
    Raises ExecutionPlanInternalError on malformed/multi-doc/empty JSON, duplicate keys,
    missing fields, invalid types, NUL bytes, or status/exit-code disagreement.
    """
    if b"\x00" in raw_bytes:
        fail_invariant("NUL byte encountered in external-input JSON transport")
    try:
        text = raw_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        fail_invariant(f"Invalid UTF-8 in external-input helper output: {exc}")

    if not text.strip():
        fail_invariant("External-input helper produced empty stdout")

    try:
        doc = json.loads(
            text,
            parse_constant=_reject_json_constant,
            object_pairs_hook=_reject_duplicate_json_keys,
        )
    except ExecutionPlanInternalError:
        raise
    except (json.JSONDecodeError, ValueError) as exc:
        fail_invariant(f"Malformed or non-single JSON from external-input helper: {exc}")

    if not isinstance(doc, dict):
        fail_invariant("External-input JSON payload must be a JSON object")
    if doc.get("schema_version") != "1.0":
        fail_invariant(f"Unexpected external-input schema_version: {doc.get('schema_version')!r}")
    if doc.get("input_kind") != expected_kind:
        fail_invariant(f"Unexpected input_kind {doc.get('input_kind')!r} (expected {expected_kind!r})")

    status = doc.get("status")
    expected_rc_map = {"resolved": 0, "unavailable": 1, "invalid": 2}
    if not isinstance(status, str) or status not in expected_rc_map:
        fail_invariant(f"Invalid external-input status: {status!r}")
    if expected_rc_map[status] != exit_code:
        fail_invariant(f"Status '{status}' disagrees with helper exit code {exit_code}")

    str_fields: List[str] = []
    for fld in ("method", "fingerprint", "plan_reason", "diagnostic_code", "error_message"):
        val = doc.get(fld)
        if not isinstance(val, str):
            fail_invariant(f"Required string field '{fld}' missing or invalid type")
        if "\x00" in val:
            fail_invariant(f"Field '{fld}' contains forbidden NUL byte")
        str_fields.append(val)

    method, fingerprint, plan_reason, diagnostic_code, error_message = str_fields

    member_count = doc.get("member_count")
    if type(member_count) is not int or member_count < 0:
        fail_invariant(f"Field 'member_count' must be a non-negative integer, got {member_count!r}")

    item_fields: List[str] = []
    item_count = 0

    if status == "resolved":
        if method != "metadata-v1":
            fail_invariant(f"Resolved external input must use method 'metadata-v1', got {method!r}")
        if not fingerprint:
            fail_invariant("Resolved external input missing fingerprint")
        if member_count <= 0:
            fail_invariant(f"Resolved external input must have member_count > 0, got {member_count}")

        if expected_kind == "bam-manifest":
            samples = doc.get("samples")
            if not isinstance(samples, list) or not samples:
                fail_invariant("Resolved bam-manifest JSON must include non-empty 'samples' list")
            if member_count != len(samples) * 2:
                fail_invariant(
                    f"Resolved bam-manifest member_count={member_count} mismatches 2 * len(samples)={len(samples) * 2}"
                )
            for idx, rec in enumerate(samples):
                if not isinstance(rec, dict):
                    fail_invariant(f"Sample entry {idx} in bam-manifest JSON must be an object")
                for key in ("sample_id", "physical_bam", "physical_bai"):
                    v = rec.get(key)
                    if not isinstance(v, str) or not v:
                        fail_invariant(f"Sample entry {idx} missing non-empty '{key}'")
                    if "\x00" in v:
                        fail_invariant(f"Sample entry {idx} '{key}' contains forbidden NUL byte")
                    item_fields.append(v)
            item_count = len(samples)
        elif expected_kind == "external-bins":
            bins = doc.get("bins")
            if not isinstance(bins, list) or not bins:
                fail_invariant("Resolved external-bins JSON must include non-empty 'bins' list")
            if member_count != len(bins):
                fail_invariant(
                    f"Resolved external-bins member_count={member_count} mismatches len(bins)={len(bins)}"
                )
            seen_norm: Dict[str, str] = {}
            for idx, rec in enumerate(bins):
                if not isinstance(rec, dict):
                    fail_invariant(f"Bin entry {idx} in external-bins JSON must be an object")
                lpath = rec.get("logical_path")
                if not isinstance(lpath, str) or not lpath:
                    fail_invariant(f"Bin entry {idx} missing non-empty 'logical_path'")
                if "\x00" in lpath or "/" in lpath or lpath in (".", ".."):
                    fail_invariant(f"Bin entry {idx} 'logical_path' is unsafe: {lpath!r}")
                ppath = rec.get("physical_path")
                if not isinstance(ppath, str) or not ppath:
                    fail_invariant(f"Bin entry {idx} missing non-empty 'physical_path'")
                if "\x00" in ppath:
                    fail_invariant(f"Bin entry {idx} 'physical_path' contains forbidden NUL byte")
                ftype = rec.get("type")
                if ftype not in ("regular", "symlink"):
                    fail_invariant(f"Bin entry {idx} invalid 'type': {ftype!r}")
                fsize = rec.get("size")
                if type(fsize) is not int or fsize <= 0:
                    fail_invariant(f"Bin entry {idx} invalid positive integer 'size': {fsize!r}")
                fmtime = rec.get("mtime_ns")
                if type(fmtime) is not int or fmtime < 0:
                    fail_invariant(f"Bin entry {idx} invalid non-negative integer 'mtime_ns': {fmtime!r}")

                norm = os.path.splitext(os.path.basename(lpath))[0] + ".fa"
                if "/" in norm or norm in (".", "..", ".fa") or "\x00" in norm:
                    fail_invariant(f"Bin entry {idx} normalized cache name is unsafe: {norm!r}")
                if norm in seen_norm:
                    fail_invariant(
                        f"Resolved external-bins payload contains cache collision '{norm}' "
                        f"between '{seen_norm[norm]}' and '{lpath}'"
                    )
                seen_norm[norm] = lpath
                item_fields.extend([lpath, ppath, ftype, str(fsize), str(fmtime)])
            item_count = len(bins)

    out_records = [
        status,
        method,
        fingerprint,
        str(member_count),
        plan_reason,
        diagnostic_code,
        error_message,
        str(item_count),
    ] + item_fields

    return ("\x00".join(out_records) + "\x00").encode("utf-8")


ALL_STAGE_FIELDS: List[str] = [
    "stage_id",
    "stage_name",
    "configured_enabled",
    "required",
    "requested_action",
    "applicability",
    "planned_action",
    "checkpoint_path",
    "checkpoint_status",
    "checkpoint_reason",
    "input_status",
    "runtime_status",
    "database_status",
    "output_status",
    "validation_status",
    "invalidated_by",
    "blocking_stage",
    "reason_code",
    "reason_detail",
    "diagnostic_codes",
    "dependencies",
    "downstream",
    "primary_output",
    "primary_log",
]

F08_ORTHOGONAL_FIELDS: List[str] = [
    "display_order",
    "enabled",
    "range_status",
    "blocked_by",
    "direct_dependencies",
]

CANONICAL_STAGE_IDS = STAGE_IDS
VALID_PLANNED_ACTIONS = PLANNED_ACTIONS
VALID_REQUESTED_ACTIONS = REQUESTED_ACTIONS
VALID_APPLICABILITY = APPLICABILITY_VALUES
VALID_RANGE_STATUS = RANGE_STATUSES
VALID_CHECKPOINT_STATUS = CHECKPOINT_STATUSES
VALID_INPUT_STATUS = RESOURCE_STATUSES
VALID_RUNTIME_STATUS = RESOURCE_STATUSES
VALID_DATABASE_STATUS = RESOURCE_STATUSES
VALID_OUTPUT_STATUS = OUTPUT_STATUSES
VALID_VALIDATION_STATUS = VALIDATION_STATUSES

# ==============================================================================
# F-09A Declarative Output-Ownership Registry, Path Safety, & Cleanup Planning
# ==============================================================================

OUTPUT_REGISTRY_SCHEMA_VERSION = "1"
PIPELINE_SCOPE_ID = "pipeline"

OUTPUT_OWNERSHIP_VALUES: Set[str] = {
    "user-input",
    "pipeline-owned",
    "pipeline-temporary",
    "external-cache",
    "checkpoint-metadata",
    "log-status",
    "database-container",
}

OUTPUT_PATH_KINDS: Set[str] = {
    "file",
    "directory",
    "symlink",
    "file-set",
    "directory-tree",
}

PATH_EXPRESSION_TYPES: Set[str] = {
    "literal",
    "template",
    "glob",
}

ALLOWED_TEMPLATE_PLACEHOLDERS: Set[str] = {
    "sample",
    "completeness",
    "contamination",
    "min_contig_len",
    "part",
    "stage_or_sample",
}

ALLOWED_TEMPLATE_PLACEHOLDERS_BY_PRODUCT: Dict[str, Dict[str, int]] = {
    "pipeline_step_logs": {"stage_or_sample": 1},
    "01_fastp_clean_r1": {"sample": 1},
    "01_fastp_clean_r2": {"sample": 1},
    "01_fastp_reports_html": {"sample": 1},
    "01_fastp_reports_json": {"sample": 1},
    "03_kraken2_output": {"sample": 1},
    "03_kraken2_report": {"sample": 1},
    "03_kraken2_bracken": {"sample": 1},
    "04_mapping_bowtie2_index": {"part": 1},
    "04_mapping_sorted_bams": {"sample": 1},
    "04_mapping_bam_bai_indexes": {"sample": 1},
    "04_mapping_bam_csi_indexes": {"sample": 1},
    "05b_metabinner_filtered_assembly": {"min_contig_len": 1},
    "05b_metabinner_kmer_table": {"min_contig_len": 2},
    "06_refinement_refined_bins": {"completeness": 1, "contamination": 1},
    "06_refinement_stats": {"completeness": 1, "contamination": 1},
    "11_coverm_abundance_tables": {"sample": 1},
}

PUBLICATION_CLASSES: Set[str] = {
    "final",
    "auxiliary",
    "temporary",
    "metadata",
}

OWNERSHIP_PUBLICATION_MATRIX: Dict[str, Set[str]] = {
    "pipeline-owned": {"final", "auxiliary", "metadata"},
    "pipeline-temporary": {"temporary"},
    "checkpoint-metadata": {"metadata"},
    "log-status": {"auxiliary", "metadata"},
    "external-cache": {"auxiliary", "metadata"},
    "user-input": {"auxiliary"},
    "database-container": {"auxiliary"},
}

EMPTY_POLICIES: Set[str] = {
    "nonempty-required",
    "empty-valid",
    "valid-empty-with-marker",
    "complete-empty-marker-required",
    "not-applicable",
    "unresolved",
}

EMPTY_MARKER_SCHEMA_VERSION = "metanexus.empty-result.v1"
EMPTY_RESULT_MARKER_SCHEMA = EMPTY_MARKER_SCHEMA_VERSION
EMPTY_RESULT_MARKER_FILENAME = ".metanexus-empty-result.json"

EMPTY_RESULT_OUTCOMES: Tuple[str, ...] = (
    "NONEMPTY_SUCCESS",
    "VALID_EMPTY",
    "NOT_APPLICABLE",
    "SCIENTIFIC_FAILURE",
    "INVALID_EMPTY",
    "TOOL_FAILURE",
    "VALIDATION_FAILURE",
)
EMPTY_RESULT_OUTCOMES_SET: FrozenSet[str] = frozenset(EMPTY_RESULT_OUTCOMES)
MARKER_ELIGIBLE_OUTCOMES: FrozenSet[str] = frozenset({"VALID_EMPTY", "NOT_APPLICABLE"})
CHECKPOINT_ELIGIBLE_OUTCOMES: FrozenSet[str] = frozenset(
    {"NONEMPTY_SUCCESS", "VALID_EMPTY", "NOT_APPLICABLE"}
)
FAILURE_EMPTY_OUTCOMES: FrozenSet[str] = frozenset(
    {"SCIENTIFIC_FAILURE", "INVALID_EMPTY", "TOOL_FAILURE", "VALIDATION_FAILURE"}
)

EMPTY_RESULT_REASON_CODES: Tuple[str, ...] = (
    "NO_VAMB_BIN_SELECTED",
    "NO_METABINNER_BIN_SELECTED",
    "NO_COMEBIN_BIN_SELECTED",
    "NO_REFINED_BIN_SELECTED",
    "NO_MAG_PASSED_FILTERS",
    "NO_UPSTREAM_BINS",
    "NO_RETAINED_MAGS",
    "UPSTREAM_VALID_EMPTY",
    "STAGE_NOT_APPLICABLE",
)
EMPTY_RESULT_REASON_CODES_SET: FrozenSet[str] = frozenset(EMPTY_RESULT_REASON_CODES)
EXECUTED_EMPTY_REASON_CODES: FrozenSet[str] = frozenset(
    {
        "NO_VAMB_BIN_SELECTED",
        "NO_METABINNER_BIN_SELECTED",
        "NO_COMEBIN_BIN_SELECTED",
        "NO_REFINED_BIN_SELECTED",
        "NO_MAG_PASSED_FILTERS",
    }
)
SKIPPED_NOT_APPLICABLE_REASON_CODES: FrozenSet[str] = frozenset(
    {
        "NO_UPSTREAM_BINS",
        "NO_RETAINED_MAGS",
        "UPSTREAM_VALID_EMPTY",
        "STAGE_NOT_APPLICABLE",
    }
)

ALLOWED_DOWNSTREAM_EFFECTS: FrozenSet[str] = frozenset(
    {
        "propagate-binner-outcome",
        "skip-mag-descendants-on-empty",
        "skip-retained-mag-descendants-on-empty",
    }
)

APPLICABILITY_PLANNING_CLASSIFICATIONS: Tuple[str, ...] = (
    "RUN",
    "REUSE",
    "NOT_APPLICABLE",
    "BLOCKED",
)
APPLICABILITY_PLANNING_CLASSIFICATIONS_SET: FrozenSet[str] = frozenset(
    APPLICABILITY_PLANNING_CLASSIFICATIONS
)

REQUIRED_EMPTY_POLICY_FIELDS: Tuple[str, ...] = (
    "empty_policy",
    "empty_marker_required",
    "empty_marker_schema",
    "allowed_empty_outcomes",
    "allowed_reason_codes",
    "empty_validator",
    "downstream_effect",
)

MEMBER_POLICIES: Set[str] = {
    "single",
    "closed",
    "open",
    "counted",
    "not-applicable",
}

CLEANUP_SCOPES: Set[str] = {
    "stage-only",
    "stage-and-descendants",
    "never",
    "shared",
}

OWNERSHIP_CLEANUP_MATRIX: Dict[str, Set[str]] = {
    "pipeline-owned": {"stage-only", "stage-and-descendants", "shared", "never"},
    "pipeline-temporary": {"stage-only", "never"},
    "checkpoint-metadata": {"stage-only", "stage-and-descendants", "shared", "never"},
    "log-status": {"never"},
    "external-cache": {"never"},
    "user-input": {"never"},
    "database-container": {"never"},
}

COMPATIBLE_SHARED_GROUPS: Dict[str, Set[str]] = {
    "binning_root": {"04_mapping", "05a_vamb", "05b_metabinner", "05c_comebin"},
    "summary_root": {"12a_taxonomy_summary", "12b_mag_summary", "12c_run_overview"},
    "checkpoints_root": set(STAGE_IDS),
}

REQUIRED_OUTPUT_REGISTRY_FIELDS: Tuple[str, ...] = (
    "stage_id",
    "product_id",
    "relative_path",
    "path_kind",
    "path_expression",
    "ownership",
    "publication_class",
    "required",
    "empty_policy",
    "member_policy",
    "validator",
    "cleanup_scope",
    "checkpoint_relevant",
)

OPTIONAL_OUTPUT_REGISTRY_FIELDS: Tuple[str, ...] = (
    "parent_product_id",
    "contains_products",
    "shared_group",
    "notes",
    "empty_marker_required",
    "empty_marker_schema",
    "allowed_empty_outcomes",
    "allowed_reason_codes",
    "empty_validator",
    "downstream_effect",
)

ALL_OUTPUT_REGISTRY_FIELDS: Set[str] = set(REQUIRED_OUTPUT_REGISTRY_FIELDS) | set(
    OPTIONAL_OUTPUT_REGISTRY_FIELDS
)

_PRODUCT_ID_RE = re.compile(r"\A[a-z0-9][a-z0-9._-]*\Z", re.ASCII)
_FORBIDDEN_PATH_CHARS = ("\x00", "\n", "\r", "\v", "\f", "\u0085", "\u2028", "\u2029")

AUTHORITATIVE_VALIDATOR_REGISTRY: Dict[str, Dict[str, Any]] = {
    "fastq": {
        "validator_id": "fastq",
        "kind": "f08s-python",
        "implementation_ref": "scripts/execution_plan.py:validate_fastq_file",
        "compatible_path_kinds": ["file", "file-set"],
        "checks_nonempty": True,
    },
    "bam": {
        "validator_id": "bam",
        "kind": "f08s-python",
        "implementation_ref": "scripts/execution_plan.py:validate_bam_file",
        "compatible_path_kinds": ["file", "file-set"],
        "checks_nonempty": True,
    },
    "bai": {
        "validator_id": "bai",
        "kind": "f08s-python",
        "implementation_ref": "scripts/execution_plan.py:validate_bai_file",
        "compatible_path_kinds": ["file", "file-set"],
        "checks_nonempty": True,
    },
    "csi": {
        "validator_id": "csi",
        "kind": "f08s-python",
        "implementation_ref": "scripts/execution_plan.py:validate_csi_file",
        "compatible_path_kinds": ["file", "file-set"],
        "checks_nonempty": True,
    },
    "kraken-output": {
        "validator_id": "kraken-output",
        "kind": "f08s-python",
        "implementation_ref": "scripts/execution_plan.py:validate_kraken_output_file",
        "compatible_path_kinds": ["file", "file-set"],
        "checks_nonempty": True,
    },
    "kraken-report": {
        "validator_id": "kraken-report",
        "kind": "f08s-python",
        "implementation_ref": "scripts/execution_plan.py:validate_kraken_report_file",
        "compatible_path_kinds": ["file", "file-set"],
        "checks_nonempty": True,
    },
    "bracken": {
        "validator_id": "bracken",
        "kind": "f08s-python",
        "implementation_ref": "scripts/execution_plan.py:validate_bracken_file",
        "compatible_path_kinds": ["file", "file-set"],
        "checks_nonempty": True,
    },
    "jgi-depth": {
        "validator_id": "jgi-depth",
        "kind": "f08s-python",
        "implementation_ref": "scripts/execution_plan.py:validate_jgi_depth_file",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": True,
    },
    "fasta": {
        "validator_id": "fasta",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_fasta_file",
        "compatible_path_kinds": ["file", "file-set"],
        "checks_nonempty": True,
    },
    "sample-manifest": {
        "validator_id": "sample-manifest",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_sample_manifest",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": True,
    },
    "bins-dir": {
        "validator_id": "bins-dir",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:_validate_bins_dir_fastas",
        "compatible_path_kinds": ["directory"],
        "checks_nonempty": True,
    },
    "vamb-abundance-tsv": {
        "validator_id": "vamb-abundance-tsv",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_vamb_abundance_tsv",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": True,
    },
    "nonempty-file": {
        "validator_id": "nonempty-file",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:require_nonempty_file",
        "compatible_path_kinds": ["file", "file-set"],
        "checks_nonempty": True,
    },
    "checkm2-tsv": {
        "validator_id": "checkm2-tsv",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_checkm2_tsv",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": True,
    },
    "mag-filter-manifest": {
        "validator_id": "mag-filter-manifest",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_mag_filter_manifest_tsv",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": True,
    },
    "retained-mags-dir": {
        "validator_id": "retained-mags-dir",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_step_products#09_filter_mags",
        "compatible_path_kinds": ["directory", "file-set"],
        "checks_nonempty": True,
    },
    "gtdbtk-tsv": {
        "validator_id": "gtdbtk-tsv",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_gtdbtk_tsv",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": True,
    },
    "coverm-abundance-tsv": {
        "validator_id": "coverm-abundance-tsv",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_tsv_table_nonempty",
        "compatible_path_kinds": ["file", "file-set"],
        "checks_nonempty": True,
    },
    "summary-tsv": {
        "validator_id": "summary-tsv",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_step_products#12_summary",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": True,
    },
    "summary-meta-json": {
        "validator_id": "summary-meta-json",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:require_nonempty_file",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": True,
    },
    "json-metadata": {
        "validator_id": "json-metadata",
        "kind": "bash-function",
        "implementation_ref": "run_metagenomics_pipeline.sh:write_sample_manifest_metadata",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": True,
    },
    "checkpoint-done-marker": {
        "validator_id": "checkpoint-done-marker",
        "kind": "checkpoint-contract",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_prior_stage_product",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": False,
    },
    "checkpoint-config-manifest": {
        "validator_id": "checkpoint-config-manifest",
        "kind": "checkpoint-contract",
        "implementation_ref": "run_metagenomics_pipeline.sh:checkpoint_config_manifest",
        "compatible_path_kinds": ["file"],
        "checks_nonempty": True,
    },
    "checkpoint-dir": {
        "validator_id": "checkpoint-dir",
        "kind": "checkpoint-contract",
        "implementation_ref": "run_metagenomics_pipeline.sh:CHECKPOINT_DIR",
        "compatible_path_kinds": ["directory"],
        "checks_nonempty": False,
    },
    "external-bins-cache": {
        "validator_id": "external-bins-cache",
        "kind": "cache-contract",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_external_bins_cache",
        "compatible_path_kinds": ["directory", "directory-tree", "file"],
        "checks_nonempty": True,
    },
    "inventory-tsv": {
        "validator_id": "inventory-tsv",
        "kind": "operational",
        "implementation_ref": "run_metagenomics_pipeline.sh:validate_inventory_file",
        "compatible_path_kinds": ["file", "symlink"],
        "checks_nonempty": True,
    },
    "log-status-artifact": {
        "validator_id": "log-status-artifact",
        "kind": "operational",
        "implementation_ref": "run_metagenomics_pipeline.sh:LOGS_DIR",
        "compatible_path_kinds": ["file", "directory", "symlink", "file-set", "directory-tree"],
        "checks_nonempty": False,
    },
    "temporary-artifact": {
        "validator_id": "temporary-artifact",
        "kind": "temporary",
        "implementation_ref": "run_metagenomics_pipeline.sh:PIPELINE_RUN_TMPDIR",
        "compatible_path_kinds": ["file", "directory", "file-set", "directory-tree"],
        "checks_nonempty": False,
    },
    "validate_vamb_empty_result": {
        "validator_id": "validate_vamb_empty_result",
        "kind": "f09d-empty-validator",
        "implementation_ref": "scripts/execution_plan.py:validate_vamb_empty_result",
        "compatible_path_kinds": ["directory"],
        "checks_nonempty": False,
    },
    "validate_metabinner_empty_result": {
        "validator_id": "validate_metabinner_empty_result",
        "kind": "f09d-empty-validator",
        "implementation_ref": "scripts/execution_plan.py:validate_metabinner_empty_result",
        "compatible_path_kinds": ["directory"],
        "checks_nonempty": False,
    },
    "validate_comebin_empty_result": {
        "validator_id": "validate_comebin_empty_result",
        "kind": "f09d-empty-validator",
        "implementation_ref": "scripts/execution_plan.py:validate_comebin_empty_result",
        "compatible_path_kinds": ["directory"],
        "checks_nonempty": False,
    },
    "validate_refinement_empty_result": {
        "validator_id": "validate_refinement_empty_result",
        "kind": "f09d-empty-validator",
        "implementation_ref": "scripts/execution_plan.py:validate_refinement_empty_result",
        "compatible_path_kinds": ["directory"],
        "checks_nonempty": False,
    },
    "validate_filter_mags_empty_result": {
        "validator_id": "validate_filter_mags_empty_result",
        "kind": "f09d-empty-validator",
        "implementation_ref": "scripts/execution_plan.py:validate_filter_mags_empty_result",
        "compatible_path_kinds": ["directory", "file-set"],
        "checks_nonempty": False,
    },
    "validate_not_applicable_empty_result": {
        "validator_id": "validate_not_applicable_empty_result",
        "kind": "f09d-empty-validator",
        "implementation_ref": "scripts/execution_plan.py:validate_not_applicable_empty_result",
        "compatible_path_kinds": ["file", "directory", "file-set"],
        "checks_nonempty": False,
    },
    "none": {
        "validator_id": "none",
        "kind": "none",
        "implementation_ref": "none",
        "compatible_path_kinds": ["file", "directory", "symlink", "file-set", "directory-tree"],
        "checks_nonempty": False,
    },
}

_F09A_UNRESOLVED_RAW: List[Dict[str, str]] = [
    {
        "product_id": "05a_vamb_final_bins",
        "justification": (
            "Vamb may legitimately emit zero bins meeting --minfasta on small or sparse assemblies; "
            "normalize_binner_bins and validate_bins_dir currently fail identically to a crash without "
            "an empty-completion marker."
        ),
        "planned_resolution_phase": "F-09D",
    },
    {
        "product_id": "05b_metabinner_final_bins",
        "justification": (
            "MetaBinner may legitimately emit zero bins on small or low-depth assemblies; "
            "normalize_binner_bins and validate_bins_dir currently fail without distinguishing "
            "valid empty completion from execution failure."
        ),
        "planned_resolution_phase": "F-09D",
    },
    {
        "product_id": "05c_comebin_final_bins",
        "justification": (
            "COMEBin may legitimately emit zero bins on small or low-depth assemblies; "
            "normalize_binner_bins and validate_bins_dir currently fail without an empty-completion marker."
        ),
        "planned_resolution_phase": "F-09D",
    },
    {
        "product_id": "06_refinement_refined_bins",
        "justification": (
            "MetaWRAP bin_refinement may yield zero bins passing completeness/contamination cutoffs; "
            "validate_bins_dir currently treats zero refined bins as failure without an explicit empty marker."
        ),
        "planned_resolution_phase": "F-09D",
    },
    {
        "product_id": "09_filter_mags_retained_fastas",
        "justification": (
            "MAG quality filtering may retain zero MAGs passing thresholds; step_09_filter_mags and "
            "validate_mag_filter_manifest_tsv currently fail with exit 1, whereas downstream step_10_gtdbtk "
            "and step_11_coverm contain mag_count==0 skip branches."
        ),
        "planned_resolution_phase": "F-09D",
    },
]

F09A_UNRESOLVED_EMPTY_POLICIES: List[Dict[str, str]] = sorted(
    _F09A_UNRESOLVED_RAW, key=lambda item: item["product_id"]
)

_F09A_DYNAMIC_ALLOWLIST_RAW: List[Dict[str, Any]] = [
    {
        "stage_id": "02_megahit",
        "construct": "megahit_raw_outdir_flag:-o ${megahit_outdir}",
        "expected_product_ids": ["02_megahit_raw_dir"],
        "reason": "MEGAHIT creates internal k-mer intermediate contigs, logs, and checkpoint files under 02_assembly/megahit_raw.",
        "verification_method": "static_flag_target_binding_and_contigs_validation",
    },
    {
        "stage_id": "04_mapping",
        "construct": "bowtie2_build_index_prefix:${bt2_index}",
        "expected_product_ids": ["04_mapping_bowtie2_index"],
        "reason": "bowtie2-build emits numbered .bt2/.bt2l index parts from the declared contigs_idx prefix.",
        "verification_method": "static_prefix_binding_for_04_mapping_bowtie2_index",
    },
    {
        "stage_id": "04_mapping",
        "construct": "samtools_index_sidecar:${bam_sorted}",
        "expected_product_ids": ["04_mapping_bam_bai_indexes", "04_mapping_bam_csi_indexes"],
        "reason": "samtools index dynamically writes either a .bai or .csi index beside each sorted BAM.",
        "verification_method": "static_bam_binding_and_validate_step_products_bai_csi",
    },
    {
        "stage_id": "05a_vamb",
        "construct": "vamb_outdir_and_normalize_symlinks",
        "expected_product_ids": ["05a_vamb_out_dir", "05a_vamb_raw_bins", "05a_vamb_final_bins"],
        "reason": "VAMB emits cluster-dependent FASTAs under vamb_out/bins and normalize_binner_bins populates final_bins symlinks.",
        "verification_method": "static_build_vamb_args_outdir_and_checkpoint_deref",
    },
    {
        "stage_id": "05b_metabinner",
        "construct": "metabinner_outdir_and_normalize_symlinks",
        "expected_product_ids": ["05b_metabinner_out_dir", "05b_metabinner_raw_bins", "05b_metabinner_final_bins"],
        "reason": "MetaBinner emits tool-internal trees and result_bins under metabinner_out, normalized into final_bins symlinks.",
        "verification_method": "static_metabinner_outdir_and_checkpoint_deref",
    },
    {
        "stage_id": "05c_comebin",
        "construct": "comebin_outdir_external_bams_and_normalize_symlinks",
        "expected_product_ids": [
            "05c_comebin_external_bams_dir",
            "05c_comebin_res_dir",
            "05c_comebin_raw_bins",
            "05c_comebin_final_bins",
        ],
        "reason": "COMEBin links external BAMs into external_bams and writes cluster-dependent comebin_res_bins normalized into final_bins.",
        "verification_method": "static_build_comebin_args_outdir_and_checkpoint_deref",
    },
    {
        "stage_id": "06_refinement",
        "construct": "metawrap_bin_refinement_outdir_tree",
        "expected_product_ids": [
            "06_refinement_refined_bins",
            "06_refinement_stats",
            "06_refinement_work_files",
        ],
        "reason": "MetaWRAP bin_refinement emits internal work_files, stats, and cluster-dependent bin FASTAs inside 06_refinement.",
        "verification_method": "static_metawrap_outdir_and_validate_step_products_bins_dir",
    },
    {
        "stage_id": "07_reassembly",
        "construct": "metawrap_reassemble_bins_outdir_tree",
        "expected_product_ids": [
            "07_reassembly_bins",
            "07_reassembly_stats",
            "07_reassembly_work_files",
        ],
        "reason": "MetaWRAP reassemble_bins emits internal work_files, stats, and bin-dependent FASTAs inside 07_reassembly.",
        "verification_method": "static_metawrap_outdir_and_validate_step_products_bins_dir",
    },
    {
        "stage_id": "08_checkm2",
        "construct": "checkm2_predict_outdir_tree",
        "expected_product_ids": [
            "08_checkm2_quality_report",
            "08_checkm2_diamond_output",
            "08_checkm2_protein_files",
        ],
        "reason": "CheckM2 writes tool-internal diamond_output and protein_files directories alongside quality_report.tsv.",
        "verification_method": "static_checkm2_outdir_and_quality_report_validation",
    },
    {
        "stage_id": "09_filter_mags",
        "construct": "inline_python_retained_mag_fasta_copies",
        "expected_product_ids": ["09_filter_mags_retained_fastas"],
        "reason": "MAG filtering dynamically copies only threshold-passing MAG FASTAs into 09_mags/*.fa.",
        "verification_method": "static_find_fasta_loop_and_manifest_consistency_check",
    },
    {
        "stage_id": "10_gtdbtk",
        "construct": "gtdbtk_classify_wf_outdir_tree",
        "expected_product_ids": [
            "10_gtdbtk_bac120_summary",
            "10_gtdbtk_ar53_summary",
            "10_gtdbtk_classify_dir",
            "10_gtdbtk_align_dir",
            "10_gtdbtk_identify_dir",
            "10_gtdbtk_tmp_dir",
        ],
        "reason": "GTDB-Tk classify_wf writes tool-internal classify/align/identify/tmp trees and domain-conditional summary TSVs.",
        "verification_method": "static_gtdbtk_outdir_and_for_loop_tsv_validation",
    },
]

F09A_DYNAMIC_OUTPUT_ALLOWLIST: List[Dict[str, Any]] = sorted(
    _F09A_DYNAMIC_ALLOWLIST_RAW, key=lambda item: (item["stage_id"], item["construct"])
)

_STAGE_OUTPUT_ROOTS: Dict[str, str] = {
    "01_fastp": "01_qc",
    "03_kraken2": "03_kraken2",
    "02_megahit": "02_assembly",
    "04_mapping": "04_mapping",
    "05a_vamb": "05_binning/vamb",
    "05b_metabinner": "05_binning/metabinner",
    "05c_comebin": "05_binning/comebin",
    "06_refinement": "06_refinement",
    "07_reassembly": "07_reassembly",
    "08_checkm2": "08_checkm2",
    "09_filter_mags": "09_mags",
    "10_gtdbtk": "10_gtdbtk",
    "11_coverm": "11_abundance",
    "12a_taxonomy_summary": "12_summary",
    "12b_mag_summary": "12_summary",
    "12c_run_overview": "12_summary",
}


def _make_checkpoint_products() -> List[Dict[str, Any]]:
    """Build deterministic .done and .config checkpoint entries for all 16 stages."""
    entries: List[Dict[str, Any]] = []
    for stg in AUTHORITATIVE_STAGE_REGISTRY:
        sid = stg["stage_id"]
        c_scope = "stage-only" if sid == "12c_run_overview" else "stage-and-descendants"
        entries.append(
            {
                "stage_id": sid,
                "product_id": f"{sid}_checkpoint_done",
                "relative_path": f".checkpoints/{sid}.done",
                "path_kind": "file",
                "path_expression": "literal",
                "ownership": "checkpoint-metadata",
                "publication_class": "metadata",
                "required": True,
                "empty_policy": "not-applicable",
                "member_policy": "single",
                "validator": "checkpoint-done-marker",
                "cleanup_scope": c_scope,
                "checkpoint_relevant": True,
                "parent_product_id": "pipeline_checkpoints_root_dir",
                "notes": f"Completion marker for stage {sid} written by mark_done.",
            }
        )
        entries.append(
            {
                "stage_id": sid,
                "product_id": f"{sid}_checkpoint_config",
                "relative_path": f".checkpoints/{sid}.config",
                "path_kind": "file",
                "path_expression": "literal",
                "ownership": "checkpoint-metadata",
                "publication_class": "metadata",
                "required": True,
                "empty_policy": "not-applicable",
                "member_policy": "single",
                "validator": "checkpoint-config-manifest",
                "cleanup_scope": c_scope,
                "checkpoint_relevant": True,
                "parent_product_id": "pipeline_checkpoints_root_dir",
                "notes": f"Configuration and fingerprint manifest for stage {sid} written by checkpoint_config_manifest.",
            }
        )
    return entries


AUTHORITATIVE_OUTPUT_REGISTRY: List[Dict[str, Any]] = [
    # --------------------------------------------------------------------------
    # Pipeline-scoped shared roots, external caches, logs/status, and temp root
    # --------------------------------------------------------------------------
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_binning_root_dir",
        "relative_path": "05_binning",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "shared",
        "checkpoint_relevant": False,
        "shared_group": "binning_root",
        "contains_products": [
            "04_mapping_jgi_depth_tsv",
            "05a_vamb_root_dir",
            "05b_metabinner_root_dir",
            "05c_comebin_root_dir",
        ],
        "notes": "Shared parent directory holding 04_mapping depth_matrix.txt and binner subdirectories.",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_summary_root_dir",
        "relative_path": "12_summary",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "shared",
        "checkpoint_relevant": False,
        "shared_group": "summary_root",
        "contains_products": [
            "12a_taxonomy_summary_tsv",
            "12a_taxonomy_summary_meta",
            "12b_mag_summary_tsv",
            "12b_mag_summary_meta",
            "12c_run_overview_tsv",
            "12c_run_overview_meta",
        ],
        "notes": "Shared parent directory holding independent 12a, 12b, and 12c summary artifacts.",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_checkpoints_root_dir",
        "relative_path": ".checkpoints",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "checkpoint-metadata",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "checkpoint-dir",
        "cleanup_scope": "shared",
        "checkpoint_relevant": False,
        "shared_group": "checkpoints_root",
        "contains_products": [
            *[f"{sid}_checkpoint_done" for sid in STAGE_IDS],
            *[f"{sid}_checkpoint_config" for sid in STAGE_IDS],
            "pipeline_legacy_summary_marker",
        ],
        "notes": "Shared checkpoint metadata directory containing per-stage .done and .config files.",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_legacy_summary_marker",
        "relative_path": ".checkpoints/12_summary.legacy",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "checkpoint-metadata",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "checkpoint-done-marker",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_checkpoints_root_dir",
        "notes": "Legacy 12_summary migration marker touched only when pre-split summary checkpoints exist.",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_inputs_root_dir",
        "relative_path": "00_inputs",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "contains_products": [
            "pipeline_inputs_manifests_dir",
            "pipeline_external_bins_cache_root",
        ],
        "notes": "Pipeline-managed external input manifest and cache directory.",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_inputs_manifests_dir",
        "relative_path": "00_inputs/manifests",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_inputs_root_dir",
        "contains_products": [
            "pipeline_raw_sample_manifest",
            "pipeline_raw_sample_metadata",
            "pipeline_external_clean_manifest",
            "pipeline_external_clean_metadata",
        ],
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_raw_sample_manifest",
        "relative_path": "00_inputs/manifests/raw_samples.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "sample-manifest",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_inputs_manifests_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_raw_sample_metadata",
        "relative_path": "00_inputs/manifests/raw_samples.meta.json",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "json-metadata",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_inputs_manifests_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_external_clean_manifest",
        "relative_path": "00_inputs/manifests/external_clean_samples.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "sample-manifest",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_inputs_manifests_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_external_clean_metadata",
        "relative_path": "00_inputs/manifests/external_clean_samples.meta.json",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "json-metadata",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_inputs_manifests_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_external_bins_cache_root",
        "relative_path": "00_inputs/external_bins",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "external-bins-cache",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_inputs_root_dir",
        "contains_products": [
            "pipeline_external_bins_generations_dir",
            "pipeline_external_bins_current",
        ],
        "notes": "F-06 materialized external bins cache root; managed solely by F-06 cache transactions.",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_external_bins_generations_dir",
        "relative_path": "00_inputs/external_bins/generations",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_external_bins_cache_root",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_external_bins_current",
        "relative_path": "00_inputs/external_bins/current",
        "path_kind": "symlink",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "none",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_external_bins_cache_root",
        "contains_products": [
            "pipeline_external_bins_final_dir",
            "pipeline_external_bins_manifest",
        ],
        "notes": "Atomic symlink to active F-06 materialized generation under generations/.",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_external_bins_final_dir",
        "relative_path": "00_inputs/external_bins/current/final_bins",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "counted",
        "validator": "external-bins-cache",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_external_bins_current",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_external_bins_manifest",
        "relative_path": "00_inputs/external_bins/current/external_bins_manifest.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "external-cache",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "external-bins-cache",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_external_bins_current",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_resume_plan_tsv",
        "relative_path": "resume_plan.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_run_status_tsv",
        "relative_path": "run_status.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_run_lock",
        "relative_path": ".metanexus-run.lock",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_cleanup_root_dir",
        "relative_path": ".cleanup",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "notes": "Private per-run cleanup evidence root (.cleanup/<run_id>/<cleanup_id>/); never deleted by stage cleanup.",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_logs_dir",
        "relative_path": "logs",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "contains_products": [
            "pipeline_run_manifest_tsv",
            "pipeline_stage_status_tsv",
            "pipeline_disk_space_tsv",
            "pipeline_disk_space_current_tsv",
            "pipeline_errors_tsv",
            "pipeline_last_error_json",
            "pipeline_software_versions_tsv",
            "pipeline_database_versions_tsv",
            "pipeline_inventory_dir",
            "pipeline_checkpoint_state_dir",
            "pipeline_last_valid_checkpoint_state",
            "pipeline_external_bam_manifest",
            "pipeline_mamba_scripts_dir",
            "pipeline_step_logs",
        ],
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_run_manifest_tsv",
        "relative_path": "logs/run_manifest.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_stage_status_tsv",
        "relative_path": "logs/stage_status.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_disk_space_tsv",
        "relative_path": "logs/disk_space.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_disk_space_current_tsv",
        "relative_path": "logs/disk_space.current.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_errors_tsv",
        "relative_path": "logs/errors.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_last_error_json",
        "relative_path": "logs/last_error.json",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_software_versions_tsv",
        "relative_path": "logs/software_versions.tsv",
        "path_kind": "symlink",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "inventory-tsv",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_database_versions_tsv",
        "relative_path": "logs/database_versions.tsv",
        "path_kind": "symlink",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "inventory-tsv",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_inventory_dir",
        "relative_path": "logs/inventory",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_checkpoint_state_dir",
        "relative_path": "logs/checkpoint_state",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_last_valid_checkpoint_state",
        "relative_path": "logs/last_valid_checkpoint.state",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_external_bam_manifest",
        "relative_path": "logs/external_bam_manifest.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "log-status-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_mamba_scripts_dir",
        "relative_path": "logs/mamba_scripts",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "log-status",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_step_logs",
        "relative_path": "logs/step_<stage_or_sample>.log",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "log-status",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_logs_dir",
    },
    {
        "stage_id": PIPELINE_SCOPE_ID,
        "product_id": "pipeline_tmpdir_fallback",
        "relative_path": ".tmp",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-temporary",
        "publication_class": "temporary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "temporary-artifact",
        "cleanup_scope": "never",
        "checkpoint_relevant": False,
        "notes": (
            "Fallback PIPELINE_TMPDIR_BASE when --tmpdir/TMPDIR is unset; holds "
            "metagenomics_pipeline/<run_id>/.pipeline_tmp_owner and reassembly/concatenated_R{1,2}.fastq.gz, "
            "cleaned per-run only by cleanup_safe_temporaries."
        ),
    },
    # --------------------------------------------------------------------------
    # Stage 01: 01_fastp
    # --------------------------------------------------------------------------
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_root_dir",
        "relative_path": "01_qc",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "contains_products": [
            "01_fastp_trimmed_dir",
            "01_fastp_clean_sample_manifest",
            "01_fastp_clean_sample_metadata",
            "01_fastp_reports_dir",
        ],
    },
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_trimmed_dir",
        "relative_path": "01_qc/trimmed",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "counted",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "parent_product_id": "01_fastp_root_dir",
        "contains_products": ["01_fastp_clean_r1", "01_fastp_clean_r2"],
    },
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_clean_r1",
        "relative_path": "01_qc/trimmed/<sample>_R1.fastq.gz",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "counted",
        "validator": "fastq",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "01_fastp_trimmed_dir",
        "notes": "Default READ_SUFFIX_R1=_R1.fastq.gz; validated per sample via F-08S fastq validator.",
    },
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_clean_r2",
        "relative_path": "01_qc/trimmed/<sample>_R2.fastq.gz",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "counted",
        "validator": "fastq",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "01_fastp_trimmed_dir",
        "notes": "Default READ_SUFFIX_R2=_R2.fastq.gz; validated per sample via F-08S fastq validator.",
    },
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_clean_sample_manifest",
        "relative_path": "01_qc/fastp_clean_samples.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "single",
        "validator": "sample-manifest",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "01_fastp_root_dir",
        "notes": "Contractual fastp-clean sample manifest published via mktemp + mv -f.",
    },
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_clean_sample_metadata",
        "relative_path": "01_qc/fastp_clean_samples.meta.json",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "metadata",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "json-metadata",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "01_fastp_root_dir",
    },
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_reports_dir",
        "relative_path": "01_qc/reports",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "01_fastp_root_dir",
        "contains_products": ["01_fastp_reports_html_dir", "01_fastp_reports_json_dir"],
    },
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_reports_html_dir",
        "relative_path": "01_qc/reports/html",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "counted",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "01_fastp_reports_dir",
        "contains_products": ["01_fastp_reports_html"],
    },
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_reports_html",
        "relative_path": "01_qc/reports/html/<sample>.html",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "counted",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "01_fastp_reports_html_dir",
    },
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_reports_json_dir",
        "relative_path": "01_qc/reports/json",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "counted",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "01_fastp_reports_dir",
        "contains_products": ["01_fastp_reports_json"],
    },
    {
        "stage_id": "01_fastp",
        "product_id": "01_fastp_reports_json",
        "relative_path": "01_qc/reports/json/<sample>.json",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "counted",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "01_fastp_reports_json_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 02 (order 2): 03_kraken2
    # --------------------------------------------------------------------------
    {
        "stage_id": "03_kraken2",
        "product_id": "03_kraken2_root_dir",
        "relative_path": "03_kraken2",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "contains_products": [
            "03_kraken2_output",
            "03_kraken2_report",
            "03_kraken2_bracken",
        ],
    },
    {
        "stage_id": "03_kraken2",
        "product_id": "03_kraken2_output",
        "relative_path": "03_kraken2/kraken_output_<sample>.txt",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "counted",
        "validator": "kraken-output",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "03_kraken2_root_dir",
    },
    {
        "stage_id": "03_kraken2",
        "product_id": "03_kraken2_report",
        "relative_path": "03_kraken2/kraken_report_<sample>.txt",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "counted",
        "validator": "kraken-report",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "03_kraken2_root_dir",
    },
    {
        "stage_id": "03_kraken2",
        "product_id": "03_kraken2_bracken",
        "relative_path": "03_kraken2/bracken_<sample>.txt",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "counted",
        "validator": "bracken",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "03_kraken2_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 03 (order 3): 02_megahit
    # --------------------------------------------------------------------------
    {
        "stage_id": "02_megahit",
        "product_id": "02_megahit_root_dir",
        "relative_path": "02_assembly",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "contains_products": [
            "02_megahit_final_contigs",
            "02_megahit_raw_dir",
        ],
    },
    {
        "stage_id": "02_megahit",
        "product_id": "02_megahit_final_contigs",
        "relative_path": "02_assembly/final.contigs.fa",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "single",
        "validator": "fasta",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "02_megahit_root_dir",
    },
    {
        "stage_id": "02_megahit",
        "product_id": "02_megahit_raw_dir",
        "relative_path": "02_assembly/megahit_raw",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-temporary",
        "publication_class": "temporary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "temporary-artifact",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "02_megahit_root_dir",
        "notes": "Raw MEGAHIT output directory including intermediate_contigs; removed before re-running MEGAHIT.",
    },
    # --------------------------------------------------------------------------
    # Stage 04: 04_mapping
    # --------------------------------------------------------------------------
    {
        "stage_id": "04_mapping",
        "product_id": "04_mapping_root_dir",
        "relative_path": "04_mapping",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "contains_products": [
            "04_mapping_bowtie2_index",
            "04_mapping_sorted_bams",
            "04_mapping_bam_bai_indexes",
            "04_mapping_bam_csi_indexes",
        ],
    },
    {
        "stage_id": "04_mapping",
        "product_id": "04_mapping_bowtie2_index",
        "relative_path": "04_mapping/contigs_idx.<part>.bt2",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "04_mapping_root_dir",
    },
    {
        "stage_id": "04_mapping",
        "product_id": "04_mapping_sorted_bams",
        "relative_path": "04_mapping/<sample>_sorted.bam",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "counted",
        "validator": "bam",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "04_mapping_root_dir",
    },
    {
        "stage_id": "04_mapping",
        "product_id": "04_mapping_bam_bai_indexes",
        "relative_path": "04_mapping/<sample>_sorted.bam.bai",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": False,
        "empty_policy": "nonempty-required",
        "member_policy": "counted",
        "validator": "bai",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "04_mapping_root_dir",
        "notes": "BAI index per BAM (validate_step_products requires either .bai or .csi per sample).",
    },
    {
        "stage_id": "04_mapping",
        "product_id": "04_mapping_bam_csi_indexes",
        "relative_path": "04_mapping/<sample>_sorted.bam.csi",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": False,
        "empty_policy": "nonempty-required",
        "member_policy": "counted",
        "validator": "csi",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "04_mapping_root_dir",
        "notes": "Alternative CSI index per BAM (validate_step_products requires either .bai or .csi per sample).",
    },
    {
        "stage_id": "04_mapping",
        "product_id": "04_mapping_jgi_depth_tsv",
        "relative_path": "05_binning/depth_matrix.txt",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "single",
        "validator": "jgi-depth",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "pipeline_binning_root_dir",
        "notes": "Produced by 04_mapping inside shared 05_binning parent directory.",
    },
    # --------------------------------------------------------------------------
    # Stage 05a: 05a_vamb
    # --------------------------------------------------------------------------
    {
        "stage_id": "05a_vamb",
        "product_id": "05a_vamb_root_dir",
        "relative_path": "05_binning/vamb",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_binning_root_dir",
        "contains_products": [
            "05a_vamb_abundance_tsv",
            "05a_vamb_out_dir",
            "05a_vamb_final_bins",
        ],
    },
    {
        "stage_id": "05a_vamb",
        "product_id": "05a_vamb_abundance_tsv",
        "relative_path": "05_binning/vamb/vamb_abundance.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "single",
        "validator": "vamb-abundance-tsv",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": True,
        "parent_product_id": "05a_vamb_root_dir",
    },
    {
        "stage_id": "05a_vamb",
        "product_id": "05a_vamb_out_dir",
        "relative_path": "05_binning/vamb/vamb_out",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05a_vamb_root_dir",
        "contains_products": ["05a_vamb_raw_bins"],
    },
    {
        "stage_id": "05a_vamb",
        "product_id": "05a_vamb_raw_bins",
        "relative_path": "05_binning/vamb/vamb_out/bins",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": True,
        "empty_policy": "not-applicable",
        "member_policy": "counted",
        "validator": "bins-dir",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": True,
        "parent_product_id": "05a_vamb_out_dir",
        "notes": "Raw Vamb bin FASTAs targeted by normalized final_bins symlinks.",
    },
    {
        "stage_id": "05a_vamb",
        "product_id": "05a_vamb_final_bins",
        "relative_path": "05_binning/vamb/final_bins",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "valid-empty-with-marker",
        "empty_marker_required": True,
        "empty_marker_schema": "metanexus.empty-result.v1",
        "allowed_empty_outcomes": ["VALID_EMPTY"],
        "allowed_reason_codes": ["NO_VAMB_BIN_SELECTED"],
        "empty_validator": "validate_vamb_empty_result",
        "downstream_effect": "propagate-binner-outcome",
        "member_policy": "counted",
        "validator": "bins-dir",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "05a_vamb_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 05b: 05b_metabinner
    # --------------------------------------------------------------------------
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_root_dir",
        "relative_path": "05_binning/metabinner",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_binning_root_dir",
        "contains_products": [
            "05b_metabinner_assembly_symlink",
            "05b_metabinner_filtered_assembly",
            "05b_metabinner_kmer_table",
            "05b_metabinner_coverage_profile",
            "05b_metabinner_sync_script",
            "05b_metabinner_synced_coverage",
            "05b_metabinner_synced_contigs",
            "05b_metabinner_synced_kmer",
            "05b_metabinner_synced_kmer_tmp",
            "05b_metabinner_out_dir",
            "05b_metabinner_final_bins",
        ],
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_assembly_symlink",
        "relative_path": "05_binning/metabinner/assembly.fa",
        "path_kind": "symlink",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05b_metabinner_root_dir",
        "notes": "Symlink to CONTIGS (possibly external --assembly-in); cleanup removes only the link object, never its target.",
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_filtered_assembly",
        "relative_path": "05_binning/metabinner/assembly_<min_contig_len>.fa",
        "path_kind": "file",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": True,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "fasta",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": True,
        "parent_product_id": "05b_metabinner_root_dir",
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_kmer_table",
        "relative_path": "05_binning/metabinner/assembly_<min_contig_len>_kmer_4_f<min_contig_len>.csv",
        "path_kind": "file",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": True,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "nonempty-file",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": True,
        "parent_product_id": "05b_metabinner_root_dir",
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_coverage_profile",
        "relative_path": "05_binning/metabinner/coverage_profile.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05b_metabinner_root_dir",
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_sync_script",
        "relative_path": "05_binning/metabinner/sync_metabinner.py",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05b_metabinner_root_dir",
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_synced_coverage",
        "relative_path": "05_binning/metabinner/synced_coverage.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05b_metabinner_root_dir",
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_synced_contigs",
        "relative_path": "05_binning/metabinner/synced_contigs.fa",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05b_metabinner_root_dir",
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_synced_kmer",
        "relative_path": "05_binning/metabinner/synced_kmer.csv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05b_metabinner_root_dir",
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_synced_kmer_tmp",
        "relative_path": "05_binning/metabinner/synced_kmer_no_header.csv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-temporary",
        "publication_class": "temporary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "temporary-artifact",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05b_metabinner_root_dir",
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_out_dir",
        "relative_path": "05_binning/metabinner/metabinner_out",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05b_metabinner_root_dir",
        "contains_products": ["05b_metabinner_raw_bins"],
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_raw_bins",
        "relative_path": "05_binning/metabinner/metabinner_out/result_bins",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": True,
        "empty_policy": "not-applicable",
        "member_policy": "counted",
        "validator": "bins-dir",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": True,
        "parent_product_id": "05b_metabinner_out_dir",
    },
    {
        "stage_id": "05b_metabinner",
        "product_id": "05b_metabinner_final_bins",
        "relative_path": "05_binning/metabinner/final_bins",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "valid-empty-with-marker",
        "empty_marker_required": True,
        "empty_marker_schema": "metanexus.empty-result.v1",
        "allowed_empty_outcomes": ["VALID_EMPTY"],
        "allowed_reason_codes": ["NO_METABINNER_BIN_SELECTED"],
        "empty_validator": "validate_metabinner_empty_result",
        "downstream_effect": "propagate-binner-outcome",
        "member_policy": "counted",
        "validator": "bins-dir",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "05b_metabinner_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 05c: 05c_comebin
    # --------------------------------------------------------------------------
    {
        "stage_id": "05c_comebin",
        "product_id": "05c_comebin_root_dir",
        "relative_path": "05_binning/comebin",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "parent_product_id": "pipeline_binning_root_dir",
        "contains_products": [
            "05c_comebin_external_bams_dir",
            "05c_comebin_res_dir",
            "05c_comebin_final_bins",
        ],
    },
    {
        "stage_id": "05c_comebin",
        "product_id": "05c_comebin_external_bams_dir",
        "relative_path": "05_binning/comebin/external_bams",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-temporary",
        "publication_class": "temporary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "temporary-artifact",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05c_comebin_root_dir",
        "notes": "Directory of symlinks to external BAM/BAI/CSI inputs; cleanup removes only symlink paths, never targets.",
    },
    {
        "stage_id": "05c_comebin",
        "product_id": "05c_comebin_res_dir",
        "relative_path": "05_binning/comebin/comebin_res",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "05c_comebin_root_dir",
        "contains_products": ["05c_comebin_raw_bins"],
    },
    {
        "stage_id": "05c_comebin",
        "product_id": "05c_comebin_raw_bins",
        "relative_path": "05_binning/comebin/comebin_res/comebin_res_bins",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": True,
        "empty_policy": "not-applicable",
        "member_policy": "counted",
        "validator": "bins-dir",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": True,
        "parent_product_id": "05c_comebin_res_dir",
    },
    {
        "stage_id": "05c_comebin",
        "product_id": "05c_comebin_final_bins",
        "relative_path": "05_binning/comebin/final_bins",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "valid-empty-with-marker",
        "empty_marker_required": True,
        "empty_marker_schema": "metanexus.empty-result.v1",
        "allowed_empty_outcomes": ["VALID_EMPTY"],
        "allowed_reason_codes": ["NO_COMEBIN_BIN_SELECTED"],
        "empty_validator": "validate_comebin_empty_result",
        "downstream_effect": "propagate-binner-outcome",
        "member_policy": "counted",
        "validator": "bins-dir",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "05c_comebin_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 06: 06_refinement
    # --------------------------------------------------------------------------
    {
        "stage_id": "06_refinement",
        "product_id": "06_refinement_root_dir",
        "relative_path": "06_refinement",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "contains_products": [
            "06_refinement_refined_bins",
            "06_refinement_stats",
            "06_refinement_work_files",
        ],
    },
    {
        "stage_id": "06_refinement",
        "product_id": "06_refinement_refined_bins",
        "relative_path": "06_refinement/metawrap_<completeness>_<contamination>_bins",
        "path_kind": "directory",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "valid-empty-with-marker",
        "empty_marker_required": True,
        "empty_marker_schema": "metanexus.empty-result.v1",
        "allowed_empty_outcomes": ["VALID_EMPTY", "NOT_APPLICABLE"],
        "allowed_reason_codes": ["NO_REFINED_BIN_SELECTED", "NO_UPSTREAM_BINS"],
        "empty_validator": "validate_refinement_empty_result",
        "downstream_effect": "skip-mag-descendants-on-empty",
        "member_policy": "counted",
        "validator": "bins-dir",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "06_refinement_root_dir",
        "notes": "Default metawrap_50_10_bins; parameterized by METAWRAP_COMPLETENESS and METAWRAP_CONTAMINATION.",
    },
    {
        "stage_id": "06_refinement",
        "product_id": "06_refinement_stats",
        "relative_path": "06_refinement/metawrap_<completeness>_<contamination>_bins.stats",
        "path_kind": "file",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "06_refinement_root_dir",
    },
    {
        "stage_id": "06_refinement",
        "product_id": "06_refinement_work_files",
        "relative_path": "06_refinement/work_files",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-temporary",
        "publication_class": "temporary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "temporary-artifact",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "06_refinement_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 07: 07_reassembly
    # --------------------------------------------------------------------------
    {
        "stage_id": "07_reassembly",
        "product_id": "07_reassembly_root_dir",
        "relative_path": "07_reassembly",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "contains_products": [
            "07_reassembly_bins",
            "07_reassembly_stats",
            "07_reassembly_work_files",
        ],
    },
    {
        "stage_id": "07_reassembly",
        "product_id": "07_reassembly_bins",
        "relative_path": "07_reassembly/reassembled_bins",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "counted",
        "validator": "bins-dir",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "07_reassembly_root_dir",
    },
    {
        "stage_id": "07_reassembly",
        "product_id": "07_reassembly_stats",
        "relative_path": "07_reassembly/reassembled_bins.stats",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "07_reassembly_root_dir",
    },
    {
        "stage_id": "07_reassembly",
        "product_id": "07_reassembly_work_files",
        "relative_path": "07_reassembly/work_files",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-temporary",
        "publication_class": "temporary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "temporary-artifact",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "07_reassembly_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 08: 08_checkm2
    # --------------------------------------------------------------------------
    {
        "stage_id": "08_checkm2",
        "product_id": "08_checkm2_root_dir",
        "relative_path": "08_checkm2",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "contains_products": [
            "08_checkm2_quality_report",
            "08_checkm2_diamond_output",
            "08_checkm2_protein_files",
        ],
    },
    {
        "stage_id": "08_checkm2",
        "product_id": "08_checkm2_quality_report",
        "relative_path": "08_checkm2/quality_report.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "single",
        "validator": "checkm2-tsv",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "08_checkm2_root_dir",
    },
    {
        "stage_id": "08_checkm2",
        "product_id": "08_checkm2_diamond_output",
        "relative_path": "08_checkm2/diamond_output",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "08_checkm2_root_dir",
    },
    {
        "stage_id": "08_checkm2",
        "product_id": "08_checkm2_protein_files",
        "relative_path": "08_checkm2/protein_files",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "08_checkm2_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 09: 09_filter_mags
    # --------------------------------------------------------------------------
    {
        "stage_id": "09_filter_mags",
        "product_id": "09_filter_mags_root_dir",
        "relative_path": "09_mags",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "contains_products": [
            "09_filter_mags_retained_fastas",
            "09_filter_mags_manifest",
        ],
    },
    {
        "stage_id": "09_filter_mags",
        "product_id": "09_filter_mags_retained_fastas",
        "relative_path": "09_mags/*.fa",
        "path_kind": "file-set",
        "path_expression": "glob",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "valid-empty-with-marker",
        "empty_marker_required": True,
        "empty_marker_schema": "metanexus.empty-result.v1",
        "allowed_empty_outcomes": ["VALID_EMPTY"],
        "allowed_reason_codes": ["NO_MAG_PASSED_FILTERS"],
        "empty_validator": "validate_filter_mags_empty_result",
        "downstream_effect": "skip-retained-mag-descendants-on-empty",
        "member_policy": "counted",
        "validator": "retained-mags-dir",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "09_filter_mags_root_dir",
    },
    {
        "stage_id": "09_filter_mags",
        "product_id": "09_filter_mags_manifest",
        "relative_path": "09_mags/mag_filter_manifest.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "single",
        "validator": "mag-filter-manifest",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "09_filter_mags_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 10: 10_gtdbtk
    # --------------------------------------------------------------------------
    {
        "stage_id": "10_gtdbtk",
        "product_id": "10_gtdbtk_root_dir",
        "relative_path": "10_gtdbtk",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "contains_products": [
            "10_gtdbtk_bac120_summary",
            "10_gtdbtk_ar53_summary",
            "10_gtdbtk_classify_dir",
            "10_gtdbtk_align_dir",
            "10_gtdbtk_identify_dir",
            "10_gtdbtk_tmp_dir",
        ],
    },
    {
        "stage_id": "10_gtdbtk",
        "product_id": "10_gtdbtk_bac120_summary",
        "relative_path": "10_gtdbtk/gtdbtk.bac120.summary.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": False,
        "empty_policy": "empty-valid",
        "member_policy": "single",
        "validator": "gtdbtk-tsv",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "10_gtdbtk_root_dir",
        "notes": "Bacterial GTDB-Tk summary; validate_step_products requires at least one of bac120 or ar53 to be valid and non-empty.",
    },
    {
        "stage_id": "10_gtdbtk",
        "product_id": "10_gtdbtk_ar53_summary",
        "relative_path": "10_gtdbtk/gtdbtk.ar53.summary.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": False,
        "empty_policy": "empty-valid",
        "member_policy": "single",
        "validator": "gtdbtk-tsv",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "10_gtdbtk_root_dir",
        "notes": "Archaeal GTDB-Tk summary; validate_step_products requires at least one of bac120 or ar53 to be valid and non-empty.",
    },
    {
        "stage_id": "10_gtdbtk",
        "product_id": "10_gtdbtk_classify_dir",
        "relative_path": "10_gtdbtk/classify",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "10_gtdbtk_root_dir",
    },
    {
        "stage_id": "10_gtdbtk",
        "product_id": "10_gtdbtk_align_dir",
        "relative_path": "10_gtdbtk/align",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "10_gtdbtk_root_dir",
    },
    {
        "stage_id": "10_gtdbtk",
        "product_id": "10_gtdbtk_identify_dir",
        "relative_path": "10_gtdbtk/identify",
        "path_kind": "directory-tree",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "none",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "10_gtdbtk_root_dir",
    },
    {
        "stage_id": "10_gtdbtk",
        "product_id": "10_gtdbtk_tmp_dir",
        "relative_path": "10_gtdbtk/tmp",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-temporary",
        "publication_class": "temporary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "open",
        "validator": "temporary-artifact",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": False,
        "parent_product_id": "10_gtdbtk_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 11: 11_coverm
    # --------------------------------------------------------------------------
    {
        "stage_id": "11_coverm",
        "product_id": "11_coverm_root_dir",
        "relative_path": "11_abundance",
        "path_kind": "directory",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "auxiliary",
        "required": False,
        "empty_policy": "not-applicable",
        "member_policy": "closed",
        "validator": "none",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": False,
        "contains_products": ["11_coverm_abundance_tables"],
    },
    {
        "stage_id": "11_coverm",
        "product_id": "11_coverm_abundance_tables",
        "relative_path": "11_abundance/abundance_<sample>.tsv",
        "path_kind": "file-set",
        "path_expression": "template",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "counted",
        "validator": "coverm-abundance-tsv",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "11_coverm_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 12a: 12a_taxonomy_summary
    # --------------------------------------------------------------------------
    {
        "stage_id": "12a_taxonomy_summary",
        "product_id": "12a_taxonomy_summary_tsv",
        "relative_path": "12_summary/taxonomy_summary.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "single",
        "validator": "summary-tsv",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "pipeline_summary_root_dir",
    },
    {
        "stage_id": "12a_taxonomy_summary",
        "product_id": "12a_taxonomy_summary_meta",
        "relative_path": "12_summary/taxonomy_summary.meta.json",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "metadata",
        "required": True,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "summary-meta-json",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "pipeline_summary_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 12b: 12b_mag_summary
    # --------------------------------------------------------------------------
    {
        "stage_id": "12b_mag_summary",
        "product_id": "12b_mag_summary_tsv",
        "relative_path": "12_summary/mag_summary.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "single",
        "validator": "summary-tsv",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "pipeline_summary_root_dir",
    },
    {
        "stage_id": "12b_mag_summary",
        "product_id": "12b_mag_summary_meta",
        "relative_path": "12_summary/mag_summary.meta.json",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "metadata",
        "required": True,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "summary-meta-json",
        "cleanup_scope": "stage-and-descendants",
        "checkpoint_relevant": True,
        "parent_product_id": "pipeline_summary_root_dir",
    },
    # --------------------------------------------------------------------------
    # Stage 12c: 12c_run_overview
    # --------------------------------------------------------------------------
    {
        "stage_id": "12c_run_overview",
        "product_id": "12c_run_overview_tsv",
        "relative_path": "12_summary/run_overview.tsv",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "final",
        "required": True,
        "empty_policy": "nonempty-required",
        "member_policy": "single",
        "validator": "summary-tsv",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": True,
        "parent_product_id": "pipeline_summary_root_dir",
    },
    {
        "stage_id": "12c_run_overview",
        "product_id": "12c_run_overview_meta",
        "relative_path": "12_summary/run_overview.meta.json",
        "path_kind": "file",
        "path_expression": "literal",
        "ownership": "pipeline-owned",
        "publication_class": "metadata",
        "required": True,
        "empty_policy": "not-applicable",
        "member_policy": "single",
        "validator": "summary-meta-json",
        "cleanup_scope": "stage-only",
        "checkpoint_relevant": True,
        "parent_product_id": "pipeline_summary_root_dir",
    },
    # --------------------------------------------------------------------------
    # Checkpoints (.checkpoints/<stage>.done & .checkpoints/<stage>.config)
    # --------------------------------------------------------------------------
    *_make_checkpoint_products(),
]


def _has_forbidden_path_chars(path_str: str) -> bool:
    return any(ch in path_str for ch in _FORBIDDEN_PATH_CHARS)


def _split_clean_components(path_str: str) -> List[str]:
    norm = os.path.normpath(path_str)
    parts: List[str] = []
    while True:
        head, tail = os.path.split(norm)
        if tail:
            parts.append(tail)
            norm = head
        else:
            if head:
                parts.append(head)
            break
    parts.reverse()
    return parts


def _is_component_strict_ancestor(ancestor_parts: Tuple[str, ...], descendant_parts: Tuple[str, ...]) -> bool:
    return (
        len(descendant_parts) > len(ancestor_parts)
        and descendant_parts[: len(ancestor_parts)] == ancestor_parts
    )


def validate_declared_output_path(relative_path: Any) -> str:
    """Validate a declared registry relative_path against traversal, root, .git, NUL, and line breaks."""
    if not isinstance(relative_path, str):
        fail_invariant(f"Declared output path must be a string, got {relative_path!r}")
    if _has_forbidden_path_chars(relative_path):
        fail_invariant(f"Declared output path contains forbidden NUL or line-break characters: {relative_path!r}")
    if not relative_path or not relative_path.strip():
        fail_invariant(f"Declared output path cannot be empty: {relative_path!r}")
    if relative_path.startswith("/") or relative_path.startswith("\\") or os.path.isabs(relative_path):
        fail_invariant(f"Declared output path must be relative, not absolute: {relative_path!r}")
    if relative_path == ".":
        fail_invariant("Declared output path cannot be OUTDIR root '.'")

    parts = relative_path.split("/")
    for seg in parts:
        if seg == "":
            fail_invariant(f"Declared output path contains empty segment or trailing slash: {relative_path!r}")
        if seg == ".":
            fail_invariant(f"Declared output path contains '.' segment: {relative_path!r}")
        if seg == "..":
            fail_invariant(f"Declared output path contains traversal '..' segment: {relative_path!r}")
        if seg == ".git":
            fail_invariant(f"Declared output path cannot reference '.git': {relative_path!r}")
    return relative_path


def _check_existing_ancestors_within_outdir(outdir_real: str, candidate_abs: str) -> bool:
    """Return False if any existing intermediate parent directory is a symlink escaping outdir_real."""
    outdir_parts = tuple(_split_clean_components(outdir_real))
    cand_parent = os.path.dirname(candidate_abs)
    if cand_parent == os.path.normpath(os.path.abspath(outdir_real)):
        return True
    parent_real = os.path.realpath(cand_parent)
    parent_parts = tuple(_split_clean_components(parent_real))
    return parent_parts == outdir_parts or _is_component_strict_ancestor(outdir_parts, parent_parts)


def path_is_inside_outdir(outdir: Any, candidate_path: Any) -> bool:
    """Return True iff candidate_path is strictly inside outdir using path-component containment."""
    try:
        outdir_str = os.fspath(outdir)
        cand_str = os.fspath(candidate_path)
    except TypeError:
        return False

    if not isinstance(outdir_str, str) or not isinstance(cand_str, str):
        return False
    if not outdir_str or not outdir_str.strip() or not cand_str or not cand_str.strip():
        return False
    if _has_forbidden_path_chars(outdir_str) or _has_forbidden_path_chars(cand_str):
        return False

    raw_parts = [p for p in cand_str.split("/") if p != ""]
    if any(p == ".." or p == ".git" for p in raw_parts):
        return False
    if cand_str == "." or (not os.path.isabs(cand_str) and raw_parts == ["."]):
        return False

    outdir_abs = os.path.normpath(os.path.abspath(outdir_str))
    if os.path.isabs(cand_str):
        cand_abs = os.path.normpath(cand_str)
    else:
        cand_abs = os.path.normpath(os.path.join(outdir_abs, cand_str))

    outdir_abs_parts = tuple(_split_clean_components(outdir_abs))
    cand_abs_parts = tuple(_split_clean_components(cand_abs))
    if not _is_component_strict_ancestor(outdir_abs_parts, cand_abs_parts):
        return False
    if any(p == ".git" for p in cand_abs_parts[len(outdir_abs_parts) :]):
        return False

    outdir_real = os.path.realpath(outdir_abs)
    cand_abs_rebased = os.path.join(outdir_real, *cand_abs_parts[len(outdir_abs_parts) :])
    return _check_existing_ancestors_within_outdir(outdir_real, cand_abs_rebased)


def symlink_target_is_inside_outdir(outdir: Any, link_path: Any) -> bool:
    """Return True iff the resolved symlink target of link_path lies strictly inside outdir."""
    try:
        outdir_str = os.fspath(outdir)
        link_str = os.fspath(link_path)
    except TypeError:
        return False
    if not path_is_inside_outdir(outdir_str, link_str):
        return False
    if _has_forbidden_path_chars(link_str):
        return False
    outdir_real = os.path.realpath(os.path.abspath(outdir_str))
    target_real = os.path.realpath(link_str)
    outdir_parts = tuple(_split_clean_components(outdir_real))
    target_parts = tuple(_split_clean_components(target_real))
    return _is_component_strict_ancestor(outdir_parts, target_parts) and ".git" not in target_parts[len(outdir_parts) :]


def canonical_output_path(outdir: Any, relative_path: Any) -> str:
    """Resolve relative_path inside outdir without dereferencing a leaf symlink into external targets."""
    try:
        outdir_str = os.fspath(outdir)
        rel_raw = os.fspath(relative_path)
    except TypeError as exc:
        fail_invariant(f"Invalid path type for canonical_output_path: {exc}")
        raise

    if not isinstance(outdir_str, str) or not outdir_str.strip() or _has_forbidden_path_chars(outdir_str):
        fail_invariant(f"Invalid OUTDIR for canonical_output_path: {outdir_str!r}")

    rel = validate_declared_output_path(rel_raw)
    outdir_real = os.path.realpath(os.path.abspath(outdir_str))
    rel_parts = rel.split("/")
    parent_joined = os.path.join(outdir_real, *rel_parts[:-1]) if len(rel_parts) > 1 else outdir_real
    parent_real = os.path.realpath(parent_joined)
    outdir_parts = tuple(_split_clean_components(outdir_real))
    parent_parts = tuple(_split_clean_components(parent_real))
    if parent_parts != outdir_parts and not _is_component_strict_ancestor(outdir_parts, parent_parts):
        fail_invariant(
            f"Parent directory of '{rel}' escapes OUTDIR '{outdir_real}' via symlink '{parent_real}'"
        )
    candidate = os.path.join(parent_real, rel_parts[-1])
    if not path_is_inside_outdir(outdir_real, candidate):
        fail_invariant(f"Canonical output path '{candidate}' failed OUTDIR containment check")
    return candidate


_PLACEHOLDER_NAME_RE = re.compile(r"\A[a-z][a-z0-9_]*\Z", re.ASCII)
_TEMPLATE_GLOB_CHARS = ("*", "?", "[", "]")
_LITERAL_FORBIDDEN_CHARS = ("*", "?", "<", ">")


def _parse_template_placeholders(relative_path: str) -> List[str]:
    """Parse and strictly validate <placeholder> tokens in a template relative_path."""
    rel = validate_declared_output_path(relative_path)
    for bad_ch in _TEMPLATE_GLOB_CHARS:
        if bad_ch in rel:
            fail_invariant(
                f"Template output path cannot contain glob syntax {bad_ch!r}: {rel!r}"
            )

    placeholders: List[str] = []
    in_ph = False
    buf: List[str] = []
    for ch in rel:
        if ch == "<":
            if in_ph:
                fail_invariant(f"Nested '<' placeholder in template path: {rel!r}")
            in_ph = True
            buf = []
        elif ch == ">":
            if not in_ph:
                fail_invariant(f"Unmatched '>' in template path: {rel!r}")
            name = "".join(buf)
            if not name:
                fail_invariant(f"Empty placeholder '<>' in template path: {rel!r}")
            if not _PLACEHOLDER_NAME_RE.match(name):
                fail_invariant(
                    f"Malformed placeholder '<{name}>' in template path: {rel!r}"
                )
            if name not in ALLOWED_TEMPLATE_PLACEHOLDERS:
                fail_invariant(
                    f"Unknown placeholder '<{name}>' not in closed vocabulary {sorted(ALLOWED_TEMPLATE_PLACEHOLDERS)}: {rel!r}"
                )
            placeholders.append(name)
            in_ph = False
            buf = []
        elif in_ph:
            buf.append(ch)

    if in_ph:
        fail_invariant(f"Unclosed '<' placeholder in template path: {rel!r}")
    if not placeholders:
        fail_invariant(
            f"Path declared with path_expression='template' must contain at least one placeholder: {rel!r}"
        )
    return placeholders


def _validate_glob_brackets(leaf_pattern: str, full_rel: str) -> None:
    """Validate bracket expressions [...] in a glob leaf pattern without expanding."""
    i = 0
    n = len(leaf_pattern)
    while i < n:
        ch = leaf_pattern[i]
        if ch == "]":
            fail_invariant(f"Unmatched ']' in glob pattern: {full_rel!r}")
        if ch == "[":
            j = i + 1
            if j >= n:
                fail_invariant(f"Unclosed '[' bracket expression in glob pattern: {full_rel!r}")
            if leaf_pattern[j] in ("!", "^"):
                j += 1
            if j >= n:
                fail_invariant(f"Empty negated bracket expression in glob pattern: {full_rel!r}")
            if leaf_pattern[j] == "]":
                fail_invariant(f"Empty bracket expression '[]' in glob pattern: {full_rel!r}")
            closed = False
            inner_chars: List[str] = []
            while j < n:
                c = leaf_pattern[j]
                if c == "[":
                    fail_invariant(f"Nested '[' in glob bracket expression: {full_rel!r}")
                if c == "]":
                    closed = True
                    break
                inner_chars.append(c)
                j += 1
            if not closed or not inner_chars:
                fail_invariant(f"Malformed bracket expression in glob pattern: {full_rel!r}")
            # Check explicit a-b range ordering
            k = 0
            while k < len(inner_chars):
                if k + 2 < len(inner_chars) and inner_chars[k + 1] == "-":
                    if ord(inner_chars[k]) > ord(inner_chars[k + 2]):
                        fail_invariant(f"Reversed range in glob bracket expression: {full_rel!r}")
                    k += 3
                else:
                    k += 1
            i = j + 1
            continue
        i += 1


def _validate_glob_pattern(relative_path: str, path_kind: str, pid: str) -> str:
    """Validate a declarative glob pattern and return its literal parent root."""
    if path_kind != "file-set":
        fail_invariant(
            f"Product '{pid}' uses path_expression='glob' with path_kind='{path_kind}' (only 'file-set' is allowed)"
        )
    rel = validate_declared_output_path(relative_path)
    if "**" in rel:
        fail_invariant(f"Recursive '**' glob pattern is forbidden for '{pid}': {rel!r}")
    if "<" in rel or ">" in rel:
        fail_invariant(f"Glob pattern cannot mix template '<...>' placeholders for '{pid}': {rel!r}")

    parts = rel.split("/")
    if len(parts) < 2:
        fail_invariant(
            f"Root-level glob pattern without a safe literal parent root is forbidden for '{pid}': {rel!r}"
        )
    parent_parts = parts[:-1]
    leaf = parts[-1]
    for seg in parent_parts:
        if any(ch in _TEMPLATE_GLOB_CHARS for ch in seg):
            fail_invariant(
                f"Glob pattern parent root must be purely literal for '{pid}': {rel!r}"
            )
    if not any(ch in _TEMPLATE_GLOB_CHARS for ch in leaf):
        fail_invariant(
            f"Product '{pid}' declares path_expression='glob' without glob syntax in leaf: {rel!r}"
        )
    _validate_glob_brackets(leaf, rel)
    return "/".join(parent_parts)


_TEMPLATE_VALUE_FORBIDDEN_CHARS: Tuple[str, ...] = ("<", ">", "*", "?", "[", "]", "/", "\\")
_RENDERED_LITERAL_FORBIDDEN_CHARS: Tuple[str, ...] = ("<", ">", "*", "?", "[", "]")


def substitute_output_template(product: Dict[str, Any], values: Dict[str, str]) -> str:
    """Pure read-only template substitution for a registry product.

    Validates registered per-product placeholder policy, exact expected
    placeholders, literal-safe replacement values, rendered literal safety,
    and contractual parent-root containment without inspecting the filesystem.
    """
    if not isinstance(product, dict):
        fail_invariant(f"substitute_output_template expects a product dict, got {type(product).__name__}")
    if not isinstance(values, dict):
        fail_invariant(f"substitute_output_template expects a dict of values, got {type(values).__name__}")

    rel = validate_declared_output_path(product.get("relative_path"))
    path_expr = product.get("path_expression")
    if not isinstance(path_expr, str) or path_expr not in PATH_EXPRESSION_TYPES:
        fail_invariant(f"Invalid path_expression {path_expr!r} for product {product.get('product_id')!r}")

    if path_expr == "glob":
        fail_invariant(
            f"Cannot substitute template values into glob product '{product.get('product_id', rel)}'"
        )
    if path_expr == "literal":
        if values:
            fail_invariant(
                f"Literal product '{product.get('product_id', rel)}' cannot accept template values {sorted(values.keys())}"
            )
        for bad_ch in _LITERAL_FORBIDDEN_CHARS:
            if bad_ch in rel:
                fail_invariant(f"Literal product path contains forbidden character {bad_ch!r}: {rel!r}")
        return rel

    pid = product.get("product_id")
    if not isinstance(pid, str) or not pid or pid not in ALLOWED_TEMPLATE_PLACEHOLDERS_BY_PRODUCT:
        fail_invariant(
            f"Template product {pid!r} is not listed in ALLOWED_TEMPLATE_PLACEHOLDERS_BY_PRODUCT"
        )

    placeholders = _parse_template_placeholders(rel)
    allowed_counts = ALLOWED_TEMPLATE_PLACEHOLDERS_BY_PRODUCT[pid]

    counts: Dict[str, int] = {}
    for ph in placeholders:
        if ph not in allowed_counts:
            fail_invariant(
                f"Placeholder '<{ph}>' is not allowed for product '{pid}' (allowed: {sorted(allowed_counts)})"
            )
        counts[ph] = counts.get(ph, 0) + 1
        if counts[ph] > allowed_counts[ph]:
            fail_invariant(
                f"Unapproved repeated placeholder '<{ph}>' in product '{pid}'"
            )

    if counts != allowed_counts:
        fail_invariant(
            f"Template product '{pid}' placeholders {counts} do not match exact expected policy {allowed_counts}"
        )

    extra_keys = set(values.keys()) - set(counts.keys())
    if extra_keys:
        fail_invariant(
            f"Unexpected template placeholder values {sorted(extra_keys)} for product '{pid}'"
        )

    clean_values: Dict[str, str] = {}
    for ph in counts:
        if ph not in values:
            fail_invariant(f"Missing replacement value for placeholder '<{ph}>' in product '{pid}'")
        val = values[ph]
        if not isinstance(val, str):
            fail_invariant(f"Replacement value for '<{ph}>' must be a string, got {type(val).__name__}")
        if not val or not val.strip():
            fail_invariant(f"Replacement value for '<{ph}>' cannot be empty or whitespace-only")
        if _has_forbidden_path_chars(val):
            fail_invariant(f"Replacement value for '<{ph}>' contains forbidden NUL or line-break characters")
        for bad_ch in _TEMPLATE_VALUE_FORBIDDEN_CHARS:
            if bad_ch in val:
                fail_invariant(
                    f"Replacement value for '<{ph}>' contains forbidden syntax character {bad_ch!r}: {val!r}"
                )
        if val in {".", "..", ".git"}:
            fail_invariant(f"Replacement value for '<{ph}>' cannot be traversal or '.git' segment: {val!r}")
        clean_values[ph] = val

    rendered = re.sub(r"<([a-z][a-z0-9_]*)>", lambda m: clean_values[m.group(1)], rel)
    for bad_ch in _RENDERED_LITERAL_FORBIDDEN_CHARS:
        if bad_ch in rendered:
            fail_invariant(
                f"Rendered template path for '{pid}' still contains placeholder or glob syntax {bad_ch!r}: {rendered!r}"
            )

    rendered = validate_declared_output_path(rendered)
    rendered_parts = tuple(rendered.split("/"))

    # Verify rendered path remains strictly beneath template's literal parent root
    if "/" in rel:
        rel_parent_parts = tuple(rel.split("/")[:-1])
        if not _is_component_strict_ancestor(rel_parent_parts, rendered_parts):
            fail_invariant(
                f"Rendered template path '{rendered}' escaped template parent root '{'/'.join(rel_parent_parts)}'"
            )

    # Verify rendered path remains strictly beneath product's contractual registered parent root
    by_id = {entry["product_id"]: entry for entry in AUTHORITATIVE_OUTPUT_REGISTRY}
    reg_entry = by_id.get(pid)
    if reg_entry is not None:
        if reg_entry.get("path_expression") != "template":
            fail_invariant(f"Registered product '{pid}' is not a template product")
        parent_id = reg_entry.get("parent_product_id")
        if parent_id is not None and parent_id in by_id:
            parent_rel = by_id[parent_id]["relative_path"]
            parent_parts = tuple(parent_rel.split("/"))
            if not _is_component_strict_ancestor(parent_parts, rendered_parts):
                fail_invariant(
                    f"Rendered template path '{rendered}' escaped contractual parent root '{parent_rel}' for '{pid}'"
                )

    return rendered


def _is_global_log_path(relative_path: str) -> bool:
    parts = relative_path.split("/")
    return parts[0] in {"logs", ".cleanup"} or relative_path in {
        "resume_plan.tsv",
        "run_status.tsv",
        ".metanexus-run.lock",
    }


def _validate_unresolved_allowlist(
    allowlist: List[Dict[str, str]],
    products_by_id: Dict[str, Dict[str, Any]],
) -> Set[str]:
    if not isinstance(allowlist, list):
        fail_invariant("F09A_UNRESOLVED_EMPTY_POLICIES must be a list")
    seen: Set[str] = set()
    product_ids_in_order: List[str] = []
    for entry in allowlist:
        if not isinstance(entry, dict):
            fail_invariant("Unresolved empty policy allowlist entry must be a dict")
        expected_keys = {"product_id", "justification", "planned_resolution_phase"}
        if set(entry.keys()) != expected_keys:
            fail_invariant(
                f"Unresolved empty policy entry must have exact keys {sorted(expected_keys)}, got {sorted(entry.keys())}"
            )
        pid = entry["product_id"]
        if not isinstance(pid, str) or not pid.strip() or pid in seen:
            fail_invariant(f"Invalid or duplicate product_id {pid!r} in F09A_UNRESOLVED_EMPTY_POLICIES")
        for fld in ("justification", "planned_resolution_phase"):
            if not isinstance(entry[fld], str) or not entry[fld].strip():
                fail_invariant(f"Unresolved empty policy entry '{pid}' missing non-empty '{fld}'")
        if pid not in products_by_id:
            fail_invariant(f"F09A_UNRESOLVED_EMPTY_POLICIES references unknown product_id '{pid}'")
        prod = products_by_id[pid]
        if prod["publication_class"] != "final":
            fail_invariant(f"Allowlisted unresolved product '{pid}' must have publication_class='final'")
        if prod["empty_policy"] != "valid-empty-with-marker":
            fail_invariant(
                f"F-09D resolved product '{pid}' has empty_policy='{prod['empty_policy']}' (expected 'valid-empty-with-marker')"
            )
        seen.add(pid)
        product_ids_in_order.append(pid)

    if product_ids_in_order != sorted(product_ids_in_order):
        fail_invariant("F09A_UNRESOLVED_EMPTY_POLICIES must be sorted deterministically by product_id")
    return seen


_STAGE_SPECIFIC_EXECUTED_EMPTY_REASON: Dict[str, str] = {
    "05a_vamb": "NO_VAMB_BIN_SELECTED",
    "05b_metabinner": "NO_METABINNER_BIN_SELECTED",
    "05c_comebin": "NO_COMEBIN_BIN_SELECTED",
    "06_refinement": "NO_REFINED_BIN_SELECTED",
    "09_filter_mags": "NO_MAG_PASSED_FILTERS",
}


def _validate_structured_empty_policy_entry(
    entry: Dict[str, Any],
    validator_registry: Dict[str, Dict[str, Any]],
    stage_registry: List[Dict[str, Any]],
) -> None:
    """Validate structured F-09D empty policy fields on a registry product entry."""
    pid = entry["product_id"]
    sid = entry["stage_id"]
    empty_pol = entry["empty_policy"]
    structured_field_names = (
        "empty_marker_required",
        "empty_marker_schema",
        "allowed_empty_outcomes",
        "allowed_reason_codes",
        "empty_validator",
        "downstream_effect",
    )

    if empty_pol == "unresolved":
        fail_invariant(
            f"Product '{pid}' retains unresolved empty_policy='unresolved'; all deferred empty policies must be resolved in F-09D"
        )

    if empty_pol != "valid-empty-with-marker":
        for sf in structured_field_names:
            if sf in entry and entry[sf] is not None:
                fail_invariant(
                    f"Product '{pid}' with empty_policy='{empty_pol}' cannot set structured F-09D field '{sf}'"
                )
        return

    if entry["publication_class"] != "final":
        fail_invariant(
            f"Product '{pid}' with empty_policy='valid-empty-with-marker' must have publication_class='final'"
        )
    for sf in structured_field_names:
        if sf not in entry:
            fail_invariant(
                f"Product '{pid}' with empty_policy='valid-empty-with-marker' is missing required policy field '{sf}'"
            )

    if entry["empty_marker_required"] is not True:
        fail_invariant(
            f"Product '{pid}' with empty_policy='valid-empty-with-marker' must declare empty_marker_required=True"
        )
    if entry["empty_marker_schema"] != EMPTY_MARKER_SCHEMA_VERSION:
        fail_invariant(
            f"Product '{pid}' declares unknown empty_marker_schema {entry['empty_marker_schema']!r} "
            f"(expected {EMPTY_MARKER_SCHEMA_VERSION!r})"
        )

    outcomes = entry["allowed_empty_outcomes"]
    if (
        not isinstance(outcomes, list)
        or not outcomes
        or not is_ordered_and_unique(outcomes)
        or any(not isinstance(o, str) or o not in MARKER_ELIGIBLE_OUTCOMES for o in outcomes)
    ):
        fail_invariant(
            f"Product '{pid}' allowed_empty_outcomes must be a non-empty unique list from {sorted(MARKER_ELIGIBLE_OUTCOMES)}, got {outcomes!r}"
        )

    reasons = entry["allowed_reason_codes"]
    if (
        not isinstance(reasons, list)
        or not reasons
        or not is_ordered_and_unique(reasons)
        or any(not isinstance(r, str) or r not in EMPTY_RESULT_REASON_CODES_SET for r in reasons)
    ):
        fail_invariant(
            f"Product '{pid}' allowed_reason_codes must be a non-empty unique list from closed reason codes, got {reasons!r}"
        )

    exp_exec_reason = _STAGE_SPECIFIC_EXECUTED_EMPTY_REASON.get(sid)
    for rcode in reasons:
        if rcode in EXECUTED_EMPTY_REASON_CODES:
            if "VALID_EMPTY" not in outcomes:
                fail_invariant(
                    f"Product '{pid}' allows executed-empty reason '{rcode}' without 'VALID_EMPTY' in allowed_empty_outcomes"
                )
            if rcode != exp_exec_reason:
                fail_invariant(
                    f"Product '{pid}' in stage '{sid}' cannot allow incompatible executed-empty reason '{rcode}' (expected {exp_exec_reason!r})"
                )
        elif rcode in SKIPPED_NOT_APPLICABLE_REASON_CODES:
            if "NOT_APPLICABLE" not in outcomes:
                fail_invariant(
                    f"Product '{pid}' allows not-applicable reason '{rcode}' without 'NOT_APPLICABLE' in allowed_empty_outcomes"
                )

    if "VALID_EMPTY" in outcomes and not any(r in EXECUTED_EMPTY_REASON_CODES for r in reasons):
        fail_invariant(
            f"Product '{pid}' allows outcome 'VALID_EMPTY' but declares no executed-empty reason code"
        )
    if "NOT_APPLICABLE" in outcomes and not any(r in SKIPPED_NOT_APPLICABLE_REASON_CODES for r in reasons):
        fail_invariant(
            f"Product '{pid}' allows outcome 'NOT_APPLICABLE' but declares no not-applicable reason code"
        )

    emp_val = entry["empty_validator"]
    if not isinstance(emp_val, str) or emp_val not in validator_registry:
        fail_invariant(f"Product '{pid}' references unknown empty_validator {emp_val!r}")
    emp_val_spec = validator_registry[emp_val]
    if emp_val_spec.get("kind") != "f09d-empty-validator":
        fail_invariant(
            f"Product '{pid}' empty_validator '{emp_val}' must have kind='f09d-empty-validator'"
        )
    if entry["path_kind"] not in emp_val_spec.get("compatible_path_kinds", []):
        fail_invariant(
            f"Product '{pid}' empty_validator '{emp_val}' is incompatible with path_kind '{entry['path_kind']}'"
        )

    deff = entry["downstream_effect"]
    if not isinstance(deff, str) or deff not in ALLOWED_DOWNSTREAM_EFFECTS:
        fail_invariant(
            f"Product '{pid}' declares invalid downstream_effect {deff!r} (allowed: {sorted(ALLOWED_DOWNSTREAM_EFFECTS)})"
        )
    descendants = [s for s in _compute_affected_stages(sid, True, stage_registry) if s != sid]
    if not descendants:
        fail_invariant(
            f"Product '{pid}' declares downstream_effect='{deff}' on stage '{sid}' with no F-08 descendants"
        )


def _validate_dynamic_output_allowlist(
    allowlist: List[Dict[str, Any]],
    products_by_id: Dict[str, Dict[str, Any]],
    stage_by_id: Dict[str, Dict[str, Any]],
) -> None:
    if not isinstance(allowlist, list) or not allowlist:
        fail_invariant("F09A_DYNAMIC_OUTPUT_ALLOWLIST must be a non-empty list")
    expected_keys = {"stage_id", "construct", "expected_product_ids", "reason", "verification_method"}
    forbidden_whole_funcs = {stg["execution_function"] for stg in stage_by_id.values()} | {
        "mark_done",
        "validate_step_products",
        "checkpoint_config_manifest",
        "clean_stage_outputs",
        "stage_primary_output",
        "stage_materialization_plan",
    }
    seen_pairs: Set[Tuple[str, str]] = set()
    order_keys: List[Tuple[str, str]] = []
    for entry in allowlist:
        if not isinstance(entry, dict):
            fail_invariant("Dynamic output allowlist entry must be a dict")
        if set(entry.keys()) != expected_keys:
            fail_invariant(
                f"Dynamic output allowlist entry must have exact keys {sorted(expected_keys)}, got {sorted(entry.keys())}"
            )
        sid = entry["stage_id"]
        if not isinstance(sid, str) or sid == PIPELINE_SCOPE_ID or sid not in stage_by_id:
            fail_invariant(f"Dynamic output allowlist entry references invalid stage_id {sid!r}")
        construct = entry["construct"]
        if not isinstance(construct, str) or not construct.strip():
            fail_invariant(f"Dynamic output allowlist entry for '{sid}' has empty construct")
        if construct in {"*", "**", "all", "*.*"} or "*" in construct or "?" in construct:
            fail_invariant(f"Global wildcard construct {construct!r} is forbidden in F09A_DYNAMIC_OUTPUT_ALLOWLIST")
        if construct in forbidden_whole_funcs:
            fail_invariant(f"Whole-function exclusion {construct!r} is forbidden in F09A_DYNAMIC_OUTPUT_ALLOWLIST")
        pair = (sid, construct)
        if pair in seen_pairs:
            fail_invariant(f"Duplicate dynamic allowlist entry {pair!r}")
        seen_pairs.add(pair)
        order_keys.append(pair)

        for fld in ("reason", "verification_method"):
            if not isinstance(entry[fld], str) or not entry[fld].strip():
                fail_invariant(f"Dynamic output allowlist entry '{sid}:{construct}' missing non-empty '{fld}'")

        exp_pids = entry["expected_product_ids"]
        if not isinstance(exp_pids, list) or not exp_pids or not is_ordered_and_unique(exp_pids):
            fail_invariant(f"Dynamic allowlist entry '{sid}:{construct}' expected_product_ids must be non-empty unique list")
        for pid in exp_pids:
            if not isinstance(pid, str) or pid not in products_by_id:
                fail_invariant(f"Dynamic allowlist entry '{sid}:{construct}' references unknown product_id {pid!r}")
            if products_by_id[pid]["stage_id"] != sid:
                fail_invariant(
                    f"Dynamic allowlist entry '{sid}:{construct}' references product '{pid}' belonging to '{products_by_id[pid]['stage_id']}'"
                )

    if order_keys != sorted(order_keys):
        fail_invariant("F09A_DYNAMIC_OUTPUT_ALLOWLIST must be sorted deterministically by (stage_id, construct)")


def validate_output_registry(
    registry: Optional[List[Dict[str, Any]]] = None,
    *,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    unresolved_allowlist: Optional[List[Dict[str, str]]] = None,
    dynamic_allowlist: Optional[List[Dict[str, Any]]] = None,
    template_placeholders_map: Optional[Dict[str, Dict[str, int]]] = None,
    validator_registry: Optional[Dict[str, Dict[str, Any]]] = None,
    bash_script_path: Optional[str] = None,
    bash_script_text: Optional[str] = None,
    summary_script_path: Optional[str] = None,
    summary_script_text: Optional[str] = None,
) -> None:
    """Validate F-09A output-ownership registry invariants. Raises ExecutionPlanInternalError (exit 3)."""
    if registry is None:
        registry = AUTHORITATIVE_OUTPUT_REGISTRY
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY
    if unresolved_allowlist is None:
        unresolved_allowlist = F09A_UNRESOLVED_EMPTY_POLICIES
    if dynamic_allowlist is None:
        dynamic_allowlist = F09A_DYNAMIC_OUTPUT_ALLOWLIST
    if template_placeholders_map is None:
        template_placeholders_map = ALLOWED_TEMPLATE_PLACEHOLDERS_BY_PRODUCT
    if validator_registry is None:
        validator_registry = AUTHORITATIVE_VALIDATOR_REGISTRY

    validate_stage_registry(stage_registry)

    if not isinstance(registry, list) or not registry:
        fail_invariant("Output registry must be a non-empty list")
    if not isinstance(validator_registry, dict) or not validator_registry:
        fail_invariant("Validator registry must be a non-empty dict")

    stage_by_id = {entry["stage_id"]: entry for entry in stage_registry}
    valid_stage_ids = set(stage_by_id.keys())
    allowed_owner_ids = valid_stage_ids | {PIPELINE_SCOPE_ID}

    products_by_id: Dict[str, Dict[str, Any]] = {}
    entries_by_path: Dict[str, List[Dict[str, Any]]] = {}
    stage_analytical_counts: Dict[str, int] = {sid: 0 for sid in valid_stage_ids}
    stage_checkpoints_seen: Dict[str, Set[str]] = {sid: set() for sid in valid_stage_ids}
    glob_roots_to_check: List[Tuple[Dict[str, Any], str]] = []

    for entry in registry:
        if not isinstance(entry, dict):
            fail_invariant("Output registry entry must be a dict")

        keys = set(entry.keys())
        missing = [k for k in REQUIRED_OUTPUT_REGISTRY_FIELDS if k not in keys]
        if missing:
            fail_invariant(f"Output registry entry missing required field(s): {missing}")
        unknown = sorted(keys - ALL_OUTPUT_REGISTRY_FIELDS)
        if unknown:
            fail_invariant(f"Output registry entry contains unknown field(s): {unknown}")

        sid = entry["stage_id"]
        if not isinstance(sid, str) or sid not in allowed_owner_ids:
            fail_invariant(f"Unknown stage_id {sid!r} in output registry")

        pid = entry["product_id"]
        if not isinstance(pid, str) or not _PRODUCT_ID_RE.match(pid):
            fail_invariant(f"Invalid product_id {pid!r} in output registry")
        if pid in products_by_id:
            fail_invariant(f"Duplicate product_id '{pid}' in output registry")

        rel = validate_declared_output_path(entry["relative_path"])

        path_kind = entry["path_kind"]
        if not isinstance(path_kind, str) or path_kind not in OUTPUT_PATH_KINDS:
            fail_invariant(f"Unknown path_kind {path_kind!r} for product '{pid}'")

        path_expr = entry["path_expression"]
        if not isinstance(path_expr, str) or path_expr not in PATH_EXPRESSION_TYPES:
            fail_invariant(f"Unknown path_expression {path_expr!r} for product '{pid}'")

        if path_expr == "literal":
            for bad_ch in _LITERAL_FORBIDDEN_CHARS:
                if bad_ch in rel:
                    fail_invariant(
                        f"Product '{pid}' declares path_expression='literal' but contains forbidden character {bad_ch!r}: {rel!r}"
                    )
        elif path_expr == "template":
            placeholders = _parse_template_placeholders(rel)
            if pid not in template_placeholders_map:
                fail_invariant(
                    f"Template product '{pid}' has no declared per-product placeholder allowance"
                )
            allowed_counts = template_placeholders_map[pid]
            seen_ph_counts: Dict[str, int] = {}
            for ph in placeholders:
                if ph not in allowed_counts:
                    fail_invariant(
                        f"Placeholder '<{ph}>' is not allowed for product '{pid}' (allowed: {sorted(allowed_counts)})"
                    )
                seen_ph_counts[ph] = seen_ph_counts.get(ph, 0) + 1
                if seen_ph_counts[ph] > allowed_counts[ph]:
                    fail_invariant(
                        f"Unapproved repeated placeholder '<{ph}>' ({seen_ph_counts[ph]} > {allowed_counts[ph]}) in product '{pid}'"
                    )
            if seen_ph_counts != allowed_counts:
                fail_invariant(
                    f"Template product '{pid}' placeholders {seen_ph_counts} do not match exact expected allowance {allowed_counts}"
                )
        elif path_expr == "glob":
            literal_root = _validate_glob_pattern(rel, path_kind, pid)
            glob_roots_to_check.append((entry, literal_root))

        ownership = entry["ownership"]
        if not isinstance(ownership, str) or ownership not in OUTPUT_OWNERSHIP_VALUES:
            fail_invariant(f"Unknown ownership {ownership!r} for product '{pid}'")

        pub_class = entry["publication_class"]
        if not isinstance(pub_class, str) or pub_class not in PUBLICATION_CLASSES:
            fail_invariant(f"Unknown publication_class {pub_class!r} for product '{pid}'")

        req = entry["required"]
        if not isinstance(req, bool):
            fail_invariant(f"Field 'required' must be a boolean for product '{pid}'")

        empty_pol = entry["empty_policy"]
        if not isinstance(empty_pol, str) or empty_pol not in EMPTY_POLICIES:
            fail_invariant(f"Unknown empty_policy {empty_pol!r} for product '{pid}'")

        mem_pol = entry["member_policy"]
        if not isinstance(mem_pol, str) or mem_pol not in MEMBER_POLICIES:
            fail_invariant(f"Unknown member_policy {mem_pol!r} for product '{pid}'")

        c_scope = entry["cleanup_scope"]
        if not isinstance(c_scope, str) or c_scope not in CLEANUP_SCOPES:
            fail_invariant(f"Unknown cleanup_scope {c_scope!r} for product '{pid}'")

        ckpt_rel = entry["checkpoint_relevant"]
        if not isinstance(ckpt_rel, bool):
            fail_invariant(f"Field 'checkpoint_relevant' must be a boolean for product '{pid}'")

        val_id = entry["validator"]
        if not isinstance(val_id, str) or val_id not in validator_registry:
            fail_invariant(f"Unknown validator {val_id!r} for product '{pid}'")
        val_spec = validator_registry[val_id]
        if path_kind not in val_spec.get("compatible_path_kinds", []):
            fail_invariant(
                f"Validator '{val_id}' is incompatible with path_kind '{path_kind}' for product '{pid}'"
            )

        if (req or ckpt_rel) and val_id == "none":
            fail_invariant(
                f"Required or checkpoint-relevant product '{pid}' must declare a real validator, not 'none'"
            )
        if val_id == "none" and pub_class != "auxiliary":
            fail_invariant(
                f"validator='none' is allowed only for auxiliary non-checkpoint products ('{pid}' has publication_class='{pub_class}')"
            )

        if pub_class == "final" and empty_pol == "not-applicable":
            fail_invariant(f"Final product '{pid}' must declare an explicit empty_policy (not 'not-applicable')")

        # Enforce closed ownership / publication_class / cleanup_scope matrix
        if pub_class not in OWNERSHIP_PUBLICATION_MATRIX.get(ownership, set()):
            fail_invariant(
                f"Ownership/publication mismatch for '{pid}': ownership='{ownership}' cannot use publication_class='{pub_class}'"
            )
        if c_scope not in OWNERSHIP_CLEANUP_MATRIX.get(ownership, set()):
            fail_invariant(
                f"Ownership/cleanup mismatch for '{pid}': ownership='{ownership}' cannot use cleanup_scope='{c_scope}'"
            )

        if (pub_class == "temporary" or ownership == "pipeline-temporary") and ckpt_rel:
            fail_invariant(f"Temporary product '{pid}' cannot be marked checkpoint_relevant=True")

        if ownership == "log-status" and sid in valid_stage_ids:
            fail_invariant(f"Stage '{sid}' cannot own global log-status product '{pid}'")
        if _is_global_log_path(rel):
            if sid in valid_stage_ids:
                fail_invariant(f"Stage '{sid}' cannot claim ownership over global log/status path '{rel}'")
            if ownership != "log-status":
                fail_invariant(f"Global log/status path '{rel}' must have ownership='log-status'")
            if c_scope != "never":
                fail_invariant(f"Global log/status path '{rel}' must have cleanup_scope='never'")

        if c_scope == "shared":
            sg = entry.get("shared_group")
            if not isinstance(sg, str) or not sg.strip():
                fail_invariant(f"Product '{pid}' with cleanup_scope='shared' must declare non-empty shared_group")
        elif "shared_group" in entry and entry["shared_group"] is not None:
            sg = entry["shared_group"]
            if not isinstance(sg, str) or not sg.strip():
                fail_invariant(f"Invalid shared_group {sg!r} for product '{pid}'")
            fail_invariant(f"Product '{pid}' sets shared_group='{sg}' but cleanup_scope='{c_scope}' (must be 'shared')")

        if "notes" in entry and entry["notes"] is not None and not isinstance(entry["notes"], str):
            fail_invariant(f"Field 'notes' must be a string for product '{pid}'")

        # Checkpoint ownership & naming invariants
        is_ckpt_path = rel.startswith(".checkpoints/")
        if ownership == "checkpoint-metadata" or is_ckpt_path:
            if ownership != "checkpoint-metadata":
                fail_invariant(f"Path '{rel}' under .checkpoints must have ownership='checkpoint-metadata'")
            if pub_class != "metadata":
                fail_invariant(f"Checkpoint metadata '{pid}' must have publication_class='metadata'")
            if rel.endswith(".done") or rel.endswith(".config"):
                fname = rel.rsplit("/", 1)[-1]
                target_stage = fname[:-5] if fname.endswith(".done") else fname[:-7]
                if target_stage not in valid_stage_ids:
                    fail_invariant(f"Checkpoint entry '{rel}' targets unknown stage '{target_stage}'")
                if sid != target_stage:
                    fail_invariant(
                        f"Stage '{sid}' cannot own checkpoint '{rel}' belonging to stage '{target_stage}'"
                    )
                if not ckpt_rel:
                    fail_invariant(f"Checkpoint file '{rel}' must be marked checkpoint_relevant=True")
                stage_checkpoints_seen[sid].add("done" if fname.endswith(".done") else "config")

        if sid in valid_stage_ids and ownership != "checkpoint-metadata":
            stage_analytical_counts[sid] += 1

        products_by_id[pid] = entry
        entries_by_path.setdefault(rel, []).append(entry)

    # Validate glob literal root ownership (same stage or explicitly compatible shared group)
    dir_entries_by_path: Dict[str, List[Dict[str, Any]]] = {}
    for entry in registry:
        if entry["path_kind"] in {"directory", "directory-tree"} and entry["path_expression"] == "literal":
            dir_entries_by_path.setdefault(entry["relative_path"], []).append(entry)

    for glob_entry, literal_root in glob_roots_to_check:
        g_sid = glob_entry["stage_id"]
        g_pid = glob_entry["product_id"]
        root_parts = tuple(literal_root.split("/"))
        # Find deepest registered literal directory equal to or ancestor of literal_root
        best_depth = -1
        best_owners: List[Dict[str, Any]] = []
        for dir_path, dir_list in dir_entries_by_path.items():
            d_parts = tuple(dir_path.split("/"))
            if dir_path == literal_root or _is_component_strict_ancestor(d_parts, root_parts):
                if len(d_parts) > best_depth:
                    best_depth = len(d_parts)
                    best_owners = dir_list
        if not best_owners:
            fail_invariant(
                f"Glob product '{g_pid}' root '{literal_root}' is outside any declared owned root"
            )
        compatible_owner = False
        for owner_ent in best_owners:
            o_sid = owner_ent["stage_id"]
            if o_sid == g_sid:
                if g_sid in _STAGE_OUTPUT_ROOTS:
                    stage_root = _STAGE_OUTPUT_ROOTS[g_sid]
                    sr_parts = tuple(stage_root.split("/"))
                    if literal_root == stage_root or _is_component_strict_ancestor(sr_parts, root_parts):
                        compatible_owner = True
                        break
                else:
                    compatible_owner = True
                    break
            elif (
                o_sid == PIPELINE_SCOPE_ID
                and owner_ent["cleanup_scope"] == "shared"
                and owner_ent.get("shared_group") in COMPATIBLE_SHARED_GROUPS
                and g_sid in COMPATIBLE_SHARED_GROUPS[owner_ent["shared_group"]]
            ):
                compatible_owner = True
                break
        if not compatible_owner:
            fail_invariant(
                f"Glob product '{g_pid}' root '{literal_root}' does not belong to stage '{g_sid}' or a compatible shared group"
            )

    # Validate stage coverage and required checkpoint files
    for sid in valid_stage_ids:
        if stage_analytical_counts[sid] == 0:
            fail_invariant(f"Stage '{sid}' has no analytical products registered in output registry")
        if stage_by_id[sid].get("checkpoint_support") is True:
            seen_ckpt = stage_checkpoints_seen[sid]
            if "done" not in seen_ckpt or "config" not in seen_ckpt:
                fail_invariant(
                    f"Checkpointable stage '{sid}' missing required .done or .config declaration (found: {sorted(seen_ckpt)})"
                )

    # Validate parent_product_id and contains_products relationships
    for pid, entry in products_by_id.items():
        parent_id = entry.get("parent_product_id")
        if parent_id is not None:
            if not isinstance(parent_id, str) or parent_id not in products_by_id:
                fail_invariant(f"Product '{pid}' references unknown parent_product_id {parent_id!r}")
            if parent_id == pid:
                fail_invariant(f"Product '{pid}' cannot reference itself as parent_product_id")
            visited = {pid}
            cur = parent_id
            while cur is not None:
                if cur in visited:
                    fail_invariant(f"Cycle detected in parent_product_id chain starting at '{pid}'")
                visited.add(cur)
                cur = products_by_id[cur].get("parent_product_id")
            p_parts = tuple(products_by_id[parent_id]["relative_path"].split("/"))
            c_parts = tuple(entry["relative_path"].split("/"))
            if not _is_component_strict_ancestor(p_parts, c_parts):
                fail_invariant(
                    f"Product '{pid}' ('{entry['relative_path']}') is not inside its declared parent '{parent_id}' ('{products_by_id[parent_id]['relative_path']}')"
                )

        if "contains_products" in entry and entry["contains_products"] is not None:
            children = entry["contains_products"]
            if not isinstance(children, list) or not is_ordered_and_unique(children):
                fail_invariant(f"contains_products for '{pid}' must be a duplicate-free list")
            p_parts = tuple(entry["relative_path"].split("/"))
            for child_id in children:
                if not isinstance(child_id, str) or child_id not in products_by_id:
                    fail_invariant(f"Product '{pid}' contains_products references unknown product {child_id!r}")
                if child_id == pid:
                    fail_invariant(f"Product '{pid}' cannot contain itself in contains_products")
                child = products_by_id[child_id]
                if child.get("parent_product_id") != pid:
                    fail_invariant(
                        f"Product '{pid}' lists '{child_id}' in contains_products, but '{child_id}' has parent_product_id={child.get('parent_product_id')!r}"
                    )
                c_parts = tuple(child["relative_path"].split("/"))
                if not _is_component_strict_ancestor(p_parts, c_parts):
                    fail_invariant(
                        f"Contained child '{child_id}' ('{child['relative_path']}') is not inside '{pid}' ('{entry['relative_path']}')"
                    )

    # Path-level ownership conflict checks (same path & ancestor/descendant containment)
    for rel_path, group in entries_by_path.items():
        if len(group) > 1:
            scopes = {item["cleanup_scope"] for item in group}
            if scopes != {"shared"}:
                fail_invariant(
                    f"Ownership conflict on path '{rel_path}': multiple entries with mixed or exclusive scopes {sorted(scopes)}"
                )
            shared_groups = {item.get("shared_group") for item in group}
            if len(shared_groups) != 1 or None in shared_groups:
                fail_invariant(
                    f"Shared path '{rel_path}' entries must share the exact same shared_group, got {sorted(str(x) for x in shared_groups)}"
                )

    def _has_ancestor_relation(desc_entry: Dict[str, Any], anc_id: str) -> bool:
        cur_id = desc_entry.get("parent_product_id")
        while cur_id is not None:
            if cur_id == anc_id:
                return True
            cur_id = products_by_id[cur_id].get("parent_product_id")
        return False

    path_items = [
        (tuple(entry["relative_path"].split("/")), entry)
        for entry in registry
    ]
    for i, (parts_a, ent_a) in enumerate(path_items):
        for j, (parts_b, ent_b) in enumerate(path_items):
            if i == j:
                continue
            if not _is_component_strict_ancestor(parts_a, parts_b):
                continue
            sid_a = ent_a["stage_id"]
            sid_b = ent_b["stage_id"]
            if sid_a == sid_b:
                if not _has_ancestor_relation(ent_b, ent_a["product_id"]):
                    fail_invariant(
                        f"Unlinked root/member path overlap within '{sid_a}': "
                        f"'{ent_a['product_id']}' ('{ent_a['relative_path']}') contains "
                        f"'{ent_b['product_id']}' ('{ent_b['relative_path']}') without parent_product_id relation"
                    )
            else:
                if sid_a in valid_stage_ids and ent_a["cleanup_scope"] != "shared":
                    fail_invariant(
                        f"Ownership conflict: stage '{sid_a}' root '{ent_a['relative_path']}' "
                        f"contains exclusive product '{ent_b['relative_path']}' owned by '{sid_b}'"
                    )
                if ent_a["ownership"] == "log-status" and sid_b in valid_stage_ids:
                    fail_invariant(
                        f"Stage '{sid_b}' cannot own product '{ent_b['relative_path']}' inside global log directory '{ent_a['relative_path']}'"
                    )
                if not _has_ancestor_relation(ent_b, ent_a["product_id"]):
                    fail_invariant(
                        f"Cross-scope path containment requires explicit parent_product_id relation: "
                        f"'{ent_b['product_id']}' inside '{ent_a['product_id']}'"
                    )

    # Validate F-09D resolved empty policies and reject any remaining unresolved policies
    allowed_resolved_ids = _validate_unresolved_allowlist(unresolved_allowlist, products_by_id)
    for pid, entry in products_by_id.items():
        _validate_structured_empty_policy_entry(entry, validator_registry, stage_registry)
        if entry["empty_policy"] == "valid-empty-with-marker" and pid not in allowed_resolved_ids:
            fail_invariant(
                f"Product '{pid}' declares empty_policy='valid-empty-with-marker' outside F-09D resolved policy set"
            )

    # Validate dynamic output allowlist contract
    _validate_dynamic_output_allowlist(dynamic_allowlist, products_by_id, stage_by_id)

    if bash_script_text is not None:
        validate_bash_output_parity(
            bash_script_text,
            registry,
            is_path=False,
            dynamic_allowlist=dynamic_allowlist,
            summary_script_path=summary_script_path,
            summary_script_text=summary_script_text,
        )
    elif bash_script_path is not None:
        validate_bash_output_parity(
            bash_script_path,
            registry,
            is_path=True,
            dynamic_allowlist=dynamic_allowlist,
            summary_script_path=summary_script_path,
            summary_script_text=summary_script_text,
        )


def _find_heredoc_operators(line: str) -> List[Tuple[int, int, bool, str, bool]]:
    """Find unquoted Bash heredoc operators (<<, <<-) outside quotes, comments, and <<< here-strings.

    Returns list of (start, end, strip_tabs, delimiter, is_quoted).
    """
    ops: List[Tuple[int, int, bool, str, bool]] = []
    # Context stack tracks nested $(...) quote scopes cleanly
    stack: List[Dict[str, Any]] = [{"mode": "top", "in_s": False, "in_d": False, "paren": 0}]
    i = 0
    n = len(line)
    while i < n:
        top = stack[-1]
        ch = line[i]
        if ch == "\\" and not top["in_s"]:
            i += 2
            continue
        if ch == "'" and not top["in_d"]:
            top["in_s"] = not top["in_s"]
            i += 1
            continue
        if ch == '"' and not top["in_s"]:
            top["in_d"] = not top["in_d"]
            i += 1
            continue
        if not top["in_s"]:
            if line[i : i + 3] == "$((":
                stack.append({"mode": "arith", "in_s": False, "in_d": False, "paren": 2})
                i += 3
                continue
            if top["mode"] == "arith":
                if line[i : i + 2] == "))":
                    stack.pop()
                    i += 2
                    continue
                i += 1
                continue
            if line[i : i + 2] == "$(":
                stack.append({"mode": "cmdsub", "in_s": False, "in_d": False, "paren": 1})
                i += 2
                continue
            if top["mode"] == "cmdsub" and not top["in_d"]:
                if ch == "(":
                    top["paren"] += 1
                    i += 1
                    continue
                if ch == ")":
                    top["paren"] -= 1
                    if top["paren"] == 0:
                        stack.pop()
                    i += 1
                    continue
        if not top["in_s"] and not top["in_d"] and top["mode"] != "arith":
            if ch == "#" and (i == 0 or line[i - 1].isspace() or line[i - 1] in ";(|&"):
                break
            if line[i : i + 3] == "<<<":
                i += 3
                continue
            if line[i : i + 2] == "<<":
                op_start = i
                pos = i + 2
                strip_tabs = False
                if pos < n and line[pos] == "-":
                    strip_tabs = True
                    pos += 1
                while pos < n and line[pos] in " \t":
                    pos += 1
                if pos >= n:
                    i = pos
                    continue
                # Parse delimiter word preserving quoted vs unquoted semantics
                delim_chars: List[str] = []
                is_quoted = False
                d_in_s = False
                d_in_d = False
                while pos < n:
                    dc = line[pos]
                    if dc == "\\" and not d_in_s and pos + 1 < n:
                        is_quoted = True
                        delim_chars.append(line[pos + 1])
                        pos += 2
                        continue
                    if dc == "'" and not d_in_d:
                        is_quoted = True
                        d_in_s = not d_in_s
                        pos += 1
                        continue
                    if dc == '"' and not d_in_s:
                        is_quoted = True
                        d_in_d = not d_in_d
                        pos += 1
                        continue
                    if not d_in_s and not d_in_d and (dc.isspace() or dc in ";|&><()"):
                        break
                    delim_chars.append(dc)
                    pos += 1
                delim = "".join(delim_chars)
                if delim:
                    ops.append((op_start, pos, strip_tabs, delim, is_quoted))
                    i = pos
                    continue
        i += 1
    return ops


def _extract_bash_function_body(script_text: str, func_name: str) -> Optional[str]:
    pattern = re.compile(rf"^{re.escape(func_name)}\(\)\s*\{{", re.MULTILINE)
    match = pattern.search(script_text)
    if not match:
        return None
    lines = script_text[match.start() :].splitlines()
    collected: List[str] = []
    pending_heredocs: List[Tuple[str, bool]] = []
    for idx, line in enumerate(lines):
        collected.append(line)
        if pending_heredocs:
            delim, strip_tabs = pending_heredocs[0]
            chk = line.lstrip("\t") if strip_tabs else line
            if chk == delim:
                pending_heredocs.pop(0)
            continue
        ops = _find_heredoc_operators(line)
        for _, _, strip_tabs, delim, _ in ops:
            pending_heredocs.append((delim, strip_tabs))
        if idx > 0 and line == "}":
            return "\n".join(collected)
    return None


def _strip_bash_comment_safely(line: str) -> str:
    """Strip unquoted Bash trailing # comment while preserving quoted strings and ${#var}."""
    in_single = False
    in_double = False
    escaped = False
    for i, ch in enumerate(line):
        if escaped:
            escaped = False
            continue
        if ch == "\\" and not in_single:
            escaped = True
            continue
        if ch == "'" and not in_double:
            in_single = not in_single
            continue
        if ch == '"' and not in_single:
            in_double = not in_double
            continue
        if ch == "#" and not in_single and not in_double:
            if i == 0 or line[i - 1].isspace() or line[i - 1] in ";(|&":
                return line[:i].rstrip()
    return line


def _line_ends_with_unquoted_continuation(line: str) -> bool:
    """Return True if line ends with an unescaped, unquoted trailing backslash."""
    stripped = _strip_bash_comment_safely(line)
    if not stripped.endswith("\\"):
        return False
    bs_count = 0
    for ch in reversed(stripped):
        if ch == "\\":
            bs_count += 1
        else:
            break
    return (bs_count % 2) == 1


def _detach_heredocs_and_join_continuations(
    bash_text: str,
) -> Tuple[List[str], List[Tuple[str, str, str, bool]]]:
    """Detach heredoc payloads while preserving tokens before AND after <<DELIM,
    join backslash continuations, multiline quotes, multiline $(...)/`...`, arrays, and for loops.
    """
    raw_lines = bash_text.splitlines()
    heredocs: List[Tuple[str, str, str, bool]] = []
    clean_lines: List[str] = []
    pending_cont: List[str] = []

    i = 0
    while i < len(raw_lines):
        line = raw_lines[i]
        ops = _find_heredoc_operators(line)
        if ops:
            # Remove ONLY the <<[-][quote]DELIM[quote] slices, preserving BOTH prefix AND suffix tokens
            parts: List[str] = []
            cursor = 0
            for op_start, op_end, _, _, _ in ops:
                parts.append(line[cursor:op_start])
                parts.append(" ")
                cursor = op_end
            parts.append(line[cursor:])
            reconstructed = _strip_bash_comment_safely("".join(parts))
            full_cmd_context = (
                (" ".join(pending_cont) + " " + reconstructed.lstrip()).strip()
                if pending_cont
                else reconstructed.strip()
            )
            clean_lines.append(reconstructed)
            if _line_ends_with_unquoted_continuation(reconstructed):
                pending_cont.append(reconstructed.rstrip()[:-1].strip())
            else:
                pending_cont = []
            i += 1
            for _, _, strip_tabs, delim, is_quoted in ops:
                body_lines: List[str] = []
                while i < len(raw_lines):
                    hl = raw_lines[i]
                    chk = hl.lstrip("\t") if strip_tabs else hl
                    if chk == delim:
                        i += 1
                        break
                    body_lines.append(hl)
                    i += 1
                raw_hbody = "\n".join(body_lines)
                if not is_quoted:
                    # Unquoted heredocs double-escape trailing backslashes for generated script continuations
                    raw_hbody = re.sub(r"\\\\([ \t]*)$", r"\\\1", raw_hbody, flags=re.MULTILINE)
                heredocs.append((full_cmd_context, delim, raw_hbody, is_quoted))
            continue
        clean_lines.append(line)
        if _line_ends_with_unquoted_continuation(line):
            pending_cont.append(_strip_bash_comment_safely(line).rstrip()[:-1].strip())
        else:
            pending_cont = []
        i += 1

    # Join backslash continuations, multiline quotes, multiline $(...), $((...)), and `...`
    joined_lines: List[str] = []
    buf = ""
    stack: List[Dict[str, Any]] = [{"mode": "top", "in_s": False, "in_d": False, "in_bt": False, "paren": 0, "case": 0}]
    prev_was_multiline_open = False

    def _reset_stack() -> List[Dict[str, Any]]:
        return [{"mode": "top", "in_s": False, "in_d": False, "in_bt": False, "paren": 0, "case": 0}]

    def _is_stack_open(st: List[Dict[str, Any]]) -> bool:
        if len(st) > 1:
            return True
        t = st[0]
        return bool(t["in_s"] or t["in_d"] or t["in_bt"])

    for raw in clean_lines:
        if not buf:
            stack = _reset_stack()
            prev_was_multiline_open = False
        escaped = False
        effective_raw = raw
        idx_ch = 0
        n_raw = len(raw)
        while idx_ch < n_raw:
            top = stack[-1]
            ch = raw[idx_ch]
            if escaped:
                escaped = False
                idx_ch += 1
                continue
            if ch == "\\" and not top["in_s"]:
                escaped = True
                idx_ch += 1
                continue
            if ch == "'" and not top["in_d"]:
                top["in_s"] = not top["in_s"]
                idx_ch += 1
                continue
            if ch == '"' and not top["in_s"]:
                top["in_d"] = not top["in_d"]
                idx_ch += 1
                continue
            if not top["in_s"]:
                if ch == "`":
                    top["in_bt"] = not top["in_bt"]
                    idx_ch += 1
                    continue
                if raw[idx_ch : idx_ch + 3] == "$((":
                    stack.append({"mode": "arith", "in_s": False, "in_d": False, "in_bt": False, "paren": 2, "case": 0})
                    idx_ch += 3
                    continue
                if top["mode"] == "arith":
                    if raw[idx_ch : idx_ch + 2] == "))":
                        stack.pop()
                        idx_ch += 2
                        continue
                    idx_ch += 1
                    continue
                if raw[idx_ch : idx_ch + 2] == "$(":
                    stack.append({"mode": "cmdsub", "in_s": False, "in_d": False, "in_bt": False, "paren": 1, "case": 0})
                    idx_ch += 2
                    continue
                if top["mode"] == "cmdsub" and not top["in_d"] and not top["in_bt"]:
                    # Track case ... esac inside $(...) so pattern) does not pop cmdsub
                    if (
                        raw[idx_ch : idx_ch + 4] == "case"
                        and (idx_ch == 0 or not (raw[idx_ch - 1].isalnum() or raw[idx_ch - 1] == "_"))
                        and (idx_ch + 4 == n_raw or raw[idx_ch + 4].isspace())
                    ):
                        top["case"] += 1
                    elif (
                        raw[idx_ch : idx_ch + 4] == "esac"
                        and (idx_ch == 0 or not (raw[idx_ch - 1].isalnum() or raw[idx_ch - 1] == "_"))
                        and (idx_ch + 4 == n_raw or not (raw[idx_ch + 4].isalnum() or raw[idx_ch + 4] == "_"))
                        and top["case"] > 0
                    ):
                        top["case"] -= 1
                    if ch == "(":
                        top["paren"] += 1
                        idx_ch += 1
                        continue
                    if ch == ")":
                        if top["paren"] > 1:
                            top["paren"] -= 1
                        elif top["case"] == 0:
                            stack.pop()
                        idx_ch += 1
                        continue
            if not top["in_s"] and not top["in_d"] and not top["in_bt"] and top["mode"] != "arith":
                if ch == "#" and (idx_ch == 0 or raw[idx_ch - 1].isspace() or raw[idx_ch - 1] in ";(|&"):
                    effective_raw = raw[:idx_ch].rstrip()
                    escaped = False
                    break
            idx_ch += 1

        currently_open = _is_stack_open(stack)
        if escaped and not stack[-1]["in_s"]:
            stripped_eol = effective_raw[:-1]
            sep = "\n" if prev_was_multiline_open else " "
            buf = (buf + sep + stripped_eol.lstrip()) if buf else stripped_eol
            prev_was_multiline_open = currently_open
            continue
        if currently_open:
            buf = (buf + "\n" + effective_raw) if buf else effective_raw
            prev_was_multiline_open = True
            continue
        sep = "\n" if prev_was_multiline_open else " "
        full = (buf + sep + effective_raw.lstrip()) if buf else effective_raw
        buf = ""
        stack = _reset_stack()
        prev_was_multiline_open = False
        if full.strip():
            joined_lines.append(full)
    if buf.strip():
        joined_lines.append(buf)

    # Merge multiline array literals `var=( ... )` and multiline `for ... in ...; do`
    merged: List[str] = []
    idx = 0
    while idx < len(joined_lines):
        cur = joined_lines[idx]
        # Multiline array assignment `name=( ...` without matching `)` on same line
        if re.search(r"\b[A-Za-z_][A-Za-z0-9_]*\+?\=\([^)]*$", cur.strip()):
            acc = [cur]
            while idx + 1 < len(joined_lines):
                idx += 1
                nxt = joined_lines[idx]
                acc.append(nxt.strip())
                if ")" in nxt and not nxt.strip().startswith("#"):
                    break
            merged.append(" ".join(acc))
            idx += 1
            continue
        # Multiline `for var in ...` until `; do` or `do`
        if re.match(r"^\s*for\s+[A-Za-z_][A-Za-z0-9_]*\s+in\b", cur) and not re.search(r"(?:;\s*|\s+)do\b", cur):
            acc = [cur]
            while idx + 1 < len(joined_lines):
                idx += 1
                nxt = joined_lines[idx]
                nxt_s = nxt.strip()
                if re.match(r"^do\b", nxt_s) and acc and not acc[-1].rstrip().endswith(";"):
                    acc.append("; " + nxt_s)
                else:
                    acc.append(nxt_s)
                if re.search(r"(?:^|;|\s)do\b", nxt):
                    break
            merged.append(" ".join(acc))
            idx += 1
            continue
        merged.append(cur)
        idx += 1

    return merged, heredocs


def _extract_command_substitutions(stmt: str) -> List[str]:
    """Extract inner bodies of $(...), `...`, and <(...)/ >(...) command/process substitutions."""
    results: List[str] = []
    i = 0
    n = len(stmt)
    in_s = False
    in_d = False
    while i < n:
        ch = stmt[i]
        if ch == "\\" and not in_s and i + 1 < n:
            i += 2
            continue
        if ch == "'" and not in_d:
            in_s = not in_s
            i += 1
            continue
        if ch == '"' and not in_s:
            in_d = not in_d
            i += 1
            continue
        if not in_s:
            # Skip arithmetic $(( ... ))
            if stmt[i : i + 3] == "$((":
                depth = 2
                j = i + 3
                while j < n and depth > 0:
                    if stmt[j : j + 2] == "((":
                        depth += 2
                        j += 2
                        continue
                    if stmt[j : j + 2] == "))":
                        depth -= 2
                        j += 2
                        continue
                    j += 1
                i = j
                continue
            # Command substitution $( ... ) or unquoted process substitution <(...) / >(...)
            is_cmdsub = stmt[i : i + 2] == "$("
            is_procsub = (not in_d) and stmt[i : i + 2] in ("<(", ">(")
            if is_cmdsub or is_procsub:
                inner_start = i + 2
                j = inner_start
                sub_stack: List[Dict[str, Any]] = [{"in_s": False, "in_d": False, "in_bt": False, "paren": 1, "case": 0}]
                closed = False
                while j < n:
                    st = sub_stack[-1]
                    sc = stmt[j]
                    if sc == "\\" and not st["in_s"] and j + 1 < n:
                        j += 2
                        continue
                    if sc == "'" and not st["in_d"]:
                        st["in_s"] = not st["in_s"]
                        j += 1
                        continue
                    if sc == '"' and not st["in_s"]:
                        st["in_d"] = not st["in_d"]
                        j += 1
                        continue
                    if not st["in_s"]:
                        if sc == "`":
                            st["in_bt"] = not st["in_bt"]
                            j += 1
                            continue
                        if stmt[j : j + 2] == "$(" and stmt[j : j + 3] != "$((":
                            sub_stack.append({"in_s": False, "in_d": False, "in_bt": False, "paren": 1, "case": 0})
                            j += 2
                            continue
                        if not st["in_d"] and not st["in_bt"]:
                            if (
                                stmt[j : j + 4] == "case"
                                and (j == inner_start or not (stmt[j - 1].isalnum() or stmt[j - 1] == "_"))
                                and (j + 4 == n or stmt[j + 4].isspace())
                            ):
                                st["case"] += 1
                            elif (
                                stmt[j : j + 4] == "esac"
                                and (j == inner_start or not (stmt[j - 1].isalnum() or stmt[j - 1] == "_"))
                                and (j + 4 == n or not (stmt[j + 4].isalnum() or stmt[j + 4] == "_"))
                                and st["case"] > 0
                            ):
                                st["case"] -= 1
                            if sc == "(":
                                st["paren"] += 1
                                j += 1
                                continue
                            if sc == ")":
                                if st["paren"] > 1:
                                    st["paren"] -= 1
                                elif st["case"] == 0:
                                    sub_stack.pop()
                                    if not sub_stack:
                                        results.append(stmt[inner_start:j])
                                        j += 1
                                        closed = True
                                        break
                                j += 1
                                continue
                    j += 1
                if not closed:
                    results.append(stmt[inner_start:j])
                i = j
                continue
            # Backtick command substitution `...`
            if ch == "`":
                j = i + 1
                bt_buf: List[str] = []
                while j < n:
                    bc = stmt[j]
                    if bc == "\\" and j + 1 < n and stmt[j + 1] in ("$", "`", "\\"):
                        bt_buf.append(stmt[j + 1])
                        j += 2
                        continue
                    if bc == "`":
                        j += 1
                        break
                    bt_buf.append(bc)
                    j += 1
                results.append("".join(bt_buf))
                i = j
                continue
        i += 1
    return results


def _count_unquoted_parens_in_tokens(tok_list: List[str]) -> Tuple[int, int]:
    """Count unquoted, unescaped '(' and ')' across a sequence of Bash tokens."""
    opens = 0
    closes = 0
    for tok in tok_list:
        in_s = False
        in_d = False
        in_bt = False
        i = 0
        n = len(tok)
        while i < n:
            ch = tok[i]
            if ch == "\\" and not in_s and i + 1 < n:
                i += 2
                continue
            if ch == "'" and not in_d and not in_bt:
                in_s = not in_s
                i += 1
                continue
            if ch == '"' and not in_s and not in_bt:
                in_d = not in_d
                i += 1
                continue
            if not in_s:
                if ch == "`":
                    in_bt = not in_bt
                    i += 1
                    continue
                if not in_d and not in_bt:
                    if ch == "(":
                        opens += 1
                    elif ch == ")":
                        closes += 1
            i += 1
    return opens, closes


def _tokenize_bash_command(stmt: str) -> List[str]:
    """Tokenize a Bash statement preserving quoted strings, backticks, $(...), and separating redirections."""
    tokens: List[str] = []
    i = 0
    n = len(stmt)
    array_paren_depth = 0
    while i < n:
        while i < n and stmt[i].isspace():
            i += 1
        if i >= n:
            break
        # Check command separators / redirection operators
        if stmt[i : i + 3] in ("1>>", "2>>", "&>>", "<<<", "1>|", "2>|"):
            tokens.append(stmt[i : i + 3])
            i += 3
            continue
        if stmt[i : i + 2] in (">>", ">|", "1>", "2>", "&>", "&&", "||", "|&", ";;"):
            tokens.append(stmt[i : i + 2])
            i += 2
            continue
        if stmt[i] in (">", "<", "|", ";") and stmt[i : i + 2] not in ("<(", ">("):
            tokens.append(stmt[i])
            i += 1
            continue
        # Distinguish balanced arithmetic evaluation (( ... )) from nested subshells ( ( ... ) )
        if stmt[i : i + 2] == "((":
            p_depth = 2
            j = i + 2
            in_s_a = False
            in_d_a = False
            closes_together = False
            while j < n and p_depth > 0:
                ca = stmt[j]
                if ca == "\\" and not in_s_a and j + 1 < n:
                    j += 2
                    continue
                if ca == "'" and not in_d_a:
                    in_s_a = not in_s_a
                    j += 1
                    continue
                if ca == '"' and not in_s_a:
                    in_d_a = not in_d_a
                    j += 1
                    continue
                if not in_s_a and not in_d_a:
                    if ca == "(":
                        p_depth += 1
                    elif ca == ")":
                        p_depth -= 1
                        if p_depth == 1:
                            if stmt[j + 1 : j + 2] == ")":
                                p_depth = 0
                                j += 2
                                closes_together = True
                                break
                            else:
                                closes_together = False
                                break
                j += 1
            is_arith = False
            if closes_together and p_depth == 0:
                inner_arith = stmt[i + 2 : j - 2].strip()
                if tokens and tokens[-1] == "for":
                    is_arith = True
                elif any(c in inner_arith for c in ('"', "'", "/", ">", "<", ";", "|", "\n")) or re.match(
                    r"^(?:echo|printf|touch|mkdir|tee|cp|mv|ln|install|cat|rm|read|mapfile|readarray|unset|local|declare|typeset|export|if|for|while|until|case)\b",
                    inner_arith,
                ):
                    is_arith = False
                else:
                    is_arith = True
            if is_arith:
                tokens.append(stmt[i:j])
                i = j
                continue
        if stmt[i] == "(":
            tokens.append("(")
            i += 1
            continue
        if stmt[i] == ")":
            if array_paren_depth > 0:
                array_paren_depth -= 1
            tokens.append(")")
            i += 1
            continue

        buf: List[str] = []
        in_s = False
        in_d = False
        in_bt = False
        brace_depth = 0
        paren_depth = 0
        while i < n:
            ch = stmt[i]
            if ch == "\\" and not in_s and i + 1 < n:
                buf.append(ch)
                buf.append(stmt[i + 1])
                i += 2
                continue
            if ch == "'" and not in_d and not in_bt:
                in_s = not in_s
                buf.append(ch)
                i += 1
                continue
            if ch == '"' and not in_s and not in_bt:
                in_d = not in_d
                buf.append(ch)
                i += 1
                continue
            if not in_s:
                if ch == "`":
                    in_bt = not in_bt
                    buf.append(ch)
                    i += 1
                    continue
                if not in_bt:
                    if stmt[i : i + 2] == "${":
                        brace_depth += 1
                        buf.append("${")
                        i += 2
                        continue
                    if stmt[i : i + 2] == "$(" or (not in_d and not buf and stmt[i : i + 2] in ("<(", ">(")):
                        paren_depth += 1
                        buf.append(stmt[i : i + 2])
                        i += 2
                        continue
                    if not in_d and ch == "(" and paren_depth > 0:
                        paren_depth += 1
                        buf.append(ch)
                        i += 1
                        continue
                    if ch == "}" and brace_depth > 0:
                        brace_depth -= 1
                        buf.append(ch)
                        i += 1
                        continue
                    if ch == ")" and paren_depth > 0:
                        paren_depth -= 1
                        buf.append(ch)
                        i += 1
                        continue
            if not in_s and not in_d and not in_bt and brace_depth == 0 and paren_depth == 0:
                if ch == "(":
                    if buf and buf[-1] == "=":
                        array_paren_depth += 1
                        buf.append(ch)
                        i += 1
                        continue
                    break
                if ch == ")":
                    if array_paren_depth > 0:
                        array_paren_depth -= 1
                        buf.append(ch)
                        i += 1
                        continue
                    break
                if ch.isspace() or ch in (">", "<", "|", ";"):
                    break
                if stmt[i : i + 3] in ("1>>", "2>>", "&>>", "<<<", "1>|", "2>|"):
                    break
                if stmt[i : i + 2] in ("&&", "||", "|&", ";;", "1>", "2>", "&>", ">|"):
                    break
            buf.append(ch)
            i += 1
        tok = "".join(buf)
        if tok:
            tokens.append(tok)
    return tokens


def _unquote_bash_token(tok: str) -> str:
    """Remove outer or paired Bash quotes from a single token while preserving contents."""
    out: List[str] = []
    in_s = False
    in_d = False
    i = 0
    while i < len(tok):
        ch = tok[i]
        if ch == "\\" and not in_s and i + 1 < len(tok):
            out.append(tok[i + 1])
            i += 2
            continue
        if ch == "'" and not in_d:
            in_s = not in_s
            i += 1
            continue
        if ch == '"' and not in_s:
            in_d = not in_d
            i += 1
            continue
        out.append(ch)
        i += 1
    return "".join(out)


def _extract_case_arms(func_body: str, case_var_pattern: str) -> Dict[str, str]:
    """Extract case arms safely across comments, quotes, and backslash continuations."""
    joined_lines, _ = _detach_heredocs_and_join_continuations(func_body)
    cleaned_body = "\n".join(joined_lines)
    case_re = re.compile(rf'^\s*case\s+"?\$\{{?{case_var_pattern}\}}?"?\s+in\b', re.MULTILINE)
    arms: Dict[str, str] = {}
    for m in case_re.finditer(cleaned_body):
        lines = cleaned_body[m.end() :].splitlines()
        cur_labels: List[str] = []
        cur_lines: List[str] = []
        nested_cases = 0
        arm_re = re.compile(r"^\s*([A-Za-z0-9_|*]+)\)\s*(.*)$")
        for line in lines:
            sline = line.strip()
            if re.match(r"^case\b.*\bin\b", sline):
                nested_cases += 1
                if cur_labels:
                    cur_lines.append(line)
                continue
            if re.match(r"^esac\b", sline):
                if nested_cases > 0:
                    nested_cases -= 1
                    if cur_labels:
                        cur_lines.append(line)
                    continue
                if cur_labels:
                    body = "\n".join(cur_lines)
                    for lbl in cur_labels:
                        arms[lbl] = (arms[lbl] + "\n" + body) if lbl in arms else body
                break
            if nested_cases == 0:
                arm_m = arm_re.match(line)
                if arm_m:
                    if cur_labels:
                        body = "\n".join(cur_lines)
                        for lbl in cur_labels:
                            arms[lbl] = (arms[lbl] + "\n" + body) if lbl in arms else body
                    cur_labels = [lbl.strip() for lbl in arm_m.group(1).split("|")]
                    rest = arm_m.group(2)
                    if ";;" in rest:
                        before_semi = rest.split(";;", 1)[0].strip()
                        body = before_semi
                        for lbl in cur_labels:
                            arms[lbl] = (arms[lbl] + "\n" + body) if lbl in arms else body
                        cur_labels = []
                        cur_lines = []
                    else:
                        cur_lines = [rest] if rest else []
                    continue
            if cur_labels:
                if nested_cases == 0 and sline.endswith(";;"):
                    cur_lines.append(line.rsplit(";;", 1)[0])
                    body = "\n".join(cur_lines)
                    for lbl in cur_labels:
                        arms[lbl] = (arms[lbl] + "\n" + body) if lbl in arms else body
                    cur_labels = []
                    cur_lines = []
                else:
                    cur_lines.append(line)
    return arms


_BASH_VAR_TO_REL: Tuple[Tuple[str, str], ...] = (
    ("${FASTP_CLEAN_SAMPLE_MANIFEST}", "01_qc/fastp_clean_samples.tsv"),
    ("${FASTP_CLEAN_SAMPLE_METADATA}", "01_qc/fastp_clean_samples.meta.json"),
    ("${VAMB_ABUNDANCE_TSV}", "05_binning/vamb/vamb_abundance.tsv"),
    ("${VAMB_FINAL_BINS_DIR}", "05_binning/vamb/final_bins"),
    ("${METABINNER_FINAL_BINS_DIR}", "05_binning/metabinner/final_bins"),
    ("${COMEBIN_FINAL_BINS_DIR}", "05_binning/comebin/final_bins"),
    ("${REFINED_BINS_DIR}", "06_refinement/metawrap_<completeness>_<contamination>_bins"),
    ("${MAG_FILTER_MANIFEST}", "09_mags/mag_filter_manifest.tsv"),
    ("${RAW_SAMPLE_MANIFEST}", "00_inputs/manifests/raw_samples.tsv"),
    ("${RAW_SAMPLE_METADATA}", "00_inputs/manifests/raw_samples.meta.json"),
    ("${EXTERNAL_CLEAN_SAMPLE_MANIFEST}", "00_inputs/manifests/external_clean_samples.tsv"),
    ("${EXTERNAL_CLEAN_SAMPLE_METADATA}", "00_inputs/manifests/external_clean_samples.meta.json"),
    ("${EXTERNAL_FINAL_BINS_DIR}", "00_inputs/external_bins/current/final_bins"),
    ("${EXTERNAL_BINS_MANIFEST}", "00_inputs/external_bins/current/external_bins_manifest.tsv"),
    ("${HQ_BINS_DIR}", "09_mags"),
    ("${QC_DIR}", "01_qc"),
    ("${ASSEMBLY_DIR}", "02_assembly"),
    ("${KRAKEN2_DIR}", "03_kraken2"),
    ("${MAPPING_DIR}", "04_mapping"),
    ("${BINNING_DIR}", "05_binning"),
    ("${VAMB_DIR}", "05_binning/vamb"),
    ("${METABINNER_DIR}", "05_binning/metabinner"),
    ("${COMEBIN_DIR}", "05_binning/comebin"),
    ("${REFINEMENT_DIR}", "06_refinement"),
    ("${REASSEMBLY_DIR}", "07_reassembly"),
    ("${CHECKM2_DIR}", "08_checkm2"),
    ("${MAGS_DIR}", "09_mags"),
    ("${GTDBTK_DIR}", "10_gtdbtk"),
    ("${ABUNDANCE_DIR}", "11_abundance"),
    ("${SUMMARY_DIR}", "12_summary"),
    ("${TMPSCRIPTS_DIR}", "logs/mamba_scripts"),
    ("${LOGS_DIR}", "logs"),
    ("${CHECKPOINT_DIR}", ".checkpoints"),
    ("${PIPELINE_RUN_TMPDIR}", ".tmp"),
    ("${REASSEMBLY_TMPDIR}", ".tmp"),
    ("${READ_SUFFIX_R1}", "_R1.fastq.gz"),
    ("${READ_SUFFIX_R2}", "_R2.fastq.gz"),
    ("${MIN_CONTIG_LEN}", "<min_contig_len>"),
    ("${METAWRAP_COMPLETENESS}", "<completeness>"),
    ("${METAWRAP_CONTAMINATION}", "<contamination>"),
    ("${sample}", "<sample>"),
    ("${base}", "<sample>"),
)

_CLOSED_BASH_VAR_DICT: Dict[str, str] = {
    src[2:-1]: dst for src, dst in _BASH_VAR_TO_REL
}
_CLOSED_BASH_VAR_DICT["CONTIGS"] = "02_assembly/final.contigs.fa"
_CLOSED_BASH_VAR_DICT["DEPTH_FILE"] = "05_binning/depth_matrix.txt"


_CLOSED_TERNARY_RE = re.compile(
    r"\$\(\s*\[\[(?:[^`$;><|&\n]|\$(?!\())+\]\]\s*&&\s*(?:printf|echo)\s+(?:'([A-Za-z0-9._-]+)'|\"([A-Za-z0-9._-]+)\"|([A-Za-z0-9._-]+))\s*\|\|\s*(?:printf|echo)\s+(?:'([A-Za-z0-9._-]+)'|\"([A-Za-z0-9._-]+)\"|([A-Za-z0-9._-]+))\s*\)"
)


def _strip_outdir_prefix(s: str) -> str:
    if s.startswith("${OUTDIR}/"):
        return s[len("${OUTDIR}/") :]
    if s.startswith("$OUTDIR/"):
        return s[len("$OUTDIR/") :]
    if s in {"${OUTDIR}", "$OUTDIR"}:
        return "."
    return s


def _resolve_closed_bash_expr_branches(
    raw_expr: str,
    local_vars: Optional[Dict[str, Optional[List[str]]]] = None,
    local_arrays: Optional[Dict[str, List[Optional[List[str]]]]] = None,
    *,
    ignore_none_sentinel: bool = False,
) -> Tuple[List[str], bool]:
    """Resolve a Bash path expression across ALL possible default/array branches.

    Returns (resolved_branches, had_unresolved).
    Fail-closed contract:
      - Evaluates BOTH primary variable and fallback branches for ${VAR:-fb}, ${VAR-fb}, ${VAR:=fb}, ${VAR=fb}.
      - Evaluates nested default expressions deterministically.
      - Evaluates closed deterministic array lookups ${arr[N]}, ${arr[@]}, ${arr[*]}.
      - Evaluates only strictly closed literal ternary $([[ ... ]] && printf A || printf B).
      - Sets had_unresolved=True if ANY branch cannot be resolved safely or exceeds bounds.
    """
    val = _unquote_bash_token(raw_expr.strip())
    if not val:
        return [], False

    vars_map: Dict[str, Optional[List[str]]] = {
        k: [v] for k, v in _CLOSED_BASH_VAR_DICT.items()
    }
    if local_vars:
        for k, v in local_vars.items():
            if isinstance(v, str):
                vars_map[k] = [v]
            else:
                vars_map[k] = v
    arrays_map: Dict[str, List[Optional[List[str]]]] = local_arrays or {}

    def _find_default_expr(s: str) -> Optional[Tuple[int, int, str, str]]:
        m = re.search(r"\$\{([A-Za-z_][A-Za-z0-9_]*)(?::-|-|:=|=)", s)
        if not m:
            return None
        depth = 1
        pos = m.end()
        while pos < len(s) and depth > 0:
            if s[pos : pos + 2] == "${":
                depth += 1
                pos += 2
                continue
            if s[pos] == "}":
                depth -= 1
                if depth == 0:
                    return m.start(), pos + 1, m.group(1), s[m.end() : pos]
            pos += 1
        return None

    arr_sub_re = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\[([^\]]+)\]\}")
    var_token_re = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}|\$([A-Za-z_][A-Za-z0-9_]*)(?![A-Za-z0-9_\[])")

    had_unresolved = False
    cur_branches: List[str] = [_strip_outdir_prefix(val)]
    max_branches = 64

    for _ in range(16):
        nxt_branches: List[str] = []
        changed = False
        for b in cur_branches:
            b = _strip_outdir_prefix(b)
            # 1. Default-value expressions: ${VAR:-fb}, ${VAR-fb}, ${VAR:=fb}, ${VAR=fb}
            found_def = _find_default_expr(b)
            if found_def is not None:
                changed = True
                st_i, en_i, vname, fb = found_def
                # Primary branch: validate vname regardless of fallback
                if vname in vars_map:
                    v_vals = vars_map[vname]
                    if v_vals is None or not v_vals:
                        had_unresolved = True
                    else:
                        for pv in v_vals:
                            nxt_branches.append(b[:st_i] + pv + b[en_i:])
                else:
                    had_unresolved = True
                # Fallback branch: ALWAYS validate fallback (except explicit mark_done 'none' sentinel)
                if not (ignore_none_sentinel and fb == "none"):
                    nxt_branches.append(b[:st_i] + fb + b[en_i:])
                continue

            # 2. Array element subscripts: ${arr[idx]}, ${arr[@]}, ${arr[*]}
            m_arr = arr_sub_re.search(b)
            if m_arr is not None:
                changed = True
                aname = m_arr.group(1)
                idx_raw = m_arr.group(2).strip()
                st_i, en_i = m_arr.start(), m_arr.end()
                if aname not in arrays_map:
                    had_unresolved = True
                    continue
                arr_elems = arrays_map[aname]
                if idx_raw in {"@", "*"}:
                    if not arr_elems:
                        had_unresolved = True
                        continue
                    for elem in arr_elems:
                        if elem is None or not elem:
                            had_unresolved = True
                        else:
                            for ev in elem:
                                nxt_branches.append(b[:st_i] + ev + b[en_i:])
                elif re.fullmatch(r"[0-9]+", idx_raw):
                    idx_num = int(idx_raw)
                    if 0 <= idx_num < len(arr_elems):
                        elem = arr_elems[idx_num]
                        if elem is None or not elem:
                            had_unresolved = True
                        else:
                            for ev in elem:
                                nxt_branches.append(b[:st_i] + ev + b[en_i:])
                    else:
                        had_unresolved = True
                else:
                    had_unresolved = True
                continue

            # 3. Closed literal conditional ternary $([[ ... ]] && printf A || printf B)
            m_tern = _CLOSED_TERNARY_RE.search(b)
            if m_tern is not None:
                changed = True
                lit1 = m_tern.group(1) or m_tern.group(2) or m_tern.group(3)
                lit2 = m_tern.group(4) or m_tern.group(5) or m_tern.group(6)
                st_i, en_i = m_tern.start(), m_tern.end()
                nxt_branches.append(b[:st_i] + lit1 + b[en_i:])
                nxt_branches.append(b[:st_i] + lit2 + b[en_i:])
                continue

            # 4. Simple variable tokens ${VAR} or $VAR
            m_var = var_token_re.search(b)
            if m_var is not None:
                vname = m_var.group(1) or m_var.group(2)
                st_i, en_i = m_var.start(), m_var.end()
                if vname in vars_map:
                    changed = True
                    v_vals = vars_map[vname]
                    if v_vals is None or not v_vals:
                        had_unresolved = True
                    else:
                        for pv in v_vals:
                            nxt_branches.append(b[:st_i] + pv + b[en_i:])
                else:
                    had_unresolved = True
                continue

            nxt_branches.append(b)

        # Deduplicate while preserving deterministic order
        deduped: List[str] = []
        seen_b: Set[str] = set()
        for nb in nxt_branches:
            if nb not in seen_b:
                seen_b.add(nb)
                deduped.append(nb)
        if len(deduped) > max_branches:
            had_unresolved = True
            cur_branches = deduped[:max_branches]
            break
        cur_branches = deduped
        if not changed:
            break
    else:
        # Exceeded iteration bound with unresolved expansions remaining
        if any("$" in b or "`" in b for b in cur_branches):
            had_unresolved = True

    resolved_list: List[str] = []
    seen_res: Set[str] = set()
    for br in cur_branches:
        br = _strip_outdir_prefix(br)
        if not br or "$(" in br or "`" in br or "$" in br:
            had_unresolved = True
            continue
        if br not in seen_res:
            seen_res.add(br)
            resolved_list.append(br)

    return resolved_list, had_unresolved


def _resolve_closed_bash_expr(
    raw_expr: str,
    local_vars: Optional[Dict[str, Any]] = None,
    *,
    expand_default_branches: bool = True,
    ignore_none_sentinel: bool = False,
) -> Tuple[Optional[str], List[str]]:
    """Resolve a Bash path expression strictly via closed variable mappings.

    Returns (primary_resolved, all_branch_resolved). Any unclosed variable,
    command substitution, or unresolved branch yields (None, ...) when
    fail-closed semantics apply.
    """
    _ = expand_default_branches
    branches, had_unresolved = _resolve_closed_bash_expr_branches(
        raw_expr,
        local_vars,
        ignore_none_sentinel=ignore_none_sentinel,
    )
    if had_unresolved or not branches:
        return None, branches
    return branches[0], branches


def _normalize_bash_expr(stage_id: str, expr: str) -> Optional[str]:
    val = expr.strip().strip('"').strip("'")
    if val in {"${CONTIGS}", "$CONTIGS"}:
        return None  # Upstream assembly validated by consumer
    if stage_id == "04_mapping":
        if val == "${bam}":
            return "04_mapping/<sample>_sorted.bam"
        if val in {"${bam}.bai", "${bam%.bam}.bai"}:
            return "04_mapping/<sample>_sorted.bam.bai"
        if val in {"${bam}.csi", "${bam%.bam}.csi"}:
            return "04_mapping/<sample>_sorted.bam.csi"
    if stage_id == "09_filter_mags" and val == "${path}":
        return "09_mags/*.fa"
    if stage_id == "10_gtdbtk" and val == "${path}":
        return None  # Resolved from `for path in ...` loop items
    for src, dst in _BASH_VAR_TO_REL:
        val = val.replace(src, dst)
    return val


_OUTPUT_DIR_PREFIXES: Tuple[str, ...] = (
    "00_inputs/",
    "01_qc/",
    "02_assembly/",
    "03_kraken2/",
    "04_mapping/",
    "05_binning/",
    "06_refinement/",
    "07_reassembly/",
    "08_checkm2/",
    "09_mags/",
    "10_gtdbtk/",
    "11_abundance/",
    "12_summary/",
    ".checkpoints/",
    "logs/",
)
_OUTPUT_DIR_ROOTS: Set[str] = {p.rstrip("/") for p in _OUTPUT_DIR_PREFIXES} | {
    "00_inputs",
    "05_binning/vamb",
    "05_binning/metabinner",
    "05_binning/comebin",
    "resume_plan.tsv",
    "run_status.tsv",
    ".metanexus-run.lock",
}

_EXPECTED_STAGE_PRIMARY_OUTPUTS: Dict[str, Set[str]] = {
    "01_fastp": {"01_qc/fastp_clean_samples.tsv", "01_qc/trimmed"},
    "02_megahit": {"02_assembly/final.contigs.fa"},
    "03_kraken2": {"03_kraken2"},
    "04_mapping": {"05_binning/depth_matrix.txt"},
    "05a_vamb": {"05_binning/vamb/final_bins"},
    "05b_metabinner": {"05_binning/metabinner/final_bins"},
    "05c_comebin": {"05_binning/comebin/final_bins"},
    "06_refinement": {"06_refinement/metawrap_<completeness>_<contamination>_bins", "06_refinement"},
    "07_reassembly": {"07_reassembly"},
    "08_checkm2": {"08_checkm2/quality_report.tsv"},
    "09_filter_mags": {"09_mags"},
    "10_gtdbtk": {"10_gtdbtk"},
    "11_coverm": {"11_abundance"},
    "12a_taxonomy_summary": {"12_summary/taxonomy_summary.tsv"},
    "12b_mag_summary": {"12_summary/mag_summary.tsv"},
    "12c_run_overview": {"12_summary/run_overview.tsv"},
}


def _path_looks_like_outdir_target(rel_path: str) -> bool:
    if rel_path in _OUTPUT_DIR_ROOTS:
        return True
    return any(rel_path.startswith(pref) for pref in _OUTPUT_DIR_PREFIXES)


def _path_matches_stage_product(
    rel_path: str,
    stage_id: str,
    stage_paths: Set[str],
    allowlisted_trees: Set[str],
) -> bool:
    """Return True if rel_path matches a registered product or approved tree of stage_id."""
    if rel_path in stage_paths:
        return True
    if rel_path == "logs/step_<stage_or_sample>.log" or (
        rel_path.startswith("logs/step_") and rel_path.endswith(".log")
    ):
        return True
    if rel_path == "logs/mamba_scripts" or rel_path.startswith("logs/mamba_scripts/"):
        return True
    if rel_path == ".tmp" or rel_path.startswith(".tmp/"):
        return True
    # Check approved allowlisted tool-internal directory trees (e.g. 02_assembly/megahit_raw/final.contigs.fa)
    for tree in allowlisted_trees:
        if rel_path == tree or rel_path.startswith(tree + "/"):
            return True
    # Hidden mktemp staging file inside stage root (e.g. 01_qc/.fastp_clean_samples.XXXXXX)
    if "/." in rel_path and rel_path.endswith(".XXXXXX"):
        parent_dir = rel_path.rsplit("/", 1)[0]
        if parent_dir in stage_paths:
            return True
    # F-09D empty-result marker inside registered stage root or final product root
    if rel_path.endswith("/" + EMPTY_RESULT_MARKER_FILENAME):
        parent_dir = rel_path.rsplit("/", 1)[0]
        if parent_dir in stage_paths:
            return True
    # Specific template match for 04_mapping bowtie2 index prefix
    if stage_id == "04_mapping" and rel_path == "04_mapping/contigs_idx":
        return "04_mapping/contigs_idx.<part>.bt2" in stage_paths
    # Specific dynamic match for 09_filter_mags retained MAGs
    if stage_id == "09_filter_mags" and rel_path.startswith("09_mags/") and rel_path.endswith(".fa"):
        return "09_mags/*.fa" in stage_paths
    return False


def _resolve_summary_generator_source(
    bash_script_path: Optional[str],
    script_text: str,
    summary_script_path: Optional[str],
    summary_script_text: Optional[str],
) -> Tuple[str, str]:
    if summary_script_text is not None:
        return summary_script_text, summary_script_path or "<inline-summary-generator>"
    candidates: List[str] = []
    if summary_script_path is not None:
        candidates.append(summary_script_path)
    else:
        if bash_script_path is not None:
            bdir = os.path.dirname(os.path.abspath(bash_script_path))
            candidates.append(os.path.join(bdir, "scripts", "generate_pipeline_summaries.py"))
            candidates.append(os.path.join(bdir, "generate_pipeline_summaries.py"))
        m = re.search(r'^\s*PIPELINE_SCRIPTS_DIR="([^"]+)"', script_text, re.MULTILINE)
        if m:
            sdir = m.group(1)
            if "${PIPELINE_DIR}" not in sdir and os.path.isdir(sdir):
                candidates.append(os.path.join(sdir, "generate_pipeline_summaries.py"))
        candidates.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "generate_pipeline_summaries.py"))
        for cand in candidates:
            if os.path.isfile(cand):
                try:
                    with open(cand, "r", encoding="utf-8") as fh:
                        return fh.read(), cand
                except OSError as exc:
                    fail_invariant(f"Cannot read summary generator '{cand}' for parity check: {exc}")
        fail_invariant("Required summary generator scripts/generate_pipeline_summaries.py missing for parity check")

    assert summary_script_path is not None
    try:
        with open(summary_script_path, "r", encoding="utf-8") as fh:
            return fh.read(), summary_script_path
    except OSError as exc:
        fail_invariant(f"Cannot read summary generator '{summary_script_path}' for parity check: {exc}")
    raise AssertionError("unreachable")


def _eval_python_path_expr(node: ast.AST, env: Dict[str, str]) -> Optional[str]:
    """Statically evaluate simple string/os.path.join/Path/f-string path expressions."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.Name):
        return env.get(node.id)
    if isinstance(node, ast.JoinedStr):
        parts: List[str] = []
        for val in node.values:
            if isinstance(val, ast.Constant) and isinstance(val.value, str):
                parts.append(val.value)
            elif isinstance(val, ast.FormattedValue):
                sub = _eval_python_path_expr(val.value, env)
                if sub is None:
                    return None
                parts.append(sub)
            else:
                return None
        return "".join(parts)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        left = _eval_python_path_expr(node.left, env)
        right = _eval_python_path_expr(node.right, env)
        if left is not None and right is not None:
            return f"{left.rstrip('/')}/{right.lstrip('/')}"
        return None
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        left = _eval_python_path_expr(node.left, env)
        right = _eval_python_path_expr(node.right, env)
        if left is not None and right is not None:
            return left + right
        return None
    if isinstance(node, ast.Call):
        if isinstance(node.func, ast.Attribute) and node.func.attr == "join":
            if (
                isinstance(node.func.value, ast.Attribute)
                and node.func.value.attr == "path"
                and isinstance(node.func.value.value, ast.Name)
                and node.func.value.value.id == "os"
            ):
                segs: List[str] = []
                for arg in node.args:
                    sv = _eval_python_path_expr(arg, env)
                    if sv is None:
                        return None
                    segs.append(sv.strip("/") if segs else sv.rstrip("/"))
                return "/".join(s for s in segs if s)
        if isinstance(node.func, ast.Name) and node.func.id == "Path":
            segs = []
            for arg in node.args:
                sv = _eval_python_path_expr(arg, env)
                if sv is None:
                    return None
                segs.append(sv.strip("/") if segs else sv.rstrip("/"))
            return "/".join(s for s in segs if s)
    return None


def _validate_summary_generator_parity(
    summary_source: str,
    summary_label: str,
    output_registry: List[Dict[str, Any]],
) -> None:
    """Validate AST output parity of scripts/generate_pipeline_summaries.py without executing it."""
    try:
        tree = ast.parse(summary_source, filename=summary_label)
    except SyntaxError as exc:
        fail_invariant(f"Syntax error in summary generator '{summary_label}': {exc}")

    fn_map: Dict[str, ast.FunctionDef] = {
        node.name: node for node in tree.body if isinstance(node, ast.FunctionDef)
    }
    stage_fn_expected: Dict[str, Tuple[str, Set[str]]] = {
        "run_taxonomy": ("12a_taxonomy_summary", {"12_summary/taxonomy_summary.tsv", "12_summary/taxonomy_summary.meta.json"}),
        "run_mag": ("12b_mag_summary", {"12_summary/mag_summary.tsv", "12_summary/mag_summary.meta.json"}),
        "run_overview": ("12c_run_overview", {"12_summary/run_overview.tsv", "12_summary/run_overview.meta.json"}),
    }

    reg_by_stage: Dict[str, Set[str]] = {}
    for entry in output_registry:
        reg_by_stage.setdefault(entry["stage_id"], set()).add(entry["relative_path"])

    def _is_write_open(call: ast.Call) -> bool:
        mode_val: Optional[str] = None
        if len(call.args) >= 2 and isinstance(call.args[1], ast.Constant) and isinstance(call.args[1].value, str):
            mode_val = call.args[1].value
        for kw in call.keywords:
            if kw.arg == "mode" and isinstance(kw.value, ast.Constant) and isinstance(kw.value.value, str):
                mode_val = kw.value.value
        return mode_val is not None and any(m in mode_val for m in ("w", "a", "x", "+"))

    for fn_name, fn_node in fn_map.items():
        if fn_name == "atomic_publish_file":
            continue
        if fn_name not in stage_fn_expected:
            # Ensure no unexpected helper function performs file writes
            for sub in ast.walk(fn_node):
                if isinstance(sub, ast.Call):
                    if isinstance(sub.func, ast.Name) and sub.func.id == "open" and _is_write_open(sub):
                        fail_invariant(f"Unexpected file write in summary generator function '{fn_name}'")
                    if isinstance(sub.func, ast.Name) and sub.func.id == "atomic_publish_file":
                        fail_invariant(f"Unexpected atomic_publish_file call in summary generator function '{fn_name}'")
                    if isinstance(sub.func, ast.Attribute) and sub.func.attr in {"write_text", "write_bytes"}:
                        fail_invariant(f"Unexpected write operation '.{sub.func.attr}' in summary generator function '{fn_name}'")
                    if isinstance(sub.func, ast.Attribute) and sub.func.attr in {"replace", "rename"}:
                        is_os_op = isinstance(sub.func.value, ast.Name) and sub.func.value.id == "os"
                        if is_os_op or len(sub.args) <= 1:
                            fail_invariant(f"Unexpected write operation '.{sub.func.attr}' in summary generator function '{fn_name}'")
            continue

        sid, expected_outputs = stage_fn_expected[fn_name]
        allowed_for_stage = reg_by_stage.get(sid, set())
        if not expected_outputs.issubset(allowed_for_stage):
            fail_invariant(
                f"Output registry missing expected summary outputs {sorted(expected_outputs - allowed_for_stage)} for '{sid}'"
            )

        env: Dict[str, str] = {"out_dir": "12_summary"}
        temp_dirs: Set[str] = set()
        published_paths: Set[str] = set()

        for node in ast.walk(fn_node):
            # Capture simple top-level assignments & with-TemporaryDirectory aliases
            if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
                tname = node.targets[0].id
                if isinstance(node.value, ast.Attribute) and node.value.attr == "outdir":
                    env[tname] = "12_summary"
                else:
                    val = _eval_python_path_expr(node.value, env)
                    if val is not None:
                        env[tname] = val
            elif isinstance(node, ast.With):
                for item in node.items:
                    if isinstance(item.context_expr, ast.Call):
                        ce = item.context_expr
                        if isinstance(ce.func, ast.Attribute) and ce.func.attr == "TemporaryDirectory":
                            if isinstance(item.optional_vars, ast.Name):
                                bname = item.optional_vars.id
                                temp_dirs.add(bname)
                                env[bname] = f"12_summary/.tmp_build_{sid}"

        # Re-evaluate assignments after TemporaryDirectory env registration (handles nested joins)
        for node in ast.walk(fn_node):
            if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
                tname = node.targets[0].id
                if tname not in temp_dirs and not (isinstance(node.value, ast.Attribute) and node.value.attr == "outdir"):
                    val = _eval_python_path_expr(node.value, env)
                    if val is not None:
                        env[tname] = val

        expected_temp_paths = {
            f"12_summary/.tmp_build_{sid}/{os.path.basename(p)}" for p in expected_outputs
        }

        for node in ast.walk(fn_node):
            if not isinstance(node, ast.Call):
                continue
            fname = ""
            if isinstance(node.func, ast.Name):
                fname = node.func.id
            elif isinstance(node.func, ast.Attribute):
                fname = node.func.attr

            if fname == "atomic_publish_file" and len(node.args) >= 2:
                dst = _eval_python_path_expr(node.args[1], env)
                if dst is None:
                    fail_invariant(f"Unresolvable atomic_publish_file target in {fn_name} ({summary_label})")
                if dst not in expected_outputs or dst not in allowed_for_stage:
                    fail_invariant(
                        f"Summary generator {fn_name} publishes unregistered output '{dst}' for stage '{sid}'"
                    )
                published_paths.add(dst)
            elif fname == "open" and _is_write_open(node) and node.args:
                dst = _eval_python_path_expr(node.args[0], env)
                if dst is None:
                    fail_invariant(f"Unresolvable open(..., 'w') target in {fn_name} ({summary_label})")
                if dst in expected_temp_paths:
                    continue
                if dst not in expected_outputs or dst not in allowed_for_stage:
                    fail_invariant(
                        f"Summary generator {fn_name} writes unregistered file '{dst}' for stage '{sid}'"
                    )
                published_paths.add(dst)
            elif fname in {"write_text", "write_bytes"} and isinstance(node.func, ast.Attribute):
                dst = _eval_python_path_expr(node.func.value, env)
                if dst is None or (dst not in expected_outputs and dst not in expected_temp_paths):
                    fail_invariant(
                        f"Summary generator {fn_name} invokes .{fname} on unregistered path {dst!r}"
                    )
            elif fname in {"replace", "rename"} and isinstance(node.func, ast.Attribute):
                is_os_op = isinstance(node.func.value, ast.Name) and node.func.value.id == "os"
                if is_os_op and len(node.args) >= 2:
                    dst = _eval_python_path_expr(node.args[1], env)
                elif not is_os_op and len(node.args) == 1:
                    dst = _eval_python_path_expr(node.args[0], env)
                else:
                    continue
                if dst is None or dst not in expected_outputs or dst not in allowed_for_stage:
                    fail_invariant(
                        f"Summary generator {fn_name} moves/renames to unregistered output {dst!r}"
                    )
                published_paths.add(dst)
            elif fname in {"copy", "copy2", "copyfile"} and len(node.args) >= 2:
                dst = _eval_python_path_expr(node.args[1], env)
                if dst is None or (dst not in expected_outputs and dst not in expected_temp_paths):
                    fail_invariant(
                        f"Summary generator {fn_name} copies to unregistered output {dst!r}"
                    )

        missing_pub = expected_outputs - published_paths
        if missing_pub:
            fail_invariant(
                f"Summary generator {fn_name} did not publish required registered outputs {sorted(missing_pub)} for '{sid}'"
            )

    for fn_name in stage_fn_expected:
        if fn_name not in fn_map:
            fail_invariant(f"Required summary function '{fn_name}' missing in '{summary_label}'")


_PYTHON_EXEC_BASENAME_RE = re.compile(r"^python(?:\d+(?:\.\d+)*)?$")
_PYTHON_CONFIG_VAR_NAMES: Set[str] = {
    "PYTHON",
    "PYTHON3",
    "PYTHON_BIN",
    "PYTHON_EXE",
    "PYTHON_CMD",
    "PIPELINE_PYTHON",
}


def _is_python_executable_token(
    raw_tok: str,
    local_vars: Dict[str, Optional[List[str]]],
) -> bool:
    """Return True if raw_tok invokes python, python3, python3.x, or a configured Python variable."""
    unq = _unquote_bash_token(raw_tok.strip())
    if not unq:
        return False
    m_var = re.fullmatch(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}|\$([A-Za-z_][A-Za-z0-9_]*)", unq)
    if m_var:
        vname = m_var.group(1) or m_var.group(2)
        if vname in _PYTHON_CONFIG_VAR_NAMES:
            return True
        vals = local_vars.get(vname)
        if vals:
            for v in vals:
                if _PYTHON_EXEC_BASENAME_RE.match(os.path.basename(v)):
                    return True
        return False
    if _PYTHON_EXEC_BASENAME_RE.match(os.path.basename(unq)):
        return True
    return False


def _unwrap_bash_command_prefixes(cmd: List[str]) -> List[str]:
    """Strip shell control keywords, command/env wrappers, leading KEY=VAL assignments, and run_cmd/run_tool."""
    cur = list(cmd)
    while cur:
        head = cur[0]
        if head in {"if", "!", "then", "else", "elif", "do", "run_cmd", "command", "nohup", "time"}:
            cur = cur[1:]
            if head == "command" and cur and cur[0] in {"-p", "--"}:
                cur = cur[1:]
            continue
        if head == "env":
            cur = cur[1:]
            while cur:
                if cur[0] in {"-i", "-", "--", "-0", "--null", "-v"}:
                    tok = cur.pop(0)
                    if tok == "--":
                        break
                    continue
                if cur[0] in {"-u", "-C", "-S"} and len(cur) >= 2:
                    cur = cur[2:]
                    continue
                if cur[0].startswith("-") and not re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", cur[0]):
                    cur = cur[1:]
                    continue
                if re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", _unquote_bash_token(cur[0])):
                    cur = cur[1:]
                    continue
                break
            continue
        if head == "run_cmd_with_tee" and len(cur) >= 3:
            # run_cmd_with_tee <log> [--] <inner...>
            cur = cur[2:]
            if cur and cur[0] == "--":
                cur = cur[1:]
            continue
        if head == "run_tool" and len(cur) >= 5:
            # run_tool <step> <sif> <uri> <tool...>
            cur = cur[4:]
            continue
        if re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", _unquote_bash_token(head)) and len(cur) > 1:
            cur = cur[1:]
            continue
        break
    return cur


def _parse_python_invocation(
    cmd: List[str],
    local_vars: Dict[str, Optional[List[str]]],
) -> Optional[Tuple[str, Optional[str], List[str]]]:
    """If cmd invokes Python, return (mode, payload_or_script, argv_tokens).

    mode is:
      - 'stdin' for `python3` / `python3 - [args...]`
      - 'inline_c' for `python3 -c <code> [args...]`
      - 'script' for `python3 <script.py> [args...]`
      - 'module' for `python3 -m <mod> [args...]`
    """
    unwrapped = _unwrap_bash_command_prefixes(cmd)
    if not unwrapped or not _is_python_executable_token(unwrapped[0], local_vars):
        return None
    i = 1
    n = len(unwrapped)
    while i < n:
        tok = _unquote_bash_token(unwrapped[i])
        if tok == "--":
            i += 1
            break
        if tok == "-":
            return ("stdin", None, unwrapped[i + 1 :])
        if tok == "-c":
            if i + 1 >= n:
                return ("inline_c", None, [])
            return ("inline_c", unwrapped[i + 1], unwrapped[i + 2 :])
        if tok.startswith("-c") and len(tok) > 2:
            return ("inline_c", tok[2:], unwrapped[i + 1 :])
        if tok == "-m":
            if i + 1 >= n:
                return ("module", None, [])
            return ("module", unwrapped[i + 1], unwrapped[i + 2 :])
        if tok in {"-W", "-X", "--check-hash-based-pycs"}:
            i += 2
            continue
        if tok.startswith("-") and len(tok) > 1:
            i += 1
            continue
        return ("script", unwrapped[i], unwrapped[i + 1 :])
    if i < n:
        if _unquote_bash_token(unwrapped[i]) == "-":
            return ("stdin", None, unwrapped[i + 1 :])
        return ("script", unwrapped[i], unwrapped[i + 1 :])
    return ("stdin", None, [])


def _extract_subcommand_for_heredoc(cmd_context: str) -> List[str]:
    """Extract the Bash command tokens receiving a heredoc from cmd_context (handling $(...) wrappers)."""
    s = cmd_context.strip()
    # If heredoc was inside an unclosed $(..., focus on text after last unclosed $(
    depth_positions: List[int] = []
    in_s = False
    in_d = False
    j = 0
    while j < len(s):
        c = s[j]
        if c == "\\" and not in_s and j + 1 < len(s):
            j += 2
            continue
        if c == "'" and not in_d:
            in_s = not in_s
            j += 1
            continue
        if c == '"' and not in_s:
            in_d = not in_d
            j += 1
            continue
        if not in_s:
            if s[j : j + 2] == "$(" and s[j : j + 3] != "$((":
                depth_positions.append(j + 2)
                j += 2
                continue
            if c == ")" and depth_positions and not in_d:
                depth_positions.pop()
                j += 1
                continue
        j += 1
    if depth_positions:
        s = s[depth_positions[-1] :].strip()
    toks = _tokenize_bash_command(s)
    # Split on command separators and take the first/active command containing tokens before trailing pipe/&&
    # Note: if `a && python3 - <<EOF`, take last non-empty segment; if `cat <<EOF > out && echo ok`,
    # we preserve the segment before `&&` by checking if there are multiple segments.
    segs: List[List[str]] = []
    cur: List[str] = []
    for t in toks:
        if t in {"|", "|&", ";", "&&", "||"}:
            if cur:
                segs.append(cur)
                cur = []
        else:
            cur.append(t)
    if cur:
        segs.append(cur)
    if not segs:
        return []
    # Prefer any segment invoking python or cat/tee/bash/sh
    for seg in reversed(segs):
        clean_seg: List[str] = []
        skip_next = False
        for t in seg:
            if skip_next:
                skip_next = False
                continue
            if t in {">", ">>", ">|", "1>", "1>>", "1>|", "2>", "2>>", "2>|", "&>", "&>>", "<", "<<<"}:
                skip_next = True
                continue
            clean_seg.append(t)
        if clean_seg:
            return seg
    return segs[-1]


def _ast_matches_mag_filter_retained_copy(tree: ast.AST, call_node: ast.Call, env: Dict[str, Optional[List[str]]]) -> bool:
    """Verify exact allowlist contract for 09_filter_mags inline_python_retained_mag_fasta_copies."""
    if len(call_node.args) < 2:
        return False
    dst_arg = call_node.args[1]
    if not (
        isinstance(dst_arg, ast.Subscript)
        and isinstance(dst_arg.value, ast.Name)
        and dst_arg.value.id == "record"
        and isinstance(dst_arg.slice, ast.Constant)
        and dst_arg.slice.value == "output_path"
    ):
        return False
    if env.get("output_dir") != ["09_mags"]:
        return False
    # Verify AST explicitly derives output_path from os.path.join(output_dir, os.path.basename(source_path))
    # and enforces '.fa' extension on source_path.
    saw_output_path_join = False
    saw_fa_suffix_guard = False
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            if node.targets[0].id == "output_path":
                expr = node.value.body if isinstance(node.value, ast.IfExp) else node.value
                if (
                    isinstance(expr, ast.Call)
                    and isinstance(expr.func, ast.Attribute)
                    and expr.func.attr == "join"
                    and len(expr.args) == 2
                    and isinstance(expr.args[0], ast.Name)
                    and expr.args[0].id == "output_dir"
                    and isinstance(expr.args[1], ast.Call)
                    and isinstance(expr.args[1].func, ast.Attribute)
                    and expr.args[1].func.attr == "basename"
                    and len(expr.args[1].args) == 1
                    and isinstance(expr.args[1].args[0], ast.Name)
                    and expr.args[1].args[0].id == "source_path"
                ):
                    saw_output_path_join = True
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "endswith"
            and isinstance(node.func.value, ast.Name)
            and node.func.value.id == "source_path"
            and len(node.args) == 1
            and isinstance(node.args[0], ast.Constant)
            and node.args[0].value == ".fa"
        ):
            saw_fa_suffix_guard = True
    return saw_output_path_join and saw_fa_suffix_guard


def _analyze_python_heredoc_writes(
    py_source: str,
    sid: str,
    initial_env: Dict[str, Optional[List[str]]],
    stage_paths: Set[str],
    allowlisted_trees: Set[str],
    *,
    argv_map: Optional[Dict[int, Optional[List[str]]]] = None,
    bash_vars: Optional[Dict[str, Optional[List[str]]]] = None,
    bash_arrays: Optional[Dict[str, List[Optional[List[str]]]]] = None,
    active_allowlist_constructs: Optional[Set[str]] = None,
    is_unquoted_bash: bool = False,
    cwd_rel: str = "",
    observed_writes: Optional[Set[str]] = None,
) -> None:
    """Fail-closed AST inspection of inline Python heredocs and `-c` snippets for unregistered writes."""
    try:
        tree = ast.parse(py_source, filename=f"inline:{sid}")
    except SyntaxError as exc:
        fail_invariant(f"Invalid inline Python in '{sid}': {exc}")

    # Collect import aliases across the module
    path_ctors: Set[str] = {"Path", "PosixPath", "PurePath", "PurePosixPath"}
    pathlib_mods: Set[str] = {"pathlib"}
    os_mods: Set[str] = {"os"}
    os_path_mods: Set[str] = set()
    os_path_join_fns: Set[str] = set()
    os_direct: Dict[str, str] = {}
    shutil_mods: Set[str] = {"shutil"}
    shutil_direct: Dict[str, str] = {}
    io_mods: Set[str] = {"io", "codecs"}
    open_direct: Set[str] = {"open"}
    sys_mods: Set[str] = {"sys"}
    os_write_funcs = {"mkdir", "makedirs", "rename", "replace", "open", "symlink", "link"}
    shutil_write_funcs = {"copy", "copy2", "copyfile", "copytree", "move"}

    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                lname = alias.asname or alias.name
                if alias.name == "pathlib":
                    pathlib_mods.add(lname)
                elif alias.name == "os":
                    os_mods.add(lname)
                elif alias.name == "os.path":
                    if alias.asname:
                        os_path_mods.add(alias.asname)
                    else:
                        os_mods.add("os")
                elif alias.name == "shutil":
                    shutil_mods.add(lname)
                elif alias.name in {"io", "codecs"}:
                    io_mods.add(lname)
                elif alias.name == "sys":
                    sys_mods.add(lname)
        elif isinstance(node, ast.ImportFrom) and node.module:
            mod = node.module
            for alias in node.names:
                lname = alias.asname or alias.name
                if mod == "pathlib" and alias.name in {"Path", "PosixPath", "PurePath", "PurePosixPath"}:
                    path_ctors.add(lname)
                elif mod == "os":
                    if alias.name == "path":
                        os_path_mods.add(lname)
                    elif alias.name in os_write_funcs:
                        os_direct[lname] = alias.name
                elif mod == "os.path" and alias.name == "join":
                    os_path_join_fns.add(lname)
                elif mod == "shutil" and alias.name in shutil_write_funcs:
                    shutil_direct[lname] = alias.name
                elif mod in {"io", "codecs"} and alias.name == "open":
                    open_direct.add(lname)

    argv_values: Dict[int, Optional[List[str]]] = dict(argv_map or {})
    bvars: Dict[str, Optional[List[str]]] = dict(bash_vars or {})
    barrays: Dict[str, List[Optional[List[str]]]] = dict(bash_arrays or {})
    allow_constructs = active_allowlist_constructs or set()

    def _expand_str_literal(s: str) -> Tuple[List[str], bool]:
        if is_unquoted_bash and ("$" in s or "`" in s):
            branches, had_unres = _resolve_closed_bash_expr_branches(s, bvars, barrays)
            return branches, had_unres
        return [_strip_outdir_prefix(s)], False

    def _lookup_env_var(vname: str) -> Tuple[List[str], bool]:
        if vname in bvars:
            vals = bvars[vname]
            if vals is None or not vals:
                return [], True
            return list(vals), False
        if vname in _CLOSED_BASH_VAR_DICT:
            return [_CLOSED_BASH_VAR_DICT[vname]], False
        return [], True

    def _eval_expr_branches(node: ast.AST, env: Dict[str, Optional[List[str]]]) -> Tuple[List[str], bool]:
        """Evaluate Python path expression into (resolved_branches, had_unresolved)."""
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            return _expand_str_literal(node.value)
        if isinstance(node, ast.Name):
            if node.id not in env:
                return [], True
            vals = env[node.id]
            if vals is None or not vals:
                return [], True
            return list(vals), False
        if isinstance(node, ast.Subscript):
            # sys.argv[k]
            if (
                isinstance(node.value, ast.Attribute)
                and node.value.attr == "argv"
                and isinstance(node.value.value, ast.Name)
                and node.value.value.id in sys_mods
                and isinstance(node.slice, ast.Constant)
                and isinstance(node.slice.value, int)
            ):
                idx_k = node.slice.value
                vals = argv_values.get(idx_k)
                if vals is None or not vals:
                    return [], True
                return list(vals), False
            # os.environ["VAR"]
            if (
                isinstance(node.value, ast.Attribute)
                and node.value.attr == "environ"
                and isinstance(node.value.value, ast.Name)
                and node.value.value.id in os_mods
                and isinstance(node.slice, ast.Constant)
                and isinstance(node.slice.value, str)
            ):
                return _lookup_env_var(node.slice.value)
            return [], True
        if isinstance(node, ast.JoinedStr):
            combos: List[str] = [""]
            had_unres = False
            for val in node.values:
                if isinstance(val, ast.Constant) and isinstance(val.value, str):
                    parts, u = _expand_str_literal(val.value)
                elif isinstance(val, ast.FormattedValue):
                    parts, u = _eval_expr_branches(val.value, env)
                else:
                    return [], True
                if u or not parts:
                    return [], True
                nxt: List[str] = []
                for c in combos:
                    for p in parts:
                        nxt.append(c + p)
                if len(nxt) > 64:
                    return [], True
                combos = nxt
            return combos, had_unres
        if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Div, ast.Add)):
            l_vals, l_u = _eval_expr_branches(node.left, env)
            r_vals, r_u = _eval_expr_branches(node.right, env)
            if l_u or r_u or not l_vals or not r_vals:
                return [], True
            out: List[str] = []
            for lv in l_vals:
                for rv in r_vals:
                    if isinstance(node.op, ast.Div):
                        out.append(f"{lv.rstrip('/')}/{rv.lstrip('/')}")
                    else:
                        out.append(lv + rv)
            return (out, False) if len(out) <= 64 else ([], True)
        if isinstance(node, ast.Call):
            # os.path.join(...) or imported join(...)
            is_os_path_join = (
                (
                    isinstance(node.func, ast.Attribute)
                    and node.func.attr == "join"
                    and isinstance(node.func.value, ast.Attribute)
                    and node.func.value.attr == "path"
                    and isinstance(node.func.value.value, ast.Name)
                    and node.func.value.value.id in os_mods
                )
                or (
                    isinstance(node.func, ast.Attribute)
                    and node.func.attr == "join"
                    and isinstance(node.func.value, ast.Name)
                    and node.func.value.id in os_path_mods
                )
                or (isinstance(node.func, ast.Name) and node.func.id in os_path_join_fns)
            )
            # Path(...) or pathlib.Path(...)
            is_path_ctor = (
                (isinstance(node.func, ast.Name) and node.func.id in path_ctors)
                or (
                    isinstance(node.func, ast.Attribute)
                    and node.func.attr in {"Path", "PosixPath", "PurePath", "PurePosixPath"}
                    and isinstance(node.func.value, ast.Name)
                    and node.func.value.id in pathlib_mods
                )
            )
            if (is_os_path_join or is_path_ctor) and node.args and not node.keywords:
                combos = [""]
                for idx_a, arg in enumerate(node.args):
                    avals, au = _eval_expr_branches(arg, env)
                    if au or not avals:
                        return [], True
                    nxt = []
                    for c in combos:
                        for av in avals:
                            if idx_a == 0:
                                nxt.append(av.rstrip("/"))
                            else:
                                piece = av.strip("/")
                                nxt.append(f"{c}/{piece}" if (c and piece) else (c or piece))
                    if len(nxt) > 64:
                        return [], True
                    combos = nxt
                return combos, False
            # p.joinpath(...)
            if isinstance(node.func, ast.Attribute) and node.func.attr == "joinpath" and not node.keywords:
                base_vals, base_u = _eval_expr_branches(node.func.value, env)
                if base_u or not base_vals:
                    return [], True
                combos = [b.rstrip("/") for b in base_vals]
                for arg in node.args:
                    avals, au = _eval_expr_branches(arg, env)
                    if au or not avals:
                        return [], True
                    nxt = []
                    for c in combos:
                        for av in avals:
                            piece = av.strip("/")
                            nxt.append(f"{c}/{piece}" if (c and piece) else (c or piece))
                    if len(nxt) > 64:
                        return [], True
                    combos = nxt
                return combos, False
            # str(expr) / os.fspath(expr)
            if (
                (isinstance(node.func, ast.Name) and node.func.id == "str")
                or (
                    isinstance(node.func, ast.Attribute)
                    and node.func.attr == "fspath"
                    and isinstance(node.func.value, ast.Name)
                    and node.func.value.id in os_mods
                )
            ) and len(node.args) == 1:
                return _eval_expr_branches(node.args[0], env)
            # os.getenv("VAR") / os.environ.get("VAR")
            is_getenv = (
                (
                    isinstance(node.func, ast.Attribute)
                    and node.func.attr == "getenv"
                    and isinstance(node.func.value, ast.Name)
                    and node.func.value.id in os_mods
                )
                or (
                    isinstance(node.func, ast.Attribute)
                    and node.func.attr == "get"
                    and isinstance(node.func.value, ast.Attribute)
                    and node.func.value.attr == "environ"
                    and isinstance(node.func.value.value, ast.Name)
                    and node.func.value.value.id in os_mods
                )
            )
            if is_getenv and node.args and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, str):
                primary_vals, primary_u = _lookup_env_var(node.args[0].value)
                if len(node.args) >= 2:
                    fb_vals, fb_u = _eval_expr_branches(node.args[1], env)
                    if primary_u or fb_u:
                        return primary_vals + fb_vals, True
                    return primary_vals + fb_vals, False
                return primary_vals, primary_u
        return [], True

    def _check_write_target_node(target_node: Optional[ast.AST], op_label: str, env: Dict[str, Optional[List[str]]]) -> None:
        if target_node is None:
            fail_invariant(f"Inline Python {op_label} in stage '{sid}' missing write target")
        branches, had_unres = _eval_expr_branches(target_node, env)
        if had_unres or not branches:
            fail_invariant(f"Unresolvable inline Python {op_label} write target in stage '{sid}'")
        for raw_dst in branches:
            dst = raw_dst
            if cwd_rel and not _path_looks_like_outdir_target(dst) and not dst.startswith("/"):
                dst = f"{cwd_rel.rstrip('/')}/{dst.lstrip('./')}"
            if observed_writes is not None:
                observed_writes.add(dst)
            if not _path_matches_stage_product(dst, sid, stage_paths, allowlisted_trees):
                fail_invariant(
                    f"Inline Python {op_label} in stage '{sid}' targets unregistered path '{dst}'"
                )

    def _eval_open_mode(mode_node: Optional[ast.AST], env: Dict[str, Optional[List[str]]]) -> Tuple[Optional[str], bool]:
        """Return (mode_str_or_None_if_default_read, is_unresolved_or_write)."""
        if mode_node is None:
            return "r", False
        m_vals, m_u = _eval_expr_branches(mode_node, env)
        if m_u or not m_vals:
            return None, True
        for mv in m_vals:
            if any(ch in mv for ch in ("w", "a", "x", "+")):
                return mv, True
        return m_vals[0], False

    def _inspect_call(node: ast.Call, env: Dict[str, Optional[List[str]]]) -> None:
        # 1. open(...) / io.open(...) / codecs.open(...)
        is_builtin_open = (
            (isinstance(node.func, ast.Name) and node.func.id in open_direct)
            or (
                isinstance(node.func, ast.Attribute)
                and node.func.attr == "open"
                and isinstance(node.func.value, ast.Name)
                and node.func.value.id in io_mods
            )
        )
        if is_builtin_open:
            path_node: Optional[ast.AST] = node.args[0] if node.args else None
            mode_node: Optional[ast.AST] = node.args[1] if len(node.args) >= 2 else None
            for kw in node.keywords:
                if kw.arg in {"file", "filename"}:
                    path_node = kw.value
                elif kw.arg == "mode":
                    mode_node = kw.value
            _, is_write_or_unres = _eval_open_mode(mode_node, env)
            if is_write_or_unres:
                _check_write_target_node(path_node, "open", env)
            return

        # 2. os.open(path, flags)
        is_os_open = (
            (
                isinstance(node.func, ast.Attribute)
                and node.func.attr == "open"
                and isinstance(node.func.value, ast.Name)
                and node.func.value.id in os_mods
            )
            or (isinstance(node.func, ast.Name) and os_direct.get(node.func.id) == "open")
        )
        if is_os_open:
            path_node = node.args[0] if node.args else None
            flags_node = node.args[1] if len(node.args) >= 2 else None
            for kw in node.keywords:
                if kw.arg == "path":
                    path_node = kw.value
                elif kw.arg == "flags":
                    flags_node = kw.value
            is_provably_rdonly = (
                isinstance(flags_node, ast.Attribute)
                and flags_node.attr == "O_RDONLY"
                and isinstance(flags_node.value, ast.Name)
                and flags_node.value.id in os_mods
            )
            if not is_provably_rdonly:
                _check_write_target_node(path_node, "os.open", env)
            return

        # 3. Direct imported os write functions: mkdir, makedirs, rename, replace, symlink, link
        if isinstance(node.func, ast.Name) and node.func.id in os_direct:
            cname = os_direct[node.func.id]
            if cname in {"mkdir", "makedirs"}:
                tgt = node.args[0] if node.args else next((kw.value for kw in node.keywords if kw.arg in {"path", "name"}), None)
                _check_write_target_node(tgt, f"os.{cname}", env)
            elif cname in {"rename", "replace", "symlink", "link"}:
                tgt = node.args[1] if len(node.args) >= 2 else next((kw.value for kw in node.keywords if kw.arg == "dst"), None)
                _check_write_target_node(tgt, f"os.{cname}", env)
            return

        # 4. Direct imported shutil write functions: copy, copy2, copyfile, copytree, move
        if isinstance(node.func, ast.Name) and node.func.id in shutil_direct:
            cname = shutil_direct[node.func.id]
            if (
                sid == "09_filter_mags"
                and cname == "copy2"
                and "inline_python_retained_mag_fasta_copies" in allow_constructs
                and "09_mags/*.fa" in stage_paths
                and _ast_matches_mag_filter_retained_copy(tree, node, env)
            ):
                if observed_writes is not None:
                    observed_writes.add("09_mags/*.fa")
                return
            tgt = node.args[1] if len(node.args) >= 2 else next((kw.value for kw in node.keywords if kw.arg == "dst"), None)
            _check_write_target_node(tgt, f"shutil.{cname}", env)
            return

        # 5. Attribute calls: os.*, shutil.*, Path.*
        if isinstance(node.func, ast.Attribute):
            attr = node.func.attr
            recv = node.func.value
            if isinstance(recv, ast.Name) and recv.id in os_mods:
                if attr in {"mkdir", "makedirs"}:
                    tgt = node.args[0] if node.args else next((kw.value for kw in node.keywords if kw.arg in {"path", "name"}), None)
                    _check_write_target_node(tgt, f"os.{attr}", env)
                    return
                if attr in {"rename", "replace", "symlink", "link"}:
                    tgt = node.args[1] if len(node.args) >= 2 else next((kw.value for kw in node.keywords if kw.arg == "dst"), None)
                    _check_write_target_node(tgt, f"os.{attr}", env)
                    return
            if isinstance(recv, ast.Name) and recv.id in shutil_mods:
                if attr in shutil_write_funcs:
                    if (
                        sid == "09_filter_mags"
                        and attr == "copy2"
                        and "inline_python_retained_mag_fasta_copies" in allow_constructs
                        and "09_mags/*.fa" in stage_paths
                        and _ast_matches_mag_filter_retained_copy(tree, node, env)
                    ):
                        if observed_writes is not None:
                            observed_writes.add("09_mags/*.fa")
                        return
                    tgt = node.args[1] if len(node.args) >= 2 else next((kw.value for kw in node.keywords if kw.arg == "dst"), None)
                    _check_write_target_node(tgt, f"shutil.{attr}", env)
                    return
            # Path(p).write_text / write_bytes / touch / mkdir / symlink_to / hardlink_to
            if attr in {"write_text", "write_bytes", "touch", "mkdir", "symlink_to", "hardlink_to"}:
                _check_write_target_node(recv, f"Path.{attr}", env)
                return
            # Path(p).open(mode=...)
            if attr == "open":
                mode_node = node.args[0] if node.args else None
                for kw in node.keywords:
                    if kw.arg == "mode":
                        mode_node = kw.value
                _, is_write_or_unres = _eval_open_mode(mode_node, env)
                if is_write_or_unres:
                    _check_write_target_node(recv, "Path.open", env)
                return
            # Path(src).rename(dst) / Path(src).replace(dst) (distinguish str.replace(old, new) which has >=2 args)
            if attr == "rename" and (len(node.args) == 1 or any(kw.arg == "target" for kw in node.keywords)):
                tgt = node.args[0] if node.args else next((kw.value for kw in node.keywords if kw.arg == "target"), None)
                _check_write_target_node(tgt, "Path.rename", env)
                return
            if attr == "replace" and (
                (len(node.args) == 1 and not node.keywords)
                or (len(node.args) == 0 and any(kw.arg == "target" for kw in node.keywords))
            ):
                tgt = node.args[0] if node.args else next((kw.value for kw in node.keywords if kw.arg == "target"), None)
                _check_write_target_node(tgt, "Path.replace", env)
                return

    def _scan_expr(expr: Optional[ast.AST], env: Dict[str, Optional[List[str]]]) -> None:
        if expr is None:
            return
        for sub in ast.walk(expr):
            if isinstance(sub, ast.Call):
                _inspect_call(sub, env)

    def _merge_envs(
        env_a: Dict[str, Optional[List[str]]],
        env_b: Dict[str, Optional[List[str]]],
    ) -> Dict[str, Optional[List[str]]]:
        merged: Dict[str, Optional[List[str]]] = {}
        for k in set(env_a.keys()) | set(env_b.keys()):
            in_a = k in env_a
            in_b = k in env_b
            va = env_a.get(k)
            vb = env_b.get(k)
            if (in_a and va is None) or (in_b and vb is None):
                merged[k] = None
            elif in_a and in_b:
                assert va is not None and vb is not None
                merged[k] = list(dict.fromkeys(va + vb))
            elif in_a:
                merged[k] = list(va) if va is not None else None
            else:
                merged[k] = list(vb) if vb is not None else None
        return merged

    def _assign_target(target: ast.AST, value_node: ast.AST, env: Dict[str, Optional[List[str]]]) -> None:
        # Handle tuple unpacking from sys.argv[start:stop]
        if isinstance(target, (ast.Tuple, ast.List)) and isinstance(value_node, ast.Subscript):
            if (
                isinstance(value_node.value, ast.Attribute)
                and value_node.value.attr == "argv"
                and isinstance(value_node.value.value, ast.Name)
                and value_node.value.value.id in sys_mods
                and isinstance(value_node.slice, ast.Slice)
            ):
                start_i = value_node.slice.lower.value if (isinstance(value_node.slice.lower, ast.Constant) and isinstance(value_node.slice.lower.value, int)) else 0
                for offset, elt in enumerate(target.elts):
                    if isinstance(elt, ast.Name):
                        env[elt.id] = argv_values.get(start_i + offset)
                return
        if isinstance(target, ast.Name):
            vals, had_unres = _eval_expr_branches(value_node, env)
            env[target.id] = None if (had_unres or not vals) else vals
        elif isinstance(target, (ast.Tuple, ast.List)) and isinstance(value_node, (ast.Tuple, ast.List)):
            for elt, v_elt in zip(target.elts, value_node.elts):
                _assign_target(elt, v_elt, env)
        elif isinstance(target, (ast.Tuple, ast.List)):
            for elt in target.elts:
                if isinstance(elt, ast.Name):
                    env[elt.id] = None

    def _walk_stmts(stmts: List[ast.stmt], env: Dict[str, Optional[List[str]]]) -> Dict[str, Optional[List[str]]]:
        cur = dict(env)
        for st in stmts:
            if isinstance(st, ast.Assign):
                _scan_expr(st.value, cur)
                for tgt in st.targets:
                    _assign_target(tgt, st.value, cur)
            elif isinstance(st, ast.AnnAssign):
                _scan_expr(st.value, cur)
                if st.value is not None:
                    _assign_target(st.target, st.value, cur)
            elif isinstance(st, ast.AugAssign):
                _scan_expr(st.value, cur)
                if isinstance(st.target, ast.Name):
                    comb_node = ast.BinOp(left=ast.Name(id=st.target.id, ctx=ast.Load()), op=st.op, right=st.value)
                    vals, u = _eval_expr_branches(comb_node, cur)
                    cur[st.target.id] = None if (u or not vals) else vals
            elif isinstance(st, ast.Expr):
                _scan_expr(st.value, cur)
            elif isinstance(st, ast.Return):
                _scan_expr(st.value, cur)
            elif isinstance(st, ast.If):
                _scan_expr(st.test, cur)
                env_then = _walk_stmts(st.body, dict(cur))
                env_else = _walk_stmts(st.orelse, dict(cur)) if st.orelse else dict(cur)
                cur = _merge_envs(env_then, env_else)
            elif isinstance(st, (ast.For, ast.AsyncFor)):
                _scan_expr(st.iter, cur)
                loop_env = dict(cur)
                if isinstance(st.target, ast.Name):
                    loop_env[st.target.id] = None
                env_body = _walk_stmts(st.body, loop_env)
                env_else = _walk_stmts(st.orelse, dict(cur)) if st.orelse else dict(cur)
                cur = _merge_envs(env_body, env_else)
            elif isinstance(st, ast.While):
                _scan_expr(st.test, cur)
                env_body = _walk_stmts(st.body, dict(cur))
                env_else = _walk_stmts(st.orelse, dict(cur)) if st.orelse else dict(cur)
                cur = _merge_envs(env_body, env_else)
            elif isinstance(st, (ast.With, ast.AsyncWith)):
                for item in st.items:
                    _scan_expr(item.context_expr, cur)
                cur = _walk_stmts(st.body, cur)
            elif isinstance(st, ast.Try):
                env_try = _walk_stmts(st.body, dict(cur))
                merged_e = env_try
                for h in st.handlers:
                    merged_e = _merge_envs(merged_e, _walk_stmts(h.body, dict(cur)))
                if st.orelse:
                    merged_e = _merge_envs(merged_e, _walk_stmts(st.orelse, dict(env_try)))
                if st.finalbody:
                    merged_e = _walk_stmts(st.finalbody, merged_e)
                cur = merged_e
            elif isinstance(st, (ast.FunctionDef, ast.AsyncFunctionDef)):
                for dec in st.decorator_list:
                    _scan_expr(dec, cur)
                for df in st.args.defaults:
                    _scan_expr(df, cur)
                for df in st.args.kw_defaults:
                    _scan_expr(df, cur)
                fn_env = dict(cur)
                for arg in st.args.posonlyargs + st.args.args + st.args.kwonlyargs:
                    fn_env[arg.arg] = None
                if st.args.vararg:
                    fn_env[st.args.vararg.arg] = None
                if st.args.kwarg:
                    fn_env[st.args.kwarg.arg] = None
                _walk_stmts(st.body, fn_env)
            elif isinstance(st, ast.ClassDef):
                for dec in st.decorator_list:
                    _scan_expr(dec, cur)
                _walk_stmts(st.body, dict(cur))
            else:
                _scan_expr(st, cur)
        return cur

    _walk_stmts(tree.body, dict(initial_env))


BINDING_STATE_KNOWN = "KNOWN"
BINDING_STATE_TAINTED = "TAINTED"
BINDING_STATE_UNKNOWN = "UNKNOWN"


def _eval_printf_v_command(
    cmd: List[str],
    sid: str,
    local_vars: Dict[str, Optional[List[str]]],
    local_arrays: Dict[str, List[Optional[List[str]]]],
    scalar_states: Optional[Dict[str, str]] = None,
    scalar_taint_reasons: Optional[Dict[str, str]] = None,
) -> None:
    """Strictly evaluate `printf -v <var> <fmt> [args...]` with fail-closed semantics."""
    # Support `printf -v var fmt ...` and `printf -vvar fmt ...`
    if len(cmd) < 2:
        fail_invariant(f"Stage '{sid}' malformed printf -v statement")
    if cmd[1] == "-v":
        if len(cmd) < 4:
            fail_invariant(f"Stage '{sid}' printf -v missing target variable or format string")
        target_var = _unquote_bash_token(cmd[2])
        rest = cmd[3:]
    elif cmd[1].startswith("-v") and len(cmd[1]) > 2:
        target_var = _unquote_bash_token(cmd[1][2:])
        rest = cmd[2:]
    else:
        return

    if rest and rest[0] == "--":
        rest = rest[1:]
    if not rest:
        fail_invariant(f"Stage '{sid}' printf -v '{target_var}' missing format string")
    if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", target_var):
        fail_invariant(f"Stage '{sid}' printf -v uses unsupported or dynamic variable name {target_var!r}")

    fmt_raw = rest[0]
    arg_toks = rest[1:]

    # Reject dynamic format strings (containing unquoted/double-quoted $ or `)
    fmt_stripped = fmt_raw.strip()
    is_single_quoted_fmt = len(fmt_stripped) >= 2 and fmt_stripped[0] == "'" and fmt_stripped[-1] == "'" and "'" not in fmt_stripped[1:-1]
    if not is_single_quoted_fmt and ("$" in fmt_raw or "`" in fmt_raw):
        fail_invariant(f"Stage '{sid}' printf -v '{target_var}' uses dynamic format string {fmt_raw!r}")

    fmt_str = _unquote_bash_token(fmt_raw)

    # Parse format string: allow ONLY literal characters, '%%', '%s', and '%q'
    segments: List[str] = []
    arg_slots = 0
    buf_lit: List[str] = []
    i = 0
    n = len(fmt_str)
    while i < n:
        ch = fmt_str[i]
        if ch == "%":
            if i + 1 >= n:
                fail_invariant(f"Stage '{sid}' printf -v '{target_var}' has trailing '%' directive in {fmt_str!r}")
            nxt = fmt_str[i + 1]
            if nxt == "%":
                buf_lit.append("%")
                i += 2
                continue
            if nxt in {"s", "q"}:
                segments.append("".join(buf_lit))
                buf_lit = []
                arg_slots += 1
                i += 2
                continue
            fail_invariant(
                f"Stage '{sid}' printf -v '{target_var}' uses unsupported format directive '%{nxt}' in {fmt_str!r}"
            )
        buf_lit.append(ch)
        i += 1
    segments.append("".join(buf_lit))

    # Reject missing or extra arguments (Bash format recycling is ambiguous)
    if len(arg_toks) != arg_slots:
        fail_invariant(
            f"Stage '{sid}' printf -v '{target_var}' argument count {len(arg_toks)} does not match format directives {arg_slots}"
        )

    if arg_slots == 0:
        local_vars[target_var] = [segments[0]]
        if scalar_states is not None:
            scalar_states[target_var] = BINDING_STATE_KNOWN
        if scalar_taint_reasons is not None:
            scalar_taint_reasons.pop(target_var, None)
        return

    resolved_args: List[List[str]] = []
    any_unresolved = False
    any_outdir_arg = False
    for atok in arg_toks:
        abranches, a_unres = _resolve_closed_bash_expr_branches(atok, local_vars, local_arrays)
        if any(_path_looks_like_outdir_target(ab) for ab in abranches):
            any_outdir_arg = True
        if a_unres or not abranches:
            any_unresolved = True
        else:
            resolved_args.append(abranches)

    if any_unresolved:
        # Invalidate any prior binding (never resolve only first argument or root!)
        local_vars[target_var] = None
        if scalar_states is not None:
            scalar_states[target_var] = BINDING_STATE_TAINTED
        if scalar_taint_reasons is not None:
            scalar_taint_reasons[target_var] = (
                f"tainted scalar '{target_var}' (state={BINDING_STATE_TAINTED}) via unresolved 'printf -v'"
            )
        # Composed formats combining an outdir target with unresolved components fail closed immediately
        if (arg_slots > 1 or segments[0] or segments[-1]) and any_outdir_arg:
            fail_invariant(
                f"Stage '{sid}' printf -v '{target_var}' composed path has unresolved argument(s)"
            )
        return

    # Compute bounded Cartesian product across all resolved argument branches
    combos: List[str] = [segments[0]]
    for slot_idx, abranches in enumerate(resolved_args):
        tail_seg = segments[slot_idx + 1]
        nxt_combos: List[str] = []
        for prefix in combos:
            for val in abranches:
                nxt_combos.append(prefix + val + tail_seg)
        if len(nxt_combos) > 64:
            local_vars[target_var] = None
            if scalar_states is not None:
                scalar_states[target_var] = BINDING_STATE_TAINTED
            fail_invariant(f"Stage '{sid}' printf -v '{target_var}' exceeded branch resolution bound")
        combos = nxt_combos

    local_vars[target_var] = list(dict.fromkeys(combos))
    if scalar_states is not None:
        scalar_states[target_var] = BINDING_STATE_KNOWN
    if scalar_taint_reasons is not None:
        scalar_taint_reasons.pop(target_var, None)


def _scan_bash_statements_for_writes(
    bash_body: str,
    sid: str,
    local_vars: Dict[str, Any],
    stage_paths: Set[str],
    allowlisted_trees: Set[str],
    observed_writes: Set[str],
    cwd_rel: str = "",
    shared_dirs: Optional[Set[str]] = None,
    local_arrays: Optional[Dict[str, List[Optional[List[str]]]]] = None,
    active_allowlist_constructs: Optional[Set[str]] = None,
    python_script_invocations: Optional[Dict[str, List[Optional[List[str]]]]] = None,
) -> None:
    """Fail-closed scan of Bash statements, compound clauses, command substitutions, arrays, printf -v, and heredocs."""
    norm_vars: Dict[str, Optional[List[str]]] = {}
    scalar_states: Dict[str, str] = {k: BINDING_STATE_KNOWN for k in _CLOSED_BASH_VAR_DICT}
    scalar_taint_reasons: Dict[str, str] = {}
    for k, v in local_vars.items():
        if isinstance(v, str):
            norm_vars[k] = [v]
            scalar_states[k] = BINDING_STATE_KNOWN
        elif v is None:
            norm_vars[k] = None
            scalar_states[k] = BINDING_STATE_TAINTED
            scalar_taint_reasons[k] = f"tainted scalar '{k}' (state={BINDING_STATE_TAINTED})"
        else:
            norm_vars[k] = list(v)
            scalar_states[k] = BINDING_STATE_KNOWN

    arrays: Dict[str, List[Optional[List[str]]]] = {}
    array_states: Dict[str, str] = {}
    array_taint_reasons: Dict[str, str] = {}
    if local_arrays is not None:
        for k, v in local_arrays.items():
            arrays[k] = list(v)
            if any(elem is None for elem in v):
                array_states[k] = BINDING_STATE_TAINTED
                array_taint_reasons[k] = f"tainted array '{k}' (state={BINDING_STATE_TAINTED})"
            else:
                array_states[k] = BINDING_STATE_KNOWN

    py_invocations: Dict[str, List[Optional[List[str]]]] = (
        python_script_invocations if python_script_invocations is not None else {}
    )

    stmts, heredocs = _detach_heredocs_and_join_continuations(bash_body)
    out_flags = {
        "-o",
        "-O",
        "-h",
        "-j",
        "--output",
        "--outdir",
        "--out_dir",
        "--output-directory",
        "--outputDepth",
        "--report",
        "--tmpdir",
    }
    write_redirect_ops = {">", ">>", ">|", "1>", "1>>", "1>|", "2>", "2>>", "2>|", "&>", "&>>"}
    all_redirect_ops = write_redirect_ops | {"<", "<<<"}

    cur_cwd_rel = cwd_rel
    cur_cwd_unresolved = False

    def _normalize_candidate_rel(res: str) -> str:
        if not _path_looks_like_outdir_target(res) and not res.startswith("/"):
            if cur_cwd_rel:
                return f"{cur_cwd_rel.rstrip('/')}/{res.lstrip('./')}"
        return res

    def _is_unregistered_output_path(res: str) -> bool:
        norm_res = _normalize_candidate_rel(res)
        if _path_matches_stage_product(norm_res, sid, stage_paths, allowlisted_trees):
            return False
        if shared_dirs and norm_res in shared_dirs:
            return False
        if norm_res in {"02_assembly/final.contigs.fa", "05_binning/depth_matrix.txt"} or norm_res.startswith("00_inputs/"):
            return False
        if _path_looks_like_outdir_target(norm_res) or norm_res.startswith("/"):
            return True
        return False

    def _taint_scalar(vname: str, construct: str) -> None:
        scalar_states[vname] = BINDING_STATE_TAINTED
        norm_vars[vname] = None
        scalar_taint_reasons[vname] = f"tainted scalar '{vname}' [state={BINDING_STATE_TAINTED}] via {construct}"

    def _set_known_scalar(vname: str, vals: List[str]) -> None:
        scalar_states[vname] = BINDING_STATE_KNOWN
        norm_vars[vname] = list(vals)
        scalar_taint_reasons.pop(vname, None)

    def _taint_array(aname: str, construct: str) -> None:
        array_states[aname] = BINDING_STATE_TAINTED
        arrays[aname] = [None]
        array_taint_reasons[aname] = f"tainted array '{aname}' [state={BINDING_STATE_TAINTED}] via {construct}"

    def _set_known_array(aname: str, elems: List[Optional[List[str]]]) -> None:
        array_states[aname] = BINDING_STATE_KNOWN
        arrays[aname] = [list(e) if e is not None else None for e in elems]
        array_taint_reasons.pop(aname, None)

    def _clone_env() -> Dict[str, Any]:
        return {
            "norm_vars": {k: (list(v) if v is not None else None) for k, v in norm_vars.items()},
            "scalar_states": dict(scalar_states),
            "scalar_taint_reasons": dict(scalar_taint_reasons),
            "arrays": {k: [list(e) if e is not None else None for e in v] for k, v in arrays.items()},
            "array_states": dict(array_states),
            "array_taint_reasons": dict(array_taint_reasons),
            "cwd_rel": cur_cwd_rel,
            "cwd_unresolved": cur_cwd_unresolved,
        }

    def _restore_env(snap: Dict[str, Any]) -> None:
        nonlocal cur_cwd_rel, cur_cwd_unresolved
        norm_vars.clear()
        norm_vars.update({k: (list(v) if v is not None else None) for k, v in snap["norm_vars"].items()})
        scalar_states.clear()
        scalar_states.update(snap["scalar_states"])
        scalar_taint_reasons.clear()
        scalar_taint_reasons.update(snap["scalar_taint_reasons"])
        arrays.clear()
        arrays.update({k: [list(e) if e is not None else None for e in v] for k, v in snap["arrays"].items()})
        array_states.clear()
        array_states.update(snap["array_states"])
        array_taint_reasons.clear()
        array_taint_reasons.update(snap["array_taint_reasons"])
        if "cwd_rel" in snap:
            cur_cwd_rel = snap["cwd_rel"]
        if "cwd_unresolved" in snap:
            cur_cwd_unresolved = snap["cwd_unresolved"]

    def _merge_branch_envs(branch_snaps: List[Dict[str, Any]], construct_label: str) -> None:
        """Merge alternative control-flow branch snapshots using fail-closed taint rules:
          - safe + unsafe -> TAINTED
          - safe + unresolved -> TAINTED
          - same safe value in all branches -> KNOWN
          - divergent values -> TAINTED
        """
        if not branch_snaps:
            return
        if len(branch_snaps) == 1:
            _restore_env(branch_snaps[0])
            return

        # Merge scalars
        all_s_keys: Set[str] = set()
        for bs in branch_snaps:
            all_s_keys.update(bs["norm_vars"].keys())
            all_s_keys.update(bs["scalar_states"].keys())

        merged_norm_vars: Dict[str, Optional[List[str]]] = {}
        merged_s_states: Dict[str, str] = {}
        merged_s_reasons: Dict[str, str] = {}

        for v in all_s_keys:
            states_v: List[str] = []
            vals_v: List[Optional[List[str]]] = []
            reasons_v: List[str] = []
            for bs in branch_snaps:
                st = bs["scalar_states"].get(
                    v,
                    BINDING_STATE_KNOWN if v in _CLOSED_BASH_VAR_DICT else BINDING_STATE_UNKNOWN,
                )
                if v in bs["norm_vars"]:
                    val = bs["norm_vars"][v]
                elif v in _CLOSED_BASH_VAR_DICT and st == BINDING_STATE_KNOWN:
                    val = [_CLOSED_BASH_VAR_DICT[v]]
                else:
                    val = None
                states_v.append(st)
                vals_v.append(val)
                if v in bs["scalar_taint_reasons"]:
                    reasons_v.append(bs["scalar_taint_reasons"][v])

            # If untouched/identical across all branches, preserve state
            if all(st == states_v[0] and val == vals_v[0] for st, val in zip(states_v, vals_v)):
                if states_v[0] == BINDING_STATE_KNOWN and vals_v[0] is not None:
                    # If modified in branches to an unsafe output path, taint it
                    in_explicit = any(v in bs["norm_vars"] for bs in branch_snaps)
                    if in_explicit and any(_is_unregistered_output_path(p) for p in vals_v[0]):
                        merged_s_states[v] = BINDING_STATE_TAINTED
                        merged_norm_vars[v] = None
                        merged_s_reasons[v] = (
                            f"tainted scalar '{v}' [state={BINDING_STATE_TAINTED}] via unsafe {construct_label}"
                        )
                    else:
                        merged_s_states[v] = BINDING_STATE_KNOWN
                        if any(v in bs["norm_vars"] for bs in branch_snaps):
                            merged_norm_vars[v] = list(vals_v[0])
                elif states_v[0] == BINDING_STATE_TAINTED:
                    merged_s_states[v] = BINDING_STATE_TAINTED
                    merged_norm_vars[v] = None
                    merged_s_reasons[v] = (
                        reasons_v[0]
                        if reasons_v
                        else f"tainted scalar '{v}' [state={BINDING_STATE_TAINTED}] via {construct_label}"
                    )
                continue

            # Branches diverge or mix KNOWN with TAINTED/UNKNOWN
            merged_s_states[v] = BINDING_STATE_TAINTED
            merged_norm_vars[v] = None
            merged_s_reasons[v] = (
                reasons_v[0]
                if reasons_v
                else f"tainted scalar '{v}' [state={BINDING_STATE_TAINTED}] via divergent {construct_label}"
            )

        # Merge arrays
        all_a_keys: Set[str] = set()
        for bs in branch_snaps:
            all_a_keys.update(bs["arrays"].keys())
            all_a_keys.update(bs["array_states"].keys())

        merged_arrays: Dict[str, List[Optional[List[str]]]] = {}
        merged_a_states: Dict[str, str] = {}
        merged_a_reasons: Dict[str, str] = {}

        for a in all_a_keys:
            a_states: List[str] = []
            a_vals: List[Optional[List[Optional[List[str]]]]] = []
            a_reasons: List[str] = []
            for bs in branch_snaps:
                ast_val = bs["array_states"].get(a, BINDING_STATE_UNKNOWN)
                aval = bs["arrays"].get(a)
                a_states.append(ast_val)
                a_vals.append(aval)
                if a in bs["array_taint_reasons"]:
                    a_reasons.append(bs["array_taint_reasons"][a])

            if all(st == a_states[0] and val == a_vals[0] for st, val in zip(a_states, a_vals)):
                if a_states[0] == BINDING_STATE_KNOWN and a_vals[0] is not None:
                    has_bad = any(
                        elem is None or any(_is_unregistered_output_path(p) for p in elem)
                        for elem in a_vals[0]
                    )
                    if has_bad:
                        merged_a_states[a] = BINDING_STATE_TAINTED
                        merged_arrays[a] = [None]
                        merged_a_reasons[a] = (
                            f"tainted array '{a}' [state={BINDING_STATE_TAINTED}] via unsafe {construct_label}"
                        )
                    else:
                        merged_a_states[a] = BINDING_STATE_KNOWN
                        merged_arrays[a] = [list(e) if e is not None else None for e in a_vals[0]]
                elif a_states[0] == BINDING_STATE_TAINTED:
                    merged_a_states[a] = BINDING_STATE_TAINTED
                    merged_arrays[a] = [None]
                    merged_a_reasons[a] = (
                        a_reasons[0]
                        if a_reasons
                        else f"tainted array '{a}' [state={BINDING_STATE_TAINTED}] via {construct_label}"
                    )
                continue

            merged_a_states[a] = BINDING_STATE_TAINTED
            merged_arrays[a] = [None]
            merged_a_reasons[a] = (
                a_reasons[0]
                if a_reasons
                else f"tainted array '{a}' [state={BINDING_STATE_TAINTED}] via divergent {construct_label}"
            )

        norm_vars.clear()
        norm_vars.update(merged_norm_vars)
        scalar_states.clear()
        scalar_states.update(merged_s_states)
        scalar_taint_reasons.clear()
        scalar_taint_reasons.update(merged_s_reasons)
        arrays.clear()
        arrays.update(merged_arrays)
        array_states.clear()
        array_states.update(merged_a_states)
        array_taint_reasons.clear()
        array_taint_reasons.update(merged_a_reasons)

    def _find_tainted_refs(raw_tok: str) -> List[str]:
        cleaned_tok = _CLOSED_TERNARY_RE.sub("", raw_tok)
        details: List[str] = []
        for m_arr in re.finditer(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\[[^\]]+\]\}", cleaned_tok):
            aname = m_arr.group(1)
            if array_states.get(aname) == BINDING_STATE_TAINTED:
                reason = array_taint_reasons.get(
                    aname, f"tainted array '{aname}' [state={BINDING_STATE_TAINTED}]"
                )
                if reason not in details:
                    details.append(reason)
        for m_var in re.finditer(r"\$\{([A-Za-z_][A-Za-z0-9_]*)(?:[}#%/:-]|$)|\$([A-Za-z_][A-Za-z0-9_]*)(?![A-Za-z0-9_\[])", cleaned_tok):
            vname = m_var.group(1) or m_var.group(2)
            if vname and scalar_states.get(vname) == BINDING_STATE_TAINTED:
                reason = scalar_taint_reasons.get(
                    vname, f"tainted scalar '{vname}' [state={BINDING_STATE_TAINTED}]"
                )
                if reason not in details:
                    details.append(reason)
        return details

    def _resolve_target_branches(raw_tok: str) -> Tuple[List[str], bool]:
        branches, had_unres = _resolve_closed_bash_expr_branches(raw_tok, norm_vars, arrays)
        out: List[str] = []
        for res in branches:
            if not _path_looks_like_outdir_target(res) and not res.startswith("/"):
                if cur_cwd_unresolved:
                    had_unres = True
                    continue
                if cur_cwd_rel:
                    res = f"{cur_cwd_rel.rstrip('/')}/{res.lstrip('./')}"
            out.append(res)
        return out, had_unres

    def _record_and_check(raw_tok: str, kind: str) -> None:
        unq = _unquote_bash_token(raw_tok)
        if unq in {"/dev/null", "&1", "&2", "-", ""}:
            return
        if unq.startswith("/dev/"):
            return
        tainted_refs = _find_tainted_refs(raw_tok)
        if tainted_refs:
            fail_invariant(
                f"Stage '{sid}' {kind} uses tainted binding ({'; '.join(tainted_refs)}) in {raw_tok!r}"
            )
        branches, had_unres = _resolve_target_branches(raw_tok)
        if had_unres or not branches:
            fail_invariant(
                f"Stage '{sid}' {kind} uses unresolvable or ambiguous path expression {raw_tok!r}"
            )
        for res in branches:
            observed_writes.add(res)
            if not _path_matches_stage_product(res, sid, stage_paths, allowlisted_trees):
                if kind in {"mkdir", "output-flag"} and shared_dirs and res in shared_dirs:
                    continue
                fail_invariant(
                    f"Stage '{sid}' {kind} targets unregistered path '{res}' (from {raw_tok!r})"
                )

    def _extract_nonflag_args(args: List[str], flags_taking_arg: Set[str]) -> Tuple[List[str], Optional[str]]:
        """Extract positional args and optional -t / --target-directory destination."""
        pos: List[str] = []
        target_dir: Optional[str] = None
        i_a = 0
        after_dd = False
        while i_a < len(args):
            a = args[i_a]
            u = _unquote_bash_token(a)
            if not after_dd:
                if u == "--":
                    after_dd = True
                    i_a += 1
                    continue
                if u in {"-t", "--target-directory"} and i_a + 1 < len(args):
                    target_dir = args[i_a + 1]
                    i_a += 2
                    continue
                if u.startswith("--target-directory="):
                    target_dir = u.split("=", 1)[1]
                    i_a += 1
                    continue
                if u in flags_taking_arg and i_a + 1 < len(args):
                    i_a += 2
                    continue
                if u.startswith("-") and u != "-":
                    i_a += 1
                    continue
            pos.append(a)
            i_a += 1
        return pos, target_dir

    arr_assign_re = re.compile(
        r"^(?:(?:local|declare|typeset|export)\s+(?:-[A-Za-z]+\s+)*)?([A-Za-z_][A-Za-z0-9_]*)(\+?)=\((.*)\)$",
        re.DOTALL,
    )
    arr_sub_assign_re = re.compile(
        r"^(?:(?:local|declare|typeset|export)\s+(?:-[A-Za-z]+\s+)*)?([A-Za-z_][A-Za-z0-9_]*)\[([^\]]+)\](\+?)=(.*)$",
        re.DOTALL,
    )
    assign_re = re.compile(
        r"^(?:(?:local|declare|typeset|export)\s+(?:-[A-Za-z]+\s+)*)?([A-Za-z_][A-Za-z0-9_]*)(\+?)=(.*)$",
        re.DOTALL,
    )
    tracked_output_vars = {
        "CONTIGS",
        "DEPTH_FILE",
        "HQ_BINS_DIR",
        "kraken_out",
        "kraken_report",
        "bracken_out",
        "out_r1",
        "out_r2",
        "html_report",
        "json_report",
        "megahit_outdir",
        "bt2_index",
        "bam_sorted",
        "out_tsv",
    }

    if_stack: List[Dict[str, Any]] = []
    loop_stack: List[Dict[str, Any]] = []
    subshell_stack: List[Dict[str, Any]] = []
    loop_depth = 0
    case_depth = 0
    awaiting_case_pattern = False
    bracket_depth = 0
    in_pipeline_segment = False
    pipeline_compound_depth = 0
    pipeline_parent_env: Optional[Dict[str, Any]] = None
    pending_pipe_sep: Optional[str] = None

    def _process_scalar_assignment(vname: str, is_append: bool, vrhs: str, clause_context: str) -> None:
        if vrhs.startswith("("):
            return
        if is_append:
            if scalar_states.get(vname) != BINDING_STATE_KNOWN or norm_vars.get(vname) is None:
                _taint_scalar(vname, f"scalar append '{vname}+=...' ({clause_context})")
                return
            v_br, v_u = _resolve_closed_bash_expr_branches(vrhs, norm_vars, arrays)
            if v_u or not v_br:
                _taint_scalar(vname, f"unresolved scalar append '{vname}+=...' ({clause_context})")
                return
            cur_vals = norm_vars.get(vname) or [""]
            combined = [c + b for c in cur_vals for b in v_br]
            if len(combined) > 64 or any(_is_unregistered_output_path(p) for p in combined):
                _taint_scalar(vname, f"unsafe scalar append '{vname}+=...' ({clause_context})")
            else:
                _set_known_scalar(vname, combined)
            return

        if "$(mktemp" in vrhs:
            mt_m = re.search(r'mktemp\s+"?([^"\s)]+)"?', vrhs)
            if mt_m:
                mt_br, mt_u = _resolve_closed_bash_expr_branches(mt_m.group(1), norm_vars, arrays)
                if mt_u or not mt_br:
                    _taint_scalar(vname, f"unresolved mktemp assignment ({clause_context})")
                else:
                    _set_known_scalar(vname, mt_br)
            else:
                _taint_scalar(vname, f"unresolvable mktemp assignment ({clause_context})")
            return

        if "$(realpath" in vrhs:
            rp_m = re.search(r'realpath(?:\s+-m)?\s+"?([^"\s)]+)"?', vrhs)
            if rp_m:
                rp_br, rp_u = _resolve_closed_bash_expr_branches(rp_m.group(1), norm_vars, arrays)
                if rp_u or not rp_br:
                    _taint_scalar(vname, f"unresolved realpath assignment ({clause_context})")
                else:
                    _set_known_scalar(vname, rp_br)
            else:
                _taint_scalar(vname, f"unresolvable realpath assignment ({clause_context})")
            return

        v_br, v_u = _resolve_closed_bash_expr_branches(vrhs, norm_vars, arrays)
        if v_u or not v_br:
            if vname not in {"sample", "base"}:
                _taint_scalar(vname, f"unresolved assignment '{vname}=...' ({clause_context})")
            return

        if case_depth > 0:
            _taint_scalar(vname, f"unrepresentable case-arm assignment '{vname}=...'")
            return

        # If expression expands multiple default branches mixing safe and unsafe paths, taint it
        if len(v_br) > 1 and any(_is_unregistered_output_path(b) for b in v_br):
            _taint_scalar(vname, f"divergent default-value branches in '{vname}=...'")
            return

        # A previously TAINTED variable is cleared only by a complete SAFE reassignment
        if scalar_states.get(vname) == BINDING_STATE_TAINTED and any(
            _is_unregistered_output_path(b) for b in v_br
        ):
            _taint_scalar(vname, f"unsafe reassignment '{vname}=...' while tainted")
            return

        _set_known_scalar(vname, v_br)
        if vname in tracked_output_vars and not if_stack and loop_depth == 0 and not subshell_stack:
            for vb in v_br:
                if _path_looks_like_outdir_target(vb) and not _path_matches_stage_product(
                    vb, sid, stage_paths, allowlisted_trees
                ):
                    fail_invariant(
                        f"Stage '{sid}' binds variable '{vname}' to unregistered output path '{vb}'"
                    )

    def _process_clause_assignment(cmd_tokens: List[str], clause_context: str) -> bool:
        """Process array or scalar assignment tokens in a stripped clause. Returns True if clause was purely an assignment."""
        if not cmd_tokens:
            return False
        clause_str = " ".join(cmd_tokens).strip()

        # 1. Array literal assignment or append: arr=(...) / arr+=(...)
        m_arr_as = arr_assign_re.match(clause_str)
        if m_arr_as:
            aname = m_arr_as.group(1)
            is_append = m_arr_as.group(2) == "+"
            inner_arr = m_arr_as.group(3).strip()
            elem_toks = _tokenize_bash_command(inner_arr)
            resolved_elems: List[Optional[List[str]]] = []
            any_unres = False
            any_unreg = False
            for et in elem_toks:
                ebr, eu = _resolve_closed_bash_expr_branches(et, norm_vars, arrays)
                if eu or not ebr:
                    any_unres = True
                    resolved_elems.append(None)
                else:
                    resolved_elems.append(ebr)
                    if any(_is_unregistered_output_path(p) for p in ebr):
                        any_unreg = True

            if case_depth > 0:
                _taint_array(aname, f"unrepresentable case-arm array assignment '{aname}'")
                return True

            if is_append:
                if array_states.get(aname) == BINDING_STATE_TAINTED:
                    return True
                if any_unres:
                    _taint_array(aname, f"unresolved array append '{aname}+=(...)' ({clause_context})")
                    return True
                if loop_depth > 0 and any_unreg:
                    _taint_array(aname, f"unsafe loop array append '{aname}+=(...)' ({clause_context})")
                    return True
                cur_elems = list(arrays.get(aname, []))
                cur_elems.extend(resolved_elems)
                _set_known_array(aname, cur_elems)
            else:
                if any_unres:
                    _taint_array(
                        aname,
                        f"unresolved element in complete array assignment '{aname}=(...)' ({clause_context})",
                    )
                    return True
                if array_states.get(aname) == BINDING_STATE_TAINTED and any_unreg:
                    _taint_array(
                        aname,
                        f"unsafe complete array reassignment '{aname}=(...)' while tainted ({clause_context})",
                    )
                    return True
                _set_known_array(aname, resolved_elems)
            return True

        # 2. Array element subscript assignment: arr[idx]=rhs / arr[idx]+=rhs
        m_sub_as = arr_sub_assign_re.match(clause_str)
        if m_sub_as:
            aname = m_sub_as.group(1)
            idx_expr = m_sub_as.group(2).strip()
            is_elem_append = m_sub_as.group(3) == "+"
            vrhs = m_sub_as.group(4).strip()
            if case_depth > 0:
                _taint_array(aname, f"unrepresentable case-arm subscript assignment '{aname}[{idx_expr}]'")
                return True
            if is_elem_append:
                _taint_array(aname, f"indexed array append '{aname}[{idx_expr}]+=...' ({clause_context})")
                return True
            if not re.fullmatch(r"[0-9]+", idx_expr):
                _taint_array(
                    aname,
                    f"dynamic array index mutation '{aname}[{idx_expr}]=...' ({clause_context})",
                )
                return True
            idx_i = int(idx_expr)
            ebr, eu = _resolve_closed_bash_expr_branches(vrhs, norm_vars, arrays)
            if eu or not ebr:
                _taint_array(
                    aname,
                    f"unresolved RHS in indexed array assignment '{aname}[{idx_i}]=...' ({clause_context})",
                )
                return True
            # A tainted array remains tainted until a complete closed array reassignment
            if array_states.get(aname) == BINDING_STATE_TAINTED:
                return True
            arr_list = list(arrays.get(aname, []))
            while len(arr_list) <= idx_i:
                arr_list.append(None)
            arr_list[idx_i] = ebr
            if any(elem is None for elem in arr_list):
                arrays[aname] = arr_list
                array_states[aname] = BINDING_STATE_KNOWN
            else:
                _set_known_array(aname, arr_list)
            return True

        # 3. Multi-variable `local a b c=val` declaration
        if cmd_tokens[0] in {"local", "declare", "typeset", "export"} and len(cmd_tokens) > 2:
            if not any("(" in tok for tok in cmd_tokens):
                for dtok in cmd_tokens[1:]:
                    if dtok.startswith("-"):
                        continue
                    m_single = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)(\+?)=(.*)$", dtok, re.DOTALL)
                    if m_single:
                        _process_scalar_assignment(
                            m_single.group(1),
                            m_single.group(2) == "+",
                            m_single.group(3).strip(),
                            clause_context,
                        )
                return True

        # 4. Single scalar assignment: [local] var=rhs / var+=rhs
        if len(cmd_tokens) == 1 or (
            len(cmd_tokens) >= 2 and cmd_tokens[0] in {"local", "declare", "typeset", "export"}
        ):
            m_as = assign_re.match(clause_str)
            if m_as:
                _process_scalar_assignment(
                    m_as.group(1),
                    m_as.group(2) == "+",
                    m_as.group(3).strip(),
                    clause_context,
                )
                return True

        return False

    for stmt_idx, stmt in enumerate(stmts):
        # 1. Inspect ALL command substitutions $(...), `...`, <(...), >(...) inside this statement
        cmd_subs = _extract_command_substitutions(stmt)
        for cs_body in cmd_subs:
            if not cs_body.strip():
                continue
            _scan_bash_statements_for_writes(
                cs_body,
                sid,
                dict(norm_vars),
                stage_paths,
                allowlisted_trees,
                observed_writes,
                cwd_rel=cur_cwd_rel,
                shared_dirs=shared_dirs,
                local_arrays=arrays,
                active_allowlist_constructs=active_allowlist_constructs,
                python_script_invocations=py_invocations,
            )

        tokens = _tokenize_bash_command(stmt)
        if not tokens:
            continue

        # 2. Split statement into ordered clauses on |, |&, ;, ;;, &&, || keeping per-clause write redirections
        clauses: List[Tuple[Optional[str], List[str], List[Tuple[str, str, int]]]] = []
        cur_sep: Optional[str] = pending_pipe_sep
        pending_pipe_sep = None
        cur_cmd: List[str] = []
        cur_redirs: List[Tuple[str, str, int]] = []
        idx = 0
        while idx < len(tokens):
            tok = tokens[idx]
            if tok in all_redirect_ops and idx + 1 < len(tokens):
                if tok in write_redirect_ops:
                    cur_redirs.append((tok, tokens[idx + 1], len(cur_cmd)))
                idx += 2
                continue
            if tok in {"|", "|&", ";", ";;", "&&", "||"}:
                if cur_cmd or cur_redirs:
                    clauses.append((cur_sep, cur_cmd, cur_redirs))
                    cur_cmd = []
                    cur_redirs = []
                if tok == ";;" and case_depth > 0 and idx == len(tokens) - 1:
                    clauses.append((";;", [], []))
                    cur_sep = None
                else:
                    cur_sep = tok
                idx += 1
                continue
            if tok == ")":
                cur_cmd.append(tok)
                idx += 1
                # Consume any redirections immediately attached to this closing ')'
                while idx + 1 < len(tokens) and tokens[idx] in all_redirect_ops:
                    if tokens[idx] in write_redirect_ops:
                        cur_redirs.append((tokens[idx], tokens[idx + 1], len(cur_cmd)))
                    idx += 2
                if idx < len(tokens) and tokens[idx] in {"done", "fi", "elif", "else", "esac", "then"}:
                    clauses.append((cur_sep, cur_cmd, cur_redirs))
                    cur_cmd = []
                    cur_redirs = []
                    cur_sep = ";"
                continue
            cur_cmd.append(tok)
            idx += 1
        if cur_cmd or cur_redirs:
            clauses.append((cur_sep, cur_cmd, cur_redirs))
        elif cur_sep in {"|", "|&"}:
            pending_pipe_sep = cur_sep

        pending_and_base_env: Optional[Dict[str, Any]] = None
        pending_and_after_env: Optional[Dict[str, Any]] = None

        def _enter_pipeline_segment() -> None:
            nonlocal in_pipeline_segment, pipeline_compound_depth, pipeline_parent_env
            if not in_pipeline_segment:
                in_pipeline_segment = True
                pipeline_compound_depth = 0
                pipeline_parent_env = _clone_env()

        def _opener_leads_into_pipeline(start_c_idx: int, start_tok_idx: int) -> bool:
            opener = clauses[start_c_idx][1][start_tok_idx]
            if opener == "(":
                p_depth = 0
                for ci in range(start_c_idx, len(clauses)):
                    rcmd = clauses[ci][1]
                    t_start = start_tok_idx if ci == start_c_idx else 0
                    for ti in range(t_start, len(rcmd)):
                        op, cp = _count_unquoted_parens_in_tokens([rcmd[ti]])
                        p_depth += op - cp
                        if p_depth <= 0:
                            rem = rcmd[ti + 1 :]
                            if all(rt in {"}", "fi", "done", "esac"} for rt in rem):
                                follow_sep = clauses[ci + 1][0] if (ci + 1 < len(clauses)) else pending_pipe_sep
                                return follow_sep in {"|", "|&"}
                            return False
                return False
            if opener in {"{", "if", "for", "while", "until", "case"}:
                k_depth = 0
                for ci in range(start_c_idx, len(clauses)):
                    rcmd = clauses[ci][1]
                    t_start = start_tok_idx if ci == start_c_idx else 0
                    for ti in range(t_start, len(rcmd)):
                        tk = rcmd[ti]
                        if tk in {"{", "if", "for", "while", "until", "case"}:
                            k_depth += 1
                        elif tk in {"}", "fi", "done", "esac"}:
                            k_depth -= 1
                            if k_depth <= 0:
                                rem = rcmd[ti + 1 :]
                                if all(rt in {"}", ")", "fi", "done", "esac"} for rt in rem):
                                    follow_sep = clauses[ci + 1][0] if (ci + 1 < len(clauses)) else pending_pipe_sep
                                    return follow_sep in {"|", "|&"}
                                return False
                return False
            return False

        for c_idx, (c_sep, raw_cmd, c_redirs) in enumerate(clauses):
            nxt_sep = clauses[c_idx + 1][0] if (c_idx + 1 < len(clauses)) else pending_pipe_sep
            if c_sep == ";;" and case_depth > 0:
                awaiting_case_pattern = True
            was_awaiting_case_pattern = case_depth > 0 and awaiting_case_pattern
            is_case_pattern_pipe = was_awaiting_case_pattern and c_sep == "|"
            if c_sep in {"|", "|&"} and not is_case_pattern_pipe:
                in_pipeline_segment = True
                if pipeline_parent_env is not None:
                    _restore_env(pipeline_parent_env)
                else:
                    pipeline_parent_env = _clone_env()

            cond_base_env: Optional[Dict[str, Any]] = None
            is_ternary_or = False

            if c_sep == "&&" and not in_pipeline_segment:
                cond_base_env = _clone_env()
                if nxt_sep == "||":
                    pending_and_base_env = cond_base_env
            elif c_sep == "||" and not in_pipeline_segment:
                if pending_and_base_env is not None and pending_and_after_env is not None:
                    is_ternary_or = True
                    cond_base_env = pending_and_base_env
                    _restore_env(cond_base_env)
                else:
                    cond_base_env = _clone_env()
                pending_and_base_env = None

            # Process leading control-flow keywords on this clause
            cmd = list(raw_cmd)
            while cmd:
                if case_depth > 0 and awaiting_case_pattern and cmd[0] != "esac":
                    if ")" in cmd:
                        p_idx = cmd.index(")")
                        cmd = cmd[p_idx + 1 :]
                        awaiting_case_pattern = False
                        continue
                    if cmd[0].endswith(")") and not cmd[0].startswith("$("):
                        cmd = cmd[1:]
                        awaiting_case_pattern = False
                        continue
                    if nxt_sep == "|":
                        cmd = []
                        break
                kw = cmd[0]
                if kw == "[[":
                    break
                if (
                    not in_pipeline_segment
                    and kw in {"{", "(", "if", "for", "while", "until", "case"}
                    and _opener_leads_into_pipeline(c_idx, len(raw_cmd) - len(cmd))
                ):
                    _enter_pipeline_segment()
                if kw == "if":
                    if in_pipeline_segment:
                        pipeline_compound_depth += 1
                    if_stack.append(
                        {
                            "env_before": _clone_env(),
                            "branches": [],
                            "in_branch": False,
                            "has_else": False,
                            "branch_returned": False,
                        }
                    )
                    cmd = cmd[1:]
                    continue
                if kw == "then":
                    if if_stack:
                        _restore_env(if_stack[-1]["env_before"])
                        if_stack[-1]["in_branch"] = True
                        if_stack[-1]["branch_returned"] = False
                    cmd = cmd[1:]
                    continue
                if kw == "elif":
                    if if_stack:
                        top_if = if_stack[-1]
                        if top_if["in_branch"] and not top_if["branch_returned"]:
                            top_if["branches"].append(_clone_env())
                        _restore_env(top_if["env_before"])
                        top_if["in_branch"] = False
                        top_if["branch_returned"] = False
                    cmd = cmd[1:]
                    continue
                if kw == "else":
                    if if_stack:
                        top_if = if_stack[-1]
                        if top_if["in_branch"] and not top_if["branch_returned"]:
                            top_if["branches"].append(_clone_env())
                        _restore_env(top_if["env_before"])
                        top_if["in_branch"] = True
                        top_if["has_else"] = True
                        top_if["branch_returned"] = False
                    cmd = cmd[1:]
                    continue
                if kw == "fi":
                    if in_pipeline_segment and pipeline_compound_depth > 0:
                        pipeline_compound_depth -= 1
                    if if_stack:
                        top_if = if_stack.pop()
                        if top_if["in_branch"] and not top_if["branch_returned"]:
                            top_if["branches"].append(_clone_env())
                        merge_list = list(top_if["branches"])
                        if not top_if["has_else"]:
                            merge_list.append(top_if["env_before"])
                        if merge_list:
                            _merge_branch_envs(merge_list, "if/else conditional branch")
                        else:
                            _restore_env(top_if["env_before"])
                    cmd = cmd[1:]
                    continue
                if kw in {"for", "while", "until"}:
                    if in_pipeline_segment:
                        pipeline_compound_depth += 1
                    loop_stack.append({"kind": kw, "env_before": _clone_env()})
                    loop_depth = len(loop_stack)
                    if kw == "for":
                        if in_pipeline_segment:
                            fail_invariant(
                                f"Stage '{sid}' pipeline segment contains loop variable binding in 'for' loop"
                            )
                        if len(cmd) >= 2 and re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", cmd[1]):
                            lvar = cmd[1]
                            if lvar not in {"sample", "base"}:
                                _taint_scalar(lvar, f"for-loop variable '{lvar}'")
                        if "do" in cmd[1:]:
                            do_idx = cmd.index("do", 1)
                            cmd = cmd[do_idx + 1 :]
                            continue
                        cmd = []
                        break
                    cmd = cmd[1:]
                    continue
                if kw == "do":
                    cmd = cmd[1:]
                    continue
                if kw == "done":
                    if in_pipeline_segment and pipeline_compound_depth > 0:
                        pipeline_compound_depth -= 1
                    if loop_stack:
                        top_loop = loop_stack.pop()
                        loop_depth = len(loop_stack)
                        _merge_branch_envs([top_loop["env_before"], _clone_env()], f"{top_loop['kind']} loop")
                    else:
                        loop_depth = 0
                    cmd = cmd[1:]
                    continue
                if kw == "case":
                    if in_pipeline_segment:
                        pipeline_compound_depth += 1
                    case_depth += 1
                    awaiting_case_pattern = True
                    cmd = []
                    break
                if kw == "esac":
                    if in_pipeline_segment and pipeline_compound_depth > 0:
                        pipeline_compound_depth -= 1
                    case_depth = max(0, case_depth - 1)
                    awaiting_case_pattern = case_depth > 0
                    cmd = cmd[1:]
                    continue
                if kw == "{":
                    if in_pipeline_segment:
                        pipeline_compound_depth += 1
                    cmd = cmd[1:]
                    continue
                if kw == "}":
                    if in_pipeline_segment and pipeline_compound_depth > 0:
                        pipeline_compound_depth -= 1
                    cmd = cmd[1:]
                    continue
                if kw == "(" and bracket_depth == 0:
                    if in_pipeline_segment:
                        pipeline_compound_depth += 1
                    subshell_stack.append(
                        {
                            "env_before": _clone_env(),
                            "opened_at": (stmt_idx, c_idx),
                            "if_depth": len(if_stack),
                            "loop_depth": len(loop_stack),
                            "in_pipeline": in_pipeline_segment,
                        }
                    )
                    cmd = cmd[1:]
                    continue
                if kw in {"!", "run_cmd"}:
                    cmd = cmd[1:]
                    continue
                break

            if not in_pipeline_segment and not (case_depth > 0 and awaiting_case_pattern) and nxt_sep in {"|", "|&"}:
                _enter_pipeline_segment()

            clause_in_brackets = bracket_depth > 0
            for btok in cmd:
                if btok == "[[":
                    bracket_depth += 1
                    clause_in_brackets = True
                elif btok == "]]":
                    bracket_depth = max(0, bracket_depth - 1)

            closing_subshells = 0
            raw_close_positions: List[int] = []
            cur_raw_end = len(raw_cmd)
            while cmd and not clause_in_brackets and bracket_depth == 0:
                if cmd[-1] == "}":
                    if in_pipeline_segment and pipeline_compound_depth > 0:
                        pipeline_compound_depth -= 1
                    cmd.pop()
                    cur_raw_end -= 1
                    continue
                if cmd[-1] == ")" and len(subshell_stack) > closing_subshells:
                    open_p, close_p = _count_unquoted_parens_in_tokens(cmd)
                    if close_p > open_p:
                        if in_pipeline_segment and pipeline_compound_depth > 0:
                            pipeline_compound_depth -= 1
                        cmd.pop()
                        closing_subshells += 1
                        raw_close_positions.append(cur_raw_end)
                        cur_raw_end -= 1
                        continue
                break
            raw_close_positions.reverse()
            first_close_pos = raw_close_positions[0] - 1 if raw_close_positions else len(raw_cmd)

            clause_returned = bool(cmd and cmd[0] in {"return", "exit"})
            if clause_returned and c_sep not in {"&&", "||"} and if_stack and if_stack[-1]["in_branch"]:
                if_stack[-1]["branch_returned"] = True

            clause_context = (
                f"'{c_sep}' conditional clause"
                if c_sep in {"&&", "||"}
                else ("if/else branch" if if_stack else ("loop body" if loop_depth > 0 else "statement"))
            )

            if in_pipeline_segment and cmd:
                if cmd[0] in {"local", "declare", "typeset", "export"}:
                    fail_invariant(
                        f"Stage '{sid}' pipeline segment contains disallowed binding declaration '{cmd[0]}' in {' '.join(cmd)!r}"
                    )
                if re.match(r"^[A-Za-z_][A-Za-z0-9_]*(\[[^\]]+\])?\+?=", _unquote_bash_token(cmd[0])):
                    fail_invariant(
                        f"Stage '{sid}' pipeline segment contains disallowed assignment in {' '.join(cmd)!r}"
                    )

            # 3. Process scalar/array assignments inside this clause
            was_pure_assignment = _process_clause_assignment(cmd, clause_context)
            if in_pipeline_segment and was_pure_assignment:
                fail_invariant(
                    f"Stage '{sid}' pipeline segment contains disallowed variable or array assignment in {' '.join(cmd)!r}"
                )

            # 4. Validate inner write redirections on this clause (before any closing subshell ')')
            for _, r_target, r_pos in c_redirs:
                if r_pos <= first_close_pos:
                    _record_and_check(r_target, "redirect")

            if was_pure_assignment and cmd:
                # Also scan array-assignment tokens for embedded output flags (e.g. vamb_args_ref=(... --outdir ...))
                k = 1
                while k < len(cmd):
                    t = cmd[k]
                    if "=" in t and t.split("=", 1)[0] in out_flags:
                        _, fval = t.split("=", 1)
                        _record_and_check(fval, "output-flag")
                    elif t in out_flags and k + 1 < len(cmd):
                        if not (cmd[0].startswith("vamb_args_ref") and t == "-o"):
                            _record_and_check(cmd[k + 1], "output-flag")
                        k += 2
                        continue
                    k += 1

            if cmd and not was_pure_assignment:
                head = cmd[0]

                # Handle `printf -v` strictly (even inside compound statements!)
                if head == "printf" and len(cmd) >= 2 and (cmd[1] == "-v" or cmd[1].startswith("-v")):
                    if in_pipeline_segment:
                        fail_invariant(
                            f"Stage '{sid}' pipeline segment contains binding-mutating builtin 'printf -v' in {' '.join(cmd)!r}"
                        )
                    _eval_printf_v_command(cmd, sid, norm_vars, arrays, scalar_states, scalar_taint_reasons)
                elif head == "cd" and len(cmd) >= 2:
                    cd_args = [a for a in cmd[1:] if a not in {"--", "-L", "-P"}]
                    if cd_args:
                        cd_br, cd_u = _resolve_closed_bash_expr_branches(cd_args[0], norm_vars, arrays)
                        if cd_u or len(cd_br) != 1:
                            cur_cwd_unresolved = True
                        else:
                            cur_cwd_rel = cd_br[0]
                            cur_cwd_unresolved = False
                else:
                    # Check unwrapped command for inline Python (-c) or script invocations (recording argv)
                    py_inv = _parse_python_invocation(cmd, norm_vars)
                    handled_py_c = False
                    if py_inv is not None:
                        py_mode, py_payload, py_arg_toks = py_inv
                        parsed_argv: Dict[int, Optional[List[str]]] = {}
                        for arg_idx, atok in enumerate(py_arg_toks, start=1):
                            abr, au = _resolve_closed_bash_expr_branches(atok, norm_vars, arrays)
                            parsed_argv[arg_idx] = None if (au or not abr) else abr
                        if py_mode == "inline_c":
                            if py_payload is None:
                                fail_invariant(f"Stage '{sid}' python -c missing inline code argument")
                            p_strip = py_payload.strip()
                            is_sq = len(p_strip) >= 2 and p_strip[0] == "'" and p_strip[-1] == "'" and "'" not in p_strip[1:-1]
                            py_code = _unquote_bash_token(py_payload)
                            if not is_sq and ("$(" in py_code or "`" in py_code):
                                fail_invariant(f"Stage '{sid}' python -c uses dynamic command substitution in code")
                            _analyze_python_heredoc_writes(
                                py_code,
                                sid,
                                {},
                                stage_paths,
                                allowlisted_trees,
                                argv_map=parsed_argv,
                                bash_vars=norm_vars,
                                bash_arrays=arrays,
                                active_allowlist_constructs=active_allowlist_constructs,
                                is_unquoted_bash=not is_sq,
                                cwd_rel=cur_cwd_rel,
                                observed_writes=observed_writes,
                            )
                            handled_py_c = True
                        elif py_mode == "script" and py_payload is not None:
                            s_br, s_u = _resolve_target_branches(py_payload)
                            if not s_u and len(s_br) == 1:
                                arg_list = [parsed_argv.get(k) for k in range(1, len(py_arg_toks) + 1)]
                                py_invocations[s_br[0]] = arg_list

                    if not handled_py_c:
                        eff_cmd = _unwrap_bash_command_prefixes(cmd) if head in {"env", "command", "nohup", "time"} else cmd
                        if eff_cmd:
                            eff_head = eff_cmd[0]
                            if in_pipeline_segment and eff_head in {"read", "mapfile", "readarray", "unset"}:
                                fail_invariant(
                                    f"Stage '{sid}' pipeline segment contains binding-mutating builtin '{eff_head}' in {' '.join(cmd)!r}"
                                )

                            if eff_head == "read":
                                r_idx = 1
                                while r_idx < len(eff_cmd):
                                    rtok = _unquote_bash_token(eff_cmd[r_idx])
                                    if rtok == "--":
                                        r_idx += 1
                                        break
                                    if (
                                        rtok == "-a"
                                        or (rtok.startswith("-") and not rtok.startswith("--") and "a" in rtok[1:])
                                    ) and r_idx + 1 < len(eff_cmd):
                                        aname = _unquote_bash_token(eff_cmd[r_idx + 1])
                                        if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", aname):
                                            _taint_array(aname, f"'read -a {aname}'")
                                        r_idx += 2
                                        continue
                                    if rtok in {"-d", "-n", "-N", "-p", "-t", "-u"} and r_idx + 1 < len(eff_cmd):
                                        r_idx += 2
                                        continue
                                    if rtok.startswith("-"):
                                        r_idx += 1
                                        continue
                                    if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", rtok) and rtok not in {"sample", "base"}:
                                        _taint_scalar(rtok, f"'read {rtok}'")
                                    r_idx += 1
                            elif eff_head in {"mapfile", "readarray"}:
                                m_idx = 1
                                target_arr = "MAPFILE"
                                while m_idx < len(eff_cmd):
                                    mtok = _unquote_bash_token(eff_cmd[m_idx])
                                    if mtok == "--":
                                        if m_idx + 1 < len(eff_cmd):
                                            target_arr = _unquote_bash_token(eff_cmd[m_idx + 1])
                                        break
                                    if mtok in {"-d", "-n", "-O", "-s", "-u", "-C", "-c"} and m_idx + 1 < len(eff_cmd):
                                        m_idx += 2
                                        continue
                                    if mtok.startswith("-"):
                                        m_idx += 1
                                        continue
                                    target_arr = mtok
                                    break
                                if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", target_arr):
                                    _taint_array(target_arr, f"'{eff_head} {target_arr}'")
                            elif eff_head == "unset":
                                for utok in eff_cmd[1:]:
                                    u = _unquote_bash_token(utok)
                                    if u.startswith("-"):
                                        continue
                                    if "[" in u:
                                        aname = u.split("[", 1)[0]
                                        if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", aname):
                                            _taint_array(aname, f"'unset {u}'")
                                    elif re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", u):
                                        _taint_array(u, f"'unset {u}'")
                                        if u not in {"sample", "base"}:
                                            _taint_scalar(u, f"'unset {u}'")
                            elif eff_head == "mkdir":
                                pos, _ = _extract_nonflag_args(eff_cmd[1:], {"-m", "--mode", "-Z", "--context"})
                                for arg in pos:
                                    _record_and_check(arg, "mkdir")
                            elif eff_head == "touch":
                                pos, _ = _extract_nonflag_args(eff_cmd[1:], {"-d", "--date", "-r", "--reference", "-t"})
                                for arg in pos:
                                    _record_and_check(arg, "touch")
                            elif eff_head == "tee":
                                pos, _ = _extract_nonflag_args(eff_cmd[1:], {"--output-error"})
                                for arg in pos:
                                    _record_and_check(arg, "tee")
                            elif eff_head in {"cp", "mv", "ln"}:
                                pos, tdir = _extract_nonflag_args(eff_cmd[1:], {"-S", "--suffix", "--backup"})
                                if tdir is not None:
                                    _record_and_check(tdir, f"{eff_head}-dst")
                                elif len(pos) >= 2:
                                    _record_and_check(pos[-1], f"{eff_head}-dst")
                            elif eff_head == "install":
                                is_dir_mode = any(
                                    _unquote_bash_token(a) in {"-d", "--directory"} for a in eff_cmd[1:]
                                )
                                pos, tdir = _extract_nonflag_args(
                                    eff_cmd[1:],
                                    {"-m", "--mode", "-o", "--owner", "-g", "--group", "-S", "--suffix", "-Z", "--context", "--strip-program"},
                                )
                                if is_dir_mode:
                                    for arg in pos:
                                        _record_and_check(arg, "install-dst")
                                elif tdir is not None:
                                    _record_and_check(tdir, "install-dst")
                                elif len(pos) >= 2:
                                    _record_and_check(pos[-1], "install-dst")
                            elif head == "run_cmd_with_tee" and len(cmd) >= 2:
                                _record_and_check(cmd[1], "tee-log")
                            elif head == "run_tool_shell" and len(cmd) >= 5:
                                inner = _unquote_bash_token(cmd[4])
                                _scan_bash_statements_for_writes(
                                    inner,
                                    sid,
                                    dict(norm_vars),
                                    stage_paths,
                                    allowlisted_trees,
                                    observed_writes,
                                    cwd_rel=cur_cwd_rel,
                                    shared_dirs=shared_dirs,
                                    local_arrays=arrays,
                                    active_allowlist_constructs=active_allowlist_constructs,
                                    python_script_invocations=py_invocations,
                                )
                            elif head == "publish_sample_manifest" and len(cmd) >= 4:
                                _record_and_check(cmd[2], "publish-manifest")
                                _record_and_check(cmd[3], "publish-metadata")
                            elif head == "write_vamb_abundance_tsv" and len(cmd) >= 3:
                                _record_and_check(cmd[2], "vamb-abundance")
                            elif head == "normalize_binner_bins" and len(cmd) >= 3:
                                observed_writes.add(f"05_binning/{_unquote_bash_token(cmd[1])}/final_bins")
                            elif head == "bowtie2-build" and len(cmd) >= 3:
                                non_flags = [a for a in cmd[1:] if not a.startswith("-")]
                                if len(non_flags) >= 2:
                                    _record_and_check(non_flags[-1], "bowtie2-index-prefix")
                            elif head == "samtools" and len(cmd) >= 3 and cmd[1] == "index":
                                non_flags = [a for a in cmd[2:] if not a.startswith("-")]
                                if non_flags:
                                    s_br, s_u = _resolve_target_branches(non_flags[-1])
                                    if s_u or s_br != ["04_mapping/<sample>_sorted.bam"]:
                                        fail_invariant(f"Stage '{sid}' samtools index targets unexpected path {s_br!r}")
                                    observed_writes.add("04_mapping/<sample>_sorted.bam.bai")

                            # Scan output flags across commands (skip install/cp/mv/ln/touch/mkdir where -o/-t have different meanings)
                            if eff_head not in {"install", "chown", "chmod", "touch", "mkdir", "tee", "cp", "mv", "ln", "read", "mapfile", "readarray", "unset"}:
                                k = 1
                                while k < len(cmd):
                                    t = cmd[k]
                                    if "=" in t and t.split("=", 1)[0] in out_flags:
                                        _, fval = t.split("=", 1)
                                        _record_and_check(fval, "output-flag")
                                    elif t in out_flags and k + 1 < len(cmd):
                                        if not (head in {"vamb_args_ref+=", "vamb"} and t == "-o"):
                                            _record_and_check(cmd[k + 1], "output-flag")
                                        k += 2
                                        continue
                                    k += 1

            def _pop_one_subshell() -> None:
                nonlocal loop_depth, in_pipeline_segment, pipeline_compound_depth, pipeline_parent_env
                if not subshell_stack:
                    return
                top_sub = subshell_stack.pop()
                while len(if_stack) > top_sub["if_depth"]:
                    if_stack.pop()
                while len(loop_stack) > top_sub["loop_depth"]:
                    loop_stack.pop()
                loop_depth = len(loop_stack)
                _restore_env(top_sub["env_before"])
                if not top_sub.get("in_pipeline", False):
                    in_pipeline_segment = False
                    pipeline_compound_depth = 0
                    pipeline_parent_env = None

            closed_so_far = 0
            while (
                closed_so_far < closing_subshells
                and subshell_stack
                and subshell_stack[-1]["opened_at"] == (stmt_idx, c_idx)
            ):
                _pop_one_subshell()
                closed_so_far += 1
                target_pos = first_close_pos + closed_so_far
                for _, r_target, r_pos in c_redirs:
                    if (closed_so_far < closing_subshells and r_pos == target_pos) or (
                        closed_so_far == closing_subshells and r_pos >= target_pos
                    ):
                        _record_and_check(r_target, "redirect")

            # Merge conditional short-circuit ('&&' / '||') environments
            if c_sep == "&&" and cond_base_env is not None:
                if nxt_sep == "||":
                    pending_and_after_env = _clone_env()
                elif not clause_returned:
                    _merge_branch_envs([cond_base_env, _clone_env()], "'&&' conditional clause")
            elif c_sep == "||" and cond_base_env is not None:
                if is_ternary_or and pending_and_after_env is not None:
                    _merge_branch_envs([pending_and_after_env, _clone_env()], "'&&/||' conditional branches")
                    pending_and_after_env = None
                elif not clause_returned:
                    _merge_branch_envs([cond_base_env, _clone_env()], "'||' conditional clause")

            while closed_so_far < closing_subshells and subshell_stack:
                _pop_one_subshell()
                closed_so_far += 1
                pending_and_base_env = None
                pending_and_after_env = None
                target_pos = first_close_pos + closed_so_far
                for _, r_target, r_pos in c_redirs:
                    if (closed_so_far < closing_subshells and r_pos == target_pos) or (
                        closed_so_far == closing_subshells and r_pos >= target_pos
                    ):
                        _record_and_check(r_target, "redirect")

            if in_pipeline_segment and pipeline_compound_depth == 0 and nxt_sep not in {"|", "|&"}:
                if pipeline_parent_env is not None:
                    _restore_env(pipeline_parent_env)
                    pipeline_parent_env = None
                in_pipeline_segment = False

    while subshell_stack:
        top_sub = subshell_stack.pop()
        while len(if_stack) > top_sub["if_depth"]:
            if_stack.pop()
        while len(loop_stack) > top_sub["loop_depth"]:
            loop_stack.pop()
        loop_depth = len(loop_stack)
        _restore_env(top_sub["env_before"])

    while loop_stack:
        top_loop = loop_stack.pop()
        loop_depth = len(loop_stack)
        _merge_branch_envs([top_loop["env_before"], _clone_env()], f"unclosed {top_loop['kind']} loop")

    # Flush any unclosed if_stack frames conservatively (unrepresentable control flow -> merge/taint)
    while if_stack:
        top_if = if_stack.pop()
        if top_if["in_branch"] and not top_if["branch_returned"]:
            top_if["branches"].append(_clone_env())
        merge_list = list(top_if["branches"]) + [top_if["env_before"]]
        _merge_branch_envs(merge_list, "unclosed conditional control flow")

    # 5. Inspect ALL detached heredocs inside this body (Bash script heredocs first so script argv calls are recorded)
    deferred_py_heredocs: List[Tuple[str, str, str, bool, Optional[str], Optional[Tuple[str, Optional[str], List[str]]]]] = []
    for cmd_context, delim, hbody, is_quoted in heredocs:
        h_toks = _extract_subcommand_for_heredoc(cmd_context)
        # Extract any redirect targets on the heredoc command line (e.g. `cat > script.py` or `cat <<EOF > out.sh`)
        redir_targets: List[str] = []
        clean_htoks: List[str] = []
        idx_h = 0
        while idx_h < len(h_toks):
            ht = h_toks[idx_h]
            if ht in write_redirect_ops and idx_h + 1 < len(h_toks):
                r_br, r_u = _resolve_target_branches(h_toks[idx_h + 1])
                if not r_u:
                    redir_targets.extend(r_br)
                idx_h += 2
                continue
            if ht in {"<", "<<<"} and idx_h + 1 < len(h_toks):
                idx_h += 2
                continue
            clean_htoks.append(ht)
            idx_h += 1

        py_inv = _parse_python_invocation(clean_htoks, norm_vars)
        if py_inv is not None:
            deferred_py_heredocs.append((cmd_context, delim, hbody, is_quoted, None, py_inv))
            continue

        # Check if heredoc writes a `.py` file via cat/tee
        py_file_target: Optional[str] = None
        for rt in redir_targets:
            if rt.endswith(".py"):
                py_file_target = rt
                break
        if py_file_target is None and clean_htoks:
            unw = _unwrap_bash_command_prefixes(clean_htoks)
            if unw and unw[0] == "tee":
                pos, _ = _extract_nonflag_args(unw[1:], {"--output-error"})
                for pa in pos:
                    p_br, p_u = _resolve_target_branches(pa)
                    if not p_u:
                        for pb in p_br:
                            if pb.endswith(".py"):
                                py_file_target = pb
                                break
        if py_file_target is not None:
            deferred_py_heredocs.append((cmd_context, delim, hbody, is_quoted, py_file_target, None))
            continue

        # Check if heredoc executes a shell (bash/sh/dash/zsh) or writes a `.sh` script
        unw_h = _unwrap_bash_command_prefixes(clean_htoks)
        h_head_base = os.path.basename(_unquote_bash_token(unw_h[0])) if unw_h else ""
        writes_shell_script = any(
            rt.endswith(".sh") or rt.startswith("logs/mamba_scripts/") for rt in redir_targets
        )
        is_shell_exec = h_head_base in {"bash", "sh", "dash", "zsh"}
        if is_shell_exec or writes_shell_script:
            hcwd = "05_binning/metabinner" if "MB_" in delim else cur_cwd_rel
            _scan_bash_statements_for_writes(
                hbody,
                sid,
                dict(norm_vars),
                stage_paths,
                allowlisted_trees,
                observed_writes,
                cwd_rel=hcwd,
                shared_dirs=shared_dirs,
                local_arrays=arrays,
                active_allowlist_constructs=active_allowlist_constructs,
                python_script_invocations=py_invocations,
            )
        elif not is_quoted:
            # Unquoted data heredoc (`cat <<EOF > file`): outer Bash still executes $(...) / `...` inside hbody!
            for cs_body in _extract_command_substitutions(hbody):
                if cs_body.strip():
                    _scan_bash_statements_for_writes(
                        cs_body,
                        sid,
                        dict(norm_vars),
                        stage_paths,
                        allowlisted_trees,
                        observed_writes,
                        cwd_rel=cur_cwd_rel,
                        shared_dirs=shared_dirs,
                        local_arrays=arrays,
                        active_allowlist_constructs=active_allowlist_constructs,
                        python_script_invocations=py_invocations,
                    )

    # Now analyze ALL Python heredocs (both direct `python* <<...` and generated `.py` files)
    for cmd_context, delim, hbody, is_quoted, py_file_target, py_inv in deferred_py_heredocs:
        argv_map_h: Dict[int, Optional[List[str]]] = {}
        if py_inv is not None:
            _, _, py_arg_toks = py_inv
            for arg_idx, atok in enumerate(py_arg_toks, start=1):
                abr, au = _resolve_closed_bash_expr_branches(atok, norm_vars, arrays)
                argv_map_h[arg_idx] = None if (au or not abr) else abr
        elif py_file_target is not None:
            inv_args = py_invocations.get(py_file_target)
            if inv_args:
                for arg_idx, aval in enumerate(inv_args, start=1):
                    argv_map_h[arg_idx] = aval
        _analyze_python_heredoc_writes(
            hbody,
            sid,
            {},
            stage_paths,
            allowlisted_trees,
            argv_map=argv_map_h,
            bash_vars=norm_vars,
            bash_arrays=arrays,
            active_allowlist_constructs=active_allowlist_constructs,
            is_unquoted_bash=not is_quoted,
            cwd_rel=cur_cwd_rel,
            observed_writes=observed_writes,
        )

    # Propagate resolved scalar values back for callers (e.g. build_comebin_args helper checks)
    for k, v in norm_vars.items():
        if v is not None and len(v) == 1:
            local_vars[k] = v[0]


def validate_bash_output_parity(
    bash_script_text_or_path: str,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    *,
    is_path: bool = True,
    dynamic_allowlist: Optional[List[Dict[str, Any]]] = None,
    summary_script_path: Optional[str] = None,
    summary_script_text: Optional[str] = None,
) -> Dict[str, Any]:
    """Validate parity across Bash step_*, validation, checkpoint, cleanup, primary output, and summary generator."""
    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY
    if dynamic_allowlist is None:
        dynamic_allowlist = F09A_DYNAMIC_OUTPUT_ALLOWLIST

    bash_path_arg: Optional[str] = bash_script_text_or_path if is_path else None
    if is_path:
        try:
            with open(bash_script_text_or_path, "r", encoding="utf-8") as fh:
                script_text = fh.read()
        except OSError as exc:
            fail_invariant(f"Cannot read pipeline Bash script '{bash_script_text_or_path}' for parity check: {exc}")
    else:
        script_text = bash_script_text_or_path

    # Required structural Bash functions covering all F-09A-R surfaces
    mark_done_body = _extract_bash_function_body(script_text, "mark_done")
    ckpt_manifest_body = _extract_bash_function_body(script_text, "checkpoint_config_manifest")
    val_products_body = _extract_bash_function_body(script_text, "validate_step_products")
    prior_prod_body = _extract_bash_function_body(script_text, "validate_prior_stage_product")
    precond_body = _extract_bash_function_body(script_text, "verify_stage_preconditions")
    eval_ckpt_body = _extract_bash_function_body(script_text, "evaluate_checkpoints_and_assign_actions")
    ckpt_valid_body = _extract_bash_function_body(script_text, "checkpoint_is_valid")
    stage_prim_body = _extract_bash_function_body(script_text, "stage_primary_output")
    clean_stage_body = _extract_bash_function_body(script_text, "clean_stage_outputs")
    mat_plan_body = _extract_bash_function_body(script_text, "stage_materialization_plan")

    for fname, body in (
        ("mark_done", mark_done_body),
        ("checkpoint_config_manifest", ckpt_manifest_body),
        ("validate_step_products", val_products_body),
        ("validate_prior_stage_product", prior_prod_body),
        ("verify_stage_preconditions", precond_body),
        ("evaluate_checkpoints_and_assign_actions", eval_ckpt_body),
        ("stage_primary_output", stage_prim_body),
        ("clean_stage_outputs", clean_stage_body),
        ("stage_materialization_plan", mat_plan_body),
    ):
        if body is None:
            fail_invariant(f"Required Bash parity function '{fname}' missing in pipeline script")

    assert mark_done_body is not None
    assert ckpt_manifest_body is not None
    assert val_products_body is not None
    assert prior_prod_body is not None
    assert precond_body is not None
    assert eval_ckpt_body is not None
    assert stage_prim_body is not None
    assert clean_stage_body is not None
    assert mat_plan_body is not None

    if 'validate_step_products "${step}"' not in mark_done_body:
        fail_invariant("Bash mark_done does not invoke validate_step_products before writing checkpoint")
    has_legacy_ckpt_cfg = 'checkpoint_config_manifest "${step}" > "${CHECKPOINT_DIR}/${step}.config"' in mark_done_body
    has_legacy_ckpt_done = 'touch "${CHECKPOINT_DIR}/${step}.done"' in mark_done_body
    has_atomic_ckpt_pub = (
        'checkpoint_config_manifest "${step}"' in mark_done_body
        and '_f09b_publish_stage_checkpoints "${step}"' in mark_done_body
    )
    if not (has_legacy_ckpt_cfg or has_atomic_ckpt_pub):
        fail_invariant("Bash mark_done does not write .checkpoints/<stage>.config")
    if not (has_legacy_ckpt_done or has_atomic_ckpt_pub):
        fail_invariant("Bash mark_done does not write .checkpoints/<stage>.done")

    ckpt_integrity_bodies = [prior_prod_body, precond_body, eval_ckpt_body]
    if ckpt_valid_body is not None:
        ckpt_integrity_bodies.append(ckpt_valid_body)
    combined_ckpt_checks = "\n".join(ckpt_integrity_bodies)
    if ".done" not in combined_ckpt_checks or ".config" not in combined_ckpt_checks:
        fail_invariant("Bash checkpoint validation does not inspect both .done and .config files")
    if "_validate_step_products_quiet" not in combined_ckpt_checks and "validate_step_products" not in combined_ckpt_checks:
        fail_invariant("Bash checkpoint validation does not verify step products via validate_step_products")

    # Ensure synthetic scope 'pipeline' never appears in STAGE_IDS or _reg_stage
    if re.search(r"^\s*_reg_stage\s+pipeline\b", script_text, re.MULTILINE):
        fail_invariant("Synthetic scope 'pipeline' must never be registered via _reg_stage")

    mark_done_arms = _extract_case_arms(mark_done_body, "step")
    ckpt_manifest_arms = _extract_case_arms(ckpt_manifest_body, "step")
    val_step_arms = _extract_case_arms(val_products_body, "step")
    prim_arms = _extract_case_arms(stage_prim_body, "id")
    clean_arms = _extract_case_arms(clean_stage_body, "id")
    mat_arms = _extract_case_arms(mat_plan_body, "step")

    for sid in STAGE_IDS:
        if sid not in mark_done_arms:
            fail_invariant(f"Stage '{sid}' missing from Bash mark_done")
        if sid not in ckpt_manifest_arms:
            fail_invariant(f"Stage '{sid}' missing from Bash checkpoint_config_manifest")
        if sid not in val_step_arms:
            fail_invariant(f"Stage '{sid}' missing from Bash validate_step_products")
        if sid not in prim_arms:
            fail_invariant(f"Stage '{sid}' missing from Bash stage_primary_output")
        if sid not in clean_arms:
            fail_invariant(f"Stage '{sid}' missing from Bash clean_stage_outputs")
        if sid not in mat_arms:
            fail_invariant(f"Stage '{sid}' missing from Bash stage_materialization_plan")

    if PIPELINE_SCOPE_ID in mark_done_arms or PIPELINE_SCOPE_ID in val_step_arms or PIPELINE_SCOPE_ID in clean_arms:
        fail_invariant("Synthetic scope 'pipeline' cannot appear in stage checkpoint/validation/cleanup arms")

    # Verify F-08S validators are wired in Bash
    for f08s_type in _PRODUCT_VALIDATOR_DISPATCH:
        if f'_invoke_product_validator "{f08s_type}"' not in script_text:
            fail_invariant(f"F-08S validator '{f08s_type}' is not wired into Bash _invoke_product_validator calls")

    reg_by_stage_path: Dict[Tuple[str, str], Dict[str, Any]] = {
        (entry["stage_id"], entry["relative_path"]): entry for entry in output_registry
    }
    products_by_id: Dict[str, Dict[str, Any]] = {
        entry["product_id"]: entry for entry in output_registry
    }
    stage_by_id: Dict[str, Dict[str, Any]] = {
        entry["stage_id"]: entry for entry in AUTHORITATIVE_STAGE_REGISTRY
    }
    stage_all_paths: Dict[str, Set[str]] = {sid: set() for sid in STAGE_IDS}
    stage_cleanable_paths: Dict[str, Set[str]] = {sid: set() for sid in STAGE_IDS}
    stage_dir_paths: Dict[str, Set[str]] = {sid: set() for sid in STAGE_IDS}
    shared_dir_paths: Dict[str, Set[str]] = {sid: set() for sid in STAGE_IDS}

    for entry in output_registry:
        esid = entry["stage_id"]
        rel = entry["relative_path"]
        if esid in stage_all_paths:
            stage_all_paths[esid].add(rel)
            if entry["cleanup_scope"] not in {"never", "shared"} and entry["ownership"] not in {
                "user-input",
                "database-container",
                "log-status",
                "external-cache",
            }:
                stage_cleanable_paths[esid].add(rel)
            if entry["path_kind"] in {"directory", "directory-tree"}:
                stage_dir_paths[esid].add(rel)
        elif esid == PIPELINE_SCOPE_ID and entry["cleanup_scope"] == "shared":
            sg = entry.get("shared_group", "")
            for compat_sid in COMPATIBLE_SHARED_GROUPS.get(sg, set()):
                if compat_sid in shared_dir_paths:
                    shared_dir_paths[compat_sid].add(rel)

    # Validate dynamic output allowlist contract and verify each construct is bounded & recognized
    _validate_dynamic_output_allowlist(dynamic_allowlist, products_by_id, stage_by_id)
    known_allowlist_constructs: Dict[Tuple[str, str], Tuple[str, ...]] = {
        ("02_megahit", "megahit_raw_outdir_flag:-o ${megahit_outdir}"): ("02_megahit_raw_dir",),
        ("04_mapping", "bowtie2_build_index_prefix:${bt2_index}"): ("04_mapping_bowtie2_index",),
        ("04_mapping", "samtools_index_sidecar:${bam_sorted}"): ("04_mapping_bam_bai_indexes", "04_mapping_bam_csi_indexes"),
        ("05a_vamb", "vamb_outdir_and_normalize_symlinks"): ("05a_vamb_out_dir", "05a_vamb_raw_bins", "05a_vamb_final_bins"),
        ("05b_metabinner", "metabinner_outdir_and_normalize_symlinks"): ("05b_metabinner_out_dir", "05b_metabinner_raw_bins", "05b_metabinner_final_bins"),
        ("05c_comebin", "comebin_outdir_external_bams_and_normalize_symlinks"): ("05c_comebin_external_bams_dir", "05c_comebin_res_dir", "05c_comebin_raw_bins", "05c_comebin_final_bins"),
        ("06_refinement", "metawrap_bin_refinement_outdir_tree"): ("06_refinement_refined_bins", "06_refinement_stats", "06_refinement_work_files"),
        ("07_reassembly", "metawrap_reassemble_bins_outdir_tree"): ("07_reassembly_bins", "07_reassembly_stats", "07_reassembly_work_files"),
        ("08_checkm2", "checkm2_predict_outdir_tree"): ("08_checkm2_quality_report", "08_checkm2_diamond_output", "08_checkm2_protein_files"),
        ("09_filter_mags", "inline_python_retained_mag_fasta_copies"): ("09_filter_mags_retained_fastas",),
        ("10_gtdbtk", "gtdbtk_classify_wf_outdir_tree"): ("10_gtdbtk_bac120_summary", "10_gtdbtk_ar53_summary", "10_gtdbtk_classify_dir", "10_gtdbtk_align_dir", "10_gtdbtk_identify_dir", "10_gtdbtk_tmp_dir"),
    }
    allowlisted_trees_by_stage: Dict[str, Set[str]] = {sid: set() for sid in STAGE_IDS}
    allowlisted_constructs_by_stage: Dict[str, Set[str]] = {sid: set() for sid in STAGE_IDS}
    for a_ent in dynamic_allowlist:
        key = (a_ent["stage_id"], a_ent["construct"])
        if key not in known_allowlist_constructs or tuple(a_ent["expected_product_ids"]) != known_allowlist_constructs[key]:
            fail_invariant(
                f"Silent or unrecognized expansion in F09A_DYNAMIC_OUTPUT_ALLOWLIST: {key!r}"
            )
        allowlisted_constructs_by_stage[a_ent["stage_id"]].add(a_ent["construct"])
        for pid in a_ent["expected_product_ids"]:
            p_ent = products_by_id[pid]
            if p_ent["path_kind"] in {"directory", "directory-tree"}:
                allowlisted_trees_by_stage[a_ent["stage_id"]].add(p_ent["relative_path"])

    # Surface 3: stage_primary_output & mark_done main_prod parity
    for sid in STAGE_IDS:
        prim_arm = prim_arms[sid]
        prim_tokens = _tokenize_bash_command(prim_arm)
        if "echo" not in prim_tokens and "printf" not in prim_tokens:
            fail_invariant(f"Bash stage_primary_output for '{sid}' does not emit a path")
        arg_tok = prim_tokens[-1]
        branches, had_unres = _resolve_closed_bash_expr_branches(arg_tok)
        if had_unres or not branches:
            fail_invariant(f"Bash stage_primary_output for '{sid}' has unresolvable path {arg_tok!r}")
        expected_prim = _EXPECTED_STAGE_PRIMARY_OUTPUTS[sid]
        for br in branches:
            if br not in stage_all_paths[sid] or br not in expected_prim:
                fail_invariant(
                    f"Bash stage_primary_output mismatch for '{sid}': resolved '{br}', expected {sorted(expected_prim)}"
                )

        md_arm = mark_done_arms[sid]
        md_m = re.search(r'\bmain_prod="([^"]+)"', md_arm)
        if not md_m:
            fail_invariant(f"Bash mark_done missing main_prod assignment for '{sid}'")
        md_branches, md_unres = _resolve_closed_bash_expr_branches(
            md_m.group(1), ignore_none_sentinel=True
        )
        if md_unres or not md_branches:
            fail_invariant(
                f"Bash mark_done main_prod unresolvable for '{sid}': {md_m.group(1)!r}"
            )
        for md_br in md_branches:
            if md_br not in stage_all_paths[sid] or md_br not in expected_prim:
                fail_invariant(
                    f"Bash mark_done main_prod mismatch for '{sid}': resolved '{md_br}', expected {sorted(expected_prim)}"
                )

    # Surface 4: clean_stage_outputs parity
    for sid in STAGE_IDS:
        c_stmts, _ = _detach_heredocs_and_join_continuations(clean_arms[sid])
        c_joined = " ".join(c_stmts)
        m_arr = re.search(r"paths=\(([^)]*)\)", c_joined)
        if not m_arr:
            fail_invariant(f"Bash clean_stage_outputs missing paths=(...) array for '{sid}'")
        arr_tokens = _tokenize_bash_command(m_arr.group(1))
        if not arr_tokens:
            fail_invariant(f"Bash clean_stage_outputs has empty paths=(...) array for '{sid}'")
        for tok in arr_tokens:
            c_brs, c_unres = _resolve_closed_bash_expr_branches(tok)
            if c_unres or not c_brs:
                fail_invariant(f"Bash clean_stage_outputs for '{sid}' contains unresolvable path {tok!r}")
            for res in c_brs:
                if res not in stage_cleanable_paths[sid]:
                    fail_invariant(
                        f"Bash clean_stage_outputs for '{sid}' targets path '{res}' outside cleanable products of '{sid}'"
                    )

    # Surface 7: stage_materialization_plan parity
    for sid in STAGE_IDS:
        m_stmts, _ = _detach_heredocs_and_join_continuations(mat_arms[sid])
        mat_dirs: List[str] = []
        for mst in m_stmts:
            mtoks = _tokenize_bash_command(mst)
            if not mtoks:
                continue
            if mtoks[0] == "printf":
                # Skip format token '%s\n'
                for tok in mtoks[2:]:
                    m_brs, m_unres = _resolve_closed_bash_expr_branches(tok)
                    if m_unres or not m_brs:
                        fail_invariant(f"Bash stage_materialization_plan for '{sid}' has unresolvable path {tok!r}")
                    mat_dirs.extend(m_brs)
        if not mat_dirs:
            fail_invariant(f"Bash stage_materialization_plan for '{sid}' emits zero directories")
        allowed_mat = stage_dir_paths[sid] | shared_dir_paths[sid]
        for mdir in mat_dirs:
            if mdir not in allowed_mat:
                fail_invariant(
                    f"Bash stage_materialization_plan for '{sid}' materializes unregistered or cross-stage directory '{mdir}'"
                )

    # Surface 5: validate_step_products bounded hybrid parity
    bash_fn_to_val_ids: Dict[str, Set[str]] = {
        "validate_fastq_file": {"fastq"},
        "validate_sample_manifest": {"sample-manifest"},
        "validate_fasta_file": {"fasta", "retained-mags-dir"},
        "validate_kraken_output_tsv": {"kraken-output"},
        "validate_kraken_report_tsv": {"kraken-report"},
        "validate_bracken_tsv": {"bracken"},
        "validate_bam_file": {"bam"},
        "validate_bai_file": {"bai"},
        "validate_csi_file": {"csi"},
        "validate_jgi_depth_tsv": {"jgi-depth"},
        "validate_vamb_abundance_tsv": {"vamb-abundance-tsv"},
        "_validate_bins_dir_fastas": {"bins-dir"},
        "require_nonempty_file": {"sample-manifest", "nonempty-file", "summary-tsv", "summary-meta-json"},
        "validate_checkm2_tsv": {"checkm2-tsv"},
        "validate_mag_filter_manifest_tsv": {"mag-filter-manifest"},
        "require_files_matching": {"retained-mags-dir"},
        "validate_gtdbtk_tsv": {"gtdbtk-tsv"},
        "validate_tsv_table_nonempty": {"coverm-abundance-tsv"},
    }
    val_fn_names = set(bash_fn_to_val_ids.keys())
    bash_checked_paths: Dict[str, Set[str]] = {sid: set() for sid in STAGE_IDS}

    for sid in STAGE_IDS:
        arm_body = val_step_arms[sid]
        v_stmts, _ = _detach_heredocs_and_join_continuations(arm_body)
        extracted: List[Tuple[str, str]] = []
        loop_vars: Dict[str, List[str]] = {}
        saw_09_require = False
        saw_09_find_fasta_loop = False

        # First pass: collect explicit `for var in ...; do` loop item lists
        expanded_stmts: List[str] = []
        for idx, stmt in enumerate(v_stmts):
            m_for = re.match(r"^\s*for\s+([A-Za-z_][A-Za-z0-9_]*)\s+in\s+(.*?)(?:;\s*|\s+)do\b(.*)$", stmt)
            if m_for:
                lvar = m_for.group(1)
                list_raw = m_for.group(2).strip()
                rest_after_do = m_for.group(3).strip()
                if '"${samples[@]}"' in list_raw or '"${ACTIVE_SAMPLE_IDS[@]}"' in list_raw:
                    loop_vars[lvar] = ["<sample>"]
                else:
                    ltoks = _tokenize_bash_command(list_raw)
                    resolved_items: List[str] = []
                    for lt in ltoks:
                        r_brs, r_u = _resolve_closed_bash_expr_branches(lt)
                        if r_u or not r_brs:
                            fail_invariant(
                                f"Unresolvable loop item {lt!r} in validate_step_products for '{sid}'"
                            )
                        resolved_items.extend(r_brs)
                    loop_vars[lvar] = resolved_items
                if rest_after_do:
                    expanded_stmts.append(rest_after_do)
                continue
            expanded_stmts.append(stmt)

        # Check inner MAG FASTA validation in 09_filter_mags explicitly
        if sid == "09_filter_mags":
            joined_v = "\n".join(v_stmts)
            if re.search(r'find\s+-L\s+"\$\{MAGS_DIR\}"\s+.*-name\s+[\'"]\*\.fa[\'"]', joined_v) and "validate_fasta_file" in joined_v:
                saw_09_find_fasta_loop = True

        for stmt in expanded_stmts:
            # Split compound statements on &&, ||, ;
            parts = [p.strip() for p in re.split(r"\s*(?:&&|\|\||;)\s*", stmt) if p.strip()]
            for part in parts:
                toks = _tokenize_bash_command(part)
                while toks and toks[0] in {"if", "elif", "then", "else", "do", "!"}:
                    toks = toks[1:]
                if not toks:
                    continue
                fn_name = toks[0]
                if fn_name not in val_fn_names:
                    continue
                if len(toks) < 2:
                    fail_invariant(f"Validation call '{fn_name}' missing path argument in '{sid}'")
                arg1 = toks[1]
                arg2 = toks[2] if len(toks) >= 3 else ""

                if fn_name == "require_files_matching":
                    u1 = _unquote_bash_token(arg1)
                    u2 = _unquote_bash_token(arg2)
                    if u1 == "${MAGS_DIR}" and u2 == "*.fa":
                        extracted.append((fn_name, "09_mags/*.fa"))
                        if sid == "09_filter_mags":
                            saw_09_require = True
                        continue
                    r1_brs, r1_u = _resolve_closed_bash_expr_branches(arg1)
                    if r1_u or not r1_brs:
                        fail_invariant(f"Unresolvable require_files_matching path {arg1!r} in '{sid}'")
                    for r1 in r1_brs:
                        extracted.append((fn_name, f"{r1}/{u2}"))
                    continue

                # Check if arg1 references an active `for <lvar> in ...` loop variable
                u_arg1 = _unquote_bash_token(arg1)
                m_lvar = re.fullmatch(r"\$\{?([A-Za-z_][A-Za-z0-9_]*)\}?", u_arg1)
                if m_lvar and m_lvar.group(1) in loop_vars:
                    for item_val in loop_vars[m_lvar.group(1)]:
                        extracted.append((fn_name, item_val))
                    continue

                if u_arg1 in {"${CONTIGS}", "$CONTIGS"}:
                    continue  # Upstream assembly validated by consumer
                if sid == "04_mapping":
                    if u_arg1 == "${bam}":
                        extracted.append((fn_name, "04_mapping/<sample>_sorted.bam"))
                        continue
                    if u_arg1 in {"${bam}.bai", "${bam%.bam}.bai"}:
                        extracted.append((fn_name, "04_mapping/<sample>_sorted.bam.bai"))
                        continue
                    if u_arg1 in {"${bam}.csi", "${bam%.bam}.csi"}:
                        extracted.append((fn_name, "04_mapping/<sample>_sorted.bam.csi"))
                        continue
                if sid == "09_filter_mags" and u_arg1 == "${path}":
                    extracted.append((fn_name, "09_mags/*.fa"))
                    continue

                norm_brs, norm_u = _resolve_closed_bash_expr_branches(
                    arg1, {"sample": ["<sample>"], "base": ["<sample>"]}
                )
                if norm_u or not norm_brs:
                    fail_invariant(
                        f"Unresolvable path expression {arg1!r} in validate_step_products for '{sid}'"
                    )
                for norm_val in norm_brs:
                    extracted.append((fn_name, norm_val))

        if sid == "09_filter_mags" and (not saw_09_require or not saw_09_find_fasta_loop):
            fail_invariant(
                "Bash validate_step_products for '09_filter_mags' must enforce both require_files_matching '*.fa' and inner validate_fasta_file loop"
            )

        if not extracted:
            fail_invariant(f"Bash validate_step_products for '{sid}' extracted zero product validations")

        for fn_name, norm_path in extracted:
            bash_checked_paths[sid].add(norm_path)
            reg_entry = reg_by_stage_path.get((sid, norm_path))
            if reg_entry is None:
                fail_invariant(
                    f"Product '{norm_path}' required by Bash validate_step_products for '{sid}' is absent from output registry"
                )
            if not reg_entry["checkpoint_relevant"]:
                fail_invariant(
                    f"Product '{norm_path}' validated by Bash validate_step_products for '{sid}' must be checkpoint_relevant=True"
                )
            allowed_vals = bash_fn_to_val_ids.get(fn_name, set())
            if allowed_vals and reg_entry["validator"] not in allowed_vals:
                fail_invariant(
                    f"Validator mismatch for '{sid}' product '{norm_path}': Bash uses {fn_name}, registry declares '{reg_entry['validator']}'"
                )

    # Raw normalized binner targets dereferenced via final_bins symlinks and recorded in checkpoint_config_manifest
    binner_deref_targets: Dict[Tuple[str, str], Tuple[str, ...]] = {
        ("05a_vamb", "05_binning/vamb/vamb_out/bins"): ("${VAMB_DIR}/vamb_out/bins",),
        ("05b_metabinner", "05_binning/metabinner/metabinner_out/result_bins"): ("${METABINNER_DIR}/metabinner_out",),
        ("05c_comebin", "05_binning/comebin/comebin_res/comebin_res_bins"): (
            "${COMEBIN_DIR}/comebin_res/comebin_res_bins",
            "${comebin_output_dir}/comebin_res/comebin_res_bins",
        ),
    }

    # Surface 6: checkpoint_config_manifest parity
    all_registered_paths: Set[str] = {entry["relative_path"] for entry in output_registry}
    for sid in STAGE_IDS:
        cm_stmts, _ = _detach_heredocs_and_join_continuations(ckpt_manifest_arms[sid])
        cm_locals: Dict[str, Optional[List[str]]] = {"sample": ["<sample>"], "base": ["<sample>"]}
        if sid == "05c_comebin":
            cm_locals["comebin_output_dir"] = ["05_binning/comebin"]
        for cm_stmt in cm_stmts:
            cm_toks = _tokenize_bash_command(cm_stmt)
            if not cm_toks:
                continue
            if cm_toks[0] == "append_file_fingerprint" and len(cm_toks) >= 3:
                cm_brs, _ = _resolve_closed_bash_expr_branches(cm_toks[2], cm_locals)
                for res in cm_brs:
                    if _path_looks_like_outdir_target(res) and res not in all_registered_paths:
                        fail_invariant(
                            f"Bash checkpoint_config_manifest for '{sid}' fingerprints unregistered path '{res}'"
                        )
            elif cm_toks[0] == "append_fasta_bins_manifest" and len(cm_toks) >= 3:
                cm_brs, _ = _resolve_closed_bash_expr_branches(cm_toks[2], cm_locals)
                for res in cm_brs:
                    if _path_looks_like_outdir_target(res) and res not in all_registered_paths:
                        fail_invariant(
                            f"Bash checkpoint_config_manifest for '{sid}' fingerprints unregistered FASTA dir '{res}'"
                        )

    # Detect checkpoint_relevant registry products not represented in Bash integrity checks
    for entry in output_registry:
        if not entry["checkpoint_relevant"]:
            continue
        sid = entry["stage_id"]
        rel = entry["relative_path"]
        if entry["ownership"] == "checkpoint-metadata":
            continue
        if rel in bash_checked_paths.get(sid, set()):
            continue
        manifest_tokens = binner_deref_targets.get((sid, rel), ())
        if manifest_tokens and any(tok in ckpt_manifest_arms.get(sid, "") for tok in manifest_tokens):
            continue
        fail_invariant(
            f"Checkpoint-relevant product '{entry['product_id']}' ('{rel}') for stage '{sid}' "
            "is not represented in Bash validate_step_products or checkpoint_config_manifest integrity checks"
        )

    # Surface 1 & 2: step_* execution functions & mark_done calls inside step_*
    step_required_writes: Dict[str, Set[str]] = {
        "01_fastp": {"01_qc/trimmed/<sample>_R1.fastq.gz", "01_qc/trimmed/<sample>_R2.fastq.gz", "01_qc/fastp_clean_samples.tsv"},
        "02_megahit": {"02_assembly/megahit_raw", "02_assembly/final.contigs.fa"},
        "03_kraken2": {"03_kraken2", "03_kraken2/kraken_output_<sample>.txt", "03_kraken2/kraken_report_<sample>.txt", "03_kraken2/bracken_<sample>.txt"},
        "04_mapping": {"04_mapping/<sample>_sorted.bam", "05_binning/depth_matrix.txt"},
        "05a_vamb": {"05_binning/vamb/vamb_abundance.tsv", "05_binning/vamb/final_bins"},
        "05b_metabinner": {"05_binning/metabinner/coverage_profile.tsv", "05_binning/metabinner/assembly.fa", "05_binning/metabinner/metabinner_out", "05_binning/metabinner/final_bins"},
        "05c_comebin": {"05_binning/comebin/final_bins"},
        "06_refinement": {"06_refinement"},
        "07_reassembly": {"07_reassembly"},
        "08_checkm2": {"08_checkm2"},
        "09_filter_mags": {"09_mags"},
        "10_gtdbtk": {"10_gtdbtk", "10_gtdbtk/tmp"},
        "11_coverm": {"11_abundance/abundance_<sample>.tsv"},
        "12a_taxonomy_summary": {"12_summary"},
        "12b_mag_summary": {"12_summary"},
        "12c_run_overview": {"12_summary"},
    }
    for stg in AUTHORITATIVE_STAGE_REGISTRY:
        sid = stg["stage_id"]
        exec_fn = stg["execution_function"]
        step_body = _extract_bash_function_body(script_text, exec_fn)
        if step_body is None:
            fail_invariant(f"Required stage execution function '{exec_fn}' missing in pipeline script")

        # Verify mark_done calls inside step_*
        step_stmts, _ = _detach_heredocs_and_join_continuations(step_body)
        mark_done_targets: List[str] = []
        for s_stmt in step_stmts:
            for sub in re.split(r"\s*(?:&&|\|\||;)\s*", s_stmt):
                stoks = _tokenize_bash_command(sub)
                while stoks and stoks[0] in {"then", "else", "do"}:
                    stoks = stoks[1:]
                if stoks and stoks[0] == "mark_done":
                    if len(stoks) < 2:
                        fail_invariant(f"mark_done call inside '{exec_fn}' missing stage_id argument")
                    md_arg = _unquote_bash_token(stoks[1])
                    mark_done_targets.append(md_arg)
        if not mark_done_targets:
            fail_invariant(f"Execution function '{exec_fn}' does not call mark_done '{sid}'")
        for md_arg in mark_done_targets:
            if md_arg != sid:
                fail_invariant(
                    f"Execution function '{exec_fn}' calls mark_done '{md_arg}' instead of '{sid}'"
                )

        # Scan all writes/outputs inside step_*
        observed_writes: Set[str] = set()
        step_locals: Dict[str, Any] = {"sample": "<sample>", "base": "<sample>"}
        _scan_bash_statements_for_writes(
            step_body,
            sid,
            step_locals,
            stage_all_paths[sid],
            allowlisted_trees_by_stage[sid],
            observed_writes,
            shared_dirs=shared_dir_paths[sid],
            active_allowlist_constructs=allowlisted_constructs_by_stage[sid],
        )
        missing_step_writes = step_required_writes.get(sid, set()) - observed_writes
        if missing_step_writes:
            fail_invariant(
                f"Execution function '{exec_fn}' for stage '{sid}' missing required output writes {sorted(missing_step_writes)}"
            )

    # Verify binner helper functions referenced by step_05*
    for helper_fn, h_sid, expected_targets in (
        ("build_vamb_args", "05a_vamb", {"05_binning/vamb/vamb_out"}),
        ("build_comebin_args", "05c_comebin", {"05_binning/comebin"}),
        ("prepare_comebin_bam_dir", "05c_comebin", {"05_binning/comebin/external_bams"}),
    ):
        h_body = _extract_bash_function_body(script_text, helper_fn)
        if h_body is None:
            fail_invariant(f"Required helper '{helper_fn}' missing in pipeline script")
        h_obs: Set[str] = set()
        h_locals: Dict[str, Any] = {"output_dir": f"05_binning/{h_sid.split('_')[1]}", "destination": "05_binning/comebin/external_bams", "sample": "<sample>"}
        _scan_bash_statements_for_writes(
            h_body,
            h_sid,
            h_locals,
            stage_all_paths[h_sid],
            allowlisted_trees_by_stage[h_sid],
            h_obs,
            active_allowlist_constructs=allowlisted_constructs_by_stage[h_sid],
        )
        if not expected_targets.issubset(h_obs | set(v for v in h_locals.values() if isinstance(v, str))):
            fail_invariant(f"Helper '{helper_fn}' missing expected output binding for '{h_sid}'")

    # Surface 8: scripts/generate_pipeline_summaries.py AST parity
    summary_src, summary_lbl = _resolve_summary_generator_source(
        bash_path_arg, script_text, summary_script_path, summary_script_text
    )
    _validate_summary_generator_parity(summary_src, summary_lbl, output_registry)

    return {
        "status": "valid",
        "stages_checked": list(STAGE_IDS),
        "validated_paths_by_stage": {sid: sorted(bash_checked_paths[sid]) for sid in STAGE_IDS},
    }


def _compute_affected_stages(
    root_stage_id: str,
    include_descendants: bool,
    stage_registry: List[Dict[str, Any]],
) -> List[str]:
    children_map: Dict[str, List[str]] = {s["stage_id"]: [] for s in stage_registry}
    for stg in stage_registry:
        sid = stg["stage_id"]
        for parent in stg["direct_functional_dependencies"]:
            if parent in children_map:
                children_map[parent].append(sid)

    affected: Set[str] = {root_stage_id}
    if include_descendants:
        queue = [root_stage_id]
        while queue:
            cur = queue.pop(0)
            for child in children_map.get(cur, []):
                if child not in affected:
                    affected.add(child)
                    queue.append(child)

    order_map = {s["stage_id"]: s["display_order"] for s in stage_registry}
    return sorted(affected, key=lambda s: order_map.get(s, 999))


def plan_cleanup_candidates(
    stage_id: str,
    include_descendants: bool = True,
    *,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Plan read-only cleanup candidates for stage invalidation using the F-08 graph and ownership model.

    Strictly declarative and read-only: never inspects, creates, modifies, moves, or deletes filesystem paths.
    """
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY
    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY

    validate_output_registry(output_registry, stage_registry=stage_registry)

    alias_map: Dict[str, str] = {}
    for stg in stage_registry:
        alias_map[stg["stage_id"]] = stg["stage_id"]
        pub = stg.get("public_alias")
        if isinstance(pub, str) and pub:
            alias_map[pub] = stg["stage_id"]

    if stage_id == PIPELINE_SCOPE_ID:
        fail_validation(
            f"Synthetic scope '{PIPELINE_SCOPE_ID}' is not a scientific stage and cannot be passed to --cleanup-from"
        )
    if not isinstance(stage_id, str) or stage_id not in alias_map:
        fail_validation(f"Unknown stage identifier for cleanup planning: {stage_id!r}")
    root_sid = alias_map[stage_id]

    if not isinstance(include_descendants, bool):
        fail_validation(f"include_descendants must be boolean, got {include_descendants!r}")

    affected_stages = _compute_affected_stages(root_sid, include_descendants, stage_registry)
    affected_set = set(affected_stages)
    order_map = {s["stage_id"]: s["display_order"] for s in stage_registry}
    preserved_stages = [
        s["stage_id"]
        for s in sorted(stage_registry, key=lambda x: x["display_order"])
        if s["stage_id"] not in affected_set
    ]

    sorted_products = sorted(
        output_registry,
        key=lambda p: (
            order_map.get(p["stage_id"], 999),
            p["relative_path"],
            p["product_id"],
        ),
    )

    candidates: List[Dict[str, Any]] = []
    excluded: List[Dict[str, Any]] = []
    non_cleanable_ownerships = {"user-input", "database-container", "log-status", "external-cache"}

    for entry in sorted_products:
        rel_path = validate_declared_output_path(entry["relative_path"])
        ent_sid = entry["stage_id"]
        ownership = entry["ownership"]
        c_scope = entry["cleanup_scope"]

        if ownership in non_cleanable_ownerships or c_scope == "never":
            excluded.append(
                {
                    "stage_id": ent_sid,
                    "product_id": entry["product_id"],
                    "relative_path": rel_path,
                    "ownership": ownership,
                    "cleanup_scope": c_scope,
                    "reason": f"protected-non-cleanable:{ownership}",
                }
            )
            continue

        if c_scope == "shared":
            excluded.append(
                {
                    "stage_id": ent_sid,
                    "product_id": entry["product_id"],
                    "relative_path": rel_path,
                    "ownership": ownership,
                    "cleanup_scope": c_scope,
                    "reason": "shared-product-preserved-conservatively",
                }
            )
            continue

        if ent_sid not in affected_set:
            continue

        if ent_sid == root_sid:
            reason = (
                "root-stage-checkpoint-invalidated"
                if ownership == "checkpoint-metadata"
                else "root-stage-invalidated"
            )
        else:
            reason = (
                f"descendant-checkpoint-invalidated:{root_sid}"
                if ownership == "checkpoint-metadata"
                else f"descendant-of-invalidated-stage:{root_sid}"
            )

        if entry["path_kind"] == "symlink":
            reason += "|symlink-link-object-only"

        candidates.append(
            {
                "stage_id": ent_sid,
                "product_id": entry["product_id"],
                "relative_path": rel_path,
                "ownership": ownership,
                "path_kind": entry["path_kind"],
                "cleanup_scope": c_scope,
                "reason": reason,
            }
        )

    return {
        "root_stage_id": root_sid,
        "include_descendants": include_descendants,
        "affected_stages": affected_stages,
        "preserved_stages": preserved_stages,
        "candidates": candidates,
        "excluded": excluded,
    }


def build_output_registry_document(
    cleanup_from: Optional[str] = None,
    include_descendants: bool = False,
    *,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    unresolved_allowlist: Optional[List[Dict[str, str]]] = None,
    dynamic_allowlist: Optional[List[Dict[str, Any]]] = None,
    template_placeholders_map: Optional[Dict[str, Dict[str, int]]] = None,
    validator_registry: Optional[Dict[str, Dict[str, Any]]] = None,
    bash_script_path: Optional[str] = None,
    bash_script_text: Optional[str] = None,
    summary_script_path: Optional[str] = None,
    summary_script_text: Optional[str] = None,
) -> Dict[str, Any]:
    """Assemble the deterministic, read-only F-09A output-registry inspection document."""
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY
    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY
    if unresolved_allowlist is None:
        unresolved_allowlist = F09A_UNRESOLVED_EMPTY_POLICIES
    if dynamic_allowlist is None:
        dynamic_allowlist = F09A_DYNAMIC_OUTPUT_ALLOWLIST
    if template_placeholders_map is None:
        template_placeholders_map = ALLOWED_TEMPLATE_PLACEHOLDERS_BY_PRODUCT
    if validator_registry is None:
        validator_registry = AUTHORITATIVE_VALIDATOR_REGISTRY

    if include_descendants and not cleanup_from:
        fail_validation("--include-descendants requires --cleanup-from <stage>")

    validate_output_registry(
        output_registry,
        stage_registry=stage_registry,
        unresolved_allowlist=unresolved_allowlist,
        dynamic_allowlist=dynamic_allowlist,
        template_placeholders_map=template_placeholders_map,
        validator_registry=validator_registry,
        bash_script_path=bash_script_path,
        bash_script_text=bash_script_text,
        summary_script_path=summary_script_path,
        summary_script_text=summary_script_text,
    )

    order_map = {s["stage_id"]: s["display_order"] for s in stage_registry}
    sorted_products = sorted(
        output_registry,
        key=lambda p: (
            order_map.get(p["stage_id"], 999),
            p["relative_path"],
            p["product_id"],
        ),
    )

    products_by_stage: Dict[str, List[str]] = {s["stage_id"]: [] for s in stage_registry}
    checkpoints_by_stage: Dict[str, List[str]] = {s["stage_id"]: [] for s in stage_registry}
    for prod in sorted_products:
        sid = prod["stage_id"]
        if sid in products_by_stage:
            if prod["ownership"] == "checkpoint-metadata":
                checkpoints_by_stage[sid].append(prod["product_id"])
            else:
                products_by_stage[sid].append(prod["product_id"])

    stages_view: List[Dict[str, Any]] = []
    for stg in sorted(stage_registry, key=lambda s: s["display_order"]):
        sid = stg["stage_id"]
        stages_view.append(
            {
                "stage_id": sid,
                "display_order": stg["display_order"],
                "public_alias": stg.get("public_alias", sid),
                "execution_function": stg["execution_function"],
                "checkpoint_support": stg["checkpoint_support"],
                "output_root": _STAGE_OUTPUT_ROOTS.get(sid, sid),
                "product_ids": products_by_stage[sid],
                "checkpoint_product_ids": checkpoints_by_stage[sid],
            }
        )

    cleanup_plan = None
    if cleanup_from is not None:
        cleanup_plan = plan_cleanup_candidates(
            cleanup_from,
            include_descendants,
            output_registry=sorted_products,
            stage_registry=stage_registry,
        )

    return {
        "schema_version": OUTPUT_REGISTRY_SCHEMA_VERSION,
        "pipeline": {
            "name": PIPELINE_NAME,
            "version": PIPELINE_VERSION,
            "release_status": PIPELINE_RELEASE_STATUS,
        },
        "stages": stages_view,
        "products": [dict(p) for p in sorted_products],
        "unresolved_empty_policies": [dict(u) for u in sorted(unresolved_allowlist, key=lambda x: x["product_id"])],
        "cleanup_plan": cleanup_plan,
    }


def render_output_registry_json(
    cleanup_from: Optional[str] = None,
    include_descendants: bool = False,
    *,
    bash_script_path: Optional[str] = None,
    bash_script_text: Optional[str] = None,
    summary_script_path: Optional[str] = None,
    summary_script_text: Optional[str] = None,
) -> str:
    """Render deterministic JSON output-registry document."""
    doc = build_output_registry_document(
        cleanup_from=cleanup_from,
        include_descendants=include_descendants,
        bash_script_path=bash_script_path,
        bash_script_text=bash_script_text,
        summary_script_path=summary_script_path,
        summary_script_text=summary_script_text,
    )
    return json.dumps(doc, indent=2)


# ==============================================================================
# F-09B Isolated Staging, Publication Units, State Machine, & Read-Only Planning
# ==============================================================================

PUBLICATION_SCHEMA_VERSION = "1"
PUBLICATION_GENERATION_SCHEMA_VERSION = "1"
STAGING_DIR_NAME = ".staging"
BACKUP_DIR_NAME = ".backup"
STAGING_TEMP_DIR_NAME = ".tmp"
PUBLICATION_INTENT_FILENAME = "publication-state.json"

RUN_ID_RE = re.compile(r"\A[A-Za-z0-9][A-Za-z0-9._-]{0,127}\Z", re.ASCII)
UNIT_ID_RE = re.compile(r"\A[a-z0-9][a-z0-9._-]{0,127}\Z", re.ASCII)
PUBLICATION_GENERATION_RE = re.compile(r"\Agen_[A-Za-z0-9][A-Za-z0-9._-]{0,127}_[0-9a-f]{16}\Z", re.ASCII)

PUBLICATION_UNIT_TYPES: Tuple[str, ...] = (
    "single-file",
    "directory-root",
    "rooted-file-set",
    "multi-unit-stage",
)
PUBLICATION_UNIT_TYPES_SET: FrozenSet[str] = frozenset(PUBLICATION_UNIT_TYPES)
LEAF_PUBLICATION_UNIT_TYPES: FrozenSet[str] = frozenset(
    {
        "single-file",
        "directory-root",
        "rooted-file-set",
    }
)

FORBIDDEN_SHARED_PUBLICATION_ROOTS: FrozenSet[str] = frozenset(
    {
        "05_binning",
        "12_summary",
        ".checkpoints",
    }
)

NON_SCIENTIFIC_PUBLICATION_OWNERSHIPS: FrozenSet[str] = frozenset(
    {
        "user-input",
        "database-container",
        "log-status",
        "external-cache",
        "checkpoint-metadata",
        "pipeline-temporary",
    }
)

PUBLICATION_STATES: Tuple[str, ...] = (
    "not-prepared",
    "prepared",
    "executing",
    "staged",
    "validated",
    "publishing",
    "published",
    "verified",
    "checkpoint-configured",
    "checkpointed",
    "failed",
    "recovery-required",
)
PUBLICATION_STATES_SET: FrozenSet[str] = frozenset(PUBLICATION_STATES)

ALLOWED_PUBLICATION_TRANSITIONS: Dict[str, FrozenSet[str]] = {
    "not-prepared": frozenset({"prepared", "failed", "recovery-required"}),
    "prepared": frozenset({"executing", "failed", "recovery-required"}),
    "executing": frozenset({"staged", "failed", "recovery-required"}),
    "staged": frozenset({"validated", "failed", "recovery-required"}),
    "validated": frozenset({"publishing", "failed", "recovery-required"}),
    "publishing": frozenset({"published", "recovery-required"}),
    "published": frozenset({"verified", "recovery-required"}),
    "verified": frozenset({"checkpoint-configured", "recovery-required"}),
    "checkpoint-configured": frozenset({"checkpointed", "recovery-required"}),
    "checkpointed": frozenset(),
    "failed": frozenset(),
    "recovery-required": frozenset(
        {"publishing", "published", "verified", "checkpoint-configured", "failed"}
    ),
}

UNIT_PUBLICATION_STATUSES: Tuple[str, ...] = (
    "pending",
    "staged",
    "validated",
    "backed-up",
    "published",
    "verified",
    "backup-removed",
    "restored",
    "failed",
    "recovery-required",
)
UNIT_PUBLICATION_STATUSES_SET: FrozenSet[str] = frozenset(UNIT_PUBLICATION_STATUSES)

RECOVERY_CLASSIFICATIONS: Tuple[str, ...] = (
    "clean",
    "staging-residual",
    "backup-only",
    "published-unverified",
    "verified-no-config",
    "config-no-done",
    "checkpointed-backup-residual",
    "recovery-required",
    "invalid-state",
)
RECOVERY_CLASSIFICATIONS_SET: FrozenSet[str] = frozenset(RECOVERY_CLASSIFICATIONS)

CHECKPOINT_PUBLICATION_ORDER: Tuple[str, ...] = (
    "validate-staged",
    "publish-units",
    "fsync-final-parents",
    "verify-published",
    "publish-config",
    "fsync-checkpoint-parent",
    "publish-done",
    "fsync-checkpoint-parent",
)

PUBLICATION_INTENT_REQUIRED_FIELDS: Tuple[str, ...] = (
    "schema_version",
    "pipeline",
    "run_id",
    "stage_id",
    "generation",
    "state",
    "stage_unit_model",
    "atomicity_boundary",
    "globally_atomic",
    "units",
    "operation_sequence",
)


def validate_publication_generation(
    generation: Any,
    *,
    run_id: Optional[str] = None,
    internal: bool = True,
) -> str:
    """Validate an F-09B publication generation identifier (rejects placeholders such as '_init')."""
    err_fn = fail_invariant if internal else fail_validation
    if not isinstance(generation, str) or not generation.strip():
        err_fn(f"Publication generation must be a non-empty string, got {generation!r}")
    if _has_forbidden_path_chars(generation):
        err_fn(f"Publication generation contains forbidden characters: {generation!r}")
    if generation.endswith("_init"):
        err_fn(f"Placeholder publication generation ending in '_init' is forbidden: {generation!r}")
    if not PUBLICATION_GENERATION_RE.match(generation):
        err_fn(
            f"Malformed publication generation {generation!r}; expected 'gen_<run_id>_<16-lower-hex>'"
        )
    if run_id is not None:
        prefix = f"gen_{run_id}_"
        if not generation.startswith(prefix) or len(generation) != len(prefix) + 16:
            err_fn(
                f"Publication generation {generation!r} does not match expected run_id {run_id!r}"
            )
    return generation

PUBLICATION_UNIT_RECORD_REQUIRED_FIELDS: Tuple[str, ...] = (
    "unit_id",
    "unit_type",
    "staged_path",
    "final_path",
    "backup_path",
    "staged_fingerprint",
    "previous_fingerprint",
    "frozen_membership",
    "publication_status",
)

SAME_FILESYSTEM_POLICY = "mandatory-same-device-no-exdev-fallback"
PREVIOUS_OUTPUT_POLICY = "preserve-until-validated-then-private-backup-remove-after-done"


def _has_control_chars(value: str) -> bool:
    for ch in value:
        code = ord(ch)
        if code < 0x20 or code == 0x7F or ch in ("\u0085", "\u2028", "\u2029"):
            return True
    return False


def validate_run_id(run_id: Any, *, internal: bool = False) -> str:
    """Validate run_id strictly against ^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$."""
    err_fn = fail_invariant if internal else fail_validation
    if not isinstance(run_id, str) or not run_id:
        err_fn(f"Invalid run_id {run_id!r}: must be a non-empty string")
    if _has_control_chars(run_id) or "/" in run_id or "\\" in run_id:
        err_fn(f"Invalid run_id {run_id!r}: contains control characters or path separators")
    if ".." in run_id.split("/") or run_id in {".", ".."}:
        err_fn(f"Invalid run_id {run_id!r}: traversal is forbidden")
    if not RUN_ID_RE.match(run_id):
        err_fn(
            f"Invalid run_id {run_id!r}: must match ^[A-Za-z0-9][A-Za-z0-9._-]{{0,127}}$"
        )
    return run_id


def validate_unit_id(unit_id: Any, *, internal: bool = True) -> str:
    """Validate publication unit_id against closed identifier rules."""
    err_fn = fail_invariant if internal else fail_validation
    if not isinstance(unit_id, str) or not unit_id:
        err_fn(f"Invalid unit_id {unit_id!r}: must be a non-empty string")
    if _has_control_chars(unit_id) or "/" in unit_id or "\\" in unit_id or unit_id in {".", ".."}:
        err_fn(f"Invalid unit_id {unit_id!r}: contains unsafe characters or separators")
    if not UNIT_ID_RE.match(unit_id):
        err_fn(f"Invalid unit_id {unit_id!r}: must match ^[a-z0-9][a-z0-9._-]{{0,127}}$")
    return unit_id


def validate_publication_stage_id(
    stage_id: Any,
    *,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    allow_alias: bool = True,
    internal: bool = False,
) -> str:
    """Resolve and validate a scientific stage_id for F-09B staging/publication."""
    err_fn = fail_invariant if internal else fail_validation
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY
    if not isinstance(stage_id, str) or not stage_id:
        err_fn(f"Invalid stage_id {stage_id!r}: must be a non-empty string")
    if _has_control_chars(stage_id) or "/" in stage_id or "\\" in stage_id or ".." in stage_id:
        err_fn(f"Invalid stage_id {stage_id!r}: contains unsafe characters, separators, or traversal")
    if stage_id == PIPELINE_SCOPE_ID:
        err_fn(
            f"Synthetic scope '{PIPELINE_SCOPE_ID}' is not a scientific stage and cannot be staged or published"
        )
    alias_map: Dict[str, str] = {}
    for stg in stage_registry:
        sid = stg["stage_id"]
        alias_map[sid] = sid
        if allow_alias:
            pub = stg.get("public_alias")
            if isinstance(pub, str) and pub:
                alias_map[pub] = sid
    if stage_id not in alias_map:
        err_fn(f"Unknown stage identifier for F-09B publication: {stage_id!r}")
    return alias_map[stage_id]


def validate_publication_state(state: Any) -> str:
    """Validate that state belongs to the closed F-09B publication state set."""
    if not isinstance(state, str) or state not in PUBLICATION_STATES_SET:
        fail_invariant(f"Unknown publication state {state!r}")
    return state


def validate_publication_state_transition(from_state: Any, to_state: Any) -> None:
    """Enforce closed F-09B state machine transitions. Raises ExecutionPlanInternalError (code 3)."""
    src = validate_publication_state(from_state)
    dst = validate_publication_state(to_state)
    allowed = ALLOWED_PUBLICATION_TRANSITIONS.get(src, frozenset())
    if dst not in allowed:
        fail_invariant(f"Invalid publication state transition: '{src}' -> '{dst}'")


def _path_overlaps(rel_a: str, rel_b: str) -> bool:
    """Return True if two normalized relative paths are identical or strict ancestor/descendant."""
    parts_a = tuple(rel_a.split("/"))
    parts_b = tuple(rel_b.split("/"))
    return (
        parts_a == parts_b
        or _is_component_strict_ancestor(parts_a, parts_b)
        or _is_component_strict_ancestor(parts_b, parts_a)
    )


def _check_existing_path_ancestors_no_symlink(base_dir: str, rel_path: str) -> None:
    """Reject any existing symlink along base_dir or relative path components (read-only)."""
    if not isinstance(base_dir, str) or not base_dir.strip() or _has_forbidden_path_chars(base_dir):
        fail_invariant(f"Invalid OUTDIR for staging path check: {base_dir!r}")
    norm_base = os.path.normpath(os.path.abspath(base_dir))
    if os.path.lexists(norm_base) and os.path.islink(norm_base):
        fail_invariant(f"OUTDIR cannot be a symlink for staging/publication: {base_dir!r}")
    cur = norm_base
    for seg in rel_path.split("/"):
        cur = os.path.join(cur, seg)
        if os.path.lexists(cur) and os.path.islink(cur):
            fail_invariant(f"Symlink component rejected in staging/publication path: '{rel_path}' ({cur!r})")


def compute_stage_staging_paths(
    run_id: str,
    stage_id: str,
    unit_id: str,
    final_rel_path: str,
    unit_type: str,
    outdir: Optional[str] = None,
) -> Dict[str, str]:
    """Deterministically compute canonical relative (and optional absolute) staging/backup paths."""
    rid = validate_run_id(run_id, internal=True)
    sid = validate_publication_stage_id(stage_id, allow_alias=False, internal=True)
    uid = validate_unit_id(unit_id, internal=True)
    if unit_type not in LEAF_PUBLICATION_UNIT_TYPES:
        fail_invariant(f"Invalid leaf publication unit_type {unit_type!r} for unit '{uid}'")
    final_rel = validate_declared_output_path(final_rel_path)
    if final_rel in FORBIDDEN_SHARED_PUBLICATION_ROOTS:
        fail_invariant(f"Forbidden shared root '{final_rel}' cannot be a publication destination")
    for ch in _RENDERED_LITERAL_FORBIDDEN_CHARS:
        if ch in final_rel:
            fail_invariant(f"Publication final_path cannot contain template or glob syntax {ch!r}: {final_rel!r}")

    stage_root_rel = f"{STAGING_DIR_NAME}/{rid}/{sid}"
    intent_rel = f"{stage_root_rel}/{PUBLICATION_INTENT_FILENAME}"
    temp_root_rel = f"{stage_root_rel}/{STAGING_TEMP_DIR_NAME}"
    backup_root_rel = f"{stage_root_rel}/{BACKUP_DIR_NAME}"
    staged_unit_dir_rel = f"{stage_root_rel}/{uid}"
    if unit_type == "single-file":
        staged_path_rel = f"{staged_unit_dir_rel}/{os.path.basename(final_rel)}"
    else:
        staged_path_rel = staged_unit_dir_rel
    backup_path_rel = f"{backup_root_rel}/{uid}"

    result = {
        "staging_root": stage_root_rel,
        "intent_path": intent_rel,
        "temp_root": temp_root_rel,
        "backup_root": backup_root_rel,
        "staged_unit_dir": staged_unit_dir_rel,
        "staged_path": staged_path_rel,
        "final_path": final_rel,
        "backup_path": backup_path_rel,
    }

    if outdir is not None:
        outdir_str = os.fspath(outdir)
        if not isinstance(outdir_str, str) or not outdir_str.strip() or _has_forbidden_path_chars(outdir_str):
            fail_invariant(f"Invalid OUTDIR for staging path resolution: {outdir_str!r}")
        for key in (
            "staging_root",
            "intent_path",
            "temp_root",
            "backup_root",
            "staged_unit_dir",
            "staged_path",
            "final_path",
            "backup_path",
        ):
            rel_val = result[key]
            _check_existing_path_ancestors_no_symlink(outdir_str, rel_val)
            abs_val = canonical_output_path(outdir_str, rel_val)
            if not path_is_inside_outdir(outdir_str, abs_val):
                fail_invariant(f"Resolved staging/publication path '{abs_val}' escapes OUTDIR '{outdir_str}'")
            result[f"{key}_abs"] = abs_val

    return result


def validate_stage_publication_plan(
    plan: Dict[str, Any],
    *,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
) -> None:
    """Validate an F-09B stage publication plan against all structural and safety invariants."""
    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY

    if not isinstance(plan, dict):
        fail_invariant("Stage publication plan must be a dict")
    if plan.get("schema_version") != PUBLICATION_SCHEMA_VERSION:
        fail_invariant(f"Invalid publication schema_version: {plan.get('schema_version')!r}")
    pipe = plan.get("pipeline")
    if not isinstance(pipe, dict) or (
        pipe.get("name") != PIPELINE_NAME
        or pipe.get("version") != PIPELINE_VERSION
        or pipe.get("release_status") != PIPELINE_RELEASE_STATUS
    ):
        fail_invariant(f"Invalid pipeline identity in publication plan: {pipe!r}")

    sid = validate_publication_stage_id(
        plan.get("stage_id"), stage_registry=stage_registry, allow_alias=False, internal=True
    )
    rid = validate_run_id(plan.get("run_id"), internal=True)

    expected_staging_root = f"{STAGING_DIR_NAME}/{rid}/{sid}"
    if plan.get("staging_root") != expected_staging_root:
        fail_invariant(
            f"Staging root mismatch: got {plan.get('staging_root')!r}, expected {expected_staging_root!r}"
        )

    stage_model = plan.get("stage_unit_model")
    if stage_model not in PUBLICATION_UNIT_TYPES_SET:
        fail_invariant(f"Unknown stage_unit_model {stage_model!r} for stage '{sid}'")

    if plan.get("atomicity_boundary") != "per-unit":
        fail_invariant(f"Unsupported atomicity_boundary {plan.get('atomicity_boundary')!r}")

    units = plan.get("units")
    if not isinstance(units, list) or not units:
        fail_invariant(f"Stage '{sid}' publication plan must declare at least one unit")

    globally_atomic = plan.get("globally_atomic")
    if not isinstance(globally_atomic, bool):
        fail_invariant(f"globally_atomic must be boolean for stage '{sid}'")

    if len(units) > 1:
        if stage_model != "multi-unit-stage":
            fail_invariant(
                f"Multi-unit stage '{sid}' must use stage_unit_model='multi-unit-stage', got {stage_model!r}"
            )
        if globally_atomic:
            fail_invariant(
                f"Multi-unit stage '{sid}' cannot claim globally_atomic=True (atomicity is per-unit only)"
            )
    else:
        if stage_model not in LEAF_PUBLICATION_UNIT_TYPES:
            fail_invariant(
                f"Single-unit stage '{sid}' cannot declare stage_unit_model={stage_model!r}"
            )
        if units[0].get("unit_type") != stage_model:
            fail_invariant(
                f"Single-unit stage '{sid}' stage_unit_model '{stage_model}' disagrees with unit_type '{units[0].get('unit_type')}'"
            )
        if not globally_atomic:
            fail_invariant(f"Single-unit stage '{sid}' must declare globally_atomic=True")

    products_by_id = {entry["product_id"]: entry for entry in output_registry}
    seen_unit_ids: Set[str] = set()
    final_paths: List[Tuple[str, str]] = []
    staged_paths: List[Tuple[str, str]] = []
    backup_paths: List[Tuple[str, str]] = []

    for u in units:
        if not isinstance(u, dict):
            fail_invariant("Publication unit entry must be a dict")
        uid = validate_unit_id(u.get("unit_id"), internal=True)
        if uid in seen_unit_ids:
            fail_invariant(f"Duplicate publication unit_id '{uid}' in stage '{sid}'")
        seen_unit_ids.add(uid)

        utype = u.get("unit_type")
        if utype not in LEAF_PUBLICATION_UNIT_TYPES:
            fail_invariant(f"Unknown or non-leaf unit_type {utype!r} for unit '{uid}'")

        final_rel = validate_declared_output_path(u.get("final_path"))
        if final_rel in FORBIDDEN_SHARED_PUBLICATION_ROOTS:
            fail_invariant(f"Forbidden shared root '{final_rel}' cannot be published as unit '{uid}'")
        for ch in _RENDERED_LITERAL_FORBIDDEN_CHARS:
            if ch in final_rel:
                fail_invariant(
                    f"Unit '{uid}' final_path cannot contain glob or template syntax {ch!r}: {final_rel!r}"
                )

        expected_paths = compute_stage_staging_paths(rid, sid, uid, final_rel, utype)
        if u.get("staged_path") != expected_paths["staged_path"]:
            fail_invariant(
                f"Unit '{uid}' staged_path mismatch: got {u.get('staged_path')!r}, expected {expected_paths['staged_path']!r}"
            )
        if u.get("backup_path") != expected_paths["backup_path"]:
            fail_invariant(
                f"Unit '{uid}' backup_path mismatch: got {u.get('backup_path')!r}, expected {expected_paths['backup_path']!r}"
            )

        for prev_uid, prev_final in final_paths:
            if _path_overlaps(prev_final, final_rel):
                fail_invariant(
                    f"Overlapping publication destinations in stage '{sid}': unit '{prev_uid}' ('{prev_final}') and '{uid}' ('{final_rel}')"
                )
        final_paths.append((uid, final_rel))

        for prev_uid, prev_staged in staged_paths:
            if _path_overlaps(prev_staged, expected_paths["staged_path"]):
                fail_invariant(f"Overlapping staged paths between units '{prev_uid}' and '{uid}'")
        staged_paths.append((uid, expected_paths["staged_path"]))

        for prev_uid, prev_backup in backup_paths:
            if _path_overlaps(prev_backup, expected_paths["backup_path"]):
                fail_invariant(f"Overlapping backup paths between units '{prev_uid}' and '{uid}'")
        backup_paths.append((uid, expected_paths["backup_path"]))

        pids = u.get("product_ids")
        if not isinstance(pids, list) or not pids or not is_ordered_and_unique(pids):
            fail_invariant(f"Unit '{uid}' must declare a non-empty unique product_ids list")
        for pid in pids:
            if pid not in products_by_id:
                fail_invariant(f"Unit '{uid}' references unknown F-09A product_id '{pid}'")
            prod = products_by_id[pid]
            if prod["stage_id"] != sid:
                fail_invariant(
                    f"Unit '{uid}' references product '{pid}' owned by '{prod['stage_id']}' instead of '{sid}'"
                )
            if prod["ownership"] in NON_SCIENTIFIC_PUBLICATION_OWNERSHIPS:
                fail_invariant(
                    f"Unit '{uid}' cannot publish non-scientific product '{pid}' (ownership='{prod['ownership']}')"
                )
            if prod["cleanup_scope"] == "shared" or prod["relative_path"] in FORBIDDEN_SHARED_PUBLICATION_ROOTS:
                fail_invariant(
                    f"Unit '{uid}' cannot include shared root product '{pid}' ('{prod['relative_path']}')"
                )

    if plan.get("checkpoint_order") != list(CHECKPOINT_PUBLICATION_ORDER):
        fail_invariant(f"Invalid checkpoint_order in stage '{sid}' publication plan")
    if plan.get("recovery_classification") not in RECOVERY_CLASSIFICATIONS_SET:
        fail_invariant(f"Unknown recovery_classification {plan.get('recovery_classification')!r}")
    if plan.get("writes_performed") is not False:
        fail_invariant("Read-only publication plan must report writes_performed=False")


def _resolve_product_template_optional(
    product: Dict[str, Any],
    template_values: Optional[Dict[str, str]],
) -> Tuple[str, bool]:
    """Resolve a product template if needed placeholder values are supplied, strictly via F-09A."""
    pexpr = product["path_expression"]
    rel = product["relative_path"]
    if pexpr == "literal":
        return rel, True
    if pexpr == "glob":
        return rel, False
    pid = product["product_id"]
    required_phs = set(ALLOWED_TEMPLATE_PLACEHOLDERS_BY_PRODUCT.get(pid, {}).keys())
    if not template_values or not required_phs.issubset(template_values.keys()):
        return rel, False
    subset = {k: template_values[k] for k in required_phs}
    return substitute_output_template(product, subset), True


def render_output_path(
    product: Dict[str, Any],
    template_values: Optional[Dict[str, str]] = None,
    *,
    allow_unresolved: bool = False,
) -> str:
    """Resolve a product relative_path using F-09A template substitution rules."""
    resolved, ok = _resolve_product_template_optional(product, template_values)
    if not ok and product.get("path_expression") == "template" and not allow_unresolved:
        pid = product["product_id"]
        required_phs = set(ALLOWED_TEMPLATE_PLACEHOLDERS_BY_PRODUCT.get(pid, {}).keys())
        subset = {k: (template_values or {}).get(k, "") for k in required_phs}
        return substitute_output_template(product, subset)
    return resolved


def plan_stage_publication(
    stage_id: str,
    run_id: str,
    *,
    outdir: Optional[str] = None,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    unresolved_allowlist: Optional[List[Dict[str, str]]] = None,
    inspect_filesystem: bool = False,
) -> Dict[str, Any]:
    """Derive the F-09B publication plan directly from the canonical F-09A output registry.

    Strictly read-only: never creates staging, backups, checkpoints, locks, logs, outputs, or bytecode,
    never expands live globs, never follows external symlinks, and never performs recovery.
    """
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY
    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY
    if unresolved_allowlist is None:
        unresolved_allowlist = F09A_UNRESOLVED_EMPTY_POLICIES

    # Reject registry drift before planning or execution
    validate_output_registry(
        output_registry,
        stage_registry=stage_registry,
        unresolved_allowlist=unresolved_allowlist,
    )

    sid = validate_publication_stage_id(
        stage_id, stage_registry=stage_registry, allow_alias=True, internal=False
    )
    rid = validate_run_id(run_id, internal=False)

    if template_values is not None and not isinstance(template_values, dict):
        fail_validation("template_values must be a dict of placeholder strings")

    products_by_id: Dict[str, Dict[str, Any]] = {
        entry["product_id"]: entry for entry in output_registry
    }
    stage_entries = [entry for entry in output_registry if entry["stage_id"] == sid]
    if not stage_entries:
        fail_invariant(f"No output registry entries found for stage '{sid}'")

    owned_entries: List[Dict[str, Any]] = []
    staged_temporaries: List[Dict[str, Any]] = []
    excluded_products: List[Dict[str, Any]] = []

    for entry in stage_entries:
        own = entry["ownership"]
        rel = entry["relative_path"]
        if own == "pipeline-temporary":
            staged_temporaries.append(
                {
                    "product_id": entry["product_id"],
                    "relative_path": rel,
                    "path_kind": entry["path_kind"],
                    "publishable": False,
                    "reason": "staged-temporary-never-published-as-final",
                }
            )
            continue
        if own in NON_SCIENTIFIC_PUBLICATION_OWNERSHIPS or entry["cleanup_scope"] == "shared" or rel in FORBIDDEN_SHARED_PUBLICATION_ROOTS:
            excluded_products.append(
                {
                    "product_id": entry["product_id"],
                    "relative_path": rel,
                    "ownership": own,
                    "cleanup_scope": entry["cleanup_scope"],
                    "reason": f"excluded-from-scientific-publication:{own}",
                }
            )
            continue
        owned_entries.append(entry)

    # Also record pipeline-scoped shared roots & infrastructure explicitly excluded
    for entry in output_registry:
        if entry["stage_id"] == PIPELINE_SCOPE_ID and (
            entry["relative_path"] in FORBIDDEN_SHARED_PUBLICATION_ROOTS
            or entry["ownership"] in {"log-status", "external-cache", "user-input", "database-container"}
        ):
            excluded_products.append(
                {
                    "product_id": entry["product_id"],
                    "relative_path": entry["relative_path"],
                    "ownership": entry["ownership"],
                    "cleanup_scope": entry["cleanup_scope"],
                    "reason": (
                        "shared-root-never-published-exclusively"
                        if entry["relative_path"] in FORBIDDEN_SHARED_PUBLICATION_ROOTS
                        else f"excluded-pipeline-scope:{entry['ownership']}"
                    ),
                }
            )

    owned_by_id: Dict[str, Dict[str, Any]] = {e["product_id"]: e for e in owned_entries}

    def _highest_exclusive_root(entry: Dict[str, Any]) -> Dict[str, Any]:
        cur = entry
        seen: Set[str] = {cur["product_id"]}
        while True:
            parent_id = cur.get("parent_product_id")
            if not parent_id or parent_id not in owned_by_id or parent_id in seen:
                return cur
            parent = owned_by_id[parent_id]
            if (
                parent["stage_id"] != sid
                or parent["ownership"] != "pipeline-owned"
                or parent["cleanup_scope"] == "shared"
                or parent["relative_path"] in FORBIDDEN_SHARED_PUBLICATION_ROOTS
            ):
                return cur
            seen.add(parent_id)
            cur = parent

    # Group all pipeline-owned products for this stage by their exclusive top-level root
    groups: Dict[str, List[Dict[str, Any]]] = {}
    for entry in owned_entries:
        top = _highest_exclusive_root(entry)
        groups.setdefault(top["product_id"], []).append(entry)

    # Filter groups to those containing at least one final or checkpoint-relevant or required product
    units: List[Dict[str, Any]] = []
    for root_pid, members in sorted(groups.items(), key=lambda kv: (owned_by_id[kv[0]]["relative_path"], kv[0])):
        root_entry = owned_by_id[root_pid]
        publishable_members = [
            m
            for m in members
            if m["publication_class"] == "final" or m["checkpoint_relevant"] or m["required"]
        ]
        if not publishable_members:
            continue

        non_root_members = [m for m in members if m["product_id"] != root_pid]
        # Single-file optimization: if an exclusive root dir's ONLY pipeline-owned descendant
        # is a single literal file (e.g. 02_megahit -> 02_assembly/final.contigs.fa, with
        # sibling 02_assembly/megahit_raw being pipeline-temporary), publish just that file atomically.
        if (
            root_entry["path_kind"] in {"directory", "directory-tree"}
            and len(non_root_members) == 1
            and non_root_members[0]["path_kind"] == "file"
            and non_root_members[0]["path_expression"] == "literal"
        ):
            target_entry = non_root_members[0]
            unit_type = "single-file"
            unit_id = target_entry["product_id"]
            final_rel = target_entry["relative_path"]
            unit_members = [target_entry]
        elif root_entry["path_kind"] == "file":
            unit_type = "single-file"
            unit_id = root_entry["product_id"]
            final_rel, resolved_ok = _resolve_product_template_optional(root_entry, template_values)
            if not resolved_ok:
                fail_invariant(
                    f"Single-file publication unit '{unit_id}' requires resolved literal path, got {final_rel!r}"
                )
            unit_members = [root_entry]
        else:
            has_file_set = any(m["path_kind"] == "file-set" for m in members)
            unit_type = "rooted-file-set" if has_file_set else "directory-root"
            unit_id = root_entry["product_id"]
            final_rel, resolved_ok = _resolve_product_template_optional(root_entry, template_values)
            if not resolved_ok:
                fail_invariant(
                    f"Rooted publication unit '{unit_id}' requires literal exclusive root, got {final_rel!r}"
                )
            unit_members = sorted(members, key=lambda m: (m["relative_path"], m["product_id"]))

        paths_info = compute_stage_staging_paths(
            rid, sid, unit_id, final_rel, unit_type, outdir=outdir
        )

        # Build member contracts without expanding live globs
        member_specs: List[Dict[str, Any]] = []
        for m in unit_members:
            resolved_path, is_resolved = _resolve_product_template_optional(m, template_values)
            spec_item: Dict[str, Any] = {
                "product_id": m["product_id"],
                "relative_path": m["relative_path"],
                "resolved_relative_path": resolved_path if is_resolved else None,
                "path_kind": m["path_kind"],
                "path_expression": m["path_expression"],
                "publication_class": m["publication_class"],
                "required": m["required"],
                "empty_policy": m["empty_policy"],
                "member_policy": m["member_policy"],
                "validator": m["validator"],
                "checkpoint_relevant": m["checkpoint_relevant"],
            }
            if m["empty_policy"] == "valid-empty-with-marker":
                for k in (
                    "empty_marker_required",
                    "empty_marker_schema",
                    "allowed_empty_outcomes",
                    "allowed_reason_codes",
                    "empty_validator",
                    "downstream_effect",
                ):
                    spec_item[k] = copy.deepcopy(m[k])
            member_specs.append(spec_item)

        unit_record: Dict[str, Any] = {
            "unit_id": unit_id,
            "unit_type": unit_type,
            "staged_unit_dir": paths_info["staged_unit_dir"],
            "staged_path": paths_info["staged_path"],
            "final_path": paths_info["final_path"],
            "backup_path": paths_info["backup_path"],
            "product_ids": [m["product_id"] for m in unit_members],
            "required_product_ids": [m["product_id"] for m in unit_members if m["required"]],
            "checkpoint_relevant_product_ids": [
                m["product_id"] for m in unit_members if m["checkpoint_relevant"]
            ],
            "unresolved_empty_product_ids": [
                m["product_id"] for m in unit_members if m["empty_policy"] == "unresolved"
            ],
            "valid_empty_marker_product_ids": [
                m["product_id"]
                for m in unit_members
                if m["empty_policy"] == "valid-empty-with-marker"
            ],
            "validators": sorted(
                {m["validator"] for m in unit_members if m["validator"] != "none"}
            ),
            "members": member_specs,
        }
        if outdir is not None:
            unit_record["staged_unit_dir_abs"] = paths_info["staged_unit_dir_abs"]
            unit_record["staged_path_abs"] = paths_info["staged_path_abs"]
            unit_record["final_path_abs"] = paths_info["final_path_abs"]
            unit_record["backup_path_abs"] = paths_info["backup_path_abs"]
        units.append(unit_record)

    units.sort(key=lambda u: (u["final_path"], u["unit_id"]))
    if not units:
        fail_invariant(f"Stage '{sid}' produced zero publishable units from F-09A registry")

    if len(units) > 1:
        stage_unit_model = "multi-unit-stage"
        globally_atomic = False
    else:
        stage_unit_model = units[0]["unit_type"]
        globally_atomic = True

    stage_root_rel = f"{STAGING_DIR_NAME}/{rid}/{sid}"
    intent_rel = f"{stage_root_rel}/{PUBLICATION_INTENT_FILENAME}"
    temp_root_rel = f"{stage_root_rel}/{STAGING_TEMP_DIR_NAME}"

    recovery_classification = "clean"
    recovery_details: Optional[Dict[str, Any]] = None

    plan: Dict[str, Any] = {
        "schema_version": PUBLICATION_SCHEMA_VERSION,
        "pipeline": {
            "name": PIPELINE_NAME,
            "version": PIPELINE_VERSION,
            "release_status": PIPELINE_RELEASE_STATUS,
        },
        "stage_id": sid,
        "run_id": rid,
        "staging_root": stage_root_rel,
        "intent_path": intent_rel,
        "temp_root": temp_root_rel,
        "stage_unit_model": stage_unit_model,
        "atomicity_boundary": "per-unit",
        "globally_atomic": globally_atomic,
        "units": units,
        "staged_temporaries": sorted(
            staged_temporaries, key=lambda x: (x["relative_path"], x["product_id"])
        ),
        "excluded_products": sorted(
            excluded_products, key=lambda x: (x["relative_path"], x["product_id"])
        ),
        "same_filesystem_requirement": SAME_FILESYSTEM_POLICY,
        "previous_output_policy": PREVIOUS_OUTPUT_POLICY,
        "checkpoint_order": list(CHECKPOINT_PUBLICATION_ORDER),
        "recovery_classification": recovery_classification,
        "writes_performed": False,
    }
    if outdir is not None:
        outdir_str = os.fspath(outdir)
        _check_existing_path_ancestors_no_symlink(outdir_str, stage_root_rel)
        plan["staging_root_abs"] = canonical_output_path(outdir_str, stage_root_rel)
        plan["intent_path_abs"] = canonical_output_path(outdir_str, intent_rel)
        plan["temp_root_abs"] = canonical_output_path(outdir_str, temp_root_rel)
        if inspect_filesystem:
            try:
                from scripts import output_publication  # noqa: PLC0415
            except ImportError:
                import output_publication  # type: ignore[no-redef]  # noqa: PLC0415

            insp = output_publication.inspect_stage_recovery(
                outdir_str,
                sid,
                run_id=rid,
                template_values=template_values,
                output_registry=output_registry,
                stage_registry=stage_registry,
            )
            plan["recovery_classification"] = insp["classification"]
            recovery_details = insp
            plan["recovery_details"] = recovery_details

    validate_stage_publication_plan(
        plan, output_registry=output_registry, stage_registry=stage_registry
    )
    return plan


def render_stage_publication_plan_json(
    stage_id: str,
    run_id: str,
    *,
    outdir: Optional[str] = None,
    template_values: Optional[Dict[str, str]] = None,
    inspect_filesystem: bool = False,
) -> str:
    """Render deterministic JSON for a single stage's F-09B read-only publication plan."""
    doc = plan_stage_publication(
        stage_id,
        run_id,
        outdir=outdir,
        template_values=template_values,
        inspect_filesystem=inspect_filesystem,
    )
    return json.dumps(doc, indent=2)


def plan_all_stages_publication(
    run_id: str,
    *,
    outdir: Optional[str] = None,
    template_values: Optional[Dict[str, str]] = None,
    inspect_filesystem: bool = False,
) -> Dict[str, Any]:
    """Build deterministic read-only F-09B publication plans across all 16 canonical stages."""
    rid = validate_run_id(run_id, internal=False)
    stages = [
        plan_stage_publication(
            sid,
            rid,
            outdir=outdir,
            template_values=template_values,
            inspect_filesystem=inspect_filesystem,
        )
        for sid in STAGE_IDS
    ]
    return {
        "schema_version": PUBLICATION_SCHEMA_VERSION,
        "pipeline": {
            "name": PIPELINE_NAME,
            "version": PIPELINE_VERSION,
            "release_status": PIPELINE_RELEASE_STATUS,
        },
        "run_id": rid,
        "atomicity_boundary": "per-unit",
        "same_filesystem_requirement": SAME_FILESYSTEM_POLICY,
        "previous_output_policy": PREVIOUS_OUTPUT_POLICY,
        "checkpoint_order": list(CHECKPOINT_PUBLICATION_ORDER),
        "stages": stages,
        "writes_performed": False,
    }


# ==============================================================================
# F-09C: Ownership-Aware Executable Cleanup and Safe Restart Schema & Helpers
# ==============================================================================

CLEANUP_SCHEMA_VERSION = "f09c-cleanup-v1"
CLEANUP_DIR_NAME = ".cleanup"
CLEANUP_INTENT_FILENAME = "cleanup-intent.json"
CLEANUP_MANIFEST_FILENAME = "cleanup-manifest.json"
CLEANUP_RESULT_FILENAME = "cleanup-result.json"

CLEANUP_EXECUTION_MODES: Set[str] = {
    "plan",
    "execute",
}

CLEANUP_MODES: Set[str] = {
    "stage-only",
    "stage-and-descendants",
    "restart-preparation",
}

CLEANUP_EXECUTABLE_OPERATIONS: Set[str] = {
    "unlink-file",
    "unlink-symlink",
    "remove-empty-directory",
    "remove-checkpoint",
    "remove-staging-unit",
    "remove-backup-unit",
}

CLEANUP_PLANNING_OPERATIONS: Set[str] = {
    "preserve",
    "block",
}

CLEANUP_ALL_OPERATIONS: Set[str] = (
    CLEANUP_EXECUTABLE_OPERATIONS | CLEANUP_PLANNING_OPERATIONS
)

CLEANUP_FORBIDDEN_OPERATIONS: Set[str] = {
    "remove-owned-tree",
    "rm-rf",
    "rmtree",
    "glob-delete",
}

CLEANUP_RESULT_STATES: Set[str] = {
    "PLANNED",
    "BLOCKED",
    "COMPLETE",
    "FAILED",
    "FAILED_PARTIAL",
    "RECOVERY_REQUIRED",
}

PROTECTED_CLEANUP_ROOTS: Tuple[str, ...] = (
    "00_inputs",
    "db",
    "containers",
    "Prueba",
    "logs",
    ".metanexus-run.lock",
    ".cleanup",
    "resume_plan.tsv",
    "run_status.tsv",
)

SHARED_NEVER_DELETE_ROOTS: Tuple[str, ...] = (
    ".",
    ".staging",
    ".checkpoints",
    "05_binning",
    "12_summary",
)

REQUIRED_CLEANUP_REQUEST_FIELDS: Tuple[str, ...] = (
    "run_id",
    "execution_mode",
    "cleanup_mode",
    "requested_stage",
    "reason",
    "expected_graph_fingerprint",
    "expected_registry_fingerprint",
    "expected_publication_generation",
)

REQUIRED_CLEANUP_MANIFEST_ENTRY_FIELDS: Tuple[str, ...] = (
    "operation_id",
    "product_id",
    "stage_id",
    "relative_path",
    "authorized_root",
    "ownership",
    "cleanup_scope",
    "expected_type",
    "expected_fingerprint",
    "expected_symlink_target",
    "expected_link_count",
    "publication_generation",
    "operation",
    "reason",
)


def validate_cleanup_id(cleanup_id: Any, *, internal: bool = False) -> str:
    """Validate cleanup_id as a safe single relative path component."""
    err_fn = fail_invariant if internal else fail_validation
    if not isinstance(cleanup_id, str) or not cleanup_id:
        err_fn(f"cleanup_id must be a non-empty string, got {cleanup_id!r}")
    for ch in _FORBIDDEN_PATH_CHARS:
        if ch in cleanup_id:
            err_fn(f"cleanup_id contains forbidden control character {ch!r}")
    if any(ord(c) < 32 or ord(c) == 127 for c in cleanup_id):
        err_fn("cleanup_id contains ASCII control characters")
    if "/" in cleanup_id or "\\" in cleanup_id or cleanup_id in (".", "..") or ".." in cleanup_id:
        err_fn(f"cleanup_id must be a single path component without traversal: {cleanup_id!r}")
    if not RUN_ID_RE.match(cleanup_id):
        err_fn(
            f"cleanup_id {cleanup_id!r} must match [A-Za-z0-9][A-Za-z0-9._-]{{0,127}}"
        )
    return cleanup_id


def validate_cleanup_execution_mode(mode: Any, *, internal: bool = False) -> str:
    """Validate closed execution_mode enum ('plan' | 'execute')."""
    err_fn = fail_invariant if internal else fail_validation
    if not isinstance(mode, str) or mode not in CLEANUP_EXECUTION_MODES:
        err_fn(
            f"Invalid execution_mode {mode!r}; allowed values: {sorted(CLEANUP_EXECUTION_MODES)}"
        )
    return mode


def validate_cleanup_mode(mode: Any, *, internal: bool = False) -> str:
    """Validate closed cleanup_mode enum ('stage-only' | 'stage-and-descendants' | 'restart-preparation')."""
    err_fn = fail_invariant if internal else fail_validation
    if not isinstance(mode, str) or mode not in CLEANUP_MODES:
        err_fn(
            f"Invalid cleanup_mode {mode!r}; allowed values: {sorted(CLEANUP_MODES)}"
        )
    return mode


def validate_cleanup_stage_id(
    stage_id: Any,
    *,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    allow_alias: bool = True,
    internal: bool = False,
) -> str:
    """Validate a productive stage ID for F-09C cleanup (rejects synthetic 'pipeline' scope)."""
    return validate_publication_stage_id(
        stage_id,
        stage_registry=stage_registry,
        allow_alias=allow_alias,
        internal=internal,
    )


def compute_stage_graph_fingerprint(
    stage_registry: Optional[List[Dict[str, Any]]] = None,
) -> str:
    """Compute deterministic SHA-256 fingerprint of the F-08 authoritative stage graph."""
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY
    validate_stage_registry(stage_registry)
    canonical_rows = [
        {
            "stage_id": stg["stage_id"],
            "public_alias": stg.get("public_alias", ""),
            "display_order": int(stg["display_order"]),
            "direct_functional_dependencies": list(stg.get("direct_functional_dependencies", [])),
            "checkpoint_support": bool(stg.get("checkpoint_support", True)),
        }
        for stg in sorted(stage_registry, key=lambda s: (int(s["display_order"]), s["stage_id"]))
    ]
    payload = json.dumps(canonical_rows, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def compute_output_registry_fingerprint(
    output_registry: Optional[List[Dict[str, Any]]] = None,
    *,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
) -> str:
    """Compute deterministic SHA-256 fingerprint of the F-09A authoritative output registry."""
    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY
    if not isinstance(output_registry, list) or not output_registry:
        fail_invariant("output_registry must be a non-empty list")
    validate_output_registry(output_registry, stage_registry=stage_registry)
    canonical_rows = [
        {
            "product_id": p["product_id"],
            "stage_id": p["stage_id"],
            "relative_path": p["relative_path"],
            "path_kind": p["path_kind"],
            "path_expression": p["path_expression"],
            "ownership": p["ownership"],
            "publication_class": p["publication_class"],
            "required": bool(p["required"]),
            "empty_policy": p["empty_policy"],
            "empty_marker_required": p.get("empty_marker_required"),
            "empty_marker_schema": p.get("empty_marker_schema"),
            "allowed_empty_outcomes": list(p["allowed_empty_outcomes"]) if p.get("allowed_empty_outcomes") else None,
            "allowed_reason_codes": list(p["allowed_reason_codes"]) if p.get("allowed_reason_codes") else None,
            "empty_validator": p.get("empty_validator"),
            "downstream_effect": p.get("downstream_effect"),
            "member_policy": p["member_policy"],
            "validator": p["validator"],
            "cleanup_scope": p["cleanup_scope"],
            "checkpoint_relevant": bool(p["checkpoint_relevant"]),
            "parent_product_id": p.get("parent_product_id"),
            "shared_group": p.get("shared_group"),
            "contains_products": list(p.get("contains_products", [])) if p.get("contains_products") else None,
        }
        for p in sorted(output_registry, key=lambda x: (x["stage_id"], x["product_id"]))
    ]
    payload = json.dumps(canonical_rows, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def derive_cleanup_stage_closure(
    requested_stage: str,
    cleanup_mode: str,
    *,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    internal: bool = False,
) -> List[str]:
    """Derive deterministic F-08 stage closure for F-09C cleanup_mode.

    - stage-only: [root_stage_id] (never includes descendants)
    - stage-and-descendants / restart-preparation: F-08 transitive descendant closure
    """
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY
    validate_stage_registry(stage_registry)
    cmode = validate_cleanup_mode(cleanup_mode, internal=internal)
    root_sid = validate_cleanup_stage_id(
        requested_stage,
        stage_registry=stage_registry,
        allow_alias=not internal,
        internal=internal,
    )
    include_descendants = cmode in {"stage-and-descendants", "restart-preparation"}
    closure = _compute_affected_stages(root_sid, include_descendants, stage_registry)
    if not closure or closure[0] != root_sid or PIPELINE_SCOPE_ID in closure:
        fail_invariant(f"Invalid F-08 stage closure derived for ({root_sid}, {cmode}): {closure}")
    return closure



def is_ordered_and_unique(items: List[str]) -> bool:
    """Check that a list contains no duplicates."""
    return len(items) == len(set(items))


# ==============================================================================
# F-09D: Empty-Result Policies, Marker Schema, Scientific Evidence Validators,
#        Applicability Propagation, & Zero-Write Plan/Inspection Engine
# ==============================================================================

EMPTY_RESULT_MARKER_REQUIRED_FIELDS: Tuple[str, ...] = (
    "schema_version",
    "pipeline_name",
    "pipeline_version",
    "pipeline_release_status",
    "run_id",
    "stage_id",
    "product_id",
    "outcome",
    "reason_code",
    "member_count",
    "candidate_count",
    "rejected_count",
    "policy_id",
    "registry_fingerprint",
    "configuration_fingerprint",
    "publication_generation",
    "evidence",
)
EMPTY_RESULT_MARKER_REQUIRED_FIELDS_SET: FrozenSet[str] = frozenset(
    EMPTY_RESULT_MARKER_REQUIRED_FIELDS
)

_FORBIDDEN_MARKER_TIMESTAMP_KEYS: FrozenSet[str] = frozenset(
    {
        "timestamp",
        "timestamp_utc",
        "created_at",
        "created_at_utc",
        "updated_at",
        "mtime",
        "mtime_ns",
        "ctime",
        "atime",
        "wall_time",
        "wall_time_seconds",
        "start_time",
        "end_time",
    }
)

# Closed allowlist mapping (stage_id, product_id, outcome) -> allowed reason codes.
# Derived from F-09A registry for the 5 deferred products plus closed F-08 descendant
# NOT_APPLICABLE propagation rules.
STAGE_NOT_APPLICABLE_ALLOWLIST: Dict[str, Dict[str, Any]] = {
    "06_refinement": {
        "product_ids": ("06_refinement_refined_bins", "06_refinement_root_dir"),
        "reason_codes": ("NO_UPSTREAM_BINS",),
        "marker_rel_path": "06_refinement/.metanexus-empty-result.json",
        "marker_required": True,
    },
    "07_reassembly": {
        "product_ids": ("07_reassembly_bins", "07_reassembly_root_dir"),
        "reason_codes": ("NO_UPSTREAM_BINS", "UPSTREAM_VALID_EMPTY", "STAGE_NOT_APPLICABLE"),
        "marker_rel_path": "07_reassembly/.metanexus-empty-result.json",
        "marker_required": True,
    },
    "08_checkm2": {
        "product_ids": ("08_checkm2_quality_report", "08_checkm2_root_dir"),
        "reason_codes": ("NO_UPSTREAM_BINS", "UPSTREAM_VALID_EMPTY", "STAGE_NOT_APPLICABLE"),
        "marker_rel_path": "08_checkm2/.metanexus-empty-result.json",
        "marker_required": True,
    },
    "09_filter_mags": {
        "product_ids": ("09_filter_mags_root_dir",),
        "reason_codes": ("NO_UPSTREAM_BINS", "UPSTREAM_VALID_EMPTY", "STAGE_NOT_APPLICABLE"),
        "marker_rel_path": "09_mags/.metanexus-empty-result.json",
        "marker_required": True,
    },
    "10_gtdbtk": {
        "product_ids": ("10_gtdbtk_bac120_summary", "10_gtdbtk_ar53_summary", "10_gtdbtk_root_dir"),
        "reason_codes": ("NO_RETAINED_MAGS", "NO_UPSTREAM_BINS", "UPSTREAM_VALID_EMPTY", "STAGE_NOT_APPLICABLE"),
        "marker_rel_path": "10_gtdbtk/.metanexus-empty-result.json",
        "marker_required": True,
    },
    "11_coverm": {
        "product_ids": ("11_coverm_abundance_tables", "11_coverm_root_dir"),
        "reason_codes": ("NO_RETAINED_MAGS", "NO_UPSTREAM_BINS", "UPSTREAM_VALID_EMPTY", "STAGE_NOT_APPLICABLE"),
        "marker_rel_path": "11_abundance/.metanexus-empty-result.json",
        "marker_required": True,
    },
    "12b_mag_summary": {
        "product_ids": ("12b_mag_summary_tsv",),
        "reason_codes": ("NO_UPSTREAM_BINS", "NO_RETAINED_MAGS", "UPSTREAM_VALID_EMPTY", "STAGE_NOT_APPLICABLE"),
        "marker_rel_path": None,  # 12_summary is a shared parent root; markers in shared roots are forbidden
        "marker_required": False,
    },
}


def get_canonical_policy_id(product_id: str) -> str:
    """Return canonical deterministic F-09D policy_id for a product_id."""
    if not isinstance(product_id, str) or not _PRODUCT_ID_RE.match(product_id):
        fail_invariant(f"Invalid product_id for policy_id derivation: {product_id!r}")
    return f"f09d.{product_id}.v1"


def resolve_stage_empty_marker_rel_path(stage_id: str) -> Optional[str]:
    """Return the canonical relative path <stage-root>/.metanexus-empty-result.json for a stage.

    Never places markers inside .checkpoints/, logs/, .staging/, or shared parent roots
    (05_binning, 12_summary).
    """
    sid = validate_publication_stage_id(stage_id, allow_alias=True, internal=False)
    root = _STAGE_OUTPUT_ROOTS.get(sid)
    if not root or root in FORBIDDEN_SHARED_PUBLICATION_ROOTS:
        return None
    return f"{root}/{EMPTY_RESULT_MARKER_FILENAME}"


def compute_stage_configuration_fingerprint(
    stage_id: str,
    config_params: Optional[Dict[str, Any]] = None,
) -> str:
    """Compute a deterministic 64-hex SHA-256 configuration fingerprint for a stage (excluding timestamps)."""
    sid = validate_publication_stage_id(stage_id, allow_alias=True, internal=False)
    clean_params: Dict[str, Any] = {}
    if config_params is not None:
        if not isinstance(config_params, dict):
            fail_validation("config_params must be a dictionary")
        for k, v in sorted(config_params.items()):
            if not isinstance(k, str) or not k:
                fail_validation(f"Invalid configuration key {k!r}")
            if k.lower() in _FORBIDDEN_MARKER_TIMESTAMP_KEYS:
                continue
            clean_params[k] = v
    payload = json.dumps(
        {"stage_id": sid, "params": clean_params},
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def validate_empty_result_outcome(outcome: Any, *, internal: bool = False) -> str:
    """Validate that outcome belongs to the closed F-09D outcome taxonomy."""
    err_fn = fail_invariant if internal else fail_validation
    if not isinstance(outcome, str) or outcome not in EMPTY_RESULT_OUTCOMES_SET:
        err_fn(
            f"Unknown empty-result outcome {outcome!r}; allowed: {list(EMPTY_RESULT_OUTCOMES)}"
        )
    return outcome


def validate_empty_result_reason_code(
    reason_code: Any,
    *,
    stage_id: Optional[str] = None,
    product_id: Optional[str] = None,
    outcome: Optional[str] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    internal: bool = False,
) -> str:
    """Validate reason_code against the closed vocabulary and explicit stage/product/outcome allowlist."""
    err_fn = fail_invariant if internal else fail_validation
    if not isinstance(reason_code, str) or reason_code not in EMPTY_RESULT_REASON_CODES_SET:
        err_fn(
            f"Unknown or invalid empty-result reason_code {reason_code!r}; "
            f"allowed: {list(EMPTY_RESULT_REASON_CODES)}"
        )
    if outcome is not None:
        val_out = validate_empty_result_outcome(outcome, internal=internal)
        if val_out == "VALID_EMPTY" and reason_code not in EXECUTED_EMPTY_REASON_CODES:
            err_fn(
                f"Reason code '{reason_code}' is not an executed-empty reason code and cannot be used with outcome 'VALID_EMPTY'"
            )
        if val_out == "NOT_APPLICABLE" and reason_code not in SKIPPED_NOT_APPLICABLE_REASON_CODES:
            err_fn(
                f"Reason code '{reason_code}' is an executed-empty reason code and cannot be used with outcome 'NOT_APPLICABLE'"
            )
        if val_out not in MARKER_ELIGIBLE_OUTCOMES:
            err_fn(
                f"Outcome '{val_out}' is not eligible for an empty-result marker"
            )

    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY
    products_by_id = {p["product_id"]: p for p in output_registry}

    if product_id is not None:
        if not isinstance(product_id, str) or product_id not in products_by_id:
            err_fn(f"Unknown product_id {product_id!r} for reason_code validation")
        prod = products_by_id[product_id]
        if stage_id is not None and prod["stage_id"] != stage_id:
            err_fn(
                f"Product '{product_id}' belongs to stage '{prod['stage_id']}', not '{stage_id}'"
            )
        sid = prod["stage_id"]
        if prod["empty_policy"] == "valid-empty-with-marker":
            allowed_outcomes = prod.get("allowed_empty_outcomes", [])
            allowed_reasons = prod.get("allowed_reason_codes", [])
            if outcome is not None and outcome not in allowed_outcomes:
                err_fn(
                    f"Outcome '{outcome}' is not allowed for product '{product_id}' (allowed: {allowed_outcomes})"
                )
            if reason_code not in allowed_reasons:
                err_fn(
                    f"Reason code '{reason_code}' is not allowed for product '{product_id}' (allowed: {allowed_reasons})"
                )
        else:
            # Stage-level NOT_APPLICABLE propagation on a descendant stage
            if outcome != "NOT_APPLICABLE":
                err_fn(
                    f"Product '{product_id}' (empty_policy='{prod['empty_policy']}') does not allow outcome '{outcome}'"
                )
            na_spec = STAGE_NOT_APPLICABLE_ALLOWLIST.get(sid)
            if (
                na_spec is None
                or product_id not in na_spec["product_ids"]
                or reason_code not in na_spec["reason_codes"]
            ):
                err_fn(
                    f"Reason code '{reason_code}' with outcome 'NOT_APPLICABLE' is not allowed for ({sid}, {product_id})"
                )
    elif stage_id is not None:
        sid = validate_publication_stage_id(stage_id, allow_alias=False, internal=internal)
        stage_marker_prods = [
            p
            for p in output_registry
            if p["stage_id"] == sid and p["empty_policy"] == "valid-empty-with-marker"
        ]
        allowed_for_stage: Set[str] = set()
        for p in stage_marker_prods:
            allowed_for_stage.update(p.get("allowed_reason_codes", []))
        na_spec = STAGE_NOT_APPLICABLE_ALLOWLIST.get(sid)
        if na_spec is not None and (outcome is None or outcome == "NOT_APPLICABLE"):
            allowed_for_stage.update(na_spec["reason_codes"])
        if reason_code not in allowed_for_stage:
            err_fn(
                f"Reason code '{reason_code}' is not allowed for stage '{sid}'"
            )
    return reason_code


def _is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _validate_evidence_paths_and_structure(
    evidence: Any,
    *,
    stage_id: str,
    outcome: str,
    internal: bool = False,
) -> Dict[str, Any]:
    """Validate stage-specific evidence dict for relative path containment, zero timestamps,
    and non-trivial structured evidence (never arbitrary free text alone).
    """
    err_fn = fail_invariant if internal else fail_validation
    if not isinstance(evidence, dict) or not evidence:
        err_fn("Marker 'evidence' must be a non-empty JSON object")

    # Reject free-text-only evidence objects
    non_meta_keys = set(evidence.keys()) - {"note", "notes", "message", "description", "text", "comment"}
    if not non_meta_keys:
        err_fn("Marker 'evidence' cannot consist solely of arbitrary free-text fields")

    if "executed" not in evidence or not isinstance(evidence["executed"], bool):
        err_fn("Marker 'evidence' must include boolean field 'executed'")

    if outcome == "VALID_EMPTY":
        if evidence["executed"] is not True:
            err_fn("VALID_EMPTY marker evidence must have executed=True")
        if "tool_exit_code" not in evidence or not _is_strict_int(evidence["tool_exit_code"]):
            err_fn("VALID_EMPTY marker evidence must include integer 'tool_exit_code'")
        if evidence["tool_exit_code"] != 0:
            err_fn(
                f"VALID_EMPTY marker evidence prohibits non-zero tool_exit_code: {evidence['tool_exit_code']}"
            )
    elif outcome == "NOT_APPLICABLE":
        if evidence["executed"] is not False:
            err_fn("NOT_APPLICABLE marker cannot claim that the stage executed (executed must be False)")
        if evidence.get("tool_exit_code") is not None:
            err_fn("NOT_APPLICABLE marker must have tool_exit_code=None")

    def _walk_value(key_name: str, val: Any, depth: int = 0) -> None:
        if depth > 8:
            err_fn("Marker 'evidence' nesting depth exceeds limit (8)")
        if key_name.lower() in _FORBIDDEN_MARKER_TIMESTAMP_KEYS:
            err_fn(f"Timestamps are forbidden inside marker identity/evidence: {key_name!r}")
        if isinstance(val, str):
            if _has_control_chars(val):
                err_fn(f"Marker evidence field {key_name!r} contains control characters")
            if len(val) > 4096:
                err_fn(f"Marker evidence field {key_name!r} exceeds bounded length (4096)")
            if (
                key_name.endswith(("_path", "_dir", "_file", "_root"))
                or key_name in {"path", "file", "dir", "marker_path"}
            ):
                validate_declared_output_path(val)
                for bad_root in (".checkpoints", "logs", ".staging", ".cleanup"):
                    if val == bad_root or val.startswith(bad_root + "/"):
                        err_fn(
                            f"Marker evidence path {key_name!r} cannot reference non-scientific root '{bad_root}': {val!r}"
                        )
            elif val.startswith("/") or ".." in val.split("/"):
                err_fn(
                    f"Marker evidence field {key_name!r} contains forbidden absolute or traversal path: {val!r}"
                )
        elif isinstance(val, dict):
            for k, sub_v in val.items():
                if not isinstance(k, str) or not k or _has_control_chars(k):
                    err_fn(f"Invalid key {k!r} inside marker evidence")
                _walk_value(k, sub_v, depth + 1)
        elif isinstance(val, list):
            if len(val) > 512:
                err_fn(f"Marker evidence list {key_name!r} exceeds bounded length (512)")
            for item in val:
                _walk_value(key_name, item, depth + 1)
        elif val is not None and not isinstance(val, (int, float, bool)):
            err_fn(f"Unsupported type {type(val).__name__} in marker evidence field {key_name!r}")
        elif isinstance(val, float) and not math.isfinite(val):
            err_fn(f"Non-finite float in marker evidence field {key_name!r}")

    for k, v in evidence.items():
        if not isinstance(k, str) or not k or _has_control_chars(k):
            err_fn(f"Invalid evidence key {k!r}")
        _walk_value(k, v, 0)

    return evidence


def _validate_stage_specific_evidence_fields(
    stage_id: str,
    product_id: str,
    outcome: str,
    reason_code: str,
    candidate_count: int,
    member_count: int,
    rejected_count: int,
    evidence: Dict[str, Any],
    *,
    internal: bool = False,
) -> None:
    """Validate stage-specific required keys and count reconciliation inside marker['evidence']."""
    err_fn = fail_invariant if internal else fail_validation
    sha_re = re.compile(r"\A[0-9a-f]{64}\Z", re.ASCII)

    if outcome == "NOT_APPLICABLE":
        if candidate_count != 0 or rejected_count != 0 or member_count != 0:
            err_fn(
                f"NOT_APPLICABLE marker for '{stage_id}' requires candidate_count=0, member_count=0, rejected_count=0 "
                f"(got candidate={candidate_count}, member={member_count}, rejected={rejected_count})"
            )
        if stage_id == "06_refinement":
            if reason_code != "NO_UPSTREAM_BINS":
                err_fn(f"06_refinement NOT_APPLICABLE requires reason_code='NO_UPSTREAM_BINS', got {reason_code!r}")
            sel_binners = evidence.get("selected_upstream_binners")
            up_markers = evidence.get("upstream_empty_markers")
            if (
                not isinstance(sel_binners, list)
                or not sel_binners
                or not all(b in {"05a_vamb", "05b_metabinner", "05c_comebin"} for b in sel_binners)
            ):
                err_fn("06_refinement NOT_APPLICABLE evidence requires non-empty 'selected_upstream_binners'")
            if not isinstance(up_markers, dict) or set(up_markers.keys()) != set(sel_binners):
                err_fn("06_refinement NOT_APPLICABLE evidence 'upstream_empty_markers' must match 'selected_upstream_binners'")
            for b_sid, b_info in up_markers.items():
                if not isinstance(b_info, dict):
                    err_fn(f"Invalid upstream_empty_markers entry for '{b_sid}'")
                m_path = b_info.get("marker_path")
                m_sha = b_info.get("marker_sha256")
                m_out = b_info.get("outcome")
                m_rsn = b_info.get("reason_code")
                exp_rel = resolve_stage_empty_marker_rel_path(b_sid)
                if m_path != exp_rel:
                    err_fn(f"Upstream marker_path for '{b_sid}' must be {exp_rel!r}, got {m_path!r}")
                if not isinstance(m_sha, str) or not sha_re.match(m_sha):
                    err_fn(f"Upstream marker_sha256 for '{b_sid}' must be 64-hex SHA-256")
                if m_out != "VALID_EMPTY":
                    err_fn(f"Upstream binner '{b_sid}' outcome must be 'VALID_EMPTY', got {m_out!r}")
                validate_empty_result_reason_code(m_rsn, stage_id=b_sid, outcome="VALID_EMPTY", internal=internal)
        else:
            up_sid = evidence.get("upstream_stage_id")
            up_mpath = evidence.get("upstream_marker_path")
            up_msha = evidence.get("upstream_marker_sha256")
            up_out = evidence.get("upstream_outcome")
            up_rsn = evidence.get("upstream_reason_code")
            if not isinstance(up_sid, str) or up_sid not in STAGE_IDS:
                err_fn(f"NOT_APPLICABLE marker for '{stage_id}' requires valid 'upstream_stage_id'")
            # Verify up_sid is an F-08 ancestor of stage_id
            anc_closure = _compute_affected_stages(up_sid, True, AUTHORITATIVE_STAGE_REGISTRY)
            if stage_id not in anc_closure or up_sid == stage_id:
                err_fn(
                    f"NOT_APPLICABLE marker for '{stage_id}' references non-ancestor upstream_stage_id '{up_sid}'"
                )
            exp_up_rel = resolve_stage_empty_marker_rel_path(up_sid)
            if not isinstance(up_mpath, str) or up_mpath != exp_up_rel:
                err_fn(
                    f"NOT_APPLICABLE marker for '{stage_id}' upstream_marker_path must be {exp_up_rel!r}, got {up_mpath!r}"
                )
            if not isinstance(up_msha, str) or not sha_re.match(up_msha):
                err_fn(f"NOT_APPLICABLE marker for '{stage_id}' requires 64-hex 'upstream_marker_sha256'")
            if up_out not in MARKER_ELIGIBLE_OUTCOMES:
                err_fn(f"NOT_APPLICABLE marker for '{stage_id}' has invalid upstream_outcome {up_out!r}")
            validate_empty_result_reason_code(up_rsn, stage_id=up_sid, outcome=up_out, internal=internal)
        return

    # VALID_EMPTY stage-specific evidence requirements
    if stage_id == "05a_vamb":
        req_keys = (
            "abundance_tsv_path",
            "abundance_tsv_sha256",
            "abundance_contig_count",
            "abundance_sample_count",
            "raw_bins_dir",
            "final_bins_dir",
            "minfasta",
            "min_contig_len",
            "filter_config_fingerprint",
        )
        for rk in req_keys:
            if rk not in evidence:
                err_fn(f"VAMB empty-result evidence missing required field '{rk}'")
        if evidence["abundance_tsv_path"] != "05_binning/vamb/vamb_abundance.tsv":
            err_fn("VAMB evidence 'abundance_tsv_path' must be '05_binning/vamb/vamb_abundance.tsv'")
        if evidence["raw_bins_dir"] != "05_binning/vamb/vamb_out/bins":
            err_fn("VAMB evidence 'raw_bins_dir' must be '05_binning/vamb/vamb_out/bins'")
        if evidence["final_bins_dir"] != "05_binning/vamb/final_bins":
            err_fn("VAMB evidence 'final_bins_dir' must be '05_binning/vamb/final_bins'")
        for hk in ("abundance_tsv_sha256", "filter_config_fingerprint"):
            if not isinstance(evidence[hk], str) or not sha_re.match(evidence[hk]):
                err_fn(f"VAMB evidence '{hk}' must be a 64-hex SHA-256 digest")
        for ik in ("abundance_contig_count", "abundance_sample_count", "minfasta", "min_contig_len"):
            if not _is_strict_int(evidence[ik]) or evidence[ik] < 1:
                err_fn(f"VAMB evidence '{ik}' must be a positive integer")
        if candidate_count != evidence["abundance_contig_count"]:
            err_fn(
                f"VAMB candidate_count ({candidate_count}) must equal evidence.abundance_contig_count ({evidence['abundance_contig_count']})"
            )

    elif stage_id == "05b_metabinner":
        req_keys = (
            "min_contig_len",
            "filtered_assembly_path",
            "filtered_assembly_sha256",
            "kmer_table_path",
            "kmer_table_sha256",
            "synced_coverage_path",
            "synced_coverage_sha256",
            "synced_contigs_path",
            "synced_contigs_sha256",
            "synced_kmer_path",
            "synced_kmer_sha256",
            "synced_contig_count",
            "raw_bins_dir",
            "final_bins_dir",
        )
        for rk in req_keys:
            if rk not in evidence:
                err_fn(f"MetaBinner empty-result evidence missing required field '{rk}'")
        mcl = evidence["min_contig_len"]
        if not _is_strict_int(mcl) or mcl < 1:
            err_fn("MetaBinner evidence 'min_contig_len' must be a positive integer")
        if evidence["filtered_assembly_path"] != f"05_binning/metabinner/assembly_{mcl}.fa":
            err_fn(f"MetaBinner evidence 'filtered_assembly_path' mismatch for min_contig_len={mcl}")
        if evidence["kmer_table_path"] != f"05_binning/metabinner/assembly_{mcl}_kmer_4_f{mcl}.csv":
            err_fn(f"MetaBinner evidence 'kmer_table_path' mismatch for min_contig_len={mcl}")
        if evidence["synced_coverage_path"] != "05_binning/metabinner/synced_coverage.tsv":
            err_fn("MetaBinner evidence 'synced_coverage_path' mismatch")
        if evidence["synced_contigs_path"] != "05_binning/metabinner/synced_contigs.fa":
            err_fn("MetaBinner evidence 'synced_contigs_path' mismatch")
        if evidence["synced_kmer_path"] != "05_binning/metabinner/synced_kmer.csv":
            err_fn("MetaBinner evidence 'synced_kmer_path' mismatch")
        if evidence["raw_bins_dir"] != "05_binning/metabinner/metabinner_out/result_bins":
            err_fn("MetaBinner evidence 'raw_bins_dir' mismatch")
        if evidence["final_bins_dir"] != "05_binning/metabinner/final_bins":
            err_fn("MetaBinner evidence 'final_bins_dir' mismatch")
        for hk in (
            "filtered_assembly_sha256",
            "kmer_table_sha256",
            "synced_coverage_sha256",
            "synced_contigs_sha256",
            "synced_kmer_sha256",
        ):
            if not isinstance(evidence[hk], str) or not sha_re.match(evidence[hk]):
                err_fn(f"MetaBinner evidence '{hk}' must be a 64-hex SHA-256 digest")
        scc = evidence["synced_contig_count"]
        if not _is_strict_int(scc) or scc < 1 or candidate_count != scc:
            err_fn(
                f"MetaBinner candidate_count ({candidate_count}) must match positive synced_contig_count ({scc!r})"
            )

    elif stage_id == "05c_comebin":
        req_keys = (
            "bam_input_count",
            "bam_inputs_fingerprint",
            "assembly_contig_count",
            "comebin_res_dir",
            "raw_bins_dir",
            "final_bins_dir",
        )
        for rk in req_keys:
            if rk not in evidence:
                err_fn(f"COMEBin empty-result evidence missing required field '{rk}'")
        if evidence["comebin_res_dir"] != "05_binning/comebin/comebin_res":
            err_fn("COMEBin evidence 'comebin_res_dir' must be '05_binning/comebin/comebin_res'")
        if evidence["raw_bins_dir"] != "05_binning/comebin/comebin_res/comebin_res_bins":
            err_fn("COMEBin evidence 'raw_bins_dir' must be '05_binning/comebin/comebin_res/comebin_res_bins'")
        if evidence["final_bins_dir"] != "05_binning/comebin/final_bins":
            err_fn("COMEBin evidence 'final_bins_dir' must be '05_binning/comebin/final_bins'")
        if not isinstance(evidence["bam_inputs_fingerprint"], str) or not sha_re.match(
            evidence["bam_inputs_fingerprint"]
        ):
            err_fn("COMEBin evidence 'bam_inputs_fingerprint' must be a 64-hex SHA-256 digest")
        for ik in ("bam_input_count", "assembly_contig_count"):
            if not _is_strict_int(evidence[ik]) or evidence[ik] < 1:
                err_fn(f"COMEBin evidence '{ik}' must be a positive integer")
        if candidate_count != evidence["assembly_contig_count"]:
            err_fn(
                f"COMEBin candidate_count ({candidate_count}) must match assembly_contig_count ({evidence['assembly_contig_count']})"
            )

    elif stage_id == "06_refinement":
        req_keys = (
            "completeness_threshold",
            "contamination_threshold",
            "nonempty_upstream_binners",
            "empty_upstream_binners",
            "upstream_bin_counts",
            "refined_bins_dir",
            "stats_path",
            "stats_sha256",
        )
        for rk in req_keys:
            if rk not in evidence:
                err_fn(f"Refinement VALID_EMPTY evidence missing required field '{rk}'")
        comp_t = evidence["completeness_threshold"]
        cont_t = evidence["contamination_threshold"]
        if not _is_strict_int(comp_t) or not _is_strict_int(cont_t) or comp_t <= 0 or cont_t < 0:
            err_fn("Refinement thresholds in evidence must be valid integers")
        exp_rdir = f"06_refinement/metawrap_{comp_t}_{cont_t}_bins"
        exp_stats = f"{exp_rdir}.stats"
        if evidence["refined_bins_dir"] != exp_rdir:
            err_fn(f"Refinement evidence 'refined_bins_dir' must be {exp_rdir!r}")
        if evidence["stats_path"] != exp_stats:
            err_fn(f"Refinement evidence 'stats_path' must be {exp_stats!r}")
        if not isinstance(evidence["stats_sha256"], str) or not sha_re.match(evidence["stats_sha256"]):
            err_fn("Refinement evidence 'stats_sha256' must be a 64-hex SHA-256 digest")
        ne_binners = evidence["nonempty_upstream_binners"]
        em_binners = evidence["empty_upstream_binners"]
        b_counts = evidence["upstream_bin_counts"]
        if not isinstance(ne_binners, list) or not ne_binners:
            err_fn("Refinement VALID_EMPTY requires at least one nonempty upstream binner")
        if not isinstance(em_binners, list) or set(ne_binners) & set(em_binners):
            err_fn("Refinement nonempty_upstream_binners and empty_upstream_binners must be disjoint lists")
        if not isinstance(b_counts, dict) or set(b_counts.keys()) != (set(ne_binners) | set(em_binners)):
            err_fn("Refinement upstream_bin_counts keys must match nonempty + empty upstream binners")
        total_up = 0
        for b_sid, cnt in b_counts.items():
            if b_sid not in {"05a_vamb", "05b_metabinner", "05c_comebin"} or not _is_strict_int(cnt) or cnt < 0:
                err_fn(f"Invalid upstream_bin_counts entry ({b_sid!r}: {cnt!r})")
            if b_sid in ne_binners and cnt < 1:
                err_fn(f"Nonempty upstream binner '{b_sid}' must have count >= 1")
            if b_sid in em_binners and cnt != 0:
                err_fn(f"Empty upstream binner '{b_sid}' must have count == 0")
            total_up += cnt
        if candidate_count < 1 or candidate_count != total_up:
            err_fn(
                f"Refinement VALID_EMPTY candidate_count ({candidate_count}) must equal sum of upstream_bin_counts ({total_up} >= 1)"
            )

    elif stage_id == "09_filter_mags":
        req_keys = (
            "checkm2_report_path",
            "checkm2_report_sha256",
            "checkm2_candidate_count",
            "manifest_path",
            "manifest_sha256",
            "min_completeness",
            "max_contamination",
            "rejected_reasons_summary",
        )
        for rk in req_keys:
            if rk not in evidence:
                err_fn(f"Filter MAGs VALID_EMPTY evidence missing required field '{rk}'")
        if evidence["checkm2_report_path"] != "08_checkm2/quality_report.tsv":
            err_fn("Filter MAGs evidence 'checkm2_report_path' must be '08_checkm2/quality_report.tsv'")
        if evidence["manifest_path"] != "09_mags/mag_filter_manifest.tsv":
            err_fn("Filter MAGs evidence 'manifest_path' must be '09_mags/mag_filter_manifest.tsv'")
        for hk in ("checkm2_report_sha256", "manifest_sha256"):
            if not isinstance(evidence[hk], str) or not sha_re.match(evidence[hk]):
                err_fn(f"Filter MAGs evidence '{hk}' must be a 64-hex SHA-256 digest")
        c_cnt = evidence["checkm2_candidate_count"]
        if not _is_strict_int(c_cnt) or c_cnt < 1 or candidate_count != c_cnt:
            err_fn(
                f"Filter MAGs candidate_count ({candidate_count}) must equal checkm2_candidate_count ({c_cnt!r} >= 1)"
            )
        min_comp = evidence["min_completeness"]
        max_cont = evidence["max_contamination"]
        if isinstance(min_comp, bool) or not isinstance(min_comp, (int, float)) or not (0.0 <= float(min_comp) <= 100.0):
            err_fn("Filter MAGs evidence 'min_completeness' must be numeric in [0, 100]")
        if isinstance(max_cont, bool) or not isinstance(max_cont, (int, float)) or not (0.0 <= float(max_cont) <= 100.0):
            err_fn("Filter MAGs evidence 'max_contamination' must be numeric in [0, 100]")
        rej_sum = evidence["rejected_reasons_summary"]
        if not isinstance(rej_sum, dict) or not rej_sum:
            err_fn("Filter MAGs evidence 'rejected_reasons_summary' must be a non-empty dict")
        sum_reasons = 0
        for r_key, r_cnt in rej_sum.items():
            if not isinstance(r_key, str) or not r_key.strip() or r_key.strip().lower() == "passed":
                err_fn(f"Invalid rejected reason key {r_key!r} in rejected_reasons_summary")
            if not _is_strict_int(r_cnt) or r_cnt < 1:
                err_fn(f"Invalid count {r_cnt!r} for rejected reason {r_key!r}")
            sum_reasons += r_cnt
        if sum_reasons != rejected_count or rejected_count != candidate_count:
            err_fn(
                f"Filter MAGs rejected_reasons_summary total ({sum_reasons}) must reconcile with rejected_count ({rejected_count}) and candidate_count ({candidate_count})"
            )


def compute_empty_marker_content_fingerprint(marker: Dict[str, Any]) -> str:
    """Compute canonical SHA-256 over marker content excluding 'publication_generation'."""
    cloned = {k: v for k, v in marker.items() if k != "publication_generation"}
    payload = json.dumps(cloned, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def compute_empty_marker_generation(
    run_id: str,
    stage_id: str,
    marker_content_fp: str,
    *,
    unit_id: str = "",
    unit_type: str = "directory-root",
    non_marker_membership_fp: str = "",
) -> str:
    """Compute deterministic F-09B/F-09D publication generation for a unit with an empty-result marker."""
    rid = validate_run_id(run_id, internal=True)
    sid = validate_publication_stage_id(stage_id, allow_alias=False, internal=True)
    raw = (
        f"{PUBLICATION_GENERATION_SCHEMA_VERSION}|{rid}|{sid}|"
        f"{unit_id}:{unit_type}:{non_marker_membership_fp}:{marker_content_fp}"
    )
    digest = hashlib.sha256(raw.encode("utf-8")).hexdigest()[:16]
    return f"gen_{rid}_{digest}"


def serialize_empty_result_marker(marker: Dict[str, Any]) -> str:
    """Serialize a validated empty-result marker in canonical deterministic JSON key order."""
    ordered: Dict[str, Any] = {}
    for k in EMPTY_RESULT_MARKER_REQUIRED_FIELDS:
        if k in marker:
            ordered[k] = marker[k]
    for k in sorted(marker.keys()):
        if k not in ordered:
            ordered[k] = marker[k]
    return json.dumps(ordered, indent=2, ensure_ascii=True) + "\n"


def compute_empty_result_marker_fingerprint(marker: Dict[str, Any]) -> str:
    """Compute canonical SHA-256 fingerprint of the complete serialized empty-result marker."""
    return hashlib.sha256(serialize_empty_result_marker(marker).encode("utf-8")).hexdigest()


def validate_empty_result_marker(
    marker: Any,
    *,
    expected_run_id: Optional[str] = None,
    expected_stage_id: Optional[str] = None,
    expected_product_id: Optional[str] = None,
    expected_registry_fingerprint: Optional[str] = None,
    expected_configuration_fingerprint: Optional[str] = None,
    expected_publication_generation: Optional[str] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    internal: bool = False,
) -> Dict[str, Any]:
    """Validate an F-09D empty-result marker against all closed schema, count, identity, and evidence rules."""
    err_fn = fail_invariant if internal else fail_validation
    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY

    validate_output_registry(output_registry, stage_registry=stage_registry)

    if not isinstance(marker, dict):
        err_fn("Empty-result marker must be a JSON object")

    keys = set(marker.keys())
    missing = [k for k in EMPTY_RESULT_MARKER_REQUIRED_FIELDS if k not in keys]
    if missing:
        err_fn(f"Empty-result marker missing required field(s): {missing}")
    unknown = sorted(keys - EMPTY_RESULT_MARKER_REQUIRED_FIELDS_SET)
    if unknown:
        err_fn(f"Empty-result marker contains unknown field(s): {unknown}")

    for k in keys:
        if k.lower() in _FORBIDDEN_MARKER_TIMESTAMP_KEYS:
            err_fn(f"Forbidden timestamp field in empty-result marker: {k!r}")

    if marker["schema_version"] != EMPTY_MARKER_SCHEMA_VERSION:
        err_fn(
            f"Unsupported empty-result marker schema_version {marker['schema_version']!r} "
            f"(expected {EMPTY_MARKER_SCHEMA_VERSION!r})"
        )
    if marker["pipeline_name"] != PIPELINE_NAME:
        err_fn(f"Marker pipeline_name mismatch: {marker['pipeline_name']!r} != {PIPELINE_NAME!r}")
    if marker["pipeline_version"] != PIPELINE_VERSION:
        err_fn(f"Marker pipeline_version mismatch: {marker['pipeline_version']!r} != {PIPELINE_VERSION!r}")
    if marker["pipeline_release_status"] != PIPELINE_RELEASE_STATUS:
        err_fn(
            f"Marker pipeline_release_status mismatch: {marker['pipeline_release_status']!r} != {PIPELINE_RELEASE_STATUS!r}"
        )

    rid = validate_run_id(marker["run_id"], internal=internal)
    if expected_run_id is not None and rid != expected_run_id:
        err_fn(f"Marker belongs to foreign run_id {rid!r} (expected {expected_run_id!r})")

    sid = validate_publication_stage_id(
        marker["stage_id"], stage_registry=stage_registry, allow_alias=False, internal=internal
    )
    if expected_stage_id is not None and sid != expected_stage_id:
        err_fn(f"Marker stage_id {sid!r} does not match expected stage {expected_stage_id!r}")

    products_by_id = {p["product_id"]: p for p in output_registry}
    pid = marker["product_id"]
    if not isinstance(pid, str) or pid not in products_by_id:
        err_fn(f"Marker references unknown product_id {pid!r}")
    prod = products_by_id[pid]
    if prod["stage_id"] != sid:
        err_fn(f"Marker product_id '{pid}' belongs to stage '{prod['stage_id']}', not '{sid}'")
    if expected_product_id is not None and pid != expected_product_id:
        err_fn(f"Marker product_id {pid!r} does not match expected product {expected_product_id!r}")

    outcome = validate_empty_result_outcome(marker["outcome"], internal=internal)
    if outcome not in MARKER_ELIGIBLE_OUTCOMES:
        err_fn(f"Marker outcome {outcome!r} is not eligible for an empty-result marker")

    reason_code = validate_empty_result_reason_code(
        marker["reason_code"],
        stage_id=sid,
        product_id=pid,
        outcome=outcome,
        output_registry=output_registry,
        internal=internal,
    )

    member_count = marker["member_count"]
    candidate_count = marker["candidate_count"]
    rejected_count = marker["rejected_count"]
    if not _is_strict_int(member_count) or member_count != 0:
        err_fn(f"Marker member_count must be integer 0, got {member_count!r}")
    if not _is_strict_int(candidate_count) or candidate_count < 0:
        err_fn(f"Marker candidate_count must be a non-negative integer, got {candidate_count!r}")
    if not _is_strict_int(rejected_count) or rejected_count < 0:
        err_fn(f"Marker rejected_count must be a non-negative integer, got {rejected_count!r}")
    if member_count + rejected_count != candidate_count:
        err_fn(
            f"Marker counts do not reconcile: member_count ({member_count}) + rejected_count ({rejected_count}) != candidate_count ({candidate_count})"
        )

    exp_policy_id = get_canonical_policy_id(pid)
    if marker["policy_id"] != exp_policy_id:
        err_fn(f"Marker policy_id {marker['policy_id']!r} does not match expected {exp_policy_id!r}")

    sha_re = re.compile(r"\A[0-9a-f]{64}\Z", re.ASCII)
    reg_fp = marker["registry_fingerprint"]
    if not isinstance(reg_fp, str) or not sha_re.match(reg_fp):
        err_fn(f"Marker registry_fingerprint must be 64-hex SHA-256, got {reg_fp!r}")
    live_reg_fp = (
        expected_registry_fingerprint
        if expected_registry_fingerprint is not None
        else compute_output_registry_fingerprint(output_registry, stage_registry=stage_registry)
    )
    if reg_fp != live_reg_fp:
        err_fn(f"Marker registry_fingerprint mismatch: {reg_fp!r} != {live_reg_fp!r}")

    cfg_fp = marker["configuration_fingerprint"]
    if not isinstance(cfg_fp, str) or not sha_re.match(cfg_fp):
        err_fn(f"Marker configuration_fingerprint must be 64-hex SHA-256, got {cfg_fp!r}")
    if expected_configuration_fingerprint is not None and cfg_fp != expected_configuration_fingerprint:
        err_fn(
            f"Marker configuration_fingerprint mismatch: {cfg_fp!r} != {expected_configuration_fingerprint!r}"
        )

    pub_gen = validate_publication_generation(
        marker["publication_generation"], run_id=rid, internal=internal
    )
    if expected_publication_generation is not None and pub_gen != expected_publication_generation:
        err_fn(
            f"Marker publication_generation mismatch: {pub_gen!r} != {expected_publication_generation!r}"
        )

    evidence = _validate_evidence_paths_and_structure(
        marker["evidence"], stage_id=sid, outcome=outcome, internal=internal
    )
    _validate_stage_specific_evidence_fields(
        sid,
        pid,
        outcome,
        reason_code,
        candidate_count,
        member_count,
        rejected_count,
        evidence,
        internal=internal,
    )
    return marker


def build_empty_result_marker(
    *,
    run_id: str,
    stage_id: str,
    product_id: str,
    outcome: str,
    reason_code: str,
    candidate_count: int,
    rejected_count: Optional[int] = None,
    member_count: int = 0,
    evidence: Dict[str, Any],
    configuration_fingerprint: Optional[str] = None,
    config_params: Optional[Dict[str, Any]] = None,
    registry_fingerprint: Optional[str] = None,
    publication_generation: Optional[str] = None,
    unit_id: str = "",
    unit_type: str = "directory-root",
    non_marker_membership_fp: str = "",
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Build and validate a canonical F-09D .metanexus-empty-result.json marker dictionary."""
    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY

    rid = validate_run_id(run_id, internal=False)
    sid = validate_publication_stage_id(
        stage_id, stage_registry=stage_registry, allow_alias=True, internal=False
    )
    if rejected_count is None:
        rejected_count = candidate_count
    reg_fp = (
        registry_fingerprint
        if registry_fingerprint is not None
        else compute_output_registry_fingerprint(output_registry, stage_registry=stage_registry)
    )
    cfg_fp = (
        configuration_fingerprint
        if configuration_fingerprint is not None
        else compute_stage_configuration_fingerprint(sid, config_params)
    )
    policy_id = get_canonical_policy_id(product_id)

    marker: Dict[str, Any] = {
        "schema_version": EMPTY_MARKER_SCHEMA_VERSION,
        "pipeline_name": PIPELINE_NAME,
        "pipeline_version": PIPELINE_VERSION,
        "pipeline_release_status": PIPELINE_RELEASE_STATUS,
        "run_id": rid,
        "stage_id": sid,
        "product_id": product_id,
        "outcome": outcome,
        "reason_code": reason_code,
        "member_count": member_count,
        "candidate_count": candidate_count,
        "rejected_count": rejected_count,
        "policy_id": policy_id,
        "registry_fingerprint": reg_fp,
        "configuration_fingerprint": cfg_fp,
        "publication_generation": "",
        "evidence": copy.deepcopy(evidence),
    }
    if publication_generation is not None:
        marker["publication_generation"] = publication_generation
    else:
        content_fp = compute_empty_marker_content_fingerprint(marker)
        marker["publication_generation"] = compute_empty_marker_generation(
            rid,
            sid,
            content_fp,
            unit_id=unit_id or f"{sid}_root_dir",
            unit_type=unit_type,
            non_marker_membership_fp=non_marker_membership_fp,
        )

    validate_empty_result_marker(
        marker,
        expected_run_id=rid,
        expected_stage_id=sid,
        expected_product_id=product_id,
        expected_registry_fingerprint=reg_fp,
        expected_configuration_fingerprint=cfg_fp,
        output_registry=output_registry,
        stage_registry=stage_registry,
        internal=False,
    )
    return marker


def _sha256_file_nofollow(path_abs: str) -> Tuple[bool, str, str]:
    """Read a regular non-symlink file and return (ok, sha256_or_empty, error_msg)."""
    if not os.path.lexists(path_abs):
        return False, "", f"missing file: {path_abs}"
    try:
        st = os.lstat(path_abs)
    except OSError as exc:
        return False, "", f"cannot stat file '{path_abs}': {exc}"
    if stat.S_ISLNK(st.st_mode):
        return False, "", f"unexpected symlink where regular file required: {path_abs}"
    if not stat.S_ISREG(st.st_mode):
        return False, "", f"not a regular file: {path_abs}"
    if st.st_size <= 0:
        return False, "", f"file is empty (0 bytes): {path_abs}"
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    h = hashlib.sha256()
    try:
        fd = os.open(path_abs, flags)
        try:
            while True:
                chunk = os.read(fd, 65536)
                if not chunk:
                    break
                h.update(chunk)
        finally:
            os.close(fd)
    except OSError as exc:
        return False, "", f"cannot read file '{path_abs}': {exc}"
    return True, h.hexdigest(), ""


def _check_empty_bins_directory_no_residuals(dir_abs: str, label: str) -> Tuple[bool, str]:
    """Verify dir_abs exists as a non-symlink directory and contains zero FASTA or residual files."""
    if not os.path.lexists(dir_abs):
        return False, f"{label} directory is missing: {dir_abs}"
    try:
        st = os.lstat(dir_abs)
    except OSError as exc:
        return False, f"cannot stat {label} directory '{dir_abs}': {exc}"
    if stat.S_ISLNK(st.st_mode) or not stat.S_ISDIR(st.st_mode):
        return False, f"{label} is not a real directory: {dir_abs}"
    entries = sorted(os.listdir(dir_abs))
    non_marker = [e for e in entries if e != EMPTY_RESULT_MARKER_FILENAME]
    if non_marker:
        return (
            False,
            f"{label} must contain zero output/residual members when empty marker is present, found: {non_marker}",
        )
    return True, ""


def load_and_validate_empty_result_marker_file(
    marker_path_abs: str,
    *,
    expected_run_id: Optional[str] = None,
    expected_stage_id: Optional[str] = None,
    expected_product_id: Optional[str] = None,
    expected_registry_fingerprint: Optional[str] = None,
    expected_configuration_fingerprint: Optional[str] = None,
    expected_publication_generation: Optional[str] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
) -> Tuple[bool, Optional[Dict[str, Any]], str, str]:
    """Load and validate an empty-result marker file on disk.

    Returns (ok, marker_dict_or_None, marker_sha256, error_message).
    """
    ok_sha, file_sha, err_msg = _sha256_file_nofollow(marker_path_abs)
    if not ok_sha:
        return False, None, "", err_msg
    try:
        with open(marker_path_abs, "r", encoding="utf-8") as fh:
            raw_text = fh.read()
        doc = json.loads(raw_text)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        return False, None, file_sha, f"malformed marker JSON at '{marker_path_abs}': {exc}"
    try:
        validate_empty_result_marker(
            doc,
            expected_run_id=expected_run_id,
            expected_stage_id=expected_stage_id,
            expected_product_id=expected_product_id,
            expected_registry_fingerprint=expected_registry_fingerprint,
            expected_configuration_fingerprint=expected_configuration_fingerprint,
            expected_publication_generation=expected_publication_generation,
            output_registry=output_registry,
            stage_registry=stage_registry,
            internal=False,
        )
    except (ExecutionPlanValidationError, ExecutionPlanInternalError) as exc:
        return False, None, file_sha, str(exc)
    return True, doc, file_sha, ""


def validate_vamb_empty_result(
    stage_root_abs: str,
    marker: Dict[str, Any],
    *,
    outdir_abs: Optional[str] = None,
) -> Tuple[bool, str]:
    """Validate on-disk scientific evidence for 05a_vamb_final_bins VALID_EMPTY."""
    try:
        validate_empty_result_marker(
            marker,
            expected_stage_id="05a_vamb",
            expected_product_id="05a_vamb_final_bins",
        )
    except (ExecutionPlanValidationError, ExecutionPlanInternalError) as exc:
        return False, str(exc)

    ev = marker["evidence"]
    abund_abs = os.path.join(stage_root_abs, "vamb_abundance.tsv")
    ok_sha, sha_val, msg = _sha256_file_nofollow(abund_abs)
    if not ok_sha:
        return False, f"VAMB abundance TSV invalid: {msg}"
    if sha_val != ev["abundance_tsv_sha256"]:
        return False, f"VAMB abundance TSV SHA-256 mismatch: {sha_val} != {ev['abundance_tsv_sha256']}"

    try:
        with open(abund_abs, "r", encoding="utf-8") as fh:
            lines = fh.read().splitlines()
    except OSError as exc:
        return False, f"Cannot read VAMB abundance TSV: {exc}"
    if len(lines) < 2:
        return False, "VAMB abundance TSV has no data rows"
    hdr = lines[0].rstrip("\r").split("\t")
    if len(hdr) < 2 or hdr[0] != "contigname":
        return False, "VAMB abundance TSV header must start with 'contigname' and have >=2 columns"
    sample_count = len(hdr) - 1
    if sample_count != ev["abundance_sample_count"]:
        return False, f"VAMB abundance sample count ({sample_count}) != evidence ({ev['abundance_sample_count']})"
    seen_contigs: Set[str] = set()
    data_rows = 0
    num_re = re.compile(r"\A[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?\Z")
    for idx, ln in enumerate(lines[1:], start=2):
        s = ln.rstrip("\r")
        if not s.strip():
            continue
        cols = s.split("\t")
        if len(cols) != len(hdr) or not cols[0] or cols[0] in seen_contigs:
            return False, f"VAMB abundance TSV malformed or duplicate row at line {idx}"
        seen_contigs.add(cols[0])
        for tok in cols[1:]:
            if not num_re.match(tok):
                return False, f"VAMB abundance TSV non-numeric value {tok!r} at line {idx}"
            fval = float(tok)
            if not math.isfinite(fval) or fval < 0.0:
                return False, f"VAMB abundance TSV negative/non-finite value at line {idx}"
        data_rows += 1
    if data_rows < 1 or data_rows != ev["abundance_contig_count"] or data_rows != marker["candidate_count"]:
        return (
            False,
            f"VAMB abundance contig count ({data_rows}) does not match marker candidate_count ({marker['candidate_count']})",
        )

    raw_bins_abs = os.path.join(stage_root_abs, "vamb_out", "bins")
    ok_raw, msg_raw = _check_empty_bins_directory_no_residuals(raw_bins_abs, "VAMB raw bins")
    if not ok_raw:
        return False, msg_raw
    final_bins_abs = os.path.join(stage_root_abs, "final_bins")
    ok_fin, msg_fin = _check_empty_bins_directory_no_residuals(final_bins_abs, "VAMB final_bins")
    if not ok_fin:
        return False, msg_fin
    return True, ""


def validate_metabinner_empty_result(
    stage_root_abs: str,
    marker: Dict[str, Any],
    *,
    outdir_abs: Optional[str] = None,
) -> Tuple[bool, str]:
    """Validate on-disk scientific evidence for 05b_metabinner_final_bins VALID_EMPTY."""
    try:
        validate_empty_result_marker(
            marker,
            expected_stage_id="05b_metabinner",
            expected_product_id="05b_metabinner_final_bins",
        )
    except (ExecutionPlanValidationError, ExecutionPlanInternalError) as exc:
        return False, str(exc)

    ev = marker["evidence"]
    mcl = ev["min_contig_len"]
    file_checks = [
        (f"assembly_{mcl}.fa", ev["filtered_assembly_sha256"], True),
        (f"assembly_{mcl}_kmer_4_f{mcl}.csv", ev["kmer_table_sha256"], False),
        ("synced_coverage.tsv", ev["synced_coverage_sha256"], False),
        ("synced_contigs.fa", ev["synced_contigs_sha256"], True),
        ("synced_kmer.csv", ev["synced_kmer_sha256"], False),
    ]
    for rel_name, exp_sha, is_fasta in file_checks:
        f_abs = os.path.join(stage_root_abs, rel_name)
        ok_sha, sha_val, msg = _sha256_file_nofollow(f_abs)
        if not ok_sha:
            return False, f"MetaBinner required component '{rel_name}' invalid: {msg}"
        if sha_val != exp_sha:
            return False, f"MetaBinner '{rel_name}' SHA-256 mismatch: {sha_val} != {exp_sha}"
        if is_fasta:
            ok_fa, _code, fa_msg = validate_bounded_fasta(f_abs)
            if not ok_fa:
                return False, f"MetaBinner '{rel_name}' failed FASTA validation: {fa_msg}"

    # Verify synchronized contig count across synced_contigs.fa, synced_coverage.tsv, synced_kmer.csv
    synced_fa_abs = os.path.join(stage_root_abs, "synced_contigs.fa")
    synced_cov_abs = os.path.join(stage_root_abs, "synced_coverage.tsv")
    synced_kmer_abs = os.path.join(stage_root_abs, "synced_kmer.csv")
    try:
        with open(synced_fa_abs, "r", encoding="utf-8") as fh:
            fa_headers = sum(1 for ln in fh if ln.startswith(">"))
        with open(synced_cov_abs, "r", encoding="utf-8") as fh:
            cov_lines = [ln for ln in fh.read().splitlines() if ln.strip()]
        with open(synced_kmer_abs, "r", encoding="utf-8") as fh:
            kmer_lines = [ln for ln in fh.read().splitlines() if ln.strip()]
    except OSError as exc:
        return False, f"Cannot read MetaBinner synchronized inputs: {exc}"

    cov_rows = max(0, len(cov_lines) - 1)
    kmer_rows = max(0, len(kmer_lines) - 1)
    if fa_headers < 1 or fa_headers != cov_rows or fa_headers != kmer_rows:
        return (
            False,
            f"MetaBinner synchronized counts do not reconcile: contigs={fa_headers}, coverage_rows={cov_rows}, kmer_rows={kmer_rows}",
        )
    if fa_headers != ev["synced_contig_count"] or fa_headers != marker["candidate_count"]:
        return (
            False,
            f"MetaBinner synced_contig_count ({fa_headers}) != marker candidate_count ({marker['candidate_count']})",
        )

    raw_bins_abs = os.path.join(stage_root_abs, "metabinner_out", "result_bins")
    ok_raw, msg_raw = _check_empty_bins_directory_no_residuals(raw_bins_abs, "MetaBinner result_bins")
    if not ok_raw:
        return False, msg_raw
    final_bins_abs = os.path.join(stage_root_abs, "final_bins")
    ok_fin, msg_fin = _check_empty_bins_directory_no_residuals(final_bins_abs, "MetaBinner final_bins")
    if not ok_fin:
        return False, msg_fin
    return True, ""


def validate_comebin_empty_result(
    stage_root_abs: str,
    marker: Dict[str, Any],
    *,
    outdir_abs: Optional[str] = None,
) -> Tuple[bool, str]:
    """Validate on-disk scientific evidence for 05c_comebin_final_bins VALID_EMPTY."""
    try:
        validate_empty_result_marker(
            marker,
            expected_stage_id="05c_comebin",
            expected_product_id="05c_comebin_final_bins",
        )
    except (ExecutionPlanValidationError, ExecutionPlanInternalError) as exc:
        return False, str(exc)

    res_dir_abs = os.path.join(stage_root_abs, "comebin_res")
    if not os.path.lexists(res_dir_abs) or os.path.islink(res_dir_abs) or not os.path.isdir(res_dir_abs):
        return False, f"COMEBin completion directory missing or invalid: {res_dir_abs}"
    raw_bins_abs = os.path.join(res_dir_abs, "comebin_res_bins")
    ok_raw, msg_raw = _check_empty_bins_directory_no_residuals(raw_bins_abs, "COMEBin comebin_res_bins")
    if not ok_raw:
        return False, msg_raw
    final_bins_abs = os.path.join(stage_root_abs, "final_bins")
    ok_fin, msg_fin = _check_empty_bins_directory_no_residuals(final_bins_abs, "COMEBin final_bins")
    if not ok_fin:
        return False, msg_fin
    return True, ""


def validate_refinement_empty_result(
    stage_root_abs: str,
    marker: Dict[str, Any],
    *,
    outdir_abs: Optional[str] = None,
) -> Tuple[bool, str]:
    """Validate on-disk scientific evidence for 06_refinement_refined_bins (VALID_EMPTY or NOT_APPLICABLE)."""
    try:
        validate_empty_result_marker(
            marker,
            expected_stage_id="06_refinement",
            expected_product_id="06_refinement_refined_bins",
        )
    except (ExecutionPlanValidationError, ExecutionPlanInternalError) as exc:
        return False, str(exc)

    ev = marker["evidence"]
    outcome = marker["outcome"]
    if outcome == "VALID_EMPTY":
        comp_t = ev["completeness_threshold"]
        cont_t = ev["contamination_threshold"]
        bins_sub = f"metawrap_{comp_t}_{cont_t}_bins"
        stats_sub = f"{bins_sub}.stats"
        bins_abs = os.path.join(stage_root_abs, bins_sub)
        ok_bins, msg_bins = _check_empty_bins_directory_no_residuals(bins_abs, "Refinement refined_bins")
        if not ok_bins:
            return False, msg_bins
        stats_abs = os.path.join(stage_root_abs, stats_sub)
        ok_sha, sha_val, msg_sha = _sha256_file_nofollow(stats_abs)
        if not ok_sha:
            return False, f"Refinement completion stats missing or invalid: {msg_sha}"
        if sha_val != ev["stats_sha256"]:
            return False, f"Refinement stats SHA-256 mismatch: {sha_val} != {ev['stats_sha256']}"
        try:
            with open(stats_abs, "r", encoding="utf-8") as fh:
                s_lines = [ln for ln in fh.read().splitlines() if ln.strip()]
        except OSError as exc:
            return False, f"Cannot read refinement stats file: {exc}"
        if not s_lines or not s_lines[0].startswith("bin\t"):
            return False, "Refinement stats file missing canonical 'bin\\t...' header"
        if len(s_lines) > 1:
            return False, f"Refinement stats file claims {len(s_lines) - 1} retained bins, contradicting VALID_EMPTY"
        return True, ""

    # NOT_APPLICABLE (NO_UPSTREAM_BINS)
    # Verify no refined bins or partial FASTAs exist in stage_root_abs
    for dirpath, dirnames, filenames in os.walk(stage_root_abs, topdown=True, followlinks=False):
        for fn in filenames:
            if dirpath == stage_root_abs and fn == EMPTY_RESULT_MARKER_FILENAME:
                continue
            return False, f"Refinement NOT_APPLICABLE directory contains unexpected file '{fn}'"
    if outdir_abs is not None:
        up_markers = ev.get("upstream_empty_markers", {})
        for b_sid, b_info in up_markers.items():
            m_abs = os.path.join(outdir_abs, b_info["marker_path"])
            if os.path.lexists(m_abs):
                ok_up, up_doc, up_sha, up_err = load_and_validate_empty_result_marker_file(
                    m_abs, expected_stage_id=b_sid
                )
                if not ok_up or up_doc is None:
                    return False, f"Upstream binner '{b_sid}' empty marker invalid: {up_err}"
                if up_sha != b_info["marker_sha256"] or up_doc["outcome"] != "VALID_EMPTY":
                    return False, f"Upstream binner '{b_sid}' marker fingerprint or outcome mismatch"
    return True, ""


def validate_filter_mags_empty_result(
    stage_root_abs: str,
    marker: Dict[str, Any],
    *,
    outdir_abs: Optional[str] = None,
) -> Tuple[bool, str]:
    """Validate on-disk scientific evidence for 09_filter_mags_retained_fastas VALID_EMPTY."""
    try:
        validate_empty_result_marker(
            marker,
            expected_stage_id="09_filter_mags",
            expected_product_id="09_filter_mags_retained_fastas",
        )
    except (ExecutionPlanValidationError, ExecutionPlanInternalError) as exc:
        return False, str(exc)

    ev = marker["evidence"]
    # 1. Verify zero .fa / .fasta / .fna or unexpected files exist in 09_mags
    allowed_entries = {EMPTY_RESULT_MARKER_FILENAME, "mag_filter_manifest.tsv"}
    for entry_name in sorted(os.listdir(stage_root_abs)):
        if entry_name not in allowed_entries:
            return (
                False,
                f"09_mags VALID_EMPTY cannot coexist with member or residual file '{entry_name}'",
            )

    # 2. Verify mag_filter_manifest.tsv exists, matches SHA-256, and reconciles all candidate rows
    manifest_abs = os.path.join(stage_root_abs, "mag_filter_manifest.tsv")
    ok_sha, sha_val, msg_sha = _sha256_file_nofollow(manifest_abs)
    if not ok_sha:
        return False, f"MAG filter manifest missing or invalid: {msg_sha}"
    if sha_val != ev["manifest_sha256"]:
        return False, f"MAG filter manifest SHA-256 mismatch: {sha_val} != {ev['manifest_sha256']}"

    expected_header = [
        "mag_id",
        "completeness",
        "contamination",
        "min_completeness",
        "max_contamination",
        "retained",
        "reason",
        "source_path",
        "output_path",
    ]
    min_comp = float(ev["min_completeness"])
    max_cont = float(ev["max_contamination"])
    try:
        with open(manifest_abs, "r", newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            if reader.fieldnames is None or [c.strip() for c in reader.fieldnames] != expected_header:
                return False, f"MAG filter manifest header mismatch: {reader.fieldnames!r}"
            seen_mags: Set[str] = set()
            observed_reasons: Dict[str, int] = {}
            total_rows = 0
            for idx, row in enumerate(reader, start=2):
                if None in row or any(v is None for v in row.values()):
                    return False, f"MAG filter manifest malformed row at line {idx}"
                mid = row["mag_id"].strip()
                if not mid or mid in seen_mags:
                    return False, f"MAG filter manifest empty or duplicate mag_id at line {idx}"
                seen_mags.add(mid)
                try:
                    comp_val = float(row["completeness"].strip())
                    cont_val = float(row["contamination"].strip())
                except ValueError:
                    return False, f"MAG filter manifest non-numeric score at line {idx}"
                if not (0.0 <= comp_val <= 100.0) or not (0.0 <= cont_val <= 100.0):
                    return False, f"MAG filter manifest score out of [0, 100] at line {idx}"
                ret_str = row["retained"].strip()
                if ret_str != "false":
                    return (
                        False,
                        f"MAG filter manifest row {idx} has retained={ret_str!r} (expected 'false' for VALID_EMPTY)",
                    )
                if row["output_path"].strip() != "":
                    return (
                        False,
                        f"MAG filter manifest row {idx} has non-empty output_path for unretained MAG",
                    )
                rsn = row["reason"].strip()
                if not rsn or rsn == "passed":
                    return False, f"MAG filter manifest row {idx} has invalid rejection reason {rsn!r}"
                # Verify thresholds actually exclude this candidate
                if comp_val >= min_comp and cont_val <= max_cont:
                    return (
                        False,
                        f"MAG filter manifest row {idx} ({mid}) satisfies thresholds "
                        f"(comp={comp_val}>={min_comp}, cont={cont_val}<={max_cont}) but was marked retained=false",
                    )
                observed_reasons[rsn] = observed_reasons.get(rsn, 0) + 1
                total_rows += 1
    except (OSError, csv.Error) as exc:
        return False, f"MAG filter manifest read error: {exc}"

    if total_rows < 1 or total_rows != marker["candidate_count"] or total_rows != marker["rejected_count"]:
        return (
            False,
            f"MAG filter manifest row count ({total_rows}) does not match marker candidate_count ({marker['candidate_count']})",
        )
    if observed_reasons != ev["rejected_reasons_summary"]:
        return (
            False,
            f"MAG filter manifest rejected reasons {observed_reasons} != marker evidence {ev['rejected_reasons_summary']}",
        )

    # 3. If outdir_abs is available and 08_checkm2/quality_report.tsv exists, cross-check CheckM2 report
    if outdir_abs is not None:
        ckm_abs = os.path.join(outdir_abs, ev["checkm2_report_path"])
        if os.path.lexists(ckm_abs):
            ok_ckm, ckm_sha, ckm_msg = _sha256_file_nofollow(ckm_abs)
            if not ok_ckm:
                return False, f"CheckM2 quality_report.tsv invalid: {ckm_msg}"
            if ckm_sha != ev["checkm2_report_sha256"]:
                return False, f"CheckM2 quality_report.tsv SHA-256 mismatch: {ckm_sha} != {ev['checkm2_report_sha256']}"
    return True, ""


def validate_not_applicable_empty_result(
    stage_root_abs: str,
    marker: Dict[str, Any],
    *,
    outdir_abs: Optional[str] = None,
) -> Tuple[bool, str]:
    """Validate on-disk evidence for a stage skipped as NOT_APPLICABLE."""
    try:
        validate_empty_result_marker(marker)
    except (ExecutionPlanValidationError, ExecutionPlanInternalError) as exc:
        return False, str(exc)

    if marker["outcome"] != "NOT_APPLICABLE":
        return False, f"Expected outcome 'NOT_APPLICABLE', got {marker['outcome']!r}"

    # Verify zero output files or malformed residuals exist inside stage_root_abs
    for dirpath, _dirnames, filenames in os.walk(stage_root_abs, topdown=True, followlinks=False):
        for fn in filenames:
            if dirpath == stage_root_abs and fn == EMPTY_RESULT_MARKER_FILENAME:
                continue
            return (
                False,
                f"NOT_APPLICABLE stage directory '{stage_root_abs}' cannot contain product/residual file '{fn}'",
            )

    if outdir_abs is not None and marker["stage_id"] != "06_refinement":
        ev = marker["evidence"]
        up_mpath = ev.get("upstream_marker_path")
        if isinstance(up_mpath, str):
            up_abs = os.path.join(outdir_abs, up_mpath)
            if os.path.lexists(up_abs):
                ok_up, up_doc, up_sha, up_err = load_and_validate_empty_result_marker_file(
                    up_abs, expected_stage_id=ev.get("upstream_stage_id")
                )
                if not ok_up or up_doc is None:
                    return False, f"Upstream marker '{up_mpath}' failed validation: {up_err}"
                if up_sha != ev.get("upstream_marker_sha256"):
                    return False, f"Upstream marker '{up_mpath}' SHA-256 mismatch"
                if up_doc["outcome"] != ev.get("upstream_outcome") or up_doc["reason_code"] != ev.get(
                    "upstream_reason_code"
                ):
                    return False, f"Upstream marker '{up_mpath}' outcome/reason mismatch"
    return True, ""


def validate_stage_empty_result_on_disk(
    stage_id: str,
    stage_root_abs: str,
    marker: Dict[str, Any],
    *,
    outdir_abs: Optional[str] = None,
) -> Tuple[bool, str]:
    """Dispatch stage-specific on-disk scientific evidence validation for an empty or not-applicable marker."""
    sid = validate_publication_stage_id(stage_id, allow_alias=True, internal=False)
    if marker.get("stage_id") != sid:
        return False, f"Marker stage_id {marker.get('stage_id')!r} != {sid!r}"
    if marker.get("outcome") == "NOT_APPLICABLE" and sid != "06_refinement":
        return validate_not_applicable_empty_result(stage_root_abs, marker, outdir_abs=outdir_abs)
    if sid == "05a_vamb":
        return validate_vamb_empty_result(stage_root_abs, marker, outdir_abs=outdir_abs)
    if sid == "05b_metabinner":
        return validate_metabinner_empty_result(stage_root_abs, marker, outdir_abs=outdir_abs)
    if sid == "05c_comebin":
        return validate_comebin_empty_result(stage_root_abs, marker, outdir_abs=outdir_abs)
    if sid == "06_refinement":
        return validate_refinement_empty_result(stage_root_abs, marker, outdir_abs=outdir_abs)
    if sid == "09_filter_mags":
        return validate_filter_mags_empty_result(stage_root_abs, marker, outdir_abs=outdir_abs)
    return False, f"Stage '{sid}' does not support empty-result markers with outcome {marker.get('outcome')!r}"


def propagate_empty_result_applicability(
    upstream_outcomes: Dict[str, str],
    *,
    selected_binners: Optional[Sequence[str]] = None,
    bins_source_resolved: str = "refined",
    refinement_enabled: bool = True,
    reassembly_enabled: bool = True,
    checkm2_enabled: bool = True,
    mag_filtering_enabled: bool = True,
    gtdbtk_enabled: bool = True,
    coverm_enabled: bool = True,
    taxonomy_enabled: bool = True,
    mag_summary_enabled: bool = True,
    run_overview_enabled: bool = True,
    reusable_stages: Optional[Set[str]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
) -> Dict[str, Dict[str, Any]]:
    """Deterministically propagate empty-result and not-applicable outcomes along the F-08 stage graph.

    Never infers applicability from stage numbering; uses only F-08 graph dependencies
    and declared F-09A/F-09D policies. Preserves independent branches (03_kraken2, 12a_taxonomy_summary).
    """
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY
    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY
    validate_output_registry(output_registry, stage_registry=stage_registry)

    if selected_binners is None:
        sel_binner_stages = ["05a_vamb", "05b_metabinner", "05c_comebin"]
    else:
        bmap = {
            "vamb": "05a_vamb",
            "05a_vamb": "05a_vamb",
            "metabinner": "05b_metabinner",
            "05b_metabinner": "05b_metabinner",
            "comebin": "05c_comebin",
            "05c_comebin": "05c_comebin",
        }
        sel_binner_stages = []
        for b in selected_binners:
            if b not in bmap:
                fail_validation(f"Unknown binner {b!r} in selected_binners")
            if bmap[b] not in sel_binner_stages:
                sel_binner_stages.append(bmap[b])
        if not sel_binner_stages:
            fail_validation("selected_binners cannot be empty")

    reusable = set(reusable_stages or set())
    stage_by_id = {s["stage_id"]: s for s in stage_registry}
    for k, v in upstream_outcomes.items():
        if k not in stage_by_id:
            fail_validation(f"Unknown stage_id {k!r} in upstream_outcomes")
        validate_empty_result_outcome(v, internal=False)

    def _act_or_reuse(sid: str) -> str:
        return "REUSE" if sid in reusable else "RUN"

    result: Dict[str, Dict[str, Any]] = {}

    # 1. Early read/assembly/taxonomy/mapping branches (independent of binning/MAG empty outcomes)
    for early_sid in ("01_fastp", "03_kraken2", "02_megahit", "04_mapping", "12a_taxonomy_summary"):
        if early_sid in ("03_kraken2", "12a_taxonomy_summary") and not taxonomy_enabled:
            result[early_sid] = {
                "stage_id": early_sid,
                "planning_classification": "NOT_APPLICABLE",
                "outcome": "NOT_APPLICABLE",
                "reason_code": "STAGE_NOT_APPLICABLE",
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
            continue
        obs = upstream_outcomes.get(early_sid, "NONEMPTY_SUCCESS")
        if obs in FAILURE_EMPTY_OUTCOMES:
            result[early_sid] = {
                "stage_id": early_sid,
                "planning_classification": "BLOCKED",
                "outcome": obs,
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
        else:
            result[early_sid] = {
                "stage_id": early_sid,
                "planning_classification": _act_or_reuse(early_sid),
                "outcome": "NONEMPTY_SUCCESS",
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": True,
            }

    # Propagate any blockage in 01_fastp / 02_megahit / 04_mapping / 03_kraken2 along F-08 edges
    if result["03_kraken2"]["planning_classification"] == "BLOCKED":
        result["12a_taxonomy_summary"] = {
            "stage_id": "12a_taxonomy_summary",
            "planning_classification": "BLOCKED",
            "outcome": "INVALID_EMPTY",
            "reason_code": None,
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": False,
        }

    # 2. Binner stages (05a_vamb, 05b_metabinner, 05c_comebin)
    binner_reason_map = {
        "05a_vamb": "NO_VAMB_BIN_SELECTED",
        "05b_metabinner": "NO_METABINNER_BIN_SELECTED",
        "05c_comebin": "NO_COMEBIN_BIN_SELECTED",
    }
    binner_blocked = any(
        result[dep]["planning_classification"] == "BLOCKED" for dep in ("02_megahit", "04_mapping")
    )
    for b_sid in ("05a_vamb", "05b_metabinner", "05c_comebin"):
        if b_sid not in sel_binner_stages:
            result[b_sid] = {
                "stage_id": b_sid,
                "planning_classification": "NOT_APPLICABLE",
                "outcome": "NOT_APPLICABLE",
                "reason_code": "STAGE_NOT_APPLICABLE",
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
            continue
        if binner_blocked:
            result[b_sid] = {
                "stage_id": b_sid,
                "planning_classification": "BLOCKED",
                "outcome": "INVALID_EMPTY",
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
            continue
        b_out = upstream_outcomes.get(b_sid, "NONEMPTY_SUCCESS")
        if b_out in FAILURE_EMPTY_OUTCOMES or b_out == "NOT_APPLICABLE":
            result[b_sid] = {
                "stage_id": b_sid,
                "planning_classification": "BLOCKED",
                "outcome": b_out if b_out in FAILURE_EMPTY_OUTCOMES else "INVALID_EMPTY",
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
        elif b_out == "VALID_EMPTY":
            result[b_sid] = {
                "stage_id": b_sid,
                "planning_classification": _act_or_reuse(b_sid),
                "outcome": "VALID_EMPTY",
                "reason_code": binner_reason_map[b_sid],
                "marker_required": True,
                "marker_rel_path": resolve_stage_empty_marker_rel_path(b_sid),
                "checkpoint_eligible": True,
            }
        else:
            result[b_sid] = {
                "stage_id": b_sid,
                "planning_classification": _act_or_reuse(b_sid),
                "outcome": "NONEMPTY_SUCCESS",
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": True,
            }

    any_sel_binner_blocked = any(
        result[b]["planning_classification"] == "BLOCKED" for b in sel_binner_stages
    )
    all_sel_binners_valid_empty = not any_sel_binner_blocked and all(
        result[b]["outcome"] == "VALID_EMPTY" for b in sel_binner_stages
    )

    # 3. 06_refinement
    if not refinement_enabled:
        result["06_refinement"] = {
            "stage_id": "06_refinement",
            "planning_classification": "NOT_APPLICABLE",
            "outcome": "NOT_APPLICABLE",
            "reason_code": "STAGE_NOT_APPLICABLE",
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": False,
        }
    elif any_sel_binner_blocked:
        result["06_refinement"] = {
            "stage_id": "06_refinement",
            "planning_classification": "BLOCKED",
            "outcome": "INVALID_EMPTY",
            "reason_code": None,
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": False,
        }
    elif all_sel_binners_valid_empty:
        result["06_refinement"] = {
            "stage_id": "06_refinement",
            "planning_classification": "NOT_APPLICABLE",
            "outcome": "NOT_APPLICABLE",
            "reason_code": "NO_UPSTREAM_BINS",
            "marker_required": True,
            "marker_rel_path": resolve_stage_empty_marker_rel_path("06_refinement"),
            "checkpoint_eligible": True,
        }
    else:
        ref_out = upstream_outcomes.get("06_refinement", "NONEMPTY_SUCCESS")
        if ref_out in FAILURE_EMPTY_OUTCOMES or ref_out == "NOT_APPLICABLE":
            result["06_refinement"] = {
                "stage_id": "06_refinement",
                "planning_classification": "BLOCKED",
                "outcome": ref_out if ref_out in FAILURE_EMPTY_OUTCOMES else "INVALID_EMPTY",
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
        elif ref_out == "VALID_EMPTY":
            result["06_refinement"] = {
                "stage_id": "06_refinement",
                "planning_classification": _act_or_reuse("06_refinement"),
                "outcome": "VALID_EMPTY",
                "reason_code": "NO_REFINED_BIN_SELECTED",
                "marker_required": True,
                "marker_rel_path": resolve_stage_empty_marker_rel_path("06_refinement"),
                "checkpoint_eligible": True,
            }
        else:
            result["06_refinement"] = {
                "stage_id": "06_refinement",
                "planning_classification": _act_or_reuse("06_refinement"),
                "outcome": "NONEMPTY_SUCCESS",
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": True,
            }

    # Determine upstream bins source status for 07_reassembly / 08_checkm2
    bins_src_Map = {
        "vamb": "05a_vamb",
        "05a_vamb": "05a_vamb",
        "metabinner": "05b_metabinner",
        "05b_metabinner": "05b_metabinner",
        "comebin": "05c_comebin",
        "05c_comebin": "05c_comebin",
        "refined": "06_refinement",
        "06_refinement": "06_refinement",
    }
    if refinement_enabled and bins_source_resolved in {"refined", "auto"}:
        bins_provider_sid = "06_refinement"
    elif bins_source_resolved in bins_src_Map:
        bins_provider_sid = bins_src_Map[bins_source_resolved]
    else:
        bins_provider_sid = sel_binner_stages[0]

    provider_info = result[bins_provider_sid]
    provider_blocked = provider_info["planning_classification"] == "BLOCKED"
    provider_empty = provider_info["outcome"] in {"VALID_EMPTY", "NOT_APPLICABLE"}
    empty_bins_reason = (
        "NO_UPSTREAM_BINS"
        if provider_info["reason_code"] == "NO_UPSTREAM_BINS" or all_sel_binners_valid_empty
        else "UPSTREAM_VALID_EMPTY"
    )

    # 4. 07_reassembly & 08_checkm2
    for qc_sid, is_enabled in (("07_reassembly", reassembly_enabled), ("08_checkm2", checkm2_enabled)):
        if not is_enabled:
            result[qc_sid] = {
                "stage_id": qc_sid,
                "planning_classification": "NOT_APPLICABLE",
                "outcome": "NOT_APPLICABLE",
                "reason_code": "STAGE_NOT_APPLICABLE",
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
        elif provider_blocked:
            result[qc_sid] = {
                "stage_id": qc_sid,
                "planning_classification": "BLOCKED",
                "outcome": "INVALID_EMPTY",
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
        elif provider_empty:
            result[qc_sid] = {
                "stage_id": qc_sid,
                "planning_classification": "NOT_APPLICABLE",
                "outcome": "NOT_APPLICABLE",
                "reason_code": empty_bins_reason,
                "marker_required": True,
                "marker_rel_path": resolve_stage_empty_marker_rel_path(qc_sid),
                "checkpoint_eligible": True,
            }
        else:
            obs_qc = upstream_outcomes.get(qc_sid, "NONEMPTY_SUCCESS")
            if obs_qc != "NONEMPTY_SUCCESS":
                result[qc_sid] = {
                    "stage_id": qc_sid,
                    "planning_classification": "BLOCKED",
                    "outcome": obs_qc if obs_qc in FAILURE_EMPTY_OUTCOMES else "INVALID_EMPTY",
                    "reason_code": None,
                    "marker_required": False,
                    "marker_rel_path": None,
                    "checkpoint_eligible": False,
                }
            else:
                result[qc_sid] = {
                    "stage_id": qc_sid,
                    "planning_classification": _act_or_reuse(qc_sid),
                    "outcome": "NONEMPTY_SUCCESS",
                    "reason_code": None,
                    "marker_required": False,
                    "marker_rel_path": None,
                    "checkpoint_eligible": True,
                }
                if qc_sid == "07_reassembly" and result[qc_sid]["planning_classification"] == "BLOCKED":
                    provider_blocked = True

    # 5. 09_filter_mags
    ckm_info = result["08_checkm2"]
    if not mag_filtering_enabled:
        result["09_filter_mags"] = {
            "stage_id": "09_filter_mags",
            "planning_classification": "NOT_APPLICABLE",
            "outcome": "NOT_APPLICABLE",
            "reason_code": "STAGE_NOT_APPLICABLE",
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": False,
        }
    elif ckm_info["planning_classification"] == "BLOCKED":
        result["09_filter_mags"] = {
            "stage_id": "09_filter_mags",
            "planning_classification": "BLOCKED",
            "outcome": "INVALID_EMPTY",
            "reason_code": None,
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": False,
        }
    elif ckm_info["outcome"] == "NOT_APPLICABLE":
        result["09_filter_mags"] = {
            "stage_id": "09_filter_mags",
            "planning_classification": "NOT_APPLICABLE",
            "outcome": "NOT_APPLICABLE",
            "reason_code": empty_bins_reason,
            "marker_required": True,
            "marker_rel_path": resolve_stage_empty_marker_rel_path("09_filter_mags"),
            "checkpoint_eligible": True,
        }
    else:
        filt_out = upstream_outcomes.get("09_filter_mags", "NONEMPTY_SUCCESS")
        if filt_out in FAILURE_EMPTY_OUTCOMES or filt_out == "NOT_APPLICABLE":
            result["09_filter_mags"] = {
                "stage_id": "09_filter_mags",
                "planning_classification": "BLOCKED",
                "outcome": filt_out if filt_out in FAILURE_EMPTY_OUTCOMES else "INVALID_EMPTY",
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
        elif filt_out == "VALID_EMPTY":
            result["09_filter_mags"] = {
                "stage_id": "09_filter_mags",
                "planning_classification": _act_or_reuse("09_filter_mags"),
                "outcome": "VALID_EMPTY",
                "reason_code": "NO_MAG_PASSED_FILTERS",
                "marker_required": True,
                "marker_rel_path": resolve_stage_empty_marker_rel_path("09_filter_mags"),
                "checkpoint_eligible": True,
            }
        else:
            result["09_filter_mags"] = {
                "stage_id": "09_filter_mags",
                "planning_classification": _act_or_reuse("09_filter_mags"),
                "outcome": "NONEMPTY_SUCCESS",
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": True,
            }

    # 6. 10_gtdbtk and 11_coverm
    filt_info = result["09_filter_mags"]
    for down_sid, is_enabled in (("10_gtdbtk", gtdbtk_enabled), ("11_coverm", coverm_enabled)):
        if not is_enabled:
            result[down_sid] = {
                "stage_id": down_sid,
                "planning_classification": "NOT_APPLICABLE",
                "outcome": "NOT_APPLICABLE",
                "reason_code": "STAGE_NOT_APPLICABLE",
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
        elif filt_info["planning_classification"] == "BLOCKED":
            result[down_sid] = {
                "stage_id": down_sid,
                "planning_classification": "BLOCKED",
                "outcome": "INVALID_EMPTY",
                "reason_code": None,
                "marker_required": False,
                "marker_rel_path": None,
                "checkpoint_eligible": False,
            }
        elif filt_info["outcome"] == "VALID_EMPTY":
            result[down_sid] = {
                "stage_id": down_sid,
                "planning_classification": "NOT_APPLICABLE",
                "outcome": "NOT_APPLICABLE",
                "reason_code": "NO_RETAINED_MAGS",
                "marker_required": True,
                "marker_rel_path": resolve_stage_empty_marker_rel_path(down_sid),
                "checkpoint_eligible": True,
            }
        elif filt_info["outcome"] == "NOT_APPLICABLE":
            result[down_sid] = {
                "stage_id": down_sid,
                "planning_classification": "NOT_APPLICABLE",
                "outcome": "NOT_APPLICABLE",
                "reason_code": empty_bins_reason,
                "marker_required": True,
                "marker_rel_path": resolve_stage_empty_marker_rel_path(down_sid),
                "checkpoint_eligible": True,
            }
        else:
            obs_d = upstream_outcomes.get(down_sid, "NONEMPTY_SUCCESS")
            if obs_d != "NONEMPTY_SUCCESS":
                result[down_sid] = {
                    "stage_id": down_sid,
                    "planning_classification": "BLOCKED",
                    "outcome": obs_d if obs_d in FAILURE_EMPTY_OUTCOMES else "INVALID_EMPTY",
                    "reason_code": None,
                    "marker_required": False,
                    "marker_rel_path": None,
                    "checkpoint_eligible": False,
                }
            else:
                result[down_sid] = {
                    "stage_id": down_sid,
                    "planning_classification": _act_or_reuse(down_sid),
                    "outcome": "NONEMPTY_SUCCESS",
                    "reason_code": None,
                    "marker_required": False,
                    "marker_rel_path": None,
                    "checkpoint_eligible": True,
                }

    # 7. 12b_mag_summary:
    # - When upstream bins were empty (08_checkm2 & 09_filter_mags NOT_APPLICABLE): NOT_APPLICABLE (reason=empty_bins_reason)
    # - When 09_filter_mags executed VALID_EMPTY (NO_MAG_PASSED_FILTERS): RUN (summarizes CheckM2 & filter manifest excluded rows!)
    if not mag_summary_enabled:
        result["12b_mag_summary"] = {
            "stage_id": "12b_mag_summary",
            "planning_classification": "NOT_APPLICABLE",
            "outcome": "NOT_APPLICABLE",
            "reason_code": "STAGE_NOT_APPLICABLE",
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": False,
        }
    elif any(
        result[s]["planning_classification"] == "BLOCKED"
        for s in ("08_checkm2", "09_filter_mags", "10_gtdbtk", "11_coverm")
    ):
        result["12b_mag_summary"] = {
            "stage_id": "12b_mag_summary",
            "planning_classification": "BLOCKED",
            "outcome": "INVALID_EMPTY",
            "reason_code": None,
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": False,
        }
    elif ckm_info["outcome"] == "NOT_APPLICABLE" and filt_info["outcome"] == "NOT_APPLICABLE":
        result["12b_mag_summary"] = {
            "stage_id": "12b_mag_summary",
            "planning_classification": "NOT_APPLICABLE",
            "outcome": "NOT_APPLICABLE",
            "reason_code": empty_bins_reason,
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": False,
        }
    else:
        result["12b_mag_summary"] = {
            "stage_id": "12b_mag_summary",
            "planning_classification": _act_or_reuse("12b_mag_summary"),
            "outcome": "NONEMPTY_SUCCESS",
            "reason_code": None,
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": True,
            "zero_retained_mags": filt_info["outcome"] == "VALID_EMPTY",
        }

    # 8. 12c_run_overview: always RUN (unless an upstream dependency is BLOCKED), recording zero-MAG status
    if not run_overview_enabled:
        result["12c_run_overview"] = {
            "stage_id": "12c_run_overview",
            "planning_classification": "NOT_APPLICABLE",
            "outcome": "NOT_APPLICABLE",
            "reason_code": "STAGE_NOT_APPLICABLE",
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": False,
        }
    elif any(
        result[s]["planning_classification"] == "BLOCKED"
        for s in ("12a_taxonomy_summary", "12b_mag_summary")
    ):
        result["12c_run_overview"] = {
            "stage_id": "12c_run_overview",
            "planning_classification": "BLOCKED",
            "outcome": "INVALID_EMPTY",
            "reason_code": None,
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": False,
        }
    else:
        zero_mag_status = filt_info["outcome"] in {"VALID_EMPTY", "NOT_APPLICABLE"}
        result["12c_run_overview"] = {
            "stage_id": "12c_run_overview",
            "planning_classification": _act_or_reuse("12c_run_overview"),
            "outcome": "NONEMPTY_SUCCESS",
            "reason_code": None,
            "marker_required": False,
            "marker_rel_path": None,
            "checkpoint_eligible": True,
            "zero_mag_status": zero_mag_status,
        }

    return result


def inspect_empty_result_policy(
    stage_id: str,
    *,
    outdir: Optional[str] = None,
    run_id: Optional[str] = None,
    upstream_outcomes: Optional[Dict[str, str]] = None,
    template_values: Optional[Dict[str, str]] = None,
    output_registry: Optional[List[Dict[str, Any]]] = None,
    stage_registry: Optional[List[Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Read-only F-09D policy and on-disk empty-result inspection for a stage.

    Guarantees writes_performed=False: never creates markers, checkpoints, outputs, locks, or bytecode.
    """
    if output_registry is None:
        output_registry = AUTHORITATIVE_OUTPUT_REGISTRY
    if stage_registry is None:
        stage_registry = AUTHORITATIVE_STAGE_REGISTRY

    validate_output_registry(output_registry, stage_registry=stage_registry)
    sid = validate_publication_stage_id(
        stage_id, stage_registry=stage_registry, allow_alias=True, internal=False
    )
    if run_id is not None:
        validate_run_id(run_id, internal=False)

    stage_prods = [p for p in output_registry if p["stage_id"] == sid and p["ownership"] == "pipeline-owned"]
    marker_prods = [p for p in stage_prods if p["empty_policy"] == "valid-empty-with-marker"]
    final_prods = [p for p in stage_prods if p["publication_class"] == "final"]
    primary_prod = marker_prods[0] if marker_prods else (final_prods[0] if final_prods else stage_prods[0])
    pid = primary_prod["product_id"]
    policy_id = get_canonical_policy_id(pid)

    marker_rel = resolve_stage_empty_marker_rel_path(sid)
    stage_outcome = "NONEMPTY_SUCCESS"
    reason_code: Optional[str] = None
    marker_required = bool(primary_prod.get("empty_marker_required", False))
    marker_validity = "not-required"
    candidate_count = 0
    member_count = 0
    rejected_count = 0
    checkpoint_eligibility = True

    if outdir is not None:
        outdir_str = os.fspath(outdir)
        if not isinstance(outdir_str, str) or not outdir_str.strip() or _has_forbidden_path_chars(outdir_str):
            fail_validation(f"Invalid outdir {outdir_str!r}")
        outdir_abs = os.path.normpath(os.path.abspath(outdir_str))
        stage_root_rel = _STAGE_OUTPUT_ROOTS.get(sid, sid)
        stage_root_abs = os.path.join(outdir_abs, stage_root_rel)
        marker_abs = os.path.join(outdir_abs, marker_rel) if marker_rel else None

        # Count primary members on disk if directory exists
        p_rel = render_output_path(
            primary_prod,
            template_values or {"min_contig_len": "1000", "completeness": "50", "contamination": "10"},
            allow_unresolved=True,
        )
        if primary_prod["path_expression"] == "glob":
            parent_abs = os.path.join(outdir_abs, os.path.dirname(p_rel))
            pat = os.path.basename(p_rel)
            if os.path.isdir(parent_abs) and not os.path.islink(parent_abs):
                member_count = sum(
                    1
                    for fn in os.listdir(parent_abs)
                    if fn != EMPTY_RESULT_MARKER_FILENAME and fnmatch.fnmatchcase(fn, pat)
                )
        elif primary_prod["path_kind"] == "directory":
            target_dir = os.path.join(outdir_abs, p_rel)
            if os.path.isdir(target_dir) and not os.path.islink(target_dir):
                member_count = sum(
                    1
                    for fn in os.listdir(target_dir)
                    if not fn.startswith(".") and fn.endswith((".fa", ".fasta", ".fna"))
                )
        elif primary_prod["path_kind"] == "file":
            target_file = os.path.join(outdir_abs, p_rel)
            if os.path.isfile(target_file) and not os.path.islink(target_file) and os.path.getsize(target_file) > 0:
                member_count = 1

        has_marker = bool(marker_abs and os.path.lexists(marker_abs))
        if has_marker and marker_abs is not None:
            ok_m, m_doc, _m_sha, _m_err = load_and_validate_empty_result_marker_file(
                marker_abs,
                expected_run_id=run_id,
                expected_stage_id=sid,
                output_registry=output_registry,
                stage_registry=stage_registry,
            )
            if ok_m and m_doc is not None:
                if member_count > 0:
                    # Marker and nonempty output members cannot coexist!
                    stage_outcome = "VALIDATION_FAILURE"
                    reason_code = m_doc.get("reason_code")
                    marker_required = True
                    marker_validity = "invalid"
                    candidate_count = int(m_doc.get("candidate_count", 0))
                    rejected_count = int(m_doc.get("rejected_count", 0))
                    checkpoint_eligibility = False
                else:
                    ok_disk, _disk_err = validate_stage_empty_result_on_disk(
                        sid, stage_root_abs, m_doc, outdir_abs=outdir_abs
                    )
                    if ok_disk:
                        stage_outcome = m_doc["outcome"]
                        reason_code = m_doc["reason_code"]
                        marker_required = True
                        marker_validity = "valid"
                        candidate_count = m_doc["candidate_count"]
                        member_count = 0
                        rejected_count = m_doc["rejected_count"]
                        checkpoint_eligibility = True
                    else:
                        stage_outcome = "INVALID_EMPTY"
                        reason_code = m_doc.get("reason_code")
                        marker_required = True
                        marker_validity = "invalid"
                        candidate_count = int(m_doc.get("candidate_count", 0))
                        rejected_count = int(m_doc.get("rejected_count", 0))
                        checkpoint_eligibility = False
            else:
                stage_outcome = "VALIDATION_FAILURE"
                reason_code = None
                marker_required = True
                marker_validity = "invalid"
                checkpoint_eligibility = False
        else:
            if member_count > 0:
                stage_outcome = "NONEMPTY_SUCCESS"
                reason_code = None
                marker_required = False
                marker_validity = "not-required"
                candidate_count = member_count
                rejected_count = 0
                checkpoint_eligibility = True
            else:
                stage_outcome = "INVALID_EMPTY"
                reason_code = None
                marker_required = True
                marker_validity = "missing"
                candidate_count = 0
                rejected_count = 0
                checkpoint_eligibility = False
    elif upstream_outcomes is not None and sid in upstream_outcomes:
        stage_outcome = validate_empty_result_outcome(upstream_outcomes[sid])
        if stage_outcome in MARKER_ELIGIBLE_OUTCOMES:
            marker_required = marker_rel is not None
            marker_validity = "valid" if marker_required else "not-required"
            allowed_r = primary_prod.get("allowed_reason_codes", [])
            if stage_outcome == "VALID_EMPTY" and allowed_r:
                reason_code = allowed_r[0]
            elif stage_outcome == "NOT_APPLICABLE":
                na_s = STAGE_NOT_APPLICABLE_ALLOWLIST.get(sid)
                reason_code = na_s["reason_codes"][0] if na_s else "STAGE_NOT_APPLICABLE"
            checkpoint_eligibility = True
        elif stage_outcome == "NONEMPTY_SUCCESS":
            marker_required = False
            marker_validity = "not-required"
            member_count = 1
            candidate_count = 1
            checkpoint_eligibility = True
        else:
            marker_required = True
            marker_validity = "invalid"
            checkpoint_eligibility = False

    eff_outcomes = dict(upstream_outcomes or {})
    eff_outcomes[sid] = stage_outcome
    prop = propagate_empty_result_applicability(
        eff_outcomes,
        stage_registry=stage_registry,
        output_registry=output_registry,
    )
    descendants = [s for s in _compute_affected_stages(sid, True, stage_registry) if s != sid]
    downstream_applicability = {
        d_sid: {
            "planning_classification": prop[d_sid]["planning_classification"],
            "outcome": prop[d_sid]["outcome"],
            "reason_code": prop[d_sid]["reason_code"],
            "marker_required": prop[d_sid]["marker_required"],
            "checkpoint_eligible": prop[d_sid]["checkpoint_eligible"],
        }
        for d_sid in descendants
    }

    return {
        "schema_version": EMPTY_MARKER_SCHEMA_VERSION,
        "pipeline": {
            "name": PIPELINE_NAME,
            "version": PIPELINE_VERSION,
            "release_status": PIPELINE_RELEASE_STATUS,
        },
        "stage_id": sid,
        "product_id": pid,
        "stage_outcome": stage_outcome,
        "policy_id": policy_id,
        "reason_code": reason_code,
        "marker_required": marker_required,
        "marker_rel_path": marker_rel,
        "marker_validity": marker_validity,
        "candidate_count": candidate_count,
        "member_count": member_count,
        "rejected_count": rejected_count,
        "downstream_applicability": downstream_applicability,
        "checkpoint_eligibility": checkpoint_eligibility,
        "writes_performed": False,
    }





def detect_cycles(plan: List[Dict[str, Any]]) -> bool:
    """Detect cycles in dependency graph using DFS. Returns True if cycle found."""
    graph: Dict[str, List[str]] = {}
    for stg in plan:
        sid = stg.get("stage_id", "")
        deps = stg.get("dependencies", stg.get("direct_functional_dependencies", stg.get("direct_dependencies", [])))
        graph[sid] = list(deps)

    # 0 = unvisited, 1 = visiting (in recursion stack), 2 = visited
    state: Dict[str, int] = {k: 0 for k in graph}

    def dfs(node: str) -> bool:
        state[node] = 1
        for parent in graph.get(node, []):
            if parent not in state:
                continue
            if state[parent] == 1:
                return True
            if state[parent] == 0:
                if dfs(parent):
                    return True
        state[node] = 2
        return False

    for node in graph:
        if state[node] == 0:
            if dfs(node):
                return True
    return False


def validate_stage_registry(
    registry: Optional[List[Dict[str, Any]]] = None,
    executable_functions: Optional[Set[str]] = None,
    checkpoint_stage_ids: Optional[Set[str]] = None,
    external_input_owners: Optional[Dict[str, str]] = None,
) -> None:
    """Validate the authoritative stage registry against F-08 Section 1 invariants.

    Raises ExecutionPlanInternalError (exit code 3) on any failure.
    """
    if registry is None:
        registry = AUTHORITATIVE_STAGE_REGISTRY

    if not isinstance(registry, list) or not registry:
        fail_invariant("Stage registry must be a non-empty list")

    seen_ids: Set[str] = set()
    seen_orders: Set[int] = set()

    for entry in registry:
        if not isinstance(entry, dict):
            fail_invariant("Stage registry entry must be a dict")
        for req_key in REQUIRED_REGISTRY_KEYS:
            if req_key not in entry:
                fail_invariant(f"Stage registry entry missing required key '{req_key}'")

        sid = entry["stage_id"]
        if not isinstance(sid, str) or not sid.strip():
            fail_invariant(f"Invalid stage_id {sid!r} in registry")
        if sid == PIPELINE_SCOPE_ID:
            fail_invariant(
                f"Reserved synthetic scope '{PIPELINE_SCOPE_ID}' cannot appear in stage registry"
            )
        if entry.get("public_alias") == PIPELINE_SCOPE_ID:
            fail_invariant(
                f"Reserved synthetic scope '{PIPELINE_SCOPE_ID}' cannot be used as stage public_alias"
            )
        if sid in seen_ids:
            fail_invariant(f"Duplicate stage_id '{sid}' in stage registry")
        seen_ids.add(sid)

        order = entry["display_order"]
        if not isinstance(order, int) or isinstance(order, bool) or order <= 0:
            fail_invariant(f"Unsupported display_order {order!r} for stage '{sid}'")
        if order in seen_orders:
            fail_invariant(f"Duplicate display_order {order} in stage registry")
        seen_orders.add(order)

        exec_fn = entry["execution_function"]
        if not isinstance(exec_fn, str) or not exec_fn.strip():
            fail_invariant(f"Missing execution_function for executable stage '{sid}'")
        if executable_functions is not None and exec_fn not in executable_functions:
            fail_invariant(
                f"Execution function '{exec_fn}' for stage '{sid}' does not exist in executable functions"
            )

        for str_key in (
            "enable_state_source",
            "applicability_resolver",
            "runtime_requirement",
            "database_requirement",
            "direct_external_input_kind",
        ):
            val = entry[str_key]
            if not isinstance(val, str) or not val.strip():
                fail_invariant(f"Registry field '{str_key}' must be a non-empty string for stage '{sid}'")

        if not isinstance(entry["checkpoint_support"], bool) or entry["checkpoint_support"] is not True:
            fail_invariant(f"checkpoint_support must be True for productive stage '{sid}'")

        for list_key in (
            "direct_functional_dependencies",
            "alternative_input_sources",
            "required_product_kinds",
        ):
            lval = entry[list_key]
            if not isinstance(lval, list):
                fail_invariant(f"Registry field '{list_key}' must be a list for stage '{sid}'")
            if not is_ordered_and_unique(lval):
                fail_invariant(f"Registry field '{list_key}' contains duplicates in stage '{sid}'")

        if not entry["required_product_kinds"]:
            fail_invariant(f"Productive stage '{sid}' must declare at least one required_product_kind")

    expected_orders = set(range(1, len(registry) + 1))
    if seen_orders != expected_orders:
        fail_invariant(
            f"Unsupported non-contiguous display_order values: got {sorted(seen_orders)}, expected {sorted(expected_orders)}"
        )

    # Check dependencies: self-dependencies, reserved pipeline scope, unknown IDs, cycles
    for entry in registry:
        sid = entry["stage_id"]
        for dep in entry["direct_functional_dependencies"]:
            if dep == PIPELINE_SCOPE_ID:
                fail_invariant(
                    f"Stage '{sid}' cannot depend on reserved synthetic scope '{PIPELINE_SCOPE_ID}'"
                )
            if dep == sid:
                fail_invariant(f"Self-dependency detected on stage '{sid}'")
            if dep not in seen_ids:
                fail_invariant(f"Stage '{sid}' depends on unknown stage_id '{dep}'")

    if detect_cycles(registry):
        fail_invariant("Cycle detected in stage registry dependency graph")

    # Reject checkpoint-only orphan IDs or reserved pipeline scope
    if checkpoint_stage_ids is not None:
        if PIPELINE_SCOPE_ID in checkpoint_stage_ids:
            fail_invariant(f"Reserved synthetic scope '{PIPELINE_SCOPE_ID}' cannot have a scientific checkpoint")
        orphans = set(checkpoint_stage_ids) - seen_ids
        if orphans:
            fail_invariant(f"Checkpoint-only orphan stage ID(s) not in registry: {sorted(orphans)}")

    # Reject external-input ownership assigned to reserved pipeline scope or unknown stage
    if external_input_owners is not None:
        for ext_kind, owner_sid in external_input_owners.items():
            if owner_sid == PIPELINE_SCOPE_ID:
                fail_invariant(
                    f"External input '{ext_kind}' cannot be assigned to reserved synthetic scope '{PIPELINE_SCOPE_ID}'"
                )
            if owner_sid and owner_sid not in ("none", "not-applicable") and owner_sid not in seen_ids:
                fail_invariant(
                    f"External input '{ext_kind}' assigned to unknown stage '{owner_sid}'"
                )


def validate_registry_parity(bash_registry_tsv: str) -> None:
    """Validate structural parity between Bash stage registry TSV and Python AUTHORITATIVE_STAGE_REGISTRY."""
    validate_stage_registry(AUTHORITATIVE_STAGE_REGISTRY)
    rows: List[Dict[str, Any]] = []
    exec_funcs: Set[str] = set()
    ckpt_ids: Set[str] = set()
    ext_owners: Dict[str, str] = {}

    for raw_line in bash_registry_tsv.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        parts = line.split("\t")
        kind = parts[0]
        if kind == "STAGE":
            if len(parts) < 13:
                fail_invariant(f"Malformed STAGE row in Bash registry parity stream: {line!r}")
            (
                _,
                sid,
                ord_str,
                exec_fn,
                en_src,
                appl_res,
                deps_str,
                alt_str,
                prod_str,
                rt_req,
                db_req,
                ckpt_str,
                ext_kind,
            ) = parts[:13]
            try:
                order_val = int(ord_str)
            except ValueError:
                fail_invariant(f"Non-integer display_order {ord_str!r} for stage '{sid}' in Bash registry")
            deps = [x for x in deps_str.split(",") if x and x != "none"]
            alts = [x for x in alt_str.split(",") if x and x != "none"]
            prods = [x for x in prod_str.split(",") if x and x != "none"]
            rows.append(
                {
                    "stage_id": sid,
                    "display_order": order_val,
                    "execution_function": exec_fn,
                    "enable_state_source": en_src,
                    "applicability_resolver": appl_res,
                    "direct_functional_dependencies": deps,
                    "alternative_input_sources": alts,
                    "required_product_kinds": prods,
                    "runtime_requirement": rt_req,
                    "database_requirement": db_req,
                    "checkpoint_support": ckpt_str.lower() == "true",
                    "direct_external_input_kind": ext_kind,
                }
            )
        elif kind == "FUNC":
            if len(parts) >= 2 and parts[1]:
                exec_funcs.add(parts[1])
        elif kind == "CKPT":
            if len(parts) >= 2 and parts[1]:
                ckpt_ids.add(parts[1])
        elif kind == "EXT_OWNER":
            if len(parts) >= 3 and parts[1]:
                ext_owners[parts[1]] = parts[2]

    validate_stage_registry(
        rows,
        executable_functions=exec_funcs if exec_funcs else None,
        checkpoint_stage_ids=ckpt_ids if ckpt_ids else None,
        external_input_owners=ext_owners if ext_owners else None,
    )

    if len(rows) != len(AUTHORITATIVE_STAGE_REGISTRY):
        fail_invariant(
            f"Bash/Python stage registry count mismatch: Bash={len(rows)}, Python={len(AUTHORITATIVE_STAGE_REGISTRY)}"
        )

    for b_row, p_row in zip(rows, AUTHORITATIVE_STAGE_REGISTRY):
        for key in REQUIRED_REGISTRY_KEYS:
            if b_row[key] != p_row[key]:
                fail_invariant(
                    f"Bash/Python registry parity mismatch on stage '{p_row['stage_id']}' field '{key}': "
                    f"Bash={b_row[key]!r} vs Python={p_row[key]!r}"
                )


def validate_stage_record(stg: Dict[str, Any], seen_ids: Set[str]) -> None:
    """Validate a single canonical stage record."""
    for field in ALL_STAGE_FIELDS:
        if field not in stg:
            fail_validation(f"Missing required field '{field}' in stage record")

    sid = stg["stage_id"]
    if not isinstance(sid, str) or not sid:
        fail_invariant(f"stage_id must be non-empty string, got {sid!r}")
    if sid == PIPELINE_SCOPE_ID:
        fail_invariant(f"Reserved synthetic scope '{PIPELINE_SCOPE_ID}' cannot appear as a stage in execution plan")
    if sid in seen_ids:
        fail_invariant(f"Duplicated stage_id '{sid}'")
    seen_ids.add(sid)

    if not isinstance(stg["stage_name"], str) or not stg["stage_name"]:
        fail_invariant(f"stage_name must be non-empty string for stage {sid}")

    if not isinstance(stg["configured_enabled"], bool):
        fail_invariant(f"configured_enabled must be boolean for stage {sid}")

    if not isinstance(stg["required"], bool):
        fail_invariant(f"required must be boolean for stage {sid}")

    req_act = stg["requested_action"]
    if req_act not in REQUESTED_ACTIONS:
        fail_validation(f"Invalid requested_action '{req_act}' for stage {sid}")

    appl = stg["applicability"]
    if appl not in APPLICABILITY_VALUES:
        fail_validation(f"Invalid applicability '{appl}' for stage {sid}")

    plan_act = stg["planned_action"]
    if plan_act not in PLANNED_ACTIONS:
        fail_validation(f"Invalid planned_action '{plan_act}' for stage {sid}")

    ckpt_st = stg["checkpoint_status"]
    if ckpt_st not in CHECKPOINT_STATUSES:
        fail_validation(f"Invalid checkpoint_status '{ckpt_st}' for stage {sid}")

    for res_name in ["input_status", "runtime_status", "database_status"]:
        val = stg[res_name]
        if val not in RESOURCE_STATUSES:
            fail_validation(f"Invalid {res_name} '{val}' for stage {sid}")

    out_st = stg["output_status"]
    if out_st not in OUTPUT_STATUSES:
        fail_validation(f"Invalid output_status '{out_st}' for stage {sid}")

    val_st = stg["validation_status"]
    if val_st not in VALIDATION_STATUSES:
        fail_validation(f"Invalid validation_status '{val_st}' for stage {sid}")

    r_code = stg["reason_code"]
    if not isinstance(r_code, str) or not r_code or r_code not in KNOWN_REASON_CODES:
        fail_invariant(f"Unknown or empty reason_code '{r_code}' for stage {sid}")

    for list_field in ["invalidated_by", "diagnostic_codes", "dependencies", "downstream"]:
        val = stg[list_field]
        if not isinstance(val, list):
            fail_invariant(f"{list_field} must be a list in stage {sid}")
        if not is_ordered_and_unique(val):
            fail_invariant(f"{list_field} contains duplicates in stage {sid}")

    for dep_id in stg["dependencies"]:
        if dep_id == sid:
            fail_invariant(f"Self-dependency detected on stage {sid}")

    # Specific invariants
    rng_st_for_inv = stg.get("range_status", "before-start" if plan_act == "out-of-range" else "in-range")
    if plan_act == "disabled" and stg["configured_enabled"] is not False:
        fail_invariant(f"Stage {sid} has planned_action=disabled but configured_enabled is not false")

    if stg["configured_enabled"] is False and rng_st_for_inv == "in-range" and plan_act != "disabled":
        fail_invariant(f"Stage {sid} has configured_enabled=false but planned_action='{plan_act}' (must be disabled)")

    if appl == "not-applicable" and stg["required"] is True:
        fail_invariant(f"Stage {sid} has applicability=not-applicable but required is true")

    if appl == "not-applicable" and stg["configured_enabled"] is True and rng_st_for_inv == "in-range" and plan_act != "not-applicable":
        fail_invariant(f"Stage {sid} is enabled and not-applicable, but planned_action is '{plan_act}'")

    if plan_act == "not-applicable" and appl != "not-applicable":
        fail_invariant(f"Stage {sid} has planned_action=not-applicable but applicability is '{appl}'")

    if plan_act == "force" and req_act != "force":
        fail_invariant(f"Stage {sid} has planned_action=force but requested_action is '{req_act}'")

    if plan_act == "restart" and req_act != "restart":
        fail_invariant(f"Stage {sid} has planned_action=restart but requested_action is '{req_act}'")

    if plan_act == "reuse" and ckpt_st != "valid":
        fail_invariant(f"Stage {sid} has planned_action=reuse but checkpoint_status is '{ckpt_st}'")

    # F-08 orthogonal fields validation (when present on record)
    if "display_order" in stg:
        d_ord = stg["display_order"]
        if not isinstance(d_ord, int) or isinstance(d_ord, bool) or d_ord <= 0:
            fail_invariant(f"Invalid display_order {d_ord!r} for stage {sid}")

    if "enabled" in stg:
        en_val = stg["enabled"]
        if not isinstance(en_val, bool):
            fail_invariant(f"enabled must be boolean for stage {sid}")
        if en_val != stg["configured_enabled"]:
            fail_invariant(f"enabled ({en_val}) disagrees with configured_enabled ({stg['configured_enabled']}) for stage {sid}")

    if "range_status" in stg:
        rng_st = stg["range_status"]
        if rng_st not in RANGE_STATUSES:
            fail_invariant(f"Invalid range_status '{rng_st}' for stage {sid}")
        if plan_act == "out-of-range" and rng_st == "in-range":
            fail_invariant(f"Stage {sid} has planned_action=out-of-range but range_status=in-range")
        if rng_st in {"before-start", "after-stop"} and plan_act != "out-of-range":
            fail_invariant(
                f"Stage {sid} has range_status={rng_st} but planned_action={plan_act} "
                f"(expected out-of-range)"
            )
        if plan_act == "out-of-range" and stg["required"] is True:
            fail_invariant(f"Stage {sid} has planned_action=out-of-range but required is true")

    if "blocked_by" in stg:
        blk_by = stg["blocked_by"]
        if not isinstance(blk_by, str) or not blk_by.strip():
            fail_invariant(f"blocked_by must be an explicit non-empty string for stage {sid}, got {blk_by!r}")
        if r_code == "dependency-blocked" and blk_by == "none":
            fail_invariant(f"Stage {sid} has reason_code=dependency-blocked but blocked_by='none'")
        if plan_act != "blocked" and blk_by != "none":
            fail_invariant(f"Stage {sid} has planned_action={plan_act} but blocked_by='{blk_by}'")

    if "direct_dependencies" in stg:
        ddeps = stg["direct_dependencies"]
        if not isinstance(ddeps, list) or not is_ordered_and_unique(ddeps):
            fail_invariant(f"direct_dependencies must be a duplicate-free list for stage {sid}")
        for d_id in ddeps:
            if d_id == sid:
                fail_invariant(f"Self-dependency in direct_dependencies for stage {sid}")


def validate_plan_invariants(plan: List[Dict[str, Any]]) -> None:
    """Validate cross-stage graph, dependency, and invalidation invariants."""
    stage_by_id: Dict[str, Dict[str, Any]] = {s["stage_id"]: s for s in plan}

    seen_orders: Set[int] = set()
    for stg in plan:
        if "display_order" in stg:
            ord_val = stg["display_order"]
            if ord_val in seen_orders:
                fail_invariant(f"Duplicate display_order {ord_val} in plan")
            seen_orders.add(ord_val)

    # Verify dependency existence and reserve pipeline scope out of graph
    for stg in plan:
        sid = stg["stage_id"]
        if sid == PIPELINE_SCOPE_ID:
            fail_invariant(f"Reserved synthetic scope '{PIPELINE_SCOPE_ID}' cannot appear in execution plan graph")
        for dep in stg["dependencies"]:
            if dep == PIPELINE_SCOPE_ID:
                fail_invariant(f"Stage {sid} cannot depend on reserved synthetic scope '{PIPELINE_SCOPE_ID}'")
            if dep == sid:
                fail_invariant(f"Stage {sid} has self-dependency")
            if dep not in stage_by_id:
                fail_invariant(f"Stage {sid} depends on unknown stage '{dep}'")
        for down in stg["downstream"]:
            if down == PIPELINE_SCOPE_ID:
                fail_invariant(f"Stage {sid} cannot reference reserved synthetic scope '{PIPELINE_SCOPE_ID}' downstream")
            if down == sid:
                fail_invariant(f"Stage {sid} has self-downstream reference")
            if down not in stage_by_id:
                fail_invariant(f"Stage {sid} references unknown downstream stage '{down}'")
        if "direct_dependencies" in stg:
            for ddep in stg["direct_dependencies"]:
                if ddep == PIPELINE_SCOPE_ID or ddep == sid or ddep not in stage_by_id:
                    fail_invariant(f"Stage {sid} has invalid direct_dependency '{ddep}'")
        if "blocked_by" in stg and stg["blocked_by"] != "none":
            for b_id in stg["blocked_by"].split(","):
                if b_id == PIPELINE_SCOPE_ID or b_id not in stage_by_id:
                    fail_invariant(f"Stage {sid} has blocked_by referencing invalid stage '{b_id}'")

    # Verify acyclicity
    if detect_cycles(plan):
        fail_invariant("Cycle detected in static dependency graph")

    # Invariants on reuse vs rebuilt dependencies
    for stg in plan:
        sid = stg["stage_id"]
        if stg["planned_action"] == "reuse":
            for dep_id in stg["dependencies"]:
                dep_act = stage_by_id[dep_id]["planned_action"]
                if dep_act in {"run", "force", "restart"}:
                    fail_invariant(
                        f"Stage {sid} has planned_action=reuse but dependency '{dep_id}' is {dep_act}"
                    )

    # Invariants on restart descendants
    for stg in plan:
        sid = stg["stage_id"]
        if "restart-boundary" in stg["diagnostic_codes"] or stg["planned_action"] == "restart":
            # Descendants must not be restart
            for down_id in stg["downstream"]:
                down_act = stage_by_id[down_id]["planned_action"]
                if down_act == "restart":
                    fail_invariant(
                        f"Restart descendant '{down_id}' has planned_action=restart (must be run)"
                    )


def compute_summary(plan: List[Dict[str, Any]]) -> Dict[str, int]:
    """Calculate summary counts for all planned actions."""
    counts = {
        "run": 0,
        "reuse": 0,
        "force": 0,
        "restart": 0,
        "disabled": 0,
        "not_applicable": 0,
        "blocked": 0,
        "out_of_range": 0,
    }
    for stg in plan:
        action = stg.get("planned_action", "")
        if action == "run":
            counts["run"] += 1
        elif action == "reuse":
            counts["reuse"] += 1
        elif action == "force":
            counts["force"] += 1
        elif action == "restart":
            counts["restart"] += 1
        elif action == "disabled":
            counts["disabled"] += 1
        elif action == "not-applicable":
            counts["not_applicable"] += 1
        elif action == "blocked":
            counts["blocked"] += 1
        elif action == "out-of-range":
            counts["out_of_range"] += 1
        else:
            fail_invariant(f"Unknown planned_action '{action}' in summary count")
    return counts


def is_executable(plan: List[Dict[str, Any]]) -> bool:
    """Plan is executable if and only if no stage has required=true and planned_action=blocked."""
    for stg in plan:
        if stg.get("required") is True and stg.get("planned_action") == "blocked":
            return False
    return True


compute_plan_summary = compute_summary
is_plan_executable = is_executable


def validate_execution_plan(plan_data: Dict[str, Any]) -> None:
    """Validate full plan document against schema and invariants."""
    if not isinstance(plan_data, dict):
        fail_validation("Top-level execution plan must be a JSON object")

    if "schema_version" not in plan_data:
        fail_validation("Missing required field 'schema_version'")
    ver = plan_data.get("schema_version")
    if ver != SCHEMA_VERSION:
        fail_invariant(f"Expected schema_version '{SCHEMA_VERSION}', got '{ver}'")

    if "pipeline" not in plan_data:
        fail_validation("Missing required field 'pipeline'")
    pipeline = plan_data.get("pipeline", {})
    if not isinstance(pipeline, dict):
        fail_validation("pipeline must be an object")

    pname = pipeline.get("name")
    if pname != PIPELINE_NAME:
        fail_invariant(f"Expected pipeline name '{PIPELINE_NAME}', got '{pname}'")

    pver = pipeline.get("version")
    if pver != PIPELINE_VERSION:
        fail_invariant(f"Expected pipeline version '{PIPELINE_VERSION}', got '{pver}'")

    pstatus = pipeline.get("release_status")
    if pstatus != PIPELINE_RELEASE_STATUS:
        fail_invariant(f"Expected pipeline release_status '{PIPELINE_RELEASE_STATUS}', got '{pstatus}'")

    if "plan" not in plan_data:
        fail_validation("Missing required field 'plan'")
    plan = plan_data.get("plan")
    if not isinstance(plan, list):
        fail_validation("plan must be a list of stage records")

    seen_ids: Set[str] = set()
    for stg in plan:
        if not isinstance(stg, dict):
            fail_invariant("Each item in plan must be an object")
        validate_stage_record(stg, seen_ids)

    validate_plan_invariants(plan)

    # Validate summary consistency if present
    calc_summary = compute_summary(plan)
    if "summary" in plan_data:
        spec_summary = plan_data["summary"]
        for k, v in calc_summary.items():
            if k == "out_of_range" and k not in spec_summary and v == 0:
                continue
            if spec_summary.get(k) != v:
                fail_invariant(f"Summary mismatch for '{k}': recorded {spec_summary.get(k)}, computed {v}")

    # Validate executable consistency if present
    calc_exec = is_executable(plan)
    if "executable" in plan_data:
        spec_exec = plan_data["executable"]
        if spec_exec is not calc_exec:
            fail_invariant(f"Executable mismatch: recorded {spec_exec}, computed {calc_exec}")


def canonicalize_plan_data(plan_data: Dict[str, Any]) -> Dict[str, Any]:
    """Ensure list fields are ordered and unique, and summary and executable fields are present."""
    plan = plan_data.get("plan", [])
    for stg in plan:
        for list_fld in ["invalidated_by", "diagnostic_codes", "dependencies", "downstream", "direct_dependencies"]:
            if list_fld in stg and isinstance(stg[list_fld], list):
                seen = set()
                dedup = []
                for x in stg[list_fld]:
                    if x not in seen:
                        seen.add(x)
                        dedup.append(x)
                if list_fld in ("dependencies", "direct_dependencies", "downstream"):
                    dedup.sort(key=lambda s: (STAGE_DISPLAY_ORDER.get(s, 999), s))
                stg[list_fld] = dedup

    if plan and all("display_order" in s for s in plan):
        plan.sort(key=lambda s: int(s["display_order"]))

    summary = compute_summary(plan)
    executable = is_executable(plan)
    plan_data["schema_version"] = SCHEMA_VERSION
    plan_data["summary"] = summary
    plan_data["executable"] = executable
    return plan_data


def assemble_plan_from_tsv(content: str, profile: str) -> Dict[str, Any]:
    """Assemble execution plan JSON structure from TSV rows produced by collect_execution_plan."""
    plan = []
    for idx, line in enumerate(content.splitlines()):
        line = line.rstrip("\r\n")
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) < 24:
            continue
        (
            sid, sname, conf_en, req, req_act, appl, plan_act,
            chk_path, chk_st, chk_rs, in_st, run_st, db_st,
            out_st, val_st, inval_by, blk_stg, r_code, r_detail,
            diag_codes, deps, down, prim_out, prim_log
        ) = fields[:24]

        range_st = fields[24].strip() if len(fields) >= 25 and fields[24].strip() else ""
        disp_ord_raw = fields[25].strip() if len(fields) >= 26 and fields[25].strip() else ""

        if not range_st or range_st == "NA":
            if r_code == "before-start-stage":
                range_st = "before-start"
            elif r_code in ("after-stop-stage", "out-of-range"):
                range_st = "after-stop"
            else:
                range_st = "in-range"

        if disp_ord_raw and disp_ord_raw.isdigit():
            disp_ord = int(disp_ord_raw)
        else:
            disp_ord = STAGE_DISPLAY_ORDER.get(sid, idx + 1)

        def parse_list(val: str) -> List[str]:
            if not val or val in ("NA", "none"):
                return []
            parts = [p.strip() for p in val.replace(",", " ").split() if p.strip() and p.strip() not in ("NA", "none")]
            seen = set()
            out = []
            for p in parts:
                if p not in seen:
                    seen.add(p)
                    out.append(p)
            return out

        def parse_str(val: str) -> Optional[str]:
            if not val or val in ("NA", "none"):
                return None
            return val

        enabled_bool = conf_en.lower() == "true"
        deps_list = parse_list(deps)
        deps_list.sort(key=lambda s: (STAGE_DISPLAY_ORDER.get(s, 999), s))
        down_list = parse_list(down)
        down_list.sort(key=lambda s: (STAGE_DISPLAY_ORDER.get(s, 999), s))
        blk_str = parse_str(blk_stg)
        blocked_by_val = blk_str if blk_str is not None else "none"

        record = {
            "stage_id": sid,
            "display_order": disp_ord,
            "stage_name": sname,
            "enabled": enabled_bool,
            "configured_enabled": enabled_bool,
            "required": req.lower() == "true",
            "requested_action": req_act,
            "applicability": appl,
            "range_status": range_st,
            "planned_action": plan_act,
            "checkpoint_path": chk_path,
            "checkpoint_status": chk_st,
            "checkpoint_reason": parse_str(chk_rs),
            "input_status": in_st,
            "runtime_status": run_st,
            "database_status": db_st,
            "output_status": out_st,
            "validation_status": val_st,
            "invalidated_by": parse_list(inval_by),
            "blocking_stage": blk_str,
            "blocked_by": blocked_by_val,
            "reason_code": r_code,
            "reason_detail": parse_str(r_detail),
            "diagnostic_codes": parse_list(diag_codes),
            "direct_dependencies": list(deps_list),
            "dependencies": list(deps_list),
            "downstream": down_list,
            "primary_output": prim_out,
            "primary_log": prim_log,
        }
        plan.append(record)

    plan.sort(key=lambda r: int(r["display_order"]))

    doc = {
        "schema_version": "1",
        "pipeline": {
            "name": "MetaNexus",
            "version": "0.3.2",
            "release_status": "development",
            "profile": profile,
        },
        "plan": plan,
    }
    return canonicalize_plan_data(doc)


def render_json(plan_data: Dict[str, Any]) -> str:
    """Render canonical JSON execution plan."""
    validate_execution_plan(plan_data)
    canonical = canonicalize_plan_data(plan_data)
    return json.dumps(canonical, indent=2)


def render_text(plan_data: Dict[str, Any], details: str = "full") -> str:
    """Render plain-text execution plan (summary or full)."""
    validate_execution_plan(plan_data)
    canonical = canonicalize_plan_data(plan_data)
    plan = canonical.get("plan", [])
    summary = canonical.get("summary", {})
    exec_val = canonical.get("executable", True)

    lines: List[str] = []
    lines.append(f"{PIPELINE_NAME} {PIPELINE_VERSION} execution plan")
    lines.append("")

    headers = [
        "STAGE",
        "REQUESTED",
        "ACTION",
        "REQUIRED",
        "APPLICABILITY",
        "CHECKPOINT",
        "REASON",
        "INVALIDATED_BY",
    ]

    rows: List[List[str]] = []
    for stg in plan:
        inval = stg.get("invalidated_by", [])
        inval_str = ",".join(inval) if inval else "NA"
        rows.append([
            str(stg.get("stage_id", "NA")),
            str(stg.get("requested_action", "NA")),
            str(stg.get("planned_action", "NA")),
            "true" if stg.get("required") is True else "false",
            str(stg.get("applicability", "NA")),
            str(stg.get("checkpoint_status", "NA")),
            str(stg.get("reason_code", "NA")),
            inval_str,
        ])

    col_widths = [len(h) for h in headers]
    for row in rows:
        for i, val in enumerate(row):
            col_widths[i] = max(col_widths[i], len(val))

    header_line = "  ".join(h.ljust(col_widths[i]) for i, h in enumerate(headers))
    lines.append(header_line)
    lines.append("  ".join("-" * col_widths[i] for i in range(len(headers))))

    for row in rows:
        lines.append("  ".join(val.ljust(col_widths[i]) for i, val in enumerate(row)))

    lines.append("")
    lines.append("Summary:")
    lines.append(f"  Run:            {summary.get('run', 0)}")
    lines.append(f"  Reuse:          {summary.get('reuse', 0)}")
    lines.append(f"  Force:          {summary.get('force', 0)}")
    lines.append(f"  Restart:        {summary.get('restart', 0)}")
    lines.append(f"  Disabled:       {summary.get('disabled', 0)}")
    lines.append(f"  Not applicable: {summary.get('not_applicable', 0)}")
    if summary.get("out_of_range", 0) > 0:
        lines.append(f"  Out of range:   {summary.get('out_of_range', 0)}")
    lines.append(f"  Blocked:        {summary.get('blocked', 0)}")
    lines.append(f"  Executable:     {'true' if exec_val else 'false'}")

    if details == "full":
        lines.append("")
        lines.append("Stage details:")
        for stg in plan:
            sid = stg.get("stage_id", "NA")
            lines.append(f"  {sid}:")
            if "display_order" in stg:
                lines.append(f"    display_order:      {stg.get('display_order')}")
            if "enabled" in stg:
                lines.append(f"    enabled:            {'true' if stg.get('enabled') else 'false'}")
            if "range_status" in stg:
                lines.append(f"    range_status:       {stg.get('range_status', 'in-range')}")
            deps = stg.get("dependencies", [])
            lines.append(f"    dependencies:       {json.dumps(deps)}")
            down = stg.get("downstream", [])
            lines.append(f"    downstream:         {json.dumps(down)}")
            lines.append(f"    input_status:       {stg.get('input_status', 'NA')}")
            lines.append(f"    runtime_status:     {stg.get('runtime_status', 'NA')}")
            lines.append(f"    database_status:    {stg.get('database_status', 'NA')}")
            lines.append(f"    output_status:      {stg.get('output_status', 'NA')}")
            lines.append(f"    validation_status:  {stg.get('validation_status', 'NA')}")
            lines.append(f"    checkpoint_path:    {stg.get('checkpoint_path') or 'NA'}")
            lines.append(f"    primary_output:     {stg.get('primary_output') or 'NA'}")
            lines.append(f"    primary_log:        {stg.get('primary_log') or 'NA'}")
            r_detail = stg.get("reason_detail")
            lines.append(f"    reason_detail:      {r_detail if r_detail is not None else 'NA'}")
            diag = stg.get("diagnostic_codes", [])
            lines.append(f"    diagnostic_codes:   {json.dumps(diag)}")
            blk = stg.get("blocking_stage")
            lines.append(f"    blocking_stage:     {blk if blk is not None else 'NA'}")
            if "blocked_by" in stg:
                lines.append(f"    blocked_by:         {stg.get('blocked_by', 'none')}")

    return "\n".join(lines)


def load_input_data(input_path: Optional[str]) -> Dict[str, Any]:
    """Read plan JSON data from file or stdin."""
    try:
        if not input_path or input_path == "-":
            content = sys.stdin.read()
        else:
            with open(input_path, "r", encoding="utf-8") as f:
                content = f.read()
        return json.loads(content)
    except json.JSONDecodeError as exc:
        sys.stderr.write(f"[ERROR] Failed to parse input plan JSON: {exc}\n")
        sys.exit(3)
    except Exception as exc:
        sys.stderr.write(f"[ERROR] Failed to read input plan: {exc}\n")
        sys.exit(3)


def main() -> None:
    """CLI entry point for scripts/execution_plan.py."""
    parser = argparse.ArgumentParser(
        description="MetaNexus Execution Plan Validator, Summarizer, and Renderer"
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    # validate
    p_val = subparsers.add_parser("validate", help="Validate plan invariants")
    p_val.add_argument("--input", default="-", help="Input JSON file or '-' for stdin")

    # validate-registry
    p_vreg = subparsers.add_parser("validate-registry", help="Validate stage registry and Bash/Python parity")
    p_vreg.add_argument("--input", default="-", help="Input Bash registry TSV or '-' for stdin")
    p_vreg.add_argument("--pipeline-script", default=None, help="Optional path to run_metagenomics_pipeline.sh for parity check")
    p_vreg.add_argument("--summary-script", default=None, help="Optional path to scripts/generate_pipeline_summaries.py for parity check")

    # output-registry
    p_oreg = subparsers.add_parser("output-registry", help="Inspect F-09A declarative output-ownership registry")
    p_oreg.add_argument("--format", choices=["json"], default="json", help="Output format")
    p_oreg.add_argument("--cleanup-from", default=None, help="Stage ID or public alias for read-only cleanup planning")
    p_oreg.add_argument("--include-descendants", action="store_true", help="Include downstream graph descendants in cleanup plan")
    p_oreg.add_argument("--pipeline-script", default=None, help="Optional path to run_metagenomics_pipeline.sh for parity check")
    p_oreg.add_argument("--summary-script", default=None, help="Optional path to scripts/generate_pipeline_summaries.py for parity check")

    # publication-plan (F-09B read-only planning and recovery inspection)
    p_pubplan = subparsers.add_parser(
        "publication-plan",
        help="Read-only F-09B staging/publication unit planning and recovery inspection",
    )
    p_pubplan.add_argument("--stage", default=None, help="Stage ID or public alias (omit with --all-stages)")
    p_pubplan.add_argument("--all-stages", action="store_true", help="Plan all 16 canonical stages")
    p_pubplan.add_argument("--run-id", required=True, help="Validated MetaNexus run identifier")
    p_pubplan.add_argument("--outdir", default=None, help="Optional OUTDIR for read-only containment/recovery inspection")
    p_pubplan.add_argument("--inspect", action="store_true", help="Perform strictly read-only recovery inspection on --outdir")
    p_pubplan.add_argument("--template-values", default=None, help="Optional JSON object of template placeholder values")
    p_pubplan.add_argument("--format", choices=["json"], default="json", help="Output format")

    # empty-policy-inspect (F-09D read-only empty-result policy and applicability inspection)
    p_empinsp = subparsers.add_parser(
        "empty-policy-inspect",
        help="Read-only F-09D empty-result policy, marker, and descendant applicability inspection",
    )
    p_empinsp.add_argument("--stage", required=True, help="Stage ID or public alias")
    p_empinsp.add_argument("--outdir", default=None, help="Optional OUTDIR for read-only marker/output inspection")
    p_empinsp.add_argument("--run-id", default=None, help="Optional expected MetaNexus run identifier")
    p_empinsp.add_argument("--upstream-outcomes", default=None, help="Optional JSON object mapping stage_id -> outcome")
    p_empinsp.add_argument("--template-values", default=None, help="Optional JSON object of template placeholder values")
    p_empinsp.add_argument("--format", choices=["json"], default="json", help="Output format")

    # render
    p_ren = subparsers.add_parser("render", help="Render plan in text or json")
    p_ren.add_argument("--format", choices=["text", "json"], default="text", help="Output format")
    p_ren.add_argument("--details", choices=["summary", "full"], default="full", help="Detail level")
    p_ren.add_argument("--input", default="-", help="Input JSON file or '-' for stdin")

    # is-executable
    p_exe = subparsers.add_parser("is-executable", help="Exit 0 if executable, 1 if not")
    p_exe.add_argument("--input", default="-", help="Input JSON file or '-' for stdin")

    # summary
    p_sum = subparsers.add_parser("summary", help="Print summary JSON")
    p_sum.add_argument("--input", default="-", help="Input JSON file or '-' for stdin")

    # assemble
    p_asm = subparsers.add_parser("assemble", help="Assemble JSON document from TSV stream")
    p_asm.add_argument("--profile", default="full", help="Pipeline profile")
    p_asm.add_argument("--input", default="-", help="Input TSV file or '-' for stdin")

    # parse-bam-manifest
    p_bam = subparsers.add_parser("parse-bam-manifest", help="Parse and fingerprint external BAM manifest")
    p_bam.add_argument("manifest_pos", nargs="?", default=None, help="Path to BAM manifest TSV (positional)")
    p_bam.add_argument("--manifest", default=None, help="Path to BAM manifest TSV")
    p_bam.add_argument("--json", action="store_true", help="Output strict JSON format instead of human-readable summary")

    # discover-bins
    p_bins = subparsers.add_parser("discover-bins", help="Discover and fingerprint external bin FASTA members")
    p_bins.add_argument("bins_dir_pos", nargs="?", default=None, help="Path to external bins directory (positional)")
    p_bins.add_argument("--bins-dir", default=None, help="Path to external bins directory")
    p_bins.add_argument("--json", action="store_true", help="Output strict JSON format instead of human-readable summary")

    # decode-external-input
    p_dec = subparsers.add_parser("decode-external-input", help="Validate external-input JSON and emit NUL-delimited Bash fields")
    p_dec.add_argument("--kind", required=True, choices=["bam-manifest", "external-bins"], help="Expected input_kind")
    p_dec.add_argument("--exit-code", required=True, type=int, help="Observed exit code of the helper command")

    # validate-product
    p_prod = subparsers.add_parser("validate-product", help="Structurally validate a pipeline stage product")
    p_prod.add_argument("--type", required=True, choices=PRODUCT_TYPES, help="Product type identifier")
    p_prod.add_argument("path_pos", nargs="?", default=None, help="Path to product file (positional)")
    p_prod.add_argument("--path", default=None, help="Path to product file")

    try:
        args = parser.parse_args()
    except SystemExit as exc:
        # User CLI error
        sys.exit(2 if exc.code != 0 else 0)

    try:
        if args.command == "validate-registry":
            if not args.input or args.input == "-":
                tsv_content = sys.stdin.read()
            else:
                with open(args.input, "r", encoding="utf-8") as f:
                    tsv_content = f.read()
            if tsv_content.strip():
                validate_registry_parity(tsv_content)
            else:
                validate_stage_registry(AUTHORITATIVE_STAGE_REGISTRY)
            script_for_parity = args.pipeline_script
            if script_for_parity is None:
                sibling_script = os.path.join(
                    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "run_metagenomics_pipeline.sh",
                )
                if not os.path.isfile(sibling_script):
                    fail_invariant(f"Pipeline script '{sibling_script}' missing for parity check")
                script_for_parity = sibling_script
            validate_output_registry(
                AUTHORITATIVE_OUTPUT_REGISTRY,
                bash_script_path=script_for_parity,
                summary_script_path=args.summary_script,
            )
            sys.exit(0)

        if args.command == "output-registry":
            script_for_parity = args.pipeline_script
            if script_for_parity is None:
                sibling_script = os.path.join(
                    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "run_metagenomics_pipeline.sh",
                )
                if not os.path.isfile(sibling_script):
                    fail_invariant(f"Pipeline script '{sibling_script}' missing for parity check")
                script_for_parity = sibling_script
            payload = render_output_registry_json(
                cleanup_from=args.cleanup_from,
                include_descendants=bool(args.include_descendants),
                bash_script_path=script_for_parity,
                summary_script_path=args.summary_script,
            )
            sys.stdout.write(payload + "\n")
            sys.exit(0)

        if args.command == "publication-plan":
            if bool(args.all_stages) == (args.stage is not None):
                fail_validation("Specify exactly one of --stage <stage_id> or --all-stages")
            if args.inspect and not args.outdir:
                fail_validation("--inspect requires --outdir <dir>")
            tpl_vals: Optional[Dict[str, str]] = None
            if args.template_values is not None:
                try:
                    parsed_tpl = json.loads(args.template_values)
                except json.JSONDecodeError as exc:
                    fail_validation(f"Invalid --template-values JSON: {exc}")
                if not isinstance(parsed_tpl, dict):
                    fail_validation("--template-values must decode to a JSON object")
                tpl_vals = parsed_tpl
            if args.all_stages:
                doc = plan_all_stages_publication(
                    args.run_id,
                    outdir=args.outdir,
                    template_values=tpl_vals,
                    inspect_filesystem=bool(args.inspect),
                )
                sys.stdout.write(json.dumps(doc, indent=2) + "\n")
            else:
                payload = render_stage_publication_plan_json(
                    args.stage,
                    args.run_id,
                    outdir=args.outdir,
                    template_values=tpl_vals,
                    inspect_filesystem=bool(args.inspect),
                )
                sys.stdout.write(payload + "\n")
            sys.exit(0)

        if args.command == "empty-policy-inspect":
            up_out: Optional[Dict[str, str]] = None
            if args.upstream_outcomes is not None:
                try:
                    parsed_up = json.loads(args.upstream_outcomes)
                except json.JSONDecodeError as exc:
                    fail_validation(f"Invalid --upstream-outcomes JSON: {exc}")
                if not isinstance(parsed_up, dict):
                    fail_validation("--upstream-outcomes must decode to a JSON object")
                up_out = {str(k): str(v) for k, v in parsed_up.items()}
            tpl_vals_e: Optional[Dict[str, str]] = None
            if args.template_values is not None:
                try:
                    parsed_tpl_e = json.loads(args.template_values)
                except json.JSONDecodeError as exc:
                    fail_validation(f"Invalid --template-values JSON: {exc}")
                if not isinstance(parsed_tpl_e, dict):
                    fail_validation("--template-values must decode to a JSON object")
                tpl_vals_e = {str(k): str(v) for k, v in parsed_tpl_e.items()}
            doc = inspect_empty_result_policy(
                args.stage,
                outdir=args.outdir,
                run_id=args.run_id,
                upstream_outcomes=up_out,
                template_values=tpl_vals_e,
            )
            sys.stdout.write(json.dumps(doc, indent=2) + "\n")
            sys.exit(0)

        if args.command == "parse-bam-manifest":
            manifest = args.manifest if args.manifest is not None else args.manifest_pos
            if manifest is None:
                sys.stderr.write("[ERROR] parse-bam-manifest requires a manifest path\n")
                sys.exit(2)
            res = parse_external_bam_manifest(manifest)
            if args.json:
                sys.stdout.write(json.dumps(res, indent=2) + "\n")
            else:
                sys.stdout.write(_format_external_input_summary(res))
            if res["status"] != "resolved":
                diag = res.get("diagnostic_code") or res.get("diagnostic") or "error"
                msg = res.get("error_message") or "manifest error"
                sys.stderr.write(f"[{res['status'].upper()}] {diag}: {msg}\n")
                sys.exit(1 if res["status"] == "unavailable" else 2)
            sys.exit(0)

        if args.command == "discover-bins":
            bins_dir = args.bins_dir if args.bins_dir is not None else args.bins_dir_pos
            if bins_dir is None:
                sys.stderr.write("[ERROR] discover-bins requires a bins directory\n")
                sys.exit(2)
            res = discover_external_bins(bins_dir)
            if args.json:
                sys.stdout.write(json.dumps(res, indent=2) + "\n")
            else:
                sys.stdout.write(_format_external_input_summary(res))
            if res["status"] != "resolved":
                diag = res.get("diagnostic_code") or res.get("diagnostic") or "error"
                msg = res.get("error_message") or "bins error"
                sys.stderr.write(f"[{res['status'].upper()}] {diag}: {msg}\n")
                sys.exit(1 if res["status"] == "unavailable" else 2)
            sys.exit(0)

        if args.command == "decode-external-input":
            raw_bytes = sys.stdin.buffer.read()
            nul_payload = decode_external_input_payload(raw_bytes, args.kind, args.exit_code)
            sys.stdout.buffer.write(nul_payload)
            sys.stdout.buffer.flush()
            sys.exit(0)

        if args.command == "validate-product":
            target_path = args.path if args.path is not None else args.path_pos
            if target_path is None:
                sys.stderr.write(f"[Validation:{args.type}] validate-product requires --path or positional file path\n")
                sys.exit(2)
            rc, diag_msg = validate_product(args.type, target_path)
            if rc != 0:
                safe_diag = _sanitize_diag_message(diag_msg or f"validation failed (exit {rc})")
                sys.stderr.write(f"[Validation:{args.type}] {safe_diag}\n")
            sys.exit(rc)

        if args.command == "assemble":
            if not args.input or args.input == "-":
                tsv_content = sys.stdin.read()
            else:
                with open(args.input, "r", encoding="utf-8") as f:
                    tsv_content = f.read()
            doc = assemble_plan_from_tsv(tsv_content, args.profile)
            validate_execution_plan(doc)
            sys.stdout.write(json.dumps(doc, indent=2) + "\n")
            sys.exit(0)

        data = load_input_data(args.input)
        validate_execution_plan(data)

        if args.command == "validate":
            sys.exit(0)
        elif args.command == "render":
            if args.format == "json":
                sys.stdout.write(render_json(data) + "\n")
            else:
                sys.stdout.write(render_text(data, details=args.details) + "\n")
            sys.exit(0)
        elif args.command == "is-executable":
            executable = is_executable(data.get("plan", []))
            sys.exit(0 if executable else 1)
        elif args.command == "summary":
            summary = compute_summary(data.get("plan", []))
            sys.stdout.write(json.dumps(summary, indent=2) + "\n")
            sys.exit(0)
    except ExecutionPlanValidationError as exc:
        msg = _sanitize_diag_message(str(exc), limit=512)
        sys.stderr.write(f"[ERROR] Plan validation error: {msg}\n")
        sys.exit(2)
    except ExecutionPlanInternalError as exc:
        msg = _sanitize_diag_message(str(exc), limit=512)
        sys.stderr.write(f"[ERROR] Plan invariant failure: {msg}\n")
        sys.exit(3)
    except Exception as exc:
        msg = str(exc).replace("\n", " ").strip()[:300]
        sys.stderr.write(f"[ERROR] Internal execution plan error ({type(exc).__name__}): {msg}\n")
        sys.exit(3)


if __name__ == "__main__":
    main()
