#!/usr/bin/env python3
"""Comprehensive test suite for MetaNexus F-06 / F-06R: External Composite Input Fingerprinting.

Covers:
- Phase F-06A: BAM manifest parsing, BAM/BAI metadata identity, index formats (BAI/CSI),
               Bash adapter, mode parity, and checkpoint reuse.
- Phase F-06B: External bins discovery, bounded IUPAC FASTA validation, bins metadata identity,
               Bash adapter, mode parity, and checkpoint reuse.
- Phase F-06C: Consumer ownership, 04_mapping dead branch elimination, member count invariant,
               read-only separation, and performance contracts.
"""

import gzip
import hashlib
import json
import os
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import threading
import time
import unittest
import uuid
from pathlib import Path
from typing import Dict, List, Optional

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


_AMBIENT_PIPELINE_ENV_KEYS = (
    "OUTDIR",
    "LOGS_DIR",
    "CONFIG",
    "CONFIG_FILE",
    "PIPELINE_TMPDIR",
    "TMPDIR",
    "READS_DIR",
    "RAW_READS_DIR",
    "CLEAN_READS_DIR",
    "ASSEMBLY_IN",
    "BAM_DIR",
    "BAM_DIR_INPUT",
    "BAM_MANIFEST",
    "BAM_MANIFEST_INPUT",
    "JGI_DEPTH_FILE",
    "JGI_DEPTH_FILE_INPUT",
    "BINS_DIR",
    "BINS_DIR_INPUT",
)


def _clean_test_env(env_extra: Optional[Dict[str, str]] = None) -> Dict[str, str]:
    """Return an isolated subprocess environment with PYTHONDONTWRITEBYTECODE=1 and ambient pipeline vars stripped."""
    env = dict(os.environ)
    for key in _AMBIENT_PIPELINE_ENV_KEYS:
        env.pop(key, None)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if env_extra:
        env.update(env_extra)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def _run_repo_python_subprocess(
    *args: str,
    cwd: Path | str = REPO_ROOT,
    input_text: Optional[str] = None,
    env_extra: Optional[Dict[str, str]] = None,
) -> subprocess.CompletedProcess[str]:
    """Centralized repository Python subprocess helper enforcing -B and PYTHONDONTWRITEBYTECODE=1."""
    env = _clean_test_env(env_extra)
    return subprocess.run(
        [sys.executable, "-B", *args],
        input=input_text,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        cwd=str(cwd),
        env=env,
    )


def _run_bash_subprocess(
    bash_code: str,
    env_extra: Optional[Dict[str, str]] = None,
) -> subprocess.CompletedProcess[str]:
    """Run bash snippet with PYTHONDONTWRITEBYTECODE=1 and isolated /tmp OUTDIR and TMPDIR."""
    with tempfile.TemporaryDirectory(dir="/tmp", prefix="metanexus_f06_bash_") as tmp_root:
        tmp_path = Path(tmp_root)
        tmp_outdir = tmp_path / "outdir"
        tmp_tmpdir = tmp_path / "tmp"
        tmp_tmpdir.mkdir(parents=True, exist_ok=True)
        env = _clean_test_env(
            {
                "OUTDIR": str(tmp_outdir),
                "LOGS_DIR": str(tmp_outdir / "logs"),
                "TMPDIR": str(tmp_tmpdir),
            }
        )
        if env_extra:
            env.update(env_extra)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        return subprocess.run(
            ["bash", "-c", bash_code],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(tmp_path),
            env=env,
        )


from scripts.execution_plan import (
    ExecutionPlanInternalError,
    canonical_stat,
    decode_external_input_payload,
    discover_external_bins,
    parse_external_bam_manifest,
    validate_bounded_fasta,
)
from tests.test_execution_checkpoint_cycle import (
    SCRIPT_PATH,
    StubPipelineFixture as _BaseStubPipelineFixture,
    _parse_kv_manifest,
    _run_f05_bash as _base_run_f05_bash,
)


class StubPipelineFixture(_BaseStubPipelineFixture):
    """Isolated StubPipelineFixture that strips ambient OUTDIR/TMPDIR/input environment variables."""

    def build_env(
        self,
        extra_env: Optional[Dict[str, str]] = None,
        path_override: Optional[str] = None,
    ) -> Dict[str, str]:
        env = super().build_env(extra_env=None, path_override=path_override)
        for key in _AMBIENT_PIPELINE_ENV_KEYS:
            env.pop(key, None)
        env["TMPDIR"] = str(self.tmpdir)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        if extra_env:
            env.update(extra_env)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        return env


def _run_f05_bash(
    code: str,
    env: Optional[Dict[str, str]] = None,
    cwd: Optional[Path] = None,
) -> subprocess.CompletedProcess[str]:
    clean_env = dict(env) if env else {}
    for key in _AMBIENT_PIPELINE_ENV_KEYS:
        clean_env.pop(key, None)
    clean_env["PYTHONDONTWRITEBYTECODE"] = "1"
    return _base_run_f05_bash(code, env=clean_env, cwd=cwd)


def _write_executable(path: Path, content: str) -> None:
    path.write_text(content, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def _create_synthetic_bam(path: Path, size: int = 128) -> None:
    """Create a minimal synthetic BAM file of specified size."""
    path.parent.mkdir(parents=True, exist_ok=True)
    header = b"BAM\x01stub-header"
    if size < len(header):
        content = header[:size]
    else:
        content = header + b"\x00" * (size - len(header))
    path.write_bytes(content)


def _create_synthetic_bai(path: Path, size: int = 64) -> None:
    """Create a minimal synthetic BAI index file of specified size."""
    path.parent.mkdir(parents=True, exist_ok=True)
    header = b"BAI\x01stub-idx"
    if size < len(header):
        content = header[:size]
    else:
        content = header + b"\x00" * (size - len(header))
    path.write_bytes(content)


def _create_synthetic_csi(path: Path, size: int = 64) -> None:
    """Create a minimal synthetic CSI index file of specified size."""
    path.parent.mkdir(parents=True, exist_ok=True)
    header = b"CSI\x01stub-idx"
    if size < len(header):
        content = header[:size]
    else:
        content = header + b"\x00" * (size - len(header))
    path.write_bytes(content)


def _create_synthetic_fasta(path: Path, header: str = "seq1", seq: str = "ACGT" * 10) -> None:
    """Create a minimal synthetic FASTA file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f">{header}\n{seq}\n", encoding="utf-8")


# Standard flags to isolate stages under test
INACTIVE_STAGE_FLAGS: List[str] = [
    "--no-fastp",
    "--no-kraken2",
    "--no-megahit",
    "--no-mapping",
    "--no-mag-filtering",
    "--no-gtdbtk",
    "--no-coverm",
    "--no-summary",
]


# ==============================================================================
# PHASE F-06A: External BAM Manifest Parsing, Fingerprint, Adapter, Parity, Cycle
# ==============================================================================


class TestBamManifestParsing(unittest.TestCase):
    """Unit tests for parse_external_bam_manifest parsing and error handling."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06a_parse_")
        self.tmpdir = Path(self._tmp.name)
        self.manifest_path = self.tmpdir / "manifest.tsv"

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_valid_tsv_3col(self) -> None:
        bam1 = self.tmpdir / "s1.bam"
        bai1 = self.tmpdir / "s1.bam.bai"
        _create_synthetic_bam(bam1)
        _create_synthetic_bai(bai1)

        self.manifest_path.write_text(
            f"sample_id\tbam\tindex\nsample1\t{bam1.name}\t{bai1.name}\n",
            encoding="utf-8",
        )
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["method"], "metadata-v1")
        self.assertEqual(res["member_count"], 2)
        self.assertEqual(len(res["samples"]), 1)
        self.assertEqual(res["samples"][0]["sample_id"], "sample1")
        self.assertEqual(res["samples"][0]["logical_bam"], bam1.name)
        self.assertEqual(res["samples"][0]["logical_bai"], bai1.name)
        self.assertEqual(res["samples"][0]["index_format"], "bai")
        self.assertTrue(res["fingerprint"])

    def test_valid_tsv_2col_derived_bai(self) -> None:
        bam1 = self.tmpdir / "s1.bam"
        bai1 = self.tmpdir / "s1.bam.bai"
        _create_synthetic_bam(bam1)
        _create_synthetic_bai(bai1)

        self.manifest_path.write_text(
            f"sample_id\tbam\nsample1\t{bam1.name}\n",
            encoding="utf-8",
        )
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["method"], "metadata-v1")
        self.assertEqual(res["member_count"], 2)
        self.assertEqual(res["samples"][0]["logical_bai"], f"{bam1.name}.bai")
        self.assertEqual(res["samples"][0]["index_format"], "bai")

    def test_valid_tsv_3col_with_dash_index(self) -> None:
        bam1 = self.tmpdir / "s1.bam"
        bai1 = self.tmpdir / "s1.bai"
        _create_synthetic_bam(bam1)
        _create_synthetic_bai(bai1)

        self.manifest_path.write_text(
            f"sample_id\tbam\tindex\nsample1\t{bam1.name}\t-\n",
            encoding="utf-8",
        )
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["member_count"], 2)
        self.assertEqual(res["samples"][0]["logical_bai"], "s1.bai")
        self.assertEqual(res["samples"][0]["index_format"], "bai")

    def test_comments_and_blank_lines(self) -> None:
        bam1 = self.tmpdir / "s1.bam"
        bai1 = self.tmpdir / "s1.bam.bai"
        _create_synthetic_bam(bam1)
        _create_synthetic_bai(bai1)

        content = (
            "# This is a comment\n"
            "\n"
            "sample_id\tbam\tindex\t\n"
            "# Another comment\n"
            f"sample1\t{bam1.name}\t{bai1.name}\t\n"
            "\n"
        )
        self.manifest_path.write_text(content, encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["member_count"], 2)

    def test_relative_paths_resolved_against_manifest_dir(self) -> None:
        sub = self.tmpdir / "nested" / "manifest_dir"
        sub.mkdir(parents=True)
        bam = sub / "reads.bam"
        bai = sub / "reads.bam.bai"
        _create_synthetic_bam(bam)
        _create_synthetic_bai(bai)

        mpath = sub / "manifest.tsv"
        mpath.write_text("sample_id\tbam\tindex\ns1\treads.bam\treads.bam.bai\n", encoding="utf-8")

        res = parse_external_bam_manifest(str(mpath))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["samples"][0]["logical_bam"], "reads.bam")
        self.assertEqual(res["samples"][0]["physical_bam"], str(bam))
        self.assertEqual(res["samples"][0]["physical_bai"], str(bai))

    def test_absolute_paths(self) -> None:
        bam = self.tmpdir / "abs.bam"
        bai = self.tmpdir / "abs.bai"
        _create_synthetic_bam(bam)
        _create_synthetic_bai(bai)

        self.manifest_path.write_text(
            f"sample_id\tbam\tindex\ns1\t{bam.resolve()}\t{bai.resolve()}\n",
            encoding="utf-8",
        )
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["samples"][0]["logical_bam"], str(bam.resolve()))

    def test_missing_manifest_file(self) -> None:
        missing = self.tmpdir / "nonexistent.tsv"
        res = parse_external_bam_manifest(str(missing))
        self.assertEqual(res["status"], "unavailable")
        self.assertEqual(res["diagnostic_code"], "manifest-missing")

    def test_directory_as_bam_manifest(self) -> None:
        res = parse_external_bam_manifest(str(self.tmpdir))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "manifest-invalid")

    def test_empty_manifest_file(self) -> None:
        self.manifest_path.write_text("", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "manifest-empty")

    def test_manifest_no_records(self) -> None:
        self.manifest_path.write_text("# Only comments\n# In this file\n", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "manifest-empty")

    def test_invalid_header(self) -> None:
        self.manifest_path.write_text("colA\tcolB\ns1\tb1.bam\n", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "manifest-header")

    def test_invalid_delimiter_or_columns(self) -> None:
        self.manifest_path.write_text("sample_id,bam\ns1,b1.bam\n", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "manifest-header")

    def test_duplicate_sample_id(self) -> None:
        b1 = self.tmpdir / "s1.bam"; _create_synthetic_bam(b1)
        i1 = self.tmpdir / "s1.bam.bai"; _create_synthetic_bai(i1)
        b2 = self.tmpdir / "s2.bam"; _create_synthetic_bam(b2)
        i2 = self.tmpdir / "s2.bam.bai"; _create_synthetic_bai(i2)
        content = (
            "sample_id\tbam\tindex\n"
            f"sample1\t{b1.name}\t{i1.name}\n"
            f"sample1\t{b2.name}\t{i2.name}\n"
        )
        self.manifest_path.write_text(content, encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "manifest-invalid")
        self.assertIn("Duplicate sample ID", res["error_message"])

    def test_duplicate_logical_bam(self) -> None:
        b1 = self.tmpdir / "s1.bam"; _create_synthetic_bam(b1)
        i1 = self.tmpdir / "s1.bam.bai"; _create_synthetic_bai(i1)
        content = (
            "sample_id\tbam\tindex\n"
            f"sample1\t{b1.name}\t{i1.name}\n"
            f"sample2\t{b1.name}\t{i1.name}\n"
        )
        self.manifest_path.write_text(content, encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "manifest-invalid")
        self.assertIn("Duplicate logical BAM", res["error_message"])

    def test_missing_bam_file(self) -> None:
        i1 = self.tmpdir / "s1.bam.bai"; _create_synthetic_bai(i1)
        self.manifest_path.write_text(f"sample_id\tbam\tindex\ns1\tmissing.bam\t{i1.name}\n", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "bam-missing")

    def test_broken_symlink_bam(self) -> None:
        broken_link = self.tmpdir / "broken.bam"
        broken_link.symlink_to(self.tmpdir / "nonexistent.bam")
        i1 = self.tmpdir / "s1.bam.bai"; _create_synthetic_bai(i1)
        self.manifest_path.write_text(f"sample_id\tbam\tindex\ns1\t{broken_link.name}\t{i1.name}\n", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "bam-invalid")

    def test_directory_as_bam(self) -> None:
        dir_bam = self.tmpdir / "dir.bam"
        dir_bam.mkdir()
        i1 = self.tmpdir / "s1.bam.bai"; _create_synthetic_bai(i1)
        self.manifest_path.write_text(f"sample_id\tbam\tindex\ns1\t{dir_bam.name}\t{i1.name}\n", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "bam-invalid")

    def test_duplicate_physical_bam_via_symlink(self) -> None:
        real_bam = self.tmpdir / "real.bam"; _create_synthetic_bam(real_bam)
        sym_bam = self.tmpdir / "link.bam"
        sym_bam.symlink_to(real_bam)
        i1 = self.tmpdir / "s1.bam.bai"; _create_synthetic_bai(i1)
        i2 = self.tmpdir / "s2.bam.bai"; _create_synthetic_bai(i2)
        content = (
            "sample_id\tbam\tindex\n"
            f"sample1\t{real_bam.name}\t{i1.name}\n"
            f"sample2\t{sym_bam.name}\t{i2.name}\n"
        )
        self.manifest_path.write_text(content, encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "duplicate-physical-bam")

    def test_missing_declared_bai(self) -> None:
        b1 = self.tmpdir / "s1.bam"; _create_synthetic_bam(b1)
        self.manifest_path.write_text(f"sample_id\tbam\tindex\ns1\t{b1.name}\tmissing.bai\n", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "bai-missing")

    def test_missing_derived_bai(self) -> None:
        b1 = self.tmpdir / "s1.bam"; _create_synthetic_bam(b1)
        self.manifest_path.write_text(f"sample_id\tbam\ns1\t{b1.name}\n", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "bai-missing")

    def test_zero_byte_bam(self) -> None:
        b1 = self.tmpdir / "s1.bam"; b1.write_bytes(b"")
        i1 = self.tmpdir / "s1.bam.bai"; _create_synthetic_bai(i1)
        self.manifest_path.write_text(f"sample_id\tbam\tindex\ns1\t{b1.name}\t{i1.name}\n", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "bam-invalid")

    def test_zero_byte_bai(self) -> None:
        b1 = self.tmpdir / "s1.bam"; _create_synthetic_bam(b1)
        i1 = self.tmpdir / "s1.bam.bai"; i1.write_bytes(b"")
        self.manifest_path.write_text(f"sample_id\tbam\tindex\ns1\t{b1.name}\t{i1.name}\n", encoding="utf-8")
        res = parse_external_bam_manifest(str(self.manifest_path))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "bai-invalid")


class TestBamManifestFingerprint(unittest.TestCase):
    """Unit tests for external BAM manifest canonical fingerprinting properties."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06a_fp_")
        self.tmpdir = Path(self._tmp.name)
        self.b1 = self.tmpdir / "s1.bam"; _create_synthetic_bam(self.b1, size=200)
        self.i1 = self.tmpdir / "s1.bam.bai"; _create_synthetic_bai(self.i1, size=100)
        self.b2 = self.tmpdir / "s2.bam"; _create_synthetic_bam(self.b2, size=300)
        self.i2 = self.tmpdir / "s2.bam.bai"; _create_synthetic_bai(self.i2, size=150)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_canonical_ordering_invariant_to_row_order(self) -> None:
        m1 = self.tmpdir / "m1.tsv"
        m1.write_text(
            f"sample_id\tbam\tindex\nsampleA\t{self.b1.name}\t{self.i1.name}\nsampleB\t{self.b2.name}\t{self.i2.name}\n",
            encoding="utf-8",
        )
        m2 = self.tmpdir / "m2.tsv"
        m2.write_text(
            f"sample_id\tbam\tindex\nsampleB\t{self.b2.name}\t{self.i2.name}\nsampleA\t{self.b1.name}\t{self.i1.name}\n",
            encoding="utf-8",
        )
        r1 = parse_external_bam_manifest(str(m1))
        r2 = parse_external_bam_manifest(str(m2))
        self.assertEqual(r1["fingerprint"], r2["fingerprint"])
        self.assertEqual(r1["canonical_serialization"], r2["canonical_serialization"])

    def test_manifest_file_mtime_does_not_change_fingerprint(self) -> None:
        m = self.tmpdir / "m.tsv"
        m.write_text(f"sample_id\tbam\tindex\nsampleA\t{self.b1.name}\t{self.i1.name}\n", encoding="utf-8")
        r1 = parse_external_bam_manifest(str(m))
        now_ns = time.time_ns() + 10_000_000_000
        os.utime(m, ns=(now_ns, now_ns))
        r2 = parse_external_bam_manifest(str(m))
        self.assertEqual(r1["fingerprint"], r2["fingerprint"])

    def test_bam_metadata_mutation_changes_fingerprint(self) -> None:
        m = self.tmpdir / "m.tsv"
        m.write_text(f"sample_id\tbam\tindex\nsampleA\t{self.b1.name}\t{self.i1.name}\n", encoding="utf-8")
        r1 = parse_external_bam_manifest(str(m))
        now_ns = time.time_ns() + 15_000_000_000
        os.utime(self.b1, ns=(now_ns, now_ns))
        r2 = parse_external_bam_manifest(str(m))
        self.assertNotEqual(r1["fingerprint"], r2["fingerprint"])

    def test_bai_metadata_mutation_changes_fingerprint(self) -> None:
        m = self.tmpdir / "m.tsv"
        m.write_text(f"sample_id\tbam\tindex\nsampleA\t{self.b1.name}\t{self.i1.name}\n", encoding="utf-8")
        r1 = parse_external_bam_manifest(str(m))
        now_ns = time.time_ns() + 15_000_000_000
        os.utime(self.i1, ns=(now_ns, now_ns))
        r2 = parse_external_bam_manifest(str(m))
        self.assertNotEqual(r1["fingerprint"], r2["fingerprint"])

    def test_bam_size_change_changes_fingerprint(self) -> None:
        m = self.tmpdir / "m.tsv"
        m.write_text(f"sample_id\tbam\tindex\nsampleA\t{self.b1.name}\t{self.i1.name}\n", encoding="utf-8")
        r1 = parse_external_bam_manifest(str(m))
        with open(self.b1, "ab") as f:
            f.write(b"\x00" * 64)
        r2 = parse_external_bam_manifest(str(m))
        self.assertNotEqual(r1["fingerprint"], r2["fingerprint"])

    def test_payload_bytes_not_read(self) -> None:
        m = self.tmpdir / "m.tsv"
        m.write_text(f"sample_id\tbam\tindex\nsampleA\t{self.b1.name}\t{self.i1.name}\n", encoding="utf-8")
        st1 = self.b1.stat()
        r1 = parse_external_bam_manifest(str(m))

        payload = b"X" * st1.st_size
        self.b1.write_bytes(payload)
        os.utime(self.b1, ns=(st1.st_atime_ns, st1.st_mtime_ns))

        r2 = parse_external_bam_manifest(str(m))
        self.assertEqual(r1["fingerprint"], r2["fingerprint"])
        self.assertTrue(r1["canonical_serialization"].startswith("metadata-v1\n"))

    def test_moving_relative_manifest_and_members_together_preserves_identity(self) -> None:
        dir1 = self.tmpdir / "dir1"
        dir2 = self.tmpdir / "dir2"
        dir1.mkdir(); dir2.mkdir()

        b_src = dir1 / "s1.bam"; _create_synthetic_bam(b_src, size=256)
        i_src = dir1 / "s1.bam.bai"; _create_synthetic_bai(i_src, size=64)
        m_src = dir1 / "manifest.tsv"
        m_src.write_text("sample_id\tbam\tindex\ns1\ts1.bam\ts1.bam.bai\n", encoding="utf-8")

        b_dst = dir2 / "s1.bam"; _create_synthetic_bam(b_dst, size=256)
        i_dst = dir2 / "s1.bam.bai"; _create_synthetic_bai(i_dst, size=64)
        m_dst = dir2 / "manifest.tsv"
        m_dst.write_text("sample_id\tbam\tindex\ns1\ts1.bam\ts1.bam.bai\n", encoding="utf-8")

        # Equalize timestamps
        fixed_ns = 1_700_000_000_000_000_000
        os.utime(b_src, ns=(fixed_ns, fixed_ns))
        os.utime(i_src, ns=(fixed_ns, fixed_ns))
        os.utime(b_dst, ns=(fixed_ns, fixed_ns))
        os.utime(i_dst, ns=(fixed_ns, fixed_ns))

        r1 = parse_external_bam_manifest(str(m_src))
        r2 = parse_external_bam_manifest(str(m_dst))
        self.assertEqual(r1["fingerprint"], r2["fingerprint"])

    def test_changing_cwd_for_same_resolved_manifest_preserves_identity(self) -> None:
        m = self.tmpdir / "m.tsv"
        m.write_text(f"sample_id\tbam\tindex\ns1\t{self.b1.name}\t{self.i1.name}\n", encoding="utf-8")
        r1 = parse_external_bam_manifest(str(m.resolve()))

        old_cwd = os.getcwd()
        try:
            os.chdir(str(self.tmpdir))
            r2 = parse_external_bam_manifest(str(m.resolve()))
            self.assertEqual(r1["fingerprint"], r2["fingerprint"])
        finally:
            os.chdir(old_cwd)

    def test_equivalent_symlink_targets_under_different_absolute_roots_preserve_identity(self) -> None:
        root_a = self.tmpdir / "root_a"; root_a.mkdir()
        root_b = self.tmpdir / "root_b"; root_b.mkdir()
        t_a = root_a / "real_target.bam"; _create_synthetic_bam(t_a, size=512)
        t_b = root_b / "real_target.bam"; _create_synthetic_bam(t_b, size=512)
        idx_a = root_a / "real_target.bam.bai"; _create_synthetic_bai(idx_a, size=128)
        idx_b = root_b / "real_target.bam.bai"; _create_synthetic_bai(idx_b, size=128)

        fixed_ns = 1_710_000_000_000_000_000
        os.utime(t_a, ns=(fixed_ns, fixed_ns))
        os.utime(t_b, ns=(fixed_ns, fixed_ns))
        os.utime(idx_a, ns=(fixed_ns, fixed_ns))
        os.utime(idx_b, ns=(fixed_ns, fixed_ns))

        dir1 = self.tmpdir / "manifest_dir1"; dir1.mkdir()
        dir2 = self.tmpdir / "manifest_dir2"; dir2.mkdir()
        (dir1 / "s1.bam").symlink_to(t_a)
        (dir1 / "s1.bam.bai").symlink_to(idx_a)
        (dir2 / "s1.bam").symlink_to(t_b)
        (dir2 / "s1.bam.bai").symlink_to(idx_b)

        m1 = dir1 / "manifest.tsv"
        m1.write_text("sample_id\tbam\tindex\ns1\ts1.bam\ts1.bam.bai\n", encoding="utf-8")
        m2 = dir2 / "manifest.tsv"
        m2.write_text("sample_id\tbam\tindex\ns1\ts1.bam\ts1.bam.bai\n", encoding="utf-8")

        r1 = parse_external_bam_manifest(str(m1))
        r2 = parse_external_bam_manifest(str(m2))
        self.assertEqual(r1["fingerprint"], r2["fingerprint"])

    def test_absolute_manifest_declarations_remain_mount_sensitive(self) -> None:
        mount_a = self.tmpdir / "mount_a"; mount_a.mkdir()
        mount_b = self.tmpdir / "mount_b"; mount_b.mkdir()
        b_a = mount_a / "s1.bam"; _create_synthetic_bam(b_a, size=256)
        i_a = mount_a / "s1.bam.bai"; _create_synthetic_bai(i_a, size=64)
        b_b = mount_b / "s1.bam"; _create_synthetic_bam(b_b, size=256)
        i_b = mount_b / "s1.bam.bai"; _create_synthetic_bai(i_b, size=64)

        fixed_ns = 1_720_000_000_000_000_000
        os.utime(b_a, ns=(fixed_ns, fixed_ns))
        os.utime(i_a, ns=(fixed_ns, fixed_ns))
        os.utime(b_b, ns=(fixed_ns, fixed_ns))
        os.utime(i_b, ns=(fixed_ns, fixed_ns))

        m1 = self.tmpdir / "m_abs1.tsv"
        m1.write_text(f"sample_id\tbam\tindex\ns1\t{b_a.resolve()}\t{i_a.resolve()}\n", encoding="utf-8")
        m2 = self.tmpdir / "m_abs2.tsv"
        m2.write_text(f"sample_id\tbam\tindex\ns1\t{b_b.resolve()}\t{i_b.resolve()}\n", encoding="utf-8")

        r1 = parse_external_bam_manifest(str(m1))
        r2 = parse_external_bam_manifest(str(m2))
        self.assertNotEqual(r1["fingerprint"], r2["fingerprint"])

    def test_index_format_explicit_bai_and_csi(self) -> None:
        b1 = self.tmpdir / "c1.bam"; _create_synthetic_bam(b1)
        csi1 = self.tmpdir / "c1.bam.csi"; _create_synthetic_csi(csi1)
        m = self.tmpdir / "m_csi.tsv"
        m.write_text(f"sample_id\tbam\tindex\ns1\t{b1.name}\t{csi1.name}\n", encoding="utf-8")

        res = parse_external_bam_manifest(str(m))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["samples"][0]["index_format"], "csi")
        self.assertIn("format=csi", res["canonical_serialization"])
        self.assertIn("role=index|index_format=csi", res["canonical_serialization"])

    def test_index_format_derived_bai_and_csi_fallback(self) -> None:
        b1 = self.tmpdir / "derived_csi.bam"; _create_synthetic_bam(b1)
        csi1 = self.tmpdir / "derived_csi.bam.csi"; _create_synthetic_csi(csi1)
        # Omit index column -> derived search should find .csi
        m = self.tmpdir / "m_derived.tsv"
        m.write_text(f"sample_id\tbam\ns1\t{b1.name}\n", encoding="utf-8")

        res = parse_external_bam_manifest(str(m))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["samples"][0]["index_format"], "csi")

    def test_bai_to_csi_invalidation_changes_fingerprint_when_size_and_mtime_match(self) -> None:
        b1 = self.tmpdir / "same.bam"; _create_synthetic_bam(b1, size=300)
        bai = self.tmpdir / "same.bam.bai"; _create_synthetic_bai(bai, size=100)
        csi = self.tmpdir / "same.bam.csi"; _create_synthetic_csi(csi, size=100)

        fixed_ns = 1_730_000_000_000_000_000
        os.utime(bai, ns=(fixed_ns, fixed_ns))
        os.utime(csi, ns=(fixed_ns, fixed_ns))

        m1 = self.tmpdir / "m_bai.tsv"
        m1.write_text(f"sample_id\tbam\tindex\ns1\t{b1.name}\t{bai.name}\n", encoding="utf-8")
        m2 = self.tmpdir / "m_csi.tsv"
        m2.write_text(f"sample_id\tbam\tindex\ns1\t{b1.name}\t{csi.name}\n", encoding="utf-8")

        r1 = parse_external_bam_manifest(str(m1))
        r2 = parse_external_bam_manifest(str(m2))
        self.assertNotEqual(r1["fingerprint"], r2["fingerprint"])

    def test_unsupported_index_extension_failure(self) -> None:
        b1 = self.tmpdir / "s1.bam"; _create_synthetic_bam(b1)
        bad_idx = self.tmpdir / "s1.bam.idx"; bad_idx.write_bytes(b"bad")
        m = self.tmpdir / "m_bad_idx.tsv"
        m.write_text(f"sample_id\tbam\tindex\ns1\t{b1.name}\t{bad_idx.name}\n", encoding="utf-8")

        res = parse_external_bam_manifest(str(m))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "bai-invalid")


class TestBamManifestBashAdapter(unittest.TestCase):
    """Verify that the production Bash adapter parse_external_bam_manifest correctly invokes Python."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06a_adapter_")
        self.tmpdir = Path(self._tmp.name)
        self.b1 = self.tmpdir / "s1.bam"; _create_synthetic_bam(self.b1, size=200)
        self.i1 = self.tmpdir / "s1.bam.bai"; _create_synthetic_bai(self.i1, size=100)
        self.manifest_path = self.tmpdir / "manifest.tsv"
        self.manifest_path.write_text(f"sample_id\tbam\tindex\nsample1\t{self.b1.name}\t{self.i1.name}\n", encoding="utf-8")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_bash_adapter_resolves_valid_manifest(self) -> None:
        py_res = parse_external_bam_manifest(str(self.manifest_path))

        bash_code = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
parse_external_bam_manifest "{self.manifest_path}" st meth fp cnt rsn diag msg
rc=$?
echo "RC=$rc"
echo "STATUS=$st|METHOD=$meth|FP=$fp|COUNT=$cnt|DIAG=$diag"
echo "BAM=${{ACTIVE_BAMS[0]}}"
echo "BAI=${{ACTIVE_BAM_INDEXES[0]}}"
echo "SAMPLE=${{ACTIVE_BAM_SAMPLE_IDS[0]}}"
"""
        res = _run_bash_subprocess(bash_code)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("RC=0", res.stdout)
        self.assertIn(f"STATUS=resolved|METHOD=metadata-v1|FP={py_res['fingerprint']}|COUNT=2", res.stdout)
        self.assertIn(f"BAM={self.b1}", res.stdout)
        self.assertIn(f"BAI={self.i1}", res.stdout)
        self.assertIn("SAMPLE=sample1", res.stdout)

    def test_bash_adapter_handles_invalid_manifest(self) -> None:
        missing = self.tmpdir / "missing.tsv"
        bash_code = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
rc=0
parse_external_bam_manifest "{missing}" st meth fp cnt rsn diag msg || rc=$?
echo "RC=$rc"
echo "STATUS=$st|DIAG=$diag"
"""
        res = _run_bash_subprocess(bash_code)
        self.assertEqual(res.returncode, 0)
        self.assertIn("RC=1", res.stdout)
        self.assertIn("STATUS=unavailable|DIAG=manifest-missing", res.stdout)


class TestBamManifestModeParity(unittest.TestCase):
    """Verify mode parity among plan, dry-run, and normal execution for BAM manifest."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06a_parity_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

        self.bam_dir = self.fx.root / "bams"
        self.bam_dir.mkdir(parents=True, exist_ok=True)
        self.bam1 = self.bam_dir / "sample1.bam"
        self.bai1 = self.bam_dir / "sample1.bam.bai"
        _create_synthetic_bam(self.bam1)
        _create_synthetic_bai(self.bai1)

        self.manifest_path = self.bam_dir / "manifest.tsv"
        self.manifest_path.write_text(
            f"sample_id\tbam\tindex\nsample1\t{self.bam1.name}\t{self.bai1.name}\n",
            encoding="utf-8",
        )

        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_bam_manifest_mode_parity(self) -> None:
        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--binners", "comebin",
            "--comebin-device", "cpu",
            "--bam-manifest", str(self.manifest_path),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        direct_res = parse_external_bam_manifest(str(self.manifest_path))

        # 1. Plan mode
        plan_cmd = ["--plan", "--plan-format", "json"] + args
        res_plan = self.fx.run_cli(plan_cmd)
        self.assertEqual(res_plan.returncode, 0, f"Plan failed: {res_plan.stderr}")
        plan_doc = json.loads(res_plan.stdout)
        stages = {s["stage_id"]: s for s in plan_doc["plan"]}
        comebin_stage = stages["05c_comebin"]
        self.assertEqual(comebin_stage["input_status"], "available")
        self.assertEqual(comebin_stage["planned_action"], "run")

        # 2. Dry-run mode
        dry_cmd = ["--dry-run"] + args
        res_dry = self.fx.run_cli(dry_cmd)
        self.assertEqual(res_dry.returncode, 0, f"Dry-run failed: {res_dry.stderr}")

        # 3. Direct verification of bash lifecycle variables across modes
        code = f"""
COVERAGE_SOURCE="external"
BAM_MANIFEST_INPUT="{self.manifest_path}"
BAM_MANIFEST_ACTIVE="{self.manifest_path}"
ASSEMBLY_IN="{self.assembly_fa}"
RUN_MEGAHIT="false"
st="" fp="" meth="" cnt="" diag="" msg=""
resolve_stage_external_input 05c_comebin st fp meth cnt diag msg
echo "STATUS=$st|METHOD=$meth|FP=$fp|COUNT=$cnt"
"""
        res_bash = _run_f05_bash(code, env=self.fx.build_env())
        self.assertEqual(res_bash.returncode, 0, res_bash.stderr)
        self.assertIn(
            f"STATUS=resolved|METHOD=metadata-v1|FP={direct_res['fingerprint']}|COUNT=2",
            res_bash.stdout,
        )


class TestBamManifestCheckpointCycle(unittest.TestCase):
    """Verify BAM manifest Run 1 execution, plan reuse, dry-run reuse, Run 2 reuse, and invalidation."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06a_ckpt_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

        self.bam_dir = self.fx.root / "bams"
        self.bam_dir.mkdir(parents=True, exist_ok=True)
        self.bam1 = self.bam_dir / "sample1.bam"
        self.bai1 = self.bam_dir / "sample1.bam.bai"
        _create_synthetic_bam(self.bam1)
        _create_synthetic_bai(self.bai1)

        self.manifest_path = self.bam_dir / "manifest.tsv"
        self.manifest_path.write_text(
            f"sample_id\tbam\tindex\nsample1\t{self.bam1.name}\t{self.bai1.name}\n",
            encoding="utf-8",
        )

        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_bam_manifest_checkpoint_lifecycle(self) -> None:
        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--binners", "comebin",
            "--comebin-device", "cpu",
            "--bam-manifest", str(self.manifest_path),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        # Run 1: execution
        res1 = self.fx.run_cli(args)
        self.assertEqual(res1.returncode, 0, f"Run 1 failed: {res1.stderr}")
        self.assertTrue((self.fx.outdir / ".checkpoints" / "05c_comebin.done").is_file())
        self.assertTrue((self.fx.outdir / ".checkpoints" / "05c_comebin.config").is_file())

        cfg = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "05c_comebin.config")
        self.assertEqual(cfg.get("external_input_status"), "resolved")
        self.assertEqual(cfg.get("external_input_method"), "metadata-v1")
        self.assertRegex(cfg.get("external_input_fingerprint", ""), r"^[0-9a-f]{64}$")
        self.assertEqual(cfg.get("external_input_member_count"), "2")

        # Plan mode: reports reused
        res_plan = self.fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(res_plan.returncode, 0)
        plan_doc = json.loads(res_plan.stdout)
        stages = {s["stage_id"]: s for s in plan_doc["plan"]}
        self.assertEqual(stages["05c_comebin"]["planned_action"], "reuse")
        self.assertEqual(stages["05c_comebin"]["reason_code"], "checkpoint-valid")

        # Dry-run: reports reused
        res_dry = self.fx.run_cli(["--dry-run"] + args)
        self.assertEqual(res_dry.returncode, 0)

        # Run 2: executes 0 actions for comebin
        self.fx.clear_stub_log()
        res2 = self.fx.run_cli(args)
        self.assertEqual(res2.returncode, 0)
        self.assertNotIn("comebin", self.fx.stub_invocations())

        # Invalidation: touch BAM file
        now_ns = time.time_ns() + 20_000_000_000
        os.utime(self.bam1, ns=(now_ns, now_ns))

        res_plan2 = self.fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(res_plan2.returncode, 0)
        plan_doc2 = json.loads(res_plan2.stdout)
        stages2 = {s["stage_id"]: s for s in plan_doc2["plan"]}
        self.assertEqual(stages2["05c_comebin"]["planned_action"], "run")
        self.assertEqual(stages2["05c_comebin"]["reason_code"], "input-fingerprint-changed")


# ==============================================================================
# PHASE F-06B: External Bins Discovery, FASTA Contract, Fingerprint, Adapter, Parity, Cycle
# ==============================================================================


class TestExternalBinsDiscovery(unittest.TestCase):
    """Unit tests for discover_external_bins file discovery rules."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06b_bins_")
        self.bins_dir = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_valid_bins_directory(self) -> None:
        _create_synthetic_fasta(self.bins_dir / "bin_01.fa")
        _create_synthetic_fasta(self.bins_dir / "bin_02.fna")
        _create_synthetic_fasta(self.bins_dir / "bin_03.fasta")

        res = discover_external_bins(str(self.bins_dir))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["method"], "metadata-v1")
        self.assertEqual(res["member_count"], 3)
        self.assertEqual(len(res["bins"]), 3)
        self.assertEqual([b["logical_path"] for b in res["bins"]], ["bin_01.fa", "bin_02.fna", "bin_03.fasta"])

    def test_case_sensitivity(self) -> None:
        _create_synthetic_fasta(self.bins_dir / "bin_01.fa")
        _create_synthetic_fasta(self.bins_dir / "bin_02.FA")
        _create_synthetic_fasta(self.bins_dir / "bin_03.Fasta")

        res = discover_external_bins(str(self.bins_dir))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["member_count"], 1)
        self.assertEqual([b["logical_path"] for b in res["bins"]], ["bin_01.fa"])

    def test_skipping_hidden_and_irrelevant_files(self) -> None:
        _create_synthetic_fasta(self.bins_dir / "bin_01.fa")
        _create_synthetic_fasta(self.bins_dir / ".hidden_bin.fa")
        (self.bins_dir / "readme.txt").write_text("irrelevant", encoding="utf-8")

        res = discover_external_bins(str(self.bins_dir))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["member_count"], 1)
        self.assertEqual(res["bins"][0]["logical_path"], "bin_01.fa")

    def test_non_recursive_discovery(self) -> None:
        _create_synthetic_fasta(self.bins_dir / "top_level.fa")
        subdir = self.bins_dir / "nested"
        subdir.mkdir()
        _create_synthetic_fasta(subdir / "nested.fa")

        res = discover_external_bins(str(self.bins_dir))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["member_count"], 1)
        self.assertEqual(res["bins"][0]["logical_path"], "top_level.fa")

    def test_missing_bins_directory(self) -> None:
        missing = self.bins_dir / "nonexistent"
        res = discover_external_bins(str(missing))
        self.assertEqual(res["status"], "unavailable")
        self.assertEqual(res["diagnostic_code"], "bins-directory-missing")

    def test_empty_bins_directory(self) -> None:
        res = discover_external_bins(str(self.bins_dir))
        self.assertEqual(res["status"], "unavailable")
        self.assertEqual(res["diagnostic_code"], "no-bin-fasta-files")

    def test_bins_dir_only_zero_byte_fastas(self) -> None:
        (self.bins_dir / "bin1.fa").write_bytes(b"")
        res = discover_external_bins(str(self.bins_dir))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "invalid-bin-fasta")

    def test_broken_symlink_in_bins(self) -> None:
        (self.bins_dir / "bin1.fa").symlink_to(self.bins_dir / "nonexistent.fa")
        res = discover_external_bins(str(self.bins_dir))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "invalid-bin-fasta")

    def test_valid_symlink_in_bins(self) -> None:
        outside_tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06b_outside_")
        self.addCleanup(outside_tmp.cleanup)
        outside_dir = Path(outside_tmp.name)
        target = outside_dir / "external_real_target_secret.fa"
        _create_synthetic_fasta(target)
        (self.bins_dir / "link.fa").symlink_to(target)

        res = discover_external_bins(str(self.bins_dir))
        self.assertEqual(res["status"], "resolved")
        self.assertEqual(res["method"], "metadata-v1")
        self.assertEqual(res["member_count"], 1)
        self.assertEqual(res["bins"][0]["logical_path"], "link.fa")
        self.assertEqual(res["bins"][0]["type"], "symlink")
        self.assertNotIn("external_real_target_secret", res["canonical_serialization"])
        self.assertIn("path=link.fa|", res["canonical_serialization"])

    def test_duplicate_physical_bins(self) -> None:
        real1 = self.bins_dir / "real1.fa"; _create_synthetic_fasta(real1)
        link1 = self.bins_dir / "link1.fa"
        link1.symlink_to(real1)

        res = discover_external_bins(str(self.bins_dir))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "duplicate-physical-bins")


class TestExternalBinsFastaContract(unittest.TestCase):
    """Unit tests for bounded prefix FASTA IUPAC alphabet validation contract."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06b_fasta_")
        self.tmpdir = Path(self._tmp.name)
        self.fasta_path = self.tmpdir / "bin.fa"

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_fasta_canonical_dna(self) -> None:
        self.fasta_path.write_text(">contig1\nACGTACGT\nACGT\n", encoding="utf-8")
        ok, diag, msg = validate_bounded_fasta(str(self.fasta_path))
        self.assertTrue(ok)

    def test_fasta_lowercase(self) -> None:
        self.fasta_path.write_text(">contig1\nacgtacgt\n", encoding="utf-8")
        ok, diag, msg = validate_bounded_fasta(str(self.fasta_path))
        self.assertTrue(ok)

    def test_fasta_n(self) -> None:
        self.fasta_path.write_text(">contig1\nNNNNACGTnnnn\n", encoding="utf-8")
        ok, diag, msg = validate_bounded_fasta(str(self.fasta_path))
        self.assertTrue(ok)

    def test_fasta_all_ambiguous_iupac_symbols(self) -> None:
        # IUPAC nucleotide code: ACGTURYSWKMBDHVN
        seq = "ACGTURYSWKMBDHVNacgturyswkmbdhvn"
        self.fasta_path.write_text(f">contig1\n{seq}\n", encoding="utf-8")
        ok, diag, msg = validate_bounded_fasta(str(self.fasta_path))
        self.assertTrue(ok)

    def test_fasta_uracil(self) -> None:
        self.fasta_path.write_text(">contig1\nACGUacgu\n", encoding="utf-8")
        ok, diag, msg = validate_bounded_fasta(str(self.fasta_path))
        self.assertTrue(ok)

    def test_fasta_invalid_digits_rejected(self) -> None:
        self.fasta_path.write_text(">contig1\nACGT123ACGT\n", encoding="utf-8")
        ok, diag, msg = validate_bounded_fasta(str(self.fasta_path))
        self.assertFalse(ok)
        self.assertEqual(diag, "invalid-bin-fasta")
        self.assertIn("Invalid character", msg)

    def test_fasta_invalid_punctuation_rejected(self) -> None:
        self.fasta_path.write_text(">contig1\nACGT-ACGT\n", encoding="utf-8")
        ok, diag, msg = validate_bounded_fasta(str(self.fasta_path))
        self.assertFalse(ok)
        self.assertEqual(diag, "invalid-bin-fasta")

    def test_fasta_missing_sequence_rejected(self) -> None:
        self.fasta_path.write_text(">contig1\n>contig2\n", encoding="utf-8")
        ok, diag, msg = validate_bounded_fasta(str(self.fasta_path))
        self.assertFalse(ok)
        self.assertEqual(diag, "invalid-bin-fasta")
        self.assertIn("No sequence line found", msg)

    def test_fasta_boundary_valid_sequence(self) -> None:
        # Create a header of 60,000 bytes followed by valid sequence within 65,536 bytes
        header = ">" + ("A" * 60000) + "\n"
        seq = "ACGT\n"
        self.fasta_path.write_text(header + seq, encoding="utf-8")
        ok, diag, msg = validate_bounded_fasta(str(self.fasta_path))
        self.assertTrue(ok)

    def test_fasta_sequence_beyond_boundary_rejected(self) -> None:
        # Create a header of 70,000 bytes so no sequence is in first 65,536 bytes
        header = ">" + ("A" * 70000) + "\n"
        seq = "ACGT\n"
        self.fasta_path.write_text(header + seq, encoding="utf-8")
        ok, diag, msg = validate_bounded_fasta(str(self.fasta_path))
        self.assertFalse(ok)
        self.assertEqual(diag, "invalid-bin-fasta")


class TestExternalBinsFingerprint(unittest.TestCase):
    """Unit tests for external bins canonical fingerprinting properties."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06b_fp_")
        self.bins_dir = Path(self._tmp.name)
        self.b1 = self.bins_dir / "bin_a.fa"; _create_synthetic_fasta(self.b1, header="a")
        self.b2 = self.bins_dir / "bin_b.fa"; _create_synthetic_fasta(self.b2, header="b")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_canonical_ordering_by_filename(self) -> None:
        res = discover_external_bins(str(self.bins_dir))
        self.assertEqual([b["logical_path"] for b in res["bins"]], ["bin_a.fa", "bin_b.fa"])
        self.assertTrue(res["canonical_serialization"].startswith("metadata-v1\nexternal-bins\nmember_count=2\n"))

    def test_directory_mtime_invariant(self) -> None:
        r1 = discover_external_bins(str(self.bins_dir))
        now_ns = time.time_ns() + 10_000_000_000
        os.utime(self.bins_dir, ns=(now_ns, now_ns))
        r2 = discover_external_bins(str(self.bins_dir))
        self.assertEqual(r1["fingerprint"], r2["fingerprint"])

    def test_bin_mtime_mutation_changes_fingerprint(self) -> None:
        r1 = discover_external_bins(str(self.bins_dir))
        now_ns = time.time_ns() + 12_000_000_000
        os.utime(self.b1, ns=(now_ns, now_ns))
        r2 = discover_external_bins(str(self.bins_dir))
        self.assertNotEqual(r1["fingerprint"], r2["fingerprint"])

    def test_bin_size_change_changes_fingerprint(self) -> None:
        r1 = discover_external_bins(str(self.bins_dir))
        with open(self.b1, "a", encoding="utf-8") as f:
            f.write("ACGT\n")
        r2 = discover_external_bins(str(self.bins_dir))
        self.assertNotEqual(r1["fingerprint"], r2["fingerprint"])

    def test_bin_add_or_remove_changes_fingerprint_and_count(self) -> None:
        r1 = discover_external_bins(str(self.bins_dir))
        b3 = self.bins_dir / "bin_c.fa"
        _create_synthetic_fasta(b3, header="c")
        r2 = discover_external_bins(str(self.bins_dir))
        self.assertNotEqual(r1["fingerprint"], r2["fingerprint"])
        self.assertEqual(r2["member_count"], 3)

    def test_moving_bins_root_preserves_identity(self) -> None:
        dir1 = self.bins_dir / "root1"; dir1.mkdir()
        dir2 = self.bins_dir / "root2"; dir2.mkdir()
        b1_1 = dir1 / "bin1.fa"; _create_synthetic_fasta(b1_1, header="b1", seq="ACGTACGT")
        b2_1 = dir1 / "bin2.fa"; _create_synthetic_fasta(b2_1, header="b2", seq="TGCATGCA")
        b1_2 = dir2 / "bin1.fa"; _create_synthetic_fasta(b1_2, header="b1", seq="ACGTACGT")
        b2_2 = dir2 / "bin2.fa"; _create_synthetic_fasta(b2_2, header="b2", seq="TGCATGCA")

        fixed_ns = 1_700_000_000_000_000_000
        os.utime(b1_1, ns=(fixed_ns, fixed_ns))
        os.utime(b2_1, ns=(fixed_ns, fixed_ns))
        os.utime(b1_2, ns=(fixed_ns, fixed_ns))
        os.utime(b2_2, ns=(fixed_ns, fixed_ns))

        r1 = discover_external_bins(str(dir1))
        r2 = discover_external_bins(str(dir2))
        self.assertEqual(r1["fingerprint"], r2["fingerprint"])

    def test_equivalent_symlink_targets_under_different_absolute_roots_preserve_identity(self) -> None:
        root_t1 = self.bins_dir / "target_root1"; root_t1.mkdir()
        root_t2 = self.bins_dir / "target_root2"; root_t2.mkdir()
        t1 = root_t1 / "real.fa"; _create_synthetic_fasta(t1, header="r", seq="ACGT" * 10)
        t2 = root_t2 / "real.fa"; _create_synthetic_fasta(t2, header="r", seq="ACGT" * 10)

        fixed_ns = 1_710_000_000_000_000_000
        os.utime(t1, ns=(fixed_ns, fixed_ns))
        os.utime(t2, ns=(fixed_ns, fixed_ns))

        dir1 = self.bins_dir / "dir1"; dir1.mkdir()
        dir2 = self.bins_dir / "dir2"; dir2.mkdir()
        (dir1 / "bin1.fa").symlink_to(t1)
        (dir2 / "bin1.fa").symlink_to(t2)

        r1 = discover_external_bins(str(dir1))
        r2 = discover_external_bins(str(dir2))
        self.assertEqual(r1["fingerprint"], r2["fingerprint"])


class TestExternalBinsBashAdapter(unittest.TestCase):
    """Verify that the production Bash adapter discover_external_bins correctly invokes Python."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06b_adapter_")
        self.bins_dir = Path(self._tmp.name)
        _create_synthetic_fasta(self.bins_dir / "bin1.fa")
        _create_synthetic_fasta(self.bins_dir / "bin2.fa")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_bash_adapter_resolves_valid_bins(self) -> None:
        py_res = discover_external_bins(str(self.bins_dir))

        bash_code = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
discover_external_bins "{self.bins_dir}" st meth fp cnt rsn diag msg
rc=$?
echo "RC=$rc"
echo "STATUS=$st|METHOD=$meth|FP=$fp|COUNT=$cnt|DIAG=$diag"
"""
        res = _run_bash_subprocess(bash_code)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("RC=0", res.stdout)
        self.assertIn(f"STATUS=resolved|METHOD=metadata-v1|FP={py_res['fingerprint']}|COUNT=2", res.stdout)

    def test_bash_adapter_handles_invalid_bins(self) -> None:
        missing = self.bins_dir / "nonexistent"
        bash_code = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
rc=0
discover_external_bins "{missing}" st meth fp cnt rsn diag msg || rc=$?
echo "RC=$rc"
echo "STATUS=$st|DIAG=$diag"
"""
        res = _run_bash_subprocess(bash_code)
        self.assertEqual(res.returncode, 0)
        self.assertIn("RC=1", res.stdout)
        self.assertIn("STATUS=unavailable|DIAG=bins-directory-missing", res.stdout)


class TestExternalBinsModeParity(unittest.TestCase):
    """Verify mode parity among plan, dry-run, and normal execution for external bins."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06b_parity_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

        self.bins_dir = self.fx.root / "bins"
        self.bins_dir.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(self.bins_dir / "bin1.fa")
        _create_synthetic_fasta(self.bins_dir / "bin2.fa")

        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_external_bins_mode_parity(self) -> None:
        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(self.bins_dir),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        direct_res = discover_external_bins(str(self.bins_dir))

        # 1. Plan mode
        plan_cmd = ["--plan", "--plan-format", "json"] + args
        res_plan = self.fx.run_cli(plan_cmd)
        self.assertEqual(res_plan.returncode, 0, f"Plan failed: {res_plan.stderr}")
        plan_doc = json.loads(res_plan.stdout)
        stages = {s["stage_id"]: s for s in plan_doc["plan"]}
        checkm2_stage = stages["08_checkm2"]
        self.assertEqual(checkm2_stage["input_status"], "available")
        self.assertEqual(checkm2_stage["planned_action"], "run")

        # 2. Dry-run mode
        dry_cmd = ["--dry-run"] + args
        res_dry = self.fx.run_cli(dry_cmd)
        self.assertEqual(res_dry.returncode, 0, f"Dry-run failed: {res_dry.stderr}")

        # 3. Direct bash lifecycle verification
        code = f"""
BINS_SOURCE="external"
BINS_SOURCE_RESOLVED="external"
BINS_DIR_INPUT="{self.bins_dir}"
RUN_BINNING="false"
RUN_REASSEMBLY="false"
chk_st="" chk_fp="" chk_meth="" chk_cnt="" chk_diag="" chk_msg=""
resolve_stage_external_input 08_checkm2 chk_st chk_fp chk_meth chk_cnt chk_diag chk_msg
echo "STATUS=$chk_st|METHOD=$chk_meth|FP=$chk_fp|COUNT=$chk_cnt"
"""
        res_bash = _run_f05_bash(code, env=self.fx.build_env())
        self.assertEqual(res_bash.returncode, 0, res_bash.stderr)
        self.assertIn(
            f"STATUS=resolved|METHOD=metadata-v1|FP={direct_res['fingerprint']}|COUNT=2",
            res_bash.stdout,
        )


class TestExternalBinsCheckpointCycle(unittest.TestCase):
    """Verify external bins Run 1 execution, plan reuse, dry-run reuse, and member count invariant."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06b_ckpt_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

        self.bins_dir = self.fx.root / "bins"
        self.bins_dir.mkdir(parents=True, exist_ok=True)
        self.b1 = self.bins_dir / "bin1.fa"; _create_synthetic_fasta(self.b1)
        self.b2 = self.bins_dir / "bin2.fa"; _create_synthetic_fasta(self.b2)

        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_external_bins_checkpoint_lifecycle(self) -> None:
        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(self.bins_dir),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        # Run 1
        res1 = self.fx.run_cli(args)
        self.assertEqual(res1.returncode, 0, f"Run 1 failed: {res1.stderr}")
        self.assertTrue((self.fx.outdir / ".checkpoints" / "08_checkm2.done").is_file())

        cfg = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "08_checkm2.config")
        self.assertEqual(cfg.get("external_input_status"), "resolved")
        self.assertEqual(cfg.get("external_input_method"), "metadata-v1")
        self.assertEqual(cfg.get("external_input_member_count"), "2")

        # Plan: reused
        res_plan = self.fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(res_plan.returncode, 0)
        plan_doc = json.loads(res_plan.stdout)
        stages = {s["stage_id"]: s for s in plan_doc["plan"]}
        self.assertEqual(stages["08_checkm2"]["planned_action"], "reuse")

        # Invalidation: touch a bin
        now_ns = time.time_ns() + 20_000_000_000
        os.utime(self.b1, ns=(now_ns, now_ns))

        res_plan2 = self.fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(res_plan2.returncode, 0)
        stages2 = {s["stage_id"]: s for s in json.loads(res_plan2.stdout)["plan"]}
        self.assertEqual(stages2["08_checkm2"]["planned_action"], "run")
        self.assertEqual(stages2["08_checkm2"]["reason_code"], "input-fingerprint-changed")

    def test_member_count_invariant_failure(self) -> None:
        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(self.bins_dir),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        # Run 1
        res1 = self.fx.run_cli(args)
        self.assertEqual(res1.returncode, 0, f"Run 1 failed: {res1.stderr}")

        # Corrupt member count in checkpoint config while leaving fingerprint intact
        cfg_file = self.fx.outdir / ".checkpoints" / "08_checkm2.config"
        lines = cfg_file.read_text(encoding="utf-8").splitlines()
        new_lines = []
        for line in lines:
            if line.startswith("external_input_member_count="):
                new_lines.append("external_input_member_count=999")
            else:
                new_lines.append(line)
        cfg_file.write_text("\n".join(new_lines) + "\n", encoding="utf-8")

        # Run 2 must fail closed with exit code 3 (structured lifecycle error)
        res2 = self.fx.run_cli(args)
        self.assertEqual(res2.returncode, 3, f"Expected exit code 3, got {res2.returncode}\n{res2.stderr}")
        self.assertIn("Internal lifecycle inconsistency", res2.stderr)


# ==============================================================================
# PHASE F-06C: Graph Ownership, Read-Only, and Performance Contracts
# ==============================================================================


class TestExternalInputGraphOwnership(unittest.TestCase):
    """Verify stage ownership, 04_mapping dead branch elimination, and DAG properties."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06c_graph_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

        self.bam_dir = self.fx.root / "bams"
        self.bam_dir.mkdir(parents=True, exist_ok=True)
        self.bam1 = self.bam_dir / "sample1.bam"
        self.bai1 = self.bam_dir / "sample1.bam.bai"
        _create_synthetic_bam(self.bam1)
        _create_synthetic_bai(self.bai1)

        self.manifest_path = self.bam_dir / "manifest.tsv"
        self.manifest_path.write_text(
            f"sample_id\tbam\tindex\nsample1\t{self.bam1.name}\t{self.bai1.name}\n",
            encoding="utf-8",
        )

        self.bins_dir = self.fx.root / "bins"
        self.bins_dir.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(self.bins_dir / "bin1.fa")

        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_bam_manifest_assigned_only_to_comebin(self) -> None:
        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--binners", "comebin",
            "--comebin-device", "cpu",
            "--bam-manifest", str(self.manifest_path),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        res = self.fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(res.returncode, 0, res.stderr)
        plan_doc = json.loads(res.stdout)
        stages = {s["stage_id"]: s for s in plan_doc["plan"]}

        # 04_mapping must be not-applicable
        self.assertEqual(stages["04_mapping"]["applicability"], "not-applicable")

        # 05c_comebin owns the manifest and is applicable
        self.assertEqual(stages["05c_comebin"]["applicability"], "applicable")
        self.assertEqual(stages["05c_comebin"]["input_status"], "available")

        # Direct bash lifecycle verification
        code = f"""
COVERAGE_SOURCE="external"
BAM_MANIFEST_INPUT="{self.manifest_path}"
BAM_MANIFEST_ACTIVE="{self.manifest_path}"
ASSEMBLY_IN="{self.assembly_fa}"
RUN_MEGAHIT="false"
STAGE_APPLICABILITY["04_mapping"]="not-applicable"
map_st="" map_fp="" map_meth="" map_cnt=""
resolve_stage_external_input 04_mapping map_st map_fp map_meth map_cnt
echo "MAP_ST=$map_st|MAP_FP=$map_fp|MAP_CNT=$map_cnt"

com_st="" com_fp="" com_meth="" com_cnt=""
resolve_stage_external_input 05c_comebin com_st com_fp com_meth com_cnt
echo "COM_ST=$com_st|COM_METH=$com_meth|COM_CNT=$com_cnt"
"""
        res_bash = _run_f05_bash(code, env=self.fx.build_env())
        self.assertEqual(res_bash.returncode, 0, res_bash.stderr)
        self.assertIn("MAP_ST=not-applicable|MAP_FP=|MAP_CNT=0", res_bash.stdout)
        self.assertIn("COM_ST=resolved|COM_METH=metadata-v1|COM_CNT=2", res_bash.stdout)

    def test_bins_dir_assigned_to_reassembly_when_reassembly_enabled(self) -> None:
        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(self.bins_dir),
            "--reassembly",
            "--checkm2-db", str(self.fx.checkm2_db),
        ] + INACTIVE_STAGE_FLAGS

        res = self.fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(res.returncode, 0, res.stderr)
        stages = {s["stage_id"]: s for s in json.loads(res.stdout)["plan"]}

        # 07_reassembly is applicable
        self.assertEqual(stages["07_reassembly"]["applicability"], "applicable")

        # Direct bash lifecycle check: 07_reassembly owns bins, 08_checkm2 gets bins from reassembly
        code = f"""
BINS_SOURCE="external"
BINS_SOURCE_RESOLVED="external"
BINS_DIR_INPUT="{self.bins_dir}"
RUN_REASSEMBLY="true"
STAGE_APPLICABILITY["07_reassembly"]="applicable"
r_st="" r_fp="" r_meth="" r_cnt=""
resolve_stage_external_input 07_reassembly r_st r_fp r_meth r_cnt
echo "REASM_ST=$r_st|REASM_METH=$r_meth|REASM_CNT=$r_cnt"

c_st="" c_fp="" c_meth="" c_cnt=""
resolve_stage_external_input 08_checkm2 c_st c_fp c_meth c_cnt
echo "CHK_ST=$c_st"
"""
        res_bash = _run_f05_bash(code, env=self.fx.build_env())
        self.assertEqual(res_bash.returncode, 0, res_bash.stderr)
        self.assertIn("REASM_ST=resolved|REASM_METH=metadata-v1|REASM_CNT=1", res_bash.stdout)
        self.assertIn("CHK_ST=none", res_bash.stdout)

    def test_bins_dir_assigned_to_checkm2_when_reassembly_disabled(self) -> None:
        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(self.bins_dir),
            "--no-reassembly",
            "--checkm2-db", str(self.fx.checkm2_db),
        ] + INACTIVE_STAGE_FLAGS

        res = self.fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(res.returncode, 0, res.stderr)
        stages = {s["stage_id"]: s for s in json.loads(res.stdout)["plan"]}

        # 08_checkm2 is applicable; 07_reassembly is disabled
        self.assertEqual(stages["08_checkm2"]["applicability"], "applicable")
        self.assertFalse(stages["07_reassembly"]["enabled"])
        self.assertEqual(stages["07_reassembly"]["planned_action"], "disabled")

        # Direct bash lifecycle check: 08_checkm2 owns bins directly
        code = f"""
BINS_SOURCE="external"
BINS_SOURCE_RESOLVED="external"
BINS_DIR_INPUT="{self.bins_dir}"
RUN_REASSEMBLY="false"
STAGE_APPLICABILITY["07_reassembly"]="not-applicable"
r_st="" r_fp="" r_meth="" r_cnt=""
resolve_stage_external_input 07_reassembly r_st r_fp r_meth r_cnt
echo "REASM_ST=$r_st"

c_st="" c_fp="" c_meth="" c_cnt=""
resolve_stage_external_input 08_checkm2 c_st c_fp c_meth c_cnt
echo "CHK_ST=$c_st|CHK_METH=$c_meth|CHK_CNT=$c_cnt"
"""
        res_bash = _run_f05_bash(code, env=self.fx.build_env())
        self.assertEqual(res_bash.returncode, 0, res_bash.stderr)
        self.assertIn("CHK_ST=resolved|CHK_METH=metadata-v1|CHK_CNT=1", res_bash.stdout)
        self.assertIn("REASM_ST=not-applicable", res_bash.stdout)


class TestExternalInputReadOnly(unittest.TestCase):
    """Verify that --plan and --dry-run create no OUTDIR, caches, or files."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06c_ro_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

        self.bam_dir = self.fx.root / "bams"
        self.bam_dir.mkdir(parents=True, exist_ok=True)
        self.bam1 = self.bam_dir / "sample1.bam"
        self.bai1 = self.bam_dir / "sample1.bam.bai"
        _create_synthetic_bam(self.bam1)
        _create_synthetic_bai(self.bai1)

        self.manifest_path = self.bam_dir / "manifest.tsv"
        self.manifest_path.write_text(
            f"sample_id\tbam\tindex\nsample1\t{self.bam1.name}\t{self.bai1.name}\n",
            encoding="utf-8",
        )

        self.bins_dir = self.fx.root / "bins"
        self.bins_dir.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(self.bins_dir / "bin1.fa")

        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

        self.nonexistent_outdir = self.fx.root / "never_created_outdir"

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_plan_mode_creates_no_outdir_or_cache(self) -> None:
        args = [
            "--plan", "--plan-format", "json",
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.nonexistent_outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(self.bins_dir),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS
        res = self.fx.run_cli(args)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertFalse(self.nonexistent_outdir.exists())

    def test_dry_run_creates_no_outdir_or_cache(self) -> None:
        args = [
            "--dry-run",
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.nonexistent_outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(self.bins_dir),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS
        res = self.fx.run_cli(args)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertFalse(self.nonexistent_outdir.exists())


class TestExternalInputPerformanceContract(unittest.TestCase):
    """Verify that BAM/BAI payloads are never opened and FASTA reads are bounded to 65,536 bytes."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06c_perf_")
        self.tmpdir = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_bounded_fasta_read_limit(self) -> None:
        # Create a 2 MB FASTA file
        fasta_path = self.tmpdir / "large.fa"
        with open(fasta_path, "w", encoding="utf-8") as f:
            f.write(">contig1\n")
            f.write(("ACGT" * 25 + "\n") * 20000)

        # Discovery should complete within 0.5s because it reads <= 65536 bytes
        t0 = time.perf_counter()
        res = discover_external_bins(str(self.tmpdir))
        elapsed = time.perf_counter() - t0

        self.assertEqual(res["status"], "resolved")
        self.assertLess(elapsed, 0.5)

    def test_fasta_header_beyond_bounded_prefix_rejected(self) -> None:
        # Create a file where sequence is delayed beyond 65,536 bytes of comments/headers
        fasta_path = self.tmpdir / "delayed_seq.fa"
        with open(fasta_path, "wb") as f:
            # 70,000 bytes of headers without sequence
            f.write(b">hdr\n" * 14000)
            f.write(b"ACGT\n")

        res = discover_external_bins(str(self.tmpdir))
        self.assertEqual(res["status"], "invalid")
        self.assertEqual(res["diagnostic_code"], "invalid-bin-fasta")
        self.assertIn("No sequence line found", res["error_message"])


class TestF06SBamAdapterAndTransport(unittest.TestCase):
    """F-06S-01 & F-06S-02: BAM array cardinality from 'samples', special chars, and strict JSON transport."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06s_transport_")
        self.tmpdir = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_multi_sample_exact_cardinality_no_member_duplication(self) -> None:
        for count in (1, 3):
            with self.subTest(samples=count):
                samples_dir = self.tmpdir / f"bams_{count}"
                rows = ["sample_id\tbam\tindex"]
                for idx in range(1, count + 1):
                    bam = samples_dir / f"s{idx}.bam"
                    bai = samples_dir / f"s{idx}.bam.bai"
                    _create_synthetic_bam(bam, size=128 + idx)
                    _create_synthetic_bai(bai, size=64 + idx)
                    rows.append(f"sample_{idx}\t{bam.name}\t{bai.name}")
                manifest = samples_dir / "manifest.tsv"
                manifest.write_text("\n".join(rows) + "\n", encoding="utf-8")

                bash_code = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
parse_external_bam_manifest "{manifest}" st meth fp cnt rsn diag msg
rc=$?
printf 'RC=%s|ST=%s|CNT=%s|NB=%s|NI=%s|NS=%s\\n' \
    "$rc" "$st" "$cnt" "${{#ACTIVE_BAMS[@]}}" "${{#ACTIVE_BAM_INDEXES[@]}}" "${{#ACTIVE_BAM_SAMPLE_IDS[@]}}"
"""
                res = _run_bash_subprocess(bash_code)
                self.assertEqual(res.returncode, 0, res.stderr)
                self.assertIn(f"RC=0|ST=resolved|CNT={count * 2}|NB={count}|NI={count}|NS={count}", res.stdout)

    def test_paired_reads_plus_bam_manifest_succeeds_when_sample_sets_match(self) -> None:
        fx = StubPipelineFixture(self.tmpdir / "paired_manifest")
        assembly_fa = fx.root / "assembly.fa"
        _create_synthetic_fasta(assembly_fa, header="contig1")

        bdir = fx.root / "bams"
        bam1 = bdir / "sample1.bam"
        bai1 = bdir / "sample1.bam.bai"
        _create_synthetic_bam(bam1)
        _create_synthetic_bai(bai1)
        manifest = bdir / "manifest.tsv"
        manifest.write_text(f"sample_id\tbam\tindex\nsample1\t{bam1.name}\t{bai1.name}\n", encoding="utf-8")

        args = [
            "--engine", "mamba",
            "--reads-dir", str(fx.reads_dir),
            "-a", str(assembly_fa),
            "--outdir", str(fx.outdir),
            "--tmpdir", str(fx.tmpdir),
            "--binners", "comebin",
            "--comebin-device", "cpu",
            "--bam-manifest", str(manifest),
            "--checkm2-db", str(fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        r_plan = fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(r_plan.returncode, 0, r_plan.stderr)
        plan_doc = json.loads(r_plan.stdout)
        self.assertTrue(plan_doc["executable"])
        stages = {s["stage_id"]: s for s in plan_doc["plan"]}
        self.assertEqual(stages["05c_comebin"]["input_status"], "available")

        r_dry = fx.run_cli(["--dry-run"] + args)
        self.assertEqual(r_dry.returncode, 0, r_dry.stderr)
        self.assertFalse(fx.outdir.exists())

        fx.clear_stub_log()
        r_run = fx.run_cli(args)
        self.assertEqual(r_run.returncode, 0, r_run.stderr)
        self.assertIn("comebin", fx.stub_invocations())

    def test_adapter_reads_samples_not_members(self) -> None:
        mock_scripts = self.tmpdir / "mock_scripts"
        mock_scripts.mkdir(parents=True, exist_ok=True)
        mock_ep = mock_scripts / "execution_plan.py"
        mock_ep.write_text(
            """#!/usr/bin/env python3
import json, sys
doc = {
    "schema_version": "1.0",
    "status": "resolved",
    "method": "metadata-v1",
    "input_kind": "bam-manifest",
    "fingerprint": "a" * 64,
    "member_count": 4,
    "diagnostic_code": "",
    "diagnostic": "",
    "plan_reason": "",
    "error_message": "",
    "canonical_serialization": "",
    "members": [
        {"sample_id": "WRONG_M1", "physical_bam": "/wrong/m1.bam", "physical_bai": "/wrong/m1.bai"},
        {"sample_id": "WRONG_M2", "physical_bam": "/wrong/m2.bam", "physical_bai": "/wrong/m2.bai"},
        {"sample_id": "WRONG_M3", "physical_bam": "/wrong/m3.bam", "physical_bai": "/wrong/m3.bai"},
        {"sample_id": "WRONG_M4", "physical_bam": "/wrong/m4.bam", "physical_bai": "/wrong/m4.bai"},
    ],
    "samples": [
        {"sample_id": "s1", "physical_bam": "/real/s1.bam", "physical_bai": "/real/s1.bam.bai"},
        {"sample_id": "s2", "physical_bam": "/real/s2.bam", "physical_bai": "/real/s2.bam.bai"},
    ],
}
sys.stdout.write(json.dumps(doc, indent=2) + "\\n")
sys.exit(0)
""",
            encoding="utf-8",
        )
        dummy_manifest = self.tmpdir / "m.tsv"
        dummy_manifest.write_text("sample_id\tbam\n", encoding="utf-8")

        bash_code = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
PIPELINE_SCRIPTS_DIR="{mock_scripts}"
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
parse_external_bam_manifest "{dummy_manifest}" st meth fp cnt rsn diag msg
printf 'NB=%s|IDS=%s,%s|BAMS=%s,%s\\n' \
    "${{#ACTIVE_BAMS[@]}}" \
    "${{ACTIVE_BAM_SAMPLE_IDS[0]}}" "${{ACTIVE_BAM_SAMPLE_IDS[1]}}" \
    "${{ACTIVE_BAMS[0]}}" "${{ACTIVE_BAMS[1]}}"
"""
        res = _run_bash_subprocess(bash_code)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("NB=2|IDS=s1,s2|BAMS=/real/s1.bam,/real/s2.bam", res.stdout)
        self.assertNotIn("WRONG_M", res.stdout)

    def test_special_characters_escaped_paths_and_unicode_roundtrip(self) -> None:
        # 1) End-to-end real filesystem paths with spaces, quotes, backslashes, brackets, leading hyphens, Unicode
        special_dir = self.tmpdir / 'dir with spaces "q" [b] α'
        special_dir.mkdir(parents=True, exist_ok=True)
        bam = special_dir / '-leading_hyphen [x] "q" \\sámple.bam'
        bai = special_dir / '-leading_hyphen [x] "q" \\sámple.bam.bai'
        _create_synthetic_bam(bam, size=220)
        _create_synthetic_bai(bai, size=110)

        sid = '-samp [0] "a" \\u03b1'
        manifest = self.tmpdir / "special_manifest.tsv"
        rel_bam = os.path.relpath(bam, self.tmpdir)
        rel_bai = os.path.relpath(bai, self.tmpdir)
        manifest.write_text(f"sample_id\tbam\tindex\n{sid}\t{rel_bam}\t{rel_bai}\n", encoding="utf-8")

        bash_code = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
parse_external_bam_manifest "{manifest}" st meth fp cnt rsn diag msg
python3 -B - <<'PY' "${{#ACTIVE_BAMS[@]}}" "${{ACTIVE_BAM_SAMPLE_IDS[0]}}" "${{ACTIVE_BAMS[0]}}" "${{ACTIVE_BAM_INDEXES[0]}}"
import json, sys
print(json.dumps({{"n": int(sys.argv[1]), "sid": sys.argv[2], "bam": sys.argv[3], "bai": sys.argv[4]}}))
PY
"""
        res = _run_bash_subprocess(bash_code)
        self.assertEqual(res.returncode, 0, res.stderr)
        got = json.loads(res.stdout.strip().splitlines()[-1])
        self.assertEqual(got["n"], 1)
        self.assertEqual(got["sid"], sid)
        self.assertEqual(got["bam"], str(bam))
        self.assertEqual(got["bai"], str(bai))

        # 2) Mocked JSON transport containing literal JSON-escaped tabs, quotes, backslashes, and Unicode
        mock_scripts = self.tmpdir / "mock_tab_scripts"
        mock_scripts.mkdir(parents=True, exist_ok=True)
        (mock_scripts / "execution_plan.py").write_text(
            """#!/usr/bin/env python3
import json, sys
doc = {
    "schema_version": "1.0",
    "status": "resolved",
    "method": "metadata-v1",
    "input_kind": "bam-manifest",
    "fingerprint": "b" * 64,
    "member_count": 2,
    "diagnostic_code": "",
    "diagnostic": "",
    "plan_reason": "",
    "error_message": "",
    "samples": [
        {
            "sample_id": "-s\\t[1]\\\"q\\\"\\\\α",
            "physical_bam": "/tmp/a\\tb \\\"c\\\"\\\\[1].bam",
            "physical_bai": "/tmp/a\\tb \\\"c\\\"\\\\[1].bai",
        }
    ],
}
sys.stdout.write(json.dumps(doc) + "\\n")
""",
            encoding="utf-8",
        )
        bash_tab = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
PIPELINE_SCRIPTS_DIR="{mock_scripts}"
parse_external_bam_manifest "{manifest}" st meth fp cnt rsn diag msg
python3 -B - <<'PY' "${{ACTIVE_BAM_SAMPLE_IDS[0]}}" "${{ACTIVE_BAMS[0]}}" "${{ACTIVE_BAM_INDEXES[0]}}"
import json, sys
print(json.dumps([sys.argv[1], sys.argv[2], sys.argv[3]]))
PY
"""
        res_tab = _run_bash_subprocess(bash_tab)
        self.assertEqual(res_tab.returncode, 0, res_tab.stderr)
        vals = json.loads(res_tab.stdout.strip().splitlines()[-1])
        self.assertEqual(vals[0], '-s\t[1]"q"\\α')
        self.assertEqual(vals[1], '/tmp/a\tb "c"\\[1].bam')
        self.assertEqual(vals[2], '/tmp/a\tb "c"\\[1].bai')

    def test_negative_json_transport_and_exit_code_failures_fail_closed(self) -> None:
        valid_resolved = '{"schema_version":"1.0","input_kind":"bam-manifest","status":"resolved","method":"metadata-v1","fingerprint":"' + ("a" * 64) + '","member_count":2,"plan_reason":"","diagnostic_code":"","error_message":"","samples":[{"sample_id":"s1","physical_bam":"/a.bam","physical_bai":"/a.bai"}]}'
        valid_unavail = '{"schema_version":"1.0","input_kind":"bam-manifest","status":"unavailable","method":"","fingerprint":"","member_count":0,"plan_reason":"external-input-missing","diagnostic_code":"manifest-missing","error_message":"missing"}'
        valid_invalid = '{"schema_version":"1.0","input_kind":"bam-manifest","status":"invalid","method":"","fingerprint":"","member_count":0,"plan_reason":"external-input-invalid","diagnostic_code":"bai-missing","error_message":"bad bai"}'
        scenarios = [
            ("malformed_json", "{broken json", 0),
            ("empty_stdout", "", 0),
            ("multi_json_docs", '{"status":"resolved"}\n{"status":"resolved"}', 0),
            ("warning_mixed_json", "WARNING: noise\n" + valid_unavail, 1),
            ("missing_samples", '{"schema_version":"1.0","input_kind":"bam-manifest","status":"resolved","method":"metadata-v1","fingerprint":"' + ("a" * 64) + '","member_count":2,"plan_reason":"","diagnostic_code":"","error_message":""}', 0),
            ("exit_code_3", '{"schema_version":"1.0","input_kind":"bam-manifest","status":"resolved"}', 3),
            ("unexpected_exit_code", valid_resolved, 42),
            ("status_exit_mismatch_2", valid_resolved, 2),
            ("status_exit_mismatch_0", valid_unavail, 0),
        ]
        manifest = self.tmpdir / "m.tsv"
        manifest.write_text("sample_id\tbam\n", encoding="utf-8")

        for name, stdout_payload, rc in scenarios:
            with self.subTest(scenario=name):
                mock_dir = self.tmpdir / f"mock_{name}"
                mock_dir.mkdir(parents=True, exist_ok=True)
                mock_ep = mock_dir / "execution_plan.py"
                mock_ep.write_text(
                    f"""#!/usr/bin/env python3
import sys
sys.stdout.write({stdout_payload!r})
sys.exit({rc})
""",
                    encoding="utf-8",
                )
                bash_code = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
PIPELINE_SCRIPTS_DIR="{mock_dir}"
ACTIVE_BAMS=("stale")
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
rc=0
parse_external_bam_manifest "{manifest}" st meth fp cnt rsn diag msg || rc=$?
echo "RC=$rc|ST=$st|RSN=$rsn|DIAG=$diag|NB=${{#ACTIVE_BAMS[@]}}"
"""
                res = _run_bash_subprocess(bash_code)
                self.assertEqual(res.returncode, 0, res.stderr)
                self.assertIn("RC=3|ST=internal-error|RSN=internal-error|DIAG=helper-transport-error|NB=0", res.stdout)
                self.assertNotIn("ST=unavailable", res.stdout)
                self.assertNotIn("ST=resolved", res.stdout)

        # Missing helper script fails closed with rc=3 (helper-missing)
        missing_dir = self.tmpdir / "no_such_scripts_dir"
        bash_missing = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
PIPELINE_SCRIPTS_DIR="{missing_dir}"
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
rc=0
parse_external_bam_manifest "{manifest}" st meth fp cnt rsn diag msg || rc=$?
echo "RC=$rc|ST=$st|DIAG=$diag"
"""
        res_missing = _run_bash_subprocess(bash_missing)
        self.assertEqual(res_missing.returncode, 0, res_missing.stderr)
        self.assertIn("RC=3|ST=internal-error|DIAG=helper-transport-error", res_missing.stdout)
        self.assertIn("helper missing", res_missing.stderr)

        # Positive domain mapping parity (compact JSON, pretty JSON, unavail rc=1, invalid rc=2)
        domain_cases = [
            ("resolved_compact_0", valid_resolved, 0, 0, "resolved"),
            ("resolved_pretty_0", json.dumps(json.loads(valid_resolved), indent=2), 0, 0, "resolved"),
            ("unavailable_1", valid_unavail, 1, 1, "unavailable"),
            ("invalid_2", valid_invalid, 2, 1, "invalid"),
        ]
        for cname, payload, mock_rc, exp_rc, exp_st in domain_cases:
            with self.subTest(domain_case=cname):
                mdir = self.tmpdir / f"mock_dom_{cname}"
                mdir.mkdir(parents=True, exist_ok=True)
                (mdir / "execution_plan.py").write_text(
                    f"#!/usr/bin/env python3\nimport sys\nsys.stdout.write({payload!r})\nsys.exit({mock_rc})\n",
                    encoding="utf-8",
                )
                b_dom = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
PIPELINE_SCRIPTS_DIR="{mdir}"
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
rc=0
parse_external_bam_manifest "{manifest}" st meth fp cnt rsn diag msg || rc=$?
echo "RC=$rc|ST=$st"
"""
                r_dom = _run_bash_subprocess(b_dom)
                self.assertEqual(r_dom.returncode, 0, r_dom.stderr)
                self.assertIn(f"RC={exp_rc}|ST={exp_st}", r_dom.stdout)

        # Also test discover_external_bins fails internally (rc=3) on corrupted transport
        bins_mock = self.tmpdir / "mock_bins_bad"
        bins_mock.mkdir(parents=True, exist_ok=True)
        (bins_mock / "execution_plan.py").write_text(
            "#!/usr/bin/env python3\nimport sys\nsys.stdout.write('WARNING\\n')\nsys.exit(1)\n",
            encoding="utf-8",
        )
        bins_dir = self.tmpdir / "bins_real"
        bins_dir.mkdir(parents=True, exist_ok=True)
        bash_bins = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
PIPELINE_SCRIPTS_DIR="{bins_mock}"
st="" meth="" fp="" cnt="" rsn="" diag="" msg=""
rc=0
discover_external_bins "{bins_dir}" st meth fp cnt rsn diag msg || rc=$?
echo "RC=$rc|ST=$st|DIAG=$diag"
"""
        res_bins = _run_bash_subprocess(bash_bins)
        self.assertEqual(res_bins.returncode, 0, res_bins.stderr)
        self.assertIn("RC=3|ST=internal-error|DIAG=helper-transport-error", res_bins.stdout)

    def test_end_to_end_internal_transport_failure_exits_3_no_outdir(self) -> None:
        fx = StubPipelineFixture(self.tmpdir / "e2e_internal")
        mock_scripts = fx.root / "bad_scripts"
        mock_scripts.mkdir(parents=True, exist_ok=True)
        for src in (REPO_ROOT / "scripts").iterdir():
            if src.name != "execution_plan.py" and src.suffix == ".py":
                (mock_scripts / src.name).symlink_to(src)
        # Keep assemble/validate working while corrupting discover-bins stdout with warning + malformed JSON
        (mock_scripts / "execution_plan.py").write_text(
            f"""#!/usr/bin/env python3
import os, sys
sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
if len(sys.argv) > 1 and sys.argv[1] == "discover-bins":
    sys.stdout.write("WARNING: broken\\n{{bad json\\n")
    sys.exit(0)
import runpy
sys.path.insert(0, {str(REPO_ROOT / "scripts")!r})
runpy.run_path({str(REPO_ROOT / "scripts" / "execution_plan.py")!r}, run_name="__main__")
""",
            encoding="utf-8",
        )
        bins_dir = fx.root / "bins"
        bins_dir.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(bins_dir / "b1.fa")

        bash_cli = f"""
source "{REPO_ROOT}/run_metagenomics_pipeline.sh" >/dev/null 2>&1 || true
PIPELINE_SCRIPTS_DIR="{mock_scripts}"
"""
        # Use CLI via wrapper bash setting PIPELINE_SCRIPTS_DIR after sourcing or env?
        # PIPELINE_SCRIPTS_DIR is set relative to PIPELINE_DIR in script top-level; invoke copied wrapper script
        wrapper = fx.root / "run_wrapper.sh"
        wrapper.write_text(
            (REPO_ROOT / "run_metagenomics_pipeline.sh").read_text(encoding="utf-8").replace(
                'PIPELINE_SCRIPTS_DIR="${PIPELINE_DIR}/scripts"',
                f'PIPELINE_SCRIPTS_DIR="{mock_scripts}"',
                1,
            ),
            encoding="utf-8",
        )
        args = [
            "--engine", "mamba",
            "--outdir", str(fx.outdir),
            "--tmpdir", str(fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(bins_dir),
            "--checkm2-db", str(fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS
        env = fx.build_env()
        for mode_args in (["--plan", "--plan-format", "json"], ["--dry-run"], []):
            r = subprocess.run(
                ["bash", str(wrapper)] + mode_args + args,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            self.assertEqual(r.returncode, 3, f"mode={mode_args} stderr={r.stderr}")
            self.assertFalse(fx.outdir.exists())


class TestF06SInvalidExternalInputLifecycle(unittest.TestCase):
    """F-06S-03: Invalid external inputs transition to planned_action=blocked before freeze."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06s_invalid_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))
        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _assert_invalid_blocked_lifecycle(self, cli_args: List[str], expected_stage: str, expected_diag: str) -> None:
        # 1. --plan JSON: exit 0, valid JSON, stage blocked with input_status=invalid & reason_code=external-input-invalid
        res_plan = self.fx.run_cli(["--plan", "--plan-format", "json"] + cli_args)
        self.assertEqual(res_plan.returncode, 0, f"plan stderr={res_plan.stderr}")
        doc = json.loads(res_plan.stdout)
        self.assertFalse(doc["executable"])
        stages = {s["stage_id"]: s for s in doc["plan"]}
        st = stages[expected_stage]
        self.assertEqual(st["planned_action"], "blocked")
        self.assertEqual(st["input_status"], "invalid")
        self.assertEqual(st["reason_code"], "external-input-invalid")
        self.assertIn(expected_diag, st.get("diagnostic_codes", []))
        self.assertFalse(self.fx.outdir.exists())

        # 2. --plan --strict-plan: exit 1 (NOT exit 3!)
        res_strict = self.fx.run_cli(["--plan", "--plan-format", "json", "--strict-plan"] + cli_args)
        self.assertEqual(res_strict.returncode, 1, f"strict-plan stderr={res_strict.stderr}")
        self.assertFalse(self.fx.outdir.exists())

        # 3. --dry-run: exit 1, no OUTDIR created
        res_dry = self.fx.run_cli(["--dry-run"] + cli_args)
        self.assertEqual(res_dry.returncode, 1, f"dry-run stderr={res_dry.stderr}")
        self.assertFalse(self.fx.outdir.exists())

        # 4. Normal run: exit 1 (NOT exit 3!), no OUTDIR, no stage execution
        self.fx.clear_stub_log()
        res_run = self.fx.run_cli(cli_args)
        self.assertEqual(res_run.returncode, 1, f"normal run stderr={res_run.stderr}")
        self.assertFalse(self.fx.outdir.exists())
        self.assertFalse((self.fx.outdir / "00_inputs" / "external_bins").exists())
        self.assertEqual(self.fx.stub_invocations(), [])

    def test_invalid_bam_manifest_blocked_before_freeze(self) -> None:
        # Isolate missing_bai so no .bai sibling exists in its directory
        mb_dir = self.fx.root / "bad_bams_missing_bai"
        mb_bam = mb_dir / "only.bam"
        _create_synthetic_bam(mb_bam, size=200)
        mb_manifest = mb_dir / "manifest.tsv"
        mb_manifest.write_text(f"sample_id\tbam\tindex\nsample1\t{mb_bam.name}\t-\n", encoding="utf-8")
        mb_args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--binners", "comebin",
            "--comebin-device", "cpu",
            "--bam-manifest", str(mb_manifest),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS
        with self.subTest(bam_case="missing_bai"):
            self._assert_invalid_blocked_lifecycle(mb_args, "05c_comebin", "bai-missing")

        b1 = self.fx.root / "bad_bams" / "s1.bam"
        _create_synthetic_bam(b1, size=200)
        i1 = self.fx.root / "bad_bams" / "s1.bam.bai"
        _create_synthetic_bai(i1, size=80)

        b2 = self.fx.root / "bad_bams" / "s2.bam"
        _create_synthetic_bam(b2, size=220)
        i2 = self.fx.root / "bad_bams" / "s2.bam.bai"
        _create_synthetic_bai(i2, size=84)

        b1_link = self.fx.root / "bad_bams" / "s1_alias.bam"
        b1_link.symlink_to(b1)
        i1_link = self.fx.root / "bad_bams" / "s1_alias.bam.bai"
        i1_link.symlink_to(i1)

        bad_ext_idx = self.fx.root / "bad_bams" / "s1.bam.txt"
        _create_synthetic_bai(bad_ext_idx, size=80)

        cases = [
            ("wrong_column_count", f"sample_id\tbam\tindex\nsample1\t{b1.name}\t{i1.name}\textra\n", "manifest-invalid"),
            ("dup_physical_bam", f"sample_id\tbam\tindex\ns1\t{b1.name}\t{i1.name}\ns2\t{b1_link.name}\t{i2.name}\n", "duplicate-physical-bam"),
            ("dup_physical_index", f"sample_id\tbam\tindex\ns1\t{b1.name}\t{i1.name}\ns2\t{b2.name}\t{i1_link.name}\n", "duplicate-physical-index"),
            ("unsupported_index_ext", f"sample_id\tbam\tindex\ns1\t{b1.name}\t{bad_ext_idx.name}\n", "bai-invalid"),
        ]
        manifest = self.fx.root / "bad_bams" / "bad_manifest.tsv"
        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--binners", "comebin",
            "--comebin-device", "cpu",
            "--bam-manifest", str(manifest),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        for cname, body, expected_diag in cases:
            with self.subTest(bam_case=cname):
                manifest.write_text(body, encoding="utf-8")
                self._assert_invalid_blocked_lifecycle(args, "05c_comebin", expected_diag)

    def test_invalid_external_bins_checkm2_blocked_before_freeze(self) -> None:
        cases = [
            ("digits_in_seq", ">contig1\nACGT123\n", "invalid-bin-fasta"),
            ("nbsp_in_seq", ">contig1\nACGT\u00a0ACGT\n", "invalid-bin-fasta"),
            ("header_without_seq", ">contig1\n", "invalid-bin-fasta"),
        ]
        for cname, fasta_body, expected_diag in cases:
            with self.subTest(fasta_case=cname):
                bad_bins = self.fx.root / f"bad_bins_checkm2_{cname}"
                bad_bins.mkdir(parents=True, exist_ok=True)
                (bad_bins / "bin1.fa").write_text(fasta_body, encoding="utf-8")

                args = [
                    "--engine", "mamba",
                    "-a", str(self.assembly_fa),
                    "--outdir", str(self.fx.outdir),
                    "--tmpdir", str(self.fx.tmpdir),
                    "--no-binning",
                    "--bins-dir", str(bad_bins),
                    "--checkm2-db", str(self.fx.checkm2_db),
                    "--no-reassembly",
                ] + INACTIVE_STAGE_FLAGS

                self._assert_invalid_blocked_lifecycle(args, "08_checkm2", expected_diag)

        # Broken symlink in external bins dir remains invalid with zero OUTDIR/cache
        broken_dir = self.fx.root / "bad_bins_broken_symlink"
        broken_dir.mkdir(parents=True, exist_ok=True)
        (broken_dir / "broken.fa").symlink_to(self.fx.root / "does_not_exist.fa")
        broken_args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(broken_dir),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS
        self._assert_invalid_blocked_lifecycle(broken_args, "08_checkm2", "invalid-bin-fasta")

    def test_invalid_external_bins_reassembly_blocked_before_freeze(self) -> None:
        bad_bins = self.fx.root / "bad_bins_reassembly"
        bad_bins.mkdir(parents=True, exist_ok=True)
        (bad_bins / "bin1.fa").write_text(">contig1\nACGT-*\n", encoding="utf-8")

        metawrap_prefix = self.fx.root / "fake_metawrap_prefix"
        self.fx.write_conda_meta(pkg_version="1.3.2", build="mw_0", prefix=metawrap_prefix, pkg_name="metawrap-mg")
        _write_executable(
            self.fx.stub_bin / "mamba",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then echo "mamba 1.5.8"; exit 0; fi
if [[ "${{1:-}}" == "env" && "${{2:-}}" == "list" ]]; then
    printf '# conda environments:\\nbase * %s\\nmetawrap_env %s\\ncheckm2_env %s\\n' \
        "{self.fx.conda_prefix}" "{metawrap_prefix}" "{self.fx.checkm2_prefix}"
    exit 0
fi
if [[ "${{1:-}}" == "run" && "${{2:-}}" == "-n" ]]; then
    shift 3
    export CONDA_PREFIX="{metawrap_prefix}"
    exec "$@"
fi
""",
        )
        _write_executable(
            self.fx.stub_bin / "metawrap",
            "#!/usr/bin/env bash\nif [[ \"${1:-}\" == \"--version\" ]]; then echo 'metaWRAP v=1.3.2'; exit 0; fi\nexit 1\n",
        )

        args = [
            "--engine", "mamba",
            "--reads-dir", str(self.fx.reads_dir),
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(bad_bins),
            "--reassembly",
            "--checkm2-db", str(self.fx.checkm2_db),
        ] + INACTIVE_STAGE_FLAGS

        res_plan = self.fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(res_plan.returncode, 0, res_plan.stderr)
        stages = {s["stage_id"]: s for s in json.loads(res_plan.stdout)["plan"]}
        r_stage = stages["07_reassembly"]
        self.assertEqual(r_stage["input_status"], "invalid")
        self.assertEqual(r_stage["planned_action"], "blocked")
        self.assertEqual(r_stage["reason_code"], "external-input-invalid")
        self.assertNotIn("No valid paired reads", r_stage.get("reason_detail", ""))

        self._assert_invalid_blocked_lifecycle(args, "07_reassembly", "invalid-bin-fasta")


class TestF06SBinsCacheAndMaterialization(unittest.TestCase):
    """F-06S-04: Defer external bins cache until executability passes, detect collisions, support symlinks & 07_reassembly cycle."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06s_bins_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))
        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_no_premature_materialization_when_blocked_downstream(self) -> None:
        valid_bins = self.fx.root / "valid_bins"
        valid_bins.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(valid_bins / "bin_01.fa")

        # Point --checkm2-db to a missing path so 08_checkm2 is blocked on database even though bins are valid
        missing_db = self.fx.root / "missing_checkm2.dmnd"
        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(valid_bins),
            "--checkm2-db", str(missing_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        for mode in (["--plan", "--plan-format", "json"], ["--dry-run"], []):
            res = self.fx.run_cli(mode + args)
            expected_rc = 0 if mode[:1] == ["--plan"] else 1
            self.assertEqual(res.returncode, expected_rc, f"mode={mode} stderr={res.stderr}")
            self.assertFalse(self.fx.outdir.exists())
            self.assertFalse((self.fx.outdir / "00_inputs" / "external_bins").exists())

    def test_normalized_destination_collision_rejected_before_materialization(self) -> None:
        coll_bins = self.fx.root / "colliding_bins"
        coll_bins.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(coll_bins / "b1.fa")
        _create_synthetic_fasta(coll_bins / "b1.fna")

        py_res = discover_external_bins(str(coll_bins))
        self.assertEqual(py_res["status"], "invalid")
        self.assertEqual(py_res["diagnostic_code"], "bin-cache-name-collision")
        self.assertEqual(py_res["plan_reason"], "external-input-invalid")

        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(coll_bins),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        r_plan = self.fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(r_plan.returncode, 0, r_plan.stderr)
        chk = {s["stage_id"]: s for s in json.loads(r_plan.stdout)["plan"]}["08_checkm2"]
        self.assertEqual(chk["planned_action"], "blocked")
        self.assertEqual(chk["input_status"], "invalid")
        self.assertEqual(chk["reason_code"], "external-input-invalid")
        self.assertIn("bin-cache-name-collision", chk.get("diagnostic_codes", []))

        for mode in (["--dry-run"], []):
            r = self.fx.run_cli(mode + args)
            self.assertEqual(r.returncode, 1, r.stderr)
            self.assertFalse(self.fx.outdir.exists())

    def test_valid_external_symlink_cached_dereferenced_and_executed(self) -> None:
        import shutil

        ext_src = self.fx.root / "external_shared"
        ext_src.mkdir(parents=True, exist_ok=True)
        real_fa = ext_src / "shared_bin.fa"
        _create_synthetic_fasta(real_fa)

        bins_dir = self.fx.root / "bins_with_symlink"
        bins_dir.mkdir(parents=True, exist_ok=True)
        # Relative symlink to test dereferenced cache copy
        (bins_dir / "linked_bin.fna").symlink_to(Path("..") / "external_shared" / "shared_bin.fa")

        py_res = discover_external_bins(str(bins_dir))
        self.assertEqual(py_res["status"], "resolved")
        self.assertEqual(py_res["member_count"], 1)

        args = [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(bins_dir),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        # Run 1: materializes dereferenced cache and runs checkm2
        self.fx.clear_stub_log()
        res = self.fx.run_cli(args)
        self.assertEqual(res.returncode, 0, res.stderr)
        final_bins_dir = self.fx.outdir / "00_inputs" / "external_bins" / "current" / "final_bins"
        cached_fa = final_bins_dir / "linked_bin.fa"
        self.assertTrue(cached_fa.is_file())
        self.assertFalse(cached_fa.is_symlink())
        cached_files = sorted(p for p in final_bins_dir.iterdir() if p.is_file())
        self.assertEqual(len(cached_files), py_res["member_count"])
        self.assertIn("checkm2", self.fx.stub_invocations())

        # Run 2: direct-consumer 08_checkm2 reuse without executing checkm2
        self.fx.clear_stub_log()
        res2 = self.fx.run_cli(args)
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertNotIn("checkm2", self.fx.stub_invocations())

        # Dry-run reuse creates no external_bins cache
        ext_cache_root = self.fx.outdir / "00_inputs" / "external_bins"
        shutil.rmtree(ext_cache_root)
        self.assertFalse(ext_cache_root.exists())
        res_dry = self.fx.run_cli(["--dry-run"] + args)
        self.assertEqual(res_dry.returncode, 0, res_dry.stderr)
        self.assertFalse(ext_cache_root.exists())

    def test_external_bins_07_reassembly_checkpoint_cycle(self) -> None:
        bins_dir = self.fx.root / "bins_for_reassembly"
        bins_dir.mkdir(parents=True, exist_ok=True)
        bin1 = bins_dir / "bin_01.fa"
        _create_synthetic_fasta(bin1)

        metawrap_prefix = self.fx.root / "fake_metawrap_prefix"
        self.fx.write_conda_meta(pkg_version="1.3.2", build="mw_0", prefix=metawrap_prefix, pkg_name="metawrap-mg")
        _write_executable(
            self.fx.stub_bin / "mamba",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then echo "mamba 1.5.8"; exit 0; fi
if [[ "${{1:-}}" == "env" && "${{2:-}}" == "list" ]]; then
    printf '# conda environments:\\nbase * %s\\nmetawrap_env %s\\ncheckm2_env %s\\n' \
        "{self.fx.conda_prefix}" "{metawrap_prefix}" "{self.fx.checkm2_prefix}"
    exit 0
fi
if [[ "${{1:-}}" == "run" && "${{2:-}}" == "-n" ]]; then
    env_name="$3"
    shift 3
    case "${{env_name}}" in
        metawrap_env) export CONDA_PREFIX="{metawrap_prefix}" ;;
        checkm2_env) export CONDA_PREFIX="{self.fx.checkm2_prefix}" ;;
        *) export CONDA_PREFIX="{self.fx.conda_prefix}" ;;
    esac
    exec "$@"
fi
""",
        )
        _write_executable(
            self.fx.stub_bin / "metawrap",
            """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then
    echo "metaWRAP v=1.3.2"
    exit 0
fi
if [[ "${1:-}" == "reassemble_bins" ]]; then
    echo "metawrap" >> "${STUB_INVOCATION_LOG}"
    out=""
    shift
    while (( $# > 0 )); do
        case "$1" in
            -o) out="$2"; shift 2 ;;
            *) shift ;;
        esac
    done
    mkdir -p "${out}/reassembled_bins"
    printf '>reasm_1\\nACGTACGTACGT\\n' > "${out}/reassembled_bins/bin.1.fa"
    exit 0
fi
exit 0
""",
        )

        args = [
            "--engine", "mamba",
            "--reads-dir", str(self.fx.reads_dir),
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(bins_dir),
            "--reassembly",
            "--checkm2-db", str(self.fx.checkm2_db),
        ] + INACTIVE_STAGE_FLAGS

        # Run 1: both 07_reassembly and 08_checkm2 run
        self.fx.clear_stub_log()
        r1 = self.fx.run_cli(args)
        self.assertEqual(r1.returncode, 0, r1.stderr)
        self.assertIn("metawrap", self.fx.stub_invocations())
        self.assertIn("checkm2", self.fx.stub_invocations())

        # Run 2: unchanged external bins -> reuse both
        r_plan2 = self.fx.run_cli(["--plan", "--plan-format", "json"] + args)
        self.assertEqual(r_plan2.returncode, 0, r_plan2.stderr)
        st2 = {s["stage_id"]: s for s in json.loads(r_plan2.stdout)["plan"]}
        self.assertEqual(st2["07_reassembly"]["planned_action"], "reuse")
        self.assertEqual(st2["08_checkm2"]["planned_action"], "reuse")

        self.fx.clear_stub_log()
        r2 = self.fx.run_cli(args)
        self.assertEqual(r2.returncode, 0, r2.stderr)
        self.assertEqual(self.fx.stub_invocations(), [])

        # Run 3: mutate bin_01.fa -> 07_reassembly & downstream 08_checkm2 rerun
        _create_synthetic_fasta(bin1, header="seq1_mod", seq="ACGTACGTACGTACGTACGTACGT")
        r3 = self.fx.run_cli(args)
        self.assertEqual(r3.returncode, 0, r3.stderr)
        self.assertIn("metawrap", self.fx.stub_invocations())
        self.assertIn("checkm2", self.fx.stub_invocations())


class TestF06SHardeningAndGraph(unittest.TestCase):
    """F-06S-05 & Section 8: Dead 04_mapping removal, physical index dedup, strict ASCII FASTA, --json switch, top-level exit 3."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06s_hard_")
        self.tmpdir = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_dead_04_mapping_external_coverage_branch_removed(self) -> None:
        # Inspect evaluate_checkpoints_and_assign_actions 04_mapping block in run_metagenomics_pipeline.sh
        script_text = (REPO_ROOT / "run_metagenomics_pipeline.sh").read_text(encoding="utf-8")
        eval_fn = script_text.index("evaluate_checkpoints_and_assign_actions()")
        start = script_text.index("04_mapping)", eval_fn)
        end = script_text.index("05a_vamb|05b_metabinner|05c_comebin)", start)
        mapping_block = script_text[start:end]
        self.assertNotIn('COVERAGE_SOURCE:-internal}" == external', mapping_block)
        self.assertNotIn("BAM_MANIFEST_INPUT", mapping_block)

    def test_duplicate_physical_index_and_bam_plan_reason(self) -> None:
        b1 = self.tmpdir / "s1.bam"; _create_synthetic_bam(b1, size=200)
        b2 = self.tmpdir / "s2.bam"; _create_synthetic_bam(b2, size=220)
        shared_bai = self.tmpdir / "shared.bam.bai"; _create_synthetic_bai(shared_bai, size=90)
        link_bai = self.tmpdir / "alias.bam.bai"; link_bai.symlink_to(shared_bai)

        # Duplicate physical index via symlink
        m_idx = self.tmpdir / "dup_idx.tsv"
        m_idx.write_text(
            f"sample_id\tbam\tindex\ns1\t{b1.name}\t{shared_bai.name}\ns2\t{b2.name}\t{link_bai.name}\n",
            encoding="utf-8",
        )
        res_idx = parse_external_bam_manifest(str(m_idx))
        self.assertEqual(res_idx["status"], "invalid")
        self.assertEqual(res_idx["diagnostic_code"], "duplicate-physical-index")
        self.assertEqual(res_idx["plan_reason"], "external-input-invalid")

        # Duplicate physical BAM includes plan_reason=external-input-invalid
        link_bam = self.tmpdir / "s2_alias.bam"; link_bam.symlink_to(b1)
        i2 = self.tmpdir / "s2_alias.bam.bai"; _create_synthetic_bai(i2, size=92)
        m_bam = self.tmpdir / "dup_bam.tsv"
        m_bam.write_text(
            f"sample_id\tbam\tindex\ns1\t{b1.name}\t{shared_bai.name}\ns2\t{link_bam.name}\t{i2.name}\n",
            encoding="utf-8",
        )
        res_bam = parse_external_bam_manifest(str(m_bam))
        self.assertEqual(res_bam["status"], "invalid")
        self.assertEqual(res_bam["diagnostic_code"], "duplicate-physical-bam")
        self.assertEqual(res_bam["plan_reason"], "external-input-invalid")

    def test_fasta_rejects_nbsp_and_unicode_whitespace_allows_ascii(self) -> None:
        # Reject NBSP (\u00a0) in sequence or whitespace position
        nbsp_fa = self.tmpdir / "nbsp.fa"
        nbsp_fa.write_text(">contig1\nACGT\u00a0ACGT\n", encoding="utf-8")
        ok, diag, _ = validate_bounded_fasta(str(nbsp_fa))
        self.assertFalse(ok)
        self.assertEqual(diag, "invalid-bin-fasta")

        nbsp_only_fa = self.tmpdir / "nbsp_only.fa"
        nbsp_only_fa.write_text(">contig1\n\u00a0\nACGT\n", encoding="utf-8")
        ok2, diag2, _ = validate_bounded_fasta(str(nbsp_only_fa))
        self.assertFalse(ok2)
        self.assertEqual(diag2, "invalid-bin-fasta")

        # Accept standard ASCII whitespace only
        ascii_fa = self.tmpdir / "ascii.fa"
        ascii_fa.write_text(" \t\r\n>contig1\r\nACGT \t ACGT\r\n", encoding="utf-8")
        ok3, _, _ = validate_bounded_fasta(str(ascii_fa))
        self.assertTrue(ok3)

    def test_json_flag_toggle_and_top_level_exception_handler(self) -> None:
        bins_dir = self.tmpdir / "bins_cli"
        bins_dir.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(bins_dir / "b1.fa")

        ep = REPO_ROOT / "scripts" / "execution_plan.py"
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"

        # Without --json -> human-readable summary (not JSON)
        r_text = _run_repo_python_subprocess(
            str(ep), "discover-bins", "--bins-dir", str(bins_dir), env_extra=env
        )
        self.assertEqual(r_text.returncode, 0, r_text.stderr)
        self.assertIn("status: resolved", r_text.stdout)
        with self.assertRaises(json.JSONDecodeError):
            json.loads(r_text.stdout)

        # With --json -> strict JSON
        r_json = _run_repo_python_subprocess(
            str(ep), "discover-bins", "--json", "--bins-dir", str(bins_dir), env_extra=env
        )
        self.assertEqual(r_json.returncode, 0, r_json.stderr)
        parsed = json.loads(r_json.stdout)
        self.assertEqual(parsed["status"], "resolved")

        # Empty --manifest="" / --bins-dir="" returns unavailable rc=1 rather than missing arg error
        r_empty = _run_repo_python_subprocess(
            str(ep), "discover-bins", "--json", "--bins-dir=", env_extra=env
        )
        self.assertEqual(r_empty.returncode, 1)
        self.assertEqual(json.loads(r_empty.stdout)["status"], "unavailable")

        # Top-level unexpected Exception produces clean exit=3, empty stdout, no Python traceback on stderr
        crash_harness = f"""
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, {str(REPO_ROOT / "scripts")!r})
import execution_plan
def boom(_):
    raise RuntimeError("simulated-unexpected-crash")
execution_plan.discover_external_bins = boom
sys.argv = ["execution_plan.py", "discover-bins", "--json", "--bins-dir", "/tmp"]
execution_plan.main()
"""
        r_crash = _run_repo_python_subprocess(
            "-c", crash_harness, env_extra=env
        )
        self.assertEqual(r_crash.returncode, 3)
        self.assertEqual(r_crash.stdout, "")
        self.assertIn("RuntimeError", r_crash.stderr)
        self.assertNotIn("Traceback (most recent call last)", r_crash.stderr)

    def test_decode_external_input_payload_unit_checks(self) -> None:
        with self.assertRaises(ExecutionPlanInternalError):
            decode_external_input_payload(b"", "bam-manifest", 0)
        with self.assertRaises(ExecutionPlanInternalError):
            decode_external_input_payload(b'{"status":"resolved"} {"x":1}', "bam-manifest", 0)
        with self.assertRaises(ExecutionPlanInternalError):
            decode_external_input_payload(
                b'{"status":"unavailable","status":"resolved"}',
                "external-bins",
                0,
            )


class TestF06TCacheTransactions(unittest.TestCase):
    """F-06T: Transactional external-bins cache staging, TOCTOU defense, materialization gate, and transport hardening."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06t_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))
        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _base_checkm2_args(self, bins_dir: Path, extra_flags: Optional[List[str]] = None) -> List[str]:
        return [
            "--engine", "mamba",
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(bins_dir),
            "--checkm2-db", str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS + (extra_flags or [])

    def _install_metawrap_stubs(self) -> None:
        metawrap_prefix = self.fx.root / "fake_metawrap_prefix"
        self.fx.write_conda_meta(pkg_version="1.3.2", build="mw_0", prefix=metawrap_prefix, pkg_name="metawrap-mg")
        _write_executable(
            self.fx.stub_bin / "mamba",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then echo "mamba 1.5.8"; exit 0; fi
if [[ "${{1:-}}" == "env" && "${{2:-}}" == "list" ]]; then
    printf '# conda environments:\\nbase * %s\\nmetawrap_env %s\\ncheckm2_env %s\\n' \\
        "{self.fx.conda_prefix}" "{metawrap_prefix}" "{self.fx.checkm2_prefix}"
    exit 0
fi
if [[ "${{1:-}}" == "run" && "${{2:-}}" == "-n" ]]; then
    env_name="$3"
    shift 3
    case "${{env_name}}" in
        metawrap_env) export CONDA_PREFIX="{metawrap_prefix}" ;;
        checkm2_env) export CONDA_PREFIX="{self.fx.checkm2_prefix}" ;;
        *) export CONDA_PREFIX="{self.fx.conda_prefix}" ;;
    esac
    exec "$@"
fi
""",
        )
        _write_executable(
            self.fx.stub_bin / "metawrap",
            """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then
    echo "metaWRAP v=1.3.2"
    exit 0
fi
if [[ "${1:-}" == "reassemble_bins" ]]; then
    echo "metawrap" >> "${STUB_INVOCATION_LOG}"
    out=""
    shift
    while (( $# > 0 )); do
        case "$1" in
            -o) out="$2"; shift 2 ;;
            *) shift ;;
        esac
    done
    mkdir -p "${out}/reassembled_bins"
    printf '>reasm_1\\nACGTACGTACGT\\n' > "${out}/reassembled_bins/bin.1.fa"
    exit 0
fi
exit 0
""",
        )

    def _install_staging_cp_hook(self, body_on_staging: str) -> Path:
        cp_count_file = self.fx.root / "cp_staging_count.txt"
        cp_count_file.write_text("0\n", encoding="utf-8")
        real_cp = "/bin/cp" if Path("/bin/cp").exists() else "/usr/bin/cp"
        hook_path = self.fx.stub_bin / "cp"
        _write_executable(
            hook_path,
            f"""#!/usr/bin/env bash
set -euo pipefail
dest="${{@: -1}}"
src="${{@: -2:1}}"
if [[ "${{dest}}" == */00_inputs/external_bins/.staging.*/final_bins/* ]]; then
    cnt="$(cat "{cp_count_file}")"
    cnt=$((cnt + 1))
    printf '%s\\n' "${{cnt}}" > "{cp_count_file}"
{body_on_staging}
fi
exec "{real_cp}" "$@"
""",
        )
        return hook_path

    def _build_post_freeze_mutator_wrapper(self, name: str, mutate_py_snippet: str, bins_dir: Path, flag_dir: Optional[Path] = None) -> Path:
        root_dir = flag_dir or self.fx.root
        mock_scripts = root_dir / f"mock_scripts_{name}"
        mock_scripts.mkdir(parents=True, exist_ok=True)
        for src in (REPO_ROOT / "scripts").iterdir():
            if src.name != "execution_plan.py" and src.suffix == ".py":
                target = mock_scripts / src.name
                if not target.exists():
                    target.symlink_to(src)

        validated_flag = root_dir / f"validated_{name}.flag"
        mutated_flag = root_dir / f"mutated_{name}.flag"
        (mock_scripts / "execution_plan.py").write_text(
            f"""#!/usr/bin/env python3
import os, runpy, sys
from pathlib import Path
sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

cmd = sys.argv[1] if len(sys.argv) > 1 else ""
val_flag = Path({str(validated_flag)!r})
mut_flag = Path({str(mutated_flag)!r})
bins_dir = Path({str(bins_dir)!r})

if cmd == "discover-bins" and val_flag.exists() and not mut_flag.exists():
    mut_flag.write_text("done\\n", encoding="utf-8")
{mutate_py_snippet}

sys.path.insert(0, {str(REPO_ROOT / "scripts")!r})
try:
    runpy.run_path({str(REPO_ROOT / "scripts" / "execution_plan.py")!r}, run_name="__main__")
finally:
    if cmd == "validate":
        val_flag.write_text("validated\\n", encoding="utf-8")
""",
            encoding="utf-8",
        )
        wrapper = root_dir / f"run_wrapper_{name}.sh"
        wrapper.write_text(
            (REPO_ROOT / "run_metagenomics_pipeline.sh").read_text(encoding="utf-8").replace(
                'PIPELINE_SCRIPTS_DIR="${PIPELINE_DIR}/scripts"',
                f'PIPELINE_SCRIPTS_DIR="{mock_scripts}"',
                1,
            ),
            encoding="utf-8",
        )
        wrapper.chmod(0o755)
        return wrapper

    @staticmethod
    def _assert_manifest_complete(manifest_path: Path, expected_fp: str, expected_cnt: int) -> None:
        text = manifest_path.read_text(encoding="utf-8")
        kv: Dict[str, str] = {}
        bins: List[str] = []
        for raw_line in text.splitlines():
            k, v = raw_line.split("=", 1)
            if k == "member_bin":
                bins.append(v)
            else:
                assert k not in kv, f"Duplicate scalar field {k} in manifest:\n{text}"
                kv[k] = v
        assert kv.get("generation_id") == manifest_path.resolve().parent.name, text
        assert kv.get("method") == "metadata-v1", text
        assert kv.get("source_fingerprint") == expected_fp, text
        assert kv.get("member_count") == str(expected_cnt), text
        assert kv.get("completion_status") == "complete", text
        assert bool(kv.get("source_dir")), text
        assert bool(kv.get("created_at_utc")), text
        assert len(bins) == expected_cnt, text

    def test_partial_copy_failure_no_prior_cache(self) -> None:
        bins_dir = self.fx.root / "bins_two"
        bins_dir.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(bins_dir / "bin_01.fa", header="c1", seq="ACGT" * 10)
        _create_synthetic_fasta(bins_dir / "bin_02.fa", header="c2", seq="TGCA" * 10)

        self._install_staging_cp_hook(
            '    if (( cnt == 2 )); then\n        echo "injected cp failure on 2nd copy" >&2\n        exit 1\n    fi\n'
        )
        self.fx.clear_stub_log()
        res = self.fx.run_cli(self._base_checkm2_args(bins_dir))
        self.assertNotEqual(res.returncode, 0)

        ext_root = self.fx.outdir / "00_inputs" / "external_bins"
        self.assertFalse((ext_root / "current").exists())
        self.assertFalse((ext_root / "current").is_symlink())
        self.assertFalse((ext_root / "current" / "external_bins_manifest.tsv").exists())
        if ext_root.exists():
            leftover = [p.name for p in ext_root.iterdir() if p.name.startswith(".staging.")]
            self.assertEqual(leftover, [])
        self.assertEqual(self.fx.stub_invocations(), [])
        self.assertFalse((self.fx.outdir / ".checkpoints" / "08_checkm2.done").exists())

    def test_partial_copy_failure_preserves_prior_valid_cache_and_retry_recovers(self) -> None:
        bins_dir = self.fx.root / "bins_v1_v2"
        bins_dir.mkdir(parents=True, exist_ok=True)
        b1 = bins_dir / "bin_01.fa"
        b2 = bins_dir / "bin_02.fa"
        _create_synthetic_fasta(b1, header="v1_1", seq="ACGT" * 10)
        _create_synthetic_fasta(b2, header="v1_2", seq="TGCA" * 10)
        v1_disc = discover_external_bins(str(bins_dir))
        self.assertEqual(v1_disc["status"], "resolved")

        args = self._base_checkm2_args(bins_dir)

        # Run 1: establish valid V1 cache and checkpoint
        self.fx.clear_stub_log()
        r1 = self.fx.run_cli(args)
        self.assertEqual(r1.returncode, 0, r1.stderr)
        self.assertIn("checkm2", self.fx.stub_invocations())

        ext_root = self.fx.outdir / "00_inputs" / "external_bins"
        current = ext_root / "current"
        self.assertTrue(current.is_symlink())
        v1_gen = current.resolve()
        self.assertTrue((v1_gen / ".complete").is_file())
        v1_manifest_text = (current / "external_bins_manifest.tsv").read_text(encoding="utf-8")
        self._assert_manifest_complete(current / "external_bins_manifest.tsv", v1_disc["fingerprint"], 2)
        v1_b1_bytes = (current / "final_bins" / "bin_01.fa").read_bytes()
        v1_b2_bytes = (current / "final_bins" / "bin_02.fa").read_bytes()
        done_ckpt = self.fx.outdir / ".checkpoints" / "08_checkm2.done"
        self.assertTrue(done_ckpt.is_file())

        # Mutate source to V2 before Run 2, and fail on 2nd copy into staging
        _create_synthetic_fasta(b1, header="v2_1", seq="AAAA" * 20)
        _create_synthetic_fasta(b2, header="v2_2", seq="CCCC" * 22)
        v2_disc = discover_external_bins(str(bins_dir))
        self.assertEqual(v2_disc["status"], "resolved")
        self.assertNotEqual(v2_disc["fingerprint"], v1_disc["fingerprint"])

        cp_hook = self._install_staging_cp_hook(
            '    if (( cnt == 2 )); then\n        echo "injected 2nd copy failure on V2" >&2\n        exit 1\n    fi\n'
        )
        self.fx.clear_stub_log()
        r2 = self.fx.run_cli(args)
        self.assertNotEqual(r2.returncode, 0)

        # Prior V1 generation and manifest remain completely untouched and unmixed
        self.assertTrue(current.is_symlink())
        self.assertEqual(current.resolve(), v1_gen)
        self.assertTrue((v1_gen / ".complete").is_file())
        self.assertEqual((current / "external_bins_manifest.tsv").read_text(encoding="utf-8"), v1_manifest_text)
        self.assertEqual((current / "final_bins" / "bin_01.fa").read_bytes(), v1_b1_bytes)
        self.assertEqual((current / "final_bins" / "bin_02.fa").read_bytes(), v1_b2_bytes)
        self.assertEqual([p.name for p in ext_root.iterdir() if p.name.startswith(".staging.")], [])
        self.assertEqual(self.fx.stub_invocations(), [])

        # Run 3: remove cp hook and retry -> V2 generation promoted cleanly and stage executes
        cp_hook.unlink()
        self.fx.clear_stub_log()
        r3 = self.fx.run_cli(args)
        self.assertEqual(r3.returncode, 0, r3.stderr)
        v2_gen = current.resolve()
        self.assertNotEqual(v2_gen, v1_gen)
        self.assertTrue((v2_gen / ".complete").is_file())
        self._assert_manifest_complete(current / "external_bins_manifest.tsv", v2_disc["fingerprint"], 2)
        self.assertEqual((current / "final_bins" / "bin_01.fa").read_bytes(), b1.read_bytes())
        self.assertEqual((current / "final_bins" / "bin_02.fa").read_bytes(), b2.read_bytes())
        self.assertIn("checkm2", self.fx.stub_invocations())
        self.assertTrue(done_ckpt.is_file())

    def test_post_freeze_mutations_fail_preserve_prior_cache_no_stage_or_checkpoint(self) -> None:
        scenarios = [
            (
                "size",
                '    b1 = bins_dir / "bin_01.fa"\n'
                '    b1.write_text(">v2_changed\\n" + "ACGT" * 25 + "\\n", encoding="utf-8")\n',
            ),
            (
                "mtime_ns",
                '    b1 = bins_dir / "bin_01.fa"\n'
                '    st = b1.stat()\n'
                '    os.utime(b1, ns=(st.st_atime_ns, st.st_mtime_ns + 5000000))\n',
            ),
            (
                "symlink_target",
                '    alt = bins_dir.parent / "alt_target.fa"\n'
                '    alt.write_text(">alt\\n" + "GGGG" * 16 + "\\n", encoding="utf-8")\n'
                '    b1 = bins_dir / "bin_01.fa"\n'
                '    b1.unlink()\n'
                '    b1.symlink_to(alt)\n',
            ),
            (
                "member_add",
                '    (bins_dir / "bin_03.fa").write_text(">c3\\n" + "TTTT" * 12 + "\\n", encoding="utf-8")\n',
            ),
            (
                "member_remove",
                '    (bins_dir / "bin_02.fa").unlink()\n',
            ),
            (
                "member_replace",
                '    b1 = bins_dir / "bin_01.fa"\n'
                '    b1.unlink()\n'
                '    b1.write_text(">replaced\\n" + "ATAT" * 18 + "\\n", encoding="utf-8")\n',
            ),
            (
                "file_type_change",
                '    ext_copy = bins_dir.parent / "ext_same_stat.fa"\n'
                '    b1 = bins_dir / "bin_01.fa"\n'
                '    st = b1.stat()\n'
                '    ext_copy.write_bytes(b1.read_bytes())\n'
                '    os.utime(ext_copy, ns=(st.st_atime_ns, st.st_mtime_ns))\n'
                '    b1.unlink()\n'
                '    b1.symlink_to(ext_copy)\n',
            ),
        ]

        for label, snippet in scenarios:
            with self.subTest(mutation=label):
                sub_fx = StubPipelineFixture(self.fx.root / f"pf_{label}")
                asm = sub_fx.root / "assembly.fa"
                _create_synthetic_fasta(asm, header="contig1")
                ext_target = sub_fx.root / "orig_sym_target.fa"
                _create_synthetic_fasta(ext_target, header="sym_a", seq="ACGT" * 11)

                bins_dir = sub_fx.root / "bins"
                bins_dir.mkdir(parents=True, exist_ok=True)
                _create_synthetic_fasta(bins_dir / "bin_01.fa", header="s1", seq="ACGT" * 12)
                _create_synthetic_fasta(bins_dir / "bin_02.fa", header="s2", seq="TGCA" * 12)
                if label == "symlink_target":
                    (bins_dir / "bin_01.fa").unlink()
                    (bins_dir / "bin_01.fa").symlink_to(ext_target)

                args = [
                    "--engine", "mamba",
                    "-a", str(asm),
                    "--outdir", str(sub_fx.outdir),
                    "--tmpdir", str(sub_fx.tmpdir),
                    "--no-binning",
                    "--bins-dir", str(bins_dir),
                    "--checkm2-db", str(sub_fx.checkm2_db),
                    "--no-reassembly",
                ] + INACTIVE_STAGE_FLAGS

                # Step 1: establish prior V1 valid cache
                sub_fx.clear_stub_log()
                r1 = sub_fx.run_cli(args)
                self.assertEqual(r1.returncode, 0, f"{label} r1 stderr={r1.stderr}")
                ext_root = sub_fx.outdir / "00_inputs" / "external_bins"
                current = ext_root / "current"
                v1_gen = current.resolve()
                v1_manifest = (current / "external_bins_manifest.tsv").read_text(encoding="utf-8")

                # Step 2: update bins for planned V2, then apply post-freeze mutation BEFORE cache write
                if label == "symlink_target":
                    _create_synthetic_fasta(ext_target, header="sym_v2", seq="ACGT" * 14)
                else:
                    _create_synthetic_fasta(bins_dir / "bin_01.fa", header="v2_base", seq="GCTA" * 15)
                ckpt_dir = sub_fx.outdir / ".checkpoints"
                done_file = ckpt_dir / "08_checkm2.done"
                done_mtime_before = done_file.stat().st_mtime_ns

                wrapper = self._build_post_freeze_mutator_wrapper(label, snippet, bins_dir, flag_dir=sub_fx.root)
                sub_fx.clear_stub_log()
                r2 = subprocess.run(
                    ["bash", str(wrapper)] + args,
                    env=sub_fx.build_env(),
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                self.assertNotEqual(r2.returncode, 0, f"{label} unexpectedly passed")
                self.assertTrue((sub_fx.root / f"mutated_{label}.flag").is_file(), f"{label} hook never fired")
                self.assertEqual(current.resolve(), v1_gen, f"{label} mutated current symlink")
                self.assertEqual((current / "external_bins_manifest.tsv").read_text(encoding="utf-8"), v1_manifest)
                self.assertEqual([p.name for p in ext_root.iterdir() if p.name.startswith(".staging.")], [])
                self.assertEqual(sub_fx.stub_invocations(), [])
                self.assertEqual(done_file.stat().st_mtime_ns, done_mtime_before)

    def test_discovery_to_copy_symlink_race_and_same_size_inode_race(self) -> None:
        # Case A: symlink target swapped right before cp with identical byte length -> must abort before promotion
        target_a = self.fx.root / "target_a.fa"
        target_b = self.fx.root / "target_b.fa"
        _create_synthetic_fasta(target_a, header="seqA", seq="AAAA" * 10)
        _create_synthetic_fasta(target_b, header="seqB", seq="TTTT" * 10)
        self.assertEqual(target_a.stat().st_size, target_b.stat().st_size)

        bins_dir = self.fx.root / "bins_sym_race"
        bins_dir.mkdir(parents=True, exist_ok=True)
        sym = bins_dir / "bin_01.fa"
        sym.symlink_to(target_a)

        cp_hook = self._install_staging_cp_hook(
            f'    if [[ "${{src}}" == "{sym}" ]]; then\n'
            f'        ln -sfn "{target_b}" "{sym}"\n'
            f'    fi\n'
        )
        self.fx.clear_stub_log()
        r_race = self.fx.run_cli(self._base_checkm2_args(bins_dir))
        self.assertNotEqual(r_race.returncode, 0)
        ext_root = self.fx.outdir / "00_inputs" / "external_bins"
        self.assertFalse((ext_root / "current").exists())
        self.assertEqual([p.name for p in ext_root.iterdir() if p.name.startswith(".staging.")], [])
        self.assertEqual(self.fx.stub_invocations(), [])
        self.assertFalse((self.fx.outdir / ".checkpoints" / "08_checkm2.done").exists())

        # Case B: same-name regular replacement with preserved size & mtime_ns during copy -> caught via inode change
        cp_hook.unlink()
        reg_dir = self.fx.root / "bins_inode_race"
        reg_dir.mkdir(parents=True, exist_ok=True)
        reg_bin = reg_dir / "bin_01.fa"
        reg_bin.write_bytes(target_a.read_bytes())
        orig_st = reg_bin.stat()
        alt_reg = self.fx.root / "alt_same_stat_regular.fa"
        alt_reg.write_bytes(target_b.read_bytes())

        self._install_staging_cp_hook(
            f"""    if [[ "${{src}}" == "{reg_bin}" ]]; then
        PYTHONDONTWRITEBYTECODE=1 python3 -B -c 'import os, shutil, sys; tmp = sys.argv[2] + ".tmp"; shutil.copy2(sys.argv[1], tmp); os.utime(tmp, ns=({orig_st.st_atime_ns}, {orig_st.st_mtime_ns})); os.replace(tmp, sys.argv[2])' "{alt_reg}" "{reg_bin}"
    fi
"""
        )
        self.fx.clear_stub_log()
        fx_b = StubPipelineFixture(self.fx.root / "inode_race_fx")
        asm_b = fx_b.root / "assembly.fa"
        _create_synthetic_fasta(asm_b, header="contig1")
        args_b = [
            "--engine", "mamba",
            "-a", str(asm_b),
            "--outdir", str(fx_b.outdir),
            "--tmpdir", str(fx_b.tmpdir),
            "--no-binning",
            "--bins-dir", str(reg_dir),
            "--checkm2-db", str(fx_b.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS
        r_inode = subprocess.run(
            ["bash", str(SCRIPT_PATH)] + args_b,
            env=fx_b.build_env(path_override=f"{self.fx.stub_bin}:{fx_b.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        self.assertNotEqual(r_inode.returncode, 0)
        ext_root_b = fx_b.outdir / "00_inputs" / "external_bins"
        self.assertFalse((ext_root_b / "current").exists())
        self.assertEqual([p.name for p in ext_root_b.iterdir() if p.name.startswith(".staging.")], [])
        self.assertFalse((fx_b.outdir / ".checkpoints" / "08_checkm2.done").exists())

    def test_materialization_gate_across_modes_consumers_and_reuse(self) -> None:
        bins_dir = self.fx.root / "gate_bins"
        bins_dir.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(bins_dir / "bin_01.fa")
        disc = discover_external_bins(str(bins_dir))
        self.assertEqual(disc["status"], "resolved")

        # 1. Unused external bins (--no-reassembly --no-checkm2) -> no cache
        fx_unused = StubPipelineFixture(self.fx.root / "gate_unused")
        r_unused = fx_unused.run_cli([
            "--engine", "mamba",
            "--reads-dir", str(fx_unused.reads_dir),
            "--outdir", str(fx_unused.outdir),
            "--tmpdir", str(fx_unused.tmpdir),
            "--no-fastp", "--no-kraken2", "--no-megahit", "--no-mapping", "--no-binning",
            "--bins-dir", str(bins_dir),
            "--no-reassembly", "--no-checkm2",
            "--no-mag-filtering", "--no-gtdbtk", "--no-coverm", "--no-summary",
        ])
        self.assertEqual(r_unused.returncode, 0, r_unused.stderr)
        self.assertFalse((fx_unused.outdir / "00_inputs" / "external_bins").exists())

        # 2. Disabled consumers via --stop-after mapping (while checkm2/reassembly stay enabled) -> no cache
        fx_stop = StubPipelineFixture(self.fx.root / "gate_stop")
        asm_stop = fx_stop.root / "asm.fa"
        _create_synthetic_fasta(asm_stop, header="contig1")
        r_stop = fx_stop.run_cli([
            "--engine", "mamba",
            "--reads-dir", str(fx_stop.reads_dir),
            "-a", str(asm_stop),
            "--outdir", str(fx_stop.outdir),
            "--tmpdir", str(fx_stop.tmpdir),
            "--no-fastp", "--no-kraken2", "--no-megahit", "--mapping", "--no-binning",
            "--bins-dir", str(bins_dir),
            "--checkm2-db", str(fx_stop.checkm2_db),
            "--no-reassembly",
            "--stop-after", "mapping",
            "--no-mag-filtering", "--no-gtdbtk", "--no-coverm", "--no-summary",
        ])
        self.assertEqual(r_stop.returncode, 0, r_stop.stderr)
        self.assertFalse((fx_stop.outdir / "00_inputs" / "external_bins").exists())

        # 3. Direct 08_checkm2 run creates cache; --dry-run beforehand & reuse-only afterwards do not
        fx_cm2 = StubPipelineFixture(self.fx.root / "gate_checkm2")
        asm_cm2 = fx_cm2.root / "asm.fa"
        _create_synthetic_fasta(asm_cm2, header="contig1")
        cm2_args = [
            "--engine", "mamba",
            "-a", str(asm_cm2),
            "--outdir", str(fx_cm2.outdir),
            "--tmpdir", str(fx_cm2.tmpdir),
            "--no-binning",
            "--bins-dir", str(bins_dir),
            "--checkm2-db", str(fx_cm2.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

        for gate_flag in (["--plan", "--plan-format", "json"], ["--plan", "--strict-plan"], ["--print-config"], ["--versions"], ["--dry-run"]):
            r_gate = fx_cm2.run_cli(gate_flag + cm2_args)
            self.assertEqual(r_gate.returncode, 0, f"flag={gate_flag} stderr={r_gate.stderr}")
            self.assertFalse((fx_cm2.outdir / "00_inputs" / "external_bins").exists(), f"flag={gate_flag} created cache")

        r_blocked = fx_cm2.run_cli([
            "--engine", "mamba", "-a", str(asm_cm2), "--outdir", str(fx_cm2.outdir),
            "--tmpdir", str(fx_cm2.tmpdir), "--no-binning", "--bins-dir", str(bins_dir),
            "--checkm2-db", str(fx_cm2.root / "missing.dmnd"), "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS)
        self.assertNotEqual(r_blocked.returncode, 0)
        self.assertFalse((fx_cm2.outdir / "00_inputs" / "external_bins").exists())

        r_run = fx_cm2.run_cli(cm2_args)
        self.assertEqual(r_run.returncode, 0, r_run.stderr)
        ext_cm2 = fx_cm2.outdir / "00_inputs" / "external_bins"
        cur_cm2 = ext_cm2 / "current"
        self.assertTrue(cur_cm2.is_symlink())
        gen_before = cur_cm2.resolve()
        link_mtime_before = cur_cm2.lstat().st_mtime_ns
        self._assert_manifest_complete(cur_cm2 / "external_bins_manifest.tsv", disc["fingerprint"], 1)

        # Install failing cp hook inside fx_cm2.stub_bin to prove reuse never invokes cache materialization
        _write_executable(
            fx_cm2.stub_bin / "cp",
            '#!/usr/bin/env bash\n'
            'if [[ "${@: -1}" == */00_inputs/external_bins/* ]]; then exit 99; fi\n'
            'exec /bin/cp "$@"\n',
        )
        r_reuse = fx_cm2.run_cli(cm2_args)
        self.assertEqual(r_reuse.returncode, 0, r_reuse.stderr)
        self.assertEqual(cur_cm2.resolve(), gen_before)
        self.assertEqual(cur_cm2.lstat().st_mtime_ns, link_mtime_before)

        # 4. 07_reassembly --stop-after reassembly creates cache; next run reuses 07_reassembly while 08_checkm2 runs without rematerializing
        self._install_metawrap_stubs()
        reasm_args = [
            "--engine", "mamba",
            "--reads-dir", str(self.fx.reads_dir),
            "-a", str(self.assembly_fa),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir", str(bins_dir),
            "--reassembly",
            "--checkm2-db", str(self.fx.checkm2_db),
        ] + INACTIVE_STAGE_FLAGS
        r_reasm_only = self.fx.run_cli(reasm_args + ["--stop-after", "reassembly"])
        self.assertEqual(r_reasm_only.returncode, 0, r_reasm_only.stderr)
        cur_reasm = self.fx.outdir / "00_inputs" / "external_bins" / "current"
        self.assertTrue(cur_reasm.is_symlink())
        gen_reasm = cur_reasm.resolve()
        self._assert_manifest_complete(cur_reasm / "external_bins_manifest.tsv", disc["fingerprint"], 1)

        # Now run full (07_reassembly=reuse, 08_checkm2=run): external bins must NOT be rematerialized
        self._install_staging_cp_hook('    exit 99\n')
        self.fx.clear_stub_log()
        r_cm2_after_reasm = self.fx.run_cli(reasm_args)
        self.assertEqual(r_cm2_after_reasm.returncode, 0, r_cm2_after_reasm.stderr)
        self.assertEqual(cur_reasm.resolve(), gen_reasm)
        self.assertNotIn("metawrap", self.fx.stub_invocations())
        self.assertIn("checkm2", self.fx.stub_invocations())

        # Pure reuse of both 07_reassembly and 08_checkm2 must also leave cache untouched
        self.fx.clear_stub_log()
        r_reasm_reuse = self.fx.run_cli(reasm_args)
        self.assertEqual(r_reasm_reuse.returncode, 0, r_reasm_reuse.stderr)
        self.assertEqual(cur_reasm.resolve(), gen_reasm)
        self.assertEqual(self.fx.stub_invocations(), [])

    def test_consumer_validation_rejects_incomplete_or_corrupt_cache(self) -> None:
        bins_dir = self.fx.root / "src_bins"
        bins_dir.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(bins_dir / "b1.fa", header="s1", seq="ACGT" * 10)
        _create_synthetic_fasta(bins_dir / "b2.fa", header="s2", seq="TGCA" * 10)

        r1 = self.fx.run_cli(self._base_checkm2_args(bins_dir))
        self.assertEqual(r1.returncode, 0, r1.stderr)
        disc = discover_external_bins(str(bins_dir))

        cur_resolved = (self.fx.outdir / "00_inputs" / "external_bins" / "current").resolve()
        manifest_path = cur_resolved / "external_bins_manifest.tsv"
        final_bins = cur_resolved / "final_bins"
        complete_marker = cur_resolved / ".complete"

        base_manifest = manifest_path.read_text(encoding="utf-8")
        base_b1 = (final_bins / "b1.fa").read_bytes()
        base_b2 = (final_bins / "b2.fa").read_bytes()

        def _run_validate() -> subprocess.CompletedProcess:
            code = f"""
source "{SCRIPT_PATH}"
OUTDIR="{self.fx.outdir}"
BINS_DIR_INPUT="{bins_dir}"
BINS_SOURCE_RESOLVED="external"
RUN_REASSEMBLY=false
RUN_CHECKM2=true
PLAN_IS_FROZEN=true
STAGE_APPLICABILITY["07_reassembly"]="not-applicable"
STAGE_APPLICABILITY["08_checkm2"]="applicable"
STAGE_FROZEN_EXTERNAL_STATUS["08_checkm2"]="resolved"
STAGE_FROZEN_EXTERNAL_METHOD["08_checkm2"]="metadata-v1"
STAGE_FROZEN_EXTERNAL["08_checkm2"]="{disc['fingerprint']}"
STAGE_FROZEN_EXTERNAL_COUNT["08_checkm2"]="2"
EXTERNAL_BINS_CACHE_ROOT="${{OUTDIR}}/00_inputs/external_bins"
EXTERNAL_BINS_CURRENT="${{EXTERNAL_BINS_CACHE_ROOT}}/current"
EXTERNAL_FINAL_BINS_DIR="${{EXTERNAL_BINS_CURRENT}}/final_bins"
EXTERNAL_BINS_MANIFEST="${{EXTERNAL_BINS_CURRENT}}/external_bins_manifest.tsv"
validate_bins_dir "${{EXTERNAL_FINAL_BINS_DIR}}" "test cache"
"""
            return subprocess.run(
                ["bash", "-c", code],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                env=self.fx.build_env(),
            )

        self.assertEqual(_run_validate().returncode, 0)

        # Missing .complete marker
        complete_marker.unlink()
        self.assertNotEqual(_run_validate().returncode, 0)
        complete_marker.touch()

        # completion_status != complete
        manifest_path.write_text(base_manifest.replace("completion_status=complete", "completion_status=partial"), encoding="utf-8")
        self.assertNotEqual(_run_validate().returncode, 0)
        manifest_path.write_text(base_manifest, encoding="utf-8")

        # Extra file inside final_bins
        extra = final_bins / "extra.fa"
        _create_synthetic_fasta(extra)
        self.assertNotEqual(_run_validate().returncode, 0)
        extra.unlink()

        # Symlink inside final_bins
        (final_bins / "b1.fa").unlink()
        (final_bins / "b1.fa").symlink_to(bins_dir / "b1.fa")
        self.assertNotEqual(_run_validate().returncode, 0)
        (final_bins / "b1.fa").unlink()
        (final_bins / "b1.fa").write_bytes(base_b1)

        # Empty file inside final_bins
        (final_bins / "b2.fa").write_bytes(b"")
        self.assertNotEqual(_run_validate().returncode, 0)
        (final_bins / "b2.fa").write_bytes(base_b2)

        # Missing manifest
        manifest_path.unlink()
        self.assertNotEqual(_run_validate().returncode, 0)

    def test_optional_transport_hardening_missing_trailing_nul_exits_3(self) -> None:
        mock_scripts = self.fx.root / "bad_nul_scripts"
        mock_scripts.mkdir(parents=True, exist_ok=True)
        for src in (REPO_ROOT / "scripts").iterdir():
            if src.name != "execution_plan.py" and src.suffix == ".py":
                (mock_scripts / src.name).symlink_to(src)
        # Emit malformed NUL file without trailing NUL via decode-external-input override
        (mock_scripts / "execution_plan.py").write_text(
            "#!/usr/bin/env python3\nimport sys\n"
            "if sys.argv[1] == 'discover-bins':\n"
            "    sys.stdout.write('{\"schema_version\":\"1.0\",\"status\":\"resolved\",\"method\":\"metadata-v1\",\"fingerprint\":\"' + 'a'*64 + '\",\"member_count\":1,\"bins\":[{\"logical_path\":\"b1.fa\",\"physical_path\":\"/tmp/b1.fa\",\"type\":\"regular\",\"size\":10,\"mtime_ns\":1}]}')\n"
            "    sys.exit(0)\n"
            "if sys.argv[1] == 'decode-external-input':\n"
            "    sys.stdout.buffer.write(b'resolved\\x00metadata-v1\\x00no_trailing_nul')\n"
            "    sys.exit(0)\n",
            encoding="utf-8",
        )
        bins_dir = self.fx.root / "bins_nul"
        bins_dir.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(bins_dir / "b1.fa")
        wrapper = self.fx.root / "run_nul_wrapper.sh"
        wrapper_src = (REPO_ROOT / "run_metagenomics_pipeline.sh").read_text(encoding="utf-8")
        wrapper_src = wrapper_src.replace(
            'PIPELINE_SCRIPTS_DIR="${PIPELINE_DIR}/scripts"',
            f'PIPELINE_SCRIPTS_DIR="{mock_scripts}"',
            1,
        ).replace(
            'local _rei_decoder="${PIPELINE_DIR:-}/scripts/execution_plan.py"',
            f'local _rei_decoder="{mock_scripts}/execution_plan.py"',
            1,
        )
        wrapper.write_text(wrapper_src, encoding="utf-8")
        code = f"""
source "{wrapper}" >/dev/null 2>&1 || true
PIPELINE_SCRIPTS_DIR="{mock_scripts}"
st="" diag="" rc=0
discover_external_bins "{bins_dir}" st "" "" "" "" diag || rc=$?
echo "RC=$rc|ST=$st|DIAG=$diag"
"""
        r = subprocess.run(["bash", "-c", code], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=self.fx.build_env())
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("RC=3|ST=internal-error|DIAG=helper-transport-error", r.stdout)
        self.assertIn("missing trailing NUL delimiter", r.stderr)

        # Reject empty NUL transport stream cleanly with exit 3
        (mock_scripts / "execution_plan.py").write_text(
            "#!/usr/bin/env python3\nimport sys\n"
            "if sys.argv[1] == 'discover-bins':\n"
            "    sys.stdout.write('{\"schema_version\":\"1.0\",\"status\":\"resolved\",\"method\":\"metadata-v1\",\"fingerprint\":\"' + 'a'*64 + '\",\"member_count\":1,\"bins\":[{\"logical_path\":\"b1.fa\",\"physical_path\":\"/tmp/b1.fa\",\"type\":\"regular\",\"size\":10,\"mtime_ns\":1}]}')\n"
            "    sys.exit(0)\n"
            "if sys.argv[1] == 'decode-external-input':\n"
            "    sys.exit(0)\n",
            encoding="utf-8",
        )
        r_empty = subprocess.run(["bash", "-c", code], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=self.fx.build_env())
        self.assertEqual(r_empty.returncode, 0, r_empty.stderr)
        self.assertIn("RC=3|ST=internal-error|DIAG=helper-transport-error", r_empty.stdout)
        self.assertIn("missing trailing NUL delimiter", r_empty.stderr)

        # Reject unsafe relative/nested logical_path, invalid size/type/mtime_ns in decode_external_input_payload
        bad_records = [
            {"logical_path": "../escape.fa", "physical_path": "/tmp/x.fa", "type": "regular", "size": 10, "mtime_ns": 1},
            {"logical_path": "b1.fa", "physical_path": "/tmp/x.fa", "type": "other", "size": 10, "mtime_ns": 1},
            {"logical_path": "b1.fa", "physical_path": "/tmp/x.fa", "type": "regular", "size": 0, "mtime_ns": 1},
            {"logical_path": "b1.fa", "physical_path": "/tmp/x.fa", "type": "regular", "size": True, "mtime_ns": 1},
            {"logical_path": "b1.fa", "physical_path": "/tmp/x.fa", "type": "regular", "size": 10, "mtime_ns": -1},
        ]
        for bad_rec in bad_records:
            bad_payload = json.dumps({
                "schema_version": "1.0",
                "status": "resolved",
                "method": "metadata-v1",
                "fingerprint": "a" * 64,
                "member_count": 1,
                "bins": [bad_rec],
            }).encode("utf-8")
            with self.assertRaises(ExecutionPlanInternalError):
                decode_external_input_payload(bad_payload, "external-bins", 0)


class TestF06UConcurrencyAndValidation(unittest.TestCase):
    """F-06U concurrency, safe generation allocation, strict containment, manifest binding, and signal cleanup."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06u_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))
        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _base_checkm2_args(self, bins_dir: Path, outdir: Optional[Path] = None) -> List[str]:
        return [
            "--engine",
            "mamba",
            "-a",
            str(self.assembly_fa),
            "--outdir",
            str(outdir or self.fx.outdir),
            "--threads",
            "2",
            "--memory",
            "4",
            "--tmpdir",
            str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir",
            str(bins_dir),
            "--checkm2-db",
            str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

    def _make_bins_dir(self, name: str, count: int = 2, seq_mult: int = 10) -> Path:
        bins_dir = self.fx.root / name
        bins_dir.mkdir(parents=True, exist_ok=True)
        for idx in range(1, count + 1):
            _create_synthetic_fasta(
                bins_dir / f"bin_{idx:02d}.fa",
                header=f"contig_{idx}",
                seq=("ACGT" * seq_mult) + ("TGCA" * idx),
            )
        return bins_dir

    def _frozen_env_preamble(
        self,
        bins_dir: Path,
        outdir: Optional[Path] = None,
        plan_frozen: bool = True,
    ) -> str:
        target_out = outdir or self.fx.outdir
        disc = discover_external_bins(str(bins_dir))
        frozen_str = "true" if plan_frozen else "false"
        return f"""
OUTDIR="{target_out}"
LOGS_DIR="${{OUTDIR}}/logs"
TMPSCRIPTS_DIR="${{LOGS_DIR}}/mamba_scripts"
CHECKPOINT_DIR="${{OUTDIR}}/.checkpoints"
BINS_DIR_INPUT="{bins_dir}"
BINS_SOURCE_RESOLVED="external"
RUN_REASSEMBLY=false
RUN_CHECKM2=true
PLAN_IS_FROZEN={frozen_str}
STAGE_APPLICABILITY["07_reassembly"]="not-applicable"
STAGE_APPLICABILITY["08_checkm2"]="applicable"
STAGE_FROZEN_EXTERNAL_STATUS["08_checkm2"]="resolved"
STAGE_FROZEN_EXTERNAL_METHOD["08_checkm2"]="metadata-v1"
STAGE_FROZEN_EXTERNAL["08_checkm2"]="{disc['fingerprint']}"
STAGE_FROZEN_EXTERNAL_COUNT["08_checkm2"]="{disc['member_count']}"
EXTERNAL_BINS_CACHE_ROOT="${{OUTDIR}}/00_inputs/external_bins"
EXTERNAL_BINS_CURRENT="${{EXTERNAL_BINS_CACHE_ROOT}}/current"
EXTERNAL_FINAL_BINS_DIR="${{EXTERNAL_BINS_CURRENT}}/final_bins"
EXTERNAL_BINS_MANIFEST="${{EXTERNAL_BINS_CURRENT}}/external_bins_manifest.tsv"
"""

    def _run_bash_sourced(
        self,
        body: str,
        extra_env: Optional[Dict[str, str]] = None,
        path_override: Optional[str] = None,
        timeout: int = 60,
        reset_sighup: bool = False,
    ) -> subprocess.CompletedProcess:
        code = f'export OUTDIR="{self.fx.outdir}"\nexport TMPDIR="{self.fx.tmpdir}"\nsource "{SCRIPT_PATH}"\n{body}\n'
        preexec = (lambda: signal.signal(signal.SIGHUP, signal.SIG_DFL)) if reset_sighup else None
        return subprocess.run(
            ["bash", "-c", code],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(extra_env=extra_env, path_override=path_override),
            timeout=timeout,
            preexec_fn=preexec,
        )

    def _run_validate_cache(
        self,
        bins_dir: Path,
        outdir: Optional[Path] = None,
        plan_frozen: bool = True,
    ) -> subprocess.CompletedProcess:
        body = self._frozen_env_preamble(bins_dir, outdir=outdir, plan_frozen=plan_frozen)
        body += 'validate_external_bins_cache "${EXTERNAL_FINAL_BINS_DIR}" "test cache"\n'
        return self._run_bash_sourced(body)

    @staticmethod
    def _write_fake_generation(
        gen_dir: Path,
        source_dir: Path,
        fingerprint: str,
        bins: List[Path],
    ) -> None:
        final_dir = gen_dir / "final_bins"
        final_dir.mkdir(parents=True, exist_ok=True)
        for src in bins:
            shutil.copy2(src, final_dir / src.name)
        lines = [
            f"generation_id={gen_dir.name}",
            "method=metadata-v1",
            f"source_fingerprint={fingerprint}",
            f"member_count={len(bins)}",
            "completion_status=complete",
            f"source_dir={source_dir}",
            "created_at_utc=2026-01-01T00:00:00Z",
        ]
        for b in sorted(bins, key=lambda p: p.name):
            lines.append(f"member_bin={b.name}")
        (gen_dir / "external_bins_manifest.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
        (gen_dir / ".complete").write_text("ok\n", encoding="utf-8")

    def test_01_generation_id_collision_preserves_existing_and_current(self) -> None:
        bins_v1 = self._make_bins_dir("bins_v1", count=2, seq_mult=10)
        r1 = self.fx.run_cli(self._base_checkm2_args(bins_v1))
        self.assertEqual(r1.returncode, 0, r1.stderr)

        cache_root = self.fx.outdir / "00_inputs" / "external_bins"
        current_link = cache_root / "current"
        gen_1 = current_link.resolve()
        self.assertTrue(gen_1.is_dir())
        sentinel_1 = gen_1 / "keep_gen1.txt"
        sentinel_1.write_text("intact-gen1\n", encoding="utf-8")

        preexisting_other = cache_root / "generations" / "gen_preexisting_other"
        preexisting_other.mkdir(parents=True, exist_ok=True)
        sentinel_other = preexisting_other / "keep_other.txt"
        sentinel_other.write_text("intact-other\n", encoding="utf-8")

        bins_v2 = self._make_bins_dir("bins_v2", count=3, seq_mult=14)
        real_mktemp = shutil.which("mktemp")
        self.assertIsNotNone(real_mktemp)

        for label, collide_target in (("live_current", gen_1), ("other_existing", preexisting_other)):
            stub_wrap = self.fx.root / f"stub_mktemp_{label}"
            stub_wrap.mkdir(parents=True, exist_ok=True)
            _write_executable(
                stub_wrap / "mktemp",
                f"""#!/usr/bin/env bash
if [[ "$*" == *"-d"* && "$*" == *"/generations/"* ]]; then
    printf '%s\\n' "{collide_target}"
    exit 0
fi
exec "{real_mktemp}" "$@"
""",
            )
            path_override = f"{stub_wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
            r2 = self.fx.run_cli(self._base_checkm2_args(bins_v2), path_override=path_override)
            self.assertNotEqual(r2.returncode, 0, f"Collision with {label} unexpectedly succeeded")
            self.assertEqual(current_link.resolve(), gen_1)
            self.assertEqual(sentinel_1.read_text(encoding="utf-8"), "intact-gen1\n")
            self.assertEqual(sentinel_other.read_text(encoding="utf-8"), "intact-other\n")
            staging_left = list(cache_root.glob(".staging.*")) + list((cache_root / "generations").glob(".staging.*"))
            self.assertEqual(staging_left, [], f"Leftover staging dirs: {staging_left}")

        # Clean retry succeeds with a fresh unique generation and prunes superseded ones cleanly.
        r3 = self.fx.run_cli(self._base_checkm2_args(bins_v2))
        self.assertEqual(r3.returncode, 0, r3.stderr)
        gen_2 = current_link.resolve()
        self.assertNotEqual(gen_2, gen_1)
        self.assertTrue((gen_2 / ".complete").is_file())
        self.assertEqual([p.name for p in (cache_root / "generations").iterdir()], [gen_2.name])

    def test_02_staging_to_generation_rename_failure_never_deletes_destination(self) -> None:
        bins_v1 = self._make_bins_dir("bins_v1", count=2, seq_mult=10)
        r1 = self.fx.run_cli(self._base_checkm2_args(bins_v1))
        self.assertEqual(r1.returncode, 0, r1.stderr)

        cache_root = self.fx.outdir / "00_inputs" / "external_bins"
        current_link = cache_root / "current"
        gen_1 = current_link.resolve()
        sentinel_1 = gen_1 / "keep_gen1.txt"
        sentinel_1.write_text("intact-gen1\n", encoding="utf-8")

        bins_v2 = self._make_bins_dir("bins_v2", count=3, seq_mult=16)
        real_mv = shutil.which("mv")
        self.assertIsNotNone(real_mv)

        intercept_record = self.fx.root / "intercepted_dest.txt"
        stub_wrap = self.fx.root / "stub_mv_fail"
        stub_wrap.mkdir(parents=True, exist_ok=True)
        _write_executable(
            stub_wrap / "mv",
            f"""#!/usr/bin/env bash
if [[ "${{1:-}}" == "-T" && "${{2:-}}" == "--" && "${{3:-}}" == *".staging."* && "${{4:-}}" == *"/generations/"* ]]; then
    dest="${{4}}"
    printf '%s\\n' "${{dest}}" > "{intercept_record}"
    printf 'existing-destination-data\\n' > "${{dest}}/destination_sentinel.txt"
    echo "mv: cannot move '${{3}}' to '${{dest}}': Directory not empty" >&2
    exit 1
fi
exec "{real_mv}" "$@"
""",
        )
        path_override = f"{stub_wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        r2 = self.fx.run_cli(self._base_checkm2_args(bins_v2), path_override=path_override)
        self.assertNotEqual(r2.returncode, 0)
        self.assertTrue(intercept_record.is_file(), "mv -T intercept was not triggered")
        failed_dest = Path(intercept_record.read_text(encoding="utf-8").strip())
        self.assertEqual(
            (failed_dest / "destination_sentinel.txt").read_text(encoding="utf-8"),
            "existing-destination-data\n",
            "Cleanup deleted a pre-existing/non-empty destination generation directory",
        )
        self.assertEqual(current_link.resolve(), gen_1)
        self.assertEqual(sentinel_1.read_text(encoding="utf-8"), "intact-gen1\n")
        staging_left = list(cache_root.glob(".staging.*")) + list((cache_root / "generations").glob(".staging.*"))
        self.assertEqual(staging_left, [])

    def test_03_overlapping_writers_and_reader_and_pruning_safety(self) -> None:
        bins_a = self._make_bins_dir("bins_a", count=2, seq_mult=10)
        bins_b = self._make_bins_dir("bins_b", count=3, seq_mult=14)

        cache_root = self.fx.outdir / "00_inputs" / "external_bins"
        gens_dir = cache_root / "generations"
        current_link = cache_root / "current"

        # Case A: Reproduce exact interleaved A/B promotion and delayed pruning by Writer A.
        ra = self.fx.run_cli(self._base_checkm2_args(bins_a))
        self.assertEqual(ra.returncode, 0, ra.stderr)
        gen_a = current_link.resolve()

        rb = self.fx.run_cli(self._base_checkm2_args(bins_b))
        self.assertEqual(rb.returncode, 0, rb.stderr)
        gen_b = current_link.resolve()
        self.assertNotEqual(gen_b, gen_a)

        # Simulate Writer A's pre-prune state where gen_a and older generations still coexist
        # while current has already been swapped to gen_b, plus adversarial old mtime on gen_b.
        disc_a = discover_external_bins(str(bins_a))
        seed_bins = sorted(bins_a.glob("*.fa"))
        if not gen_a.exists():
            self._write_fake_generation(gen_a, bins_a, disc_a["fingerprint"], seed_bins)
        for idx in range(1, 9):
            old_gen = gens_dir / f"gen_20200101T00000{idx}Z_seed{idx}"
            self._write_fake_generation(old_gen, bins_a, disc_a["fingerprint"], seed_bins)
            old_ns = 1_577_836_800_000_000_000 + idx * 1_000_000_000
            os.utime(old_gen, ns=(old_ns, old_ns))
        os.utime(gen_b, ns=(1_500_000_000_000_000_000, 1_500_000_000_000_000_000))

        reader_errors: List[str] = []
        stop_reader = threading.Event()

        def _reader_loop() -> None:
            while not stop_reader.is_set():
                if os.path.lexists(current_link):
                    if not os.path.islink(current_link):
                        reader_errors.append(f"current is not a symlink: {current_link}")
                        break
                    resolved = Path(os.path.realpath(current_link))
                    if not resolved.is_dir():
                        reader_errors.append(f"dangling current target: {resolved}")
                        break
                    if resolved.parent != gens_dir.resolve() or resolved.name.startswith("."):
                        reader_errors.append(f"current escaped generations: {resolved}")
                        break
                    if not (resolved / ".complete").is_file():
                        reader_errors.append(f"incomplete live target: {resolved}")
                        break
                time.sleep(0.002)

        reader_thread = threading.Thread(target=_reader_loop, daemon=True)
        reader_thread.start()
        try:
            # Writer A resumes pruning under cache-root lock after Writer B already swapped current -> gen_B.
            prune_res = self._run_bash_sourced(
                f"""
cache_root_real="$(realpath "{cache_root}")"
gens_real="$(realpath "{gens_dir}")"
_acquire_external_bins_cache_lock "${{cache_root_real}}"
_prune_external_bins_generations "${{gens_real}}" "{current_link}" "{gen_a.name}"
_release_external_bins_cache_lock "${{cache_root_real}}"
"""
            )
            self.assertEqual(prune_res.returncode, 0, prune_res.stderr)
            self.assertTrue(gen_b.is_dir(), "Live current generation_B was pruned!")
            self.assertTrue((gen_b / ".complete").is_file())
            self.assertTrue(gen_a.is_dir(), "Writer A's own generation_A was pruned!")
            self.assertEqual(current_link.resolve(), gen_b.resolve())
            self.assertTrue(any(gens_dir.iterdir()), "generations directory became empty while current exists")
            self.assertFalse(any(p.name.startswith("gen_2020") for p in gens_dir.iterdir()), "Old seeded generations were not pruned")

            # Case B: Concurrent real writers calling prepare_external_bins_cache on same OUTDIR
            # with staggered cp timing so staging overlaps while publication lock serializes swaps.
            real_cp = shutil.which("cp")
            self.assertIsNotNone(real_cp)
            slow_cp_wrap = self.fx.root / "stub_slow_cp"
            slow_cp_wrap.mkdir(parents=True, exist_ok=True)
            _write_executable(
                slow_cp_wrap / "cp",
                f"""#!/usr/bin/env bash
if [[ "$*" == *".staging."* ]]; then
    sleep 0.25
fi
exec "{real_cp}" "$@"
""",
            )
            slow_path = f"{slow_cp_wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"

            p_a = subprocess.Popen(
                ["bash", "-c", f'source "{SCRIPT_PATH}"\n' + self._frozen_env_preamble(bins_a) + f'prepare_external_bins_cache "{bins_a}" "08_checkm2"'],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                cwd=str(self.fx.root),
                env=self.fx.build_env(path_override=slow_path),
            )
            p_b = subprocess.Popen(
                ["bash", "-c", f'source "{SCRIPT_PATH}"\n' + self._frozen_env_preamble(bins_b) + f'prepare_external_bins_cache "{bins_b}" "08_checkm2"'],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                cwd=str(self.fx.root),
                env=self.fx.build_env(),
            )
            try:
                out_a, err_a = p_a.communicate(timeout=60)
                out_b, err_b = p_b.communicate(timeout=60)
            finally:
                for _p in (p_a, p_b):
                    if _p.poll() is None:
                        _p.kill()
                        _p.wait(timeout=5)
            self.assertEqual(p_a.returncode, 0, f"Concurrent writer A failed:\n{out_a}\n{err_a}")
            self.assertEqual(p_b.returncode, 0, f"Concurrent writer B failed:\n{out_b}\n{err_b}")

            # Case C: Two full CLI pipelines targeting the same OUTDIR enforce deterministic exclusion.
            bins_c = self._make_bins_dir("bins_shared", count=2, seq_mult=12)
            cli1_entered = self.fx.root / "case_c_cli1_entered"
            cli1_release = self.fx.root / "case_c_cli1_release"
            cli1_wrap_bin = self.fx.root / "stub_cli1_checkm2"
            cli1_wrap_bin.mkdir(parents=True, exist_ok=True)
            _write_executable(
                cli1_wrap_bin / "checkm2",
                f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "predict" ]]; then
    : > "{cli1_entered}"
    waited=0
    while [[ ! -f "{cli1_release}" && "${{waited}}" -lt 1200 ]]; do
        sleep 0.05
        waited=$((waited + 1))
    done
fi
exec "{self.fx.stub_bin / 'checkm2'}" "$@"
""",
            )
            cli1_path = f"{cli1_wrap_bin}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"

            self.fx.clear_stub_log()
            cli_1 = subprocess.Popen(
                ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_c),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                cwd=str(self.fx.root),
                env=self.fx.build_env(path_override=cli1_path),
                start_new_session=True,
            )
            try:
                deadline = time.monotonic() + 60.0
                while not cli1_entered.exists() and cli_1.poll() is None:
                    if time.monotonic() > deadline:
                        break
                    time.sleep(0.02)
                self.assertTrue(cli1_entered.exists(), "CLI 1 did not reach active stage execution while holding run lock")

                try:
                    cli_2 = subprocess.Popen(
                        ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_c),
                        stdout=subprocess.PIPE,
                        stderr=subprocess.PIPE,
                        text=True,
                        cwd=str(self.fx.root),
                        env=self.fx.build_env(),
                    )
                    c2_out, c2_err = cli_2.communicate(timeout=30)
                finally:
                    cli1_release.write_text("release\n", encoding="utf-8")
                c1_out, c1_err = cli_1.communicate(timeout=60)
            finally:
                if cli_1.poll() is None:
                    try:
                        os.killpg(cli_1.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    cli_1.wait(timeout=5)
                if cli_1.stdout:
                    cli_1.stdout.close()
                if cli_1.stderr:
                    cli_1.stderr.close()
            self.assertEqual(cli_1.returncode, 0, f"CLI 1 failed:\n{c1_out}\n{c1_err}")
            self.assertEqual(cli_2.returncode, 1, f"CLI 2 should fail fast on same-OUTDIR lock contention:\n{c2_out}\n{c2_err}")
            self.assertNotEqual(cli_2.returncode, 3)
            self.assertIn(str(self.fx.outdir), c2_err)
            self.assertIn("currently owns", c2_err)
            self.assertEqual(self.fx.stub_invocations().count("checkm2"), 1, "Contending CLI 2 must not execute stages")
        finally:
            stop_reader.set()
            reader_thread.join(timeout=5)

        self.assertEqual(reader_errors, [], f"Reader observed invalid states: {reader_errors}")
        self.assertTrue(os.path.islink(current_link))
        live_target = current_link.resolve()
        self.assertTrue(live_target.is_dir())
        self.assertEqual(live_target.parent, gens_dir.resolve())
        self.assertTrue((live_target / ".complete").is_file())
        self.assertEqual(list(cache_root.glob(".staging.*")) + list(gens_dir.glob(".staging.*")), [])

    def test_04_per_outdir_lock_isolation_timeout_recursion_and_fd_cleanup(self) -> None:
        bins_dir = self._make_bins_dir("bins_lock", count=2)
        outdir_a = self.fx.root / "outdir_a"
        outdir_b = self.fx.root / "outdir_b"
        cache_a = outdir_a / "00_inputs" / "external_bins"
        cache_a.mkdir(parents=True, exist_ok=True)
        lock_a = cache_a / ".cache.lock"
        entered_marker = self.fx.root / "lock_a_entered.marker"
        lock_held_marker = self.fx.root / "lock_a_lock_held.marker"
        release_marker = self.fx.root / "lock_a_release.marker"
        completed_marker = self.fx.root / "lock_a_completed.marker"

        flock_bin = shutil.which("flock")
        self.assertIsNotNone(flock_bin)

        holder_script = (
            "set -euo pipefail\n"
            'trap "kill $(jobs -p) 2>/dev/null || true; wait 2>/dev/null || true; exit 143" TERM INT\n'
            f': > "{entered_marker}"\n'
            f'exec {{lock_fd}}>>"{lock_a}"\n'
            f'"{flock_bin}" -x "${{lock_fd}}"\n'
            f'if "{flock_bin}" -n "{lock_a}" true 2>/dev/null; then\n'
            '    echo "Failed to confirm exclusive lock ownership on lock_a" >&2\n'
            "    exit 91\n"
            "fi\n"
            f': > "{lock_held_marker}"\n'
            f'while [[ ! -f "{release_marker}" ]]; do\n'
            "    sleep 0.05\n"
            "done\n"
            f': > "{completed_marker}"\n'
        )

        def _wait_for_marker(
            marker: Path,
            proc: subprocess.Popen[str],
            label: str,
            watchdog_s: float = 60.0,
            poll_s: float = 0.05,
        ) -> None:
            deadline = time.monotonic() + watchdog_s
            while not marker.exists():
                if proc.poll() is not None:
                    out_s = proc.stdout.read() if proc.stdout else ""
                    err_s = proc.stderr.read() if proc.stderr else ""
                    self.fail(
                        f"Process {proc.pid} exited prematurely (rc={proc.returncode}) while waiting for "
                        f"{label} ({marker}):\nSTDOUT:\n{out_s}\nSTDERR:\n{err_s}"
                    )
                if time.monotonic() >= deadline:
                    self.fail(
                        f"Deadlock watchdog ({watchdog_s}s) expired waiting for {label} ({marker}); "
                        f"pid={proc.pid}, alive={proc.poll() is None}"
                    )
                time.sleep(poll_s)

        holder = subprocess.Popen(
            ["bash", "-c", holder_script],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(),
            start_new_session=True,
        )
        try:
            _wait_for_marker(entered_marker, holder, "entered")
            _wait_for_marker(lock_held_marker, holder, "lock-held")
            self.assertNotEqual(
                subprocess.run([flock_bin, "-n", str(lock_a), "true"], env=self.fx.build_env()).returncode,
                0,
                "Expected lock_a to be actively held by holder process",
            )

            # Writer to independent outdir_b must proceed while outdir_a lock is held.
            t0 = time.monotonic()
            rb = self.fx.run_cli(self._base_checkm2_args(bins_dir, outdir=outdir_b))
            elapsed_b = time.monotonic() - t0
            self.assertEqual(
                rb.returncode,
                0,
                f"Independent outdir_b failed while lock_a held (elapsed_b={elapsed_b:.3f}s):\n{rb.stderr}",
            )
            self.assertGreaterEqual(elapsed_b, 0.0)
            self.assertTrue((outdir_b / ".checkpoints" / "08_checkm2.done").is_file())
            self.assertIsNone(holder.poll(), "Holder process exited before release marker was written")
            self.assertFalse(completed_marker.exists(), "Holder completed before release marker was written")

            # Writer to locked outdir_a fails cleanly once bounded timeout expires.
            ra_locked = self.fx.run_cli(
                self._base_checkm2_args(bins_dir, outdir=outdir_a),
                extra_env={"EXTERNAL_BINS_CACHE_LOCK_TIMEOUT": "1"},
            )
            self.assertNotEqual(ra_locked.returncode, 0)
            self.assertIn("Timed out waiting for external bins cache lock", ra_locked.stderr)
            self.assertFalse((outdir_a / ".checkpoints" / "08_checkm2.done").exists())
            self.assertEqual(list(cache_a.glob(".staging.*")), [])

            release_marker.write_text("release\n", encoding="utf-8")
            _wait_for_marker(completed_marker, holder, "completed")
            h_out, h_err = holder.communicate(timeout=10.0)
            self.assertEqual(holder.returncode, 0, f"Holder process failed:\nSTDOUT:\n{h_out}\nSTDERR:\n{h_err}")
        finally:
            holder_pgid = holder.pid
            if not release_marker.exists() and self.fx.root.exists():
                try:
                    release_marker.write_text("release\n", encoding="utf-8")
                except OSError:
                    pass
            if holder.poll() is None:
                try:
                    os.killpg(holder_pgid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
                try:
                    holder.wait(timeout=5.0)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(holder_pgid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    holder.wait(timeout=5.0)
            else:
                holder.wait(timeout=5.0)
            pg_deadline = time.monotonic() + 2.0
            while time.monotonic() < pg_deadline:
                try:
                    os.killpg(holder_pgid, 0)
                except ProcessLookupError:
                    break
                time.sleep(0.02)
            else:
                try:
                    os.killpg(holder_pgid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                kill_deadline = time.monotonic() + 2.0
                while time.monotonic() < kill_deadline:
                    try:
                        os.killpg(holder_pgid, 0)
                    except ProcessLookupError:
                        break
                    time.sleep(0.02)
            if holder.stdout is not None:
                holder.stdout.close()
            if holder.stderr is not None:
                holder.stderr.close()

        self.assertEqual(
            subprocess.run([flock_bin, "-n", str(lock_a), "true"], env=self.fx.build_env()).returncode,
            0,
            "Expected lock_a to be released after holder exit",
        )

        # After holder exits, outdir_a proceeds cleanly.
        ra_ok = self.fx.run_cli(self._base_checkm2_args(bins_dir, outdir=outdir_a))
        self.assertEqual(ra_ok.returncode, 0, ra_ok.stderr)
        self.assertTrue((outdir_a / ".checkpoints" / "08_checkm2.done").is_file())

        # Verify recursive lock re-entrancy, zero leaked FDs, and release.
        rec_res = self._run_bash_sourced(
            f"""
root_real="$(realpath "{cache_a}")"
before_fds="$(ls -1 /proc/$$/fd | wc -l)"
_acquire_external_bins_cache_lock "${{root_real}}"
_acquire_external_bins_cache_lock "${{root_real}}"
[[ "${{_EXTERNAL_BINS_LOCK_DEPTH["${{root_real}}"]:-0}}" == "2" ]]
_release_external_bins_cache_lock "${{root_real}}"
[[ "${{_EXTERNAL_BINS_LOCK_DEPTH["${{root_real}}"]:-0}}" == "1" ]]
_release_external_bins_cache_lock "${{root_real}}"
[[ "${{_EXTERNAL_BINS_LOCK_DEPTH["${{root_real}}"]:-0}}" == "0" ]]
after_fds="$(ls -1 /proc/$$/fd | wc -l)"
[[ "${{before_fds}}" == "${{after_fds}}" ]]
flock -n "{lock_a}" true
"""
        )
        self.assertEqual(rec_res.returncode, 0, f"Recursive/FD lock test failed:\n{rec_res.stdout}\n{rec_res.stderr}")

    def test_05_strict_current_containment_and_frozen_plan_enforcement(self) -> None:
        bins_dir = self._make_bins_dir("bins_contain", count=2)
        r1 = self.fx.run_cli(self._base_checkm2_args(bins_dir))
        self.assertEqual(r1.returncode, 0, r1.stderr)
        disc = discover_external_bins(str(bins_dir))

        cache_root = self.fx.outdir / "00_inputs" / "external_bins"
        gens_dir = cache_root / "generations"
        current_link = cache_root / "current"
        real_gen = current_link.resolve()

        # Baseline passes with frozen plan.
        self.assertEqual(self._run_validate_cache(bins_dir, plan_frozen=True).returncode, 0)
        # Missing PLAN_IS_FROZEN=true must fail cleanly.
        no_frozen = self._run_validate_cache(bins_dir, plan_frozen=False)
        self.assertNotEqual(no_frozen.returncode, 0, "Validation succeeded without PLAN_IS_FROZEN=true")

        # Prepare decoy external, sibling-prefix, staging, and nested targets with valid manifests.
        src_bins = sorted(bins_dir.glob("*.fa"))
        outside_dir = self.fx.root / "outside_target"
        self._write_fake_generation(outside_dir, bins_dir, disc["fingerprint"], src_bins)
        outside_keep = outside_dir / "keep_outside.txt"
        outside_keep.write_text("do-not-delete\n", encoding="utf-8")

        sibling_evil = cache_root / "generations-evil" / real_gen.name
        self._write_fake_generation(sibling_evil, bins_dir, disc["fingerprint"], src_bins)
        sibling_keep = sibling_evil / "keep_sibling.txt"
        sibling_keep.write_text("do-not-delete\n", encoding="utf-8")

        staging_decoy = gens_dir / ".staging.decoy"
        self._write_fake_generation(staging_decoy, bins_dir, disc["fingerprint"], src_bins)

        nested_decoy = real_gen / "nested_dir"
        self._write_fake_generation(nested_decoy, bins_dir, disc["fingerprint"], src_bins)

        def _restore_valid_current() -> None:
            if os.path.islink(current_link):
                current_link.unlink()
            elif current_link.exists():
                shutil.rmtree(current_link)
            os.symlink(f"generations/{real_gen.name}", current_link)

        try:
            # 1) current as real directory
            current_link.unlink()
            shutil.copytree(real_gen, current_link)
            res = self._run_validate_cache(bins_dir)
            self.assertNotEqual(res.returncode, 0, "current as real directory was accepted")

            # 2) broken symlink
            _restore_valid_current()
            current_link.unlink()
            os.symlink("generations/gen_missing_target", current_link)
            res = self._run_validate_cache(bins_dir)
            self.assertNotEqual(res.returncode, 0, "broken current symlink was accepted")

            # 3) symlink to .staging.* inside generations
            current_link.unlink()
            os.symlink("generations/.staging.decoy", current_link)
            res = self._run_validate_cache(bins_dir)
            self.assertNotEqual(res.returncode, 0, "current pointing to .staging.* was accepted")

            # 4) symlink outside cache root
            current_link.unlink()
            os.symlink(str(outside_dir), current_link)
            res = self._run_validate_cache(bins_dir)
            self.assertNotEqual(res.returncode, 0, "current pointing outside cache root was accepted")
            self.assertEqual(outside_keep.read_text(encoding="utf-8"), "do-not-delete\n")

            # 5) sibling prefix generations-evil/<gen>
            current_link.unlink()
            os.symlink(f"generations-evil/{real_gen.name}", current_link)
            res = self._run_validate_cache(bins_dir)
            self.assertNotEqual(res.returncode, 0, "sibling prefix generations-evil was accepted")
            self.assertEqual(sibling_keep.read_text(encoding="utf-8"), "do-not-delete\n")

            # 6) absent generation (missing current)
            current_link.unlink()
            res = self._run_validate_cache(bins_dir)
            self.assertNotEqual(res.returncode, 0, "absent current was accepted")

            # 7) nested subdir inside generations/<gen>/nested_dir
            os.symlink(f"generations/{real_gen.name}/nested_dir", current_link)
            res = self._run_validate_cache(bins_dir)
            self.assertNotEqual(res.returncode, 0, "nested subdir under generation was accepted")
        finally:
            _restore_valid_current()

        self.assertEqual(self._run_validate_cache(bins_dir).returncode, 0)

    def test_06_generation_bound_manifest_strict_schema(self) -> None:
        bins_dir = self._make_bins_dir("bins_manifest", count=2)
        r1 = self.fx.run_cli(self._base_checkm2_args(bins_dir))
        self.assertEqual(r1.returncode, 0, r1.stderr)

        cache_root = self.fx.outdir / "00_inputs" / "external_bins"
        real_gen = (cache_root / "current").resolve()
        manifest_path = real_gen / "external_bins_manifest.tsv"
        base_lines = manifest_path.read_text(encoding="utf-8").splitlines()
        member_lines = [ln for ln in base_lines if ln.startswith("member_bin=")]
        scalar_lines = [ln for ln in base_lines if not ln.startswith("member_bin=")]

        self.assertEqual(self._run_validate_cache(bins_dir).returncode, 0)

        try:
            # 1) Missing required scalar fields individually
            for required_key in (
                "generation_id",
                "method",
                "source_fingerprint",
                "member_count",
                "completion_status",
                "source_dir",
                "created_at_utc",
            ):
                mutated = [ln for ln in base_lines if not ln.startswith(f"{required_key}=")]
                manifest_path.write_text("\n".join(mutated) + "\n", encoding="utf-8")
                res = self._run_validate_cache(bins_dir)
                self.assertNotEqual(res.returncode, 0, f"Accepted manifest missing {required_key}")

            # 2) Duplicate scalar fields individually
            for scalar in scalar_lines:
                mutated = base_lines + [scalar]
                manifest_path.write_text("\n".join(mutated) + "\n", encoding="utf-8")
                res = self._run_validate_cache(bins_dir)
                self.assertNotEqual(res.returncode, 0, f"Accepted manifest with duplicate scalar {scalar}")

            # 3) generation_id mismatch / copied manifest from another generation
            other_gen = cache_root / "generations" / "gen_other_generation"
            other_gen.mkdir(parents=True, exist_ok=True)
            copied_lines = [
                f"generation_id={other_gen.name}" if ln.startswith("generation_id=") else ln
                for ln in base_lines
            ]
            (other_gen / "external_bins_manifest.tsv").write_text("\n".join(copied_lines) + "\n", encoding="utf-8")
            manifest_path.write_text("\n".join(copied_lines) + "\n", encoding="utf-8")
            res = self._run_validate_cache(bins_dir)
            self.assertNotEqual(res.returncode, 0, "Accepted manifest whose generation_id mismatches current target")

            # 4) Duplicate member_bin entry
            dup_member_lines = base_lines + [member_lines[0]]
            manifest_path.write_text("\n".join(dup_member_lines) + "\n", encoding="utf-8")
            res = self._run_validate_cache(bins_dir)
            self.assertNotEqual(res.returncode, 0, "Accepted manifest with duplicate member_bin")

            # 5) Unknown field in closed schema
            unknown_lines = base_lines + ["unexpected_extra_field=decoy"]
            manifest_path.write_text("\n".join(unknown_lines) + "\n", encoding="utf-8")
            res = self._run_validate_cache(bins_dir)
            self.assertNotEqual(res.returncode, 0, "Accepted manifest with unknown field")
        finally:
            manifest_path.write_text("\n".join(base_lines) + "\n", encoding="utf-8")

        self.assertEqual(self._run_validate_cache(bins_dir).returncode, 0)

    def test_07_canonical_decimal_member_count_validation(self) -> None:
        # Multi-digit valid decimal member_count (10 bins) succeeds end-to-end.
        bins_10 = self._make_bins_dir("bins_10", count=10)
        r_ok = self.fx.run_cli(self._base_checkm2_args(bins_10))
        self.assertEqual(r_ok.returncode, 0, r_ok.stderr)

        cache_root = self.fx.outdir / "00_inputs" / "external_bins"
        real_gen = (cache_root / "current").resolve()
        manifest_path = real_gen / "external_bins_manifest.tsv"
        base_lines = manifest_path.read_text(encoding="utf-8").splitlines()
        self.assertIn("member_count=10", base_lines)
        self.assertEqual(self._run_validate_cache(bins_10).returncode, 0)

        invalid_counts = ["08", "00", "01", "+8", "-8", "8x", "0", " 8", "8 "]
        try:
            for bad_cnt in invalid_counts:
                mutated = [
                    f"member_count={bad_cnt}" if ln.startswith("member_count=") else ln
                    for ln in base_lines
                ]
                manifest_path.write_text("\n".join(mutated) + "\n", encoding="utf-8")

                # Direct parser check
                parse_res = self._run_bash_sourced(
                    f"""
g="" m="" f="" c="" st="" sr="" ut="" b=""
_parse_external_bins_manifest_kv "{manifest_path}" g m f c st sr ut b
"""
                )
                self.assertNotEqual(parse_res.returncode, 0, f"Parser accepted invalid member_count={bad_cnt!r}")
                self.assertNotIn("value too great for base", parse_res.stderr.lower())
                self.assertNotIn("syntax error", parse_res.stderr.lower())

                # Full validator check
                val_res = self._run_validate_cache(bins_10)
                self.assertNotEqual(val_res.returncode, 0, f"Validator accepted invalid member_count={bad_cnt!r}")
                self.assertNotIn("value too great for base", val_res.stderr.lower())
                self.assertNotIn("syntax error", val_res.stderr.lower())
        finally:
            manifest_path.write_text("\n".join(base_lines) + "\n", encoding="utf-8")

    def test_08_signal_cleanup_sigint_and_sigterm_and_retry_succeeds(self) -> None:
        bins_v1 = self._make_bins_dir("bins_sig_v1", count=2, seq_mult=10)
        r1 = self.fx.run_cli(self._base_checkm2_args(bins_v1))
        self.assertEqual(r1.returncode, 0, r1.stderr)

        cache_root = self.fx.outdir / "00_inputs" / "external_bins"
        gens_dir = cache_root / "generations"
        current_link = cache_root / "current"
        gen_1 = current_link.resolve()
        sentinel_1 = gen_1 / "keep_gen1.txt"
        sentinel_1.write_text("intact-before-signal\n", encoding="utf-8")

        bins_v2 = self._make_bins_dir("bins_sig_v2", count=3, seq_mult=18)
        real_cp = shutil.which("cp")
        self.assertIsNotNone(real_cp)

        for sig_name, sig in (("SIGINT", signal.SIGINT), ("SIGTERM", signal.SIGTERM)):
            started_flag = self.fx.root / f"copy_started_{sig_name}.flag"
            if started_flag.exists():
                started_flag.unlink()
            stub_wrap = self.fx.root / f"stub_cp_sig_{sig_name}"
            stub_wrap.mkdir(parents=True, exist_ok=True)
            _write_executable(
                stub_wrap / "cp",
                f"""#!/usr/bin/env bash
if [[ "$*" == *".staging."* ]]; then
    touch "{started_flag}"
    sleep 60
    exit 0
fi
exec "{real_cp}" "$@"
""",
            )
            sig_path = f"{stub_wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
            proc = subprocess.Popen(
                ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_v2),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                cwd=str(self.fx.root),
                env=self.fx.build_env(path_override=sig_path),
                start_new_session=True,
            )
            try:
                deadline = time.monotonic() + 60.0
                while not started_flag.exists():
                    if proc.poll() is not None:
                        out, err = proc.communicate()
                        self.fail(f"Pipeline exited early before copy under {sig_name}:\n{out}\n{err}")
                    if time.monotonic() > deadline:
                        proc.kill()
                        self.fail(f"Timed out waiting for copy phase before sending {sig_name}")
                    time.sleep(0.05)

                # Give staging copy a brief moment to exist under cache_root, then deliver signal.
                time.sleep(0.05)
                proc.send_signal(sig)
                out, err = proc.communicate(timeout=20)
                self.assertNotEqual(proc.returncode, 0, f"Process exited 0 despite {sig_name}")
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait(timeout=5)

            self.assertEqual(current_link.resolve(), gen_1, f"{sig_name} altered current symlink")
            self.assertEqual(sentinel_1.read_text(encoding="utf-8"), "intact-before-signal\n")
            self.assertEqual([p.name for p in gens_dir.iterdir()], [gen_1.name], f"Unexpected generations after {sig_name}")
            staging_left = list(cache_root.glob(".staging.*")) + list(gens_dir.glob(".staging.*"))
            self.assertEqual(staging_left, [], f"{sig_name} left abandoned staging dirs: {staging_left}")

            # Verify lock is released after signal termination.
            flock_res = subprocess.run(
                ["flock", "-n", str(cache_root / ".cache.lock"), "true"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            self.assertEqual(flock_res.returncode, 0, f"Lock remained held after {sig_name}")

        # Clean retry succeeds and promotes gen_2 cleanly.
        r_retry = self.fx.run_cli(self._base_checkm2_args(bins_v2))
        self.assertEqual(r_retry.returncode, 0, r_retry.stderr)
        gen_2 = current_link.resolve()
        self.assertNotEqual(gen_2, gen_1)
        self.assertTrue((gen_2 / ".complete").is_file())
        self.assertEqual(list(cache_root.glob(".staging.*")) + list(gens_dir.glob(".staging.*")), [])


class TestF06VRunLockAndGenerationLeases(unittest.TestCase):
    """F-06V stderr preservation, per-OUTDIR run locks, consumer generation pinning, leases, pruning safety, and signal windows."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06v_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))
        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _make_bins_dir(self, name: str, count: int = 2, seq_mult: int = 10) -> Path:
        bins_dir = self.fx.root / name
        bins_dir.mkdir(parents=True, exist_ok=True)
        for idx in range(1, count + 1):
            _create_synthetic_fasta(
                bins_dir / f"bin_{idx}.fa",
                header=f"{name}_c{idx}",
                seq="ACGT" * (seq_mult + idx),
            )
        return bins_dir

    def _base_checkm2_args(self, bins_dir: Path, outdir: Optional[Path] = None, reassembly: bool = False) -> List[str]:
        return [
            "--engine",
            "mamba",
            "--reads-dir",
            str(self.fx.reads_dir),
            "-a",
            str(self.assembly_fa),
            "--outdir",
            str(outdir or self.fx.outdir),
            "--threads",
            "2",
            "--memory",
            "4",
            "--tmpdir",
            str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir",
            str(bins_dir),
            "--checkm2-db",
            str(self.fx.checkm2_db),
            "--reassembly" if reassembly else "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

    def _install_metawrap_stub(self, extra_predict_body: str = "") -> Path:
        metawrap_prefix = self.fx.root / "fake_metawrap_prefix"
        self.fx.write_conda_meta(pkg_version="1.3.2", build="mw_0", prefix=metawrap_prefix, pkg_name="metawrap-mg")
        _write_executable(
            self.fx.stub_bin / "mamba",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then echo "mamba 1.5.8"; exit 0; fi
if [[ "${{1:-}}" == "env" && "${{2:-}}" == "list" ]]; then
    printf '# conda environments:\\nbase * %s\\nmetawrap_env %s\\ncheckm2_env %s\\n' \
        "{self.fx.conda_prefix}" "{metawrap_prefix}" "{self.fx.checkm2_prefix}"
    exit 0
fi
if [[ "${{1:-}}" == "run" && "${{2:-}}" == "-n" ]]; then
    env_name="$3"
    shift 3
    case "${{env_name}}" in
        metawrap_env) export CONDA_PREFIX="{metawrap_prefix}" ;;
        checkm2_env) export CONDA_PREFIX="{self.fx.checkm2_prefix}" ;;
        *) export CONDA_PREFIX="{self.fx.conda_prefix}" ;;
    esac
    exec "$@"
fi
""",
        )
        _write_executable(
            self.fx.stub_bin / "metawrap",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then
    echo "metaWRAP v=1.3.2"
    exit 0
fi
if [[ "${{1:-}}" == "reassemble_bins" ]]; then
    echo "metawrap" >> "${{STUB_INVOCATION_LOG}}"
    out="" bins_in=""
    shift
    while (( $# > 0 )); do
        case "$1" in
            -o) out="$2"; shift 2 ;;
            -b) bins_in="$2"; shift 2 ;;
            *) shift ;;
        esac
    done
    {extra_predict_body}
    mkdir -p "${{out}}/reassembled_bins"
    printf '>reasm_1\\nACGTACGTACGT\\n' > "${{out}}/reassembled_bins/bin.1.fa"
    exit 0
fi
exit 0
""",
        )
        return self.fx.stub_bin / "metawrap"

    def _run_bash_sourced(
        self,
        body: str,
        extra_env: Optional[Dict[str, str]] = None,
        path_override: Optional[str] = None,
        timeout: int = 60,
        reset_sighup: bool = False,
    ) -> subprocess.CompletedProcess:
        code = f'export OUTDIR="{self.fx.outdir}"\nexport TMPDIR="{self.fx.tmpdir}"\nsource "{SCRIPT_PATH}"\n{body}\n'
        preexec = (lambda: signal.signal(signal.SIGHUP, signal.SIG_DFL)) if reset_sighup else None
        return subprocess.run(
            ["bash", "-c", code],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(extra_env=extra_env, path_override=path_override),
            timeout=timeout,
            preexec_fn=preexec,
        )

    def _frozen_env_preamble(
        self,
        bins_dir: Path,
        outdir: Optional[Path] = None,
        consumer: str = "08_checkm2",
    ) -> str:
        target_out = outdir or self.fx.outdir
        disc = discover_external_bins(str(bins_dir))
        run_reasm = "true" if consumer == "07_reassembly" else "false"
        app_07 = "applicable" if consumer == "07_reassembly" else "not-applicable"
        app_08 = "not-applicable" if consumer == "07_reassembly" else "applicable"
        return f"""
OUTDIR="{target_out}"
LOGS_DIR="${{OUTDIR}}/logs"
TMPSCRIPTS_DIR="${{LOGS_DIR}}/mamba_scripts"
CHECKPOINT_DIR="${{OUTDIR}}/.checkpoints"
REASSEMBLY_DIR="${{OUTDIR}}/07_reassembly"
CHECKM2_DIR="${{OUTDIR}}/08_checkm2"
BINS_DIR_INPUT="{bins_dir}"
BINS_SOURCE="external"
BINS_SOURCE_RESOLVED="external"
RUN_BINNING=false
RUN_REASSEMBLY={run_reasm}
RUN_CHECKM2=true
PLAN_IS_FROZEN=true
DRY_RUN=false
EXEC_MODE="mamba"
THREADS=2
MEMORY=4
CHECKM2_DB="{self.fx.checkm2_db}"
STAGE_APPLICABILITY["07_reassembly"]="{app_07}"
STAGE_APPLICABILITY["08_checkm2"]="{app_08}"
STAGE_FROZEN_EXTERNAL_STATUS["{consumer}"]="resolved"
STAGE_FROZEN_EXTERNAL_METHOD["{consumer}"]="metadata-v1"
STAGE_FROZEN_EXTERNAL["{consumer}"]="{disc['fingerprint']}"
STAGE_FROZEN_EXTERNAL_COUNT["{consumer}"]="{disc['member_count']}"
EXTERNAL_BINS_CACHE_ROOT="${{OUTDIR}}/00_inputs/external_bins"
EXTERNAL_BINS_CURRENT="${{EXTERNAL_BINS_CACHE_ROOT}}/current"
EXTERNAL_FINAL_BINS_DIR="${{EXTERNAL_BINS_CURRENT}}/final_bins"
EXTERNAL_BINS_MANIFEST="${{EXTERNAL_BINS_CURRENT}}/external_bins_manifest.tsv"
BINS_FOR_REASSEMBLY="${{EXTERNAL_FINAL_BINS_DIR}}"
if [[ "${{RUN_REASSEMBLY}}" == true ]]; then
    BINS_FOR_QC="${{REASSEMBLY_DIR}}/reassembled_bins"
else
    BINS_FOR_QC="${{EXTERNAL_FINAL_BINS_DIR}}"
fi
"""

    def _assert_stderr_intact_script_helper(self) -> str:
        return r"""
assert_stderr_and_no_leaked_fds() {
    local tag="$1"
    local fd2_target=""
    fd2_target="$(readlink -f "/proc/$$/fd/2" 2>/dev/null || echo "")"
    if [[ "${fd2_target}" == "/dev/null" ]]; then
        echo "FD2_REDIRECTED_TO_DEV_NULL:${tag}" >&2
        return 1
    fi
    local fd_entry="" fd_target=""
    for fd_entry in "/proc/${BASHPID}/fd/"*; do
        local fd_num="${fd_entry##*/}"
        [[ "${fd_num}" =~ ^[0-9]+$ ]] || continue
        (( fd_num <= 2 )) && continue
        fd_target="$(readlink "${fd_entry}" 2>/dev/null || true)"
        if [[ "${fd_target}" == *".cache.lock"* || "${fd_target}" == *".in-use.lock"* || "${fd_target}" == *".metanexus-run.lock"* ]]; then
            echo "LEAKED_LOCK_FD:${tag}:${fd_num}->${fd_target}" >&2
            return 1
        fi
    done
    printf '[ERROR] post_%s_stderr_visible\n' "${tag}" >&2
    printf '[FATAL] post_%s_fatal_visible\n' "${tag}" >&2
    return 0
}
"""

    def test_01_stderr_preserved_across_all_lock_and_stage_failure_paths(self) -> None:
        cache_root = self.fx.outdir / "00_inputs" / "external_bins"
        cache_root.mkdir(parents=True, exist_ok=True)
        cache_real = cache_root.resolve()
        gens_dir = cache_real / "generations"
        gen_dir = gens_dir / "gen_test_01"
        (gen_dir / "final_bins").mkdir(parents=True, exist_ok=True)

        helper = self._assert_stderr_intact_script_helper()

        # 1) Normal lock release & lease release
        r_normal = self._run_bash_sourced(
            helper
            + f"""
_acquire_external_bins_cache_lock "{cache_real}" || exit 10
_release_external_bins_cache_lock "{cache_real}" || exit 11
_acquire_external_bins_generation_lease "{gen_dir}" "{gens_dir}" || exit 12
_release_external_bins_generation_lease "{gen_dir}" || exit 13
assert_stderr_and_no_leaked_fds "normal_release"
""",
        )
        self.assertEqual(r_normal.returncode, 0, r_normal.stderr)
        self.assertIn("[ERROR] post_normal_release_stderr_visible", r_normal.stderr)
        self.assertIn("[FATAL] post_normal_release_fatal_visible", r_normal.stderr)

        # 2) Lock timeout (contended .cache.lock)
        lock_file = cache_real / ".cache.lock"
        holder = subprocess.Popen(
            ["flock", "-x", str(lock_file), "sleep", "5"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        try:
            time.sleep(0.15)
            r_timeout = self._run_bash_sourced(
                helper
                + f"""
EXTERNAL_BINS_CACHE_LOCK_TIMEOUT=1
if _acquire_external_bins_cache_lock "{cache_real}"; then
    exit 99
fi
assert_stderr_and_no_leaked_fds "timeout"
""",
            )
            self.assertEqual(r_timeout.returncode, 0, r_timeout.stderr)
            self.assertIn("Timed out waiting for external bins cache lock", r_timeout.stderr)
            self.assertIn("[ERROR] post_timeout_stderr_visible", r_timeout.stderr)
            self.assertIn("[FATAL] post_timeout_fatal_visible", r_timeout.stderr)
        finally:
            holder.terminate()
            holder.wait(timeout=5)

        # 3) Lock-file rejection (symlinked .cache.lock & symlinked .in-use.lock)
        if lock_file.exists() or lock_file.is_symlink():
            lock_file.unlink()
        lease_lock_file = gen_dir / ".in-use.lock"
        if lease_lock_file.exists() or lease_lock_file.is_symlink():
            lease_lock_file.unlink()
        outside = self.fx.root / "outside_lock_target"
        outside.write_text("keep\n", encoding="utf-8")
        lock_file.symlink_to(outside)
        lease_lock_file.symlink_to(outside)
        try:
            r_reject = self._run_bash_sourced(
                helper
                + f"""
if _acquire_external_bins_cache_lock "{cache_real}"; then
    exit 97
fi
if _acquire_external_bins_generation_lease "{gen_dir}" "{gens_dir}"; then
    exit 98
fi
assert_stderr_and_no_leaked_fds "lock_reject"
""",
            )
            self.assertEqual(r_reject.returncode, 0, r_reject.stderr)
            self.assertIn("Refusing to use symlinked cache lock file", r_reject.stderr)
            self.assertIn("Refusing to use symlinked generation lease file", r_reject.stderr)
            self.assertIn("[ERROR] post_lock_reject_stderr_visible", r_reject.stderr)
            self.assertIn("[FATAL] post_lock_reject_fatal_visible", r_reject.stderr)
        finally:
            lock_file.unlink(missing_ok=True)
            (gen_dir / ".in-use.lock").unlink(missing_ok=True)

        # 4) Cleanup after failure while lock & generation lease are active
        r_cleanup = self._run_bash_sourced(
            helper
            + f"""
_acquire_external_bins_cache_lock "{cache_real}" || exit 20
_acquire_external_bins_generation_lease "{gen_dir}" "{gens_dir}" || exit 21
_cleanup_external_bins_cache_transaction
assert_stderr_and_no_leaked_fds "failure_cleanup"
""",
        )
        self.assertEqual(r_cleanup.returncode, 0, r_cleanup.stderr)
        self.assertIn("[ERROR] post_failure_cleanup_stderr_visible", r_cleanup.stderr)
        self.assertIn("[FATAL] post_failure_cleanup_fatal_visible", r_cleanup.stderr)

        # 5) Signal cleanup while lock & generation lease are active
        sig_stderr_marker = self.fx.root / "sig_fd2_check"
        r_sig = self._run_bash_sourced(
            f"""
OUTDIR="{self.fx.outdir}"
LOGS_DIR="${{OUTDIR}}/logs"
WRITE_ERROR_RECORD="/nonexistent_helper_so_fatal_goes_to_stderr"
DRY_RUN=false
install_pipeline_traps
_acquire_external_bins_cache_lock "{cache_real}" || exit 30
_acquire_external_bins_generation_lease "{gen_dir}" "{gens_dir}" || exit 31
kill -TERM "$$"
""",
        )
        self.assertEqual(r_sig.returncode, 143, f"Expected 143 on SIGTERM: {r_sig.stderr}")
        self.assertIn("[FATAL]", r_sig.stderr)
        self.assertIn("TERM", r_sig.stderr)
        self.assertFalse(sig_stderr_marker.exists())
        self.assertEqual(subprocess.run(["flock", "-n", str(lock_file), "true"]).returncode, 0)
        self.assertEqual(subprocess.run(["flock", "-n", str(gen_dir / ".in-use.lock"), "true"]).returncode, 0)

        # 6) Full-pipeline post-cache downstream CheckM2 failure preserves stderr diagnostics
        bins_dir = self._make_bins_dir("bins_fail_stage")
        fail_out = self.fx.root / "out_post_cache_fail"
        bad_checkm2_dir = self.fx.root / "bad_checkm2_wrap"
        bad_checkm2_dir.mkdir(parents=True, exist_ok=True)
        _write_executable(
            bad_checkm2_dir / "checkm2",
            """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then
    echo "checkm2 1.0.2"
    exit 0
fi
fd2_tgt="$(readlink -f /proc/$$/fd/2 2>/dev/null || echo "")"
echo "STAGE_FD2_TARGET=${fd2_tgt}" >&2
echo "[ERROR] synthetic downstream checkm2 failure diagnostic" >&2
exit 42
""",
        )
        bad_path = f"{bad_checkm2_dir}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        r_stage_fail = self.fx.run_cli(self._base_checkm2_args(bins_dir, outdir=fail_out), path_override=bad_path)
        self.assertEqual(r_stage_fail.returncode, 42)
        self.assertTrue((fail_out / "00_inputs" / "external_bins" / "current" / ".complete").is_file())
        combined_stage = r_stage_fail.stdout + "\n" + r_stage_fail.stderr
        self.assertIn("STAGE_FD2_TARGET=", combined_stage)
        self.assertNotIn("STAGE_FD2_TARGET=/dev/null", combined_stage)
        self.assertIn("[ERROR] synthetic downstream checkm2 failure diagnostic", combined_stage)
        self.assertIn("[FATAL]", combined_stage)
        self.assertIn("[FATAL]", (fail_out / "logs" / "step_08_checkm2.log").read_text(encoding="utf-8"))
        self.assertEqual(subprocess.run(["flock", "-n", str(fail_out / ".metanexus-run.lock"), "true"]).returncode, 0)

    def test_02_run_lock_lifecycle_signals_symlinks_and_read_only_modes(self) -> None:
        bins_dir = self._make_bins_dir("bins_lock_life")

        # Read-only modes must never acquire or create .metanexus-run.lock or OUTDIR
        ro_out = self.fx.root / "out_readonly_absent"
        for mode in (
            ["--plan", "--plan-format", "json"],
            ["--plan", "--strict-plan"],
            ["--dry-run"],
            ["--print-config"],
            ["--versions"],
        ):
            r_ro = self.fx.run_cli(mode + self._base_checkm2_args(bins_dir, outdir=ro_out))
            self.assertEqual(r_ro.returncode, 0, f"Read-only mode {mode} failed: {r_ro.stderr}")
            self.assertFalse(ro_out.exists(), f"Read-only mode {mode} created OUTDIR")
            self.assertFalse((ro_out / ".metanexus-run.lock").exists())

        # Read-only modes must also succeed cleanly without contention even if OUTDIR is actively locked
        locked_out = self.fx.root / "out_locked_by_holder"
        locked_out.mkdir(parents=True, exist_ok=True)
        run_lock = locked_out / ".metanexus-run.lock"
        holder = subprocess.Popen(
            ["flock", "-x", str(run_lock), "sleep", "10"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        try:
            time.sleep(0.15)
            for mode in (
                ["--plan", "--plan-format", "json"],
                ["--plan", "--strict-plan"],
                ["--dry-run"],
                ["--print-config"],
                ["--versions"],
            ):
                r_ro_locked = self.fx.run_cli(mode + self._base_checkm2_args(bins_dir, outdir=locked_out))
                self.assertEqual(r_ro_locked.returncode, 0, f"Read-only mode {mode} blocked on locked OUTDIR: {r_ro_locked.stderr}")
        finally:
            holder.terminate()
            holder.wait(timeout=5)

        # Normal run acquires lock and releases on success
        ok_out = self.fx.root / "out_lock_success"
        r_ok = self.fx.run_cli(self._base_checkm2_args(bins_dir, outdir=ok_out))
        self.assertEqual(r_ok.returncode, 0, r_ok.stderr)
        self.assertTrue((ok_out / ".metanexus-run.lock").is_file())
        self.assertFalse((ok_out / ".metanexus-run.lock").is_symlink())
        self.assertEqual(subprocess.run(["flock", "-n", str(ok_out / ".metanexus-run.lock"), "true"]).returncode, 0)

        # Symlinked .metanexus-run.lock is rejected without touching target
        sym_out = self.fx.root / "out_sym_runlock"
        sym_out.mkdir(parents=True, exist_ok=True)
        secret_file = self.fx.root / "sym_target_untouched"
        secret_file.write_text("do-not-open\n", encoding="utf-8")
        (sym_out / ".metanexus-run.lock").symlink_to(secret_file)
        r_sym = self.fx.run_cli(self._base_checkm2_args(bins_dir, outdir=sym_out))
        self.assertEqual(r_sym.returncode, 1, r_sym.stderr)
        self.assertIn("symlinked pipeline run lock", r_sym.stderr)
        self.assertEqual(secret_file.read_text(encoding="utf-8"), "do-not-open\n")
        self.assertFalse((sym_out / ".checkpoints").exists())

        # Early exit after lock acquisition (_check_external_bins_outdir_cycle -> bins inside OUTDIR) releases run lock
        cycle_out = self.fx.root / "out_early_cycle"
        inner_bins = cycle_out / "inner_bins"
        inner_bins.mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(inner_bins / "b1.fa")
        r_cycle = self.fx.run_cli(self._base_checkm2_args(inner_bins, outdir=cycle_out))
        self.assertEqual(r_cycle.returncode, 1, r_cycle.stderr)
        self.assertEqual(subprocess.run(["flock", "-n", str(cycle_out / ".metanexus-run.lock"), "true"]).returncode, 0)

        # SIGINT, SIGTERM, SIGHUP all release OUTDIR/.metanexus-run.lock without unlinking lock file
        for sig_enum, sig_name in ((signal.SIGINT, "SIGINT"), (signal.SIGTERM, "SIGTERM"), (signal.SIGHUP, "SIGHUP")):
            sig_out = self.fx.root / f"out_sig_{sig_name.lower()}"
            entered = self.fx.root / f"entered_{sig_name.lower()}"
            sig_wrap_dir = self.fx.root / f"wrap_{sig_name.lower()}"
            sig_wrap_dir.mkdir(parents=True, exist_ok=True)
            _write_executable(
                sig_wrap_dir / "checkm2",
                f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then echo "checkm2 1.0.2"; exit 0; fi
if [[ "${{1:-}}" == "predict" ]]; then
    : > "{entered}"
    sleep 60
fi
""",
            )
            sig_path = f"{sig_wrap_dir}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
            proc = subprocess.Popen(
                ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, outdir=sig_out),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                cwd=str(self.fx.root),
                env=self.fx.build_env(path_override=sig_path),
                start_new_session=True,
                preexec_fn=lambda: signal.signal(signal.SIGHUP, signal.SIG_DFL),
            )
            try:
                deadline = time.monotonic() + 60.0
                while not entered.exists() and proc.poll() is None:
                    if time.monotonic() > deadline:
                        break
                    time.sleep(0.02)
                self.assertTrue(entered.exists(), f"{sig_name}: process never entered stage while holding lock")
                # Confirm run lock IS actively held before signal
                self.assertNotEqual(
                    subprocess.run(["flock", "-n", str(sig_out / ".metanexus-run.lock"), "true"], env=self.fx.build_env()).returncode,
                    0,
                    f"{sig_name}: run lock not held before signal",
                )
                os.killpg(proc.pid, sig_enum)
                _, p_err = proc.communicate(timeout=30)
                self.assertNotEqual(proc.returncode, 0, f"{sig_name} unexpectedly exited 0")
                self.assertTrue((sig_out / ".metanexus-run.lock").is_file(), f"{sig_name}: lock file removed or missing")
                self.assertEqual(
                    subprocess.run(["flock", "-n", str(sig_out / ".metanexus-run.lock"), "true"], env=self.fx.build_env()).returncode,
                    0,
                    f"{sig_name}: run lock remained held after signal: {p_err}",
                )
            finally:
                if proc.poll() is None:
                    try:
                        os.killpg(proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    proc.wait(timeout=5)
                if proc.stdout:
                    proc.stdout.close()
                if proc.stderr:
                    proc.stderr.close()

    def test_03_same_outdir_exclusion_repeated_staggered_and_independent_outdirs(self) -> None:
        bins_dir = self._make_bins_dir("bins_concurrency")

        # 5 repeated staggered runs on same OUTDIR -> deterministic exclusion every time
        for idx in range(5):
            iter_out = self.fx.root / f"out_stagger_{idx}"
            entered = self.fx.root / f"stagger_{idx}_entered"
            release = self.fx.root / f"stagger_{idx}_release"
            wrap_dir = self.fx.root / f"wrap_stagger_{idx}"
            wrap_dir.mkdir(parents=True, exist_ok=True)
            _write_executable(
                wrap_dir / "checkm2",
                f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "predict" ]]; then
    : > "{entered}"
    waited=0
    while [[ ! -f "{release}" && "${{waited}}" -lt 1200 ]]; do
        sleep 0.05
        waited=$((waited + 1))
    done
fi
exec "{self.fx.stub_bin / 'checkm2'}" "$@"
""",
            )
            p1_path = f"{wrap_dir}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
            self.fx.clear_stub_log()
            p1 = subprocess.Popen(
                ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, outdir=iter_out),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                cwd=str(self.fx.root),
                env=self.fx.build_env(path_override=p1_path),
                start_new_session=True,
            )
            try:
                deadline = time.monotonic() + 60.0
                while not entered.exists() and p1.poll() is None:
                    if time.monotonic() > deadline:
                        break
                    time.sleep(0.02)
                self.assertTrue(entered.exists(), f"Iteration {idx}: P1 never entered stage")

                snap_status = (iter_out / "run_status.tsv").read_text(encoding="utf-8")
                snap_manifest = (iter_out / "logs" / "run_manifest.tsv").read_text(encoding="utf-8")
                snap_stage = (iter_out / "logs" / "stage_status.tsv").read_text(encoding="utf-8")
                snap_chk = sorted(p.name for p in (iter_out / ".checkpoints").iterdir())
                snap_gen = (iter_out / "00_inputs" / "external_bins" / "current").resolve()

                time.sleep(0.03 * (idx % 3))
                t0 = time.monotonic()
                r2 = self.fx.run_cli(self._base_checkm2_args(bins_dir, outdir=iter_out))
                elapsed = time.monotonic() - t0
                self.assertLess(elapsed, 30.0, f"Iteration {idx}: P2 blocked instead of failing fast")
                self.assertEqual(r2.returncode, 1, f"Iteration {idx}: expected P2 exit 1, got {r2.returncode}: {r2.stderr}")
                self.assertNotEqual(r2.returncode, 3)
                self.assertIn(str(iter_out), r2.stderr)
                self.assertIn("currently owns", r2.stderr)

                # Assert P2 did not mutate status, manifest, checkpoints, errors, or cache
                self.assertEqual((iter_out / "run_status.tsv").read_text(encoding="utf-8"), snap_status)
                self.assertEqual((iter_out / "logs" / "run_manifest.tsv").read_text(encoding="utf-8"), snap_manifest)
                self.assertEqual((iter_out / "logs" / "stage_status.tsv").read_text(encoding="utf-8"), snap_stage)
                self.assertEqual(sorted(p.name for p in (iter_out / ".checkpoints").iterdir()), snap_chk)
                self.assertEqual((iter_out / "00_inputs" / "external_bins" / "current").resolve(), snap_gen)
                if (iter_out / "logs" / "errors.tsv").exists():
                    err_lines = (iter_out / "logs" / "errors.tsv").read_text(encoding="utf-8").splitlines()
                    self.assertLessEqual(len(err_lines), 1)

                release.write_text("go\n", encoding="utf-8")
                p1_out, p1_err = p1.communicate(timeout=60)
                self.assertEqual(p1.returncode, 0, f"Iteration {idx}: P1 failed:\n{p1_out}\n{p1_err}")
                self.assertIn("08_checkm2\tMAG quality assessment with CheckM2\trun\tsuccess\t", (iter_out / "run_status.tsv").read_text(encoding="utf-8"))
                self.assertIn("\tsuccess\t0\t", (iter_out / "logs" / "run_manifest.tsv").read_text(encoding="utf-8"))
                self.assertEqual(self.fx.stub_invocations().count("checkm2"), 1)
            finally:
                if not release.exists():
                    try:
                        release.write_text("go\n", encoding="utf-8")
                    except OSError:
                        pass
                if p1.poll() is None:
                    try:
                        os.killpg(p1.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    p1.wait(timeout=5)
                if p1.stdout:
                    p1.stdout.close()
                if p1.stderr:
                    p1.stderr.close()

        # Two processes with DIFFERENT OUTDIR values execute truly concurrently without cross-blocking
        out_a = self.fx.root / "out_indep_A"
        out_b = self.fx.root / "out_indep_B"
        ent_a = self.fx.root / "indep_a_entered"
        ent_b = self.fx.root / "indep_b_entered"
        wrap_indep = self.fx.root / "wrap_indep"
        wrap_indep.mkdir(parents=True, exist_ok=True)
        _write_executable(
            wrap_indep / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "predict" ]]; then
    : > "${{INDEP_SELF_MARKER}}"
    waited=0
    while [[ ! -f "${{INDEP_PEER_MARKER}}" && "${{waited}}" -lt 1200 ]]; do
        sleep 0.05
        waited=$((waited + 1))
    done
    [[ -f "${{INDEP_PEER_MARKER}}" ]] || exit 91
fi
exec "{self.fx.stub_bin / 'checkm2'}" "$@"
""",
        )
        indep_path = f"{wrap_indep}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        proc_a = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, outdir=out_a),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(
                extra_env={"INDEP_SELF_MARKER": str(ent_a), "INDEP_PEER_MARKER": str(ent_b)},
                path_override=indep_path,
            ),
            start_new_session=True,
        )
        proc_b = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, outdir=out_b),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(
                extra_env={"INDEP_SELF_MARKER": str(ent_b), "INDEP_PEER_MARKER": str(ent_a)},
                path_override=indep_path,
            ),
            start_new_session=True,
        )
        try:
            a_out, a_err = proc_a.communicate(timeout=90)
            b_out, b_err = proc_b.communicate(timeout=90)
        finally:
            for _proc in (proc_a, proc_b):
                if _proc.poll() is None:
                    try:
                        os.killpg(_proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    _proc.wait(timeout=5)
                if _proc.stdout:
                    _proc.stdout.close()
                if _proc.stderr:
                    _proc.stderr.close()
        self.assertEqual(proc_a.returncode, 0, f"Independent OUTDIR A failed:\n{a_out}\n{a_err}")
        self.assertEqual(proc_b.returncode, 0, f"Independent OUTDIR B failed:\n{b_out}\n{b_err}")
        self.assertTrue((out_a / ".checkpoints" / "08_checkm2.done").is_file())
        self.assertTrue((out_b / ".checkpoints" / "08_checkm2.done").is_file())
        self.assertNotEqual(
            (out_a / "00_inputs" / "external_bins" / "current").resolve(),
            (out_b / "00_inputs" / "external_bins" / "current").resolve(),
        )

    def test_04_consumer_generation_pinning_and_internal_bins_preserved(self) -> None:
        import re

        bins_dir = self._make_bins_dir("bins_pin")

        # 1) 08_checkm2 with reassembly disabled receives pinned generation final_bins and holds lease
        cm2_out = self.fx.root / "out_pin_cm2"
        cm2_log = self.fx.root / "cm2_pinned_input.log"
        cm2_wrap = self.fx.root / "wrap_pin_cm2"
        cm2_wrap.mkdir(parents=True, exist_ok=True)
        _write_executable(
            cm2_wrap / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "predict" ]]; then
    in_dir=""
    args=("$@")
    for ((i=0; i<${{#args[@]}}; i++)); do
        if [[ "${{args[$i]}}" == "--input" ]]; then
            in_dir="${{args[$((i+1))]}}"
        fi
    done
    gen_dir="$(dirname "${{in_dir}}")"
    flock_active="unlocked"
    if ! flock -x -n "${{gen_dir}}/.in-use.lock" true 2>/dev/null; then
        flock_active="locked"
    fi
    printf '%s|%s\\n' "${{in_dir}}" "${{flock_active}}" > "{cm2_log}"
fi
exec "{self.fx.stub_bin / 'checkm2'}" "$@"
""",
        )
        r_cm2 = self.fx.run_cli(
            self._base_checkm2_args(bins_dir, outdir=cm2_out, reassembly=False),
            path_override=f"{cm2_wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}",
        )
        self.assertEqual(r_cm2.returncode, 0, r_cm2.stderr)
        observed_in, observed_lock = cm2_log.read_text(encoding="utf-8").strip().split("|", 1)
        expected_cm2_gen = (cm2_out / "00_inputs" / "external_bins" / "current").resolve()
        self.assertRegex(observed_in, r"/00_inputs/external_bins/generations/[^/]+/final_bins$")
        self.assertNotIn("/current/", observed_in)
        self.assertEqual(Path(observed_in), expected_cm2_gen / "final_bins")
        self.assertEqual(observed_lock, "locked", "08_checkm2 must hold generation lease during execution")
        self.assertEqual(subprocess.run(["flock", "-n", str(expected_cm2_gen / ".in-use.lock"), "true"]).returncode, 0)

        # 2) 07_reassembly directly consuming external bins receives pinned generation final_bins and holds lease
        reasm_out = self.fx.root / "out_pin_reasm"
        reasm_log = self.fx.root / "reasm_pinned_input.log"
        self._install_metawrap_stub(
            extra_predict_body=f"""
gen_dir="$(dirname "${{bins_in}}")"
flock_active="unlocked"
if ! flock -x -n "${{gen_dir}}/.in-use.lock" true 2>/dev/null; then
    flock_active="locked"
fi
printf '%s|%s\\n' "${{bins_in}}" "${{flock_active}}" > "{reasm_log}"
""",
        )
        args_reasm = self._base_checkm2_args(bins_dir, outdir=reasm_out, reassembly=True)
        self.fx.clear_stub_log()
        r_reasm = self.fx.run_cli(args_reasm)
        self.assertEqual(r_reasm.returncode, 0, r_reasm.stderr)
        obs_rb, obs_rlock = reasm_log.read_text(encoding="utf-8").strip().split("|", 1)
        expected_reasm_gen = (reasm_out / "00_inputs" / "external_bins" / "current").resolve()
        self.assertRegex(obs_rb, r"/00_inputs/external_bins/generations/[^/]+/final_bins$")
        self.assertNotIn("/current/", obs_rb)
        self.assertEqual(Path(obs_rb), expected_reasm_gen / "final_bins")
        self.assertEqual(obs_rlock, "locked", "07_reassembly must hold generation lease during execution")
        self.assertEqual(subprocess.run(["flock", "-n", str(expected_reasm_gen / ".in-use.lock"), "true"]).returncode, 0)

        # Checkpoint reuse on Run 2 still succeeds with pinned execution
        self.fx.clear_stub_log()
        r_reasm2 = self.fx.run_cli(args_reasm)
        self.assertEqual(r_reasm2.returncode, 0, r_reasm2.stderr)
        self.assertEqual(self.fx.stub_invocations(), [])

        # 3) Internal bins paths remain untouched
        internal_out = self.fx.root / "out_internal_untouched"
        r_internal = self._run_bash_sourced(
            f"""
OUTDIR="{internal_out}"
BINS_DIR_INPUT=""
RUN_BINNING=true
SELECTED_BINNERS="vamb"
REFINEMENT_MODE="auto"
BINS_SOURCE="auto"
RUN_REASSEMBLY=true
VAMB_FINAL_BINS_DIR="${{OUTDIR}}/05_binning/vamb/final_bins"
REFINED_BINS_DIR="${{OUTDIR}}/06_refinement/refined_bins"
REASSEMBLY_DIR="${{OUTDIR}}/07_reassembly"
EXTERNAL_FINAL_BINS_DIR="${{OUTDIR}}/00_inputs/external_bins/current/final_bins"
resolve_binning_configuration || exit 1
[[ "${{BINS_SOURCE_RESOLVED}}" == "vamb" ]] || exit 2
[[ "${{BINS_FOR_REASSEMBLY}}" == "${{VAMB_FINAL_BINS_DIR}}" ]] || exit 3
[[ "${{BINS_FOR_QC}}" == "${{REASSEMBLY_DIR}}/reassembled_bins" ]] || exit 4
RUN_REASSEMBLY=false
resolve_binning_configuration || exit 5
[[ "${{BINS_FOR_QC}}" == "${{VAMB_FINAL_BINS_DIR}}" ]] || exit 6
""",
        )
        self.assertEqual(r_internal.returncode, 0, r_internal.stderr)

    def test_05_writer_versus_reader_pruning_safety_and_lease_containment(self) -> None:
        bins_v1 = self._make_bins_dir("bins_v1", count=2, seq_mult=10)
        bins_v2 = self._make_bins_dir("bins_v2", count=3, seq_mult=20)
        out = self.fx.root / "out_lease_race"
        cache_root = out / "00_inputs" / "external_bins"
        gens_dir = cache_root / "generations"
        current_link = cache_root / "current"

        # Publish gen_1 initially for reader (08_checkm2 direct consumer)
        r_prep1 = self._run_bash_sourced(
            self._frozen_env_preamble(bins_v1, outdir=out, consumer="08_checkm2")
            + f"""
prepare_external_bins_cache "{bins_v1}" "08_checkm2"
"""
        )
        self.assertEqual(r_prep1.returncode, 0, r_prep1.stderr)
        gen_1 = current_link.resolve()
        self.assertTrue((gen_1 / ".in-use.lock").is_file())
        # Verify .in-use.lock did not enter member_count
        self.assertIn("member_count=2\n", (gen_1 / "external_bins_manifest.tsv").read_text(encoding="utf-8"))
        self.assertEqual(len(list((gen_1 / "final_bins").iterdir())), 2)

        # Deterministic writer-vs-reader test using real step_08_checkm2 consumer holding gen_1 lease
        cm2_entered = self.fx.root / "reader_cm2_entered"
        cm2_release = self.fx.root / "reader_cm2_release"
        cm2_obs = self.fx.root / "reader_cm2_obs"
        wrap_reader = self.fx.root / "wrap_reader_cm2"
        wrap_reader.mkdir(parents=True, exist_ok=True)
        _write_executable(
            wrap_reader / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then echo "checkm2 1.0.2"; exit 0; fi
if [[ "${{1:-}}" == "predict" ]]; then
    in_dir="" out_dir=""
    args=("$@")
    for ((i=0; i<${{#args[@]}}; i++)); do
        if [[ "${{args[$i]}}" == "--input" ]]; then in_dir="${{args[$((i+1))]}}"; fi
        if [[ "${{args[$i]}}" == "--output-directory" ]]; then out_dir="${{args[$((i+1))]}}"; fi
    done
    echo "${{in_dir}}" > "{cm2_obs}"
    : > "{cm2_entered}"
    waited=0
    while [[ ! -f "{cm2_release}" && "${{waited}}" -lt 1200 ]]; do
        sleep 0.05
        waited=$((waited + 1))
    done
    # Verify pinned gen_1 remained completely readable after writer published & pruned
    test -d "${{in_dir}}" || exit 71
    ls "${{in_dir}}"/*.fa >/dev/null || exit 72
    mkdir -p "${{out_dir}}"
    printf 'Name\\tCompleteness\\tContamination\\nbin_1\\t95.0\\t1.0\\n' > "${{out_dir}}/quality_report.tsv"
fi
""",
        )
        reader_path = f"{wrap_reader}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        reader_proc = subprocess.Popen(
            [
                "bash",
                "-c",
                f'source "{SCRIPT_PATH}"\n'
                + self._frozen_env_preamble(bins_v1, outdir=out, consumer="08_checkm2")
                + """
mkdir -p "${LOGS_DIR}" "${TMPSCRIPTS_DIR}" "${CHECKPOINT_DIR}"
mark_done() { :; }
step_08_checkm2
""",
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(path_override=reader_path),
            start_new_session=True,
        )
        try:
            deadline = time.monotonic() + 60.0
            while not cm2_entered.exists() and reader_proc.poll() is None:
                if time.monotonic() > deadline:
                    break
                time.sleep(0.02)
            self.assertTrue(cm2_entered.exists(), "Reader step_08_checkm2 did not start cleanly")
            self.assertEqual(Path(cm2_obs.read_text(encoding="utf-8").strip()), gen_1 / "final_bins")

            # Concurrent writer publishes gen_2 and runs pruning while reader still holds gen_1 lease!
            r_writer = self._run_bash_sourced(
                self._frozen_env_preamble(bins_v2, outdir=out, consumer="08_checkm2")
                + f"""
prepare_external_bins_cache "{bins_v2}" "08_checkm2"
"""
            )
            self.assertEqual(r_writer.returncode, 0, r_writer.stderr)
            gen_2 = current_link.resolve()
            self.assertNotEqual(gen_2, gen_1)
            self.assertTrue((gen_2 / ".complete").is_file())
            self.assertTrue(gen_1.is_dir(), "In-use pinned gen_1 was deleted while consumer held lease!")
            self.assertTrue((gen_1 / ".complete").is_file())
            self.assertTrue((gen_1 / "final_bins" / "bin_1.fa").is_file())
        finally:
            cm2_release.write_text("release\n", encoding="utf-8")
            try:
                r_out, r_err = reader_proc.communicate(timeout=30)
            except subprocess.TimeoutExpired:
                os.killpg(reader_proc.pid, signal.SIGKILL)
                r_out, r_err = reader_proc.communicate(timeout=5)
        self.assertEqual(reader_proc.returncode, 0, f"Reader failed when current rotated:\n{r_out}\n{r_err}")
        self.assertTrue(gen_1.is_dir(), "gen_1 disappeared prematurely")
        self.assertEqual(subprocess.run(["flock", "-n", str(gen_1 / ".in-use.lock"), "true"]).returncode, 0)

        # Also test explicit validate_external_bins_cache reader lease vs pruner AND pruning after release
        r_val_lease = self._run_bash_sourced(
            self._frozen_env_preamble(bins_v2, outdir=out, consumer="08_checkm2")
            + f"""
# Validation holds shared lease while running
validate_external_bins_cache "${{EXTERNAL_FINAL_BINS_DIR}}" "validate lease check" || exit 1
# Now that step_08_checkm2 released gen_1, pruning must remove gen_1 safely while preserving gen_2
_prune_external_bins_generations "{gens_dir.resolve()}" "{current_link}" "" || exit 2
"""
        )
        self.assertEqual(r_val_lease.returncode, 0, r_val_lease.stderr)
        self.assertFalse(gen_1.exists(), "Released superseded gen_1 should be safely pruned")
        self.assertTrue(gen_2.is_dir(), "Live gen_2 must remain intact")
        self.assertEqual(current_link.resolve(), gen_2)

        # Containment & symlink refusal in _prune_external_bins_generations
        outside_keep = self.fx.root / "outside_keep_dir"
        outside_keep.mkdir(parents=True, exist_ok=True)
        (outside_keep / "important.txt").write_text("must-survive\n", encoding="utf-8")
        stray_sym = gens_dir / "gen_stray_symlink"
        stray_sym.symlink_to(outside_keep)

        sym_lease_gen = gens_dir / "gen_symlink_lease"
        (sym_lease_gen / "final_bins").mkdir(parents=True, exist_ok=True)
        (sym_lease_gen / ".in-use.lock").symlink_to(outside_keep / "important.txt")

        r_prune_safe = self._run_bash_sourced(
            f"""
_prune_external_bins_generations "{gens_dir.resolve()}" "{current_link}" ""
"""
        )
        self.assertEqual(r_prune_safe.returncode, 0, r_prune_safe.stderr)
        self.assertEqual((outside_keep / "important.txt").read_text(encoding="utf-8"), "must-survive\n")
        self.assertFalse(os.path.lexists(stray_sym), "Stray symlink entry in generations should be unlinked without touching target")
        self.assertTrue(sym_lease_gen.is_dir(), "Generation with symlinked .in-use.lock must be skipped safely")
        self.assertEqual(current_link.resolve(), gen_2)

    def test_06_signal_windows_during_temp_link_and_swap(self) -> None:
        bins_v1 = self._make_bins_dir("bins_sig_v1", count=1, seq_mult=10)
        bins_v2 = self._make_bins_dir("bins_sig_v2", count=2, seq_mult=15)
        out = self.fx.root / "out_tmp_link_sigs"
        cache_root = out / "00_inputs" / "external_bins"
        gens_dir = cache_root / "generations"
        current_link = cache_root / "current"

        # Seed valid gen_1
        r_init = self._run_bash_sourced(
            self._frozen_env_preamble(bins_v1, outdir=out, consumer="08_checkm2")
            + f'prepare_external_bins_cache "{bins_v1}" "08_checkm2"\n'
        )
        self.assertEqual(r_init.returncode, 0, r_init.stderr)
        gen_1 = current_link.resolve()
        other_tmp = cache_root / ".current.tmp.OTHER_PROC"
        other_tmp.symlink_to("generations/" + gen_1.name)

        # Window 1: Signal after temporary-link reservation BEFORE ln -s creates anything
        r_w1 = self._run_bash_sourced(
            self._frozen_env_preamble(bins_v2, outdir=out, consumer="08_checkm2")
            + f"""
install_pipeline_traps
_EXTERNAL_BINS_ACTIVE_OWNER_PID="${{BASHPID}}"
_EXTERNAL_BINS_ACTIVE_CACHE_ROOT="{cache_root.resolve()}"
_EXTERNAL_BINS_ACTIVE_GENS_ROOT="{gens_dir.resolve()}"
_EXTERNAL_BINS_ACTIVE_TMP_LINK="{cache_root.resolve()}/.current.tmp.NEVER9"
kill -TERM "$$"
""",
        )
        self.assertEqual(r_w1.returncode, 143, r_w1.stderr)
        self.assertTrue(current_link.is_symlink() and current_link.resolve() == gen_1)
        self.assertTrue(other_tmp.is_symlink(), "Unrelated process symlink must not be touched")
        other_tmp.unlink()

        real_ln = shutil.which("ln")
        real_mv = shutil.which("mv")
        self.assertIsNotNone(real_ln)
        self.assertIsNotNone(real_mv)

        # Window 2: Signal during ln -s creation of .current.tmp.*
        w2_dir = self.fx.root / "wrap_w2"
        w2_dir.mkdir(parents=True, exist_ok=True)
        _write_executable(
            w2_dir / "ln",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "$*" == *".current.tmp."* ]]; then
    "{real_ln}" "$@" || true
    kill -TERM "$PPID"
    exit 1
fi
exec "{real_ln}" "$@"
""",
        )
        r_w2 = self._run_bash_sourced(
            self._frozen_env_preamble(bins_v2, outdir=out, consumer="08_checkm2")
            + f'install_pipeline_traps\nprepare_external_bins_cache "{bins_v2}" "08_checkm2"\n',
            path_override=f"{w2_dir}:{os.environ.get('PATH', '/usr/bin:/bin')}",
        )
        self.assertEqual(r_w2.returncode, 143, r_w2.stderr)
        self.assertEqual(list(cache_root.glob(".current.tmp.*")), [])
        self.assertTrue(current_link.is_symlink() and current_link.resolve() == gen_1)
        self.assertEqual(subprocess.run(["flock", "-n", str(cache_root / ".cache.lock"), "true"]).returncode, 0)

        # Window 3: Signal AFTER .current.tmp.* creation BEFORE atomic mv -Tf swap
        w3_dir = self.fx.root / "wrap_w3"
        w3_dir.mkdir(parents=True, exist_ok=True)
        _write_executable(
            w3_dir / "mv",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "$*" == *".current.tmp."* && "$*" == *"current"* ]]; then
    kill -INT "$PPID"
    exit 1
fi
exec "{real_mv}" "$@"
""",
        )
        r_w3 = self._run_bash_sourced(
            self._frozen_env_preamble(bins_v2, outdir=out, consumer="08_checkm2")
            + f'install_pipeline_traps\nprepare_external_bins_cache "{bins_v2}" "08_checkm2"\n',
            path_override=f"{w3_dir}:{os.environ.get('PATH', '/usr/bin:/bin')}",
        )
        self.assertEqual(r_w3.returncode, 130, r_w3.stderr)
        self.assertEqual(list(cache_root.glob(".current.tmp.*")), [])
        self.assertTrue(current_link.is_symlink() and current_link.resolve() == gen_1)
        self.assertEqual(subprocess.run(["flock", "-n", str(cache_root / ".cache.lock"), "true"]).returncode, 0)

        # Window 4: Signal AFTER atomic mv -Tf swap completes BEFORE _EXTERNAL_BINS_ACTIVE_TMP_LINK clears
        w4_dir = self.fx.root / "wrap_w4"
        w4_dir.mkdir(parents=True, exist_ok=True)
        _write_executable(
            w4_dir / "mv",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "$*" == *".current.tmp."* && "$*" == *"current"* ]]; then
    "{real_mv}" "$@"
    kill -HUP "$PPID"
    exit 0
fi
exec "{real_mv}" "$@"
""",
        )
        r_w4 = self._run_bash_sourced(
            self._frozen_env_preamble(bins_v2, outdir=out, consumer="08_checkm2")
            + f'install_pipeline_traps\nprepare_external_bins_cache "{bins_v2}" "08_checkm2"\n',
            path_override=f"{w4_dir}:{os.environ.get('PATH', '/usr/bin:/bin')}",
            reset_sighup=True,
        )
        self.assertEqual(r_w4.returncode, 129, r_w4.stderr)
        self.assertEqual(list(cache_root.glob(".current.tmp.*")), [])
        self.assertTrue(current_link.is_symlink())
        gen_2 = current_link.resolve()
        self.assertNotEqual(gen_2, gen_1)
        self.assertTrue((gen_2 / ".complete").is_file())
        self.assertEqual(subprocess.run(["flock", "-n", str(cache_root / ".cache.lock"), "true"]).returncode, 0)


class TestF06WCheckpointLeaseAndSignals(unittest.TestCase):
    """F-06W CheckM2 stable checkpoint identity, 07_reassembly lease hold, fail-closed pruning, pre-lock signals, and signal coherence."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f06w_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))
        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")
        self._chmod_restore: List[Path] = []

    def tearDown(self) -> None:
        for path in reversed(self._chmod_restore):
            try:
                if path.is_dir():
                    path.chmod(0o755)
                elif path.exists():
                    path.chmod(0o644)
            except OSError:
                pass
        self._tmp.cleanup()

    def _make_bins_dir(self, name: str, count: int = 2, seq_mult: int = 10) -> Path:
        bins_dir = self.fx.root / name
        bins_dir.mkdir(parents=True, exist_ok=True)
        for idx in range(1, count + 1):
            _create_synthetic_fasta(
                bins_dir / f"bin_{idx}.fa",
                header=f"{name}_c{idx}",
                seq="ACGT" * (seq_mult + idx),
            )
        return bins_dir

    def _base_checkm2_args(self, bins_dir: Path, outdir: Optional[Path] = None, reassembly: bool = False) -> List[str]:
        return [
            "--engine",
            "mamba",
            "--reads-dir",
            str(self.fx.reads_dir),
            "-a",
            str(self.assembly_fa),
            "--outdir",
            str(outdir or self.fx.outdir),
            "--threads",
            "2",
            "--memory",
            "4",
            "--tmpdir",
            str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir",
            str(bins_dir),
            "--checkm2-db",
            str(self.fx.checkm2_db),
            "--reassembly" if reassembly else "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

    def _install_metawrap_stub(self, extra_predict_body: str = "") -> Path:
        metawrap_prefix = self.fx.root / "fake_metawrap_prefix"
        self.fx.write_conda_meta(pkg_version="1.3.2", build="mw_0", prefix=metawrap_prefix, pkg_name="metawrap-mg")
        _write_executable(
            self.fx.stub_bin / "mamba",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then echo "mamba 1.5.8"; exit 0; fi
if [[ "${{1:-}}" == "env" && "${{2:-}}" == "list" ]]; then
    printf '# conda environments:\\nbase * %s\\nmetawrap_env %s\\ncheckm2_env %s\\n' \
        "{self.fx.conda_prefix}" "{metawrap_prefix}" "{self.fx.checkm2_prefix}"
    exit 0
fi
if [[ "${{1:-}}" == "run" && "${{2:-}}" == "-n" ]]; then
    env_name="$3"
    shift 3
    case "${{env_name}}" in
        metawrap_env) export CONDA_PREFIX="{metawrap_prefix}" ;;
        checkm2_env) export CONDA_PREFIX="{self.fx.checkm2_prefix}" ;;
        *) export CONDA_PREFIX="{self.fx.conda_prefix}" ;;
    esac
    exec "$@"
fi
""",
        )
        _write_executable(
            self.fx.stub_bin / "metawrap",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then
    echo "metaWRAP v=1.3.2"
    exit 0
fi
if [[ "${{1:-}}" == "reassemble_bins" ]]; then
    echo "metawrap" >> "${{STUB_INVOCATION_LOG}}"
    out="" bins_in=""
    shift
    while (( $# > 0 )); do
        case "$1" in
            -o) out="$2"; shift 2 ;;
            -b) bins_in="$2"; shift 2 ;;
            *) shift ;;
        esac
    done
    {extra_predict_body}
    mkdir -p "${{out}}/reassembled_bins"
    printf '>reasm_1\\nACGTACGTACGT\\n' > "${{out}}/reassembled_bins/bin.1.fa"
    exit 0
fi
exit 0
""",
        )
        return self.fx.stub_bin / "metawrap"

    def _run_bash_sourced(
        self,
        body: str,
        extra_env: Optional[Dict[str, str]] = None,
        path_override: Optional[str] = None,
        timeout: int = 60,
        reset_sighup: bool = False,
    ) -> subprocess.CompletedProcess:
        code = f'export OUTDIR="{self.fx.outdir}"\nexport TMPDIR="{self.fx.tmpdir}"\nsource "{SCRIPT_PATH}"\n{body}\n'
        preexec = (lambda: signal.signal(signal.SIGHUP, signal.SIG_DFL)) if reset_sighup else None
        return subprocess.run(
            ["bash", "-c", code],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(extra_env=extra_env, path_override=path_override),
            timeout=timeout,
            preexec_fn=preexec,
        )

    def _frozen_env_preamble(
        self,
        bins_dir: Path,
        outdir: Optional[Path] = None,
        consumer: str = "08_checkm2",
    ) -> str:
        target_out = outdir or self.fx.outdir
        disc = discover_external_bins(str(bins_dir))
        run_reasm = "true" if consumer == "07_reassembly" else "false"
        app_07 = "applicable" if consumer == "07_reassembly" else "not-applicable"
        app_08 = "not-applicable" if consumer == "07_reassembly" else "applicable"
        return f"""
OUTDIR="{target_out}"
LOGS_DIR="${{OUTDIR}}/logs"
TMPSCRIPTS_DIR="${{LOGS_DIR}}/mamba_scripts"
CHECKPOINT_DIR="${{OUTDIR}}/.checkpoints"
REASSEMBLY_DIR="${{OUTDIR}}/07_reassembly"
CHECKM2_DIR="${{OUTDIR}}/08_checkm2"
BINS_DIR_INPUT="{bins_dir}"
BINS_SOURCE="external"
BINS_SOURCE_RESOLVED="external"
RUN_BINNING=false
RUN_REASSEMBLY={run_reasm}
RUN_CHECKM2=true
PLAN_IS_FROZEN=true
DRY_RUN=false
EXEC_MODE="mamba"
THREADS=2
MEMORY=4
CHECKM2_DB="{self.fx.checkm2_db}"
STAGE_APPLICABILITY["07_reassembly"]="{app_07}"
STAGE_APPLICABILITY["08_checkm2"]="{app_08}"
STAGE_FROZEN_EXTERNAL_STATUS["{consumer}"]="resolved"
STAGE_FROZEN_EXTERNAL_METHOD["{consumer}"]="metadata-v1"
STAGE_FROZEN_EXTERNAL["{consumer}"]="{disc['fingerprint']}"
STAGE_FROZEN_EXTERNAL_COUNT["{consumer}"]="{disc['member_count']}"
EXTERNAL_BINS_CACHE_ROOT="${{OUTDIR}}/00_inputs/external_bins"
EXTERNAL_BINS_CURRENT="${{EXTERNAL_BINS_CACHE_ROOT}}/current"
EXTERNAL_FINAL_BINS_DIR="${{EXTERNAL_BINS_CURRENT}}/final_bins"
EXTERNAL_BINS_MANIFEST="${{EXTERNAL_BINS_CURRENT}}/external_bins_manifest.tsv"
BINS_FOR_REASSEMBLY="${{EXTERNAL_FINAL_BINS_DIR}}"
if [[ "${{RUN_REASSEMBLY}}" == true ]]; then
    BINS_FOR_QC="${{REASSEMBLY_DIR}}/reassembled_bins"
else
    BINS_FOR_QC="${{EXTERNAL_FINAL_BINS_DIR}}"
fi
"""

    def test_01_checkm2_checkpoint_reuse_across_generation_a_to_b_and_rerun_on_change(self) -> None:
        bins_dir = self._make_bins_dir("bins_f06w_ckpt", count=2)
        disc_v1 = discover_external_bins(str(bins_dir))

        seen_inputs_file = self.fx.root / "checkm2_seen_inputs.txt"
        custom_dir = self.fx.root / "wrap_checkm2_f06w"
        custom_dir.mkdir(parents=True, exist_ok=True)
        real_checkm2 = self.fx.stub_bin / "checkm2"
        _write_executable(
            custom_dir / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "predict" ]]; then
    prev=""
    for a in "$@"; do
        if [[ "${{prev}}" == "--input" ]]; then
            echo "${{a}}" >> "{seen_inputs_file}"
            break
        fi
        prev="${{a}}"
    done
fi
exec "{real_checkm2}" "$@"
""",
        )
        custom_path = f"{custom_dir}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"

        # Run 1 creates generation A and completes 08_checkm2
        r1 = self.fx.run_cli(self._base_checkm2_args(bins_dir), path_override=custom_path)
        self.assertEqual(r1.returncode, 0, f"Run 1 failed: {r1.stderr}")
        self.assertTrue((self.fx.outdir / ".checkpoints" / "08_checkm2.done").is_file())

        current_link = self.fx.outdir / "00_inputs" / "external_bins" / "current"
        gen_a = current_link.resolve()
        self.assertEqual(
            seen_inputs_file.read_text(encoding="utf-8").splitlines(),
            [str(gen_a / "final_bins")],
        )

        cfg_path = self.fx.outdir / ".checkpoints" / "08_checkm2.config"
        kv1 = _parse_kv_manifest(cfg_path)
        self.assertEqual(kv1["bins"], str(current_link / "final_bins"))
        self.assertNotIn("/generations/", kv1["bins"])
        self.assertEqual(kv1["external_input_method"], "metadata-v1")
        self.assertEqual(kv1["external_input_fingerprint"], disc_v1["fingerprint"])
        self.assertEqual(kv1["external_input_member_count"], str(disc_v1["member_count"]))

        # Regenerate an equivalent cache generation B with the same external fingerprint & count
        current_link.unlink()
        r_regen = self._run_bash_sourced(
            self._frozen_env_preamble(bins_dir, outdir=self.fx.outdir, consumer="08_checkm2")
            + f'prepare_external_bins_cache "{bins_dir}" "08_checkm2"\n'
        )
        self.assertEqual(r_regen.returncode, 0, r_regen.stderr)
        gen_b = current_link.resolve()
        self.assertNotEqual(gen_b, gen_a)
        self.assertTrue((gen_b / ".complete").is_file())

        # Plan must report planned_action=reuse, reason_code=checkpoint-valid for 08_checkm2
        r_plan = self.fx.run_cli(
            ["--plan", "--plan-format", "json"] + self._base_checkm2_args(bins_dir),
            path_override=custom_path,
        )
        self.assertEqual(r_plan.returncode, 0, r_plan.stderr)
        plan_json = json.loads(r_plan.stdout)
        stages = {s["stage_id"]: s for s in plan_json["plan"]}
        checkm2_entry = stages["08_checkm2"]
        self.assertEqual(checkm2_entry["planned_action"], "reuse")
        self.assertEqual(checkm2_entry["reason_code"], "checkpoint-valid")

        # Run 2 reuses 08_checkm2 without executing checkm2 again
        self.fx.clear_stub_log()
        seen_inputs_file.unlink(missing_ok=True)
        r2 = self.fx.run_cli(self._base_checkm2_args(bins_dir), path_override=custom_path)
        self.assertEqual(r2.returncode, 0, r2.stderr)
        self.assertFalse(seen_inputs_file.exists(), "08_checkm2 re-executed despite equivalent cache regeneration")
        self.assertNotIn("checkm2", self.fx.stub_invocations())

        # Real external-input fingerprint change must still rerun 08_checkm2
        _create_synthetic_fasta(bins_dir / "bin_1.fa", header="changed_c1", seq="TGCATGCA" * 20)
        r_plan_chg = self.fx.run_cli(
            ["--plan", "--plan-format", "json"] + self._base_checkm2_args(bins_dir),
            path_override=custom_path,
        )
        self.assertEqual(r_plan_chg.returncode, 0, r_plan_chg.stderr)
        chg_json = json.loads(r_plan_chg.stdout)
        chg_stages = {s["stage_id"]: s for s in chg_json["plan"]}
        chg_entry = chg_stages["08_checkm2"]
        self.assertEqual(chg_entry["planned_action"], "run")
        self.assertEqual(chg_entry["reason_code"], "input-fingerprint-changed")

        r3 = self.fx.run_cli(self._base_checkm2_args(bins_dir), path_override=custom_path)
        self.assertEqual(r3.returncode, 0, r3.stderr)
        gen_c = current_link.resolve()
        self.assertNotEqual(gen_c, gen_b)
        self.assertEqual(
            seen_inputs_file.read_text(encoding="utf-8").splitlines(),
            [str(gen_c / "final_bins")],
        )

    def _unique_sync_marker(self, label: str) -> Path:
        return self.fx.root / f"sync_{label}_{os.getpid()}_{uuid.uuid4().hex[:10]}.marker"

    def _atomic_marker_wait_cmd(
        self,
        marker: Path,
        marker_tag: str,
        *,
        sleep_seconds: float = 60.0,
        proceed_file: Optional[Path] = None,
    ) -> str:
        """Return a Bash command that enters the exact critical section in Python,
        atomically publishes marker (write tmp -> flush/fsync/close -> os.replace),
        and then waits for a signal (or proceed_file when provided).
        """
        tmp_marker = Path(f"{marker}.tmp")
        helper = self.fx.root / f"sync_waiter_{uuid.uuid4().hex[:10]}.py"
        if proceed_file is None:
            helper.write_text(
                "import os, sys, time\n"
                "marker, tmp_marker, tag, dur = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])\n"
                "with open(tmp_marker, 'w', encoding='utf-8') as fh:\n"
                "    fh.write(f'ready pid={os.getpid()} tag={tag}\\n')\n"
                "    fh.flush()\n"
                "    os.fsync(fh.fileno())\n"
                "os.replace(tmp_marker, marker)\n"
                "time.sleep(dur)\n",
                encoding="utf-8",
            )
            return (
                f'exec python3 -B "{helper}" '
                f'"{marker}" "{tmp_marker}" "{marker_tag}" "{sleep_seconds}"'
            )
        helper.write_text(
            "import os, sys, time\n"
            "marker, tmp_marker, tag, proceed_f, dur = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5])\n"
            "with open(tmp_marker, 'w', encoding='utf-8') as fh:\n"
            "    fh.write(f'ready pid={os.getpid()} tag={tag}\\n')\n"
            "    fh.flush()\n"
            "    os.fsync(fh.fileno())\n"
            "os.replace(tmp_marker, marker)\n"
            "end = time.monotonic() + dur\n"
            "while not os.path.exists(proceed_f) and time.monotonic() < end:\n"
            "    time.sleep(0.02)\n",
            encoding="utf-8",
        )
        return (
            f'python3 -B "{helper}" '
            f'"{marker}" "{tmp_marker}" "{marker_tag}" "{proceed_file}" "{sleep_seconds}"'
        )

    @staticmethod
    def _probe_flock_state(lock_path: Path) -> str:
        if not lock_path.exists():
            return f"absent ({lock_path})"
        res = subprocess.run(
            ["flock", "-x", "-n", str(lock_path), "true"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        return f"{'free' if res.returncode == 0 else 'held'} ({lock_path})"

    def _format_sync_timeout_diagnostics(
        self,
        label: str,
        proc: subprocess.Popen,
        stdout_file: Path,
        stderr_file: Path,
        marker: Optional[Path],
        outdir: Optional[Path],
        elapsed: float,
    ) -> str:
        poll_rc = proc.poll()
        proc_status = f"pid={proc.pid}, state={'running' if poll_rc is None else f'exited({poll_rc})'}, elapsed={elapsed:.2f}s"
        cap_out = stdout_file.read_text(encoding="utf-8", errors="replace") if stdout_file.is_file() else "<none>"
        cap_err = stderr_file.read_text(encoding="utf-8", errors="replace") if stderr_file.is_file() else "<none>"

        if marker is not None:
            tmp_m = Path(f"{marker}.tmp")
            m_txt = marker.read_text(encoding="utf-8", errors="replace").strip() if marker.is_file() else "<absent>"
            marker_state = f"marker={marker} (exists={marker.is_file()}, tmp_exists={tmp_m.is_file()}, content={m_txt!r})"
        else:
            marker_state = "<none>"

        log_snippets: List[str] = []
        lock_lines: List[str] = []
        lease_lines: List[str] = []
        if outdir is not None:
            lock_lines.append(f"run_lock={self._probe_flock_state(outdir / '.metanexus-run.lock')}")
            cache_root = outdir / "00_inputs" / "external_bins"
            lock_lines.append(f"cache_lock={self._probe_flock_state(cache_root / '.cache.lock')}")
            cur_link = cache_root / "current"
            if cur_link.is_symlink() or cur_link.exists():
                try:
                    resolved = cur_link.resolve()
                    lease_lines.append(f"current->{resolved}")
                    lease_lines.append(f"in_use_lock={self._probe_flock_state(resolved / '.in-use.lock')}")
                except OSError as exc:
                    lease_lines.append(f"current_resolve_error={exc}")
            else:
                lease_lines.append(f"current=absent ({cur_link})")

            logs_dir = outdir / "logs"
            if logs_dir.is_dir():
                for lf in sorted(logs_dir.iterdir()):
                    if lf.is_file():
                        body = lf.read_text(encoding="utf-8", errors="replace")[-600:]
                        log_snippets.append(f"--- {lf.name} ---\n{body}")
        return (
            f"[{label}] Synchronization timeout / premature exit\n"
            f"PROCESS STATUS: {proc_status}\n"
            f"MARKER STATE: {marker_state}\n"
            f"LOCK STATE: {'; '.join(lock_lines) or '<none>'}\n"
            f"LEASE STATE: {'; '.join(lease_lines) or '<none>'}\n"
            f"CAPTURED STDOUT:\n{cap_out}\n"
            f"CAPTURED STDERR:\n{cap_err}\n"
            f"RELEVANT LOGS:\n" + ("\n".join(log_snippets) if log_snippets else "<none>")
        )

    def _wait_for_atomic_marker(
        self,
        label: str,
        proc: subprocess.Popen,
        marker: Path,
        stdout_file: Path,
        stderr_file: Path,
        outdir: Optional[Path],
        timeout: float = 60.0,
    ) -> None:
        t0 = time.monotonic()
        deadline = t0 + timeout
        while time.monotonic() < deadline:
            if marker.is_file():
                # Verify process is still running inside the critical section before returning
                if proc.poll() is not None:
                    self.fail(
                        self._format_sync_timeout_diagnostics(
                            label, proc, stdout_file, stderr_file, marker, outdir, time.monotonic() - t0
                        )
                    )
                return
            if proc.poll() is not None:
                self.fail(
                    self._format_sync_timeout_diagnostics(
                        label, proc, stdout_file, stderr_file, marker, outdir, time.monotonic() - t0
                    )
                )
            time.sleep(0.02)
        self.fail(
            self._format_sync_timeout_diagnostics(
                label, proc, stdout_file, stderr_file, marker, outdir, time.monotonic() - t0
            )
        )

    def test_02_reassembly_lease_held_through_mark_done_and_released_on_failure(self) -> None:
        bins_dir = self._make_bins_dir("bins_f06w_reasm", count=2)
        entered = self._unique_sync_marker("reasm_lease_hold")
        proceed = self.fx.root / f"reasm_proceed_{uuid.uuid4().hex[:8]}"
        self._install_metawrap_stub(
            extra_predict_body=self._atomic_marker_wait_cmd(
                entered,
                "f06w_reasm_lease_hold",
                sleep_seconds=60.0,
                proceed_file=proceed,
            )
        )

        # Part A: Live CLI poll of .in-use.lock vs .checkpoints/07_reassembly.done
        out_cli = self.fx.root / "out_reasm_poll"
        stdout_file = self.fx.root / f"reasm_poll_{uuid.uuid4().hex[:8]}.out"
        stderr_file = self.fx.root / f"reasm_poll_{uuid.uuid4().hex[:8]}.err"
        with stdout_file.open("w", encoding="utf-8") as out_fh, stderr_file.open("w", encoding="utf-8") as err_fh:
            proc = subprocess.Popen(
                ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, outdir=out_cli, reassembly=True),
                stdout=out_fh,
                stderr=err_fh,
                cwd=str(self.fx.root),
                env=self.fx.build_env(),
                start_new_session=True,
            )
            try:
                self._wait_for_atomic_marker(
                    "test_02_07_reassembly_entry",
                    proc,
                    entered,
                    stdout_file,
                    stderr_file,
                    out_cli,
                    timeout=60.0,
                )
                self.assertIsNone(proc.poll(), "07_reassembly exited before lease assertion")

                gen_a = (out_cli / "00_inputs" / "external_bins" / "current").resolve()
                lease_path = gen_a / ".in-use.lock"
                done_path = out_cli / ".checkpoints" / "07_reassembly.done"
                self.assertFalse(done_path.exists())
                self.assertNotEqual(subprocess.run(["flock", "-x", "-n", str(lease_path), "true"]).returncode, 0)

                proceed.write_text("go\n", encoding="utf-8")
                proc.wait(timeout=45)
                err_s = stderr_file.read_text(encoding="utf-8", errors="replace")
                self.assertEqual(proc.returncode, 0, err_s)
                self.assertTrue(done_path.is_file())
                self.assertEqual(subprocess.run(["flock", "-x", "-n", str(lease_path), "true"]).returncode, 0)
            finally:
                if proc.poll() is None:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait(timeout=5)

        # Part B: Exact mark_done boundary instrumentation on production step_07_reassembly
        self._install_metawrap_stub()
        out_inst = self.fx.root / "out_reasm_inst"
        r_inst = self._run_bash_sourced(
            self._frozen_env_preamble(bins_dir, outdir=out_inst, consumer="07_reassembly")
            + f"""
LOGS_DIR="{out_inst}/logs"
mkdir -p "${{LOGS_DIR}}" "${{TMPSCRIPTS_DIR}}" "${{CHECKPOINT_DIR}}"
STAGE_ACTION["07_reassembly"]="run"
STAGE_STATE["07_reassembly"]="pending"
ACTIVE_R1_FILES=("{self.fx.reads_dir}/sample1_R1.fastq.gz")
ACTIVE_R2_FILES=("{self.fx.reads_dir}/sample1_R2.fastq.gz")
ACTIVE_SAMPLE_IDS=("sample1")
PIPELINE_TMPDIR_BASE="${{TMPDIR}}"
PIPELINE_TMPDIR_SOURCE="test"
PIPELINE_TMP_PARENT="${{TMPDIR}}"
PIPELINE_RUN_TMPDIR="${{PIPELINE_TMP_PARENT}}/metanexus_run_inst_$$"
REASSEMBLY_TMPDIR="${{PIPELINE_RUN_TMPDIR}}/reassembly"
PIPELINE_TMP_MARKER="${{PIPELINE_RUN_TMPDIR}}/.pipeline_tmp_owner"
resolve_all_current_identities
STAGE_PRECONDITIONS["07_reassembly"]="$(_format_stage_precondition_snapshot "07_reassembly")"
prepare_external_bins_cache "{bins_dir}" "07_reassembly" || exit 21
live_gen="$(realpath -e -- "${{EXTERNAL_BINS_CURRENT}}")"
_orig_mark_done_def="$(declare -f mark_done)"
eval "${{_orig_mark_done_def/mark_done/_orig_mark_done}}"
mark_done() {{
    local step="$1"
    if [[ "${{step}}" == "07_reassembly" ]]; then
        if flock -x -n "${{live_gen}}/.in-use.lock" true; then
            echo "LEASE_RELEASED_BEFORE_MARK_DONE" >&2
            return 1
        fi
    fi
    _orig_mark_done "$@"
    if [[ "${{step}}" == "07_reassembly" ]]; then
        if [[ ! -f "${{CHECKPOINT_DIR}}/07_reassembly.done" ]]; then
            echo "DONE_NOT_WRITTEN" >&2
            return 1
        fi
        if flock -x -n "${{live_gen}}/.in-use.lock" true; then
            echo "LEASE_RELEASED_INSIDE_MARK_DONE" >&2
            return 1
        fi
    fi
}}
step_07_reassembly || exit 22
flock -x -n "${{live_gen}}/.in-use.lock" true || {{ echo "LEASE_STILL_HELD_AFTER_STEP" >&2; exit 23; }}
echo "INST_OK:${{BINS_FOR_REASSEMBLY}}"
"""
        )
        self.assertEqual(r_inst.returncode, 0, f"Instrumented step_07 failed:\nSTDOUT:\n{r_inst.stdout}\nSTDERR:\n{r_inst.stderr}")
        self.assertIn("INST_OK:", r_inst.stdout)
        self.assertTrue((out_inst / ".checkpoints" / "07_reassembly.done").is_file())

        # Part C: 07_reassembly failure releases lease without checkpoint
        self._install_metawrap_stub(extra_predict_body='echo "[ERROR] synthetic metawrap fail" >&2; exit 27')
        out_fail = self.fx.root / "out_reasm_fail"
        r_fail = self.fx.run_cli(self._base_checkm2_args(bins_dir, outdir=out_fail, reassembly=True))
        self.assertEqual(r_fail.returncode, 27, r_fail.stderr)
        self.assertFalse((out_fail / ".checkpoints" / "07_reassembly.done").exists())
        gen_fail = (out_fail / "00_inputs" / "external_bins" / "current").resolve()
        self.assertEqual(subprocess.run(["flock", "-x", "-n", str(gen_fail / ".in-use.lock"), "true"]).returncode, 0)

    def test_03_pruning_fail_closed_for_all_invalid_or_uncreatable_leases(self) -> None:
        cache_root = self.fx.outdir / "00_inputs" / "external_bins"
        gens_dir = cache_root / "generations"
        current_link = cache_root / "current"
        gen_live = gens_dir / "gen_live"
        (gen_live / "final_bins").mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(gen_live / "final_bins" / "b1.fa")
        (gen_live / ".complete").write_text("ok\n", encoding="utf-8")
        (gen_live / ".in-use.lock").write_text("", encoding="utf-8")
        current_link.symlink_to("generations/gen_live")

        def make_sup(name: str, with_lock: bool = True) -> Path:
            g = gens_dir / name
            (g / "final_bins").mkdir(parents=True, exist_ok=True)
            _create_synthetic_fasta(g / "final_bins" / "b.fa")
            (g / ".complete").write_text("ok\n", encoding="utf-8")
            if with_lock:
                (g / ".in-use.lock").write_text("", encoding="utf-8")
            return g

        # Unwritable directory with missing .in-use.lock (mode 0555)
        gen_ro_missing = make_sup("gen_ro_missing", with_lock=False)
        gen_ro_missing.chmod(0o555)
        self._chmod_restore.append(gen_ro_missing)

        # Symlink .in-use.lock pointing outside cache
        outside_target = self.fx.root / "outside_untouched.txt"
        outside_target.write_text("keep-me\n", encoding="utf-8")
        gen_symlink = make_sup("gen_symlink", with_lock=False)
        (gen_symlink / ".in-use.lock").symlink_to(outside_target)

        # Directory .in-use.lock
        gen_dir_lock = make_sup("gen_dir_lock", with_lock=False)
        (gen_dir_lock / ".in-use.lock").mkdir()

        # FIFO .in-use.lock
        gen_fifo = make_sup("gen_fifo", with_lock=False)
        os.mkfifo(gen_fifo / ".in-use.lock")

        # Unreadable .in-use.lock (mode 0000)
        gen_unreadable = make_sup("gen_unreadable", with_lock=True)
        (gen_unreadable / ".in-use.lock").chmod(0o000)
        self._chmod_restore.append(gen_unreadable / ".in-use.lock")

        # Active shared and exclusive locks
        gen_shared = make_sup("gen_shared", with_lock=True)
        gen_excl = make_sup("gen_excl", with_lock=True)

        # Flock failure simulation via thin shim on one specific generation
        gen_flock_fail = make_sup("gen_flock_fail", with_lock=True)

        # Safe writable candidates (one with missing lock, one with idle lock) MUST be pruned
        gen_missing_writable = make_sup("gen_missing_writable", with_lock=False)
        gen_idle = make_sup("gen_idle", with_lock=True)

        shim_dir = self.fx.root / "flock_shim_bin"
        shim_dir.mkdir(parents=True, exist_ok=True)
        real_flock = shutil.which("flock")
        assert real_flock is not None
        _write_executable(
            shim_dir / "flock",
            f"""#!/usr/bin/env bash
for a in "$@"; do
    if [[ "${{a}}" =~ ^[0-9]+$ ]]; then
        tgt="$(readlink "/proc/$$/fd/${{a}}" 2>/dev/null || true)"
        if [[ "${{tgt}}" == *"gen_flock_fail/.in-use.lock"* ]]; then
            exit 1
        fi
    fi
done
exec "{real_flock}" "$@"
""",
        )

        p_shared = subprocess.Popen(["flock", "-s", str(gen_shared / ".in-use.lock"), "sleep", "20"])
        p_excl = subprocess.Popen(["flock", "-x", str(gen_excl / ".in-use.lock"), "sleep", "20"])
        try:
            time.sleep(0.15)
            r_prune = self._run_bash_sourced(
                f"""
LOGS_DIR="{self.fx.outdir}/logs"
mkdir -p "${{LOGS_DIR}}"
_prune_external_bins_generations "{gens_dir}" "{current_link}" "gen_live"
""",
                path_override=f"{shim_dir}:{os.environ.get('PATH', '/usr/bin:/bin')}",
            )
            self.assertEqual(r_prune.returncode, 0, r_prune.stderr)
        finally:
            p_shared.terminate()
            p_excl.terminate()
            p_shared.wait(timeout=5)
            p_excl.wait(timeout=5)

        for preserved in (
            gen_ro_missing,
            gen_symlink,
            gen_dir_lock,
            gen_fifo,
            gen_unreadable,
            gen_shared,
            gen_excl,
            gen_flock_fail,
            gen_live,
        ):
            self.assertTrue(preserved.exists(), f"Generation {preserved.name} should have been preserved fail-closed")
        self.assertFalse(gen_missing_writable.exists(), "Writable generation missing lock should be safely created+pruned")
        self.assertFalse(gen_idle.exists(), "Idle unused generation should be pruned")
        self.assertEqual(outside_target.read_text(encoding="utf-8"), "keep-me\n")
        self.assertTrue(current_link.is_symlink() and current_link.resolve() == gen_live.resolve())

    def test_04_signals_during_plan_and_prelock_write_nothing(self) -> None:
        bins_dir = self._make_bins_dir("bins_f06w_plan_sig", count=2)

        # Plan mode signals via wrapped python3 intercepting execution_plan.py mid-flight
        real_py = shutil.which("python3")
        assert real_py is not None
        for sig_enum, sig_name, expected_rc in (
            (signal.SIGINT, "SIGINT", 130),
            (signal.SIGTERM, "SIGTERM", 143),
            (signal.SIGHUP, "SIGHUP", 129),
        ):
            entered = self.fx.root / f"plan_entered_{sig_name.lower()}"
            plan_wrap = self.fx.root / f"wrap_plan_{sig_name.lower()}"
            plan_wrap.mkdir(parents=True, exist_ok=True)
            _write_executable(
                plan_wrap / "python3",
                f"""#!/usr/bin/env bash
export PYTHONDONTWRITEBYTECODE=1
if [[ "$*" == *"execution_plan.py"* ]]; then
    touch "{entered}"
    sleep 60
fi
exec "{real_py}" -B "$@"
""",
            )
            plan_out = self.fx.root / f"out_plan_sig_{sig_name.lower()}"
            plan_path = f"{plan_wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
            proc = subprocess.Popen(
                ["bash", str(SCRIPT_PATH), "--plan"] + self._base_checkm2_args(bins_dir, outdir=plan_out),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                cwd=str(self.fx.root),
                env=self.fx.build_env(path_override=plan_path),
                start_new_session=True,
                preexec_fn=lambda: signal.signal(signal.SIGHUP, signal.SIG_DFL),
            )
            try:
                deadline = time.monotonic() + 60.0
                while not entered.exists() and proc.poll() is None and time.monotonic() < deadline:
                    time.sleep(0.02)
                self.assertTrue(entered.exists(), f"{sig_name} plan wrapper never entered")
                os.killpg(proc.pid, sig_enum)
                _, err_s = proc.communicate(timeout=20)
                self.assertEqual(proc.returncode, expected_rc, err_s)
                self.assertIn("[FATAL]", err_s)
                self.assertFalse(plan_out.exists(), f"{sig_name} during --plan created OUTDIR")
            finally:
                if proc.poll() is None:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait(timeout=5)
                if proc.stdout:
                    proc.stdout.close()
                if proc.stderr:
                    proc.stderr.close()

        # Verify read-only mode predicates (PLAN_MODE, IS_PLAN_MODE, DRY_RUN, PRINT_CONFIG, VERSIONS_MODE) + spoofed lock file
        for var_name in ("PLAN_MODE", "IS_PLAN_MODE", "DRY_RUN", "PRINT_CONFIG", "VERSIONS_MODE"):
            ro_out = self.fx.root / f"out_ro_{var_name.lower()}"
            r_ro = self._run_bash_sourced(
                f"""
OUTDIR="{ro_out}"
LOGS_DIR="${{OUTDIR}}/logs"
{var_name}=true
install_pipeline_traps
kill -INT "$$"
"""
            )
            self.assertEqual(r_ro.returncode, 130, r_ro.stderr)
            self.assertIn("[FATAL]", r_ro.stderr)
            self.assertFalse(ro_out.exists(), f"{var_name}=true signal created OUTDIR")

        # Spoofed existing .metanexus-run.lock file without owning FD/PID must not trigger error persistence
        spoof_out = self.fx.root / "out_spoof_lock"
        spoof_out.mkdir(parents=True, exist_ok=True)
        (spoof_out / ".metanexus-run.lock").write_text("", encoding="utf-8")
        r_spoof = self._run_bash_sourced(
            f"""
OUTDIR="{spoof_out}"
LOGS_DIR="${{OUTDIR}}/logs"
DRY_RUN=false
install_pipeline_traps
kill -TERM "$$"
"""
        )
        self.assertEqual(r_spoof.returncode, 143, r_spoof.stderr)
        self.assertIn("[FATAL]", r_spoof.stderr)
        self.assertFalse((spoof_out / "logs").exists())

        # Normal pre-lock preflight signal before _acquire_pipeline_run_lock (OUTDIR absent)
        for sig_enum, sig_name, expected_rc in ((signal.SIGINT, "SIGINT", 130), (signal.SIGTERM, "SIGTERM", 143)):
            pre_entered = self.fx.root / f"prelock_entered_{sig_name.lower()}"
            pre_wrap = self.fx.root / f"wrap_prelock_{sig_name.lower()}"
            pre_wrap.mkdir(parents=True, exist_ok=True)
            _write_executable(
                pre_wrap / "checkm2",
                f"""#!/usr/bin/env bash
if [[ "${{1:-}}" == "--version" ]]; then
    touch "{pre_entered}"
    sleep 60
fi
echo "checkm2 1.0.2"
""",
            )
            pre_out = self.fx.root / f"out_prelock_{sig_name.lower()}"
            pre_path = f"{pre_wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
            proc = subprocess.Popen(
                ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, outdir=pre_out),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                cwd=str(self.fx.root),
                env=self.fx.build_env(path_override=pre_path),
                start_new_session=True,
            )
            try:
                deadline = time.monotonic() + 60.0
                while not pre_entered.exists() and proc.poll() is None and time.monotonic() < deadline:
                    time.sleep(0.02)
                self.assertTrue(pre_entered.exists(), f"Pre-lock preflight wrapper never entered ({sig_name})")
                os.killpg(proc.pid, sig_enum)
                _, err_s = proc.communicate(timeout=20)
                self.assertEqual(proc.returncode, expected_rc, err_s)
                self.assertIn("[FATAL]", err_s)
                self.assertFalse(pre_out.exists(), f"{sig_name} during pre-lock preflight created OUTDIR")
            finally:
                if proc.poll() is None:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait(timeout=5)
                if proc.stdout:
                    proc.stdout.close()
                if proc.stderr:
                    proc.stderr.close()

    def test_05_signals_during_07_reassembly_01_fastp_and_cache_lock_wait(self) -> None:
        bins_dir = self._make_bins_dir("bins_f06w_sig_stages", count=2)

        # 1) SIGINT (direct proc.send_signal) and SIGTERM (os.killpg) during 07_reassembly
        for sig_enum, sig_name, expected_rc, use_pg in (
            (signal.SIGINT, "SIGINT", 130, False),
            (signal.SIGTERM, "SIGTERM", 143, True),
        ):
            entered = self._unique_sync_marker(f"07_reasm_{sig_name.lower()}")
            marker_tag = f"f06w_reasm_{sig_name.lower()}_{uuid.uuid4().hex[:8]}_tag"
            self._install_metawrap_stub(
                extra_predict_body=self._atomic_marker_wait_cmd(
                    entered, marker_tag, sleep_seconds=60.0
                )
            )
            sig_out = self.fx.root / f"out_reasm_sig_{sig_name.lower()}"
            stdout_file = self.fx.root / f"reasm_sig_{sig_name.lower()}_{uuid.uuid4().hex[:8]}.out"
            stderr_file = self.fx.root / f"reasm_sig_{sig_name.lower()}_{uuid.uuid4().hex[:8]}.err"
            with stdout_file.open("w", encoding="utf-8") as out_fh, stderr_file.open("w", encoding="utf-8") as err_fh:
                proc = subprocess.Popen(
                    ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, outdir=sig_out, reassembly=True),
                    stdout=out_fh,
                    stderr=err_fh,
                    cwd=str(self.fx.root),
                    env=self.fx.build_env(),
                    start_new_session=True,
                )
                try:
                    self._wait_for_atomic_marker(
                        f"07_reassembly_{sig_name}",
                        proc,
                        entered,
                        stdout_file,
                        stderr_file,
                        sig_out,
                        timeout=60.0,
                    )
                    self.assertIn("ready pid=", entered.read_text(encoding="utf-8"))
                    self.assertIsNone(proc.poll(), f"07_reassembly process exited before sending {sig_name}")

                    t_sig = time.monotonic()
                    if use_pg:
                        os.killpg(proc.pid, sig_enum)
                    else:
                        proc.send_signal(sig_enum)
                    try:
                        proc.wait(timeout=15)
                    except subprocess.TimeoutExpired:
                        self.fail(
                            self._format_sync_timeout_diagnostics(
                                f"07_reassembly_{sig_name}_post_signal",
                                proc,
                                stdout_file,
                                stderr_file,
                                entered,
                                sig_out,
                                time.monotonic() - t_sig,
                            )
                        )
                    self.assertLess(time.monotonic() - t_sig, 10.0)
                    err_s = stderr_file.read_text(encoding="utf-8", errors="replace")
                    self.assertEqual(proc.returncode, expected_rc, err_s)
                    self.assertIn("[FATAL]", err_s)
                    self.assertFalse((sig_out / ".checkpoints" / "07_reassembly.done").exists())
                    orphan_chk = subprocess.run(["pgrep", "-f", marker_tag], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                    self.assertNotEqual(orphan_chk.returncode, 0, f"Orphan reassembly child still alive for {sig_name}")
                    gen_cur = (sig_out / "00_inputs" / "external_bins" / "current").resolve()
                    self.assertEqual(subprocess.run(["flock", "-x", "-n", str(gen_cur / ".in-use.lock"), "true"]).returncode, 0)
                    self.assertEqual(subprocess.run(["flock", "-x", "-n", str(sig_out / ".metanexus-run.lock"), "true"]).returncode, 0)
                    markers = list((sig_out / "logs").glob(".error_recorded.*"))
                    self.assertTrue(markers, "Expected committed .error_recorded marker")
                    self.assertIn("state=committed", markers[0].read_text(encoding="utf-8"))
                    self.assertNotIn("state=pending", markers[0].read_text(encoding="utf-8"))
                    self.assertTrue((sig_out / "logs" / "errors.tsv").is_file())
                finally:
                    if proc.poll() is None:
                        os.killpg(proc.pid, signal.SIGKILL)
                        proc.wait(timeout=5)

        # 2) SIGINT (os.killpg) and SIGTERM (direct proc.send_signal) during 01_fastp run_cmd_with_tee
        for sig_enum, sig_name, expected_rc, use_pg in (
            (signal.SIGINT, "SIGINT", 130, True),
            (signal.SIGTERM, "SIGTERM", 143, False),
        ):
            entered = self._unique_sync_marker(f"01_fastp_{sig_name.lower()}")
            marker_tag = f"f06w_fastp_{sig_name.lower()}_{uuid.uuid4().hex[:8]}_tag"
            fastp_wrap = self.fx.root / f"wrap_fastp_{sig_name.lower()}"
            fastp_wrap.mkdir(parents=True, exist_ok=True)
            _write_executable(
                fastp_wrap / "fastp",
                f"""#!/usr/bin/env bash
if [[ "${{1:-}}" == "--version" ]]; then echo "fastp 0.23.4"; exit 0; fi
{self._atomic_marker_wait_cmd(entered, marker_tag, sleep_seconds=60.0)}
""",
            )
            fastp_out = self.fx.root / f"out_fastp_sig_{sig_name.lower()}"
            fastp_path = f"{fastp_wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
            stdout_file = self.fx.root / f"fastp_sig_{sig_name.lower()}_{uuid.uuid4().hex[:8]}.out"
            stderr_file = self.fx.root / f"fastp_sig_{sig_name.lower()}_{uuid.uuid4().hex[:8]}.err"
            with stdout_file.open("w", encoding="utf-8") as out_fh, stderr_file.open("w", encoding="utf-8") as err_fh:
                proc = subprocess.Popen(
                    [
                        "bash", str(SCRIPT_PATH), "--engine", "mamba",
                        "--reads-dir", str(self.fx.reads_dir), "-o", str(fastp_out),
                        "--tmpdir", str(self.fx.tmpdir),
                        "--no-kraken2", "--no-megahit", "--no-mapping", "--no-binning",
                        "--no-reassembly", "--no-checkm2", "--no-mag-filtering",
                        "--no-gtdbtk", "--no-coverm", "--no-summary",
                    ],
                    stdout=out_fh,
                    stderr=err_fh,
                    cwd=str(self.fx.root),
                    env=self.fx.build_env(path_override=fastp_path),
                    start_new_session=True,
                )
                try:
                    self._wait_for_atomic_marker(
                        f"01_fastp_{sig_name}",
                        proc,
                        entered,
                        stdout_file,
                        stderr_file,
                        fastp_out,
                        timeout=60.0,
                    )
                    self.assertIn("ready pid=", entered.read_text(encoding="utf-8"))
                    self.assertIsNone(proc.poll(), f"01_fastp process exited before sending {sig_name}")

                    t_sig = time.monotonic()
                    if use_pg:
                        os.killpg(proc.pid, sig_enum)
                    else:
                        proc.send_signal(sig_enum)
                    try:
                        proc.wait(timeout=15)
                    except subprocess.TimeoutExpired:
                        self.fail(
                            self._format_sync_timeout_diagnostics(
                                f"01_fastp_{sig_name}_post_signal",
                                proc,
                                stdout_file,
                                stderr_file,
                                entered,
                                fastp_out,
                                time.monotonic() - t_sig,
                            )
                        )
                    self.assertLess(time.monotonic() - t_sig, 10.0)
                    err_s = stderr_file.read_text(encoding="utf-8", errors="replace")
                    self.assertEqual(proc.returncode, expected_rc, err_s)
                    self.assertIn("[FATAL]", err_s)
                    self.assertFalse((fastp_out / ".checkpoints" / "01_fastp.done").exists())
                    orphan_chk = subprocess.run(["pgrep", "-f", marker_tag], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                    self.assertNotEqual(orphan_chk.returncode, 0, f"Orphan fastp child still alive for {sig_name}")
                    self.assertEqual(subprocess.run(["flock", "-x", "-n", str(fastp_out / ".metanexus-run.lock"), "true"]).returncode, 0)
                    markers = list((fastp_out / "logs").glob(".error_recorded.*"))
                    self.assertTrue(markers)
                    self.assertIn("state=committed", markers[0].read_text(encoding="utf-8"))
                    self.assertNotIn("state=pending", markers[0].read_text(encoding="utf-8"))
                finally:
                    if proc.poll() is None:
                        os.killpg(proc.pid, signal.SIGKILL)
                        proc.wait(timeout=5)

        # 3) SIGTERM during standalone _prune_external_bins_generations waiting on .cache.lock
        prune_out = self.fx.root / "out_prune_wait_sig"
        croot = prune_out / "00_inputs" / "external_bins"
        gdir = croot / "generations"
        (gdir / "gen_keep" / "final_bins").mkdir(parents=True, exist_ok=True)
        _create_synthetic_fasta(gdir / "gen_keep" / "final_bins" / "b1.fa")
        (gdir / "gen_keep" / ".complete").write_text("ok\n", encoding="utf-8")
        cur_link = croot / "current"
        cur_link.symlink_to("generations/gen_keep")
        lock_file = croot / ".cache.lock"

        holder_marker = self._unique_sync_marker("cache_lock_holder")
        holder_out = self.fx.root / f"holder_{uuid.uuid4().hex[:8]}.out"
        holder_err = self.fx.root / f"holder_{uuid.uuid4().hex[:8]}.err"
        holder_wait_cmd = self._atomic_marker_wait_cmd(
            holder_marker, f"f06w_holder_{uuid.uuid4().hex[:8]}", sleep_seconds=60.0
        )
        with holder_out.open("w", encoding="utf-8") as h_out_fh, holder_err.open("w", encoding="utf-8") as h_err_fh:
            holder = subprocess.Popen(
                ["bash", "-c", f'exec {{fd}}>>"{lock_file}"; flock -x "$fd"; {holder_wait_cmd}'],
                stdout=h_out_fh,
                stderr=h_err_fh,
                start_new_session=True,
            )
            try:
                self._wait_for_atomic_marker(
                    "cache_lock_holder",
                    holder,
                    holder_marker,
                    holder_out,
                    holder_err,
                    prune_out,
                    timeout=15.0,
                )
                self.assertNotEqual(
                    subprocess.run(["flock", "-x", "-n", str(lock_file), "true"]).returncode,
                    0,
                    "Expected holder to hold .cache.lock before starting pruner",
                )

                pruner_entered = self._unique_sync_marker("prune_wait_entered")
                pruner_tmp = Path(f"{pruner_entered}.tmp")
                prune_code = f"""
source "{SCRIPT_PATH}"
OUTDIR="{prune_out}"
LOGS_DIR="${{OUTDIR}}/logs"
EXTERNAL_BINS_CACHE_LOCK_TIMEOUT=30
install_pipeline_traps
python3 -B -c "import os, sys; fh=open(sys.argv[2],'w'); fh.write(f'ready pid={{os.getpid()}}\\n'); fh.flush(); os.fsync(fh.fileno()); fh.close(); os.replace(sys.argv[2], sys.argv[1])" "{pruner_entered}" "{pruner_tmp}"
_prune_external_bins_generations "{gdir}" "{cur_link}" "gen_keep"
"""
                pruner_out = self.fx.root / f"pruner_{uuid.uuid4().hex[:8]}.out"
                pruner_err = self.fx.root / f"pruner_{uuid.uuid4().hex[:8]}.err"
                with pruner_out.open("w", encoding="utf-8") as p_out_fh, pruner_err.open("w", encoding="utf-8") as p_err_fh:
                    pruner = subprocess.Popen(
                        ["bash", "-c", prune_code],
                        stdout=p_out_fh,
                        stderr=p_err_fh,
                        cwd=str(self.fx.root),
                        env=self.fx.build_env(),
                        start_new_session=True,
                    )
                    try:
                        self._wait_for_atomic_marker(
                            "pruner_pre_lock_entry",
                            pruner,
                            pruner_entered,
                            pruner_out,
                            pruner_err,
                            prune_out,
                            timeout=20.0,
                        )
                        flock_child_pid: Optional[str] = None
                        t_wait = time.monotonic()
                        deadline = t_wait + 20.0
                        while time.monotonic() < deadline and pruner.poll() is None:
                            chk = subprocess.run(
                                ["pgrep", "-P", str(pruner.pid), "flock"],
                                stdout=subprocess.PIPE,
                                stderr=subprocess.DEVNULL,
                                text=True,
                            )
                            if chk.returncode == 0 and chk.stdout.strip():
                                flock_child_pid = chk.stdout.strip().splitlines()[0]
                                break
                            time.sleep(0.02)
                        if flock_child_pid is None or pruner.poll() is not None:
                            self.fail(
                                self._format_sync_timeout_diagnostics(
                                    "pruner_flock_child_wait",
                                    pruner,
                                    pruner_out,
                                    pruner_err,
                                    pruner_entered,
                                    prune_out,
                                    time.monotonic() - t_wait,
                                )
                            )
                        self.assertIsNone(pruner.poll(), "Pruner exited before sending SIGTERM")
                        t_sig = time.monotonic()
                        pruner.send_signal(signal.SIGTERM)
                        try:
                            pruner.wait(timeout=15)
                        except subprocess.TimeoutExpired:
                            self.fail(
                                self._format_sync_timeout_diagnostics(
                                    "pruner_post_sigterm",
                                    pruner,
                                    pruner_out,
                                    pruner_err,
                                    pruner_entered,
                                    prune_out,
                                    time.monotonic() - t_sig,
                                )
                            )
                        self.assertLess(time.monotonic() - t_sig, 8.0)
                        p_err = pruner_err.read_text(encoding="utf-8", errors="replace")
                        self.assertEqual(pruner.returncode, 143, p_err)
                        self.assertIn("[FATAL]", p_err)
                        # Confirm child flock was reaped and is not alive
                        alive_chk = subprocess.run(["pgrep", "-P", str(pruner.pid), "flock"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                        self.assertNotEqual(alive_chk.returncode, 0)
                    finally:
                        if pruner.poll() is None:
                            os.killpg(pruner.pid, signal.SIGKILL)
                            pruner.wait(timeout=5)
            finally:
                if holder.poll() is None:
                    os.killpg(holder.pid, signal.SIGTERM)
                    holder.wait(timeout=5)
        self.assertEqual(subprocess.run(["flock", "-x", "-n", str(lock_file), "true"]).returncode, 0)

    def test_06_error_record_coherence_pending_recovery_and_no_premature_recorded(self) -> None:
        # Subtest A: Failed commit must roll back pending marker and must NOT set ERROR_ALREADY_RECORDED=1
        fail_out = self.fx.root / "out_commit_fail"
        fail_out.mkdir(parents=True, exist_ok=True)
        helper_wrap = self.fx.root / "err_helper_fail_commit.py"
        real_helper = REPO_ROOT / "scripts" / "write_error_record.py"
        helper_wrap.write_text(
            f"""#!/usr/bin/env python3
import runpy, sys
if len(sys.argv) > 1 and sys.argv[1] == "commit":
    sys.exit(9)
sys.argv[0] = {str(real_helper)!r}
runpy.run_path({str(real_helper)!r}, run_name="__main__")
""",
            encoding="utf-8",
        )
        r_cfail = self._run_bash_sourced(
            f"""
OUTDIR="{fail_out}"
LOGS_DIR="${{OUTDIR}}/logs"
mkdir -p "${{LOGS_DIR}}"
RUN_ID="test_f06w_commit_fail"
WRITE_ERROR_RECORD="{helper_wrap}"
_acquire_pipeline_run_lock "{fail_out}" || exit 40
_commit_or_rollback_error_record "08_checkm2" "CheckM2" "run" 1 "none" "f.sh" 10 "f.sh" 10 "fn" "cmd" "unknown" "host" "failed" "msg" "failure"
echo "AFTER_ERR_FLAG=${{ERROR_ALREADY_RECORDED}}"
_release_pipeline_run_lock
"""
        )
        self.assertEqual(r_cfail.returncode, 0, r_cfail.stderr)
        self.assertIn("AFTER_ERR_FLAG=0", r_cfail.stdout)
        self.assertIn("[FATAL]", r_cfail.stderr)
        self.assertEqual(list((fail_out / "logs").glob(".error_recorded.*")), [])

        # Subtest B: Signal arriving after reserve (pending) while in pipeline_error_handler completes coherently
        int_out = self.fx.root / "out_err_then_term"
        int_out.mkdir(parents=True, exist_ok=True)
        r_int = self._run_bash_sourced(
            f"""
OUTDIR="{int_out}"
LOGS_DIR="${{OUTDIR}}/logs"
mkdir -p "${{LOGS_DIR}}"
RUN_ID="test_f06w_err_then_term"
install_pipeline_traps
_acquire_pipeline_run_lock "{int_out}" || exit 41
_injected_sig=0
record_pipeline_termination_state() {{
    # Reserve has now created .error_recorded.<RUN_ID> in pending state; inject SIGTERM mid-flight
    if (( _injected_sig == 0 )); then
        _injected_sig=1
        kill -TERM "$$"
    fi
    return 0
}}
CURRENT_STAGE="01_fastp"
CURRENT_STAGE_ACTION="run"
false
"""
        )
        self.assertEqual(r_int.returncode, 143, r_int.stderr)
        self.assertIn("[FATAL]", r_int.stderr)
        marker_file = int_out / "logs" / ".error_recorded.test_f06w_err_then_term"
        self.assertTrue(marker_file.is_file(), "Pending error record was dropped instead of completed")
        marker_txt = marker_file.read_text(encoding="utf-8")
        self.assertIn("state=committed", marker_txt)
        self.assertNotIn("state=pending", marker_txt)
        self.assertTrue((int_out / "logs" / "errors.tsv").is_file())
        self.assertTrue((int_out / "logs" / "last_error.json").is_file())
        self.assertEqual(subprocess.run(["flock", "-x", "-n", str(int_out / ".metanexus-run.lock"), "true"]).returncode, 0)

        # Subtest C: Non-regression of same-OUTDIR lock exclusion & different-OUTDIR independence
        bins_dir = self._make_bins_dir("bins_f06w_excl", count=2)
        held_out = self.fx.root / "out_excl_same"
        held_out.mkdir(parents=True, exist_ok=True)
        holder = subprocess.Popen(["flock", "-x", str(held_out / ".metanexus-run.lock"), "sleep", "10"])
        try:
            time.sleep(0.15)
            r_rej = self.fx.run_cli(self._base_checkm2_args(bins_dir, outdir=held_out))
            self.assertEqual(r_rej.returncode, 1)
            self.assertIn("Contention on output directory", r_rej.stderr)
        finally:
            holder.terminate()
            holder.wait(timeout=5)
        indep_out = self.fx.root / "out_excl_indep"
        r_ind = self.fx.run_cli(self._base_checkm2_args(bins_dir, outdir=indep_out))
        self.assertEqual(r_ind.returncode, 0, r_ind.stderr)


class TestF09BR1Regressions(unittest.TestCase):
    """F-09B-R1 focused regression tests: F09BR1-PYC-01..02 and F09BR1-F06-01..03 (/tmp fixtures only)."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(dir="/tmp", prefix="metanexus_f09br1_f06_")
        self.tmp_root = Path(self._tmp.name)
        self.fx = StubPipelineFixture(self.tmp_root / "fx")
        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        flock_bin = shutil.which("flock")
        for lock in self.tmp_root.glob("**/*.lock"):
            if flock_bin and lock.exists():
                probe = subprocess.run([flock_bin, "-n", str(lock), "true"])
                self.assertEqual(probe.returncode, 0, f"Fixture lock {lock} remains held before teardown")
        self._tmp.cleanup()

    def _make_bins_dir(self, name: str, count: int = 2) -> Path:
        bins_dir = self.fx.root / name
        bins_dir.mkdir(parents=True, exist_ok=True)
        for idx in range(1, count + 1):
            _create_synthetic_fasta(bins_dir / f"bin_{idx}.fa", header=f"{name}_{idx}", seq="ACGT" * (10 + idx))
        return bins_dir

    def _base_checkm2_args(self, bins_dir: Path, outdir: Path) -> List[str]:
        return [
            "--engine",
            "mamba",
            "--reads-dir",
            str(self.fx.reads_dir),
            "-a",
            str(self.assembly_fa),
            "--outdir",
            str(outdir),
            "--threads",
            "2",
            "--memory",
            "4",
            "--tmpdir",
            str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir",
            str(bins_dir),
            "--checkm2-db",
            str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

    def _wait_for_marker(
        self,
        marker: Path,
        proc: subprocess.Popen[str],
        label: str,
        watchdog_s: float = 60.0,
        poll_s: float = 0.05,
    ) -> None:
        deadline = time.monotonic() + watchdog_s
        while not marker.exists():
            if proc.poll() is not None:
                err_s = proc.stderr.read() if proc.stderr else ""
                self.fail(f"Process {proc.pid} exited prematurely (rc={proc.returncode}) waiting for {label}:\n{err_s}")
            if time.monotonic() >= deadline:
                self.fail(f"Deadlock watchdog ({watchdog_s}s) expired waiting for {label}")
            time.sleep(poll_s)

    @staticmethod
    def _live_pids_in_pgid(pgid: int) -> List[int]:
        live: List[int] = []
        for entry in os.listdir("/proc"):
            if not entry.isdigit():
                continue
            try:
                stat_txt = Path(f"/proc/{entry}/stat").read_text(encoding="utf-8")
                rparen = stat_txt.rfind(")")
                if rparen < 0:
                    continue
                fields = stat_txt[rparen + 2 :].split()
                state = fields[0]
                pgrp = int(fields[2])
                if pgrp == pgid and state != "Z":
                    live.append(int(entry))
            except OSError:
                continue
        return live

    @classmethod
    def _terminate_process_group(
        cls,
        proc: subprocess.Popen[str],
        release_marker: Optional[Path] = None,
        lock_file: Optional[Path] = None,
    ) -> None:
        pgid = proc.pid
        if release_marker is not None and not release_marker.exists() and release_marker.parent.exists():
            try:
                release_marker.write_text("release\n", encoding="utf-8")
            except OSError:
                pass
        if proc.poll() is None:
            try:
                os.killpg(pgid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                proc.wait(timeout=5.0)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(pgid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                proc.wait(timeout=5.0)
        else:
            proc.wait(timeout=5.0)
        pg_deadline = time.monotonic() + 2.0
        while time.monotonic() < pg_deadline:
            if not cls._live_pids_in_pgid(pgid):
                break
            time.sleep(0.02)
        else:
            try:
                os.killpg(pgid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        if proc.stdout is not None:
            proc.stdout.close()
        if proc.stderr is not None:
            proc.stderr.close()
        if lock_file is not None and lock_file.exists():
            flock_bin = shutil.which("flock")
            if flock_bin:
                probe = subprocess.run([flock_bin, "-n", str(lock_file), "true"])
                if probe.returncode != 0:
                    raise RuntimeError(f"Lock file {lock_file} remains held after teardown")

    @staticmethod
    def _bytecode_snapshot() -> Dict[str, Dict[str, object]]:
        snap: Dict[str, Dict[str, object]] = {}
        for p in sorted(REPO_ROOT.rglob("*")):
            if ".git" in p.parts:
                continue
            if p.name == "__pycache__" or p.suffix in {".pyc", ".pyo"}:
                st = p.lstat()
                snap[str(p.relative_to(REPO_ROOT))] = {
                    "is_dir": p.is_dir(),
                    "size": st.st_size,
                    "mtime_ns": st.st_mtime_ns,
                    "sha256": hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None,
                }
        return snap

    def test_f09br1_pyc_01_no_repository_subprocess_launches_python_without_protection(self) -> None:
        """F09BR1-PYC-01: No repository subprocess launches Python without -B and PYTHONDONTWRITEBYTECODE=1."""
        import ast

        copy_dir = self.tmp_root / "repo_audit_copy"
        copy_dir.mkdir(parents=True, exist_ok=True)
        makefile_copy = copy_dir / "Makefile"
        shutil.copy2(REPO_ROOT / "Makefile", makefile_copy)
        mk_text = makefile_copy.read_text(encoding="utf-8")
        self.assertIn("export PYTHONDONTWRITEBYTECODE := 1", mk_text)
        for line_no, raw_line in enumerate(mk_text.splitlines(), 1):
            stripped = raw_line.strip()
            if stripped.startswith("#"):
                continue
            if "-m unittest" in stripped or "GET_QUAY_TAG =" in stripped or "lint-python:" in stripped:
                if "unittest" in stripped or "GET_QUAY_TAG =" in stripped:
                    self.assertIn("-B", stripped, f"Makefile:{line_no} missing -B: {stripped}")
                    self.assertIn("PYTHONDONTWRITEBYTECODE=1", stripped, f"Makefile:{line_no} missing PYTHONDONTWRITEBYTECODE=1")

        sh_copy = copy_dir / "run_metagenomics_pipeline.sh"
        shutil.copy2(SCRIPT_PATH, sh_copy)
        sh_text = sh_copy.read_text(encoding="utf-8")
        self.assertIn("export PYTHONDONTWRITEBYTECODE=1", sh_text.splitlines()[:40])
        repo_script_vars = (
            '${PIPELINE_SCRIPTS_DIR}/resolve_config.py',
            '${PIPELINE_SCRIPTS_DIR}/inspect_versions.py',
            '${PIPELINE_SCRIPTS_DIR}/execution_plan.py',
            '${OUTPUT_PUBLICATION_SCRIPT}',
            '${WRITE_DISK_SPACE_REPORT}',
            '${BENCHMARK_WRITER}',
            '${b_writer}',
            '${WRITE_ERROR_RECORD}',
            '${SUMMARY_GENERATOR}',
            '${_rei_helper}',
            '${_rei_decoder}',
        )
        for line_no, raw_line in enumerate(sh_text.splitlines(), 1):
            stripped = raw_line.strip()
            if stripped.startswith("#") or "python3" not in stripped:
                continue
            if any(v in stripped for v in repo_script_vars):
                self.assertIn("python3 -B", stripped, f"run_metagenomics_pipeline.sh:{line_no} missing -B: {stripped}")

        documented_cat_c = {"tests/unit/test_inspect_versions_unit.py"}
        for rel_p in sorted(p.relative_to(REPO_ROOT) for p in (REPO_ROOT / "tests").rglob("*.py")):
            rel_str = str(rel_p)
            dst = copy_dir / rel_str
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(REPO_ROOT / rel_p, dst)
            tree = ast.parse(dst.read_text(encoding="utf-8"), filename=str(dst))
            for node in ast.walk(tree):
                if (
                    isinstance(node, ast.List)
                    and node.elts
                    and isinstance(node.elts[0], ast.Attribute)
                    and node.elts[0].attr == "executable"
                    and isinstance(node.elts[0].value, ast.Name)
                    and node.elts[0].value.id == "sys"
                ):
                    if rel_str in documented_cat_c:
                        continue
                    self.assertGreaterEqual(len(node.elts), 2, f"{rel_str}:{node.lineno} bare [sys.executable]")
                    second = node.elts[1]
                    self.assertTrue(
                        isinstance(second, ast.Constant) and second.value == "-B",
                        f"{rel_str}:{node.lineno} missing '-B' after sys.executable",
                    )

    def test_f09br1_pyc_02_no_repository_bytecode_changes_after_execution(self) -> None:
        """F09BR1-PYC-02: No repository bytecode changes after execution even without ambient PYTHONDONTWRITEBYTECODE."""
        before = self._bytecode_snapshot()
        bins_dir = self._make_bins_dir("bins_pyc02")
        out_dir = self.tmp_root / "out_pyc02"
        env = self.fx.build_env()
        env.pop("PYTHONDONTWRITEBYTECODE", None)
        self.assertNotIn("PYTHONDONTWRITEBYTECODE", env)

        r_plan = subprocess.run(
            ["bash", str(SCRIPT_PATH), "--plan", "--plan-format", "json"] + self._base_checkm2_args(bins_dir, out_dir),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=env,
        )
        self.assertEqual(r_plan.returncode, 0, r_plan.stderr)

        r_exec = subprocess.run(
            ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, out_dir),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=env,
        )
        self.assertEqual(r_exec.returncode, 0, r_exec.stderr)

        after = self._bytecode_snapshot()
        self.assertEqual(set(before.keys()), set(after.keys()), "Bytecode files added or removed")
        for rel_k, b_meta in before.items():
            a_meta = after[rel_k]
            self.assertEqual(b_meta["sha256"], a_meta["sha256"], f"Bytecode hash mutated for {rel_k}")
            self.assertEqual(b_meta["mtime_ns"], a_meta["mtime_ns"], f"Bytecode mtime_ns mutated for {rel_k}")

    def test_f09br1_f06_01_original_failure_reproducer(self) -> None:
        """F09BR1-F06-01: Reproduces slow stage entry (TestF06V.test_03) and slow pre-lock preflight (TestF06W.test_04)."""
        bins_dir = self._make_bins_dir("bins_f06_01")

        # Sub-case A: Slow stage entry before checkm2 predict touches entered marker + cleanup verification
        iter_out = self.tmp_root / "out_repro_stagger_0"
        entered = self.tmp_root / "repro_stagger_entered"
        release = self.tmp_root / "repro_stagger_release"
        completed = self.tmp_root / "repro_stagger_completed"
        wrap_dir = self.tmp_root / "wrap_repro_stagger"
        wrap_dir.mkdir(parents=True, exist_ok=True)
        _write_executable(
            wrap_dir / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "predict" ]]; then
    sleep 0.2
    : > "{entered}"
    while [[ ! -f "{release}" ]]; do
        sleep 0.05
    done
    : > "{completed}"
fi
exec "{self.fx.stub_bin / 'checkm2'}" "$@"
""",
        )
        p1_path = f"{wrap_dir}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        p1 = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, iter_out),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(path_override=p1_path),
            start_new_session=True,
        )
        try:
            self._wait_for_marker(entered, p1, "P1 stage entry", watchdog_s=60.0)
            r2 = self.fx.run_cli(self._base_checkm2_args(bins_dir, iter_out))
            self.assertEqual(r2.returncode, 1, r2.stderr)
            self.assertIn("currently owns", r2.stderr)

            t_rel = time.monotonic()
            release.write_text("go\n", encoding="utf-8")
            self._wait_for_marker(completed, p1, "P1 stage completed", watchdog_s=60.0)

            p1_deadline = time.monotonic() + 60.0
            while p1.poll() is None:
                if time.monotonic() >= p1_deadline:
                    self.fail(f"Deadlock watchdog (60s) expired waiting for p1 {p1.pid} termination after release")
                time.sleep(0.05)
            elapsed_p1 = time.monotonic() - t_rel
            self.assertGreaterEqual(elapsed_p1, 0.0)

            p1_out = p1.stdout.read() if p1.stdout else ""
            p1_err = p1.stderr.read() if p1.stderr else ""
            self.assertEqual(p1.returncode, 0, f"P1 failed:\n{p1_out}\n{p1_err}")
            self.assertFalse((iter_out / "logs" / "last_error.json").exists())
        finally:
            self._terminate_process_group(p1, release_marker=release)

        # Sub-case B: Slow pre-lock preflight before checkm2 --version touches pre_entered marker
        pre_entered = self.tmp_root / "repro_prelock_entered"
        pre_sig_ready = self.tmp_root / "repro_prelock_sig_ready"
        pre_term_started = self.tmp_root / "repro_prelock_term_started"
        pre_term_completed = self.tmp_root / "repro_prelock_term_completed"
        pre_wrap = self.tmp_root / "wrap_repro_prelock"
        pre_wrap.mkdir(parents=True, exist_ok=True)
        _write_executable(
            pre_wrap / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then
    sleep 0.2
    : > "{pre_entered}"
    : > "{pre_sig_ready}"
    trap ': > "{pre_term_started}"; : > "{pre_term_completed}"; exit 130' INT TERM
    while true; do
        sleep 0.05
    done
fi
echo "checkm2 1.0.2"
""",
        )
        pre_out = self.tmp_root / "out_repro_prelock_sigint"
        pre_path = f"{pre_wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        proc = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, pre_out),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(path_override=pre_path),
            start_new_session=True,
        )
        try:
            self._wait_for_marker(pre_entered, proc, "Pre-lock preflight entered", watchdog_s=60.0)
            self._wait_for_marker(pre_sig_ready, proc, "Pre-lock preflight signal-ready", watchdog_s=60.0)

            t_sig = time.monotonic()
            os.killpg(proc.pid, signal.SIGINT)

            term_deadline = time.monotonic() + 60.0
            while proc.poll() is None:
                if time.monotonic() >= term_deadline:
                    self.fail(f"Deadlock watchdog (60s) expired waiting for proc {proc.pid} termination after SIGINT")
                time.sleep(0.05)
            elapsed_term = time.monotonic() - t_sig
            self.assertGreaterEqual(elapsed_term, 0.0)

            self._wait_for_marker(pre_term_started, proc, "Pre-lock termination started", watchdog_s=5.0)
            self._wait_for_marker(pre_term_completed, proc, "Pre-lock termination completed", watchdog_s=5.0)

            p_out = proc.stdout.read() if proc.stdout else ""
            err_s = proc.stderr.read() if proc.stderr else ""
            self.assertEqual(proc.returncode, 130, err_s)
            self.assertIn("[FATAL]", err_s)
            self.assertFalse(pre_out.exists())
        finally:
            self._terminate_process_group(proc)

    def test_f09br1_f06_02_contention_scenario_reproducer(self) -> None:
        """F09BR1-F06-02: Contention scenario involving ambient OUTDIR=metagenomics_out_test and concurrent lock holder."""
        contended_outdir = self.tmp_root / "metagenomics_out_test"
        contended_outdir.mkdir(parents=True, exist_ok=True)
        contended_lock = contended_outdir / ".metanexus-run.lock"
        bins_dir = self._make_bins_dir("bins_f06_02")

        holder = subprocess.Popen(
            ["flock", "-x", str(contended_lock), "sleep", "30"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            env=self.fx.build_env(),
            start_new_session=True,
        )
        old_outdir = os.environ.get("OUTDIR")
        try:
            time.sleep(0.1)
            os.environ["OUTDIR"] = str(contended_outdir)
            built_env = self.fx.build_env()
            self.assertNotIn("OUTDIR", built_env, "StubPipelineFixture.build_env must strip ambient OUTDIR")

            r_sub = _run_bash_subprocess(
                f'source "{SCRIPT_PATH}" >/dev/null 2>&1 || true\n'
                f'st="" meth="" fp="" cnt="" rsn="" diag="" msg=""\n'
                f'discover_external_bins "{bins_dir}" st meth fp cnt rsn diag msg\n'
                f'printf "ST=%s|OUTDIR=%s\\n" "$st" "$OUTDIR"\n'
            )
            self.assertEqual(r_sub.returncode, 0, r_sub.stderr)
            self.assertIn("ST=resolved|", r_sub.stdout)
            self.assertNotIn(str(contended_outdir), r_sub.stdout)
            self.assertFalse((contended_outdir / "logs").exists())
            self.assertFalse((REPO_ROOT / "metagenomics_out_test").exists())
            self.assertFalse((self.tmp_root / "metagenomics_out").exists())
        finally:
            if old_outdir is None:
                os.environ.pop("OUTDIR", None)
            else:
                os.environ["OUTDIR"] = old_outdir
            self._terminate_process_group(holder, lock_file=contended_lock)

    def test_f09br1_f06_03_verified_fixed_scenario(self) -> None:
        """F09BR1-F06-03: Verified fixed scenario across same-OUTDIR exclusion, independent OUTDIRs, and clean teardown."""
        bins_dir = self._make_bins_dir("bins_f06_03")
        out_same = self.tmp_root / "out_fixed_same"
        out_indep = self.tmp_root / "out_fixed_indep"
        entered = self.tmp_root / "fixed_entered"
        release = self.tmp_root / "fixed_release"
        completed = self.tmp_root / "fixed_completed"
        wrap_dir = self.tmp_root / "wrap_fixed"
        wrap_dir.mkdir(parents=True, exist_ok=True)
        _write_executable(
            wrap_dir / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "predict" && "$*" == *"{out_same}"* ]]; then
    : > "{entered}"
    while [[ ! -f "{release}" ]]; do
        sleep 0.05
    done
    : > "{completed}"
fi
exec "{self.fx.stub_bin / 'checkm2'}" "$@"
""",
        )
        p_path = f"{wrap_dir}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        owner = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, out_same),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(path_override=p_path),
            start_new_session=True,
        )
        try:
            self._wait_for_marker(entered, owner, "Owner stage entry", watchdog_s=60.0)

            contender = self.fx.run_cli(self._base_checkm2_args(bins_dir, out_same))
            self.assertEqual(contender.returncode, 1)
            self.assertIn("currently owns", contender.stderr)

            indep = self.fx.run_cli(self._base_checkm2_args(bins_dir, out_indep))
            self.assertEqual(indep.returncode, 0, indep.stderr)
            self.assertTrue((out_indep / ".checkpoints" / "08_checkm2.done").is_file())

            t_rel = time.monotonic()
            release.write_text("go\n", encoding="utf-8")
            self._wait_for_marker(completed, owner, "Owner stage completed", watchdog_s=60.0)

            owner_deadline = time.monotonic() + 60.0
            while owner.poll() is None:
                if time.monotonic() >= owner_deadline:
                    self.fail(f"Deadlock watchdog (60s) expired waiting for owner {owner.pid} completion")
                time.sleep(0.05)
            elapsed_owner = time.monotonic() - t_rel
            self.assertGreaterEqual(elapsed_owner, 0.0)

            o_out = owner.stdout.read() if owner.stdout else ""
            o_err = owner.stderr.read() if owner.stderr else ""
            self.assertEqual(owner.returncode, 0, f"Owner failed:\n{o_out}\n{o_err}")
            self.assertTrue((out_same / ".checkpoints" / "08_checkm2.done").is_file())
            self.assertEqual(
                subprocess.run(["flock", "-n", str(out_same / ".metanexus-run.lock"), "true"], env=self.fx.build_env()).returncode,
                0,
            )
        finally:
            self._terminate_process_group(owner, release_marker=release)


class TestF09CR3LegacyF06ReproducerStability(unittest.TestCase):
    """F-09C-R3 focused regression tests: F09CR3-01..06 (/tmp fixtures only)."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(dir="/tmp", prefix="metanexus_f09cr3_repro_")
        self.tmp_root = Path(self._tmp.name)
        self.fx = StubPipelineFixture(self.tmp_root / "fx")
        self.assembly_fa = self.fx.root / "assembly.fa"
        _create_synthetic_fasta(self.assembly_fa, header="contig1")

    def tearDown(self) -> None:
        flock_bin = shutil.which("flock")
        for lock in self.tmp_root.glob("**/*.lock"):
            if flock_bin and lock.exists():
                probe = subprocess.run([flock_bin, "-n", str(lock), "true"])
                self.assertEqual(probe.returncode, 0, f"Fixture lock {lock} remains held before teardown")
        self._tmp.cleanup()

    def _make_bins_dir(self, name: str, count: int = 2) -> Path:
        bins_dir = self.fx.root / name
        bins_dir.mkdir(parents=True, exist_ok=True)
        for idx in range(1, count + 1):
            _create_synthetic_fasta(bins_dir / f"bin_{idx}.fa", header=f"{name}_{idx}", seq="ACGT" * (10 + idx))
        return bins_dir

    def _base_checkm2_args(self, bins_dir: Path, outdir: Path) -> List[str]:
        return [
            "--engine",
            "mamba",
            "--reads-dir",
            str(self.fx.reads_dir),
            "-a",
            str(self.assembly_fa),
            "--outdir",
            str(outdir),
            "--threads",
            "2",
            "--memory",
            "4",
            "--tmpdir",
            str(self.fx.tmpdir),
            "--no-binning",
            "--bins-dir",
            str(bins_dir),
            "--checkm2-db",
            str(self.fx.checkm2_db),
            "--no-reassembly",
        ] + INACTIVE_STAGE_FLAGS

    def _wait_for_marker(
        self,
        marker: Path,
        proc: subprocess.Popen[str],
        label: str,
        watchdog_s: float = 60.0,
        poll_s: float = 0.05,
    ) -> None:
        deadline = time.monotonic() + watchdog_s
        while not marker.exists():
            if proc.poll() is not None:
                err_s = proc.stderr.read() if proc.stderr else ""
                self.fail(f"Process {proc.pid} exited prematurely (rc={proc.returncode}) waiting for {label}:\n{err_s}")
            if time.monotonic() >= deadline:
                self.fail(f"Deadlock watchdog ({watchdog_s}s) expired waiting for {label}")
            time.sleep(poll_s)

    @staticmethod
    def _live_pids_in_pgid(pgid: int) -> List[int]:
        live: List[int] = []
        for entry in os.listdir("/proc"):
            if not entry.isdigit():
                continue
            try:
                stat_txt = Path(f"/proc/{entry}/stat").read_text(encoding="utf-8")
                rparen = stat_txt.rfind(")")
                if rparen < 0:
                    continue
                fields = stat_txt[rparen + 2 :].split()
                state = fields[0]
                pgrp = int(fields[2])
                if pgrp == pgid and state != "Z":
                    live.append(int(entry))
            except OSError:
                continue
        return live

    @classmethod
    def _terminate_process_group(
        cls,
        proc: subprocess.Popen[str],
        release_marker: Optional[Path] = None,
        lock_file: Optional[Path] = None,
    ) -> None:
        pgid = proc.pid
        if release_marker is not None and not release_marker.exists() and release_marker.parent.exists():
            try:
                release_marker.write_text("release\n", encoding="utf-8")
            except OSError:
                pass
        if proc.poll() is None:
            try:
                os.killpg(pgid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                proc.wait(timeout=5.0)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(pgid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                proc.wait(timeout=5.0)
        else:
            proc.wait(timeout=5.0)
        pg_deadline = time.monotonic() + 2.0
        while time.monotonic() < pg_deadline:
            if not cls._live_pids_in_pgid(pgid):
                break
            time.sleep(0.02)
        else:
            try:
                os.killpg(pgid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        if proc.stdout is not None:
            proc.stdout.close()
        if proc.stderr is not None:
            proc.stderr.close()
        if lock_file is not None and lock_file.exists():
            flock_bin = shutil.which("flock")
            if flock_bin:
                probe = subprocess.run([flock_bin, "-n", str(lock_file), "true"])
                if probe.returncode != 0:
                    raise RuntimeError(f"Lock file {lock_file} remains held after teardown")

    def test_01_f09cr3_01_artificial_slow_startup_reaches_observable_marker(self) -> None:
        """F09CR3-01: Artificial slow startup reaches an observable marker under watchdog."""
        bins_dir = self._make_bins_dir("bins_r3_01")
        pre_entered = self.tmp_root / "slow_entered"
        pre_sig_ready = self.tmp_root / "slow_sig_ready"
        pre_term_completed = self.tmp_root / "slow_term_completed"
        wrap = self.tmp_root / "wrap_slow"
        wrap.mkdir(parents=True, exist_ok=True)
        _write_executable(
            wrap / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then
    sleep 0.5
    : > "{pre_entered}"
    : > "{pre_sig_ready}"
    trap ': > "{pre_term_completed}"; exit 130' INT TERM
    while true; do sleep 0.05; done
fi
echo "checkm2 1.0.2"
""",
        )
        out = self.tmp_root / "out_r3_01"
        path_override = f"{wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        proc = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, out),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(path_override=path_override),
            start_new_session=True,
        )
        try:
            self._wait_for_marker(pre_entered, proc, "preflight entered", watchdog_s=60.0)
            self._wait_for_marker(pre_sig_ready, proc, "preflight signal ready", watchdog_s=60.0)
            os.killpg(proc.pid, signal.SIGINT)
            deadline = time.monotonic() + 60.0
            while proc.poll() is None and time.monotonic() < deadline:
                time.sleep(0.05)
            self.assertIsNotNone(proc.poll())
            self.assertEqual(proc.returncode, 130)
            self.assertTrue(pre_term_completed.exists())
            self.assertFalse(out.exists())
        finally:
            self._terminate_process_group(proc)

    def test_02_f09cr3_02_signal_sent_only_after_signal_ready(self) -> None:
        """F09CR3-02: Signal is sent strictly after child indicates signal-ready."""
        bins_dir = self._make_bins_dir("bins_r3_02")
        pre_entered = self.tmp_root / "staged_entered"
        pre_sig_ready = self.tmp_root / "staged_sig_ready"
        pre_term_completed = self.tmp_root / "staged_term_completed"
        wrap = self.tmp_root / "wrap_staged"
        wrap.mkdir(parents=True, exist_ok=True)
        _write_executable(
            wrap / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then
    : > "{pre_entered}"
    sleep 0.4
    : > "{pre_sig_ready}"
    trap ': > "{pre_term_completed}"; exit 130' INT TERM
    while true; do sleep 0.05; done
fi
echo "checkm2 1.0.2"
""",
        )
        out = self.tmp_root / "out_r3_02"
        path_override = f"{wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        proc = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, out),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(path_override=path_override),
            start_new_session=True,
        )
        try:
            self._wait_for_marker(pre_entered, proc, "preflight entered", watchdog_s=60.0)
            self.assertFalse(pre_term_completed.exists())
            self._wait_for_marker(pre_sig_ready, proc, "preflight signal ready", watchdog_s=60.0)
            os.killpg(proc.pid, signal.SIGINT)
            deadline = time.monotonic() + 60.0
            while proc.poll() is None and time.monotonic() < deadline:
                time.sleep(0.05)
            self.assertIsNotNone(proc.poll())
            self.assertEqual(proc.returncode, 130)
            self.assertTrue(pre_term_completed.exists())
        finally:
            self._terminate_process_group(proc)

    def test_03_f09cr3_03_slow_teardown_does_not_fail_from_removed_20s_limit(self) -> None:
        """F09CR3-03: Slow teardown completes cleanly without arbitrary 20-second communicate timeout."""
        bins_dir = self._make_bins_dir("bins_r3_03")
        pre_entered = self.tmp_root / "slow_td_entered"
        pre_sig_ready = self.tmp_root / "slow_td_sig_ready"
        pre_term_completed = self.tmp_root / "slow_td_term_completed"
        wrap = self.tmp_root / "wrap_slow_td"
        wrap.mkdir(parents=True, exist_ok=True)
        _write_executable(
            wrap / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then
    : > "{pre_entered}"
    : > "{pre_sig_ready}"
    trap 'sleep 2.0; : > "{pre_term_completed}"; exit 130' INT TERM
    while true; do sleep 0.05; done
fi
echo "checkm2 1.0.2"
""",
        )
        out = self.tmp_root / "out_r3_03"
        path_override = f"{wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        proc = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, out),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(path_override=path_override),
            start_new_session=True,
        )
        try:
            self._wait_for_marker(pre_entered, proc, "preflight entered", watchdog_s=60.0)
            self._wait_for_marker(pre_sig_ready, proc, "preflight signal ready", watchdog_s=60.0)
            t_sig = time.monotonic()
            os.killpg(proc.pid, signal.SIGINT)

            deadline = time.monotonic() + 60.0
            while proc.poll() is None and time.monotonic() < deadline:
                time.sleep(0.05)
            self.assertIsNotNone(proc.poll())
            elapsed = time.monotonic() - t_sig
            self.assertGreaterEqual(elapsed, 1.5)
            self.assertEqual(proc.returncode, 130)
            self.assertTrue(pre_term_completed.exists())
        finally:
            self._terminate_process_group(proc)

    def test_04_f09cr3_04_forced_harness_failure_cleans_full_process_group(self) -> None:
        """F09CR3-04: Forced harness failure cleans full process group with 5.0s observation window."""
        sub_dir = self.tmp_root / "harness_fail_test"
        sub_dir.mkdir(parents=True, exist_ok=True)
        entered = sub_dir / "entered.marker"
        delayed_file = self.tmp_root / "delayed_write_failure.txt"
        flock_bin = shutil.which("flock")
        self.assertIsNotNone(flock_bin)
        lock_file = sub_dir / ".cache.lock"

        child_script = (
            "set -euo pipefail\n"
            'trap "kill $(jobs -p) 2>/dev/null || true; wait 2>/dev/null || true; exit 143" TERM INT\n'
            f': > "{entered}"\n'
            f'exec {{lock_fd}}>>"{lock_file}"\n'
            f'"{flock_bin}" -x "${{lock_fd}}"\n'
            f'"{sys.executable}" -B -c '
            f'"import time, pathlib; time.sleep(1.5); pathlib.Path({str(delayed_file)!r}).write_text(\'late\')" &\n'
            f'while true; do sleep 0.05; done\n'
        )
        child_pid = -1
        child_pgid = -1
        with self.assertRaises(AssertionError):
            holder = subprocess.Popen(
                ["bash", "-c", child_script],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                cwd=str(sub_dir),
                start_new_session=True,
            )
            try:
                child_pid = holder.pid
                child_pgid = os.getpgid(child_pid)
                self._wait_for_marker(entered, holder, "child entered", watchdog_s=60.0)
                raise AssertionError("Simulated test harness assertion failure")
            finally:
                self._terminate_process_group(holder)
                shutil.rmtree(sub_dir)

        self.assertGreater(child_pid, 0)
        with self.assertRaises(ProcessLookupError):
            os.kill(child_pid, 0)
        self.assertEqual(self._live_pids_in_pgid(child_pgid), [])

        obs_end = time.monotonic() + 5.0
        while time.monotonic() < obs_end:
            self.assertFalse(delayed_file.exists(), "Delayed write occurred after teardown")
            self.assertFalse(sub_dir.exists(), "Fixture directory recreated after teardown")
            time.sleep(0.1)

    def test_05_f09cr3_05_controlled_cpu_scheduling_load_causes_no_false_failure(self) -> None:
        """F09CR3-05: Controlled CPU/scheduling load causes no false failure under observable synchronization."""
        bins_dir = self._make_bins_dir("bins_r3_05")
        pre_entered = self.tmp_root / "cpu_entered"
        pre_sig_ready = self.tmp_root / "cpu_sig_ready"
        pre_term_completed = self.tmp_root / "cpu_term_completed"
        wrap = self.tmp_root / "wrap_cpu"
        wrap.mkdir(parents=True, exist_ok=True)
        _write_executable(
            wrap / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then
    sleep 0.2
    : > "{pre_entered}"
    : > "{pre_sig_ready}"
    trap ': > "{pre_term_completed}"; exit 130' INT TERM
    while true; do sleep 0.05; done
fi
echo "checkm2 1.0.2"
""",
        )
        out = self.tmp_root / "out_r3_05"
        path_override = f"{wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"

        stop_burner = threading.Event()
        def burner():
            while not stop_burner.is_set():
                hashlib.sha256(b"load_stress_data" * 1024).digest()

        burner_threads = [threading.Thread(target=burner, daemon=True) for _ in range(2)]
        for t in burner_threads:
            t.start()

        try:
            proc = subprocess.Popen(
                ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, out),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                cwd=str(self.fx.root),
                env=self.fx.build_env(path_override=path_override),
                start_new_session=True,
            )
            try:
                self._wait_for_marker(pre_entered, proc, "preflight entered", watchdog_s=60.0)
                self._wait_for_marker(pre_sig_ready, proc, "preflight sig ready", watchdog_s=60.0)
                os.killpg(proc.pid, signal.SIGINT)
                deadline = time.monotonic() + 60.0
                while proc.poll() is None and time.monotonic() < deadline:
                    time.sleep(0.05)
                self.assertIsNotNone(proc.poll())
                self.assertEqual(proc.returncode, 130)
                self.assertTrue(pre_term_completed.exists())
            finally:
                self._terminate_process_group(proc)
        finally:
            stop_burner.set()
            for t in burner_threads:
                t.join(timeout=1.0)

    def test_06_f09cr3_06_no_repository_or_bytecode_changes_without_ambient_bytecode_protection(self) -> None:
        """F09CR3-06: No repository or bytecode changes occur even without ambient PYTHONDONTWRITEBYTECODE."""
        def snap() -> Dict[str, str]:
            s = {}
            for r, dirs, files in os.walk(str(REPO_ROOT)):
                if "/.git" in r or r.endswith("/.git"):
                    continue
                for d in dirs:
                    if d == "__pycache__":
                        p = Path(r) / d
                        s[str(p.relative_to(REPO_ROOT))] = "dir"
                for f in files:
                    if f.endswith((".pyc", ".pyo")):
                        p = Path(r) / f
                        s[str(p.relative_to(REPO_ROOT))] = hashlib.sha256(p.read_bytes()).hexdigest()
            return s

        before = snap()
        bins_dir = self._make_bins_dir("bins_r3_06")
        pre_entered = self.tmp_root / "bc_entered"
        pre_sig_ready = self.tmp_root / "bc_sig_ready"
        wrap = self.tmp_root / "wrap_bc"
        wrap.mkdir(parents=True, exist_ok=True)
        _write_executable(
            wrap / "checkm2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then
    : > "{pre_entered}"
    : > "{pre_sig_ready}"
    trap 'exit 130' INT TERM
    while true; do sleep 0.05; done
fi
echo "checkm2 1.0.2"
""",
        )
        out = self.tmp_root / "out_r3_06"
        path_override = f"{wrap}:{self.fx.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"
        clean_env = self.fx.build_env(path_override=path_override)
        clean_env.pop("PYTHONDONTWRITEBYTECODE", None)

        proc = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + self._base_checkm2_args(bins_dir, out),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=clean_env,
            start_new_session=True,
        )
        try:
            self._wait_for_marker(pre_entered, proc, "preflight entered", watchdog_s=60.0)
            self._wait_for_marker(pre_sig_ready, proc, "preflight sig ready", watchdog_s=60.0)
            os.killpg(proc.pid, signal.SIGINT)
            deadline = time.monotonic() + 60.0
            while proc.poll() is None and time.monotonic() < deadline:
                time.sleep(0.05)
            self.assertIsNotNone(proc.poll())
            self.assertEqual(proc.returncode, 130)
        finally:
            self._terminate_process_group(proc)

        after = snap()
        self.assertEqual(before, after, f"Bytecode changed! Added: {set(after)-set(before)}, Removed: {set(before)-set(after)}")


if __name__ == "__main__":
    unittest.main()
