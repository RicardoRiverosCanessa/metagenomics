#!/usr/bin/env python3
"""MetaNexus F-09B Test Suite: Isolated Staging, Staged Validation, Recoverable Publication,
Post-Publication Verification, and Checkpoint Ordering.

Covers all 25 required test classes, all 16 canonical stages, fault injection,
fake EXDEV, crash-boundary simulation, concurrent readers/publishers, and
repository/bytecode preservation strictly under /tmp.
"""

from __future__ import annotations

import ast
import copy
import errno
import gzip
import hashlib
import json
import os
import shutil
import stat
import struct
import subprocess
import sys
import tempfile
import threading
import time
import unittest
import zlib
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Set, Tuple

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import execution_plan as ep  # noqa: E402
from scripts import output_publication as op  # noqa: E402
from tests.test_execution_checkpoint_cycle import StubPipelineFixture as _BaseStubPipelineFixture  # noqa: E402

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

SCRIPT_PATH = REPO_ROOT / "run_metagenomics_pipeline.sh"
EXECUTION_PLAN_SCRIPT = REPO_ROOT / "scripts" / "execution_plan.py"
OUTPUT_PUB_SCRIPT = REPO_ROOT / "scripts" / "output_publication.py"


# ==============================================================================
# Independent Expected Contract Tables (NEVER derived from production functions)
# ==============================================================================

EXPECTED_STAGE_ORDER: List[str] = [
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

EXPECTED_UNIT_TYPES: Set[str] = {
    "single-file",
    "directory-root",
    "rooted-file-set",
    "multi-unit-stage",
}

EXPECTED_PUBLICATION_STATES: List[str] = [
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
]

EXPECTED_RECOVERY_CLASSIFICATIONS: Set[str] = {
    "clean",
    "staging-residual",
    "backup-only",
    "published-unverified",
    "verified-no-config",
    "config-no-done",
    "checkpointed-backup-residual",
    "recovery-required",
    "invalid-state",
}

EXPECTED_FORBIDDEN_SHARED_ROOTS: Set[str] = {
    "05_binning",
    "12_summary",
    ".checkpoints",
}

EXPECTED_UNRESOLVED_EMPTY_PRODUCTS: Set[str] = {
    "05a_vamb_final_bins",
    "05b_metabinner_final_bins",
    "05c_comebin_final_bins",
    "06_refinement_refined_bins",
    "09_filter_mags_retained_fastas",
}

EXPECTED_STAGE_MODELS: Dict[str, Tuple[str, bool, List[Tuple[str, str]]]] = {
    "01_fastp": ("rooted-file-set", True, [("rooted-file-set", "01_qc")]),
    "03_kraken2": ("rooted-file-set", True, [("rooted-file-set", "03_kraken2")]),
    "02_megahit": ("single-file", True, [("single-file", "02_assembly/final.contigs.fa")]),
    "04_mapping": (
        "multi-unit-stage",
        False,
        [("rooted-file-set", "04_mapping"), ("single-file", "05_binning/depth_matrix.txt")],
    ),
    "05a_vamb": ("directory-root", True, [("directory-root", "05_binning/vamb")]),
    "05b_metabinner": ("directory-root", True, [("directory-root", "05_binning/metabinner")]),
    "05c_comebin": ("directory-root", True, [("directory-root", "05_binning/comebin")]),
    "06_refinement": ("directory-root", True, [("directory-root", "06_refinement")]),
    "07_reassembly": ("directory-root", True, [("directory-root", "07_reassembly")]),
    "08_checkm2": ("directory-root", True, [("directory-root", "08_checkm2")]),
    "09_filter_mags": ("rooted-file-set", True, [("rooted-file-set", "09_mags")]),
    "10_gtdbtk": ("directory-root", True, [("directory-root", "10_gtdbtk")]),
    "11_coverm": ("rooted-file-set", True, [("rooted-file-set", "11_abundance")]),
    "12a_taxonomy_summary": (
        "multi-unit-stage",
        False,
        [
            ("single-file", "12_summary/taxonomy_summary.meta.json"),
            ("single-file", "12_summary/taxonomy_summary.tsv"),
        ],
    ),
    "12b_mag_summary": (
        "multi-unit-stage",
        False,
        [
            ("single-file", "12_summary/mag_summary.meta.json"),
            ("single-file", "12_summary/mag_summary.tsv"),
        ],
    ),
    "12c_run_overview": (
        "multi-unit-stage",
        False,
        [
            ("single-file", "12_summary/run_overview.meta.json"),
            ("single-file", "12_summary/run_overview.tsv"),
        ],
    ),
}

EXPECTED_CHECKPOINT_ORDER: List[str] = [
    "validate-staged",
    "publish-units",
    "fsync-final-parents",
    "verify-published",
    "publish-config",
    "fsync-checkpoint-parent",
    "publish-done",
    "fsync-checkpoint-parent",
]


# ==============================================================================
# Independent Fixture & Cryptographic Helpers (strictly under /tmp)
# ==============================================================================


class SimulatedCrash(RuntimeError):
    """Deterministic crash injected at a specific publication boundary."""


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _snapshot_tree(root: Path) -> Dict[str, Any]:
    """Capture complete filesystem state under root without following symlinks."""
    if not root.exists() and not root.is_symlink():
        return {}
    snap: Dict[str, Any] = {}
    for dirpath, dirnames, filenames in os.walk(str(root), topdown=True, followlinks=False):
        dirnames.sort()
        filenames.sort()
        for name in dirnames + filenames:
            full = Path(dirpath) / name
            rel = str(full.relative_to(root))
            st = os.lstat(full)
            if stat.S_ISLNK(st.st_mode):
                snap[rel] = ("symlink", os.readlink(full))
            elif stat.S_ISDIR(st.st_mode):
                snap[rel] = ("dir",)
            elif stat.S_ISREG(st.st_mode):
                snap[rel] = ("file", st.st_size, _sha256_file(full))
            else:
                snap[rel] = ("other", st.st_mode)
    return snap


def _build_valid_bgzf_bam(tag: str = "ctg1") -> bytes:
    hdr_text = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{tag}\tLN:2400\n".encode("ascii")
    ref_name = f"{tag}\x00".encode("ascii")
    payload = (
        b"BAM\x01"
        + struct.pack("<i", len(hdr_text))
        + hdr_text
        + struct.pack("<ii", 1, len(ref_name))
        + ref_name
        + struct.pack("<i", 2400)
    )
    comp = zlib.compressobj(level=6, wbits=-zlib.MAX_WBITS)
    cdata = comp.compress(payload) + comp.flush()
    xlen = 6
    bsize = 12 + xlen + len(cdata) + 8 - 1
    block = (
        struct.pack("<BBBBIBBHBBHH", 0x1F, 0x8B, 8, 4, 0, 0, 255, xlen, 66, 67, 2, bsize)
        + cdata
        + struct.pack("<II", zlib.crc32(payload) & 0xFFFFFFFF, len(payload))
    )
    eof = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    return block + eof


def _build_valid_bai() -> bytes:
    return b"BAI\x01" + struct.pack("<iiiQ", 1, 0, 0, 0)


def _build_valid_fastq_gz(tag: str = "s1") -> bytes:
    seq = "ACGT" * 25
    qual = "I" * 100
    body = f"@{tag}_r1\n{seq}\n+\n{qual}\n@{tag}_r2\n{seq}\n+\n{qual}\n".encode("ascii")
    return gzip.compress(body, mtime=0)


def _run_py_cli(*args: str, cwd: Path = REPO_ROOT) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run(
        [sys.executable, "-B", *args],
        cwd=str(cwd),
        capture_output=True,
        text=True,
        env=env,
    )


def _default_stage_template_values(stage_id: str) -> Optional[Dict[str, str]]:
    if stage_id == "05b_metabinner":
        return {"min_contig_len": "1000"}
    if stage_id == "06_refinement":
        return {"completeness": "50", "contamination": "10"}
    return None


def _sample_config_content(stage_id: str, variant: str = "v1") -> str:
    return (
        f"step={stage_id}\n"
        f"engine=mamba\n"
        f"threads_requested=2\n"
        f"threads_effective=2\n"
        f"threads_source=cli\n"
        f"memory_requested=4\n"
        f"memory_effective=4\n"
        f"memory_source=cli\n"
        f"external_input_status=none\n"
        f"variant={variant}\n"
    )


def _populate_staged_stage(
    outdir: Path,
    run_id: str,
    stage_id: str,
    plan: Dict[str, Any],
    *,
    variant: str = "v1",
    sample: str = "sample1",
) -> None:
    """Write valid, stage-specific scientific outputs strictly into the prepared staging units."""
    seq_tail = "ACGT" * (20 if variant == "v1" else 25)
    units_by_id = {u["unit_id"]: Path(u["staged_path_abs"]) for u in plan["units"]}

    if stage_id == "01_fastp":
        u_dir = units_by_id["01_fastp_root_dir"]
        (u_dir / "trimmed").mkdir(parents=True, exist_ok=True)
        (u_dir / "reports" / "html").mkdir(parents=True, exist_ok=True)
        (u_dir / "reports" / "json").mkdir(parents=True, exist_ok=True)
        r1 = u_dir / "trimmed" / f"{sample}_R1.fastq.gz"
        r2 = u_dir / "trimmed" / f"{sample}_R2.fastq.gz"
        r1.write_bytes(_build_valid_fastq_gz(f"{sample}_{variant}_r1"))
        r2.write_bytes(_build_valid_fastq_gz(f"{sample}_{variant}_r2"))
        (u_dir / "reports" / "html" / f"{sample}.html").write_text(f"<html>{variant}</html>\n", encoding="utf-8")
        (u_dir / "reports" / "json" / f"{sample}.json").write_text(
            json.dumps({"variant": variant}) + "\n", encoding="utf-8"
        )
        final_qc = (outdir / "01_qc").resolve()
        fr1 = final_qc / "trimmed" / f"{sample}_R1.fastq.gz"
        fr2 = final_qc / "trimmed" / f"{sample}_R2.fastq.gz"
        hdr = "\t".join(
            [
                "sample_id",
                "reads_layout",
                "reads_source",
                "read1_path",
                "read1_resolved_path",
                "read2_path",
                "read2_resolved_path",
                "read1_size_bytes",
                "read2_size_bytes",
                "read1_fingerprint",
                "read2_fingerprint",
                "fingerprint_method",
                "input_read1_name",
                "input_read2_name",
            ]
        )
        row = "\t".join(
            [
                sample,
                "paired",
                "fastp-clean",
                str(fr1),
                str(fr1),
                str(fr2),
                str(fr2),
                str(r1.stat().st_size),
                str(r2.stat().st_size),
                "fp1",
                "fp2",
                "size-mtime-ns",
                r1.name,
                r2.name,
            ]
        )
        (u_dir / "fastp_clean_samples.tsv").write_text(f"{hdr}\n{row}\n", encoding="utf-8")
        (u_dir / "fastp_clean_samples.meta.json").write_text(
            json.dumps({"schema_version": "1", "variant": variant}) + "\n", encoding="utf-8"
        )
        return

    if stage_id == "03_kraken2":
        u_dir = units_by_id["03_kraken2_root_dir"]
        (u_dir / f"kraken_output_{sample}.txt").write_text(
            f"C\t{variant}_read1\t562\t100\t562:66\n", encoding="utf-8"
        )
        (u_dir / f"kraken_report_{sample}.txt").write_text(
            "100.00\t2\t2\tS\t562\tEscherichia coli\n", encoding="utf-8"
        )
        (u_dir / f"bracken_{sample}.txt").write_text(
            "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
            f"Escherichia coli\t562\tS\t{2 if variant == 'v1' else 4}\t0\t{2 if variant == 'v1' else 4}\t1.00000\n",
            encoding="utf-8",
        )
        return

    if stage_id == "02_megahit":
        f_path = units_by_id["02_megahit_final_contigs"]
        f_path.write_text(f">ctg_{variant}_1\n{seq_tail}\n", encoding="utf-8")
        # Also stage a pipeline-temporary sibling inside .tmp to prove it is never published
        tmp_raw = Path(plan["temp_root_abs"]) / "megahit_raw"
        tmp_raw.mkdir(parents=True, exist_ok=True)
        (tmp_raw / "intermediate.fa").write_text(f">raw_{variant}\nACGT\n", encoding="utf-8")
        return

    if stage_id == "04_mapping":
        u_map = units_by_id["04_mapping_root_dir"]
        (u_map / "contigs_idx.1.bt2").write_bytes(f"BT2_{variant}".encode("ascii"))
        (u_map / f"{sample}_sorted.bam").write_bytes(_build_valid_bgzf_bam(f"ctg_{variant}"))
        (u_map / f"{sample}_sorted.bam.bai").write_bytes(_build_valid_bai())
        f_depth = units_by_id["04_mapping_jgi_depth_tsv"]
        f_depth.write_text(
            f"contigName\tcontigLen\ttotalAvgDepth\t{sample}_sorted.bam\t{sample}_sorted.bam-var\n"
            f"ctg_{variant}\t2400\t{12.5 if variant == 'v1' else 24.5}\t12.5\t1.1\n",
            encoding="utf-8",
        )
        return

    if stage_id == "05a_vamb":
        u_dir = units_by_id["05a_vamb_root_dir"]
        raw_bins = u_dir / "vamb_out" / "bins"
        fin_bins = u_dir / "final_bins"
        raw_bins.mkdir(parents=True, exist_ok=True)
        fin_bins.mkdir(parents=True, exist_ok=True)
        (u_dir / "vamb_abundance.tsv").write_text(
            f"contigname\t{sample}\nctg_{variant}\t{10.0 if variant == 'v1' else 20.0}\n",
            encoding="utf-8",
        )
        raw_bin = raw_bins / f"bin_{variant}.fna"
        raw_bin.write_text(f">ctg_{variant}\n{seq_tail}\n", encoding="utf-8")
        os.symlink(f"../vamb_out/bins/{raw_bin.name}", fin_bins / f"bin_{variant}.fa")
        return

    if stage_id == "05b_metabinner":
        u_dir = units_by_id["05b_metabinner_root_dir"]
        raw_bins = u_dir / "metabinner_out" / "result_bins"
        fin_bins = u_dir / "final_bins"
        raw_bins.mkdir(parents=True, exist_ok=True)
        fin_bins.mkdir(parents=True, exist_ok=True)
        (u_dir / "assembly_1000.fa").write_text(f">ctg_{variant}\n{seq_tail}\n", encoding="utf-8")
        (u_dir / "assembly_1000_kmer_4_f1000.csv").write_text(
            f"contig,AAAA\nctg_{variant},0.25\n", encoding="utf-8"
        )
        (u_dir / "coverage_profile.tsv").write_text(
            f"contig_name\t{sample}\nctg_{variant}\t12.5\n", encoding="utf-8"
        )
        raw_bin = raw_bins / f"mb_{variant}.fa"
        raw_bin.write_text(f">ctg_{variant}\n{seq_tail}\n", encoding="utf-8")
        os.symlink(f"../metabinner_out/result_bins/{raw_bin.name}", fin_bins / f"mb_{variant}.fa")
        return

    if stage_id == "05c_comebin":
        u_dir = units_by_id["05c_comebin_root_dir"]
        raw_bins = u_dir / "comebin_res" / "comebin_res_bins"
        fin_bins = u_dir / "final_bins"
        raw_bins.mkdir(parents=True, exist_ok=True)
        fin_bins.mkdir(parents=True, exist_ok=True)
        raw_bin = raw_bins / f"cb_{variant}.fa"
        raw_bin.write_text(f">ctg_{variant}\n{seq_tail}\n", encoding="utf-8")
        os.symlink(f"../comebin_res/comebin_res_bins/{raw_bin.name}", fin_bins / f"cb_{variant}.fa")
        return

    if stage_id == "06_refinement":
        u_dir = units_by_id["06_refinement_root_dir"]
        bins_dir = u_dir / "metawrap_50_10_bins"
        bins_dir.mkdir(parents=True, exist_ok=True)
        (bins_dir / f"bin_{variant}.fa").write_text(f">ctg_{variant}\n{seq_tail}\n", encoding="utf-8")
        (u_dir / "metawrap_50_10_bins.stats").write_text(
            f"bin\tcompleteness\tcontamination\nbin_{variant}\t92.0\t1.0\n", encoding="utf-8"
        )
        return

    if stage_id == "07_reassembly":
        u_dir = units_by_id["07_reassembly_root_dir"]
        bins_dir = u_dir / "reassembled_bins"
        bins_dir.mkdir(parents=True, exist_ok=True)
        (bins_dir / f"bin_{variant}.fa").write_text(f">ctg_{variant}\n{seq_tail}\n", encoding="utf-8")
        (u_dir / "reassembled_bins.stats").write_text(
            f"bin\tcompleteness\tcontamination\nbin_{variant}\t95.0\t0.5\n", encoding="utf-8"
        )
        return

    if stage_id == "08_checkm2":
        u_dir = units_by_id["08_checkm2_root_dir"]
        (u_dir / "diamond_output").mkdir(parents=True, exist_ok=True)
        (u_dir / "diamond_output" / "hits.tsv").write_text(f"hit_{variant}\t100\n", encoding="utf-8")
        (u_dir / "quality_report.tsv").write_text(
            f"Name\tCompleteness\tContamination\nbin_{variant}\t95.5\t1.2\n", encoding="utf-8"
        )
        return

    if stage_id == "09_filter_mags":
        u_dir = units_by_id["09_filter_mags_root_dir"]
        mag_name = f"mag_{variant}.fa"
        (u_dir / mag_name).write_text(f">ctg_{variant}\n{seq_tail}\n", encoding="utf-8")
        (u_dir / "mag_filter_manifest.tsv").write_text(
            "mag_id\tcompleteness\tcontamination\tmin_completeness\tmax_contamination\tretained\treason\tsource_path\toutput_path\n"
            f"mag_{variant}\t95.5\t1.2\t70\t10\ttrue\tretained\t/tmp/src/{mag_name}\t{outdir / '09_mags' / mag_name}\n",
            encoding="utf-8",
        )
        return

    if stage_id == "10_gtdbtk":
        u_dir = units_by_id["10_gtdbtk_root_dir"]
        (u_dir / "classify").mkdir(parents=True, exist_ok=True)
        (u_dir / "classify" / "tree.log").write_text(f"ok_{variant}\n", encoding="utf-8")
        (u_dir / "gtdbtk.bac120.summary.tsv").write_text(
            f"user_genome\tclassification\nmag_{variant}\td__Bacteria;p__Pseudomonadota\n",
            encoding="utf-8",
        )
        return

    if stage_id == "11_coverm":
        u_dir = units_by_id["11_coverm_root_dir"]
        (u_dir / f"abundance_{sample}.tsv").write_text(
            f"Genome\tRelative Abundance (%)\nmag_{variant}\t{42.5 if variant == 'v1' else 58.0}\n",
            encoding="utf-8",
        )
        return

    if stage_id == "12a_taxonomy_summary":
        units_by_id["12a_taxonomy_summary_tsv"].write_text(
            f"sample\ttaxon\tabundance\n{sample}\tE_coli_{variant}\t1.0\n", encoding="utf-8"
        )
        units_by_id["12a_taxonomy_summary_meta"].write_text(
            json.dumps({"stage": stage_id, "variant": variant}) + "\n", encoding="utf-8"
        )
        return

    if stage_id == "12b_mag_summary":
        units_by_id["12b_mag_summary_tsv"].write_text(
            f"mag_id\tcompleteness\tcontamination\nmag_{variant}\t95.5\t1.2\n", encoding="utf-8"
        )
        units_by_id["12b_mag_summary_meta"].write_text(
            json.dumps({"stage": stage_id, "variant": variant}) + "\n", encoding="utf-8"
        )
        return

    if stage_id == "12c_run_overview":
        units_by_id["12c_run_overview_tsv"].write_text(
            f"section\tmetric\tvalue\nrun\tvariant\t{variant}\n", encoding="utf-8"
        )
        units_by_id["12c_run_overview_meta"].write_text(
            json.dumps({"stage": stage_id, "variant": variant}) + "\n", encoding="utf-8"
        )
        return

    raise AssertionError(f"Unhandled stage fixture: {stage_id}")


class _TmpOutdirMixin(unittest.TestCase):
    """Provides an isolated temporary directory strictly under /tmp for each test."""

    def setUp(self) -> None:
        self._tmp_ctx = tempfile.TemporaryDirectory(prefix="metanexus_f09b_", dir="/tmp")
        self.tmp_root = Path(self._tmp_ctx.name)
        self.outdir = self.tmp_root / "outdir"
        self.outdir.mkdir(parents=True, exist_ok=True)

    def tearDown(self) -> None:
        self._tmp_ctx.cleanup()

    def _run_full_stage_publication(
        self,
        stage_id: str,
        run_id: str,
        *,
        variant: str = "v1",
        cleanup_staging: bool = False,
        hooks: Optional[op.PublicationHooks] = None,
    ) -> Dict[str, Any]:
        tpl = _default_stage_template_values(stage_id)
        with op.F06RunLock(self.outdir, run_id) as lock:
            prep = op.prepare_stage_staging(
                str(self.outdir),
                stage_id,
                run_id,
                lock_obj=lock,
                template_values=tpl,
                hooks=hooks,
            )
            _populate_staged_stage(self.outdir, run_id, stage_id, prep["plan"], variant=variant)
            return op.publish_stage(
                str(self.outdir),
                stage_id,
                run_id,
                _sample_config_content(stage_id, variant=variant),
                lock_obj=lock,
                cleanup_completed_staging=cleanup_staging,
                template_values=tpl,
                hooks=hooks,
            )


# ==============================================================================
# 1. TestF09BStagingSchema
# ==============================================================================


class TestF09BStagingSchema(_TmpOutdirMixin):
    """Verify F-09B closed enums, schema version, pipeline identity, and plan schema validation."""

    def test_01_closed_enums_and_pipeline_identity(self) -> None:
        with self.subTest("pipeline-identity"):
            self.assertEqual(ep.PIPELINE_NAME, "MetaNexus")
            self.assertEqual(ep.PIPELINE_VERSION, "0.3.2")
            self.assertEqual(ep.PIPELINE_RELEASE_STATUS, "development")
            self.assertEqual(ep.PUBLICATION_SCHEMA_VERSION, "1")
        with self.subTest("closed-unit-types"):
            self.assertEqual(set(ep.PUBLICATION_UNIT_TYPES), EXPECTED_UNIT_TYPES)
        with self.subTest("closed-publication-states"):
            self.assertEqual(list(ep.PUBLICATION_STATES), EXPECTED_PUBLICATION_STATES)
        with self.subTest("closed-recovery-classifications"):
            self.assertEqual(set(ep.RECOVERY_CLASSIFICATIONS), EXPECTED_RECOVERY_CLASSIFICATIONS)
        with self.subTest("forbidden-shared-roots"):
            self.assertEqual(set(ep.FORBIDDEN_SHARED_PUBLICATION_ROOTS), EXPECTED_FORBIDDEN_SHARED_ROOTS)

    def test_02_rejects_unknown_unit_type_and_duplicate_units(self) -> None:
        plan = ep.plan_stage_publication("02_megahit", "run_schema_01")
        with self.subTest("unknown-stage-unit-model"):
            bad = copy.deepcopy(plan)
            bad["stage_unit_model"] = "global-transaction"
            with self.assertRaises(ep.ExecutionPlanInternalError):
                ep.validate_stage_publication_plan(bad)
        with self.subTest("unknown-leaf-unit-type"):
            bad = copy.deepcopy(plan)
            bad["units"][0]["unit_type"] = "copy-tree"
            with self.assertRaises(ep.ExecutionPlanInternalError):
                ep.validate_stage_publication_plan(bad)
        with self.subTest("duplicate-unit-id"):
            bad = copy.deepcopy(plan)
            bad["stage_unit_model"] = "multi-unit-stage"
            bad["globally_atomic"] = False
            bad["units"].append(copy.deepcopy(bad["units"][0]))
            with self.assertRaises(ep.ExecutionPlanInternalError):
                ep.validate_stage_publication_plan(bad)

    def test_03_rejects_overlapping_destinations_and_shared_roots(self) -> None:
        plan = ep.plan_stage_publication("04_mapping", "run_schema_02")
        with self.subTest("overlapping-parent-child"):
            bad = copy.deepcopy(plan)
            bad["units"][1]["final_path"] = "04_mapping/nested.txt"
            bad["units"][1]["staged_path"] = ".staging/run_schema_02/04_mapping/04_mapping_jgi_depth_tsv/nested.txt"
            with self.assertRaises(ep.ExecutionPlanInternalError):
                ep.validate_stage_publication_plan(bad)
        for shared_root in sorted(EXPECTED_FORBIDDEN_SHARED_ROOTS):
            with self.subTest(f"forbidden-shared-root-{shared_root}"):
                bad = ep.plan_stage_publication("05a_vamb", "run_schema_03")
                bad["units"][0]["final_path"] = shared_root
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    ep.validate_stage_publication_plan(bad)

    def test_04_rejects_multi_unit_claiming_global_atomicity_and_non_scientific_ownership(self) -> None:
        with self.subTest("multi-unit-global-atomicity-claimed"):
            bad = ep.plan_stage_publication("04_mapping", "run_schema_04")
            bad["globally_atomic"] = True
            with self.assertRaises(ep.ExecutionPlanInternalError):
                ep.validate_stage_publication_plan(bad)
        for non_sci_pid in (
            "02_megahit_checkpoint_done",
            "02_megahit_raw_dir",
            "pipeline_errors_tsv",
            "pipeline_external_bins_cache_root",
        ):
            with self.subTest(f"reject-non-scientific-{non_sci_pid}"):
                bad = ep.plan_stage_publication("02_megahit", "run_schema_05")
                bad["units"][0]["product_ids"] = [non_sci_pid]
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    ep.validate_stage_publication_plan(bad)


# ==============================================================================
# 2. TestF09BStagingPaths
# ==============================================================================


class TestF09BStagingPaths(_TmpOutdirMixin):
    """Verify run_id regex, staging/backup/intent paths, traversal & control-char rejection."""

    def test_01_valid_run_ids_and_canonical_layout(self) -> None:
        for rid in ("a", "20261123T120000Z_1234_abcd", "Run.1-test_99", "A" * 128):
            with self.subTest(f"valid-run-id-{rid[:16]}"):
                self.assertEqual(ep.validate_run_id(rid), rid)
                p = ep.compute_stage_staging_paths(
                    rid, "02_megahit", "02_megahit_final_contigs", "02_assembly/final.contigs.fa", "single-file"
                )
                self.assertEqual(p["staging_root"], f".staging/{rid}/02_megahit")
                self.assertEqual(p["intent_path"], f".staging/{rid}/02_megahit/publication-state.json")
                self.assertEqual(p["backup_path"], f".staging/{rid}/02_megahit/.backup/02_megahit_final_contigs")
                self.assertEqual(
                    p["staged_path"],
                    f".staging/{rid}/02_megahit/02_megahit_final_contigs/final.contigs.fa",
                )

    def test_02_rejects_invalid_run_ids(self) -> None:
        syntax_bad = ["", ".", "..", ".leadingdot", "-leadingdash", "_leadingunder", "run space", "A" * 129, "run$var"]
        security_bad = ["../escape", "a/b", "a\\b", "run\x00nul", "run\nnewline", "run\rcr", "run\ttab"]
        with self.subTest("reject-syntax-and-length-run-ids"):
            for bad in syntax_bad:
                with self.assertRaises(ep.ExecutionPlanValidationError, msg=f"Should reject {bad!r}"):
                    ep.validate_run_id(bad, internal=False)
                with self.assertRaises(ep.ExecutionPlanInternalError, msg=f"Should reject {bad!r}"):
                    ep.validate_run_id(bad, internal=True)
        with self.subTest("reject-traversal-separators-control-run-ids"):
            for bad in security_bad:
                with self.assertRaises(ep.ExecutionPlanValidationError, msg=f"Should reject {bad!r}"):
                    ep.validate_run_id(bad, internal=False)
                with self.assertRaises(ep.ExecutionPlanInternalError, msg=f"Should reject {bad!r}"):
                    ep.validate_run_id(bad, internal=True)

    def test_03_rejects_unknown_stage_and_synthetic_pipeline_scope(self) -> None:
        for bad_stage in ("pipeline", "99_unknown", "12_summary", "../01_fastp", "01_fastp\n", ""):
            with self.subTest(f"reject-stage-{bad_stage!r}"):
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    ep.validate_publication_stage_id(bad_stage, internal=False)

    def test_04_rejects_glob_and_template_final_paths(self) -> None:
        for bad_final in ("09_mags/*.fa", "03_kraken2/kraken_<sample>.txt", "01_qc/../../outside", "/tmp/abs.fa"):
            with self.subTest(f"reject-final-{bad_final!r}"):
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    ep.compute_stage_staging_paths("run_path_01", "09_filter_mags", "unit1", bad_final, "single-file")

    def test_05_rejects_staging_escaping_outdir_via_symlink(self) -> None:
        outside = self.tmp_root / "outside_target"
        outside.mkdir()
        (self.outdir / ".staging").symlink_to(outside)
        with self.subTest("staging-root-symlink-rejected"):
            with self.assertRaises(ep.ExecutionPlanInternalError):
                ep.compute_stage_staging_paths(
                    "run_sym_01",
                    "02_megahit",
                    "02_megahit_final_contigs",
                    "02_assembly/final.contigs.fa",
                    "single-file",
                    outdir=str(self.outdir),
                )


# ==============================================================================
# 3. TestF09BRegistryIntegration
# ==============================================================================


class TestF09BRegistryIntegration(_TmpOutdirMixin):
    """Verify F-09B builds units exclusively from F-09A and rejects registry drift."""

    def test_01_all_16_stages_derive_exact_expected_units_from_f09a(self) -> None:
        all_plan = ep.plan_all_stages_publication("run_reg_01")
        self.assertEqual([s["stage_id"] for s in all_plan["stages"]], EXPECTED_STAGE_ORDER)
        for stg_plan in all_plan["stages"]:
            sid = stg_plan["stage_id"]
            exp_model, exp_atomic, exp_units = EXPECTED_STAGE_MODELS[sid]
            with self.subTest(f"stage-model-{sid}"):
                self.assertEqual(stg_plan["stage_unit_model"], exp_model)
                self.assertEqual(stg_plan["globally_atomic"], exp_atomic)
                self.assertEqual(stg_plan["atomicity_boundary"], "per-unit")
                got_units = [(u["unit_type"], u["final_path"]) for u in stg_plan["units"]]
                self.assertEqual(got_units, exp_units)

    def test_02_excludes_checkpoints_logs_shared_roots_and_external_cache(self) -> None:
        all_plan = ep.plan_all_stages_publication("run_reg_02")
        for stg_plan in all_plan["stages"]:
            for u in stg_plan["units"]:
                self.assertNotIn(u["final_path"], EXPECTED_FORBIDDEN_SHARED_ROOTS)
                self.assertFalse(u["final_path"].startswith(".checkpoints"))
                self.assertFalse(u["final_path"].startswith("logs"))
                self.assertFalse(u["final_path"].startswith("00_inputs"))
                self.assertNotIn("*", u["final_path"])

    def test_03_temporaries_tracked_as_staged_never_published(self) -> None:
        expected_tmps = {
            "02_megahit": {"02_assembly/megahit_raw"},
            "05b_metabinner": {"05_binning/metabinner/synced_kmer_no_header.csv"},
            "05c_comebin": {"05_binning/comebin/external_bams"},
            "06_refinement": {"06_refinement/work_files"},
            "07_reassembly": {"07_reassembly/work_files"},
            "10_gtdbtk": {"10_gtdbtk/tmp"},
        }
        for sid, exp_paths in expected_tmps.items():
            with self.subTest(f"staged-temporaries-{sid}"):
                plan = ep.plan_stage_publication(sid, "run_reg_03")
                got_tmps = {t["relative_path"] for t in plan["staged_temporaries"]}
                self.assertEqual(got_tmps, exp_paths)
                self.assertTrue(all(t["publishable"] is False for t in plan["staged_temporaries"]))
                unit_finals = {u["final_path"] for u in plan["units"]}
                self.assertEqual(unit_finals & exp_paths, set())

    def test_04_template_resolution_uses_f09a_per_product_policy(self) -> None:
        with self.subTest("valid-metabinner-template"):
            plan = ep.plan_stage_publication("05b_metabinner", "run_reg_04", template_values={"min_contig_len": "1500"})
            members = {m["product_id"]: m for m in plan["units"][0]["members"]}
            self.assertEqual(
                members["05b_metabinner_filtered_assembly"]["resolved_relative_path"],
                "05_binning/metabinner/assembly_1500.fa",
            )
            self.assertEqual(
                members["05b_metabinner_kmer_table"]["resolved_relative_path"],
                "05_binning/metabinner/assembly_1500_kmer_4_f1500.csv",
            )
        with self.subTest("unsafe-template-traversal-rejected"):
            with self.assertRaises(ep.ExecutionPlanInternalError):
                ep.plan_stage_publication("05b_metabinner", "run_reg_04", template_values={"min_contig_len": "../etc"})

    def test_05_rejects_registry_drift_before_execution(self) -> None:
        with self.subTest("mutated-registry-drift"):
            drifted = copy.deepcopy(ep.AUTHORITATIVE_OUTPUT_REGISTRY)
            drifted[0]["ownership"] = "bogus-owner"
            with self.assertRaises(ep.ExecutionPlanInternalError):
                ep.plan_stage_publication("02_megahit", "run_reg_05", output_registry=drifted)
        with self.subTest("no-duplicate-product-registry-in-bash"):
            bash_text = SCRIPT_PATH.read_text(encoding="utf-8")
            self.assertNotIn("AUTHORITATIVE_OUTPUT_REGISTRY", bash_text)
            self.assertNotIn("F09A_UNRESOLVED_EMPTY_POLICIES", bash_text)


# ==============================================================================
# 4. TestF09BPublicationStateMachine
# ==============================================================================


class TestF09BPublicationStateMachine(_TmpOutdirMixin):
    """Verify closed 12-state machine, valid forward paths, and code-3 rejection of invalid jumps."""

    def test_01_valid_nominal_sequence_succeeds(self) -> None:
        chain = [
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
        ]
        for a, b in zip(chain, chain[1:]):
            ep.validate_publication_state_transition(a, b)

    def test_02_rejects_skipping_validation_verification_or_config(self) -> None:
        skip_pre = [
            ("not-prepared", "executing"),
            ("not-prepared", "published"),
            ("prepared", "validated"),
            ("executing", "validated"),
            ("staged", "publishing"),
            ("validated", "published"),
            ("validated", "checkpointed"),
            ("publishing", "verified"),
        ]
        skip_post = [
            ("publishing", "failed"),
            ("published", "checkpoint-configured"),
            ("published", "checkpointed"),
            ("verified", "checkpointed"),
            ("checkpointed", "prepared"),
            ("checkpointed", "failed"),
            ("failed", "publishing"),
            ("recovery-required", "checkpointed"),
        ]
        with self.subTest("reject-pre-publication-skips"):
            for src, dst in skip_pre:
                with self.assertRaises(ep.ExecutionPlanInternalError, msg=f"{src}->{dst}"):
                    ep.validate_publication_state_transition(src, dst)
        with self.subTest("reject-post-publication-skips-and-backward"):
            for src, dst in skip_post:
                with self.assertRaises(ep.ExecutionPlanInternalError, msg=f"{src}->{dst}"):
                    ep.validate_publication_state_transition(src, dst)

    def test_03_rejects_unknown_states(self) -> None:
        for bad in ("running", "done", "cleaned", "", None, 42):
            with self.assertRaises(ep.ExecutionPlanInternalError, msg=f"bad dst {bad!r}"):
                ep.validate_publication_state_transition("prepared", bad)
            with self.assertRaises(ep.ExecutionPlanInternalError, msg=f"bad src {bad!r}"):
                ep.validate_publication_state_transition(bad, "prepared")

    def test_04_failure_and_recovery_edges_enforced(self) -> None:
        for pre_state in ("not-prepared", "prepared", "executing", "staged", "validated"):
            with self.subTest(f"pre-pub-fail-{pre_state}"):
                ep.validate_publication_state_transition(pre_state, "failed")
                ep.validate_publication_state_transition(pre_state, "recovery-required")
        for post_state in ("publishing", "published", "verified", "checkpoint-configured"):
            with self.subTest(f"post-pub-must-recover-{post_state}"):
                ep.validate_publication_state_transition(post_state, "recovery-required")
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    ep.validate_publication_state_transition(post_state, "failed")


# ==============================================================================
# 5. TestF09BPublicationIntent
# ==============================================================================


class TestF09BPublicationIntent(_TmpOutdirMixin):
    """Verify atomic write of publication-state.json before first rename and schema validation."""

    def test_01_intent_persisted_atomically_with_fsync_before_first_rename(self) -> None:
        events: List[str] = []
        orig_rename = os.rename
        orig_replace = os.replace
        orig_fsync = os.fsync

        def _rec_rename(src: str, dst: str) -> None:
            events.append(f"rename:{Path(dst).name}")
            orig_rename(src, dst)

        def _rec_replace(src: str, dst: str) -> None:
            events.append(f"replace:{Path(dst).name}")
            orig_replace(src, dst)

        def _rec_fsync(fd: int) -> None:
            events.append("fsync")
            orig_fsync(fd)

        hooks = op.PublicationHooks(rename_fn=_rec_rename, replace_fn=_rec_replace, fsync_fn=_rec_fsync)
        self._run_full_stage_publication("02_megahit", "run_int_01", hooks=hooks)

        with self.subTest("intent-replaced-before-first-unit-rename"):
            idx_intent = events.index("replace:publication-state.json")
            idx_unit_rename = events.index("rename:final.contigs.fa")
            self.assertLess(idx_intent, idx_unit_rename)
        with self.subTest("fsync-called-before-and-after-replace"):
            self.assertIn("fsync", events[: events.index("replace:publication-state.json")])
            self.assertIn("fsync", events[events.index("rename:final.contigs.fa") :])

    def test_02_intent_records_all_required_fields_and_monotonic_sequence(self) -> None:
        res = self._run_full_stage_publication("04_mapping", "run_int_02")
        intent = op.load_publication_intent(str(self.outdir), "04_mapping", "run_int_02")
        with self.subTest("top-level-fields"):
            for fld in ep.PUBLICATION_INTENT_REQUIRED_FIELDS:
                self.assertIn(fld, intent)
            self.assertEqual(intent["pipeline"]["version"], "0.3.2")
            self.assertEqual(intent["state"], "checkpointed")
            self.assertFalse(intent["globally_atomic"])
        with self.subTest("unit-fields-and-fingerprints"):
            self.assertEqual(len(intent["units"]), 2)
            for u in intent["units"]:
                for ufld in ep.PUBLICATION_UNIT_RECORD_REQUIRED_FIELDS:
                    self.assertIn(ufld, u)
                self.assertTrue(u["staged_fingerprint"])
                self.assertTrue(len(u["frozen_membership"]) >= 1)
        with self.subTest("monotonic-operation-sequence"):
            seqs = [item["seq"] for item in intent["operation_sequence"]]
            self.assertEqual(seqs, list(range(1, len(seqs) + 1)))
        self.assertEqual(res["state"], "checkpointed")

    def test_03_corrupt_or_tampered_intent_rejected_with_code_3(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_int_03")
        intent_path = self.outdir / ".staging" / "run_int_03" / "02_megahit" / "publication-state.json"
        with self.subTest("corrupt-json"):
            intent_path.write_text("{corrupt", encoding="utf-8")
            with self.assertRaises(ep.ExecutionPlanInternalError):
                op.load_publication_intent(str(self.outdir), "02_megahit", "run_int_03")
        with self.subTest("wrong-schema-version"):
            bad = op.build_initial_intent(ep.plan_stage_publication("02_megahit", "run_int_03"))
            bad["schema_version"] = "99"
            with self.assertRaises(ep.ExecutionPlanInternalError):
                op.validate_publication_intent(bad)
        with self.subTest("non-monotonic-sequence"):
            bad = op.build_initial_intent(ep.plan_stage_publication("02_megahit", "run_int_03"))
            bad["operation_sequence"] = [{"seq": 2, "op": "skip", "unit_id": None, "state": "prepared", "detail": ""}]
            with self.assertRaises(ep.ExecutionPlanInternalError):
                op.validate_publication_intent(bad)

    def test_04_intent_temp_write_failure_preserves_prior_intent(self) -> None:
        with op.F06RunLock(self.outdir, "run_int_04") as lock:
            op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_int_04", lock_obj=lock)
        intent_path = self.outdir / ".staging" / "run_int_04" / "02_megahit" / "publication-state.json"
        before_bytes = intent_path.read_bytes()

        def _fail_replace(src: str, dst: str) -> None:
            raise OSError(errno.EIO, "simulated disk write failure")

        intent = op.load_publication_intent(str(self.outdir), "02_megahit", "run_int_04")
        with self.subTest("prior-intent-intact-and-temp-cleaned"):
            with self.assertRaises(OSError):
                op.persist_publication_intent(
                    str(self.outdir), intent, hooks=op.PublicationHooks(replace_fn=_fail_replace)
                )
            self.assertEqual(intent_path.read_bytes(), before_bytes)
            leftovers = [p.name for p in intent_path.parent.iterdir() if ".tmp." in p.name]
            self.assertEqual(leftovers, [])

    def test_05_intent_transient_not_f09d_persistent_inventory(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_int_05", cleanup_staging=True)
        with self.subTest("cleaned-after-checkpointed"):
            self.assertFalse((self.outdir / ".staging").exists())
            self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())
            self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())


# ==============================================================================
# 6. TestF09BStagePreparation
# ==============================================================================


class TestF09BStagePreparation(_TmpOutdirMixin):
    """Verify exclusive staging preparation, non-reuse of nonempty staging, and foreign-run isolation."""

    def test_01_prepares_exclusive_layout_without_touching_finals_or_checkpoints(self) -> None:
        (self.outdir / "02_assembly").mkdir(parents=True)
        final_f = self.outdir / "02_assembly" / "final.contigs.fa"
        final_f.write_text(">old\nACGT\n", encoding="utf-8")
        old_fp = _sha256_file(final_f)
        with op.F06RunLock(self.outdir, "run_prep_01") as lock:
            res = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_prep_01", lock_obj=lock)
        with self.subTest("layout-created"):
            stg_root = self.outdir / ".staging" / "run_prep_01" / "02_megahit"
            self.assertTrue(stg_root.is_dir())
            self.assertTrue((stg_root / ".backup").is_dir())
            self.assertTrue((stg_root / ".tmp").is_dir())
            self.assertTrue((stg_root / "publication-state.json").is_file())
            self.assertEqual(res["state"], "executing")
        with self.subTest("final-untouched"):
            self.assertEqual(_sha256_file(final_f), old_fp)
            self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())

    def test_02_refuses_to_reuse_preexisting_nonempty_staging(self) -> None:
        stg_dir = self.outdir / ".staging" / "run_prep_02" / "02_megahit" / "02_megahit_final_contigs"
        stg_dir.mkdir(parents=True)
        (stg_dir / "stale.fa").write_text(">stale\nACGT\n", encoding="utf-8")
        with op.F06RunLock(self.outdir, "run_prep_02") as lock:
            with self.assertRaises(op.PublicationRecoveryRequiredError):
                op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_prep_02", lock_obj=lock)

    def test_03_refuses_to_adopt_other_runs_active_backup_or_incomplete_publication(self) -> None:
        # Run 1 publishes and crashes after backup -> backup-only
        self._run_full_stage_publication("02_megahit", "run_prep_v1", variant="v1")

        def _crash_after_backup(step_name: str, _intent: Dict[str, Any]) -> None:
            if step_name.startswith("after-backup:"):
                raise SimulatedCrash("crash after backup")

        with op.F06RunLock(self.outdir, "run_prep_crash") as lock1:
            prep1 = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_prep_crash", lock_obj=lock1)
            _populate_staged_stage(self.outdir, "run_prep_crash", "02_megahit", prep1["plan"], variant="v2")
            with self.assertRaises(op.PublicationRecoveryRequiredError):
                op.publish_stage_units(
                    str(self.outdir),
                    "02_megahit",
                    "run_prep_crash",
                    lock_obj=lock1,
                    hooks=op.PublicationHooks(after_step_hook=_crash_after_backup),
                )

        # Run 2 MUST refuse preparation with recovery-required and preserve Run 1's backup!
        backup_path = (
            self.outdir / ".staging" / "run_prep_crash" / "02_megahit" / ".backup" / "02_megahit_final_contigs"
        )
        self.assertTrue(backup_path.is_file())
        with op.F06RunLock(self.outdir, "run_prep_other") as lock2:
            with self.assertRaises(op.PublicationRecoveryRequiredError):
                op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_prep_other", lock_obj=lock2)
        self.assertTrue(backup_path.is_file())

    def test_04_requires_valid_f06_ownership_before_staging(self) -> None:
        with self.subTest("missing-lock-rejected"):
            with self.assertRaises(op.PublicationOwnershipError):
                op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_prep_nolock")
            self.assertFalse((self.outdir / ".staging").exists())


# ==============================================================================
# 7. TestF09BStagedValidation
# ==============================================================================


class TestF09BStagedValidation(_TmpOutdirMixin):
    """Verify staged validation, unresolved-empty fail-closed, undeclared member rejection, and zero final writes."""

    def test_01_five_f09d_unresolved_empty_products_fail_closed(self) -> None:
        cases = [
            ("05a_vamb", "final_bins"),
            ("05b_metabinner", "final_bins"),
            ("05c_comebin", "final_bins"),
            ("06_refinement", "metawrap_50_10_bins"),
            ("09_filter_mags", "."),
        ]
        for idx, (sid, empty_subdir) in enumerate(cases):
            with self.subTest(f"unresolved-empty-{sid}"):
                rid = f"run_empty_{idx}"
                tpl = _default_stage_template_values(sid)
                with op.F06RunLock(self.outdir, rid) as lock:
                    prep = op.prepare_stage_staging(str(self.outdir), sid, rid, lock_obj=lock, template_values=tpl)
                    _populate_staged_stage(self.outdir, rid, sid, prep["plan"])
                    u_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
                    target_dir = u_dir if empty_subdir == "." else (u_dir / empty_subdir)
                    for fa in list(target_dir.glob("*.fa")):
                        fa.unlink()
                    with self.assertRaises(op.PublicationPreconditionError) as ctx:
                        op.validate_staged_stage(str(self.outdir), sid, rid, lock_obj=lock, template_values=tpl)
                    self.assertEqual(ctx.exception.status, "failed-before-publication")
                    self.assertFalse((self.outdir / prep["plan"]["units"][0]["final_path"]).exists())
                    self.assertFalse((self.outdir / ".checkpoints" / f"{sid}.config").exists())
                    self.assertFalse((self.outdir / ".checkpoints" / f"{sid}.done").exists())

    def test_02_rejects_corrupt_scientific_payloads_before_publication(self) -> None:
        corrupt_cases = [
            ("02_megahit", "02_megahit_final_contigs", lambda p: p.write_text("NOT_A_FASTA\n12345\n", encoding="utf-8")),
            ("08_checkm2", "08_checkm2_root_dir", lambda p: (p / "quality_report.tsv").write_text("Name\tCompleteness\tContamination\n", encoding="utf-8")),
            ("11_coverm", "11_coverm_root_dir", lambda p: (p / "abundance_sample1.tsv").write_text("only_one_col\nval\n", encoding="utf-8")),
            ("12a_taxonomy_summary", "12a_taxonomy_summary_meta", lambda p: p.write_text("{bad json", encoding="utf-8")),
        ]
        for idx, (sid, uid, corrupter) in enumerate(corrupt_cases):
            with self.subTest(f"corrupt-{sid}"):
                rid = f"run_corrupt_{idx}"
                with op.F06RunLock(self.outdir, rid) as lock:
                    prep = op.prepare_stage_staging(str(self.outdir), sid, rid, lock_obj=lock)
                    _populate_staged_stage(self.outdir, rid, sid, prep["plan"])
                    u_path = Path(next(u["staged_path_abs"] for u in prep["plan"]["units"] if u["unit_id"] == uid))
                    corrupter(u_path)
                    with self.assertRaises(op.PublicationPreconditionError) as ctx:
                        op.validate_staged_stage(str(self.outdir), sid, rid, lock_obj=lock)
                    self.assertEqual(ctx.exception.status, "failed-before-publication")
                    for u in prep["plan"]["units"]:
                        self.assertFalse((self.outdir / u["final_path"]).exists())

    def test_03_rejects_undeclared_member_and_temporary_inside_unit(self) -> None:
        with self.subTest("undeclared-rogue-file"):
            with op.F06RunLock(self.outdir, "run_undec_1") as lock:
                prep = op.prepare_stage_staging(str(self.outdir), "03_kraken2", "run_undec_1", lock_obj=lock)
                _populate_staged_stage(self.outdir, "run_undec_1", "03_kraken2", prep["plan"])
                u_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
                (u_dir / "rogue_unregistered.txt").write_text("rogue\n", encoding="utf-8")
                with self.assertRaises(op.PublicationPreconditionError) as ctx:
                    op.validate_staged_stage(str(self.outdir), "03_kraken2", "run_undec_1", lock_obj=lock)
                self.assertEqual(ctx.exception.code, "undeclared-member")
        with self.subTest("temporary-leaked-into-unit"):
            with op.F06RunLock(self.outdir, "run_undec_2") as lock:
                prep = op.prepare_stage_staging(str(self.outdir), "10_gtdbtk", "run_undec_2", lock_obj=lock)
                _populate_staged_stage(self.outdir, "run_undec_2", "10_gtdbtk", prep["plan"])
                u_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
                (u_dir / "tmp").mkdir()
                (u_dir / "tmp" / "scratch.tmp").write_text("tmp\n", encoding="utf-8")
                with self.assertRaises(op.PublicationPreconditionError) as ctx:
                    op.validate_staged_stage(str(self.outdir), "10_gtdbtk", "run_undec_2", lock_obj=lock)
                self.assertEqual(ctx.exception.code, "temporary-in-unit")

    def test_04_gtdbtk_empty_valid_domain_policy(self) -> None:
        with self.subTest("bac120-present-ar53-absent-valid"):
            res = self._run_full_stage_publication("10_gtdbtk", "run_gtdb_ok")
            self.assertEqual(res["state"], "checkpointed")
        with self.subTest("both-summaries-absent-fails"):
            with op.F06RunLock(self.outdir, "run_gtdb_empty") as lock:
                prep = op.prepare_stage_staging(str(self.outdir), "10_gtdbtk", "run_gtdb_empty", lock_obj=lock)
                _populate_staged_stage(self.outdir, "run_gtdb_empty", "10_gtdbtk", prep["plan"])
                u_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
                (u_dir / "gtdbtk.bac120.summary.tsv").unlink()
                with self.assertRaises(op.PublicationPreconditionError):
                    op.validate_staged_stage(str(self.outdir), "10_gtdbtk", "run_gtdb_empty", lock_obj=lock)

    def test_05_validators_never_write_final_paths(self) -> None:
        with op.F06RunLock(self.outdir, "run_val_nowrite") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "01_fastp", "run_val_nowrite", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_val_nowrite", "01_fastp", prep["plan"])
            op.validate_staged_stage(str(self.outdir), "01_fastp", "run_val_nowrite", lock_obj=lock)
            self.assertFalse((self.outdir / "01_qc").exists())
            self.assertFalse((self.outdir / ".checkpoints" / "01_fastp.config").exists())
            self.assertFalse((self.outdir / ".checkpoints" / "01_fastp.done").exists())

    def test_06_multi_unit_member_failure_publishes_zero_units(self) -> None:
        with op.F06RunLock(self.outdir, "run_multi_fail") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "04_mapping", "run_multi_fail", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_multi_fail", "04_mapping", prep["plan"])
            # Corrupt unit 2 (depth_matrix.txt) while unit 1 (04_mapping) is valid
            u2 = Path(next(u["staged_path_abs"] for u in prep["plan"]["units"] if u["unit_id"] == "04_mapping_jgi_depth_tsv"))
            u2.write_text("bad_header\n", encoding="utf-8")
            with self.assertRaises(op.PublicationPreconditionError):
                op.publish_stage_units(str(self.outdir), "04_mapping", "run_multi_fail", lock_obj=lock)
            self.assertFalse((self.outdir / "04_mapping").exists())
            self.assertFalse((self.outdir / "05_binning" / "depth_matrix.txt").exists())


# ==============================================================================
# 8. TestF09BFrozenMembership
# ==============================================================================


class TestF09BFrozenMembership(_TmpOutdirMixin):
    """Verify canonical lexical ordering, drift detection, and symlink/template/glob rejection during freeze."""

    def test_01_canonical_lexical_order_and_independent_sha256_match(self) -> None:
        with op.F06RunLock(self.outdir, "run_frz_01") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "03_kraken2", "run_frz_01", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_frz_01", "03_kraken2", prep["plan"], sample="sB")
            _populate_staged_stage(self.outdir, "run_frz_01", "03_kraken2", prep["plan"], sample="sA")
            frz = op.freeze_stage_membership(str(self.outdir), "03_kraken2", "run_frz_01", lock_obj=lock)
            members = frz["intent"]["units"][0]["frozen_membership"]
            rels = [m["relative_path"] for m in members]
            self.assertEqual(rels, sorted(rels, key=lambda s: s.encode("utf-8")))
            u_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
            for m in members:
                with self.subTest(f"member-sha-{m['relative_path']}"):
                    self.assertEqual(m["fingerprint"], _sha256_file(u_dir / m["relative_path"]))
                    self.assertEqual(m["size"], (u_dir / m["relative_path"]).stat().st_size)

    def test_02_post_freeze_add_remove_modify_replace_drift_blocks_publication(self) -> None:
        drift_ops = [
            ("add-file", lambda d: (d / "bracken_extra.txt").write_text("extra\n", encoding="utf-8")),
            ("remove-file", lambda d: (d / "bracken_sample1.txt").unlink()),
            ("modify-content", lambda d: (d / "bracken_sample1.txt").write_text("modified\n", encoding="utf-8")),
            (
                "replace-with-symlink",
                lambda d: (
                    (d / "bracken_sample1.txt").unlink(),
                    (d / "bracken_sample1.txt").symlink_to("kraken_report_sample1.txt"),
                ),
            ),
        ]
        for idx, (label, mutator) in enumerate(drift_ops):
            with self.subTest(f"drift-{label}"):
                sub_out = self.tmp_root / f"drift_out_{idx}"
                sub_out.mkdir()
                rid = f"run_drift_{idx}"
                with op.F06RunLock(sub_out, rid) as lock:
                    prep = op.prepare_stage_staging(str(sub_out), "03_kraken2", rid, lock_obj=lock)
                    _populate_staged_stage(sub_out, rid, "03_kraken2", prep["plan"])
                    op.validate_staged_stage(str(sub_out), "03_kraken2", rid, lock_obj=lock)
                    u_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
                    mutator(u_dir)
                    with self.assertRaises(op.PublicationDriftError):
                        op.publish_stage_units(str(sub_out), "03_kraken2", rid, lock_obj=lock)
                    self.assertFalse((sub_out / "03_kraken2").exists())

    def test_03_rejects_unresolved_template_or_glob_filenames_in_staging(self) -> None:
        for idx, bad_name in enumerate(("kraken_output_<sample>.txt", "bracken_*.txt", "report_?.txt")):
            with self.subTest(f"bad-name-{bad_name}"):
                sub_out = self.tmp_root / f"badname_out_{idx}"
                sub_out.mkdir()
                rid = f"run_badname_{idx}"
                with op.F06RunLock(sub_out, rid) as lock:
                    prep = op.prepare_stage_staging(str(sub_out), "03_kraken2", rid, lock_obj=lock)
                    u_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
                    (u_dir / bad_name).write_text("x\n", encoding="utf-8")
                    with self.assertRaises(op.PublicationPreconditionError):
                        op.freeze_stage_membership(str(sub_out), "03_kraken2", rid, lock_obj=lock)

    def test_04_does_not_follow_symlink_targets_during_freeze(self) -> None:
        outside = self.tmp_root / "outside_secret"
        outside.write_text("SECRET_DO_NOT_READ\n", encoding="utf-8")
        with op.F06RunLock(self.outdir, "run_frz_sym") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "05a_vamb", "run_frz_sym", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_frz_sym", "05a_vamb", prep["plan"])
            u_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
            (u_dir / "final_bins" / "evil.fa").symlink_to(outside)
            with self.assertRaises(op.PublicationSymlinkError):
                op.freeze_stage_membership(str(self.outdir), "05a_vamb", "run_frz_sym", lock_obj=lock)
        self.assertEqual(outside.read_text(encoding="utf-8"), "SECRET_DO_NOT_READ\n")

    def test_05_internal_relative_binner_symlinks_freeze_without_following(self) -> None:
        with op.F06RunLock(self.outdir, "run_frz_intsym") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "05a_vamb", "run_frz_intsym", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_frz_intsym", "05a_vamb", prep["plan"])
            frz = op.freeze_stage_membership(str(self.outdir), "05a_vamb", "run_frz_intsym", lock_obj=lock)
            members = {m["relative_path"]: m for m in frz["intent"]["units"][0]["frozen_membership"]}
            self.assertEqual(members["final_bins/bin_v1.fa"]["type"], "symlink")
            self.assertEqual(members["final_bins/bin_v1.fa"]["symlink_target"], "../vamb_out/bins/bin_v1.fna")
            self.assertIn("vamb_out/bins/bin_v1.fna", members)
            self.assertEqual(members["vamb_out/bins/bin_v1.fna"]["type"], "file")


# ==============================================================================
# 9. TestF09BAtomicFilePublication
# ==============================================================================


class TestF09BAtomicFilePublication(_TmpOutdirMixin):
    """Verify single-file publication uses one same-filesystem rename with fsync and zero partial visibility."""

    def test_01_new_single_file_publishes_via_single_rename_and_preserves_inode(self) -> None:
        renames: List[Tuple[str, str]] = []
        orig_rename = os.rename

        def _rec_rename(src: str, dst: str) -> None:
            renames.append((src, dst))
            orig_rename(src, dst)

        with op.F06RunLock(self.outdir, "run_file_01") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_file_01", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_file_01", "02_megahit", prep["plan"], variant="v1")
            staged_f = Path(prep["plan"]["units"][0]["staged_path_abs"])
            staged_ino = staged_f.stat().st_ino
            staged_sha = _sha256_file(staged_f)
            op.publish_stage(
                str(self.outdir),
                "02_megahit",
                "run_file_01",
                _sample_config_content("02_megahit", "v1"),
                lock_obj=lock,
                hooks=op.PublicationHooks(rename_fn=_rec_rename),
            )
        final_f = self.outdir / "02_assembly" / "final.contigs.fa"
        with self.subTest("single-rename-same-inode"):
            self.assertEqual(len(renames), 1)
            self.assertEqual(final_f.stat().st_ino, staged_ino)
            self.assertEqual(_sha256_file(final_f), staged_sha)
        with self.subTest("temporary-megahit-raw-never-published"):
            self.assertFalse((self.outdir / "02_assembly" / "megahit_raw").exists())

    def test_02_replacement_single_file_backs_up_renames_and_removes_backup_after_done(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_file_r1", variant="v1")
        final_f = self.outdir / "02_assembly" / "final.contigs.fa"
        old_sha = _sha256_file(final_f)
        seen_backup_before_done: List[bool] = []

        def _check_hook(step: str, _intent: Dict[str, Any]) -> None:
            bpath = self.outdir / ".staging" / "run_file_r2" / "02_megahit" / ".backup" / "02_megahit_final_contigs"
            if step in ("after-verify-all", "after-config", "after-done"):
                seen_backup_before_done.append(bpath.is_file() and _sha256_file(bpath) == old_sha)

        self._run_full_stage_publication(
            "02_megahit", "run_file_r2", variant="v2", hooks=op.PublicationHooks(after_step_hook=_check_hook)
        )
        with self.subTest("backup-retained-until-after-done"):
            self.assertEqual(seen_backup_before_done, [True, True, True])
        with self.subTest("backup-removed-after-done-and-new-final-visible"):
            bpath = self.outdir / ".staging" / "run_file_r2" / "02_megahit" / ".backup" / "02_megahit_final_contigs"
            self.assertFalse(bpath.exists())
            self.assertNotEqual(_sha256_file(final_f), old_sha)
            self.assertIn(">ctg_v2_1", final_f.read_text(encoding="utf-8"))

    def test_03_single_file_verifies_content_equivalence_and_rejects_toctou_swap(self) -> None:
        def _tamper_after_rename(step: str, _intent: Dict[str, Any]) -> None:
            if step.startswith("after-rename:"):
                (self.outdir / "02_assembly" / "final.contigs.fa").write_text(">tampered\nACGT\n", encoding="utf-8")

        with self.assertRaises(op.PublicationRecoveryRequiredError):
            self._run_full_stage_publication(
                "02_megahit", "run_file_toctou", hooks=op.PublicationHooks(after_step_hook=_tamper_after_rename)
            )
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.config").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())

    def test_04_summary_single_file_units_never_replace_shared_12_summary_root(self) -> None:
        self._run_full_stage_publication("12a_taxonomy_summary", "run_sum_a", variant="v1")
        sum_dir = self.outdir / "12_summary"
        sum_ino = sum_dir.stat().st_ino
        tax_sha = _sha256_file(sum_dir / "taxonomy_summary.tsv")

        self._run_full_stage_publication("12b_mag_summary", "run_sum_b", variant="v1")
        with self.subTest("shared-12-summary-inode-and-sibling-preserved"):
            self.assertEqual(sum_dir.stat().st_ino, sum_ino)
            self.assertEqual(_sha256_file(sum_dir / "taxonomy_summary.tsv"), tax_sha)
            self.assertTrue((sum_dir / "mag_summary.tsv").is_file())


# ==============================================================================
# 10. TestF09BAtomicDirectoryPublication
# ==============================================================================


class TestF09BAtomicDirectoryPublication(_TmpOutdirMixin):
    """Verify directory-root atomic rename, internal relative symlinks, and shared parent preservation."""

    def test_01_directory_root_publishes_via_one_rename_same_inode(self) -> None:
        renames: List[Tuple[str, str]] = []
        orig_rename = os.rename

        def _rec(src: str, dst: str) -> None:
            renames.append((src, dst))
            orig_rename(src, dst)

        with op.F06RunLock(self.outdir, "run_dir_01") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "05a_vamb", "run_dir_01", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_dir_01", "05a_vamb", prep["plan"], variant="v1")
            staged_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
            staged_ino = staged_dir.stat().st_ino
            op.publish_stage(
                str(self.outdir),
                "05a_vamb",
                "run_dir_01",
                _sample_config_content("05a_vamb", "v1"),
                lock_obj=lock,
                hooks=op.PublicationHooks(rename_fn=_rec),
            )
        final_dir = self.outdir / "05_binning" / "vamb"
        self.assertEqual(len(renames), 1)
        self.assertEqual(final_dir.stat().st_ino, staged_ino)
        self.assertTrue((final_dir / "final_bins" / "bin_v1.fa").is_symlink())
        self.assertEqual(
            os.readlink(final_dir / "final_bins" / "bin_v1.fa"), "../vamb_out/bins/bin_v1.fna"
        )
        self.assertTrue((final_dir / "final_bins" / "bin_v1.fa").is_file())

    def test_02_directory_replacement_preserves_shared_05_binning_and_sibling_binners(self) -> None:
        self._run_full_stage_publication("05a_vamb", "run_dir_vamb1", variant="v1")
        self._run_full_stage_publication("05c_comebin", "run_dir_cb1", variant="v1")
        bin_root_ino = (self.outdir / "05_binning").stat().st_ino
        cb_snap = _snapshot_tree(self.outdir / "05_binning" / "comebin")

        self._run_full_stage_publication("05a_vamb", "run_dir_vamb2", variant="v2")
        with self.subTest("shared-binning-root-and-comebin-untouched"):
            self.assertEqual((self.outdir / "05_binning").stat().st_ino, bin_root_ino)
            self.assertEqual(_snapshot_tree(self.outdir / "05_binning" / "comebin"), cb_snap)
            self.assertTrue((self.outdir / "05_binning" / "vamb" / "final_bins" / "bin_v2.fa").is_symlink())

    def test_03_directory_replacement_replaces_old_tree_cleanly_without_stale_members(self) -> None:
        self._run_full_stage_publication("08_checkm2", "run_dir_cm1", variant="v1")
        self.assertIn("bin_v1", (self.outdir / "08_checkm2" / "quality_report.tsv").read_text(encoding="utf-8"))
        self._run_full_stage_publication("08_checkm2", "run_dir_cm2", variant="v2")
        text = (self.outdir / "08_checkm2" / "quality_report.tsv").read_text(encoding="utf-8")
        self.assertIn("bin_v2", text)
        self.assertNotIn("bin_v1", text)
        self.assertFalse((self.outdir / "08_checkm2" / "diamond_output" / "stale.tsv").exists())

    def test_04_directory_post_publish_tamper_fails_verification_retains_backup(self) -> None:
        self._run_full_stage_publication("07_reassembly", "run_dir_ra1", variant="v1")
        old_snap = _snapshot_tree(self.outdir / "07_reassembly")

        def _tamper(step: str, _intent: Dict[str, Any]) -> None:
            if step.startswith("after-rename:"):
                (self.outdir / "07_reassembly" / "reassembled_bins" / "injected.fa").write_text(">x\nACGT\n", encoding="utf-8")

        with self.assertRaises(op.PublicationRecoveryRequiredError):
            self._run_full_stage_publication(
                "07_reassembly", "run_dir_ra2", variant="v2", hooks=op.PublicationHooks(after_step_hook=_tamper)
            )
        backup_dir = self.outdir / ".staging" / "run_dir_ra2" / "07_reassembly" / ".backup" / "07_reassembly_root_dir"
        self.assertTrue(backup_dir.is_dir())
        self.assertEqual(_snapshot_tree(backup_dir), old_snap)
        self.assertEqual(
            op.load_publication_intent(str(self.outdir), "07_reassembly", "run_dir_ra2")["state"],
            "recovery-required",
        )


# ==============================================================================
# 11. TestF09BPublicationSets
# ==============================================================================


class TestF09BPublicationSets(_TmpOutdirMixin):
    """Verify rooted-file-set and multi-unit-stage publication semantics."""

    def test_01_rooted_file_set_09_filter_mags_freezes_glob_members_and_publishes_exclusive_root(self) -> None:
        res = self._run_full_stage_publication("09_filter_mags", "run_set_01", variant="v1")
        intent = res["intent"]
        with self.subTest("exclusive-root-not-glob"):
            self.assertEqual(intent["stage_unit_model"], "rooted-file-set")
            self.assertEqual(intent["units"][0]["final_path"], "09_mags")
            rels = [m["relative_path"] for m in intent["units"][0]["frozen_membership"]]
            self.assertEqual(rels, ["mag_filter_manifest.tsv", "mag_v1.fa"])
        with self.subTest("published-mags-present"):
            self.assertTrue((self.outdir / "09_mags" / "mag_v1.fa").is_file())
            self.assertTrue((self.outdir / "09_mags" / "mag_filter_manifest.tsv").is_file())

    def test_02_rooted_file_set_01_fastp_and_11_coverm_publish_atomically(self) -> None:
        for sid in ("01_fastp", "03_kraken2", "11_coverm"):
            with self.subTest(f"rooted-file-set-{sid}"):
                res = self._run_full_stage_publication(sid, f"run_set_{sid}", variant="v1")
                self.assertEqual(res["intent"]["stage_unit_model"], "rooted-file-set")
                self.assertTrue(res["intent"]["globally_atomic"])
                self.assertTrue((self.outdir / ".checkpoints" / f"{sid}.done").is_file())

    def test_03_multi_unit_stage_04_mapping_publishes_both_roots_without_claiming_global_atomicity(self) -> None:
        res = self._run_full_stage_publication("04_mapping", "run_set_map1", variant="v1")
        intent = res["intent"]
        self.assertEqual(intent["stage_unit_model"], "multi-unit-stage")
        self.assertFalse(intent["globally_atomic"])
        self.assertEqual(len(intent["units"]), 2)
        self.assertTrue((self.outdir / "04_mapping" / "sample1_sorted.bam").is_file())
        self.assertTrue((self.outdir / "05_binning" / "depth_matrix.txt").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "04_mapping.config").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "04_mapping.done").is_file())

    def test_04_multi_unit_partial_failure_returns_recovery_required_and_skips_checkpoint(self) -> None:
        def _crash_after_unit1(step: str, _intent: Dict[str, Any]) -> None:
            if step == "after-rename:04_mapping_root_dir":
                raise SimulatedCrash("power loss between unit 1 and unit 2")

        with self.assertRaises(op.PublicationRecoveryRequiredError):
            self._run_full_stage_publication(
                "04_mapping", "run_set_partial", hooks=op.PublicationHooks(after_step_hook=_crash_after_unit1)
            )
        with self.subTest("unit1-published-unit2-absent-no-checkpoint"):
            self.assertTrue((self.outdir / "04_mapping").is_dir())
            self.assertFalse((self.outdir / "05_binning" / "depth_matrix.txt").exists())
            self.assertFalse((self.outdir / ".checkpoints" / "04_mapping.config").exists())
            self.assertFalse((self.outdir / ".checkpoints" / "04_mapping.done").exists())
        with self.subTest("inspection-classifies-recovery-required"):
            insp = op.inspect_stage_recovery(str(self.outdir), "04_mapping", run_id="run_set_partial")
            self.assertEqual(insp["classification"], "recovery-required")


# ==============================================================================
# 12. TestF09BPreviousOutputPreservation
# ==============================================================================


class TestF09BPreviousOutputPreservation(_TmpOutdirMixin):
    """Verify previous final outputs and checkpoints remain untouched until validated replacement."""

    def test_01_previous_final_and_checkpoint_unchanged_during_staging_and_execution(self) -> None:
        self._run_full_stage_publication("03_kraken2", "run_prev_1", variant="v1")
        snap_final = _snapshot_tree(self.outdir / "03_kraken2")
        cfg_before = (self.outdir / ".checkpoints" / "03_kraken2.config").read_bytes()
        done_before = (self.outdir / ".checkpoints" / "03_kraken2.done").read_bytes()

        with op.F06RunLock(self.outdir, "run_prev_2") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "03_kraken2", "run_prev_2", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_prev_2", "03_kraken2", prep["plan"], variant="v2")
            op.freeze_stage_membership(str(self.outdir), "03_kraken2", "run_prev_2", lock_obj=lock)
            op.validate_staged_stage(str(self.outdir), "03_kraken2", "run_prev_2", lock_obj=lock)
            # Even after full staged validation, BEFORE publish_stage_units, previous final & ckpts are untouched!
            self.assertEqual(_snapshot_tree(self.outdir / "03_kraken2"), snap_final)
            self.assertEqual((self.outdir / ".checkpoints" / "03_kraken2.config").read_bytes(), cfg_before)
            self.assertEqual((self.outdir / ".checkpoints" / "03_kraken2.done").read_bytes(), done_before)

    def test_02_tool_or_validator_failure_preserves_previous_final_and_checkpoints_byte_for_byte(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_prev_m1", variant="v1")
        old_sha = _sha256_file(self.outdir / "02_assembly" / "final.contigs.fa")
        old_cfg = (self.outdir / ".checkpoints" / "02_megahit.config").read_bytes()

        with op.F06RunLock(self.outdir, "run_prev_m2") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_prev_m2", lock_obj=lock)
            # Tool wrote invalid FASTA into staging
            Path(prep["plan"]["units"][0]["staged_path_abs"]).write_text("CORRUPT_OUTPUT\n", encoding="utf-8")
            with self.assertRaises(op.PublicationPreconditionError):
                op.publish_stage(
                    str(self.outdir),
                    "02_megahit",
                    "run_prev_m2",
                    _sample_config_content("02_megahit", "v2"),
                    lock_obj=lock,
                )
        self.assertEqual(_sha256_file(self.outdir / "02_assembly" / "final.contigs.fa"), old_sha)
        self.assertEqual((self.outdir / ".checkpoints" / "02_megahit.config").read_bytes(), old_cfg)
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())

    def test_03_ambiguous_backup_never_deleted_automatically(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_amb_1", variant="v1")
        with op.F06RunLock(self.outdir, "run_amb_2") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_amb_2", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_amb_2", "02_megahit", prep["plan"], variant="v2")
            amb_backup = (
                self.outdir / ".staging" / "run_amb_2" / "02_megahit" / ".backup" / "02_megahit_final_contigs"
            )
            amb_backup.write_text(">mystery_backup\nACGT\n", encoding="utf-8")
            amb_sha = _sha256_file(amb_backup)
            with self.assertRaises(op.PublicationRecoveryRequiredError):
                op.validate_staged_stage(str(self.outdir), "02_megahit", "run_amb_2", lock_obj=lock)
            self.assertTrue(amb_backup.is_file())
            self.assertEqual(_sha256_file(amb_backup), amb_sha)

    def test_04_backup_tampered_before_removal_is_preserved_and_flags_recovery_required(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_btamp_1", variant="v1")
        bpath = self.outdir / ".staging" / "run_btamp_2" / "02_megahit" / ".backup" / "02_megahit_final_contigs"

        def _tamper_backup_after_done(step: str, _intent: Dict[str, Any]) -> None:
            if step == "after-done":
                bpath.write_text(">tampered_backup\nACGT\n", encoding="utf-8")

        with self.assertRaises(op.PublicationRecoveryRequiredError):
            self._run_full_stage_publication(
                "02_megahit",
                "run_btamp_2",
                variant="v2",
                hooks=op.PublicationHooks(after_step_hook=_tamper_backup_after_done),
            )
        self.assertTrue(bpath.is_file(), "Ambiguous tampered backup must NOT be deleted automatically")


# ==============================================================================
# 13. TestF09BPublicationFailures
# ==============================================================================


class TestF09BPublicationFailures(_TmpOutdirMixin):
    """Verify failure handling at rename, fsync, verification, config write, and done write."""

    def test_01_rename_failure_before_mutation_preserves_final_and_skips_checkpoints(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_fail_1", variant="v1")
        old_sha = _sha256_file(self.outdir / "02_assembly" / "final.contigs.fa")

        def _fail_rename(src: str, dst: str) -> None:
            raise OSError(errno.EACCES, "simulated rename permission error")

        with self.assertRaises(op.PublicationRecoveryRequiredError):
            self._run_full_stage_publication(
                "02_megahit", "run_fail_2", variant="v2", hooks=op.PublicationHooks(rename_fn=_fail_rename)
            )
        self.assertEqual(_sha256_file(self.outdir / "02_assembly" / "final.contigs.fa"), old_sha)

    def test_02_rename_failure_after_backup_leaves_detectable_backup_only_state(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_fail_b1", variant="v1")
        call_num = [0]
        orig_rename = os.rename

        def _fail_second_rename(src: str, dst: str) -> None:
            call_num[0] += 1
            if call_num[0] == 2:
                raise OSError(errno.EIO, "simulated failure renaming staged->final")
            orig_rename(src, dst)

        with self.assertRaises(op.PublicationRecoveryRequiredError):
            self._run_full_stage_publication(
                "02_megahit", "run_fail_b2", variant="v2", hooks=op.PublicationHooks(rename_fn=_fail_second_rename)
            )
        insp = op.inspect_stage_recovery(str(self.outdir), "02_megahit", run_id="run_fail_b2")
        self.assertEqual(insp["classification"], "recovery-required")
        self.assertTrue(
            (self.outdir / ".staging" / "run_fail_b2" / "02_megahit" / ".backup" / "02_megahit_final_contigs").is_file()
        )

    def test_03_config_write_failure_prevents_done_and_preserves_backup(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_fail_c1", variant="v1")
        (self.outdir / ".checkpoints" / "02_megahit.config").unlink()
        (self.outdir / ".checkpoints" / "02_megahit.done").unlink()
        orig_replace = os.replace

        def _fail_config_replace(src: str, dst: str) -> None:
            if dst.endswith("02_megahit.config"):
                raise OSError(errno.ENOSPC, "simulated ENOSPC writing .config")
            orig_replace(src, dst)

        with self.assertRaises(op.PublicationRecoveryRequiredError):
            self._run_full_stage_publication(
                "02_megahit", "run_fail_c2", variant="v2", hooks=op.PublicationHooks(replace_fn=_fail_config_replace)
            )
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.config").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())
        self.assertTrue(
            (self.outdir / ".staging" / "run_fail_c2" / "02_megahit" / ".backup" / "02_megahit_final_contigs").is_file()
        )

    def test_04_done_write_failure_retains_valid_final_and_backup_without_done(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_fail_d1", variant="v1")
        (self.outdir / ".checkpoints" / "02_megahit.config").unlink()
        (self.outdir / ".checkpoints" / "02_megahit.done").unlink()
        orig_replace = os.replace

        def _fail_done_replace(src: str, dst: str) -> None:
            if dst.endswith("02_megahit.done"):
                raise OSError(errno.ENOSPC, "simulated ENOSPC writing .done")
            orig_replace(src, dst)

        with self.assertRaises(op.PublicationRecoveryRequiredError):
            self._run_full_stage_publication(
                "02_megahit", "run_fail_d2", variant="v2", hooks=op.PublicationHooks(replace_fn=_fail_done_replace)
            )
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.config").is_file())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())
        self.assertTrue(
            (self.outdir / ".staging" / "run_fail_d2" / "02_megahit" / ".backup" / "02_megahit_final_contigs").is_file()
        )

    def test_05_abort_before_publication_marks_intent_failed_cleanly(self) -> None:
        with op.F06RunLock(self.outdir, "run_abort_01") as lock:
            op.prepare_stage_staging(str(self.outdir), "03_kraken2", "run_abort_01", lock_obj=lock)
        res = op.abort_stage_staging(str(self.outdir), "03_kraken2", "run_abort_01", reason="tool-crash")
        self.assertEqual(res["state"], "failed")
        insp = op.inspect_stage_recovery(str(self.outdir), "03_kraken2", run_id="run_abort_01")
        self.assertEqual(insp["classification"], "staging-residual")


# ==============================================================================
# 14. TestF09BCrashConsistency
# ==============================================================================


class TestF09BCrashConsistency(_TmpOutdirMixin):
    """Simulate crashes at every single publication boundary and verify detection & safe recovery."""

    def test_01_crash_after_backup_detected_as_backup_only_and_safely_restored_for_same_run(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_cr_v1", variant="v1")
        old_sha = _sha256_file(self.outdir / "02_assembly" / "final.contigs.fa")

        def _crash(step: str, _intent: Dict[str, Any]) -> None:
            if step == "after-backup:02_megahit_final_contigs":
                raise SimulatedCrash("SIGKILL after backup")

        # Simulate abrupt crash where intent stays in 'publishing' (as on real SIGKILL!)
        with op.F06RunLock(self.outdir, "run_cr_b") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_cr_b", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_cr_b", "02_megahit", prep["plan"], variant="v2")
            op.validate_staged_stage(str(self.outdir), "02_megahit", "run_cr_b", lock_obj=lock)
            try:
                op.publish_stage_units(
                    str(self.outdir),
                    "02_megahit",
                    "run_cr_b",
                    lock_obj=lock,
                    hooks=op.PublicationHooks(after_step_hook=_crash),
                )
            except op.PublicationRecoveryRequiredError:
                pass
            # Simulate raw SIGKILL state (intent persisted right after backup with state='publishing')
            intent = op.load_publication_intent(str(self.outdir), "02_megahit", "run_cr_b")
            intent["state"] = "publishing"
            op.persist_publication_intent(str(self.outdir), intent)

            insp = op.inspect_stage_recovery(str(self.outdir), "02_megahit", run_id="run_cr_b")
            self.assertEqual(insp["classification"], "backup-only")
            self.assertTrue(insp["automatic_recovery_allowed"])

            # Another run MUST NOT recover run_cr_b's backup
            insp_other = op.inspect_stage_recovery(str(self.outdir), "02_megahit", run_id="run_other")
            self.assertFalse(insp_other["automatic_recovery_allowed"])

            # Same run safely restores previous final from verified backup
            rec = op.recover_stage(str(self.outdir), "02_megahit", "run_cr_b", lock_obj=lock)
            self.assertTrue(rec["recovery_performed"])
            self.assertEqual(rec["status"], "restored")
            self.assertEqual(_sha256_file(self.outdir / "02_assembly" / "final.contigs.fa"), old_sha)

    def test_02_crash_after_publish_before_verify_detected_as_published_unverified(self) -> None:
        def _crash(step: str, _intent: Dict[str, Any]) -> None:
            if step == "after-publish-all":
                raise SimulatedCrash("SIGKILL after publish before verify")

        with op.F06RunLock(self.outdir, "run_cr_pub") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "08_checkm2", "run_cr_pub", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_cr_pub", "08_checkm2", prep["plan"], variant="v1")
            try:
                op.publish_stage_units(
                    str(self.outdir),
                    "08_checkm2",
                    "run_cr_pub",
                    lock_obj=lock,
                    hooks=op.PublicationHooks(after_step_hook=_crash),
                )
            except op.PublicationRecoveryRequiredError:
                pass
            # Restore SIGKILL-accurate pre-handler intent state 'published'
            intent = op.load_publication_intent(str(self.outdir), "08_checkm2", "run_cr_pub")
            intent["state"] = "published"
            op.persist_publication_intent(str(self.outdir), intent)

            insp = op.inspect_stage_recovery(str(self.outdir), "08_checkm2", run_id="run_cr_pub")
            self.assertEqual(insp["classification"], "published-unverified")
            self.assertTrue(insp["automatic_recovery_allowed"])

            rec = op.recover_stage(
                str(self.outdir),
                "08_checkm2",
                "run_cr_pub",
                lock_obj=lock,
                config_content=_sample_config_content("08_checkm2", "v1"),
            )
            self.assertTrue(rec["recovery_performed"])
            self.assertEqual(rec["status"], "checkpointed")
            self.assertTrue((self.outdir / ".checkpoints" / "08_checkm2.done").is_file())

    def test_03_crash_after_verify_before_config_detected_as_verified_no_config(self) -> None:
        with op.F06RunLock(self.outdir, "run_cr_ver") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_cr_ver", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_cr_ver", "02_megahit", prep["plan"], variant="v1")
            op.publish_stage_units(str(self.outdir), "02_megahit", "run_cr_ver", lock_obj=lock)

            insp = op.inspect_stage_recovery(str(self.outdir), "02_megahit", run_id="run_cr_ver")
            self.assertEqual(insp["classification"], "verified-no-config")
            self.assertTrue(insp["automatic_recovery_allowed"])

            rec = op.recover_stage(
                str(self.outdir),
                "02_megahit",
                "run_cr_ver",
                lock_obj=lock,
                config_content=_sample_config_content("02_megahit", "v1"),
            )
            self.assertTrue(rec["recovery_performed"])
            self.assertEqual(rec["status"], "checkpointed")

    def test_04_crash_after_config_before_done_detected_as_config_no_done(self) -> None:
        cfg_text = _sample_config_content("02_megahit", "v1")

        def _crash(step: str, _intent: Dict[str, Any]) -> None:
            if step == "after-config":
                raise SimulatedCrash("SIGKILL after .config before .done")

        with op.F06RunLock(self.outdir, "run_cr_cfg") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_cr_cfg", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_cr_cfg", "02_megahit", prep["plan"], variant="v1")
            op.publish_stage_units(str(self.outdir), "02_megahit", "run_cr_cfg", lock_obj=lock)
            try:
                op.publish_stage_checkpoints(
                    str(self.outdir),
                    "02_megahit",
                    "run_cr_cfg",
                    cfg_text,
                    lock_obj=lock,
                    hooks=op.PublicationHooks(after_step_hook=_crash),
                )
            except op.PublicationRecoveryRequiredError:
                pass
            intent = op.load_publication_intent(str(self.outdir), "02_megahit", "run_cr_cfg")
            intent["state"] = "checkpoint-configured"
            op.persist_publication_intent(str(self.outdir), intent)

            insp = op.inspect_stage_recovery(str(self.outdir), "02_megahit", run_id="run_cr_cfg")
            self.assertEqual(insp["classification"], "config-no-done")
            self.assertTrue(insp["automatic_recovery_allowed"])

            rec = op.recover_stage(
                str(self.outdir), "02_megahit", "run_cr_cfg", lock_obj=lock, config_content=cfg_text
            )
            self.assertTrue(rec["recovery_performed"])
            self.assertEqual(rec["status"], "checkpointed")

    def test_05_crash_after_done_before_backup_removal_detected_and_safely_cleaned(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_cr_done1", variant="v1")

        def _crash(step: str, _intent: Dict[str, Any]) -> None:
            if step == "after-done":
                raise SimulatedCrash("SIGKILL after .done before backup removal")

        with op.F06RunLock(self.outdir, "run_cr_done2") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_cr_done2", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_cr_done2", "02_megahit", prep["plan"], variant="v2")
            op.publish_stage_units(str(self.outdir), "02_megahit", "run_cr_done2", lock_obj=lock)
            try:
                op.publish_stage_checkpoints(
                    str(self.outdir),
                    "02_megahit",
                    "run_cr_done2",
                    _sample_config_content("02_megahit", "v2"),
                    lock_obj=lock,
                    hooks=op.PublicationHooks(after_step_hook=_crash),
                )
            except op.PublicationRecoveryRequiredError:
                pass

            insp = op.inspect_stage_recovery(str(self.outdir), "02_megahit", run_id="run_cr_done2")
            self.assertEqual(insp["classification"], "checkpointed-backup-residual")
            self.assertTrue(insp["automatic_recovery_allowed"])

            rec = op.recover_stage(str(self.outdir), "02_megahit", "run_cr_done2", lock_obj=lock)
            self.assertTrue(rec["recovery_performed"])
            self.assertEqual(rec["classification"], "clean")
            self.assertFalse(
                (self.outdir / ".staging" / "run_cr_done2" / "02_megahit" / ".backup" / "02_megahit_final_contigs").exists()
            )


# ==============================================================================
# 15. TestF09BCheckpointOrdering
# ==============================================================================


class TestF09BCheckpointOrdering(_TmpOutdirMixin):
    """Enforce exact validate -> publish -> fsync -> verify -> .config -> fsync -> .done -> fsync order."""

    def test_01_exact_event_order_verified_through_hooks(self) -> None:
        order: List[str] = []
        orig_rename = os.rename
        orig_replace = os.replace

        def _rec_rename(src: str, dst: str) -> None:
            order.append(f"rename:{Path(dst).name}")
            orig_rename(src, dst)

        def _rec_replace(src: str, dst: str) -> None:
            name = Path(dst).name
            if name in ("04_mapping.config", "04_mapping.done"):
                order.append(f"ckpt:{name}")
            orig_replace(src, dst)

        def _rec_step(step: str, _intent: Dict[str, Any]) -> None:
            if step in ("after-intent", "after-verify-all", "after-config", "after-done"):
                order.append(f"step:{step}")

        self._run_full_stage_publication(
            "04_mapping",
            "run_ord_01",
            hooks=op.PublicationHooks(rename_fn=_rec_rename, replace_fn=_rec_replace, after_step_hook=_rec_step),
        )
        self.assertEqual(
            order,
            [
                "step:after-intent",
                "rename:04_mapping",
                "rename:depth_matrix.txt",
                "step:after-verify-all",
                "ckpt:04_mapping.config",
                "step:after-config",
                "ckpt:04_mapping.done",
                "step:after-done",
            ],
        )

    def test_02_done_without_config_is_invalid_state(self) -> None:
        (self.outdir / ".checkpoints").mkdir(parents=True)
        (self.outdir / ".checkpoints" / "02_megahit.done").write_bytes(b"")
        insp = op.inspect_stage_recovery(str(self.outdir), "02_megahit")
        self.assertEqual(insp["classification"], "invalid-state")
        self.assertEqual(insp["reason"], "done-without-valid-config")

    def test_03_config_without_valid_publication_is_invalid_state(self) -> None:
        (self.outdir / ".checkpoints").mkdir(parents=True)
        (self.outdir / ".checkpoints" / "02_megahit.config").write_text(
            _sample_config_content("02_megahit"), encoding="utf-8"
        )
        insp = op.inspect_stage_recovery(str(self.outdir), "02_megahit")
        self.assertEqual(insp["classification"], "invalid-state")
        self.assertEqual(insp["reason"], "config-without-valid-publication")

    def test_04_cannot_publish_checkpoints_before_verified_state(self) -> None:
        with op.F06RunLock(self.outdir, "run_ord_04") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_ord_04", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_ord_04", "02_megahit", prep["plan"])
            op.validate_staged_stage(str(self.outdir), "02_megahit", "run_ord_04", lock_obj=lock)
            with self.assertRaises(ep.ExecutionPlanInternalError):
                op.publish_stage_checkpoints(
                    str(self.outdir), "02_megahit", "run_ord_04", _sample_config_content("02_megahit"), lock_obj=lock
                )
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.config").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())

    def test_05_empty_config_rejected_before_writing_checkpoints(self) -> None:
        with op.F06RunLock(self.outdir, "run_ord_05") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_ord_05", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_ord_05", "02_megahit", prep["plan"])
            op.publish_stage_units(str(self.outdir), "02_megahit", "run_ord_05", lock_obj=lock)
            with self.assertRaises(op.PublicationPreconditionError):
                op.publish_stage_checkpoints(str(self.outdir), "02_megahit", "run_ord_05", "   \n", lock_obj=lock)
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())


# ==============================================================================
# 16. TestF09BSymlinkSafety
# ==============================================================================


class TestF09BSymlinkSafety(_TmpOutdirMixin):
    """Verify rejection of external symlinks in parents, staged trees, backups, final leaves, and TOCTOU drift."""

    def test_01_rejects_external_symlink_in_final_parent_and_staging_root(self) -> None:
        outside = self.tmp_root / "outside_dir"
        outside.mkdir()
        sentinel = outside / "protected.txt"
        sentinel.write_text("UNTOUCHED\n", encoding="utf-8")

        with self.subTest("external-final-parent-symlink"):
            (self.outdir / "02_assembly").symlink_to(outside)
            with op.F06RunLock(self.outdir, "run_sym_p1") as lock:
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_sym_p1", lock_obj=lock)
            (self.outdir / "02_assembly").unlink()
            self.assertEqual(sentinel.read_text(encoding="utf-8"), "UNTOUCHED\n")

        with self.subTest("staging-root-replaced-by-symlink"):
            (self.outdir / ".staging").symlink_to(outside)
            with op.F06RunLock(self.outdir, "run_sym_p2") as lock:
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_sym_p2", lock_obj=lock)
            (self.outdir / ".staging").unlink()
            self.assertEqual(sentinel.read_text(encoding="utf-8"), "UNTOUCHED\n")

    def test_02_rejects_external_symlink_inside_staged_tree_never_modifies_target(self) -> None:
        outside = self.tmp_root / "outside_file.fa"
        outside.write_text(">secret\nACGT\n", encoding="utf-8")
        with op.F06RunLock(self.outdir, "run_sym_tree") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "09_filter_mags", "run_sym_tree", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_sym_tree", "09_filter_mags", prep["plan"])
            u_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
            (u_dir / "escaped.fa").symlink_to(outside)
            with self.assertRaises(op.PublicationSymlinkError):
                op.validate_staged_stage(str(self.outdir), "09_filter_mags", "run_sym_tree", lock_obj=lock)
        self.assertEqual(outside.read_text(encoding="utf-8"), ">secret\nACGT\n")
        self.assertFalse((self.outdir / "09_mags").exists())

    def test_03_rejects_backup_symlink_and_leaf_final_symlink(self) -> None:
        outside = self.tmp_root / "outside_leaf.fa"
        outside.write_text(">external_leaf\nACGT\n", encoding="utf-8")

        with self.subTest("leaf-final-symlink"):
            (self.outdir / "02_assembly").mkdir(parents=True)
            (self.outdir / "02_assembly" / "final.contigs.fa").symlink_to(outside)
            with op.F06RunLock(self.outdir, "run_sym_leaf") as lock:
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_sym_leaf", lock_obj=lock)
            (self.outdir / "02_assembly" / "final.contigs.fa").unlink()
            self.assertEqual(outside.read_text(encoding="utf-8"), ">external_leaf\nACGT\n")

        with self.subTest("backup-symlink"):
            with op.F06RunLock(self.outdir, "run_sym_bkp") as lock:
                prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_sym_bkp", lock_obj=lock)
                _populate_staged_stage(self.outdir, "run_sym_bkp", "02_megahit", prep["plan"])
                bpath = self.outdir / ".staging" / "run_sym_bkp" / "02_megahit" / ".backup" / "02_megahit_final_contigs"
                bpath.symlink_to(outside)
                with self.assertRaises((op.PublicationSymlinkError, ep.ExecutionPlanInternalError)):
                    op.validate_staged_stage(str(self.outdir), "02_megahit", "run_sym_bkp", lock_obj=lock)
                self.assertTrue(bpath.is_symlink())
                self.assertEqual(outside.read_text(encoding="utf-8"), ">external_leaf\nACGT\n")

    def test_04_rejects_symlink_drift_injected_after_validation(self) -> None:
        outside = self.tmp_root / "outside_postval.fa"
        outside.write_text(">postval\nACGT\n", encoding="utf-8")
        with op.F06RunLock(self.outdir, "run_sym_drift") as lock:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_sym_drift", lock_obj=lock)
            _populate_staged_stage(self.outdir, "run_sym_drift", "02_megahit", prep["plan"])
            op.validate_staged_stage(str(self.outdir), "02_megahit", "run_sym_drift", lock_obj=lock)
            staged_f = Path(prep["plan"]["units"][0]["staged_path_abs"])
            staged_f.unlink()
            staged_f.symlink_to(outside)
            with self.assertRaises((op.PublicationSymlinkError, ep.ExecutionPlanInternalError)):
                op.publish_stage_units(str(self.outdir), "02_megahit", "run_sym_drift", lock_obj=lock)
        self.assertFalse((self.outdir / "02_assembly" / "final.contigs.fa").exists())
        self.assertEqual(outside.read_text(encoding="utf-8"), ">postval\nACGT\n")

    def test_05_rejects_symlinked_checkpoint_dir_or_lock_file(self) -> None:
        outside = self.tmp_root / "outside_ctl"
        outside.mkdir()
        with self.subTest("preexisting-symlinked-checkpoints-dir-blocks-prepare"):
            out_pre = self.tmp_root / "out_symck_pre"
            out_pre.mkdir()
            (out_pre / ".checkpoints").symlink_to(outside)
            with op.F06RunLock(out_pre, "run_sym_ck_pre") as lock:
                with self.assertRaises(op.PublicationRecoveryRequiredError):
                    op.prepare_stage_staging(str(out_pre), "02_megahit", "run_sym_ck_pre", lock_obj=lock)
            self.assertEqual(list(outside.iterdir()), [])

        with self.subTest("toctou-symlinked-checkpoints-dir-blocks-checkpoint-write"):
            with op.F06RunLock(self.outdir, "run_sym_ck") as lock:
                prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_sym_ck", lock_obj=lock)
                _populate_staged_stage(self.outdir, "run_sym_ck", "02_megahit", prep["plan"])
                op.publish_stage_units(str(self.outdir), "02_megahit", "run_sym_ck", lock_obj=lock)
                (self.outdir / ".checkpoints").symlink_to(outside)
                with self.assertRaises(op.PublicationSymlinkError):
                    op.publish_stage_checkpoints(
                        str(self.outdir), "02_megahit", "run_sym_ck", _sample_config_content("02_megahit"), lock_obj=lock
                    )
            self.assertEqual(list(outside.iterdir()), [])
            (self.outdir / ".checkpoints").unlink()

        with self.subTest("symlinked-run-lock"):
            lk_out = self.tmp_root / "out_symlock"
            lk_out.mkdir()
            (lk_out / ".metanexus-run.lock").symlink_to(outside / "lock_target")
            with self.assertRaises(op.PublicationSymlinkError):
                op.F06RunLock(lk_out, "run_sym_lk").acquire()


# ==============================================================================
# 17. TestF09BCrossDeviceSafety
# ==============================================================================


class TestF09BCrossDeviceSafety(_TmpOutdirMixin):
    """Verify pre-rename device-identity checks, EXDEV fail-closed, and absolute prohibition of copy fallbacks."""

    def test_01_different_st_dev_fails_closed_before_rename_preserving_previous_final(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_dev_v1", variant="v1")
        old_sha = _sha256_file(self.outdir / "02_assembly" / "final.contigs.fa")
        orig_lstat = os.lstat

        class _FakeStat:
            def __init__(self, real_st: os.stat_result, dev_override: int) -> None:
                self._real = real_st
                self.st_dev = dev_override

            def __getattr__(self, name: str) -> Any:
                return getattr(self._real, name)

        def _fake_lstat(path: str) -> Any:
            real_st = orig_lstat(path)
            if "02_assembly" in str(path):
                return _FakeStat(real_st, real_st.st_dev + 999)
            return real_st

        with op.F06RunLock(self.outdir, "run_dev_v2") as lock:
            with self.assertRaises(op.PublicationCrossDeviceError) as ctx:
                op.prepare_stage_staging(
                    str(self.outdir),
                    "02_megahit",
                    "run_dev_v2",
                    lock_obj=lock,
                    hooks=op.PublicationHooks(lstat_fn=_fake_lstat),
                )
            self.assertEqual(ctx.exception.code, "EXDEV")
        self.assertEqual(_sha256_file(self.outdir / "02_assembly" / "final.contigs.fa"), old_sha)

    def test_02_exdev_on_rename_fails_closed_with_zero_copy_fallback(self) -> None:
        self._run_full_stage_publication("08_checkm2", "run_exdev_v1", variant="v1")
        old_snap = _snapshot_tree(self.outdir / "08_checkm2")

        def _raise_exdev(src: str, dst: str) -> None:
            raise OSError(errno.EXDEV, "Invalid cross-device link")

        with self.assertRaises(op.PublicationCrossDeviceError) as ctx:
            self._run_full_stage_publication(
                "08_checkm2", "run_exdev_v2", variant="v2", hooks=op.PublicationHooks(rename_fn=_raise_exdev)
            )
        self.assertEqual(ctx.exception.code, "EXDEV")
        self.assertEqual(_snapshot_tree(self.outdir / "08_checkm2"), old_snap)

    def test_03_exdev_on_new_destination_leaves_destination_absent_and_no_checkpoint(self) -> None:
        def _raise_exdev(src: str, dst: str) -> None:
            raise OSError(errno.EXDEV, "Invalid cross-device link")

        with self.assertRaises(op.PublicationCrossDeviceError):
            self._run_full_stage_publication(
                "02_megahit", "run_exdev_new", variant="v1", hooks=op.PublicationHooks(rename_fn=_raise_exdev)
            )
        self.assertFalse((self.outdir / "02_assembly" / "final.contigs.fa").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.config").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())

    def test_04_ast_audit_proves_output_publication_forbids_shutil_move_copy_and_rsync(self) -> None:
        tree = ast.parse(OUTPUT_PUB_SCRIPT.read_text(encoding="utf-8"), filename=str(OUTPUT_PUB_SCRIPT))
        imported_modules: Set[str] = set()
        called_attrs: Set[str] = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    imported_modules.add(alias.name)
            elif isinstance(node, ast.ImportFrom) and node.module:
                imported_modules.add(node.module)
            elif isinstance(node, ast.Attribute):
                called_attrs.add(node.attr)
        with self.subTest("no-shutil-or-subprocess-import"):
            self.assertNotIn("shutil", imported_modules)
            self.assertNotIn("subprocess", imported_modules)
        with self.subTest("no-copy-move-helpers"):
            for forbidden in ("move", "copy", "copy2", "copyfile", "copytree", "rmtree"):
                self.assertNotIn(forbidden, called_attrs)
        with self.subTest("no-rsync-invocation"):
            code_lines = [
                ln for ln in OUTPUT_PUB_SCRIPT.read_text(encoding="utf-8").splitlines()
                if not ln.lstrip().startswith("#") and "rsync forbidden" not in ln
            ]
            self.assertNotIn("rsync", "\n".join(code_lines))


# ==============================================================================
# 18. TestF09BConcurrentRuns
# ==============================================================================


class TestF09BConcurrentRuns(_TmpOutdirMixin):
    """Verify F-06 exclusive ownership, revalidation across all 6 boundaries, and concurrent reader visibility."""

    def test_01_only_one_concurrent_run_can_hold_f06_lock_and_publish(self) -> None:
        with op.F06RunLock(self.outdir, "run_owner_1") as owner_lock:
            with self.subTest("second-run-lock-contention"):
                with self.assertRaises(op.PublicationOwnershipError):
                    op.F06RunLock(self.outdir, "run_contender_2").acquire()
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_owner_1", lock_obj=owner_lock)
            _populate_staged_stage(self.outdir, "run_owner_1", "02_megahit", prep["plan"], variant="v1")
            res = op.publish_stage(
                str(self.outdir),
                "02_megahit",
                "run_owner_1",
                _sample_config_content("02_megahit", "v1"),
                lock_obj=owner_lock,
            )
            self.assertEqual(res["state"], "checkpointed")

    def test_02_ownership_revalidated_at_all_six_required_boundaries(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_own_base", variant="v1")
        phases_seen: List[str] = []

        def _record_owner(_outdir: str, _rid: str, phase: str) -> None:
            phases_seen.append(phase)

        self._run_full_stage_publication(
            "02_megahit", "run_own_check", variant="v2", hooks=op.PublicationHooks(ownership_verifier=_record_owner)
        )
        for prefix in (
            "before-staging",
            "before-validation",
            "before-rename",
            "before-config",
            "before-done",
            "before-backup-removal",
        ):
            with self.subTest(f"revalidated-{prefix}"):
                self.assertTrue(
                    any(p.startswith(prefix) for p in phases_seen),
                    f"Missing ownership check '{prefix}' in {phases_seen}",
                )

    def test_03_lost_ownership_mid_publication_halts_before_checkpoint_and_backup_removal(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_lost_1", variant="v1")
        for fail_phase in ("before-rename:02_megahit_final_contigs", "before-config", "before-done", "before-backup-removal"):
            with self.subTest(f"lose-ownership-at-{fail_phase}"):
                rid = f"run_lost_{fail_phase.replace(':', '_').replace('-', '_')}"
                out_sub = self.tmp_root / f"out_{rid}"
                out_sub.mkdir()
                with op.F06RunLock(out_sub, f"{rid}_init") as init_lk:
                    p0 = op.prepare_stage_staging(str(out_sub), "02_megahit", f"{rid}_init", lock_obj=init_lk)
                    _populate_staged_stage(out_sub, f"{rid}_init", "02_megahit", p0["plan"], variant="v1")
                    op.publish_stage(
                        str(out_sub), "02_megahit", f"{rid}_init", _sample_config_content("02_megahit", "v1"), lock_obj=init_lk
                    )

                def _deny_at(_o: str, _r: str, ph: str, target: str = fail_phase) -> None:
                    if ph == target:
                        raise op.PublicationOwnershipError(f"lost lock at {ph}", after_mutation=(ph != "before-rename:02_megahit_final_contigs"))

                with op.F06RunLock(out_sub, rid) as lk:
                    p1 = op.prepare_stage_staging(str(out_sub), "02_megahit", rid, lock_obj=lk)
                    _populate_staged_stage(out_sub, rid, "02_megahit", p1["plan"], variant="v2")
                    with self.assertRaises(op.PublicationError):
                        op.publish_stage(
                            str(out_sub),
                            "02_megahit",
                            rid,
                            _sample_config_content("02_megahit", "v2"),
                            lock_obj=lk,
                            hooks=op.PublicationHooks(ownership_verifier=_deny_at),
                        )

    def test_04_other_run_cannot_publish_or_remove_owned_staging_or_backup(self) -> None:
        with op.F06RunLock(self.outdir, "run_alice") as lk_a:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_alice", lock_obj=lk_a)
            _populate_staged_stage(self.outdir, "run_alice", "02_megahit", prep["plan"], variant="v1")
            op.validate_staged_stage(str(self.outdir), "02_megahit", "run_alice", lock_obj=lk_a)

        # Bob acquires lock later and attempts to publish Alice's staged data or tamper run_id
        with op.F06RunLock(self.outdir, "run_bob") as lk_b:
            with self.subTest("bob-cannot-publish-using-alice-run-id"):
                with self.assertRaises(op.PublicationOwnershipError):
                    op.publish_stage_units(str(self.outdir), "02_megahit", "run_alice", lock_obj=lk_b)
            with self.subTest("bob-cannot-recover-alice-staging"):
                rec = op.recover_stage(str(self.outdir), "02_megahit", "run_bob", lock_obj=lk_b)
                self.assertFalse(rec["recovery_performed"])
        # Alice's staging remains intact
        self.assertTrue(
            (self.outdir / ".staging" / "run_alice" / "02_megahit" / "02_megahit_final_contigs" / "final.contigs.fa").is_file()
        )

    def test_05_concurrent_reader_during_atomic_publication_never_sees_corrupt_partial_file(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_rdr_v1", variant="v1")
        final_f = self.outdir / "02_assembly" / "final.contigs.fa"
        valid_payloads = {
            final_f.read_text(encoding="utf-8"),
        }
        stop_evt = threading.Event()
        bad_reads: List[str] = []

        def _reader() -> None:
            while not stop_evt.is_set():
                try:
                    txt = final_f.read_text(encoding="utf-8")
                    if txt not in valid_payloads and not txt.startswith(">ctg_v2_1\n"):
                        bad_reads.append(txt)
                except FileNotFoundError:
                    # Brief atomic replacement gap between backup rename and staged rename is expected for backup-then-rename;
                    # a reader NEVER observes a partially copied/truncated payload!
                    pass

        t = threading.Thread(target=_reader, daemon=True)
        t.start()
        try:
            self._run_full_stage_publication("02_megahit", "run_rdr_v2", variant="v2")
        finally:
            stop_evt.set()
            t.join(timeout=5.0)
        self.assertEqual(bad_reads, [])
        self.assertTrue(final_f.read_text(encoding="utf-8").startswith(">ctg_v2_1\n"))


# ==============================================================================
# 19. TestF09BPlanAndDryRun
# ==============================================================================


class TestF09BPlanAndDryRun(_TmpOutdirMixin):
    """Verify read-only publication-plan, --plan/--dry-run zero-write contract, and exit codes 2/3."""

    def test_01_publication_plan_cli_single_and_all_stages_reports_all_required_fields(self) -> None:
        required_keys = {
            "stage_id",
            "run_id",
            "staging_root",
            "stage_unit_model",
            "units",
            "same_filesystem_requirement",
            "previous_output_policy",
            "checkpoint_order",
            "recovery_classification",
            "writes_performed",
        }
        with self.subTest("single-stage-04-mapping"):
            res = _run_py_cli(
                str(EXECUTION_PLAN_SCRIPT),
                "publication-plan",
                "--stage",
                "04_mapping",
                "--run-id",
                "run_plan_01",
                "--outdir",
                str(self.outdir),
                "--inspect",
                "--format",
                "json",
            )
            self.assertEqual(res.returncode, 0, msg=res.stderr)
            data = json.loads(res.stdout)
            self.assertTrue(required_keys.issubset(data.keys()), msg=f"Missing: {required_keys - set(data.keys())}")
            self.assertEqual(data["stage_id"], "04_mapping")
            self.assertEqual(data["run_id"], "run_plan_01")
            self.assertEqual(data["stage_unit_model"], "multi-unit-stage")
            self.assertFalse(data["globally_atomic"])
            self.assertEqual(data["same_filesystem_requirement"], "mandatory-same-device-no-exdev-fallback")
            self.assertEqual(data["checkpoint_order"], EXPECTED_CHECKPOINT_ORDER)
            self.assertEqual(data["recovery_classification"], "clean")
            self.assertFalse(data["writes_performed"])
            for u in data["units"]:
                self.assertIn("unit_id", u)
                self.assertIn("unit_type", u)
                self.assertIn("final_path", u)
                self.assertIn("backup_path", u)

        with self.subTest("all-stages-plan"):
            res = _run_py_cli(
                str(EXECUTION_PLAN_SCRIPT),
                "publication-plan",
                "--all-stages",
                "--run-id",
                "run_plan_all",
                "--outdir",
                str(self.outdir),
                "--inspect",
                "--format",
                "json",
            )
            self.assertEqual(res.returncode, 0, msg=res.stderr)
            payload = json.loads(res.stdout)
            self.assertFalse(payload["writes_performed"])
            self.assertEqual([s["stage_id"] for s in payload["stages"]], EXPECTED_STAGE_ORDER)
            for s in payload["stages"]:
                self.assertTrue(required_keys.issubset(s.keys()))
                self.assertFalse(s["writes_performed"])

    def test_02_pipeline_plan_and_dry_run_create_nothing_in_outdir(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "plan_dry_fx")
        fresh_out = self.tmp_root / "plan_dry_outdir"
        self.assertFalse(fresh_out.exists())
        for flag in ("--plan", "--dry-run"):
            with self.subTest(f"pipeline-{flag}"):
                proc = fx.run_cli(fx.base_exec_args(outdir=fresh_out) + [flag])
                self.assertEqual(proc.returncode, 0, msg=f"{flag} failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
                self.assertFalse(fresh_out.exists(), f"{flag} must not create OUTDIR")
                self.assertFalse((fresh_out / ".staging").exists())
                self.assertFalse((fresh_out / ".checkpoints").exists())
                self.assertFalse((fresh_out / ".metanexus-run.lock").exists())
                self.assertFalse((fresh_out / "logs").exists())
                self.assertEqual(fx.stub_invocations(), [])

    def test_03_public_argument_errors_return_exit_code_2(self) -> None:
        bad_cli_cases = [
            ("bad-run-id-traversal", [str(EXECUTION_PLAN_SCRIPT), "publication-plan", "--stage", "02_megahit", "--run-id", "../escape"]),
            ("unknown-stage", [str(EXECUTION_PLAN_SCRIPT), "publication-plan", "--stage", "99_nonexistent", "--run-id", "run_ok"]),
            ("synthetic-pipeline-scope", [str(EXECUTION_PLAN_SCRIPT), "publication-plan", "--stage", "pipeline", "--run-id", "run_ok"]),
            ("invalid-template-json", [str(EXECUTION_PLAN_SCRIPT), "publication-plan", "--stage", "02_megahit", "--run-id", "run_ok", "--template-values", "{bad"]),
            ("output-pub-bad-run-id", [str(OUTPUT_PUB_SCRIPT), "inspect", "--outdir", str(self.outdir), "--stage", "02_megahit", "--run-id", "bad/run"]),
            ("output-pub-unknown-stage", [str(OUTPUT_PUB_SCRIPT), "inspect", "--outdir", str(self.outdir), "--stage", "does_not_exist"]),
        ]
        for label, argv in bad_cli_cases:
            with self.subTest(label):
                proc = _run_py_cli(*argv)
                self.assertEqual(proc.returncode, 2, msg=f"Expected exit 2 for {label}, got {proc.returncode}: {proc.stderr}")

    def test_04_internal_contract_errors_return_exit_code_3_with_empty_stdout(self) -> None:
        scripts_to_run = [
            (
                "invalid-state-transition",
                "from scripts import execution_plan as ep; ep.validate_publication_state_transition('not-prepared', 'checkpointed')",
            ),
            (
                "unknown-state",
                "from scripts import execution_plan as ep; ep.validate_publication_state('bogus-state')",
            ),
            (
                "shared-root-in-plan",
                "from scripts import execution_plan as ep; "
                "p = ep.plan_stage_publication('02_megahit', 'run_ic3'); "
                "p['units'][0]['final_path'] = '05_binning'; "
                "ep.validate_stage_publication_plan(p)",
            ),
            (
                "corrupt-intent-json",
                f"from scripts import output_publication as op; op.load_publication_intent({str(self.outdir)!r}, '02_megahit', 'run_corrupt_ic3')",
            ),
        ]
        # Plant a corrupt intent for the fourth subtest
        corrupt_dir = self.outdir / ".staging" / "run_corrupt_ic3" / "02_megahit"
        corrupt_dir.mkdir(parents=True, exist_ok=True)
        (corrupt_dir / "publication-state.json").write_text("{CORRUPT", encoding="utf-8")

        for label, code in scripts_to_run:
            with self.subTest(label):
                wrapper = (
                    "import sys\n"
                    "from scripts import execution_plan as ep\n"
                    "try:\n"
                    f"    {code}\n"
                    "except ep.ExecutionPlanInternalError as exc:\n"
                    "    print(f'[ERROR] {exc}', file=sys.stderr)\n"
                    "    sys.exit(3)\n"
                )
                proc = _run_py_cli("-c", wrapper)
                self.assertEqual(proc.returncode, 3, msg=f"{label}: rc={proc.returncode}, stderr={proc.stderr}")
                self.assertEqual(proc.stdout, "", msg=f"{label} must emit empty stdout on internal code 3")


# ==============================================================================
# 20. TestF09BReadOnlyInspection
# ==============================================================================


class TestF09BReadOnlyInspection(_TmpOutdirMixin):
    """Verify all 9 recovery classifications, zero filesystem mutations, and non-expansion safety."""

    def test_01_all_nine_recovery_classifications_accurately_classified(self) -> None:
        observed: Set[str] = set()

        with self.subTest("clean"):
            out = self.tmp_root / "cls_clean"
            out.mkdir()
            insp = op.inspect_stage_recovery(str(out), "02_megahit")
            self.assertEqual(insp["classification"], "clean")
            self.assertFalse(insp["writes_performed"])
            observed.add(insp["classification"])

        with self.subTest("staging-residual"):
            out = self.tmp_root / "cls_stg"
            out.mkdir()
            with op.F06RunLock(out, "run_cls_stg") as lk:
                op.prepare_stage_staging(str(out), "02_megahit", "run_cls_stg", lock_obj=lk)
            insp = op.inspect_stage_recovery(str(out), "02_megahit", run_id="run_cls_stg")
            self.assertEqual(insp["classification"], "staging-residual")
            self.assertFalse(insp["writes_performed"])
            observed.add(insp["classification"])

        with self.subTest("backup-only"):
            out = self.tmp_root / "cls_bkp"
            out.mkdir()
            with op.F06RunLock(out, "run_bkp1") as lk1:
                p1 = op.prepare_stage_staging(str(out), "02_megahit", "run_bkp1", lock_obj=lk1)
                _populate_staged_stage(out, "run_bkp1", "02_megahit", p1["plan"], variant="v1")
                op.publish_stage(str(out), "02_megahit", "run_bkp1", _sample_config_content("02_megahit", "v1"), lock_obj=lk1)
            with op.F06RunLock(out, "run_bkp2") as lk2:
                p2 = op.prepare_stage_staging(str(out), "02_megahit", "run_bkp2", lock_obj=lk2)
                _populate_staged_stage(out, "run_bkp2", "02_megahit", p2["plan"], variant="v2")
                try:
                    op.publish_stage_units(
                        str(out),
                        "02_megahit",
                        "run_bkp2",
                        lock_obj=lk2,
                        hooks=op.PublicationHooks(
                            after_step_hook=lambda s, _i: (_ for _ in ()).throw(SimulatedCrash(s)) if s.startswith("after-backup:") else None
                        ),
                    )
                except op.PublicationRecoveryRequiredError:
                    pass
                intent = op.load_publication_intent(str(out), "02_megahit", "run_bkp2")
                intent["state"] = "publishing"
                op.persist_publication_intent(str(out), intent)
            insp = op.inspect_stage_recovery(str(out), "02_megahit", run_id="run_bkp2")
            self.assertEqual(insp["classification"], "backup-only")
            self.assertTrue(insp["automatic_recovery_allowed"])
            observed.add(insp["classification"])

        with self.subTest("published-unverified"):
            out = self.tmp_root / "cls_pub"
            out.mkdir()
            with op.F06RunLock(out, "run_pub") as lk:
                p = op.prepare_stage_staging(str(out), "02_megahit", "run_pub", lock_obj=lk)
                _populate_staged_stage(out, "run_pub", "02_megahit", p["plan"], variant="v1")
                try:
                    op.publish_stage_units(
                        str(out),
                        "02_megahit",
                        "run_pub",
                        lock_obj=lk,
                        hooks=op.PublicationHooks(
                            after_step_hook=lambda s, _i: (_ for _ in ()).throw(SimulatedCrash(s)) if s == "after-publish-all" else None
                        ),
                    )
                except op.PublicationRecoveryRequiredError:
                    pass
                intent = op.load_publication_intent(str(out), "02_megahit", "run_pub")
                intent["state"] = "published"
                op.persist_publication_intent(str(out), intent)
            insp = op.inspect_stage_recovery(str(out), "02_megahit", run_id="run_pub")
            self.assertEqual(insp["classification"], "published-unverified")
            observed.add(insp["classification"])

        with self.subTest("verified-no-config"):
            out = self.tmp_root / "cls_ver"
            out.mkdir()
            with op.F06RunLock(out, "run_ver") as lk:
                p = op.prepare_stage_staging(str(out), "02_megahit", "run_ver", lock_obj=lk)
                _populate_staged_stage(out, "run_ver", "02_megahit", p["plan"], variant="v1")
                op.publish_stage_units(str(out), "02_megahit", "run_ver", lock_obj=lk)
            insp = op.inspect_stage_recovery(str(out), "02_megahit", run_id="run_ver")
            self.assertEqual(insp["classification"], "verified-no-config")
            observed.add(insp["classification"])

        with self.subTest("config-no-done"):
            out = self.tmp_root / "cls_cfg"
            out.mkdir()
            with op.F06RunLock(out, "run_cfg") as lk:
                p = op.prepare_stage_staging(str(out), "02_megahit", "run_cfg", lock_obj=lk)
                _populate_staged_stage(out, "run_cfg", "02_megahit", p["plan"], variant="v1")
                op.publish_stage_units(str(out), "02_megahit", "run_cfg", lock_obj=lk)
                try:
                    op.publish_stage_checkpoints(
                        str(out),
                        "02_megahit",
                        "run_cfg",
                        _sample_config_content("02_megahit", "v1"),
                        lock_obj=lk,
                        hooks=op.PublicationHooks(
                            after_step_hook=lambda s, _i: (_ for _ in ()).throw(SimulatedCrash(s)) if s == "after-config" else None
                        ),
                    )
                except op.PublicationRecoveryRequiredError:
                    pass
                intent = op.load_publication_intent(str(out), "02_megahit", "run_cfg")
                intent["state"] = "checkpoint-configured"
                op.persist_publication_intent(str(out), intent)
            insp = op.inspect_stage_recovery(str(out), "02_megahit", run_id="run_cfg")
            self.assertEqual(insp["classification"], "config-no-done")
            observed.add(insp["classification"])

        with self.subTest("checkpointed-backup-residual"):
            out = self.tmp_root / "cls_ckbkp"
            out.mkdir()
            with op.F06RunLock(out, "run_ckb1") as lk1:
                p1 = op.prepare_stage_staging(str(out), "02_megahit", "run_ckb1", lock_obj=lk1)
                _populate_staged_stage(out, "run_ckb1", "02_megahit", p1["plan"], variant="v1")
                op.publish_stage(str(out), "02_megahit", "run_ckb1", _sample_config_content("02_megahit", "v1"), lock_obj=lk1)
            with op.F06RunLock(out, "run_ckb2") as lk2:
                p2 = op.prepare_stage_staging(str(out), "02_megahit", "run_ckb2", lock_obj=lk2)
                _populate_staged_stage(out, "run_ckb2", "02_megahit", p2["plan"], variant="v2")
                op.publish_stage_units(str(out), "02_megahit", "run_ckb2", lock_obj=lk2)
                try:
                    op.publish_stage_checkpoints(
                        str(out),
                        "02_megahit",
                        "run_ckb2",
                        _sample_config_content("02_megahit", "v2"),
                        lock_obj=lk2,
                        hooks=op.PublicationHooks(
                            after_step_hook=lambda s, _i: (_ for _ in ()).throw(SimulatedCrash(s)) if s == "after-done" else None
                        ),
                    )
                except op.PublicationRecoveryRequiredError:
                    pass
            insp = op.inspect_stage_recovery(str(out), "02_megahit", run_id="run_ckb2")
            self.assertEqual(insp["classification"], "checkpointed-backup-residual")
            observed.add(insp["classification"])

        with self.subTest("recovery-required"):
            out = self.tmp_root / "cls_recreq"
            out.mkdir()
            bkp_dir = out / ".staging" / "run_orphan" / "02_megahit" / ".backup"
            bkp_dir.mkdir(parents=True)
            (bkp_dir / "02_megahit_final_contigs").write_text(">orphan\nACGT\n", encoding="utf-8")
            insp = op.inspect_stage_recovery(str(out), "02_megahit")
            self.assertEqual(insp["classification"], "recovery-required")
            observed.add(insp["classification"])

        with self.subTest("invalid-state"):
            out = self.tmp_root / "cls_inv"
            out.mkdir()
            (out / ".checkpoints").mkdir()
            (out / ".checkpoints" / "02_megahit.done").write_bytes(b"")
            insp = op.inspect_stage_recovery(str(out), "02_megahit")
            self.assertEqual(insp["classification"], "invalid-state")
            observed.add(insp["classification"])

        self.assertEqual(observed, EXPECTED_RECOVERY_CLASSIFICATIONS)

    def test_02_inspection_produces_zero_filesystem_mutations_across_states(self) -> None:
        # Absent OUTDIR stays absent
        absent = self.tmp_root / "never_created_out"
        insp_abs = op.inspect_stage_recovery(str(absent), "02_megahit")
        self.assertEqual(insp_abs["classification"], "clean")
        self.assertFalse(absent.exists())

        # Populated OUTDIR with residual staging + backup stays byte-for-byte unchanged
        with op.F06RunLock(self.outdir, "run_ro_1") as lk:
            p = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_ro_1", lock_obj=lk)
            _populate_staged_stage(self.outdir, "run_ro_1", "02_megahit", p["plan"], variant="v1")
        snap_before = _snapshot_tree(self.outdir)

        insp = op.inspect_stage_recovery(str(self.outdir), "02_megahit", run_id="run_ro_1")
        self.assertFalse(insp["writes_performed"])

        cli_insp = _run_py_cli(
            str(OUTPUT_PUB_SCRIPT), "inspect", "--outdir", str(self.outdir), "--stage", "02_megahit", "--run-id", "run_ro_1"
        )
        self.assertEqual(cli_insp.returncode, 0, msg=cli_insp.stderr)
        self.assertFalse(json.loads(cli_insp.stdout)["writes_performed"])

        plan_insp = _run_py_cli(
            str(EXECUTION_PLAN_SCRIPT),
            "publication-plan",
            "--stage",
            "02_megahit",
            "--run-id",
            "run_ro_1",
            "--outdir",
            str(self.outdir),
            "--inspect",
            "--format",
            "json",
        )
        self.assertEqual(plan_insp.returncode, 0, msg=plan_insp.stderr)
        self.assertFalse(json.loads(plan_insp.stdout)["writes_performed"])

        self.assertEqual(_snapshot_tree(self.outdir), snap_before)

    def test_03_inspection_does_not_expand_live_globs_follow_external_symlinks_or_recover(self) -> None:
        outside = self.tmp_root / "outside_inspect_target"
        outside.mkdir()
        secret = outside / "secret.fa"
        secret.write_text(">secret\nACGT\n", encoding="utf-8")

        (self.outdir / "09_mags").mkdir()
        (self.outdir / "09_mags" / "external_link.fa").symlink_to(secret)
        (self.outdir / "09_mags" / "glob_star_*.fa").write_text(">glob\nACGT\n", encoding="utf-8")
        snap_before = _snapshot_tree(self.outdir)

        insp = op.inspect_stage_recovery(str(self.outdir), "09_filter_mags")
        self.assertFalse(insp["writes_performed"])
        self.assertFalse(insp["finals"]["09_filter_mags_root_dir"]["valid"])
        self.assertEqual(secret.read_text(encoding="utf-8"), ">secret\nACGT\n")
        self.assertEqual(_snapshot_tree(self.outdir), snap_before)

    def test_04_inspection_reports_checkpoints_lock_and_fingerprints_accurately(self) -> None:
        pub = self._run_full_stage_publication("04_mapping", "run_insp_meta", variant="v1")
        insp = op.inspect_stage_recovery(str(self.outdir), "04_mapping", run_id="run_insp_meta")
        self.assertEqual(insp["classification"], "clean")
        self.assertTrue(insp["checkpoints"]["config_exists"])
        self.assertTrue(insp["checkpoints"]["config_nonempty"])
        self.assertTrue(insp["checkpoints"]["done_exists"])
        self.assertEqual(insp["lock"]["status"], "present")
        self.assertEqual(insp["lock"]["owner_run_id"], "run_insp_meta")
        for u in pub["intent"]["units"]:
            uid = u["unit_id"]
            self.assertTrue(insp["finals"][uid]["valid"])
            self.assertEqual(insp["finals"][uid]["fingerprint"], u["staged_fingerprint"])


# ==============================================================================
# 21. TestF09BDeterminism
# ==============================================================================


class TestF09BDeterminism(_TmpOutdirMixin):
    """Verify byte-identical deterministic JSON plans, frozen memberships, and read-only inspections."""

    def test_01_repeated_publication_plan_json_is_byte_identical(self) -> None:
        renders = [
            ep.render_stage_publication_plan_json("04_mapping", "run_det_01", outdir=str(self.outdir))
            for _ in range(3)
        ]
        self.assertEqual(renders[0], renders[1])
        self.assertEqual(renders[1], renders[2])

        cli_outputs = [
            _run_py_cli(
                str(EXECUTION_PLAN_SCRIPT),
                "publication-plan",
                "--all-stages",
                "--run-id",
                "run_det_all",
                "--format",
                "json",
            ).stdout
            for _ in range(2)
        ]
        self.assertEqual(cli_outputs[0], cli_outputs[1])

    def test_02_frozen_membership_is_byte_identical_regardless_of_file_creation_order(self) -> None:
        d1 = self.outdir / "order_a"
        d2 = self.outdir / "order_b"
        d1.mkdir()
        d2.mkdir()
        files = [
            ("sub_b/z.txt", b"zeta\n"),
            ("sub_a/a.txt", b"alpha\n"),
            ("m.txt", b"mid\n"),
            ("sub_a/b.txt", b"beta\n"),
            ("0_first.txt", b"zero\n"),
        ]
        for rel, content in files:
            p = d1 / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(content)
        for rel, content in reversed(files):
            p = d2 / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(content)

        m1, fp1 = op.freeze_unit_membership(str(d1), "directory-root", outdir_real=str(self.outdir.resolve()))
        m2, fp2 = op.freeze_unit_membership(str(d2), "directory-root", outdir_real=str(self.outdir.resolve()))
        self.assertEqual(m1, m2)
        self.assertEqual(fp1, fp2)
        rels = [m["relative_path"] for m in m1]
        self.assertEqual(rels, sorted(rels, key=lambda s: s.encode("utf-8")))

    def test_03_repeated_read_only_recovery_inspection_is_byte_identical(self) -> None:
        self._run_full_stage_publication("01_fastp", "run_det_insp", variant="v1")
        dumps = [
            json.dumps(op.inspect_stage_recovery(str(self.outdir), "01_fastp", run_id="run_det_insp"), sort_keys=True)
            for _ in range(3)
        ]
        self.assertEqual(dumps[0], dumps[1])
        self.assertEqual(dumps[1], dumps[2])

    def test_04_plan_units_across_all_16_stages_follow_canonical_order(self) -> None:
        for sid in EXPECTED_STAGE_ORDER:
            p = ep.plan_stage_publication(sid, "run_det_order", template_values=_default_stage_template_values(sid))
            final_paths = [u["final_path"] for u in p["units"]]
            self.assertEqual(final_paths, sorted(final_paths, key=lambda s: s.encode("utf-8")), msg=sid)


# ==============================================================================
# 22. TestF09BStageCoverage
# ==============================================================================


class TestF09BStageCoverage(_TmpOutdirMixin):
    """Focused F-09B lifecycle coverage across ALL 16 canonical MetaNexus stages."""

    def test_01_all_16_stages_full_staged_validation_publication_verification_and_checkpoint(self) -> None:
        for sid in EXPECTED_STAGE_ORDER:
            exp_model, exp_global_atomic, exp_units = EXPECTED_STAGE_MODELS[sid]
            with self.subTest(stage=sid):
                stage_out = self.tmp_root / f"cov_full_{sid}"
                stage_out.mkdir()
                rid = f"run_cov_{sid}"
                tv = _default_stage_template_values(sid)
                with op.F06RunLock(stage_out, rid) as lk:
                    prep = op.prepare_stage_staging(str(stage_out), sid, rid, lock_obj=lk, template_values=tv)
                    plan = prep["plan"]
                    self.assertEqual(plan["stage_unit_model"], exp_model)
                    self.assertEqual(plan["globally_atomic"], exp_global_atomic)
                    self.assertEqual([(u["unit_type"], u["final_path"]) for u in plan["units"]], exp_units)
                    # Finals do not exist during staged execution
                    for u in plan["units"]:
                        self.assertFalse((stage_out / u["final_path"]).exists())
                    _populate_staged_stage(stage_out, rid, sid, plan, variant="v1")
                    res = op.publish_stage(
                        str(stage_out),
                        sid,
                        rid,
                        _sample_config_content(sid, "v1"),
                        lock_obj=lk,
                        template_values=tv,
                    )
                    self.assertEqual(res["state"], "checkpointed")
                    for u in plan["units"]:
                        self.assertTrue((stage_out / u["final_path"]).exists())
                    self.assertTrue((stage_out / ".checkpoints" / f"{sid}.config").is_file())
                    self.assertTrue((stage_out / ".checkpoints" / f"{sid}.done").is_file())

    def test_02_all_16_stages_replacement_preserves_previous_final_and_removes_backup_after_done(self) -> None:
        for sid in EXPECTED_STAGE_ORDER:
            with self.subTest(stage=sid):
                stage_out = self.tmp_root / f"cov_repl_{sid}"
                stage_out.mkdir()
                tv = _default_stage_template_values(sid)
                rid1 = f"run_r1_{sid}"
                with op.F06RunLock(stage_out, rid1) as lk1:
                    p1 = op.prepare_stage_staging(str(stage_out), sid, rid1, lock_obj=lk1, template_values=tv)
                    _populate_staged_stage(stage_out, rid1, sid, p1["plan"], variant="v1")
                    r1 = op.publish_stage(
                        str(stage_out), sid, rid1, _sample_config_content(sid, "v1"), lock_obj=lk1, template_values=tv
                    )
                v1_fps = {u["unit_id"]: u["staged_fingerprint"] for u in r1["intent"]["units"]}

                # Failed v2 staging preserves v1 finals untouched
                rid_fail = f"run_rf_{sid}"
                with op.F06RunLock(stage_out, rid_fail) as lkf:
                    op.prepare_stage_staging(str(stage_out), sid, rid_fail, lock_obj=lkf, template_values=tv)
                    with self.assertRaises(op.PublicationError):
                        op.validate_staged_stage(str(stage_out), sid, rid_fail, lock_obj=lkf, template_values=tv)
                insp_mid = op.inspect_stage_recovery(str(stage_out), sid, template_values=tv)
                for uid, fp in v1_fps.items():
                    self.assertEqual(insp_mid["finals"][uid]["fingerprint"], fp)

                # Valid v2 replaces atomically per unit and removes private backups after .done
                rid2 = f"run_r2_{sid}"
                with op.F06RunLock(stage_out, rid2) as lk2:
                    p2 = op.prepare_stage_staging(str(stage_out), sid, rid2, lock_obj=lk2, template_values=tv)
                    _populate_staged_stage(stage_out, rid2, sid, p2["plan"], variant="v2")
                    r2 = op.publish_stage(
                        str(stage_out),
                        sid,
                        rid2,
                        _sample_config_content(sid, "v2"),
                        lock_obj=lk2,
                        cleanup_completed_staging=True,
                        template_values=tv,
                    )
                self.assertEqual(r2["state"], "checkpointed")
                for u in r2["intent"]["units"]:
                    self.assertEqual(u["previous_fingerprint"], v1_fps[u["unit_id"]])
                    self.assertEqual(u["publication_status"], "backup-removed")
                    self.assertFalse((stage_out / u["backup_path"]).exists())

    def test_03_all_16_stages_never_publish_shared_roots_and_forbid_partial_unit_publication(self) -> None:
        for sid in EXPECTED_STAGE_ORDER:
            with self.subTest(stage=sid):
                tv = _default_stage_template_values(sid)
                plan = ep.plan_stage_publication(sid, f"run_sh_{sid}", template_values=tv)
                for u in plan["units"]:
                    self.assertNotIn(u["final_path"], EXPECTED_FORBIDDEN_SHARED_ROOTS)
                    self.assertTrue(u["staged_path"].startswith(f".staging/run_sh_{sid}/{sid}/{u['unit_id']}"))
                    self.assertEqual(u["backup_path"], f".staging/run_sh_{sid}/{sid}/.backup/{u['unit_id']}")

                stage_out = self.tmp_root / f"cov_part_{sid}"
                stage_out.mkdir()
                rid = f"run_pt_{sid}"
                with op.F06RunLock(stage_out, rid) as lk:
                    prep = op.prepare_stage_staging(str(stage_out), sid, rid, lock_obj=lk, template_values=tv)
                    _populate_staged_stage(stage_out, rid, sid, prep["plan"], variant="v1")
                    # Corrupt staged payload of the first unit
                    u0 = prep["plan"]["units"][0]
                    u0_abs = Path(u0["staged_path_abs"])
                    if u0["unit_type"] == "single-file":
                        u0_abs.write_bytes(b"")
                    else:
                        (u0_abs / "undeclared_rogue.bin").write_bytes(b"ROGUE")
                    with self.assertRaises(op.PublicationPreconditionError):
                        op.publish_stage(
                            str(stage_out), sid, rid, _sample_config_content(sid, "v1"), lock_obj=lk, template_values=tv
                        )
                # Zero units published and zero checkpoints written
                for u in plan["units"]:
                    self.assertFalse((stage_out / u["final_path"]).exists())
                self.assertFalse((stage_out / ".checkpoints" / f"{sid}.config").exists())
                self.assertFalse((stage_out / ".checkpoints" / f"{sid}.done").exists())

    def test_04_all_16_stages_staged_temporaries_excluded_and_clean_after_checkpoint(self) -> None:
        for sid in EXPECTED_STAGE_ORDER:
            with self.subTest(stage=sid):
                stage_out = self.tmp_root / f"cov_tmp_{sid}"
                stage_out.mkdir()
                tv = _default_stage_template_values(sid)
                rid = f"run_tp_{sid}"
                with op.F06RunLock(stage_out, rid) as lk:
                    prep = op.prepare_stage_staging(str(stage_out), sid, rid, lock_obj=lk, template_values=tv)
                    _populate_staged_stage(stage_out, rid, sid, prep["plan"], variant="v1")
                    # Populate staged .tmp marker to verify it stays in staging and is never published
                    tmp_root = Path(prep["plan"]["temp_root_abs"])
                    (tmp_root / "scratch_temp.tmp").write_text("TEMP_ONLY\n", encoding="utf-8")
                    op.publish_stage(
                        str(stage_out),
                        sid,
                        rid,
                        _sample_config_content(sid, "v1"),
                        lock_obj=lk,
                        cleanup_completed_staging=True,
                        template_values=tv,
                    )
                for tmp_ent in prep["plan"]["staged_temporaries"]:
                    self.assertFalse((stage_out / tmp_ent["relative_path"]).exists())
                insp = op.inspect_stage_recovery(str(stage_out), sid, template_values=tv)
                self.assertEqual(insp["classification"], "clean")


# ==============================================================================
# 23. TestF09BIntegration
# ==============================================================================


class TestF09BIntegration(_TmpOutdirMixin):
    """End-to-end Bash integration tests through run_metagenomics_pipeline.sh using StubPipelineFixture."""

    def test_01_run1_stage_validate_publish_verify_config_done(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "int_run1")
        proc = fx.run_cli(fx.base_exec_args())
        self.assertEqual(proc.returncode, 0, msg=f"Run 1 failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
        self.assertTrue((fx.outdir / "01_qc" / "fastp_clean_samples.tsv").is_file())
        self.assertTrue((fx.outdir / "03_kraken2" / "bracken_sample1.txt").is_file())
        self.assertTrue((fx.outdir / "02_assembly" / "final.contigs.fa").is_file())
        self.assertFalse((fx.outdir / "02_assembly" / "megahit_raw").exists())
        for sid in ("01_fastp", "03_kraken2", "02_megahit"):
            self.assertTrue((fx.outdir / ".checkpoints" / f"{sid}.config").is_file())
            self.assertTrue((fx.outdir / ".checkpoints" / f"{sid}.done").is_file())
            insp = op.inspect_stage_recovery(str(fx.outdir), sid)
            self.assertEqual(insp["classification"], "clean")
        self.assertFalse((fx.outdir / ".staging").exists())

    def test_02_run2_valid_final_and_checkpoint_reuses_without_creating_staging(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "int_run2")
        p1 = fx.run_cli(fx.base_exec_args())
        self.assertEqual(p1.returncode, 0, msg=p1.stderr)
        fx.clear_stub_log()

        p2 = fx.run_cli(fx.base_exec_args())
        self.assertEqual(p2.returncode, 0, msg=p2.stderr)
        self.assertEqual(fx.stub_invocations(), [], "Valid reuse must not re-execute scientific tools")
        self.assertFalse((fx.outdir / ".staging").exists(), "Valid reuse must not create .staging/")

    def test_03_config_change_stages_new_outputs_while_previous_final_stays_valid_and_replaces(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "int_cfg_chg")
        p1 = fx.run_cli(fx.base_exec_args())
        self.assertEqual(p1.returncode, 0, msg=p1.stderr)
        final_contigs = fx.outdir / "02_assembly" / "final.contigs.fa"
        old_bytes = final_contigs.read_bytes()
        probe_file = self.tmp_root / "int_cfg_probe.txt"

        # Wrap megahit stub (with bumped version 1.2.10 to trigger config/runtime change on 02_megahit ONLY)
        # to verify previous final + checkpoints remain intact WHILE megahit runs into staging!
        megahit_path = fx.stub_bin / "megahit"
        megahit_path.write_text(
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then
    echo "MEGAHIT v1.2.10"
    exit 0
fi
echo "megahit" >> "${{STUB_INVOCATION_LOG}}"
out_dir=""
while (( $# > 0 )); do
    case "$1" in
        -o) out_dir="$2"; shift 2 ;;
        *) shift ;;
    esac
done
# Assert we are executing into .staging/ and previous final + .done STILL exist untouched!
if [[ "${{out_dir}}" == *"/.staging/"* && -f "{final_contigs}" && -f "{fx.outdir}/.checkpoints/02_megahit.done" ]]; then
    printf 'STAGED_WHILE_PREVIOUS_FINAL_INTACT\\n' > "{probe_file}"
fi
mkdir -p "${{out_dir}}"
PYTHONDONTWRITEBYTECODE=1 python3 -B - "${{out_dir}}/final.contigs.fa" <<'PYMEGA'
import sys
with open(sys.argv[1], "w", encoding="utf-8") as fh:
    fh.write(">ctg_v2_replaced\\n")
    fh.write(("ACGT" * 600) + "\\n")
PYMEGA
exit 0
""",
            encoding="utf-8",
        )
        megahit_path.chmod(0o755)
        fx.clear_stub_log()

        p2 = fx.run_cli(fx.base_exec_args())
        self.assertEqual(p2.returncode, 0, msg=f"Config change rerun failed:\n{p2.stderr}")
        self.assertEqual(fx.stub_invocations(), ["megahit"], "Only 02_megahit should re-run on its runtime change")
        self.assertTrue(probe_file.is_file(), "megahit did not observe isolated staging with intact previous final")
        self.assertEqual(probe_file.read_text(encoding="utf-8").strip(), "STAGED_WHILE_PREVIOUS_FINAL_INTACT")
        self.assertNotEqual(final_contigs.read_bytes(), old_bytes)
        self.assertIn(b">ctg_v2_replaced", final_contigs.read_bytes())
        self.assertEqual(op.inspect_stage_recovery(str(fx.outdir), "02_megahit")["classification"], "clean")

    def test_04_tool_or_validator_failure_publishes_nothing_and_preserves_previous_final_and_checkpoints(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "int_fail")
        p1 = fx.run_cli(fx.base_exec_args())
        self.assertEqual(p1.returncode, 0, msg=p1.stderr)
        final_contigs = fx.outdir / "02_assembly" / "final.contigs.fa"
        cfg_file = fx.outdir / ".checkpoints" / "02_megahit.config"
        done_file = fx.outdir / ".checkpoints" / "02_megahit.done"
        v1_contigs = final_contigs.read_bytes()
        v1_cfg = cfg_file.read_bytes()
        v1_done = done_file.read_bytes()

        with self.subTest("tool-nonzero-failure-preserves-v1"):
            megahit_path = fx.stub_bin / "megahit"
            megahit_path.write_text(
                """#!/usr/bin/env bash
if [[ "${1:-}" == "--version" ]]; then echo "MEGAHIT v1.2.11"; exit 0; fi
echo "megahit_fail" >> "${STUB_INVOCATION_LOG}"
exit 42
""",
                encoding="utf-8",
            )
            megahit_path.chmod(0o755)
            fx.clear_stub_log()
            p_fail = fx.run_cli(fx.base_exec_args())
            self.assertNotEqual(p_fail.returncode, 0)
            self.assertIn("megahit_fail", fx.stub_invocations())
            self.assertEqual(final_contigs.read_bytes(), v1_contigs)
            self.assertEqual(cfg_file.read_bytes(), v1_cfg)
            self.assertEqual(done_file.read_bytes(), v1_done)

        with self.subTest("validator-failure-corrupt-fasta-preserves-v1"):
            megahit_path = fx.stub_bin / "megahit"
            megahit_path.write_text(
                """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then echo "MEGAHIT v1.2.12"; exit 0; fi
echo "megahit_corrupt" >> "${STUB_INVOCATION_LOG}"
out_dir=""
while (( $# > 0 )); do
    case "$1" in
        -o) out_dir="$2"; shift 2 ;;
        *) shift ;;
    esac
done
mkdir -p "${out_dir}"
printf 'CORRUPT_NOT_FASTA_PAYLOAD\\n' > "${out_dir}/final.contigs.fa"
exit 0
""",
                encoding="utf-8",
            )
            megahit_path.chmod(0o755)
            fx.clear_stub_log()
            p_val_fail = fx.run_cli(fx.base_exec_args())
            self.assertNotEqual(p_val_fail.returncode, 0)
            self.assertIn("megahit_corrupt", fx.stub_invocations())
            self.assertEqual(final_contigs.read_bytes(), v1_contigs)
            self.assertEqual(cfg_file.read_bytes(), v1_cfg)
            self.assertEqual(done_file.read_bytes(), v1_done)

    def test_05_crash_during_publication_triggers_recovery_required_and_blocks_false_reuse(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "int_crash")
        p1 = fx.run_cli(fx.base_exec_args())
        self.assertEqual(p1.returncode, 0, msg=p1.stderr)

        # Inject a mid-publication crash residual for 02_megahit (backup exists + recovery-required intent)
        plan = ep.plan_stage_publication("02_megahit", "run_crashed_99", outdir=str(fx.outdir))
        intent = op.build_initial_intent(plan)
        intent["state"] = "recovery-required"
        intent["units"][0]["publication_status"] = "backed-up"
        stg_dir = fx.outdir / ".staging" / "run_crashed_99" / "02_megahit"
        (stg_dir / ".backup").mkdir(parents=True, exist_ok=True)
        bkp_file = stg_dir / ".backup" / "02_megahit_final_contigs"
        bkp_file.write_text(">backup_preserved\nACGT\n", encoding="utf-8")
        op.persist_publication_intent(str(fx.outdir), intent)

        with self.subTest("plan-must-not-reuse-recovery-required-stage"):
            p_plan = fx.run_cli(fx.base_exec_args() + ["--plan", "--plan-format", "json"])
            self.assertEqual(p_plan.returncode, 0, msg=p_plan.stderr)
            plan_json = json.loads(p_plan.stdout)
            m_stage = next(s for s in plan_json["plan"] if s["stage_id"] == "02_megahit")
            self.assertNotEqual(m_stage["planned_action"], "reuse", "Crash-residual stage must never be reused")

        with self.subTest("execution-fails-closed-and-preserves-backup"):
            p_exec = fx.run_cli(fx.base_exec_args())
            self.assertNotEqual(p_exec.returncode, 0)
            self.assertIn("recovery-required", p_exec.stderr)
            self.assertTrue(bkp_file.is_file(), "Ambiguous backup must be preserved")

    def test_06_concurrent_pipeline_runs_only_owner_reports_success(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "int_conc")
        started_flag = self.tmp_root / "conc_owner_started"
        release_flag = self.tmp_root / "conc_release_owner"

        # Wrap fastp stub so Owner holds the F-06 run lock deterministically until Contender is tested
        orig_fastp = (fx.stub_bin / "fastp").read_text(encoding="utf-8")
        marker_hook = (
            f'if [[ "${{1:-}}" != "--version" && "${{1:-}}" != "-v" ]]; then\n'
            f'    touch "{started_flag}"\n'
            f'    for _i in $(seq 1 1200); do [[ -f "{release_flag}" ]] && break; sleep 0.05; done\n'
            f'fi\n'
        )
        lines = orig_fastp.splitlines(keepends=True)
        (fx.stub_bin / "fastp").write_text("".join(lines[:2]) + marker_hook + "".join(lines[2:]), encoding="utf-8")
        (fx.stub_bin / "fastp").chmod(0o755)

        cmd = ["bash", str(SCRIPT_PATH)] + fx.base_exec_args()
        env = fx.build_env()
        owner_proc = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, cwd=str(fx.root), env=env
        )
        try:
            deadline = time.monotonic() + 60.0
            while not started_flag.exists() and time.monotonic() < deadline:
                if owner_proc.poll() is not None:
                    break
                time.sleep(0.05)
            self.assertTrue(started_flag.exists(), "Owner run failed to reach fastp stage")

            # Launch contending run against the exact same OUTDIR while Owner holds F-06 lock
            contender_proc = fx.run_cli(fx.base_exec_args())
            self.assertNotEqual(contender_proc.returncode, 0, "Contending run must fail on F-06 run-lock contention")
        finally:
            release_flag.write_text("go\n", encoding="utf-8")
            try:
                owner_out, owner_err = owner_proc.communicate(timeout=60)
            except subprocess.TimeoutExpired:
                owner_proc.kill()
                owner_out, owner_err = owner_proc.communicate(timeout=5)

        self.assertEqual(owner_proc.returncode, 0, msg=f"Owner run failed:\nSTDOUT:\n{owner_out}\nSTDERR:\n{owner_err}")
        for sid in ("01_fastp", "03_kraken2", "02_megahit"):
            self.assertEqual(op.inspect_stage_recovery(str(fx.outdir), sid)["classification"], "clean")


# ==============================================================================
# 24. TestF09BPublicationSecurity
# ==============================================================================


class TestF09BPublicationSecurity(_TmpOutdirMixin):
    """Security hardening: traversal, control chars, foreign isolation, symlink/TOCTOU, and code-3 stdout."""

    def test_01_rejects_traversal_control_chars_separators_and_synthetic_scope(self) -> None:
        bad_run_ids = [
            "../escape",
            "a/b",
            "a\\b",
            "bad\x00id",
            "bad\nid",
            "bad\rid",
            "bad\x1fid",
            "-leadingdash",
            ".leadingdot",
            "x" * 129,
        ]
        for rid in bad_run_ids:
            with self.subTest(run_id=repr(rid)):
                with self.assertRaises(ep.ExecutionPlanError):
                    ep.validate_run_id(rid, internal=False)
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    ep.validate_run_id(rid, internal=True)

        for bad_stage in ("pipeline", "../02_megahit", "02_megahit/sub", "02_megahit\x00", "99_fake"):
            with self.subTest(stage=repr(bad_stage)):
                with self.assertRaises(ep.ExecutionPlanError):
                    ep.validate_publication_stage_id(bad_stage, internal=False)

    def test_02_foreign_run_cannot_adopt_publish_recover_or_delete_owned_staging_or_backup(self) -> None:
        self._run_full_stage_publication("02_megahit", "run_sec_v1", variant="v1")
        with op.F06RunLock(self.outdir, "run_sec_owner") as lk_owner:
            p = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_sec_owner", lock_obj=lk_owner)
            _populate_staged_stage(self.outdir, "run_sec_owner", "02_megahit", p["plan"], variant="v2")
            try:
                op.publish_stage_units(
                    str(self.outdir),
                    "02_megahit",
                    "run_sec_owner",
                    lock_obj=lk_owner,
                    hooks=op.PublicationHooks(
                        after_step_hook=lambda s, _i: (_ for _ in ()).throw(SimulatedCrash(s)) if s.startswith("after-backup:") else None
                    ),
                )
            except op.PublicationRecoveryRequiredError:
                pass
            intent = op.load_publication_intent(str(self.outdir), "02_megahit", "run_sec_owner")
            intent["state"] = "publishing"
            op.persist_publication_intent(str(self.outdir), intent)

        owner_snap = _snapshot_tree(self.outdir / ".staging" / "run_sec_owner")
        with op.F06RunLock(self.outdir, "run_sec_foreign") as lk_f:
            with self.subTest("foreign-cannot-recover"):
                rec = op.recover_stage(str(self.outdir), "02_megahit", "run_sec_foreign", lock_obj=lk_f)
                self.assertEqual(rec["status"], "recovery-required")
                self.assertFalse(rec["recovery_performed"])
            with self.subTest("foreign-cannot-prepare-over-backup-only"):
                with self.assertRaises(op.PublicationRecoveryRequiredError):
                    op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_sec_foreign", lock_obj=lk_f)
            with self.subTest("foreign-cannot-impersonate-owner-run-id"):
                with self.assertRaises(op.PublicationOwnershipError):
                    op.publish_stage_units(str(self.outdir), "02_megahit", "run_sec_owner", lock_obj=lk_f)
        self.assertEqual(_snapshot_tree(self.outdir / ".staging" / "run_sec_owner"), owner_snap)

    def test_03_symlink_escape_and_toctou_substitution_fail_closed_without_touching_external_targets(self) -> None:
        outside = self.tmp_root / "sec_outside.fa"
        outside.write_text(">external_protected\nACGT\n", encoding="utf-8")

        def _swap_to_symlink(step: str, _intent: Dict[str, Any]) -> None:
            if step == "after-publish-all":
                final_f = self.outdir / "02_assembly" / "final.contigs.fa"
                final_f.unlink()
                final_f.symlink_to(outside)

        with self.assertRaises(op.PublicationRecoveryRequiredError):
            self._run_full_stage_publication(
                "02_megahit", "run_sec_toctou", variant="v1", hooks=op.PublicationHooks(after_step_hook=_swap_to_symlink)
            )
        self.assertEqual(outside.read_text(encoding="utf-8"), ">external_protected\nACGT\n")
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.config").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())

    def test_04_exit_code_3_invariant_guarantees_empty_stdout(self) -> None:
        # CLI invocation encountering an internal invariant error MUST return 3 with empty stdout
        corrupt_dir = self.outdir / ".staging" / "run_cli_ic3" / "02_megahit"
        corrupt_dir.mkdir(parents=True)
        (corrupt_dir / "publication-state.json").write_text('{"schema_version": "INVALID"}', encoding="utf-8")
        proc = _run_py_cli(
            str(OUTPUT_PUB_SCRIPT),
            "abort",
            "--outdir",
            str(self.outdir),
            "--stage",
            "02_megahit",
            "--run-id",
            "run_cli_ic3",
        )
        self.assertEqual(proc.returncode, 3, msg=proc.stderr)
        self.assertEqual(proc.stdout, "")


# ==============================================================================
# 25. TestF09BRepositoryPreservation
# ==============================================================================


class TestF09BRepositoryPreservation(_TmpOutdirMixin):
    """Verify exact MetaNexus identity preservation, zero bytecode leaks, and Makefile/README scope compliance."""

    def test_01_pipeline_identity_remains_metanexus_0_3_2_development_everywhere(self) -> None:
        with self.subTest("execution-plan-constants"):
            self.assertEqual(ep.PIPELINE_NAME, "MetaNexus")
            self.assertEqual(ep.PIPELINE_VERSION, "0.3.2")
            self.assertEqual(ep.PIPELINE_RELEASE_STATUS, "development")
        with self.subTest("output-publication-constants"):
            self.assertEqual(op.PIPELINE_NAME, "MetaNexus")
            self.assertEqual(op.PIPELINE_VERSION, "0.3.2")
            self.assertEqual(op.PIPELINE_RELEASE_STATUS, "development")
        with self.subTest("bash-script-identity"):
            sh_text = SCRIPT_PATH.read_text(encoding="utf-8")
            self.assertIn('PIPELINE_NAME="MetaNexus"', sh_text)
            self.assertIn('PIPELINE_VERSION="0.3.2"', sh_text)
            self.assertIn('PIPELINE_RELEASE_STATUS="development"', sh_text)
        with self.subTest("publication-plan-json-identity"):
            p = ep.plan_stage_publication("02_megahit", "run_id_check")
            self.assertEqual(
                p["pipeline"],
                {"name": "MetaNexus", "version": "0.3.2", "release_status": "development"},
            )

    def test_02_no_new_bytecode_or_repo_artifacts_created_during_f09b_cli_runs(self) -> None:
        def _bytecode_paths() -> Set[str]:
            found: Set[str] = set()
            for root, dirnames, filenames in os.walk(str(REPO_ROOT), followlinks=False):
                dirnames[:] = [d for d in dirnames if d != ".git"]
                for fn in filenames:
                    if fn.endswith((".pyc", ".pyo")):
                        found.add(os.path.relpath(os.path.join(root, fn), str(REPO_ROOT)))
            return found

        before = _bytecode_paths()
        self._run_full_stage_publication("02_megahit", "run_bc_check", variant="v1")
        p1 = _run_py_cli(
            str(EXECUTION_PLAN_SCRIPT), "publication-plan", "--all-stages", "--run-id", "run_bc_plan", "--format", "json"
        )
        self.assertEqual(p1.returncode, 0, msg=p1.stderr)
        p2 = _run_py_cli(
            str(OUTPUT_PUB_SCRIPT), "inspect", "--outdir", str(self.outdir), "--stage", "02_megahit", "--run-id", "run_bc_check"
        )
        self.assertEqual(p2.returncode, 0, msg=p2.stderr)
        after = _bytecode_paths()
        self.assertEqual(after - before, set(), f"New bytecode files created: {after - before}")

    def test_03_makefile_and_readme_respect_f09b_scope_boundaries(self) -> None:
        makefile_text = (REPO_ROOT / "Makefile").read_text(encoding="utf-8")
        readme_text = (REPO_ROOT / "README.md").read_text(encoding="utf-8")

        with self.subTest("makefile-has-test-f09b-and-not-final-test-f09"):
            self.assertIn("test-f09b:", makefile_text)
            self.assertIn("tests.test_f09_staging_publication", makefile_text)
            # Final test-f09 target must not be added yet
            for line in makefile_text.splitlines():
                stripped = line.strip()
                self.assertFalse(
                    stripped.startswith("test-f09:"),
                    f"Makefile must not add final test-f09 target yet: {line!r}",
                )

        with self.subTest("readme-documents-f09b-contract"):
            for phrase in (
                "F-09B",
                "publication-state.json",
                "same-filesystem",
                "recovery-required",
                "test-f09b",
            ):
                self.assertIn(phrase, readme_text)
            self.assertIn("does **not** implement f-09c", readme_text.lower())
            self.assertIn("f-09d persistent run-product inventories", readme_text.lower())


# ==============================================================================
# 26. TestF09BR1Regressions
# ==============================================================================


class TestF09BR1Regressions(_TmpOutdirMixin):
    """F-09B-R1 focused regression tests: F09BR1-PYC-01..02 and F09BR1-F06-01..03 (/tmp fixtures only)."""

    @staticmethod
    def _full_repo_bytecode_snapshot() -> Dict[str, Dict[str, Any]]:
        snap: Dict[str, Dict[str, Any]] = {}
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
        """F09BR1-PYC-01: No repository subprocess launches Python without protection."""
        audit_root = self.tmp_root / "pyc01_audit"
        audit_root.mkdir(parents=True, exist_ok=True)
        mk_copy = audit_root / "Makefile"
        shutil.copy2(REPO_ROOT / "Makefile", mk_copy)
        mk_text = mk_copy.read_text(encoding="utf-8")
        self.assertIn("export PYTHONDONTWRITEBYTECODE := 1", mk_text)
        for line_no, raw_line in enumerate(mk_text.splitlines(), 1):
            stripped = raw_line.strip()
            if stripped.startswith("#"):
                continue
            if "-m unittest" in stripped or "GET_QUAY_TAG =" in stripped:
                self.assertIn("-B", stripped, f"Makefile:{line_no} missing -B: {stripped}")
                self.assertIn("PYTHONDONTWRITEBYTECODE=1", stripped, f"Makefile:{line_no} missing PYTHONDONTWRITEBYTECODE=1")

        sh_copy = audit_root / "run_metagenomics_pipeline.sh"
        shutil.copy2(SCRIPT_PATH, sh_copy)
        sh_text = sh_copy.read_text(encoding="utf-8")
        self.assertIn("export PYTHONDONTWRITEBYTECODE=1", sh_text.splitlines()[:40])
        protected_script_refs = (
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
            if any(ref in stripped for ref in protected_script_refs):
                self.assertIn("python3 -B", stripped, f"run_metagenomics_pipeline.sh:{line_no} missing -B: {stripped}")

        documented_cat_c = {"tests/unit/test_inspect_versions_unit.py"}
        for rel_p in sorted(p.relative_to(REPO_ROOT) for p in (REPO_ROOT / "tests").rglob("*.py")):
            rel_str = str(rel_p)
            dst = audit_root / rel_str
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
        """F09BR1-PYC-02: No repository bytecode changes after execution."""
        before = self._full_repo_bytecode_snapshot()
        fx = StubPipelineFixture(self.tmp_root / "pyc02_fx")
        env = fx.build_env()
        env.pop("PYTHONDONTWRITEBYTECODE", None)
        self.assertNotIn("PYTHONDONTWRITEBYTECODE", env)

        p_plan = subprocess.run(
            ["bash", str(SCRIPT_PATH)] + fx.base_exec_args() + ["--plan", "--plan-format", "json"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(fx.root),
            env=env,
        )
        self.assertEqual(p_plan.returncode, 0, p_plan.stderr)

        p_run = subprocess.run(
            ["bash", str(SCRIPT_PATH)] + fx.base_exec_args(),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(fx.root),
            env=env,
        )
        self.assertEqual(p_run.returncode, 0, p_run.stderr)

        after = self._full_repo_bytecode_snapshot()
        self.assertEqual(set(before.keys()), set(after.keys()), "Zero bytecode files may be added or removed")
        for rel_k, b_meta in before.items():
            a_meta = after[rel_k]
            self.assertEqual(b_meta["sha256"], a_meta["sha256"], f"Bytecode hash changed for {rel_k}")
            self.assertEqual(b_meta["mtime_ns"], a_meta["mtime_ns"], f"Bytecode mtime_ns changed for {rel_k}")

    def test_f09br1_f06_01_original_failure_reproducer(self) -> None:
        """F09BR1-F06-01: Original failure reproducer (slow stage entry + slow pre-lock preflight)."""
        proc = _run_py_cli(
            "-m",
            "unittest",
            "-v",
            "tests.test_external_input_fingerprints.TestF09BR1Regressions.test_f09br1_f06_01_original_failure_reproducer",
        )
        self.assertEqual(proc.returncode, 0, msg=f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")

    def test_f09br1_f06_02_contention_scenario_reproducer(self) -> None:
        """F09BR1-F06-02: Contention scenario reproducer (ambient OUTDIR=metagenomics_out_test)."""
        proc = _run_py_cli(
            "-m",
            "unittest",
            "-v",
            "tests.test_external_input_fingerprints.TestF09BR1Regressions.test_f09br1_f06_02_contention_scenario_reproducer",
        )
        self.assertEqual(proc.returncode, 0, msg=f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")

    def test_f09br1_f06_03_verified_fixed_scenario(self) -> None:
        """F09BR1-F06-03: Verified fixed scenario."""
        proc = _run_py_cli(
            "-m",
            "unittest",
            "-v",
            "tests.test_external_input_fingerprints.TestF09BR1Regressions.test_f09br1_f06_03_verified_fixed_scenario",
        )
        self.assertEqual(proc.returncode, 0, msg=f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")


class TestF09BPublicationGenerationLifecycle(_TmpOutdirMixin):
    """Formal F-09B publication generation schema, lifecycle, checkpoint integration, and rejection tests."""

    def test_01_initial_intent_assigns_formal_generation_without_init_placeholder(self) -> None:
        plan = ep.plan_stage_publication("02_megahit", "run_gen_01")
        intent = op.build_initial_intent(plan)
        self.assertEqual(intent["generation_schema_version"], ep.PUBLICATION_GENERATION_SCHEMA_VERSION)
        self.assertFalse(intent["generation"].endswith("_init"))
        self.assertEqual(
            ep.validate_publication_generation(intent["generation"], run_id="run_gen_01"),
            intent["generation"],
        )

    def test_02_generation_updates_on_freeze_and_integrates_into_checkpoint_config(self) -> None:
        with op.F06RunLock(self.outdir, "run_gen_02") as lk:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_gen_02", lock_obj=lk)
            gen_prepared = prep["intent"]["generation"]
            self.assertFalse(gen_prepared.endswith("_init"))
            _populate_staged_stage(self.outdir, "run_gen_02", "02_megahit", prep["plan"], variant="v1")
            val = op.validate_staged_stage(str(self.outdir), "02_megahit", "run_gen_02", lock_obj=lk)
            gen_frozen = val["intent"]["generation"]
            self.assertFalse(gen_frozen.endswith("_init"))
            self.assertNotEqual(gen_frozen, gen_prepared)
            op.publish_stage_units(str(self.outdir), "02_megahit", "run_gen_02", lock_obj=lk)
            ckpt = op.publish_stage_checkpoints(
                str(self.outdir),
                "02_megahit",
                "run_gen_02",
                _sample_config_content("02_megahit", "v1"),
                lock_obj=lk,
            )
            self.assertEqual(ckpt["intent"]["generation"], gen_frozen)

        cfg_text = (self.outdir / ".checkpoints" / "02_megahit.config").read_text(encoding="utf-8")
        self.assertIn(f"f09b_publication_generation={gen_frozen}\n", cfg_text)
        self.assertIn(
            f"f09b_generation_schema_version={ep.PUBLICATION_GENERATION_SCHEMA_VERSION}\n",
            cfg_text,
        )

    def test_03_rejects_placeholder_or_malformed_generations_with_exit_3(self) -> None:
        plan = ep.plan_stage_publication("02_megahit", "run_gen_03")
        for bad_gen in (
            "",
            "gen_run_gen_03_02_megahit_init",
            "gen_run_gen_03_short",
            "gen_other_run_0123456789abcdef",
            "gen_run_gen_03_0123456789ABCDEF",
        ):
            with self.subTest(bad_generation=bad_gen):
                bad_intent = op.build_initial_intent(plan)
                bad_intent["generation"] = bad_gen
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    op.validate_publication_intent(bad_intent)


if __name__ == "__main__":
    unittest.main()
