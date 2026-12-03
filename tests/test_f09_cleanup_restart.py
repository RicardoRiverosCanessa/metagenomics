#!/usr/bin/env python3
"""tests/test_f09_cleanup_restart.py - Comprehensive F-09C Ownership-Aware Executable Cleanup & Safe Restart Suite.

MetaNexus 0.3.2 (development)

Covers all 16 productive stages, all 17 mandatory integration scenarios, request schema and closed
enum separation, canonical immutable manifest and manifest_sha256, protected executable candidates,
exact F-08 graph closures, F-09B frozen-membership authority, symlinks/hard-links/special-files/mounts,
Phase-1 conflicts, Phase-2 failures, 6-state result classification, idempotence, checkpoint invalidation
ordering and final states, safe restart semantics, F-09B recovery gate states, foreign-run isolation,
concurrency and TOCTOU, plan/dry-run zero-write guarantees, crash consistency, security, and
repository/bytecode preservation.

All destructive fixtures, simulated failures, races, and crashes run strictly under /tmp.
Expected closures, paths, and classifications are defined from independent ground-truth tables.
"""

from __future__ import annotations

import ast
import copy
import errno
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import stat
import struct
import subprocess
import sys
import tempfile
import time
import unittest
from unittest import mock
import zlib
from typing import Any, Dict, List, Optional, Set, Tuple

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import execution_plan as ep  # noqa: E402
from scripts import output_cleanup as oc  # noqa: E402
from scripts import output_publication as op  # noqa: E402
from tests.test_execution_checkpoint_cycle import StubPipelineFixture  # noqa: E402

SCRIPT_PATH = REPO_ROOT / "run_metagenomics_pipeline.sh"
EXECUTION_PLAN_SCRIPT = REPO_ROOT / "scripts" / "execution_plan.py"
OUTPUT_PUB_SCRIPT = REPO_ROOT / "scripts" / "output_publication.py"
OUTPUT_CLEANUP_SCRIPT = REPO_ROOT / "scripts" / "output_cleanup.py"


# ==============================================================================
# Independent Ground-Truth Specification Tables (never derived from production functions)
# ==============================================================================

EXPECTED_16_STAGES: Tuple[str, ...] = (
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
)

EXPECTED_EXECUTION_MODES: Set[str] = {"plan", "execute"}
EXPECTED_CLEANUP_MODES: Set[str] = {
    "stage-only",
    "stage-and-descendants",
    "restart-preparation",
}
EXPECTED_EXECUTABLE_OPS: Set[str] = {
    "unlink-file",
    "unlink-symlink",
    "remove-empty-directory",
    "remove-checkpoint",
    "remove-staging-unit",
    "remove-backup-unit",
}
EXPECTED_PLANNING_OPS: Set[str] = {"preserve", "block"}
EXPECTED_RESULT_STATES: Set[str] = {
    "PLANNED",
    "BLOCKED",
    "COMPLETE",
    "FAILED",
    "FAILED_PARTIAL",
    "RECOVERY_REQUIRED",
}
EXPECTED_MANIFEST_ENTRY_FIELDS: Tuple[str, ...] = (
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

# Independent ground-truth F-08 descendant closures for all 16 stages
EXPECTED_F08_CLOSURES: Dict[str, List[str]] = {
    "01_fastp": [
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
    ],
    "03_kraken2": [
        "03_kraken2",
        "12a_taxonomy_summary",
        "12c_run_overview",
    ],
    "02_megahit": [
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
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "04_mapping": [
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
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "05a_vamb": [
        "05a_vamb",
        "06_refinement",
        "07_reassembly",
        "08_checkm2",
        "09_filter_mags",
        "10_gtdbtk",
        "11_coverm",
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "05b_metabinner": [
        "05b_metabinner",
        "06_refinement",
        "07_reassembly",
        "08_checkm2",
        "09_filter_mags",
        "10_gtdbtk",
        "11_coverm",
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "05c_comebin": [
        "05c_comebin",
        "06_refinement",
        "07_reassembly",
        "08_checkm2",
        "09_filter_mags",
        "10_gtdbtk",
        "11_coverm",
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "06_refinement": [
        "06_refinement",
        "07_reassembly",
        "08_checkm2",
        "09_filter_mags",
        "10_gtdbtk",
        "11_coverm",
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "07_reassembly": [
        "07_reassembly",
        "08_checkm2",
        "09_filter_mags",
        "10_gtdbtk",
        "11_coverm",
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "08_checkm2": [
        "08_checkm2",
        "09_filter_mags",
        "10_gtdbtk",
        "11_coverm",
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "09_filter_mags": [
        "09_filter_mags",
        "10_gtdbtk",
        "11_coverm",
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "10_gtdbtk": [
        "10_gtdbtk",
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "11_coverm": [
        "11_coverm",
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "12a_taxonomy_summary": [
        "12a_taxonomy_summary",
        "12c_run_overview",
    ],
    "12b_mag_summary": [
        "12b_mag_summary",
        "12c_run_overview",
    ],
    "12c_run_overview": [
        "12c_run_overview",
    ],
}

# Independent ground-truth primary file sentinel for each of the 16 stages
EXPECTED_STAGE_SENTINEL_FILES: Dict[str, Tuple[str, ...]] = {
    "01_fastp": ("01_qc/fastp_clean_samples.tsv", "01_qc/trimmed/sample1_R1.fastq.gz"),
    "03_kraken2": ("03_kraken2/kraken_report_sample1.txt", "03_kraken2/bracken_sample1.txt"),
    "02_megahit": ("02_assembly/final.contigs.fa",),
    "04_mapping": ("04_mapping/sample1_sorted.bam", "05_binning/depth_matrix.txt"),
    "05a_vamb": ("05_binning/vamb/vamb_abundance.tsv", "05_binning/vamb/final_bins/bin_v1.fa"),
    "05b_metabinner": ("05_binning/metabinner/assembly_1000.fa", "05_binning/metabinner/final_bins/mb_v1.fa"),
    "05c_comebin": ("05_binning/comebin/final_bins/cb_v1.fa",),
    "06_refinement": ("06_refinement/metawrap_50_10_bins/bin_v1.fa", "06_refinement/metawrap_50_10_bins.stats"),
    "07_reassembly": ("07_reassembly/reassembled_bins/bin_v1.fa", "07_reassembly/reassembled_bins.stats"),
    "08_checkm2": ("08_checkm2/quality_report.tsv", "08_checkm2/diamond_output/hits.tsv"),
    "09_filter_mags": ("09_mags/mag_v1.fa", "09_mags/mag_filter_manifest.tsv"),
    "10_gtdbtk": ("10_gtdbtk/gtdbtk.bac120.summary.tsv", "10_gtdbtk/classify/tree.log"),
    "11_coverm": ("11_abundance/abundance_sample1.tsv",),
    "12a_taxonomy_summary": ("12_summary/taxonomy_summary.tsv", "12_summary/taxonomy_summary.meta.json"),
    "12b_mag_summary": ("12_summary/mag_summary.tsv", "12_summary/mag_summary.meta.json"),
    "12c_run_overview": ("12_summary/run_overview.tsv", "12_summary/run_overview.meta.json"),
}


# ==============================================================================
# Fixture Helpers (Strictly under /tmp)
# ==============================================================================


class SimulatedHardCrash(BaseException):
    """Simulates an abrupt process termination (e.g. SIGKILL) bypassing standard Exception handlers."""


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _snapshot_tree(root: Path) -> Dict[str, Any]:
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


def _build_protected_child_env(extra_env: Optional[Dict[str, Any]] = None) -> Dict[str, str]:
    env = os.environ.copy()
    if extra_env:
        for k, v in extra_env.items():
            if v is None:
                env.pop(str(k), None)
            else:
                env[str(k)] = str(v)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def _run_py_cli(
    *args: str,
    cwd: Path = REPO_ROOT,
    extra_env: Optional[Dict[str, Any]] = None,
) -> subprocess.CompletedProcess[str]:
    env = _build_protected_child_env(extra_env)
    return subprocess.run(
        [sys.executable, "-B", *args],
        cwd=str(cwd),
        capture_output=True,
        text=True,
        env=env,
    )


def _all_template_values() -> Dict[str, str]:
    return {"min_contig_len": "1000", "completeness": "50", "contamination": "10"}


def _stage_template_values(stage_id: str) -> Optional[Dict[str, str]]:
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


class _TmpCleanupMixin(unittest.TestCase):
    """Provides an isolated temporary directory strictly under /tmp for every test."""

    def setUp(self) -> None:
        self._tmp_ctx = tempfile.TemporaryDirectory(prefix="metanexus_f09c_", dir="/tmp")
        self.tmp_root = Path(self._tmp_ctx.name)
        self.outdir = self.tmp_root / "outdir"
        self.outdir.mkdir(parents=True, exist_ok=True)

    def tearDown(self) -> None:
        self._tmp_ctx.cleanup()

    def _publish_stage_via_f09b(
        self,
        stage_id: str,
        run_id: str = "run_owner_01",
        *,
        outdir: Optional[Path] = None,
        variant: str = "v1",
        cleanup_staging: bool = True,
    ) -> Dict[str, Any]:
        target_out = outdir if outdir is not None else self.outdir
        tpl = _stage_template_values(stage_id)
        with op.F06RunLock(target_out, run_id) as lock:
            prep = op.prepare_stage_staging(
                str(target_out),
                stage_id,
                run_id,
                lock_obj=lock,
                template_values=tpl,
            )
            _populate_staged_stage(target_out, run_id, stage_id, prep["plan"], variant=variant)
            return op.publish_stage(
                str(target_out),
                stage_id,
                run_id,
                _sample_config_content(stage_id, variant=variant),
                done_content="done\n",
                lock_obj=lock,
                cleanup_completed_staging=cleanup_staging,
                template_values=tpl,
            )

    def _publish_all_16_stages(
        self,
        run_id: str = "run_owner_01",
        *,
        outdir: Optional[Path] = None,
        cleanup_staging: bool = True,
    ) -> Dict[str, Dict[str, Any]]:
        results: Dict[str, Dict[str, Any]] = {}
        for sid in EXPECTED_16_STAGES:
            results[sid] = self._publish_stage_via_f09b(
                sid, run_id=run_id, outdir=outdir, cleanup_staging=cleanup_staging
            )
        return results

    def _seed_protected_infrastructure(self, outdir: Optional[Path] = None) -> Dict[str, Path]:
        target_out = outdir if outdir is not None else self.outdir
        paths: Dict[str, Path] = {}
        p_inputs = target_out / "00_inputs" / "manifests" / "raw_samples.tsv"
        p_inputs.parent.mkdir(parents=True, exist_ok=True)
        p_inputs.write_text("sample_id\ts1\n", encoding="utf-8")
        paths["00_inputs"] = p_inputs

        p_cache = target_out / "00_inputs" / "external_bins" / "generations" / "g1" / "final_bins" / "ext.fa"
        p_cache.parent.mkdir(parents=True, exist_ok=True)
        p_cache.write_text(">ext\nACGT\n", encoding="utf-8")
        paths["external_cache"] = p_cache

        p_logs = target_out / "logs" / "run_manifest.tsv"
        p_logs.parent.mkdir(parents=True, exist_ok=True)
        p_logs.write_text("run_id\tstatus\n", encoding="utf-8")
        paths["logs"] = p_logs

        p_resume = target_out / "resume_plan.tsv"
        p_resume.write_text("stage_internal_id\n", encoding="utf-8")
        paths["resume_plan"] = p_resume

        p_status = target_out / "run_status.tsv"
        p_status.write_text("stage_internal_id\n", encoding="utf-8")
        paths["run_status"] = p_status

        p_legacy = target_out / ".checkpoints" / "12_summary.legacy"
        p_legacy.parent.mkdir(parents=True, exist_ok=True)
        p_legacy.write_text("legacy\n", encoding="utf-8")
        paths["legacy_marker"] = p_legacy

        return paths


# ==============================================================================
# 1. TestF09CRequestSchemaAndEnumSeparation (5 methods)
# ==============================================================================


class TestF09CRequestSchemaAndEnumSeparation(_TmpCleanupMixin):
    """Verify two independent closed enums and 8-field request model (Section 3)."""

    def test_01_closed_execution_mode_and_cleanup_mode_enums_are_independent(self) -> None:
        self.assertEqual(ep.CLEANUP_EXECUTION_MODES, EXPECTED_EXECUTION_MODES)
        self.assertEqual(ep.CLEANUP_MODES, EXPECTED_CLEANUP_MODES)
        self.assertTrue(ep.CLEANUP_EXECUTION_MODES.isdisjoint(ep.CLEANUP_MODES))

        for emode in sorted(EXPECTED_EXECUTION_MODES):
            for cmode in sorted(EXPECTED_CLEANUP_MODES):
                with self.subTest(execution_mode=emode, cleanup_mode=cmode):
                    req = oc.build_cleanup_request(
                        run_id="run_enum_01",
                        execution_mode=emode,
                        cleanup_mode=cmode,
                        requested_stage="02_megahit",
                        reason="enum-check",
                    )
                    self.assertEqual(req["execution_mode"], emode)
                    self.assertEqual(req["cleanup_mode"], cmode)

    def test_02_request_requires_all_eight_mandatory_fields(self) -> None:
        expected_fields = (
            "run_id",
            "execution_mode",
            "cleanup_mode",
            "requested_stage",
            "reason",
            "expected_graph_fingerprint",
            "expected_registry_fingerprint",
            "expected_publication_generation",
        )
        base_req = oc.build_cleanup_request(
            run_id="run_req_02",
            execution_mode="plan",
            cleanup_mode="stage-only",
            requested_stage="05a_vamb",
            reason="field-completeness",
        )
        self.assertEqual(tuple(base_req.keys()), expected_fields)

        for field_name in expected_fields:
            with self.subTest(missing_field=field_name):
                mutated = dict(base_req)
                mutated.pop(field_name)
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    oc.validate_cleanup_request(mutated, internal=False)
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    oc.validate_cleanup_request(mutated, internal=True)

    def test_03_rejects_include_descendants_arbitrary_paths_and_synthetic_pipeline_stage(self) -> None:
        base_req = oc.build_cleanup_request(
            run_id="run_req_03",
            execution_mode="plan",
            cleanup_mode="stage-only",
            requested_stage="02_megahit",
        )
        forbidden_extras = [
            ("include_descendants", True),
            ("include_descendants", False),
            ("path", "02_assembly"),
            ("paths", ["02_assembly"]),
            ("target_path", "/tmp/evil"),
            ("arbitrary_path", "01_qc"),
            ("unknown_extra_flag", "1"),
        ]
        for key, val in forbidden_extras:
            with self.subTest(forbidden_field=key):
                bad = dict(base_req)
                bad[key] = val
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    oc.validate_cleanup_request(bad, internal=False)

        with self.subTest("reject-synthetic-pipeline-stage"):
            with self.assertRaises(ep.ExecutionPlanValidationError):
                oc.build_cleanup_request(
                    run_id="run_req_03",
                    execution_mode="plan",
                    cleanup_mode="stage-only",
                    requested_stage="pipeline",
                )

    def test_04_public_invalid_stage_or_enum_raises_validation_error_exit_2(self) -> None:
        invalid_cli_cases = [
            ("unknown-stage", ["plan", "--outdir", str(self.outdir), "--stage", "99_nonexistent", "--run-id", "r1"]),
            ("pipeline-stage", ["plan", "--outdir", str(self.outdir), "--stage", "pipeline", "--run-id", "r1"]),
            ("bad-cleanup-mode", ["plan", "--outdir", str(self.outdir), "--stage", "02_megahit", "--run-id", "r1", "--cleanup-mode", "delete-all"]),
            ("checkpoint-as-mode", ["plan", "--outdir", str(self.outdir), "--stage", "02_megahit", "--run-id", "r1", "--cleanup-mode", "remove-checkpoint"]),
            ("staging-as-mode", ["plan", "--outdir", str(self.outdir), "--stage", "02_megahit", "--run-id", "r1", "--cleanup-mode", "remove-staging-unit"]),
            ("bad-run-id", ["plan", "--outdir", str(self.outdir), "--stage", "02_megahit", "--run-id", "../evil"]),
        ]
        for label, cli_args in invalid_cli_cases:
            with self.subTest(case=label):
                proc = _run_py_cli(str(OUTPUT_CLEANUP_SCRIPT), *cli_args)
                self.assertEqual(proc.returncode, 2, msg=f"Expected exit 2 for {label}, got {proc.returncode}: {proc.stderr}")

    def test_05_internal_invalid_stage_or_enum_raises_internal_error_exit_3_empty_stdout(self) -> None:
        base_req = oc.build_cleanup_request(
            run_id="run_int_05",
            execution_mode="execute",
            cleanup_mode="stage-only",
            requested_stage="02_megahit",
        )
        for field_name, bad_val in [
            ("execution_mode", "dry-run"),
            ("cleanup_mode", "all-stages"),
            ("requested_stage", "pipeline"),
            ("requested_stage", "99_invalid"),
        ]:
            with self.subTest(internal_bad_field=field_name, value=bad_val):
                bad = dict(base_req)
                bad[field_name] = bad_val
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    oc.validate_cleanup_request(bad, internal=True)

        # Corrupt internal manifest inside .cleanup/<run_id>/<cid>/ must exit 3 with empty stdout
        corrupt_ev = self.outdir / ".cleanup" / "run_int_05" / "cln_bad_01"
        corrupt_ev.mkdir(parents=True, exist_ok=True)
        (corrupt_ev / "cleanup-manifest.json").write_text(
            json.dumps({"schema_version": "f09c-cleanup-v1", "cleanup_mode": "unknown-internal-mode"}),
            encoding="utf-8",
        )
        proc = _run_py_cli(
            str(OUTPUT_CLEANUP_SCRIPT),
            "inspect-evidence",
            "--outdir",
            str(self.outdir),
            "--run-id",
            "run_int_05",
        )
        self.assertEqual(proc.returncode, 3, msg=proc.stderr)
        self.assertEqual(proc.stdout, "")


# ==============================================================================
# 2. TestF09CCanonicalManifestAndHash (5 methods)
# ==============================================================================


class TestF09CCanonicalManifestAndHash(_TmpCleanupMixin):
    """Verify canonical manifest schema, tree expansion, ordering, and manifest_sha256 (Section 6)."""

    def test_01_manifest_entries_contain_all_fourteen_required_fields(self) -> None:
        self._publish_stage_via_f09b("05a_vamb", "run_mf_01")
        req = oc.build_cleanup_request("run_mf_01", "plan", "stage-only", "05a_vamb")
        plan_doc = oc.plan_cleanup(str(self.outdir), req, template_values=_all_template_values())
        self.assertEqual(plan_doc["status"], "PLANNED")
        manifest = plan_doc["manifest"]
        self.assertGreater(len(manifest["entries"]), 0)

        for entry in manifest["entries"]:
            self.assertEqual(tuple(entry.keys()), EXPECTED_MANIFEST_ENTRY_FIELDS)
            self.assertIn(entry["operation"], EXPECTED_EXECUTABLE_OPS | EXPECTED_PLANNING_OPS)
        for idx, entry in enumerate(plan_doc["executable_operations"]):
            with self.subTest(entry_index=idx, path=entry.get("relative_path")):
                self.assertEqual(tuple(entry.keys()), EXPECTED_MANIFEST_ENTRY_FIELDS)
                self.assertIn(entry["operation"], EXPECTED_EXECUTABLE_OPS)

    def test_02_owned_trees_expand_to_explicit_unlink_and_rmdir_without_remove_owned_tree(self) -> None:
        self._publish_stage_via_f09b("01_fastp", "run_mf_02")
        self._publish_stage_via_f09b("05a_vamb", "run_mf_02")
        for sid in ("01_fastp", "05a_vamb"):
            with self.subTest(stage=sid):
                req = oc.build_cleanup_request("run_mf_02", "plan", "stage-only", sid)
                plan_doc = oc.plan_cleanup(str(self.outdir), req, template_values=_all_template_values())
                exec_ops = plan_doc["executable_operations"]
                op_names = {e["operation"] for e in exec_ops}
                self.assertNotIn("remove-owned-tree", op_names)
                self.assertTrue(op_names.issubset(EXPECTED_EXECUTABLE_OPS))
                self.assertIn("unlink-file", op_names)
                self.assertIn("remove-empty-directory", op_names)
                if sid == "05a_vamb":
                    self.assertIn("unlink-symlink", op_names)

    def test_03_canonical_ordering_enforces_done_first_children_before_parents_config_last(self) -> None:
        self._publish_stage_via_f09b("01_fastp", "run_mf_03")
        req = oc.build_cleanup_request("run_mf_03", "plan", "stage-only", "01_fastp")
        plan_doc = oc.plan_cleanup(str(self.outdir), req, template_values=_all_template_values())
        exec_ops = plan_doc["executable_operations"]
        self.assertGreaterEqual(len(exec_ops), 8)

        # First executable operation must be .done removal; last must be .config removal
        self.assertEqual(exec_ops[0]["operation"], "remove-checkpoint")
        self.assertEqual(exec_ops[0]["relative_path"], ".checkpoints/01_fastp.done")
        self.assertEqual(exec_ops[-1]["operation"], "remove-checkpoint")
        self.assertEqual(exec_ops[-1]["relative_path"], ".checkpoints/01_fastp.config")

        # Every child must appear at a strictly smaller index than its parent directory
        index_by_path = {e["relative_path"]: idx for idx, e in enumerate(exec_ops)}
        for idx, entry in enumerate(exec_ops):
            rel = entry["relative_path"]
            parts = rel.split("/")
            for k in range(1, len(parts)):
                parent_rel = "/".join(parts[:k])
                if parent_rel in index_by_path:
                    with self.subTest(child=rel, parent=parent_rel):
                        self.assertLess(
                            idx,
                            index_by_path[parent_rel],
                            f"Child {rel} (idx {idx}) must precede parent {parent_rel} (idx {index_by_path[parent_rel]})",
                        )

    def test_04_manifest_sha256_is_deterministic_and_detects_any_field_tampering(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_mf_04")
        req = oc.build_cleanup_request("run_mf_04", "plan", "stage-only", "02_megahit")
        p1 = oc.plan_cleanup(str(self.outdir), req)
        p2 = oc.plan_cleanup(str(self.outdir), req)
        self.assertEqual(p1["manifest_sha256"], p2["manifest_sha256"])
        self.assertEqual(
            [e["operation_id"] for e in p1["executable_operations"]],
            [e["operation_id"] for e in p2["executable_operations"]],
        )

        for tamper_field in ("relative_path", "expected_fingerprint", "operation", "authorized_root"):
            with self.subTest(tamper_field=tamper_field):
                tampered = copy.deepcopy(p1["manifest"])
                tampered["entries"][0][tamper_field] = "tampered_value"
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    oc.validate_cleanup_manifest(tampered, internal=True)

    def test_05_rejects_duplicate_overlapping_wildcard_or_outside_authorized_root_entries(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_mf_05")
        req = oc.build_cleanup_request("run_mf_05", "plan", "stage-only", "02_megahit")
        base_manifest = oc.plan_cleanup(str(self.outdir), req)["manifest"]

        with self.subTest("reject-remove-owned-tree-operation"):
            m = copy.deepcopy(base_manifest)
            m["entries"][1]["operation"] = "remove-owned-tree"
            m["manifest_sha256"] = oc.compute_manifest_sha256(m)
            with self.assertRaises(ep.ExecutionPlanInternalError):
                oc.validate_cleanup_manifest(m, internal=True)

        with self.subTest("reject-wildcard-in-executable-entry"):
            m = copy.deepcopy(base_manifest)
            m["entries"][1]["relative_path"] = "02_assembly/*.fa"
            m["manifest_sha256"] = oc.compute_manifest_sha256(m)
            with self.assertRaises(ep.ExecutionPlanInternalError):
                oc.validate_cleanup_manifest(m, internal=True)

        with self.subTest("reject-path-outside-authorized-root"):
            m = copy.deepcopy(base_manifest)
            m["entries"][1]["relative_path"] = "03_kraken2/escape.txt"
            m["manifest_sha256"] = oc.compute_manifest_sha256(m)
            with self.assertRaises(ep.ExecutionPlanInternalError):
                oc.validate_cleanup_manifest(m, internal=True)

        with self.subTest("reject-parent-before-child-ordering"):
            m = copy.deepcopy(base_manifest)
            # Swap file and parent directory order
            m["entries"][1], m["entries"][2] = m["entries"][2], m["entries"][1]
            m["manifest_sha256"] = oc.compute_manifest_sha256(m)
            with self.assertRaises(ep.ExecutionPlanInternalError):
                oc.validate_cleanup_manifest(m, internal=True)


# ==============================================================================
# 3. TestF09CProtectedExecutableCandidates (5 methods)
# ==============================================================================


class TestF09CProtectedExecutableCandidates(_TmpCleanupMixin):
    """Verify protected paths, shared roots, and BLOCKED behavior on protected delete candidates (Section 4 & 5)."""

    def test_01_cleanup_registered_in_f09a_as_protected_pipeline_infrastructure(self) -> None:
        by_id = {p["product_id"]: p for p in ep.AUTHORITATIVE_OUTPUT_REGISTRY}
        self.assertIn("pipeline_cleanup_root_dir", by_id)
        c_entry = by_id["pipeline_cleanup_root_dir"]
        self.assertEqual(c_entry["stage_id"], "pipeline")
        self.assertEqual(c_entry["relative_path"], ".cleanup")
        self.assertEqual(c_entry["ownership"], "log-status")
        self.assertEqual(c_entry["cleanup_scope"], "never")
        self.assertFalse(c_entry["checkpoint_relevant"])

        # Confirm F-09A plan_cleanup_candidates never includes .cleanup for any stage
        for sid in EXPECTED_16_STAGES:
            with self.subTest(stage=sid):
                plan = ep.plan_cleanup_candidates(sid, include_descendants=True)
                cand_paths = {c["relative_path"] for c in plan["candidates"]}
                self.assertNotIn(".cleanup", cand_paths)

    def test_02_protected_paths_in_preserve_entries_are_valid_and_expected(self) -> None:
        self._seed_protected_infrastructure()
        self._publish_stage_via_f09b("02_megahit", "run_prot_02")
        req = oc.build_cleanup_request("run_prot_02", "plan", "stage-only", "02_megahit")
        plan_doc = oc.plan_cleanup(str(self.outdir), req)
        self.assertEqual(plan_doc["status"], "PLANNED")

        preserved_paths = {e["relative_path"] for e in plan_doc["preserved_products"]}
        for expected_prot in (
            "00_inputs",
            "logs",
            "resume_plan.tsv",
            "run_status.tsv",
            ".metanexus-run.lock",
            ".cleanup",
            ".checkpoints",
            "05_binning",
            "12_summary",
        ):
            with self.subTest(protected_preserved=expected_prot):
                self.assertIn(expected_prot, preserved_paths)

    def test_03_protected_path_in_executable_delete_candidate_blocks_before_phase2(self) -> None:
        """Mandatory Integration Case 3: Protected delete candidate -> BLOCKED."""
        self._seed_protected_infrastructure()
        self._publish_stage_via_f09b("02_megahit", "run_prot_03")
        snap_before = _snapshot_tree(self.outdir)

        protected_targets = [
            "00_inputs/manifests/raw_samples.tsv",
            "logs/run_manifest.tsv",
            ".metanexus-run.lock",
            ".cleanup/run_prot_03/old",
            "05_binning",
            "12_summary",
            ".checkpoints",
            ".staging",
        ]
        for prot_rel in protected_targets:
            with self.subTest(protected_candidate=prot_rel):
                ok_prot, prot_rsn = oc.is_protected_cleanup_path(prot_rel, run_id="run_prot_03")
                self.assertTrue(ok_prot, f"Expected {prot_rel!r} to be classified as protected")
                self.assertIsNotNone(prot_rsn)

        # Call real execute_cleanup with schema-valid output_registry containing protected delete candidates
        real_protected_candidates = [
            ("db/protected_reference.dmnd", None),
            ("containers/protected_container.sif", None),
            ("Prueba/protected_fixture.fa", None),
            ("00_inputs/manifests/protected_extra.tsv", "pipeline_inputs_manifests_dir"),
        ]
        for idx, (prot_rel, parent_pid) in enumerate(real_protected_candidates):
            with self.subTest(real_execute_protected_candidate=prot_rel):
                sub_out = self.tmp_root / f"prot_exec_{idx}"
                sub_out.mkdir(parents=True, exist_ok=True)
                self._publish_stage_via_f09b("02_megahit", "run_prot_03", outdir=sub_out)
                (sub_out / "db").mkdir(exist_ok=True)
                (sub_out / "db" / "protected_reference.dmnd").write_text("db\n", encoding="utf-8")
                (sub_out / "containers").mkdir(exist_ok=True)
                (sub_out / "containers" / "protected_container.sif").write_text("sif\n", encoding="utf-8")
                (sub_out / "Prueba").mkdir(exist_ok=True)
                (sub_out / "Prueba" / "protected_fixture.fa").write_text(">p\nACGT\n", encoding="utf-8")
                (sub_out / "00_inputs" / "manifests").mkdir(parents=True, exist_ok=True)
                (sub_out / "00_inputs" / "manifests" / "protected_extra.tsv").write_text("s1\n", encoding="utf-8")

                mutated_reg = copy.deepcopy(ep.AUTHORITATIVE_OUTPUT_REGISTRY)
                new_entry: Dict[str, Any] = {
                    "stage_id": "02_megahit",
                    "product_id": "02_megahit_injected_protected",
                    "relative_path": prot_rel,
                    "path_kind": "file",
                    "path_expression": "literal",
                    "ownership": "pipeline-temporary",
                    "publication_class": "temporary",
                    "required": False,
                    "empty_policy": "not-applicable",
                    "member_policy": "single",
                    "validator": "nonempty-file",
                    "cleanup_scope": "stage-only",
                    "checkpoint_relevant": False,
                }
                if parent_pid is not None:
                    new_entry["parent_product_id"] = parent_pid
                    for item in mutated_reg:
                        if item["product_id"] == parent_pid:
                            item["contains_products"] = list(item.get("contains_products", [])) + [
                                "02_megahit_injected_protected"
                            ]
                mutated_reg.append(new_entry)

                with oc.F06RunLock(sub_out, "run_prot_03") as lk:
                    snap_sub_before = {
                        k: v
                        for k, v in _snapshot_tree(sub_out).items()
                        if not k.startswith(".cleanup")
                    }
                    req = oc.build_cleanup_request(
                        "run_prot_03",
                        "execute",
                        "stage-only",
                        "02_megahit",
                        output_registry=mutated_reg,
                    )
                    res = oc.execute_cleanup(
                        str(sub_out),
                        req,
                        cleanup_id=f"cln_prot_{idx}",
                        lock_obj=lk,
                        output_registry=mutated_reg,
                    )
                    self.assertEqual(res["status"], "BLOCKED", msg=res)
                    self.assertEqual(res["operations_applied"], [])
                    self.assertTrue(
                        any("protected-delete-candidate" in r for r in res["reasons"]),
                        f"Expected protected-delete-candidate block for {prot_rel}, got {res['reasons']}",
                    )
                    snap_sub_after = {
                        k: v
                        for k, v in _snapshot_tree(sub_out).items()
                        if not k.startswith(".cleanup")
                    }
                    self.assertEqual(snap_sub_after, snap_sub_before)

        # Verify that in execute mode self.outdir fixture remains completely unchanged
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())
        self.assertEqual(_snapshot_tree(self.outdir), snap_before)

    def test_04_shared_roots_05_binning_12_summary_checkpoints_staging_outdir_never_deleted(self) -> None:
        self._publish_stage_via_f09b("04_mapping", "run_prot_04", cleanup_staging=False)
        self._publish_stage_via_f09b("05a_vamb", "run_prot_04", cleanup_staging=False)
        self._publish_stage_via_f09b("12a_taxonomy_summary", "run_prot_04", cleanup_staging=False)

        with oc.F06RunLock(self.outdir, "run_prot_04") as lk:
            for sid in ("04_mapping", "05a_vamb", "12a_taxonomy_summary"):
                req = oc.build_cleanup_request("run_prot_04", "execute", "stage-only", sid)
                res = oc.execute_cleanup(
                    str(self.outdir), req, lock_obj=lk, template_values=_all_template_values()
                )
                self.assertEqual(res["status"], "COMPLETE", msg=res)

        for shared_root in (
            self.outdir,
            self.outdir / ".checkpoints",
            self.outdir / ".staging",
            self.outdir / "05_binning",
            self.outdir / "12_summary",
            self.outdir / ".cleanup",
        ):
            with self.subTest(shared_root=shared_root.name):
                self.assertTrue(shared_root.is_dir(), f"Shared root {shared_root} must never be deleted")

    def test_05_cleanup_scope_never_and_shared_preserved_conservatively(self) -> None:
        protected = self._seed_protected_infrastructure()
        self._publish_stage_via_f09b("01_fastp", "run_prot_05")
        with oc.F06RunLock(self.outdir, "run_prot_05") as lk:
            req = oc.build_cleanup_request("run_prot_05", "execute", "stage-only", "01_fastp")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
            self.assertEqual(res["status"], "COMPLETE")

        for label, p_path in protected.items():
            with self.subTest(preserved_artifact=label):
                self.assertTrue(p_path.is_file(), f"Protected artifact {label} ({p_path}) must remain untouched")


# ==============================================================================
# 4. TestF09CExactGraphClosures (5 methods)
# ==============================================================================


class TestF09CExactGraphClosures(_TmpCleanupMixin):
    """Verify F-08 closure derivation and mandatory regression anchors (Section 14)."""

    def test_01_stage_only_never_includes_descendants_across_all_16_stages(self) -> None:
        for sid in EXPECTED_16_STAGES:
            with self.subTest(stage=sid):
                closure = ep.derive_cleanup_stage_closure(sid, "stage-only")
                self.assertEqual(closure, [sid])

    def test_02_05a_vamb_descendant_closure_matches_independent_ground_truth(self) -> None:
        expected = [
            "05a_vamb",
            "06_refinement",
            "07_reassembly",
            "08_checkm2",
            "09_filter_mags",
            "10_gtdbtk",
            "11_coverm",
            "12b_mag_summary",
            "12c_run_overview",
        ]
        for mode in ("stage-and-descendants", "restart-preparation"):
            with self.subTest(mode=mode):
                closure = ep.derive_cleanup_stage_closure("05a_vamb", mode)
                self.assertEqual(closure, expected)
                for preserved in ("01_fastp", "03_kraken2", "02_megahit", "04_mapping", "05b_metabinner", "05c_comebin", "12a_taxonomy_summary"):
                    self.assertNotIn(preserved, closure)

    def test_03_06_refinement_descendant_closure_matches_independent_ground_truth(self) -> None:
        expected = [
            "06_refinement",
            "07_reassembly",
            "08_checkm2",
            "09_filter_mags",
            "10_gtdbtk",
            "11_coverm",
            "12b_mag_summary",
            "12c_run_overview",
        ]
        for mode in ("stage-and-descendants", "restart-preparation"):
            with self.subTest(mode=mode):
                closure = ep.derive_cleanup_stage_closure("06_refinement", mode)
                self.assertEqual(closure, expected)
                for preserved in ("05a_vamb", "05b_metabinner", "05c_comebin", "03_kraken2", "12a_taxonomy_summary"):
                    self.assertNotIn(preserved, closure)

    def test_04_10_gtdbtk_descendant_closure_matches_independent_ground_truth(self) -> None:
        expected = [
            "10_gtdbtk",
            "12b_mag_summary",
            "12c_run_overview",
        ]
        for mode in ("stage-and-descendants", "restart-preparation"):
            with self.subTest(mode=mode):
                closure = ep.derive_cleanup_stage_closure("10_gtdbtk", mode)
                self.assertEqual(closure, expected)
                self.assertNotIn("11_coverm", closure)
                self.assertNotIn("09_filter_mags", closure)
                self.assertNotIn("12a_taxonomy_summary", closure)

    def test_05_closures_across_all_16_stages_exclude_pipeline_scope_and_ignore_stage_numbering(self) -> None:
        for sid in EXPECTED_16_STAGES:
            with self.subTest(stage=sid):
                closure_desc = ep.derive_cleanup_stage_closure(sid, "stage-and-descendants")
                closure_rst = ep.derive_cleanup_stage_closure(sid, "restart-preparation")
                self.assertEqual(closure_desc, EXPECTED_F08_CLOSURES[sid])
                self.assertEqual(closure_rst, EXPECTED_F08_CLOSURES[sid])
                self.assertNotIn("pipeline", closure_desc)
                self.assertEqual(len(closure_desc), len(set(closure_desc)))

        # Verify stage numbering never determines closure (03_kraken2 does not pull in 04_mapping..11_coverm)
        kraken_closure = ep.derive_cleanup_stage_closure("03_kraken2", "stage-and-descendants")
        self.assertEqual(kraken_closure, ["03_kraken2", "12a_taxonomy_summary", "12c_run_overview"])


# ==============================================================================
# 5. TestF09CStageOnlyAndDescendantCleanupAll16Stages (5 methods)
# ==============================================================================


class TestF09CStageOnlyAndDescendantCleanupAll16Stages(_TmpCleanupMixin):
    """Execute stage-only and descendant cleanup across all 16 productive stages (Sections 6, 13, 14, 17)."""

    def test_01_stage_only_cleanup_executes_cleanly_across_all_16_productive_stages(self) -> None:
        """Mandatory Integration Case 1: Successful stage-only cleanup across all 16 stages."""
        for sid in EXPECTED_16_STAGES:
            with self.subTest(stage=sid):
                stage_out = self.tmp_root / f"stage_only_{sid}"
                stage_out.mkdir(parents=True, exist_ok=True)
                self._publish_stage_via_f09b(sid, "run_s16", outdir=stage_out)

                for rel_s in EXPECTED_STAGE_SENTINEL_FILES[sid]:
                    self.assertTrue((stage_out / rel_s).exists(), f"Missing pre-cleanup sentinel {rel_s}")
                self.assertTrue((stage_out / ".checkpoints" / f"{sid}.done").is_file())
                self.assertTrue((stage_out / ".checkpoints" / f"{sid}.config").is_file())

                with oc.F06RunLock(stage_out, "run_s16") as lk:
                    req = oc.build_cleanup_request("run_s16", "execute", "stage-only", sid)
                    res = oc.execute_cleanup(
                        str(stage_out), req, lock_obj=lk, template_values=_all_template_values()
                    )

                self.assertEqual(res["status"], "COMPLETE", msg=res)
                self.assertFalse(res["is_partial"])
                self.assertFalse(res["idempotent"])
                self.assertGreaterEqual(len(res["operations_applied"]), 3)

                for rel_s in EXPECTED_STAGE_SENTINEL_FILES[sid]:
                    self.assertFalse((stage_out / rel_s).exists(), f"Sentinel {rel_s} survived cleanup")
                self.assertFalse((stage_out / ".checkpoints" / f"{sid}.done").exists())
                self.assertFalse((stage_out / ".checkpoints" / f"{sid}.config").exists())
                self.assertTrue((stage_out / ".checkpoints").is_dir())

    def test_02_05a_vamb_closure_cleanup_preserves_05b_metabinner_05c_comebin_03_kraken2_12a(self) -> None:
        """Mandatory Integration Case 2: Successful descendant cleanup (05a_vamb closure)."""
        self._publish_all_16_stages("run_clos_vamb")
        protected = self._seed_protected_infrastructure()

        with oc.F06RunLock(self.outdir, "run_clos_vamb") as lk:
            req = oc.build_cleanup_request(
                "run_clos_vamb", "execute", "stage-and-descendants", "05a_vamb"
            )
            res = oc.execute_cleanup(
                str(self.outdir), req, lock_obj=lk, template_values=_all_template_values()
            )

        self.assertEqual(res["status"], "COMPLETE", msg=res)
        expected_removed = set(EXPECTED_F08_CLOSURES["05a_vamb"])
        expected_preserved = set(EXPECTED_16_STAGES) - expected_removed

        for sid in expected_removed:
            with self.subTest(removed_stage=sid):
                self.assertFalse((self.outdir / ".checkpoints" / f"{sid}.done").exists())
                self.assertFalse((self.outdir / ".checkpoints" / f"{sid}.config").exists())
                for rel_s in EXPECTED_STAGE_SENTINEL_FILES[sid]:
                    self.assertFalse((self.outdir / rel_s).exists())

        for sid in expected_preserved:
            with self.subTest(preserved_stage=sid):
                self.assertTrue((self.outdir / ".checkpoints" / f"{sid}.done").is_file())
                self.assertTrue((self.outdir / ".checkpoints" / f"{sid}.config").is_file())
                for rel_s in EXPECTED_STAGE_SENTINEL_FILES[sid]:
                    self.assertTrue((self.outdir / rel_s).exists())

        self.assertTrue((self.outdir / "05_binning").is_dir())
        self.assertTrue((self.outdir / "12_summary").is_dir())
        for p in protected.values():
            self.assertTrue(p.is_file())

    def test_03_06_refinement_closure_cleanup_preserves_upstream_binners_mapping_and_taxonomy(self) -> None:
        self._publish_all_16_stages("run_clos_ref")
        with oc.F06RunLock(self.outdir, "run_clos_ref") as lk:
            req = oc.build_cleanup_request(
                "run_clos_ref", "execute", "stage-and-descendants", "06_refinement"
            )
            res = oc.execute_cleanup(
                str(self.outdir), req, lock_obj=lk, template_values=_all_template_values()
            )

        self.assertEqual(res["status"], "COMPLETE", msg=res)
        expected_removed = set(EXPECTED_F08_CLOSURES["06_refinement"])
        for sid in EXPECTED_16_STAGES:
            if sid in expected_removed:
                self.assertFalse((self.outdir / ".checkpoints" / f"{sid}.done").exists())
                for rel_s in EXPECTED_STAGE_SENTINEL_FILES[sid]:
                    self.assertFalse((self.outdir / rel_s).exists())
            else:
                self.assertTrue((self.outdir / ".checkpoints" / f"{sid}.done").is_file())
                for rel_s in EXPECTED_STAGE_SENTINEL_FILES[sid]:
                    self.assertTrue((self.outdir / rel_s).exists())

    def test_04_10_gtdbtk_closure_cleanup_preserves_11_coverm_09_filter_mags_and_12a_in_12_summary(self) -> None:
        self._publish_all_16_stages("run_clos_gtdb")
        with oc.F06RunLock(self.outdir, "run_clos_gtdb") as lk:
            req = oc.build_cleanup_request(
                "run_clos_gtdb", "execute", "stage-and-descendants", "10_gtdbtk"
            )
            res = oc.execute_cleanup(
                str(self.outdir), req, lock_obj=lk, template_values=_all_template_values()
            )

        self.assertEqual(res["status"], "COMPLETE", msg=res)
        for sid in ("10_gtdbtk", "12b_mag_summary", "12c_run_overview"):
            self.assertFalse((self.outdir / ".checkpoints" / f"{sid}.done").exists())
            self.assertFalse((self.outdir / ".checkpoints" / f"{sid}.config").exists())
            for rel_s in EXPECTED_STAGE_SENTINEL_FILES[sid]:
                self.assertFalse((self.outdir / rel_s).exists())

        for sid in ("09_filter_mags", "11_coverm", "12a_taxonomy_summary", "03_kraken2"):
            self.assertTrue((self.outdir / ".checkpoints" / f"{sid}.done").is_file())
            for rel_s in EXPECTED_STAGE_SENTINEL_FILES[sid]:
                self.assertTrue((self.outdir / rel_s).exists())
        self.assertTrue((self.outdir / "12_summary").is_dir())

    def test_05_03_kraken2_closure_cleanup_removes_03_12a_12c_while_preserving_12b_and_mag_branch(self) -> None:
        self._publish_all_16_stages("run_clos_krk")
        with oc.F06RunLock(self.outdir, "run_clos_krk") as lk:
            req = oc.build_cleanup_request(
                "run_clos_krk", "execute", "stage-and-descendants", "03_kraken2"
            )
            res = oc.execute_cleanup(
                str(self.outdir), req, lock_obj=lk, template_values=_all_template_values()
            )

        self.assertEqual(res["status"], "COMPLETE", msg=res)
        for sid in ("03_kraken2", "12a_taxonomy_summary", "12c_run_overview"):
            self.assertFalse((self.outdir / ".checkpoints" / f"{sid}.done").exists())
            for rel_s in EXPECTED_STAGE_SENTINEL_FILES[sid]:
                self.assertFalse((self.outdir / rel_s).exists())

        for sid in ("02_megahit", "04_mapping", "05a_vamb", "08_checkm2", "09_filter_mags", "10_gtdbtk", "11_coverm", "12b_mag_summary"):
            self.assertTrue((self.outdir / ".checkpoints" / f"{sid}.done").is_file())
            for rel_s in EXPECTED_STAGE_SENTINEL_FILES[sid]:
                self.assertTrue((self.outdir / rel_s).exists())


# ==============================================================================
# 6. TestF09CFrozenMembershipAuthority (5 methods)
# ==============================================================================


class TestF09CFrozenMembershipAuthority(_TmpCleanupMixin):
    """Verify F-09B frozen-membership authority for file-set cleanup (Section 7)."""

    def test_01_fileset_deletion_uses_f09b_frozen_membership_for_publication_generation(self) -> None:
        pub = self._publish_stage_via_f09b("09_filter_mags", "run_fm_01", cleanup_staging=False)
        gen = pub["intent"]["generation"]

        req = oc.build_cleanup_request(
            "run_fm_01",
            "execute",
            "stage-only",
            "09_filter_mags",
            expected_publication_generation=gen,
        )
        with oc.F06RunLock(self.outdir, "run_fm_01") as lk:
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
        self.assertEqual(res["status"], "COMPLETE", msg=res)
        self.assertFalse((self.outdir / "09_mags" / "mag_v1.fa").exists())

    def test_02_fileset_without_f09b_frozen_membership_authority_blocks_before_phase2(self) -> None:
        # Manually create 09_mags/*.fa and checkpoints WITHOUT F-09B frozen membership authority
        mags_dir = self.outdir / "09_mags"
        mags_dir.mkdir(parents=True, exist_ok=True)
        (mags_dir / "mag_manual.fa").write_text(">m1\nACGT\n", encoding="utf-8")
        (mags_dir / "mag_filter_manifest.tsv").write_text(
            "mag_id\tcompleteness\tcontamination\tmin_completeness\tmax_contamination\tretained\treason\tsource_path\toutput_path\n"
            f"mag_manual\t95.0\t1.0\t70\t10\ttrue\tretained\t/tmp/s\t{mags_dir / 'mag_manual.fa'}\n",
            encoding="utf-8",
        )
        ckpt_dir = self.outdir / ".checkpoints"
        ckpt_dir.mkdir(parents=True, exist_ok=True)
        (ckpt_dir / "09_filter_mags.config").write_text(_sample_config_content("09_filter_mags"), encoding="utf-8")
        (ckpt_dir / "09_filter_mags.done").write_text("done\n", encoding="utf-8")

        with oc.F06RunLock(self.outdir, "run_fm_02") as lk:
            req = oc.build_cleanup_request("run_fm_02", "execute", "stage-only", "09_filter_mags")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue((mags_dir / "mag_manual.fa").is_file())
        self.assertTrue((ckpt_dir / "09_filter_mags.done").is_file())

    def test_03_unregistered_added_member_under_owned_root_causes_blocked_and_preserves_all(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_fm_03")
        extra_file = self.outdir / "02_assembly" / "unregistered_user_notes.txt"
        extra_file.write_text("user notes\n", encoding="utf-8")

        with oc.F06RunLock(self.outdir, "run_fm_03") as lk:
            req = oc.build_cleanup_request("run_fm_03", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue(extra_file.is_file())
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())

    def test_04_modified_or_type_changed_or_missing_frozen_member_causes_blocked(self) -> None:
        with self.subTest("modified-member-fingerprint-drift"):
            out_mod = self.tmp_root / "out_mod"
            out_mod.mkdir()
            self._publish_stage_via_f09b("03_kraken2", "run_fm_04", outdir=out_mod)
            (out_mod / "03_kraken2" / "bracken_sample1.txt").write_text(
                "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
                "Escherichia coli\t562\tS\t999\t0\t999\t1.00000\n",
                encoding="utf-8",
            )
            with oc.F06RunLock(out_mod, "run_fm_04") as lk:
                req = oc.build_cleanup_request("run_fm_04", "execute", "stage-only", "03_kraken2")
                res = oc.execute_cleanup(str(out_mod), req, lock_obj=lk)
            self.assertEqual(res["status"], "BLOCKED", msg=res)
            self.assertEqual(res["operations_applied"], [])

        with self.subTest("missing-frozen-member"):
            out_mis = self.tmp_root / "out_mis"
            out_mis.mkdir()
            self._publish_stage_via_f09b("01_fastp", "run_fm_04", outdir=out_mis)
            (out_mis / "01_qc" / "reports" / "html" / "sample1.html").unlink()
            with oc.F06RunLock(out_mis, "run_fm_04") as lk:
                req = oc.build_cleanup_request("run_fm_04", "execute", "stage-only", "01_fastp")
                res = oc.execute_cleanup(str(out_mis), req, lock_obj=lk)
            self.assertEqual(res["status"], "BLOCKED", msg=res)
            self.assertEqual(res["operations_applied"], [])

    def test_05_no_glob_or_recursive_delete_primitive_used_as_destructive_authority(self) -> None:
        src = OUTPUT_CLEANUP_SCRIPT.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(OUTPUT_CLEANUP_SCRIPT))
        forbidden_calls = {"rmtree", "glob", "iglob", "rglob", "system", "popen"}
        for node in ast.walk(tree):
            if isinstance(node, ast.Attribute) and node.attr in forbidden_calls:
                self.fail(f"Forbidden call attribute '{node.attr}' found in output_cleanup.py:{node.lineno}")


# ==============================================================================
# 7. TestF09CSymlinkHardLinkSpecialFileAndMountSafety (5 methods)
# ==============================================================================


class TestF09CSymlinkHardLinkSpecialFileAndMountSafety(_TmpCleanupMixin):
    """Verify symlink, hard-link, special-file, and mount-point safety (Section 12)."""

    def test_01_internal_owned_symlinks_unlinked_as_links_without_touching_targets(self) -> None:
        self._publish_stage_via_f09b("05a_vamb", "run_sym_01")
        link_path = self.outdir / "05_binning" / "vamb" / "final_bins" / "bin_v1.fa"
        self.assertTrue(link_path.is_symlink())

        with oc.F06RunLock(self.outdir, "run_sym_01") as lk:
            req = oc.build_cleanup_request("run_sym_01", "execute", "stage-only", "05a_vamb")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
        self.assertEqual(res["status"], "COMPLETE", msg=res)
        self.assertFalse(link_path.exists())
        self.assertFalse(link_path.is_symlink())

    def test_02_external_symlink_target_outside_outdir_never_followed_modified_or_deleted(self) -> None:
        ext_target = self.tmp_root / "external_precious_genome.fa"
        ext_target.write_text(">precious\nACGTACGT\n", encoding="utf-8")
        ext_hash_before = _sha256_file(ext_target)

        self._publish_stage_via_f09b("02_megahit", "run_sym_02")
        contigs = self.outdir / "02_assembly" / "final.contigs.fa"
        contigs.unlink()
        contigs.symlink_to(ext_target)

        with oc.F06RunLock(self.outdir, "run_sym_02") as lk:
            req = oc.build_cleanup_request("run_sym_02", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertIn(res["status"], {"BLOCKED", "RECOVERY_REQUIRED"}, msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue(ext_target.is_file())
        self.assertEqual(_sha256_file(ext_target), ext_hash_before)

    def test_03_regular_file_with_hard_link_count_greater_than_one_rejected_fail_closed(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_hl_03")
        contigs = self.outdir / "02_assembly" / "final.contigs.fa"
        external_hardlink = self.tmp_root / "hardlink_anchor.fa"
        os.link(contigs, external_hardlink)
        self.assertEqual(os.lstat(contigs).st_nlink, 2)

        with oc.F06RunLock(self.outdir, "run_hl_03") as lk:
            req = oc.build_cleanup_request("run_hl_03", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue(contigs.is_file())
        self.assertTrue(external_hardlink.is_file())

    def test_04_fifo_special_file_in_owned_directory_rejected_fail_closed(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_fifo_04")
        fifo_path = self.outdir / "02_assembly" / "unexpected.fifo"
        os.mkfifo(fifo_path)

        with oc.F06RunLock(self.outdir, "run_fifo_04") as lk:
            req = oc.build_cleanup_request("run_fifo_04", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())

    def test_05_mount_point_or_cross_device_entry_rejected_fail_closed(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_mnt_05")
        assembly_dir = str((self.outdir / "02_assembly").resolve())
        hooks = oc.CleanupHooks(
            ismount_fn=lambda p: os.path.realpath(p) == assembly_dir
        )
        with oc.F06RunLock(self.outdir, "run_mnt_05") as lk:
            req = oc.build_cleanup_request("run_mnt_05", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())


# ==============================================================================
# 8. TestF09CPhase1Conflicts (5 methods)
# ==============================================================================


class TestF09CPhase1Conflicts(_TmpCleanupMixin):
    """Verify Phase-1 conflict detection -> BLOCKED with zero deletions (Section 10)."""

    def test_01_graph_fingerprint_drift_in_phase1_returns_blocked_zero_deletions(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_p1_01")
        req = oc.build_cleanup_request(
            "run_p1_01",
            "execute",
            "stage-only",
            "02_megahit",
            expected_graph_fingerprint="0" * 64,
        )
        with oc.F06RunLock(self.outdir, "run_p1_01") as lk:
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertFalse(res["is_partial"])
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())

    def test_02_registry_fingerprint_drift_in_phase1_returns_blocked_zero_deletions(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_p1_02")
        req = oc.build_cleanup_request(
            "run_p1_02",
            "execute",
            "stage-only",
            "02_megahit",
            expected_registry_fingerprint="f" * 64,
        )
        with oc.F06RunLock(self.outdir, "run_p1_02") as lk:
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())

    def test_03_publication_generation_mismatch_in_phase1_returns_blocked_zero_deletions(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_p1_03")
        req = oc.build_cleanup_request(
            "run_p1_03",
            "execute",
            "stage-only",
            "02_megahit",
            expected_publication_generation="gen_wrong_999",
        )
        with oc.F06RunLock(self.outdir, "run_p1_03") as lk:
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())

    def test_04_preflight_disk_drift_before_intent_persistence_returns_blocked_zero_deletions(self) -> None:
        """Mandatory Integration Case 4: Drift during Phase 1 -> BLOCKED."""
        self._publish_stage_via_f09b("02_megahit", "run_p1_04")
        contigs = self.outdir / "02_assembly" / "final.contigs.fa"

        def _mutate_during_phase1(step: str, _ctx: Dict[str, Any]) -> None:
            if step == "before-preflight":
                contigs.write_text(">ctg_drifted_in_phase1\nACGT\n", encoding="utf-8")

        hooks = oc.CleanupHooks(before_step_hook=_mutate_during_phase1)
        with oc.F06RunLock(self.outdir, "run_p1_04") as lk:
            req = oc.build_cleanup_request("run_p1_04", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertFalse(res["is_partial"])
        self.assertTrue(contigs.is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.config").is_file())

    def test_05_phase1_ownership_failure_returns_blocked_with_empty_operations_applied(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_p1_05")
        for fail_phase in ("before-manifest-generation", "before-preflight", "before-intent-persistence"):
            with self.subTest(phase=fail_phase):
                def _bad_owner(_out: str, _rid: str, phase: str, _fp: str = fail_phase) -> None:
                    if phase == _fp:
                        raise op.PublicationOwnershipError(f"Simulated ownership loss at {phase}")

                hooks = oc.CleanupHooks(ownership_verifier=_bad_owner)
                with oc.F06RunLock(self.outdir, "run_p1_05") as lk:
                    req = oc.build_cleanup_request("run_p1_05", "execute", "stage-only", "02_megahit")
                    res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)
                self.assertEqual(res["status"], "BLOCKED", msg=res)
                self.assertEqual(res["operations_applied"], [])
                self.assertFalse(res["is_partial"])
                self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())


# ==============================================================================
# 9. TestF09CPhase2Failures (5 methods)
# ==============================================================================


class TestF09CPhase2Failures(_TmpCleanupMixin):
    """Verify Phase-2 failure classification: FAILED vs FAILED_PARTIAL (Section 10 & 12)."""

    def test_01_manifest_sha256_tampering_before_phase2_returns_failed_zero_deletions(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_p2_01")

        def _tamper_manifest(step: str, _ctx: Dict[str, Any]) -> None:
            if step == "after-intent-persistence":
                for mf in (self.outdir / ".cleanup" / "run_p2_01").rglob("cleanup-manifest.json"):
                    doc = json.loads(mf.read_text(encoding="utf-8"))
                    doc["manifest_sha256"] = "0" * 64
                    mf.write_text(json.dumps(doc), encoding="utf-8")

        hooks = oc.CleanupHooks(after_step_hook=_tamper_manifest)
        with oc.F06RunLock(self.outdir, "run_p2_01") as lk:
            req = oc.build_cleanup_request("run_p2_01", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)

        self.assertEqual(res["status"], "FAILED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertFalse(res["is_partial"])
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())

    def test_02_disk_drift_before_first_operation_returns_failed_preserving_done_and_config(self) -> None:
        """Mandatory Integration Case 5: Drift during Phase 2 before deletion -> FAILED."""
        self._publish_stage_via_f09b("02_megahit", "run_p2_02")
        done_file = self.outdir / ".checkpoints" / "02_megahit.done"

        def _drift_before_first_op(step: str, _ctx: Dict[str, Any]) -> None:
            if step == "before-path:.checkpoints/02_megahit.done":
                done_file.write_text("mutated_after_phase1\n", encoding="utf-8")

        hooks = oc.CleanupHooks(before_step_hook=_drift_before_first_op)
        with oc.F06RunLock(self.outdir, "run_p2_02") as lk:
            req = oc.build_cleanup_request("run_p2_02", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)

        self.assertEqual(res["status"], "FAILED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertFalse(res["is_partial"])
        self.assertTrue(done_file.is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.config").is_file())
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())

    def test_03_failure_immediately_after_done_removal_returns_failed_partial(self) -> None:
        """Mandatory Integration Case 6: Failure after .done removal -> FAILED_PARTIAL."""
        self._publish_stage_via_f09b("02_megahit", "run_p2_03")

        def _fail_on_product_unlink(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            if leaf.endswith("final.contigs.fa"):
                raise OSError(errno.EACCES, "Simulated EACCES unlinking final.contigs.fa")
            os.unlink(leaf, dir_fd=dir_fd)

        hooks = oc.CleanupHooks(unlink_fn=_fail_on_product_unlink)
        with oc.F06RunLock(self.outdir, "run_p2_03") as lk:
            req = oc.build_cleanup_request("run_p2_03", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)

        self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
        self.assertTrue(res["is_partial"])
        self.assertEqual(len(res["operations_applied"]), 1)
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.config").is_file())
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())

    def test_04_failure_after_first_product_deletion_returns_failed_partial_with_exact_subset(self) -> None:
        """Mandatory Integration Case 7: Failure after first product deletion -> FAILED_PARTIAL."""
        self._publish_stage_via_f09b("03_kraken2", "run_p2_04")
        product_unlinks = 0

        def _fail_on_second_product(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            nonlocal product_unlinks
            if not leaf.endswith(".done") and not leaf.endswith(".config"):
                product_unlinks += 1
                if product_unlinks == 2:
                    raise OSError(errno.EIO, "Simulated EIO on second product unlink")
            os.unlink(leaf, dir_fd=dir_fd)

        hooks = oc.CleanupHooks(unlink_fn=_fail_on_second_product)
        with oc.F06RunLock(self.outdir, "run_p2_04") as lk:
            req = oc.build_cleanup_request("run_p2_04", "execute", "stage-only", "03_kraken2")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)

        self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
        self.assertTrue(res["is_partial"])
        # Exactly 2 operations completed: .done removal + 1st product removal
        self.assertEqual(len(res["operations_applied"]), 2)
        self.assertFalse((self.outdir / ".checkpoints" / "03_kraken2.done").exists())
        self.assertTrue((self.outdir / ".checkpoints" / "03_kraken2.config").is_file())

    def test_05_unexpected_directory_child_during_phase2_preserves_parent_and_returns_failed_partial(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_p2_05")

        def _inject_unexpected_child(step: str, _entry: Dict[str, Any]) -> None:
            if step == "after-path:02_assembly/final.contigs.fa":
                (self.outdir / "02_assembly" / "late_intruder.txt").write_text("intruder\n", encoding="utf-8")

        hooks = oc.CleanupHooks(after_step_hook=_inject_unexpected_child)
        with oc.F06RunLock(self.outdir, "run_p2_05") as lk:
            req = oc.build_cleanup_request("run_p2_05", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)

        self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
        self.assertTrue(res["is_partial"])
        self.assertTrue((self.outdir / "02_assembly").is_dir())
        self.assertTrue((self.outdir / "02_assembly" / "late_intruder.txt").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.config").is_file())


# ==============================================================================
# 10. TestF09CResultClassificationAndTaxonomy (4 methods)
# ==============================================================================


class TestF09CResultClassificationAndTaxonomy(_TmpCleanupMixin):
    """Verify the closed 6-state result taxonomy and evidence persistence (Section 5, 10, 11)."""

    def test_01_closed_six_state_result_taxonomy_enforced(self) -> None:
        self.assertEqual(ep.CLEANUP_RESULT_STATES, EXPECTED_RESULT_STATES)

    def test_02_failed_operation_is_never_recorded_in_operations_applied(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_tax_02")
        plan_doc = oc.plan_cleanup(
            str(self.outdir),
            oc.build_cleanup_request("run_tax_02", "plan", "stage-only", "02_megahit"),
        )
        done_op_id = plan_doc["executable_operations"][0]["operation_id"]
        contigs_op_id = plan_doc["executable_operations"][1]["operation_id"]

        def _fail_contigs(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            if leaf.endswith("final.contigs.fa"):
                raise OSError(errno.EPERM, "Simulated EPERM")
            os.unlink(leaf, dir_fd=dir_fd)

        with oc.F06RunLock(self.outdir, "run_tax_02") as lk:
            req = oc.build_cleanup_request("run_tax_02", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(
                str(self.outdir), req, lock_obj=lk, hooks=oc.CleanupHooks(unlink_fn=_fail_contigs)
            )

        self.assertEqual(res["status"], "FAILED_PARTIAL")
        self.assertEqual(res["operations_applied"], [done_op_id])
        self.assertNotIn(contigs_op_id, res["operations_applied"])

    def test_03_partial_execution_is_never_mislabeled_as_blocked_or_complete(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_tax_03")

        def _lose_ownership_before_complete(_out: str, _rid: str, phase: str) -> None:
            if phase == "before-complete":
                raise op.PublicationOwnershipError("Lost ownership right before COMPLETE")

        with oc.F06RunLock(self.outdir, "run_tax_03") as lk:
            req = oc.build_cleanup_request("run_tax_03", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(
                str(self.outdir),
                req,
                lock_obj=lk,
                hooks=oc.CleanupHooks(ownership_verifier=_lose_ownership_before_complete),
            )

        self.assertEqual(res["status"], "FAILED_PARTIAL")
        self.assertTrue(res["is_partial"])
        self.assertNotIn(res["status"], {"BLOCKED", "COMPLETE", "FAILED"})

    def test_04_evidence_files_persisted_and_preserved_across_all_execute_terminal_states(self) -> None:
        scenarios = ["COMPLETE", "BLOCKED", "FAILED", "FAILED_PARTIAL", "RECOVERY_REQUIRED"]
        for st_target in scenarios:
            with self.subTest(terminal_state=st_target):
                sub_out = self.tmp_root / f"ev_{st_target}"
                sub_out.mkdir()
                rid = f"run_ev_{st_target.lower()}"
                cid = f"cln_{st_target.lower()}_01"
                if st_target != "RECOVERY_REQUIRED":
                    self._publish_stage_via_f09b("02_megahit", rid, outdir=sub_out)
                else:
                    # Plant ambiguous foreign cleanup evidence so absence is ambiguous -> RECOVERY_REQUIRED
                    (sub_out / ".cleanup" / "run_foreign_ambig").mkdir(parents=True, exist_ok=True)

                hooks = oc.CleanupHooks()
                req = oc.build_cleanup_request(rid, "execute", "stage-only", "02_megahit")
                if st_target == "BLOCKED":
                    req["expected_graph_fingerprint"] = "b" * 64
                elif st_target == "FAILED":
                    hooks = oc.CleanupHooks(
                        before_step_hook=lambda s, _c: (_ for _ in ()).throw(RuntimeError("pre-phase2-fail"))
                        if s == "before-phase-2"
                        else None
                    )
                elif st_target == "FAILED_PARTIAL":
                    hooks = oc.CleanupHooks(
                        after_step_hook=lambda s, _c: (_ for _ in ()).throw(RuntimeError("post-done-fail"))
                        if s == "after-done-remove:02_megahit"
                        else None
                    )

                with oc.F06RunLock(sub_out, rid) as lk:
                    res = oc.execute_cleanup(
                        str(sub_out), req, cleanup_id=cid, lock_obj=lk, hooks=hooks
                    )

                self.assertEqual(res["status"], st_target, msg=res)
                ev_dir = sub_out / ".cleanup" / rid / cid
                self.assertTrue((ev_dir / "cleanup-intent.json").is_file())
                self.assertTrue((ev_dir / "cleanup-manifest.json").is_file())
                self.assertTrue((ev_dir / "cleanup-result.json").is_file())


# ==============================================================================
# 11. TestF09CIdempotenceAndRetry (4 methods)
# ==============================================================================


class TestF09CIdempotenceAndRetry(_TmpCleanupMixin):
    """Verify evidence-based idempotence and state-aware retry after FAILED_PARTIAL (Section 11)."""

    def test_01_idempotent_repeat_after_complete_returns_complete_idempotent_true_zero_ops(self) -> None:
        """Mandatory Integration Case 10: Idempotent retry after COMPLETE."""
        self._publish_stage_via_f09b("04_mapping", "run_idem_01")
        with oc.F06RunLock(self.outdir, "run_idem_01") as lk:
            req = oc.build_cleanup_request("run_idem_01", "execute", "stage-only", "04_mapping")
            r1 = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_first", lock_obj=lk)
            self.assertEqual(r1["status"], "COMPLETE")
            self.assertFalse(r1["idempotent"])
            self.assertGreater(len(r1["operations_applied"]), 0)

            r2 = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_second", lock_obj=lk)
            self.assertEqual(r2["status"], "COMPLETE")
            self.assertTrue(r2["idempotent"])
            self.assertEqual(r2["operations_applied"], [])
            self.assertEqual(r2["manifest_sha256"], r1["manifest_sha256"])

        # Both evidence records are preserved
        self.assertTrue((self.outdir / ".cleanup" / "run_idem_01" / "cln_first" / "cleanup-result.json").is_file())
        self.assertTrue((self.outdir / ".cleanup" / "run_idem_01" / "cln_second" / "cleanup-result.json").is_file())

    def test_02_objects_absent_without_matching_complete_evidence_returns_recovery_required(self) -> None:
        # Ambiguous absence (foreign staging residual present with zero owned objects or COMPLETE evidence)
        (self.outdir / ".staging" / "run_foreign_ambig" / "02_megahit").mkdir(parents=True, exist_ok=True)
        with oc.F06RunLock(self.outdir, "run_idem_02") as lk:
            req = oc.build_cleanup_request("run_idem_02", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "RECOVERY_REQUIRED", msg=res)
        self.assertFalse(res["idempotent"])
        self.assertEqual(res["operations_applied"], [])

    def test_03_objects_absent_with_tampered_or_foreign_evidence_returns_recovery_required(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_foreign_owner")
        with oc.F06RunLock(self.outdir, "run_foreign_owner") as lk_f:
            req_f = oc.build_cleanup_request("run_foreign_owner", "execute", "stage-only", "02_megahit")
            r_f = oc.execute_cleanup(str(self.outdir), req_f, cleanup_id="cln_f1", lock_obj=lk_f)
            self.assertEqual(r_f["status"], "COMPLETE")

        # Another run_id attempting cleanup when objects are absent without ITS OWN COMPLETE evidence
        with oc.F06RunLock(self.outdir, "run_new_owner") as lk_n:
            req_n = oc.build_cleanup_request("run_new_owner", "execute", "stage-only", "02_megahit")
            r_n = oc.execute_cleanup(str(self.outdir), req_n, cleanup_id="cln_n1", lock_obj=lk_n)
            self.assertEqual(r_n["status"], "RECOVERY_REQUIRED", msg=r_n)
            self.assertFalse(r_n["idempotent"])

    def test_04_state_aware_retry_after_failed_partial_derives_new_manifest_and_preserves_old_evidence(self) -> None:
        """Mandatory Integration Case 11: State-aware retry after FAILED_PARTIAL."""
        self._publish_stage_via_f09b("03_kraken2", "run_retry_04")
        unlinked_count = 0

        def _fail_after_first_product(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            nonlocal unlinked_count
            if not leaf.endswith(".done") and not leaf.endswith(".config"):
                unlinked_count += 1
                if unlinked_count == 2:
                    raise OSError(errno.EIO, "Simulated failure on 2nd product file")
            os.unlink(leaf, dir_fd=dir_fd)

        with oc.F06RunLock(self.outdir, "run_retry_04") as lk:
            req = oc.build_cleanup_request("run_retry_04", "execute", "stage-only", "03_kraken2")
            r1 = oc.execute_cleanup(
                str(self.outdir),
                req,
                cleanup_id="cln_attempt_1",
                lock_obj=lk,
                hooks=oc.CleanupHooks(unlink_fn=_fail_after_first_product),
            )
            self.assertEqual(r1["status"], "FAILED_PARTIAL", msg=r1)
            self.assertEqual(len(r1["operations_applied"]), 2)

            # Retry without fault injection: must derive a new manifest for remaining objects
            r2 = oc.execute_cleanup(
                str(self.outdir),
                req,
                cleanup_id="cln_attempt_2",
                lock_obj=lk,
            )
            self.assertEqual(r2["status"], "COMPLETE", msg=r2)
            self.assertFalse(r2["idempotent"])
            self.assertNotEqual(r2["manifest_sha256"], r1["manifest_sha256"])
            # New manifest operations must be disjoint from the already-applied operations of attempt 1
            self.assertTrue(set(r1["operations_applied"]).isdisjoint(set(r2["operations_applied"])))

        self.assertFalse((self.outdir / "03_kraken2").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "03_kraken2.done").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "03_kraken2.config").exists())
        self.assertTrue(
            (self.outdir / ".cleanup" / "run_retry_04" / "cln_attempt_1" / "cleanup-result.json").is_file()
        )
        self.assertTrue(
            (self.outdir / ".cleanup" / "run_retry_04" / "cln_attempt_2" / "cleanup-result.json").is_file()
        )


# ==============================================================================
# 12. TestF09CCheckpointInvalidationAndFinalStates (5 methods)
# ==============================================================================


class TestF09CCheckpointInvalidationAndFinalStates(_TmpCleanupMixin):
    """Verify checkpoint invalidation order and final checkpoint states (Section 13)."""

    def test_01_strict_execution_order_done_then_products_then_verify_then_config(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_ckpt_01")
        events: List[str] = []

        def _unlink_trace(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            self.assertIsNotNone(dir_fd)
            parent_real = os.readlink(f"/proc/self/fd/{dir_fd}")
            rel = os.path.relpath(os.path.join(parent_real, leaf), str(self.outdir.resolve()))
            events.append(f"unlink:{rel}")
            os.unlink(leaf, dir_fd=dir_fd)

        def _rmdir_trace(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            self.assertIsNotNone(dir_fd)
            parent_real = os.readlink(f"/proc/self/fd/{dir_fd}")
            rel = os.path.relpath(os.path.join(parent_real, leaf), str(self.outdir.resolve()))
            events.append(f"rmdir:{rel}")
            os.rmdir(leaf, dir_fd=dir_fd)

        with oc.F06RunLock(self.outdir, "run_ckpt_01") as lk:
            req = oc.build_cleanup_request("run_ckpt_01", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(
                str(self.outdir),
                req,
                lock_obj=lk,
                hooks=oc.CleanupHooks(unlink_fn=_unlink_trace, rmdir_fn=_rmdir_trace),
            )

        self.assertEqual(res["status"], "COMPLETE")
        self.assertEqual(
            events,
            [
                "unlink:.checkpoints/02_megahit.done",
                "unlink:02_assembly/final.contigs.fa",
                "rmdir:02_assembly",
                "unlink:.checkpoints/02_megahit.config",
            ],
        )

    def test_02_complete_state_leaves_affected_done_products_and_config_absent_and_checkpoints_root_intact(self) -> None:
        self._publish_stage_via_f09b("08_checkm2", "run_ckpt_02")
        with oc.F06RunLock(self.outdir, "run_ckpt_02") as lk:
            req = oc.build_cleanup_request("run_ckpt_02", "execute", "stage-only", "08_checkm2")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "COMPLETE")
        self.assertFalse((self.outdir / ".checkpoints" / "08_checkm2.done").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "08_checkm2.config").exists())
        self.assertFalse((self.outdir / "08_checkm2").exists())
        self.assertTrue((self.outdir / ".checkpoints").is_dir())

    def test_03_failed_before_done_removal_leaves_done_config_and_all_products_intact(self) -> None:
        self._publish_stage_via_f09b("08_checkm2", "run_ckpt_03")

        def _fail_done_unlink(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            if leaf.endswith("08_checkm2.done"):
                raise OSError(errno.EACCES, "Cannot unlink .done")
            os.unlink(leaf, dir_fd=dir_fd)

        with oc.F06RunLock(self.outdir, "run_ckpt_03") as lk:
            req = oc.build_cleanup_request("run_ckpt_03", "execute", "stage-only", "08_checkm2")
            res = oc.execute_cleanup(
                str(self.outdir), req, lock_obj=lk, hooks=oc.CleanupHooks(unlink_fn=_fail_done_unlink)
            )

        self.assertEqual(res["status"], "FAILED")
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue((self.outdir / ".checkpoints" / "08_checkm2.done").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "08_checkm2.config").is_file())
        self.assertTrue((self.outdir / "08_checkm2" / "quality_report.tsv").is_file())

    def test_04_failed_partial_leaves_done_absent_and_preserves_config_as_diagnostic_metadata(self) -> None:
        self._publish_stage_via_f09b("08_checkm2", "run_ckpt_04")

        def _fail_rmdir(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            if leaf.endswith("08_checkm2"):
                raise OSError(errno.EBUSY, "Simulated EBUSY on root rmdir")
            os.rmdir(leaf, dir_fd=dir_fd)

        with oc.F06RunLock(self.outdir, "run_ckpt_04") as lk:
            req = oc.build_cleanup_request("run_ckpt_04", "execute", "stage-only", "08_checkm2")
            res = oc.execute_cleanup(
                str(self.outdir), req, lock_obj=lk, hooks=oc.CleanupHooks(rmdir_fn=_fail_rmdir)
            )

        self.assertEqual(res["status"], "FAILED_PARTIAL")
        self.assertFalse((self.outdir / ".checkpoints" / "08_checkm2.done").exists())
        self.assertTrue((self.outdir / ".checkpoints" / "08_checkm2.config").is_file())

    def test_05_unaffected_stage_checkpoints_and_legacy_summary_marker_remain_untouched(self) -> None:
        self._seed_protected_infrastructure()
        self._publish_stage_via_f09b("01_fastp", "run_ckpt_05")
        self._publish_stage_via_f09b("03_kraken2", "run_ckpt_05")
        self._publish_stage_via_f09b("02_megahit", "run_ckpt_05")

        with oc.F06RunLock(self.outdir, "run_ckpt_05") as lk:
            req = oc.build_cleanup_request("run_ckpt_05", "execute", "stage-only", "03_kraken2")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "COMPLETE")
        self.assertTrue((self.outdir / ".checkpoints" / "01_fastp.done").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "01_fastp.config").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.config").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "12_summary.legacy").is_file())


# ==============================================================================
# 13. TestF09CSafeRestartSemantics (5 methods)
# ==============================================================================


class TestF09CSafeRestartSemantics(_TmpCleanupMixin):
    """Verify safe restart gating on COMPLETE and preservation of upstream/independent branches (Section 15)."""

    def test_01_restart_from_stage_executes_callback_only_after_complete(self) -> None:
        self._publish_all_16_stages("run_rst_01")
        executed: List[Tuple[str, List[str]]] = []

        with oc.F06RunLock(self.outdir, "run_rst_01") as lk:
            res = oc.restart_from_stage(
                str(self.outdir),
                "10_gtdbtk",
                "run_rst_01",
                lock_obj=lk,
                template_values=_all_template_values(),
                execute_stage_fn=lambda stg, aff: executed.append((stg, aff)) or "restarted-ok",
            )

        self.assertEqual(res["status"], "COMPLETE")
        self.assertTrue(res["restart_permitted"])
        self.assertTrue(res["restart_executed"])
        self.assertEqual(res["stage_execution_result"], "restarted-ok")
        self.assertEqual(executed, [("10_gtdbtk", ["10_gtdbtk", "12b_mag_summary", "12c_run_overview"])])

    def test_02_restart_never_starts_after_blocked_failed_failed_partial_or_recovery_required(self) -> None:
        for bad_state in ("BLOCKED", "FAILED", "FAILED_PARTIAL", "RECOVERY_REQUIRED"):
            with self.subTest(non_complete_state=bad_state):
                sub_out = self.tmp_root / f"rst_gate_{bad_state}"
                sub_out.mkdir()
                rid = f"run_rst_{bad_state.lower()}"
                if bad_state != "RECOVERY_REQUIRED":
                    self._publish_stage_via_f09b("12c_run_overview", rid, outdir=sub_out)
                else:
                    (sub_out / ".cleanup" / "run_foreign_ambig").mkdir(parents=True, exist_ok=True)

                callback_called = False

                def _cb(_s: str, _a: List[str]) -> None:
                    nonlocal callback_called
                    callback_called = True

                hooks = oc.CleanupHooks()
                exp_graph_fp = None
                if bad_state == "BLOCKED":
                    exp_graph_fp = "0" * 64
                elif bad_state == "FAILED":
                    hooks = oc.CleanupHooks(
                        before_step_hook=lambda s, _c: (_ for _ in ()).throw(RuntimeError("fail-p2"))
                        if s == "before-phase-2"
                        else None
                    )
                elif bad_state == "FAILED_PARTIAL":
                    hooks = oc.CleanupHooks(
                        after_step_hook=lambda s, _c: (_ for _ in ()).throw(RuntimeError("fail-partial"))
                        if s == "after-done-remove:12c_run_overview"
                        else None
                    )

                with oc.F06RunLock(sub_out, rid) as lk:
                    res = oc.restart_from_stage(
                        str(sub_out),
                        "12c_run_overview",
                        rid,
                        lock_obj=lk,
                        expected_graph_fingerprint=exp_graph_fp,
                        execute_stage_fn=_cb,
                        hooks=hooks,
                    )

                self.assertEqual(res["status"], bad_state)
                self.assertFalse(res["restart_permitted"])
                self.assertFalse(res["restart_executed"])
                self.assertFalse(callback_called, f"Restart callback must NEVER run after {bad_state}")

    def test_03_restart_preserves_upstream_and_independent_branches_reusable(self) -> None:
        self._publish_all_16_stages("run_rst_03")
        with oc.F06RunLock(self.outdir, "run_rst_03") as lk:
            res = oc.restart_from_stage(
                str(self.outdir),
                "05a_vamb",
                "run_rst_03",
                lock_obj=lk,
                template_values=_all_template_values(),
            )

        self.assertEqual(res["status"], "COMPLETE")
        self.assertTrue(res["restart_permitted"])
        for upstream_or_indep in (
            "01_fastp",
            "03_kraken2",
            "02_megahit",
            "04_mapping",
            "05b_metabinner",
            "05c_comebin",
            "12a_taxonomy_summary",
        ):
            with self.subTest(preserved_reusable=upstream_or_indep):
                self.assertTrue((self.outdir / ".checkpoints" / f"{upstream_or_indep}.done").is_file())
                self.assertTrue((self.outdir / ".checkpoints" / f"{upstream_or_indep}.config").is_file())
                insp = op.inspect_stage_recovery(
                    str(self.outdir), upstream_or_indep, template_values=_stage_template_values(upstream_or_indep)
                )
                self.assertEqual(insp["classification"], "clean")

    def test_04_restart_retry_after_complete_is_idempotent_and_executes_stage(self) -> None:
        self._publish_stage_via_f09b("12c_run_overview", "run_rst_04")
        with oc.F06RunLock(self.outdir, "run_rst_04") as lk:
            r1 = oc.restart_from_stage(
                str(self.outdir), "12c_run_overview", "run_rst_04", cleanup_id="cln_r1", lock_obj=lk
            )
            self.assertEqual(r1["status"], "COMPLETE")
            self.assertFalse(r1["cleanup_result"]["idempotent"])

            called = []
            r2 = oc.restart_from_stage(
                str(self.outdir),
                "12c_run_overview",
                "run_rst_04",
                cleanup_id="cln_r2",
                lock_obj=lk,
                execute_stage_fn=lambda s, _a: called.append(s),
            )
            self.assertEqual(r2["status"], "COMPLETE")
            self.assertTrue(r2["cleanup_result"]["idempotent"])
            self.assertEqual(r2["cleanup_result"]["operations_applied"], [])
            self.assertEqual(called, ["12c_run_overview"])

    def test_05_restart_retry_after_failed_partial_is_state_aware_and_executes_stage(self) -> None:
        self._publish_stage_via_f09b("12c_run_overview", "run_rst_05")
        with oc.F06RunLock(self.outdir, "run_rst_05") as lk:
            r1 = oc.restart_from_stage(
                str(self.outdir),
                "12c_run_overview",
                "run_rst_05",
                cleanup_id="cln_partial",
                lock_obj=lk,
                hooks=oc.CleanupHooks(
                    after_step_hook=lambda s, _c: (_ for _ in ()).throw(RuntimeError("stop-after-done"))
                    if s == "after-done-remove:12c_run_overview"
                    else None
                ),
            )
            self.assertEqual(r1["status"], "FAILED_PARTIAL")
            self.assertFalse(r1["restart_permitted"])

            called = []
            r2 = oc.restart_from_stage(
                str(self.outdir),
                "12c_run_overview",
                "run_rst_05",
                cleanup_id="cln_retry_ok",
                lock_obj=lk,
                execute_stage_fn=lambda s, _a: called.append(s),
            )
            self.assertEqual(r2["status"], "COMPLETE")
            self.assertTrue(r2["restart_permitted"])
            self.assertEqual(called, ["12c_run_overview"])


# ==============================================================================
# 14. TestF09CF09BRecoveryGateIntegration (5 methods)
# ==============================================================================


class TestF09CF09BRecoveryGateIntegration(_TmpCleanupMixin):
    """Verify F-09B 9-state recovery gate interpretation (Section 8)."""

    def test_01_clean_f09b_state_permits_ordinary_cleanup(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_gate_01")
        with oc.F06RunLock(self.outdir, "run_gate_01") as lk:
            req = oc.build_cleanup_request("run_gate_01", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
        self.assertEqual(res["status"], "COMPLETE")
        self.assertEqual(res["recovery_classification"], "clean")

    def test_02_staging_residual_matching_owner_and_generation_removes_only_authorized_staging_unit(self) -> None:
        with oc.F06RunLock(self.outdir, "run_gate_02") as lk:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_gate_02", lock_obj=lk)
            _populate_staged_stage(self.outdir, "run_gate_02", "02_megahit", prep["plan"])
            intent = op.load_publication_intent(str(self.outdir), "02_megahit", "run_gate_02")
            gen = intent["generation"]

            req = oc.build_cleanup_request(
                "run_gate_02",
                "execute",
                "stage-only",
                "02_megahit",
                expected_publication_generation=gen,
            )
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "COMPLETE", msg=res)
        self.assertEqual(res["recovery_classification"], "staging-residual")
        self.assertFalse((self.outdir / ".staging" / "run_gate_02" / "02_megahit").exists())
        self.assertTrue((self.outdir / ".staging").is_dir())

    def test_03_checkpointed_backup_residual_matching_owner_removes_verified_backup_after_verification(self) -> None:
        res_v1 = self._publish_stage_via_f09b("02_megahit", "run_gate_03", variant="v1", cleanup_staging=True)
        v1_fp = res_v1["intent"]["units"][0]["staged_fingerprint"]

        # Publish v2 and leave a verified residual backup in checkpointed state
        self._publish_stage_via_f09b("02_megahit", "run_gate_03", variant="v2", cleanup_staging=False)
        intent = op.load_publication_intent(str(self.outdir), "02_megahit", "run_gate_03")
        intent["units"][0]["had_previous_final"] = True
        intent["units"][0]["previous_fingerprint"] = v1_fp
        op.persist_publication_intent(str(self.outdir), intent)
        bkp_file = self.outdir / ".staging" / "run_gate_03" / "02_megahit" / ".backup" / "02_megahit_final_contigs"
        bkp_file.parent.mkdir(parents=True, exist_ok=True)
        bkp_file.write_text(">ctg_v1_1\n" + ("ACGT" * 20) + "\n", encoding="utf-8")

        insp = op.inspect_stage_recovery(str(self.outdir), "02_megahit", run_id="run_gate_03")
        self.assertEqual(insp["classification"], "checkpointed-backup-residual")
        self.assertTrue(insp["automatic_recovery_allowed"])

        with oc.F06RunLock(self.outdir, "run_gate_03") as lk:
            req = oc.build_cleanup_request("run_gate_03", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "COMPLETE", msg=res)
        self.assertFalse(bkp_file.exists())
        self.assertFalse((self.outdir / "02_assembly" / "final.contigs.fa").exists())

    def test_04_ambiguous_f09b_states_return_recovery_required_with_zero_deletions(self) -> None:
        """Mandatory Integration Case 8: Ambiguous F-09B state -> RECOVERY_REQUIRED."""
        ambiguous_cases = [
            "backup-only",
            "published-unverified",
            "verified-no-config",
            "config-no-done",
            "recovery-required",
        ]
        for amb_state in ambiguous_cases:
            with self.subTest(f09b_state=amb_state):
                sub_out = self.tmp_root / f"amb_{amb_state}"
                sub_out.mkdir()
                rid = "run_amb_04"
                self._publish_stage_via_f09b("02_megahit", rid, outdir=sub_out, cleanup_staging=False)
                intent = op.load_publication_intent(str(sub_out), "02_megahit", rid)
                bkp = sub_out / ".staging" / rid / "02_megahit" / ".backup" / "02_megahit_final_contigs"

                if amb_state == "backup-only":
                    bkp.parent.mkdir(parents=True, exist_ok=True)
                    bkp.write_text(">bkp\nACGT\n", encoding="utf-8")
                    (sub_out / "02_assembly" / "final.contigs.fa").unlink()
                    intent["state"] = "publishing"
                    op.persist_publication_intent(str(sub_out), intent)
                elif amb_state == "published-unverified":
                    (sub_out / ".checkpoints" / "02_megahit.done").unlink()
                    (sub_out / ".checkpoints" / "02_megahit.config").unlink()
                    intent["state"] = "published"
                    op.persist_publication_intent(str(sub_out), intent)
                elif amb_state == "verified-no-config":
                    (sub_out / ".checkpoints" / "02_megahit.done").unlink()
                    (sub_out / ".checkpoints" / "02_megahit.config").unlink()
                    intent["state"] = "verified"
                    op.persist_publication_intent(str(sub_out), intent)
                elif amb_state == "config-no-done":
                    (sub_out / ".checkpoints" / "02_megahit.done").unlink()
                    intent["state"] = "checkpoint-configured"
                    op.persist_publication_intent(str(sub_out), intent)
                elif amb_state == "recovery-required":
                    bkp.parent.mkdir(parents=True, exist_ok=True)
                    bkp.write_text(">ambiguous_backup\nACGT\n", encoding="utf-8")
                    intent["state"] = "recovery-required"
                    op.persist_publication_intent(str(sub_out), intent)

                snap_before = _snapshot_tree(sub_out / "02_assembly")
                with oc.F06RunLock(sub_out, rid) as lk:
                    req = oc.build_cleanup_request(rid, "execute", "stage-only", "02_megahit")
                    res = oc.execute_cleanup(str(sub_out), req, lock_obj=lk)

                self.assertEqual(res["status"], "RECOVERY_REQUIRED", msg=res)
                self.assertEqual(res["operations_applied"], [])
                self.assertEqual(_snapshot_tree(sub_out / "02_assembly"), snap_before)
                if bkp.exists():
                    self.assertTrue(bkp.is_file(), "Ambiguous backup must never be deleted")

    def test_05_invalid_f09b_state_raises_internal_error_exit_3_with_empty_stdout(self) -> None:
        # .done without .config is an F-09B invalid-state -> must exit 3 with empty stdout
        ckpt_dir = self.outdir / ".checkpoints"
        ckpt_dir.mkdir(parents=True, exist_ok=True)
        (ckpt_dir / "02_megahit.done").write_text("orphan_done\n", encoding="utf-8")

        proc = _run_py_cli(
            str(OUTPUT_CLEANUP_SCRIPT),
            "plan",
            "--outdir",
            str(self.outdir),
            "--stage",
            "02_megahit",
            "--run-id",
            "run_inv_05",
        )
        self.assertEqual(proc.returncode, 3, msg=proc.stderr)
        self.assertEqual(proc.stdout, "")


# ==============================================================================
# 15. TestF09CForeignRunProtection (4 methods)
# ==============================================================================


class TestF09CForeignRunProtection(_TmpCleanupMixin):
    """Verify foreign-run staging, backup, evidence, and lock isolation (Sections 4, 5, 8, 9)."""

    def test_01_foreign_run_staging_and_backups_are_never_deleted(self) -> None:
        """Mandatory Integration Case 9 (Part A): Foreign staging/backup preserved."""
        self._publish_stage_via_f09b("02_megahit", "run_owner_a", cleanup_staging=True)
        # Seed a foreign run's staging directory for a different stage and checkpointed record for 02_megahit
        foreign_stg = self.outdir / ".staging" / "run_foreign_b" / "03_kraken2" / "03_kraken2_root_dir"
        foreign_stg.mkdir(parents=True, exist_ok=True)
        (foreign_stg / "foreign_staged.txt").write_text("foreign\n", encoding="utf-8")

        foreign_bkp = self.outdir / ".staging" / "run_foreign_b" / "03_kraken2" / ".backup" / "u1"
        foreign_bkp.mkdir(parents=True, exist_ok=True)
        (foreign_bkp / "foreign_backup.txt").write_text("foreign_bkp\n", encoding="utf-8")
        foreign_snap = _snapshot_tree(self.outdir / ".staging" / "run_foreign_b")

        with oc.F06RunLock(self.outdir, "run_owner_a") as lk:
            req = oc.build_cleanup_request("run_owner_a", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "COMPLETE", msg=res)
        self.assertEqual(_snapshot_tree(self.outdir / ".staging" / "run_foreign_b"), foreign_snap)

    def test_02_foreign_run_cleanup_evidence_is_preserved_untouched(self) -> None:
        """Mandatory Integration Case 9 (Part B): Foreign cleanup evidence preserved."""
        self._publish_stage_via_f09b("02_megahit", "run_owner_a")
        foreign_ev = self.outdir / ".cleanup" / "run_foreign_b" / "cln_foreign_01"
        foreign_ev.mkdir(parents=True, exist_ok=True)
        (foreign_ev / "cleanup-intent.json").write_text('{"run_id": "run_foreign_b"}\n', encoding="utf-8")
        (foreign_ev / "cleanup-result.json").write_text('{"status": "COMPLETE"}\n', encoding="utf-8")
        foreign_ev_snap = _snapshot_tree(self.outdir / ".cleanup" / "run_foreign_b")

        with oc.F06RunLock(self.outdir, "run_owner_a") as lk:
            req = oc.build_cleanup_request("run_owner_a", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)

        self.assertEqual(res["status"], "COMPLETE", msg=res)
        self.assertEqual(_snapshot_tree(self.outdir / ".cleanup" / "run_foreign_b"), foreign_ev_snap)

    def test_03_foreign_run_lock_contention_blocks_cleanup_with_zero_writes(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_holder")
        with oc.F06RunLock(self.outdir, "run_holder"):
            req = oc.build_cleanup_request("run_contender", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, acquire_lock_if_needed=True)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertFalse(res["writes_performed"])
        self.assertFalse((self.outdir / ".cleanup" / "run_contender").exists())
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())

    def test_04_foreign_run_id_mismatch_against_held_lock_rejected_at_all_six_revalidation_points(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_lock_owner")
        with oc.F06RunLock(self.outdir, "run_lock_owner") as lk_owner:
            # Passing lk_owner (which belongs to run_lock_owner) for a request with run_imposter
            req = oc.build_cleanup_request("run_imposter", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk_owner)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())


# ==============================================================================
# 16. TestF09CConcurrencyAndTOCTOU (5 methods)
# ==============================================================================


class TestF09CConcurrencyAndTOCTOU(_TmpCleanupMixin):
    """Verify concurrent cleanup owners, publication overlap, and TOCTOU defenses (Sections 9, 12, 17)."""

    def test_01_concurrent_cleanup_owners_only_lock_holder_succeeds(self) -> None:
        """Mandatory Integration Case 16: Concurrent cleanup owners."""
        self._publish_stage_via_f09b("02_megahit", "run_owner_1")

        with oc.F06RunLock(self.outdir, "run_owner_1") as lk_1:
            # While run_owner_1 holds the exclusive F-06 lock, launch a separate process for run_owner_2
            contender_proc = _run_py_cli(
                str(OUTPUT_CLEANUP_SCRIPT),
                "execute",
                "--outdir",
                str(self.outdir),
                "--stage",
                "02_megahit",
                "--run-id",
                "run_owner_2",
                "--acquire-lock",
            )
            self.assertEqual(contender_proc.returncode, 1, msg=contender_proc.stderr)
            contender_doc = json.loads(contender_proc.stdout)
            self.assertEqual(contender_doc["status"], "BLOCKED")
            self.assertEqual(contender_doc["operations_applied"], [])

            # Now run_owner_1 executes cleanup and succeeds
            req_1 = oc.build_cleanup_request("run_owner_1", "execute", "stage-only", "02_megahit")
            res_1 = oc.execute_cleanup(str(self.outdir), req_1, lock_obj=lk_1)
            self.assertEqual(res_1["status"], "COMPLETE", msg=res_1)

    def test_02_publication_overlapping_cleanup_serialized_by_f06_lock(self) -> None:
        """Mandatory Integration Case 17: Publication overlapping cleanup."""
        self._publish_stage_via_f09b("02_megahit", "run_pub_active")

        # While publication holds the F-06 lock, overlapping cleanup must be BLOCKED
        with op.F06RunLock(self.outdir, "run_pub_active") as pub_lk:
            op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_pub_active", lock_obj=pub_lk)
            cln_proc = _run_py_cli(
                str(OUTPUT_CLEANUP_SCRIPT),
                "execute",
                "--outdir",
                str(self.outdir),
                "--stage",
                "02_megahit",
                "--run-id",
                "run_overlapping_cln",
                "--acquire-lock",
            )
            self.assertEqual(cln_proc.returncode, 1)
            cln_doc = json.loads(cln_proc.stdout)
            self.assertEqual(cln_doc["status"], "BLOCKED")
            self.assertEqual(cln_doc["operations_applied"], [])

        # Conversely, while cleanup holds the F-06 lock, overlapping publication must fail on F-06 lock contention
        with oc.F06RunLock(self.outdir, "run_cln_holder"):
            pub_proc = _run_py_cli(
                str(OUTPUT_PUB_SCRIPT),
                "prepare",
                "--outdir",
                str(self.outdir),
                "--stage",
                "02_megahit",
                "--run-id",
                "run_overlapping_pub",
            )
            self.assertNotEqual(pub_proc.returncode, 0)

    def test_03_toctou_file_replaced_by_external_symlink_before_unlink_fails_closed(self) -> None:
        outside = self.tmp_root / "toctou_external_target.fa"
        outside.write_text(">external_safe\nACGT\n", encoding="utf-8")
        self._publish_stage_via_f09b("02_megahit", "run_toctou_03")
        contigs = self.outdir / "02_assembly" / "final.contigs.fa"

        def _swap_to_symlink(step: str, _entry: Dict[str, Any]) -> None:
            if step == "before-path:02_assembly/final.contigs.fa":
                contigs.unlink()
                contigs.symlink_to(outside)

        hooks = oc.CleanupHooks(before_step_hook=_swap_to_symlink)
        with oc.F06RunLock(self.outdir, "run_toctou_03") as lk:
            req = oc.build_cleanup_request("run_toctou_03", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)

        self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
        self.assertTrue(outside.is_file(), "External symlink target must never be unlinked")
        self.assertTrue(contigs.is_symlink(), "TOCTOU substituted symlink must not be unlinked as regular file")

    def test_04_toctou_parent_replaced_by_symlink_during_phase2_fails_closed(self) -> None:
        outside_dir = self.tmp_root / "outside_dir"
        outside_dir.mkdir()
        (outside_dir / "final.contigs.fa").write_text(">outside\nACGT\n", encoding="utf-8")

        self._publish_stage_via_f09b("02_megahit", "run_toctou_04")
        asm_dir = self.outdir / "02_assembly"

        def _swap_parent_to_symlink(step: str, _entry: Dict[str, Any]) -> None:
            if step == "after-done-remove:02_megahit":
                shutil.rmtree(asm_dir)
                asm_dir.symlink_to(outside_dir)

        hooks = oc.CleanupHooks(after_step_hook=_swap_parent_to_symlink)
        with oc.F06RunLock(self.outdir, "run_toctou_04") as lk:
            req = oc.build_cleanup_request("run_toctou_04", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)

        self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
        self.assertTrue((outside_dir / "final.contigs.fa").is_file())

    def test_05_lock_inode_replacement_or_fd_close_mid_phase2_halts_with_failed_partial(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_toctou_05")
        lock_file = self.outdir / ".metanexus-run.lock"

        def _replace_lock_inode(step: str, _entry: Dict[str, Any]) -> None:
            if step == "after-done-remove:02_megahit":
                lock_file.unlink()
                lock_file.write_text("run_id=run_toctou_05\npid=999999\n", encoding="utf-8")

        hooks = oc.CleanupHooks(after_step_hook=_replace_lock_inode)
        with oc.F06RunLock(self.outdir, "run_toctou_05") as lk:
            req = oc.build_cleanup_request("run_toctou_05", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk, hooks=hooks)

        self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
        self.assertEqual(len(res["operations_applied"]), 1)
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())


# ==============================================================================
# 17. TestF09CPlanAndDryRunZeroWrite (4 methods)
# ==============================================================================


class TestF09CPlanAndDryRunZeroWrite(_TmpCleanupMixin):
    """Verify read-only plan and dry-run zero-write guarantees (Section 16)."""

    def test_01_plan_mode_reports_all_required_fields_and_performs_zero_writes(self) -> None:
        self._publish_stage_via_f09b("05a_vamb", "run_plan_01")
        snap_before = _snapshot_tree(self.outdir)

        req = oc.build_cleanup_request("run_plan_01", "plan", "stage-and-descendants", "05a_vamb")
        doc = oc.plan_cleanup(str(self.outdir), req, template_values=_all_template_values())

        for required_key in (
            "execution_mode",
            "cleanup_mode",
            "requested_stage",
            "affected_stages",
            "executable_operations",
            "preserved_products",
            "protected_roots",
            "recovery_classification",
            "ownership_requirement",
            "manifest_sha256",
            "writes_performed",
        ):
            with self.subTest(field=required_key):
                self.assertIn(required_key, doc)

        self.assertEqual(doc["execution_mode"], "plan")
        self.assertEqual(doc["cleanup_mode"], "stage-and-descendants")
        self.assertEqual(doc["requested_stage"], "05a_vamb")
        self.assertFalse(doc["writes_performed"])
        self.assertFalse((self.outdir / ".cleanup").exists())
        self.assertEqual(_snapshot_tree(self.outdir), snap_before)

    def test_02_plan_mode_on_nonexistent_outdir_creates_nothing(self) -> None:
        missing_out = self.tmp_root / "never_created_parent" / "outdir"
        self.assertFalse(missing_out.parent.exists())

        req = oc.build_cleanup_request("run_plan_02", "plan", "stage-only", "02_megahit")
        doc = oc.plan_cleanup(str(missing_out), req)
        self.assertFalse(doc["writes_performed"])
        self.assertFalse(missing_out.exists())
        self.assertFalse(missing_out.parent.exists())

    def test_03_plan_mode_inspects_existing_lock_readonly_without_modifying_metadata_or_mtime(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_plan_03")
        lock_path = self.outdir / ".metanexus-run.lock"
        self.assertTrue(lock_path.is_file())
        lock_bytes_before = lock_path.read_bytes()
        lock_st_before = lock_path.lstat()

        proc = _run_py_cli(
            str(OUTPUT_CLEANUP_SCRIPT),
            "plan",
            "--outdir",
            str(self.outdir),
            "--stage",
            "02_megahit",
            "--run-id",
            "run_plan_03",
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        lock_st_after = lock_path.lstat()
        self.assertEqual(lock_path.read_bytes(), lock_bytes_before)
        self.assertEqual(lock_st_after.st_ino, lock_st_before.st_ino)
        self.assertEqual(lock_st_after.st_mtime_ns, lock_st_before.st_mtime_ns)

    def test_04_bash_pipeline_plan_and_dry_run_with_restart_from_perform_zero_writes(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "fx_plan_dry")
        r1 = fx.run_cli(fx.base_exec_args())
        self.assertEqual(r1.returncode, 0, msg=r1.stderr)
        snap_before = _snapshot_tree(fx.outdir)

        with self.subTest("plan-mode-with-restart-from"):
            p_plan = fx.run_cli(fx.base_exec_args() + ["--restart-from", "fastp", "--plan", "--plan-format", "json"])
            self.assertEqual(p_plan.returncode, 0, msg=p_plan.stderr)
            self.assertEqual(_snapshot_tree(fx.outdir), snap_before)

        with self.subTest("dry-run-mode-with-restart-from"):
            p_dry = fx.run_cli(fx.base_exec_args() + ["--restart-from", "fastp", "--dry-run"])
            self.assertEqual(p_dry.returncode, 0, msg=p_dry.stderr)
            self.assertEqual(_snapshot_tree(fx.outdir), snap_before)
            self.assertFalse((fx.outdir / ".cleanup").exists())


# ==============================================================================
# 18. TestF09CCrashConsistency (5 methods)
# ==============================================================================


class TestF09CCrashConsistency(_TmpCleanupMixin):
    """Verify crash consistency at every phase boundary and end-to-end Bash restart (Section 13, 15, 17)."""

    def test_01_crash_after_cleanup_intent_leaves_products_and_checkpoints_intact_and_recovers_on_retry(self) -> None:
        """Mandatory Integration Case 12: Crash after cleanup intent."""
        self._publish_stage_via_f09b("02_megahit", "run_crash_12")

        def _crash_after_intent(step: str, _ctx: Dict[str, Any]) -> None:
            if step == "after-intent-persistence":
                raise SimulatedHardCrash("SIGKILL right after cleanup intent persistence")

        with oc.F06RunLock(self.outdir, "run_crash_12") as lk:
            req = oc.build_cleanup_request("run_crash_12", "execute", "stage-only", "02_megahit")
            with self.assertRaises(SimulatedHardCrash):
                oc.execute_cleanup(
                    str(self.outdir),
                    req,
                    cleanup_id="cln_crashed_12",
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(after_step_hook=_crash_after_intent),
                )

            # Verify intent & manifest exist, result does not, and zero files were deleted
            ev_dir = self.outdir / ".cleanup" / "run_crash_12" / "cln_crashed_12"
            self.assertTrue((ev_dir / "cleanup-intent.json").is_file())
            self.assertTrue((ev_dir / "cleanup-manifest.json").is_file())
            self.assertFalse((ev_dir / "cleanup-result.json").exists())
            self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())
            self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.config").is_file())
            self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())

            # Retry completes cleanly and preserves crashed evidence
            res_retry = oc.execute_cleanup(
                str(self.outdir), req, cleanup_id="cln_retry_12", lock_obj=lk
            )
            self.assertEqual(res_retry["status"], "COMPLETE", msg=res_retry)
            self.assertTrue((ev_dir / "cleanup-intent.json").is_file())

    def test_02_crash_after_done_removal_prevents_false_reuse_and_recovers_state_aware_on_retry(self) -> None:
        """Mandatory Integration Case 13: Crash after .done removal."""
        self._publish_stage_via_f09b("02_megahit", "run_crash_13")

        def _crash_after_done(step: str, _ctx: Dict[str, Any]) -> None:
            if step == "after-done-remove:02_megahit":
                raise SimulatedHardCrash("SIGKILL right after .done removal")

        with oc.F06RunLock(self.outdir, "run_crash_13") as lk:
            req = oc.build_cleanup_request("run_crash_13", "execute", "stage-only", "02_megahit")
            with self.assertRaises(SimulatedHardCrash):
                oc.execute_cleanup(
                    str(self.outdir),
                    req,
                    cleanup_id="cln_crashed_13",
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(after_step_hook=_crash_after_done),
                )

            # .done is absent (so stage cannot be reused), products and .config still present
            self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())
            self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.config").is_file())
            self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())
            insp = op.inspect_stage_recovery(str(self.outdir), "02_megahit", run_id="run_crash_13")
            self.assertEqual(insp["classification"], "config-no-done")

            # State-aware retry by same owner recognizes its own interrupted cleanup and completes
            res_retry = oc.execute_cleanup(
                str(self.outdir), req, cleanup_id="cln_retry_13", lock_obj=lk
            )
            self.assertEqual(res_retry["status"], "COMPLETE", msg=res_retry)
            self.assertFalse((self.outdir / "02_assembly" / "final.contigs.fa").exists())
            self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.config").exists())

    def test_03_crash_after_first_product_removal_preserves_config_and_recovers_state_aware_on_retry(self) -> None:
        """Mandatory Integration Case 14: Crash after first product removal."""
        self._publish_stage_via_f09b("03_kraken2", "run_crash_14")
        crashed_once = False

        def _crash_after_first_prod(step: str, _ctx: Dict[str, Any]) -> None:
            nonlocal crashed_once
            if step == "after-product-remove" and not crashed_once:
                crashed_once = True
                raise SimulatedHardCrash("SIGKILL right after first product unlink")

        with oc.F06RunLock(self.outdir, "run_crash_14") as lk:
            req = oc.build_cleanup_request("run_crash_14", "execute", "stage-only", "03_kraken2")
            with self.assertRaises(SimulatedHardCrash):
                oc.execute_cleanup(
                    str(self.outdir),
                    req,
                    cleanup_id="cln_crashed_14",
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(after_step_hook=_crash_after_first_prod),
                )

            self.assertFalse((self.outdir / ".checkpoints" / "03_kraken2.done").exists())
            self.assertTrue((self.outdir / ".checkpoints" / "03_kraken2.config").is_file())
            self.assertTrue((self.outdir / "03_kraken2").is_dir())

            # State-aware retry completes remaining deletions
            res_retry = oc.execute_cleanup(
                str(self.outdir), req, cleanup_id="cln_retry_14", lock_obj=lk
            )
            self.assertEqual(res_retry["status"], "COMPLETE", msg=res_retry)
            self.assertFalse((self.outdir / "03_kraken2").exists())
            self.assertFalse((self.outdir / ".checkpoints" / "03_kraken2.config").exists())

    def test_04_crash_before_restart_execution_recovers_idempotently_on_retry(self) -> None:
        """Mandatory Integration Case 15: Crash before restart."""
        self._publish_stage_via_f09b("12c_run_overview", "run_crash_15")

        def _crash_before_restart(step: str, _ctx: Dict[str, Any]) -> None:
            if step == "before-restart-execution":
                raise SimulatedHardCrash("SIGKILL after COMPLETE before stage execution starts")

        with oc.F06RunLock(self.outdir, "run_crash_15") as lk:
            with self.assertRaises(SimulatedHardCrash):
                oc.restart_from_stage(
                    str(self.outdir),
                    "12c_run_overview",
                    "run_crash_15",
                    cleanup_id="cln_crashed_15",
                    lock_obj=lk,
                    execute_stage_fn=lambda _s, _a: self.fail("Must crash before stage callback"),
                    hooks=oc.CleanupHooks(before_step_hook=_crash_before_restart),
                )

            # Cleanup already reached COMPLETE on disk
            res_file = self.outdir / ".cleanup" / "run_crash_15" / "cln_crashed_15" / "cleanup-result.json"
            self.assertTrue(res_file.is_file())
            self.assertEqual(json.loads(res_file.read_text(encoding="utf-8"))["status"], "COMPLETE")

            # Retrying restart_from_stage succeeds idempotently and runs the stage callback
            restarted = []
            res_retry = oc.restart_from_stage(
                str(self.outdir),
                "12c_run_overview",
                "run_crash_15",
                cleanup_id="cln_retry_15",
                lock_obj=lk,
                execute_stage_fn=lambda s, _a: restarted.append(s),
            )
            self.assertEqual(res_retry["status"], "COMPLETE")
            self.assertTrue(res_retry["cleanup_result"]["idempotent"])
            self.assertEqual(restarted, ["12c_run_overview"])

    def test_05_bash_pipeline_restart_from_end_to_end_cleans_closure_and_reruns_cleanly(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "fx_bash_restart")
        r1 = fx.run_cli(fx.base_exec_args())
        self.assertEqual(r1.returncode, 0, msg=r1.stderr)
        fx.clear_stub_log()

        # Restart from 02_megahit: 01_fastp and 03_kraken2 must be reused; 02_megahit cleaned via F-09C and re-executed
        r2 = fx.run_cli(fx.base_exec_args() + ["--restart-from", "megahit"])
        self.assertEqual(r2.returncode, 0, msg=f"STDOUT:\n{r2.stdout}\nSTDERR:\n{r2.stderr}")
        self.assertEqual(fx.stub_invocations(), ["megahit"])
        self.assertTrue((fx.outdir / ".cleanup").is_dir())
        cleanup_results = list((fx.outdir / ".cleanup").rglob("cleanup-result.json"))
        self.assertEqual(len(cleanup_results), 1)
        res_doc = json.loads(cleanup_results[0].read_text(encoding="utf-8"))
        self.assertEqual(res_doc["status"], "COMPLETE")
        self.assertEqual(res_doc["cleanup_mode"], "restart-preparation")
        self.assertEqual(res_doc["requested_stage"], "02_megahit")


# ==============================================================================
# 19. TestF09CSecurityAndUnicode (5 methods)
# ==============================================================================


class TestF09CSecurityAndUnicode(_TmpCleanupMixin):
    """Verify traversal/control-char rejection, Unicode/space handling, FD non-leakage, and exit-3 stdout (Section 5, 6, 9, 12, 16)."""

    def test_01_rejects_traversal_control_chars_nul_cr_lf_in_run_id_cleanup_id_and_paths(self) -> None:
        bad_tokens = [
            "../escape",
            "a/b",
            "a\\b",
            "bad\x00id",
            "bad\nid",
            "bad\rid",
            "bad\x1fid",
            "-leadingdash",
            ".leadingdot",
            ".",
            "..",
        ]
        for tok in bad_tokens:
            with self.subTest(bad_token=repr(tok)):
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    ep.validate_cleanup_id(tok, internal=False)
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    ep.validate_cleanup_id(tok, internal=True)

        bad_rel_paths = [
            "/abs/path",
            "../outside",
            "01_qc/../../outside",
            "01_qc/./file.txt",
            "01_qc//file.txt",
            "01_qc/file.txt/",
            "01_qc/bad\x00.txt",
            "01_qc/bad\n.txt",
            "01_qc/bad\r.txt",
        ]
        for rel in bad_rel_paths:
            with self.subTest(bad_rel_path=repr(rel)):
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    oc._validate_rel_path_strict(rel, internal=False)

    def test_02_safe_unicode_spaces_and_punctuation_handled_without_shell_evaluation(self) -> None:
        # Publish 08_checkm2 with a file containing spaces, Unicode, and shell metacharacters inside diamond_output/
        with op.F06RunLock(self.outdir, "run_uni_02") as lk:
            prep = op.prepare_stage_staging(str(self.outdir), "08_checkm2", "run_uni_02", lock_obj=lk)
            _populate_staged_stage(self.outdir, "run_uni_02", "08_checkm2", prep["plan"])
            u_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
            tricky_name = " hits_αβγ_space_(1)_$NOT_EXPANDED_;echo_safe.tsv"
            (u_dir / "diamond_output" / tricky_name).write_text("hit\t1\n", encoding="utf-8")
            op.publish_stage(
                str(self.outdir),
                "08_checkm2",
                "run_uni_02",
                _sample_config_content("08_checkm2"),
                done_content="done\n",
                lock_obj=lk,
                cleanup_completed_staging=True,
            )

            tricky_final = self.outdir / "08_checkm2" / "diamond_output" / tricky_name
            self.assertTrue(tricky_final.is_file())

            req = oc.build_cleanup_request("run_uni_02", "execute", "stage-only", "08_checkm2")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
            self.assertEqual(res["status"], "COMPLETE", msg=res)
            self.assertFalse(tricky_final.exists())
            self.assertFalse((self.outdir / "08_checkm2").exists())

    def test_03_static_audit_confirms_no_rm_rf_shutil_rmtree_or_glob_in_output_cleanup(self) -> None:
        src = OUTPUT_CLEANUP_SCRIPT.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(OUTPUT_CLEANUP_SCRIPT))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    self.assertNotIn(alias.name, {"glob", "shutil", "subprocess"})
            elif isinstance(node, ast.ImportFrom):
                self.assertNotIn(node.module, {"glob", "shutil", "subprocess"})

    def test_04_lock_fd_is_not_leaked_and_remains_valid_throughout_cleanup(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_fd_04")
        with oc.F06RunLock(self.outdir, "run_fd_04") as lk:
            self.assertIsNotNone(lk.fd)
            fd_num = int(lk.fd)
            st_before = os.fstat(fd_num)
            req = oc.build_cleanup_request("run_fd_04", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
            self.assertEqual(res["status"], "COMPLETE")
            # Lock FD must still be open and have the exact same inode during and immediately after execute_cleanup
            st_after = os.fstat(fd_num)
            self.assertEqual((st_before.st_dev, st_before.st_ino), (st_after.st_dev, st_after.st_ino))

    def test_05_cli_exit_code_3_guarantees_empty_stdout(self) -> None:
        # Symlinked OUTDIR causes an internal invariant error (exit 3) and must emit zero bytes on stdout
        real_dir = self.tmp_root / "real_out"
        real_dir.mkdir()
        sym_out = self.tmp_root / "sym_out"
        sym_out.symlink_to(real_dir)

        for subcmd in ("plan", "execute", "restart"):
            with self.subTest(subcommand=subcmd):
                args = [
                    str(OUTPUT_CLEANUP_SCRIPT),
                    subcmd,
                    "--outdir",
                    str(sym_out),
                    "--stage",
                    "02_megahit",
                    "--run-id",
                    "run_ic3",
                ]
                proc = _run_py_cli(*args)
                self.assertEqual(proc.returncode, 3, msg=proc.stderr)
                self.assertEqual(proc.stdout, "")


# ==============================================================================
# 20. TestF09CRepositoryPreservation (5 methods)
# ==============================================================================


class TestF09CRepositoryPreservation(_TmpCleanupMixin):
    """Verify MetaNexus 0.3.2 development identity, zero bytecode leaks, Makefile, and README (Sections 1, 18, 20)."""

    def test_01_pipeline_identity_remains_metanexus_0_3_2_development_everywhere(self) -> None:
        for mod_name, mod in [("execution_plan", ep), ("output_publication", op), ("output_cleanup", oc)]:
            with self.subTest(module=mod_name):
                self.assertEqual(mod.PIPELINE_NAME, "MetaNexus")
                self.assertEqual(mod.PIPELINE_VERSION, "0.3.2")
                self.assertEqual(mod.PIPELINE_RELEASE_STATUS, "development")

        sh_text = SCRIPT_PATH.read_text(encoding="utf-8")
        self.assertIn('PIPELINE_NAME="MetaNexus"', sh_text)
        self.assertIn('PIPELINE_VERSION="0.3.2"', sh_text)
        self.assertIn('PIPELINE_RELEASE_STATUS="development"', sh_text)

    def test_02_no_repository_subprocess_launches_python_without_bytecode_protection(self) -> None:
        sh_text = SCRIPT_PATH.read_text(encoding="utf-8")
        for line_no, raw_line in enumerate(sh_text.splitlines(), 1):
            stripped = raw_line.strip()
            if stripped.startswith("#") or "python3" not in stripped:
                continue
            if "${OUTPUT_CLEANUP_SCRIPT}" in stripped:
                self.assertIn("python3 -B", stripped, f"Line {line_no} missing -B: {stripped}")

        tree = ast.parse(Path(__file__).read_text(encoding="utf-8"), filename=__file__)
        for node in ast.walk(tree):
            if (
                isinstance(node, ast.List)
                and node.elts
                and isinstance(node.elts[0], ast.Attribute)
                and node.elts[0].attr == "executable"
            ):
                self.assertGreaterEqual(len(node.elts), 2)
                second = node.elts[1]
                self.assertTrue(isinstance(second, ast.Constant) and second.value == "-B")
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and isinstance(node.func.value, ast.Name)
                and node.func.value.id == "subprocess"
                and node.func.attr in {"run", "Popen", "check_call", "check_output"}
            ):
                kw_names = {kw.arg for kw in node.keywords if kw.arg is not None}
                self.assertIn("env", kw_names, f"Line {node.lineno} subprocess.{node.func.attr} missing explicit env=")

    def test_03_no_new_bytecode_or_repo_mutations_during_f09c_test_execution(self) -> None:
        def _repo_bytecode_set() -> Set[str]:
            found: Set[str] = set()
            for root, dirnames, filenames in os.walk(str(REPO_ROOT), followlinks=False):
                dirnames[:] = [d for d in dirnames if d != ".git"]
                for fn in filenames:
                    if fn.endswith((".pyc", ".pyo")):
                        found.add(os.path.relpath(os.path.join(root, fn), str(REPO_ROOT)))
            return found

        before = _repo_bytecode_set()
        self._publish_stage_via_f09b("02_megahit", "run_bc_03")
        p1 = _run_py_cli(
            str(OUTPUT_CLEANUP_SCRIPT),
            "plan",
            "--outdir",
            str(self.outdir),
            "--stage",
            "02_megahit",
            "--run-id",
            "run_bc_03",
        )
        self.assertEqual(p1.returncode, 0, msg=p1.stderr)
        p2 = _run_py_cli(
            str(OUTPUT_CLEANUP_SCRIPT),
            "execute",
            "--outdir",
            str(self.outdir),
            "--stage",
            "02_megahit",
            "--run-id",
            "run_bc_03",
            "--acquire-lock",
        )
        self.assertEqual(p2.returncode, 0, msg=p2.stderr)
        after = _repo_bytecode_set()
        self.assertEqual(after - before, set(), f"New bytecode files created: {after - before}")

    def test_04_makefile_has_test_f09c_and_not_final_test_f09(self) -> None:
        makefile_text = (REPO_ROOT / "Makefile").read_text(encoding="utf-8")
        self.assertIn(".PHONY: test-f09c", makefile_text)
        self.assertIn("test-f09c:", makefile_text)
        self.assertIn("tests.test_f09_cleanup_restart", makefile_text)
        for line in makefile_text.splitlines():
            stripped = line.strip()
            self.assertFalse(
                stripped.startswith("test-f09:"),
                f"Makefile must not add final test-f09 target yet: {line!r}",
            )

    def test_05_readme_documents_all_required_f09c_contracts_and_f09d_boundary(self) -> None:
        readme_text = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
        required_phrases = (
            "F-09C",
            "output_cleanup.py",
            ".cleanup",
            "cleanup-intent.json",
            "cleanup-manifest.json",
            "cleanup-result.json",
            "manifest_sha256",
            "stage-only",
            "stage-and-descendants",
            "restart-preparation",
            "FAILED_PARTIAL",
            "RECOVERY_REQUIRED",
            "test-f09c",
            "F-09D",
        )
        for phrase in required_phrases:
            with self.subTest(phrase=phrase):
                self.assertIn(phrase, readme_text)


# ==============================================================================
# 21. TestF09CR1DirFdContainment (5 methods)
# ==============================================================================


class TestF09CR1DirFdContainment(_TmpCleanupMixin):
    """F-09C-R1 H-01 / Section 2: Descriptor-anchored deletion and parent-to-symlink race protection."""

    def test_01_mandatory_adversarial_parent_to_symlink_race_before_unlink_preserves_external_target(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_dfd_01")
        ext_dir = self.tmp_root / "external_target_01"
        ext_dir.mkdir(parents=True, exist_ok=True)
        ext_contigs = ext_dir / "final.contigs.fa"
        ext_contigs.write_text(">external_untouched_contig\nACGTACGT\n", encoding="utf-8")
        ext_other = ext_dir / "external_extra.txt"
        ext_other.write_text("do not touch\n", encoding="utf-8")
        ext_snap_before = _snapshot_tree(ext_dir)

        plan_doc = oc.plan_cleanup(
            str(self.outdir),
            oc.build_cleanup_request("run_r1_dfd_01", "plan", "stage-only", "02_megahit"),
        )
        done_op_id = plan_doc["executable_operations"][0]["operation_id"]

        def _swap_assembly_to_symlink(step: str, _entry: Dict[str, Any]) -> None:
            if step == "before-path:02_assembly/final.contigs.fa":
                os.rename(self.outdir / "02_assembly", self.outdir / "02_assembly.bak")
                os.symlink(str(ext_dir), self.outdir / "02_assembly")

        with oc.F06RunLock(self.outdir, "run_r1_dfd_01") as lk:
            req = oc.build_cleanup_request("run_r1_dfd_01", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(
                str(self.outdir),
                req,
                cleanup_id="cln_dfd_01",
                lock_obj=lk,
                hooks=oc.CleanupHooks(before_step_hook=_swap_assembly_to_symlink),
            )

        with self.subTest("external-file-and-directory-survive"):
            self.assertTrue(ext_dir.is_dir())
            self.assertTrue(ext_contigs.is_file())
            self.assertEqual(_snapshot_tree(ext_dir), ext_snap_before)
        with self.subTest("renamed-in-tree-backup-survives"):
            self.assertTrue((self.outdir / "02_assembly.bak" / "final.contigs.fa").is_file())
        with self.subTest("result-classification-and-exact-operations-applied"):
            self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
            self.assertTrue(res["is_partial"])
            self.assertEqual(res["operations_applied"], [done_op_id])

    def test_02_parent_to_symlink_race_before_first_operation_returns_failed_zero_ops(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_dfd_02")
        ext_ckpt = self.tmp_root / "external_ckpts_02"
        ext_ckpt.mkdir(parents=True, exist_ok=True)
        (ext_ckpt / "02_megahit.done").write_text("ext_done\n", encoding="utf-8")
        ext_snap_before = _snapshot_tree(ext_ckpt)

        def _swap_checkpoints_before_first_op(step: str, _entry: Dict[str, Any]) -> None:
            if step == "before-path:.checkpoints/02_megahit.done":
                os.rename(self.outdir / ".checkpoints", self.outdir / ".checkpoints.bak")
                os.symlink(str(ext_ckpt), self.outdir / ".checkpoints")

        with oc.F06RunLock(self.outdir, "run_r1_dfd_02") as lk:
            req = oc.build_cleanup_request("run_r1_dfd_02", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(
                str(self.outdir),
                req,
                cleanup_id="cln_dfd_02",
                lock_obj=lk,
                hooks=oc.CleanupHooks(before_step_hook=_swap_checkpoints_before_first_op),
            )

        self.assertEqual(res["status"], "FAILED", msg=res)
        self.assertFalse(res["is_partial"])
        self.assertEqual(res["operations_applied"], [])
        self.assertEqual(_snapshot_tree(ext_ckpt), ext_snap_before)
        self.assertTrue((self.outdir / ".checkpoints.bak" / "02_megahit.done").is_file())

    def test_03_intermediate_parent_replacement_and_inode_drift_rejected_via_dirfd(self) -> None:
        for mode in ("replace-with-symlink", "replace-with-new-directory-inode"):
            with self.subTest(intermediate_race_mode=mode):
                sub_out = self.tmp_root / f"dfd_inter_{mode}"
                sub_out.mkdir(parents=True, exist_ok=True)
                rid = f"run_inter_{mode.replace('-', '_')}"
                self._publish_stage_via_f09b("01_fastp", rid, outdir=sub_out)
                ext_rep = self.tmp_root / f"ext_rep_{mode}"
                (ext_rep / "html").mkdir(parents=True, exist_ok=True)
                (ext_rep / "html" / "sample1.html").write_text("<html>external</html>\n", encoding="utf-8")
                ext_snap = _snapshot_tree(ext_rep)

                def _swap_intermediate(step: str, _entry: Dict[str, Any], m: str = mode, so: Path = sub_out, er: Path = ext_rep) -> None:
                    if step == "before-path:01_qc/reports/html/sample1.html":
                        os.rename(so / "01_qc" / "reports", so / "01_qc" / "reports.bak")
                        if m == "replace-with-symlink":
                            os.symlink(str(er), so / "01_qc" / "reports")
                        else:
                            (so / "01_qc" / "reports" / "html").mkdir(parents=True, exist_ok=True)
                            (so / "01_qc" / "reports" / "html" / "sample1.html").write_text(
                                (so / "01_qc" / "reports.bak" / "html" / "sample1.html").read_text(encoding="utf-8"),
                                encoding="utf-8",
                            )

                with oc.F06RunLock(sub_out, rid) as lk:
                    req = oc.build_cleanup_request(rid, "execute", "stage-only", "01_fastp")
                    res = oc.execute_cleanup(
                        str(sub_out),
                        req,
                        lock_obj=lk,
                        hooks=oc.CleanupHooks(before_step_hook=_swap_intermediate),
                    )
                self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
                self.assertEqual(_snapshot_tree(ext_rep), ext_snap)
                self.assertTrue((sub_out / "01_qc" / "reports.bak" / "html" / "sample1.html").is_file())
                if mode == "replace-with-new-directory-inode":
                    self.assertTrue((sub_out / "01_qc" / "reports" / "html" / "sample1.html").is_file())

    def test_04_rmdir_parent_and_target_symlink_and_nonempty_races_fail_closed(self) -> None:
        for rmdir_race in ("target-replaced-by-symlink", "unexpected-child-injected"):
            with self.subTest(rmdir_race=rmdir_race):
                sub_out = self.tmp_root / f"dfd_rmdir_{rmdir_race}"
                sub_out.mkdir(parents=True, exist_ok=True)
                rid = f"run_rmdir_{rmdir_race.replace('-', '_')}"
                self._publish_stage_via_f09b("02_megahit", rid, outdir=sub_out)
                ext_dir = self.tmp_root / f"ext_empty_dir_{rmdir_race}"
                ext_dir.mkdir(parents=True, exist_ok=True)

                def _race_before_rmdir(step: str, _entry: Dict[str, Any], rm: str = rmdir_race, so: Path = sub_out, ed: Path = ext_dir) -> None:
                    if step == "before-path:02_assembly":
                        if rm == "target-replaced-by-symlink":
                            os.rmdir(so / "02_assembly")
                            os.symlink(str(ed), so / "02_assembly")
                        else:
                            (so / "02_assembly" / "late_child.txt").write_text("keep\n", encoding="utf-8")

                with oc.F06RunLock(sub_out, rid) as lk:
                    req = oc.build_cleanup_request(rid, "execute", "stage-only", "02_megahit")
                    res = oc.execute_cleanup(
                        str(sub_out),
                        req,
                        lock_obj=lk,
                        hooks=oc.CleanupHooks(before_step_hook=_race_before_rmdir),
                    )
                self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
                self.assertTrue(ext_dir.is_dir())
                self.assertEqual(len(res["operations_applied"]), 2)

    def test_05_all_destructive_operations_anchor_on_verified_dir_fd_and_close_fds(self) -> None:
        self._publish_stage_via_f09b("01_fastp", "run_r1_dfd_05")
        seen_calls: List[Tuple[str, str, int]] = []

        def _checked_unlink(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            self.assertIsInstance(dir_fd, int)
            self.assertFalse(os.path.isabs(leaf))
            self.assertNotIn("/", leaf)
            st_p = os.fstat(int(dir_fd))
            self.assertTrue(stat.S_ISDIR(st_p.st_mode))
            seen_calls.append(("unlink", leaf, int(dir_fd)))
            os.unlink(leaf, dir_fd=dir_fd)

        def _checked_rmdir(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            self.assertIsInstance(dir_fd, int)
            self.assertFalse(os.path.isabs(leaf))
            self.assertNotIn("/", leaf)
            st_p = os.fstat(int(dir_fd))
            self.assertTrue(stat.S_ISDIR(st_p.st_mode))
            seen_calls.append(("rmdir", leaf, int(dir_fd)))
            os.rmdir(leaf, dir_fd=dir_fd)

        fds_before = set(os.listdir("/proc/self/fd"))
        with oc.F06RunLock(self.outdir, "run_r1_dfd_05") as lk:
            req = oc.build_cleanup_request("run_r1_dfd_05", "execute", "stage-only", "01_fastp")
            res = oc.execute_cleanup(
                str(self.outdir),
                req,
                lock_obj=lk,
                hooks=oc.CleanupHooks(unlink_fn=_checked_unlink, rmdir_fn=_checked_rmdir),
            )
        fds_after = set(os.listdir("/proc/self/fd"))
        self.assertEqual(res["status"], "COMPLETE")
        self.assertGreater(len(seen_calls), 5)
        self.assertEqual(fds_after, fds_before)


# ==============================================================================
# 22. TestF09CR1CleanupIdExclusivity (5 methods)
# ==============================================================================


class TestF09CR1CleanupIdExclusivity(_TmpCleanupMixin):
    """F-09C-R1 H-03 / Section 3: Exclusive cleanup_id directory creation and collision exit codes."""

    def test_01_explicit_user_cleanup_id_collision_exits_2_and_preserves_prior_evidence_byte_identical(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_cid_01")
        with oc.F06RunLock(self.outdir, "run_r1_cid_01") as lk:
            req = oc.build_cleanup_request("run_r1_cid_01", "execute", "stage-only", "02_megahit")
            r1 = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_explicit_dup", lock_obj=lk)
            self.assertEqual(r1["status"], "COMPLETE")

            ev_dir = self.outdir / ".cleanup" / "run_r1_cid_01" / "cln_explicit_dup"
            snap_before = _snapshot_tree(ev_dir)

            with self.subTest("python-api-raises-validation-error"):
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_explicit_dup", lock_obj=lk)
                self.assertEqual(_snapshot_tree(ev_dir), snap_before)

        with self.subTest("cli-explicit-collision-exits-2"):
            proc = _run_py_cli(
                str(OUTPUT_CLEANUP_SCRIPT),
                "execute",
                "--outdir",
                str(self.outdir),
                "--stage",
                "02_megahit",
                "--run-id",
                "run_r1_cid_01",
                "--cleanup-id",
                "cln_explicit_dup",
                "--acquire-lock",
            )
            self.assertEqual(proc.returncode, 2, msg=proc.stderr)
            self.assertEqual(_snapshot_tree(ev_dir), snap_before)

    def test_02_generated_cleanup_id_collision_exits_3_and_preserves_prior_evidence_byte_identical(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_cid_02")
        with oc.F06RunLock(self.outdir, "run_r1_cid_02") as lk:
            req = oc.build_cleanup_request("run_r1_cid_02", "execute", "stage-only", "02_megahit")
            r1 = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_gen_collision", lock_obj=lk)
            self.assertEqual(r1["status"], "COMPLETE")

            ev_dir = self.outdir / ".cleanup" / "run_r1_cid_02" / "cln_gen_collision"
            snap_before = _snapshot_tree(ev_dir)

            with mock.patch.object(oc, "generate_cleanup_id", return_value="cln_gen_collision"):
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    oc.execute_cleanup(str(self.outdir), req, cleanup_id=None, lock_obj=lk)
            self.assertEqual(_snapshot_tree(ev_dir), snap_before)

    def test_03_prior_failed_and_failed_partial_and_blocked_evidence_never_overwritten_on_collision(self) -> None:
        for state_name in ("BLOCKED", "FAILED", "FAILED_PARTIAL", "RECOVERY_REQUIRED"):
            with self.subTest(prior_terminal_state=state_name):
                sub_out = self.tmp_root / f"cid_pres_{state_name}"
                sub_out.mkdir(parents=True, exist_ok=True)
                rid = f"run_pres_{state_name.lower()}"
                cid = f"cln_pres_{state_name.lower()}"
                if state_name != "RECOVERY_REQUIRED":
                    self._publish_stage_via_f09b("02_megahit", rid, outdir=sub_out)
                else:
                    (sub_out / ".cleanup" / "run_foreign_amb").mkdir(parents=True, exist_ok=True)

                req = oc.build_cleanup_request(rid, "execute", "stage-only", "02_megahit")
                hooks = oc.CleanupHooks()
                if state_name == "BLOCKED":
                    req["expected_graph_fingerprint"] = "f" * 64
                elif state_name == "FAILED":
                    hooks = oc.CleanupHooks(
                        before_step_hook=lambda s, _c: (_ for _ in ()).throw(RuntimeError("p2-fail"))
                        if s == "before-phase-2"
                        else None
                    )
                elif state_name == "FAILED_PARTIAL":
                    hooks = oc.CleanupHooks(
                        after_step_hook=lambda s, _c: (_ for _ in ()).throw(RuntimeError("partial-fail"))
                        if s == "after-done"
                        else None
                    )

                with oc.F06RunLock(sub_out, rid) as lk:
                    r1 = oc.execute_cleanup(str(sub_out), req, cleanup_id=cid, lock_obj=lk, hooks=hooks)
                    self.assertEqual(r1["status"], state_name)
                    ev_dir = sub_out / ".cleanup" / rid / cid
                    snap_before = _snapshot_tree(ev_dir)
                    with self.assertRaises(ep.ExecutionPlanValidationError):
                        oc.execute_cleanup(str(sub_out), req, cleanup_id=cid, lock_obj=lk)
                    self.assertEqual(_snapshot_tree(ev_dir), snap_before)

    def test_04_atomic_evidence_files_forbid_in_place_manifest_or_result_overwrite(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_cid_04")
        with oc.F06RunLock(self.outdir, "run_r1_cid_04") as lk:
            req = oc.build_cleanup_request("run_r1_cid_04", "execute", "stage-only", "02_megahit")
            oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_imm_04", lock_obj=lk)

        for fname in ("cleanup-intent.json", "cleanup-manifest.json", "cleanup-result.json"):
            with self.subTest(immutable_file=fname):
                rel = f".cleanup/run_r1_cid_04/cln_imm_04/{fname}"
                abs_p = self.outdir / rel
                before_bytes = abs_p.read_bytes()
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    oc._atomic_persist_cleanup_json(
                        str(self.outdir.resolve()),
                        rel,
                        {"tampered": True},
                        allow_overwrite=False,
                        hooks=oc.CleanupHooks(),
                    )
                self.assertEqual(abs_p.read_bytes(), before_bytes)

    def test_05_distinct_cleanup_ids_under_same_run_coexist_with_byte_identical_history(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_cid_05")
        with oc.F06RunLock(self.outdir, "run_r1_cid_05") as lk:
            req = oc.build_cleanup_request("run_r1_cid_05", "execute", "stage-only", "02_megahit")
            r1 = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_seq_1", lock_obj=lk)
            self.assertEqual(r1["status"], "COMPLETE")
            s1 = _snapshot_tree(self.outdir / ".cleanup" / "run_r1_cid_05" / "cln_seq_1")

            r2 = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_seq_2", lock_obj=lk)
            self.assertEqual(r2["status"], "COMPLETE")
            self.assertTrue(r2["idempotent"])
            s2 = _snapshot_tree(self.outdir / ".cleanup" / "run_r1_cid_05" / "cln_seq_2")

            r3 = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_seq_3", lock_obj=lk)
            self.assertEqual(r3["status"], "COMPLETE")
            self.assertEqual(_snapshot_tree(self.outdir / ".cleanup" / "run_r1_cid_05" / "cln_seq_1"), s1)
            self.assertEqual(_snapshot_tree(self.outdir / ".cleanup" / "run_r1_cid_05" / "cln_seq_2"), s2)


# ==============================================================================
# 23. TestF09CR1OwnershipBinding (5 methods)
# ==============================================================================


class TestF09CR1OwnershipBinding(_TmpCleanupMixin):
    """F-09C-R1 H-05 & H-09 / Sections 3 & 4: Mandatory run_id + pid lock and evidence binding."""

    def test_01_f06_lock_requires_both_mandatory_run_id_and_pid(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_own_01")
        lock_path = self.outdir / ".metanexus-run.lock"
        with oc.F06RunLock(self.outdir, "run_r1_own_01") as lk:
            valid_payload = lock_path.read_text(encoding="utf-8")
            bad_payloads = [
                ("empty-lockfile", ""),
                ("missing-pid", "run_id=run_r1_own_01\n"),
                ("missing-run-id", f"pid={os.getpid()}\n"),
                ("non-numeric-pid", "run_id=run_r1_own_01\npid=not_a_pid\n"),
                ("zero-pid", "run_id=run_r1_own_01\npid=0\n"),
                ("mismatched-pid", f"run_id=run_r1_own_01\npid={os.getpid() + 100000}\n"),
                ("mismatched-run-id", f"run_id=other_run\npid={os.getpid()}\n"),
            ]
            for label, payload in bad_payloads:
                with self.subTest(lock_defect=label):
                    lock_path.write_text(payload, encoding="utf-8")
                    with self.assertRaises(op.PublicationOwnershipError):
                        op.verify_f06_ownership(str(self.outdir), "run_r1_own_01", lock_obj=lk)
                    req = oc.build_cleanup_request("run_r1_own_01", "execute", "stage-only", "02_megahit")
                    res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
                    self.assertEqual(res["status"], "BLOCKED", msg=(label, res))
                    self.assertEqual(res["operations_applied"], [])
            lock_path.write_text(valid_payload, encoding="utf-8")
            op.verify_f06_ownership(str(self.outdir), "run_r1_own_01", lock_obj=lk)

    def test_02_lock_fd_closed_inode_replaced_symlinked_or_unflocked_fails_closed(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_own_02")
        lock_path = self.outdir / ".metanexus-run.lock"
        with self.subTest("lock-inode-replaced"):
            with oc.F06RunLock(self.outdir, "run_r1_own_02") as lk:
                lock_path.unlink()
                lock_path.write_text(f"run_id=run_r1_own_02\npid={os.getpid()}\n", encoding="utf-8")
                with self.assertRaises(op.PublicationOwnershipError):
                    op.verify_f06_ownership(str(self.outdir), "run_r1_own_02", lock_obj=lk)

        with self.subTest("lock-replaced-by-symlink"):
            with oc.F06RunLock(self.outdir, "run_r1_own_02") as lk:
                dummy = self.tmp_root / "dummy_lock"
                dummy.write_text(f"run_id=run_r1_own_02\npid={os.getpid()}\n", encoding="utf-8")
                lock_path.unlink()
                lock_path.symlink_to(dummy)
                with self.assertRaises(op.PublicationSymlinkError):
                    op.verify_f06_ownership(str(self.outdir), "run_r1_own_02", lock_obj=lk)
                lock_path.unlink()

        with self.subTest("flock-released-before-phase2"):
            with oc.F06RunLock(self.outdir, "run_r1_own_02") as lk:
                def _unlock_at_p2(step: str, _ctx: Dict[str, Any]) -> None:
                    if step == "before-phase-2" and lk.fd is not None:
                        fcntl.flock(lk.fd, fcntl.LOCK_UN)

                req = oc.build_cleanup_request("run_r1_own_02", "execute", "stage-only", "02_megahit")
                res = oc.execute_cleanup(
                    str(self.outdir),
                    req,
                    cleanup_id="cln_unflocked",
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(before_step_hook=_unlock_at_p2),
                )
                self.assertEqual(res["status"], "FAILED", msg=res)
                self.assertEqual(res["operations_applied"], [])

    def test_03_intent_manifest_and_result_bind_all_required_ownership_and_fingerprint_fields(self) -> None:
        pub = self._publish_stage_via_f09b("02_megahit", "run_r1_own_03")
        gen = pub["intent"]["generation"]
        with oc.F06RunLock(self.outdir, "run_r1_own_03") as lk:
            req = oc.build_cleanup_request("run_r1_own_03", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_bind_03", lock_obj=lk)
            self.assertEqual(res["status"], "COMPLETE")
            st_lk = os.lstat(self.outdir / ".metanexus-run.lock")

        ev_dir = self.outdir / ".cleanup" / "run_r1_own_03" / "cln_bind_03"
        for fname in ("cleanup-intent.json", "cleanup-manifest.json", "cleanup-result.json"):
            with self.subTest(evidence_file=fname):
                doc = json.loads((ev_dir / fname).read_text(encoding="utf-8"))
                self.assertEqual(doc["run_id"], "run_r1_own_03")
                self.assertEqual(doc["cleanup_id"], "cln_bind_03")
                self.assertEqual(doc["manifest_sha256"], res["manifest_sha256"])
                self.assertEqual(doc["lock_st_dev"], int(st_lk.st_dev))
                self.assertEqual(doc["lock_st_ino"], int(st_lk.st_ino))
                self.assertEqual(doc["owner_pid"], os.getpid())
                self.assertEqual(doc["registry_fingerprint"], req["expected_registry_fingerprint"])
                self.assertEqual(doc["graph_fingerprint"], req["expected_graph_fingerprint"])
                self.assertEqual(doc["publication_generation"], gen)

    def test_04_state_updates_verify_identity_manifest_hash_and_allowed_transition(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_own_04")
        with oc.F06RunLock(self.outdir, "run_r1_own_04") as lk:
            req = oc.build_cleanup_request("run_r1_own_04", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_tr_04", lock_obj=lk)
            self.assertEqual(res["status"], "COMPLETE")

        intent_rel = ".cleanup/run_r1_own_04/cln_tr_04/cleanup-intent.json"
        manifest_abs = str((self.outdir / ".cleanup" / "run_r1_own_04" / "cln_tr_04" / "cleanup-manifest.json").resolve())
        expected_binding = {
            k: res[k]
            for k in (
                "run_id",
                "cleanup_id",
                "manifest_sha256",
                "lock_st_dev",
                "lock_st_ino",
                "owner_pid",
                "registry_fingerprint",
                "graph_fingerprint",
                "publication_generation",
            )
        }
        with self.subTest("disallowed-transition-from-complete"):
            with self.assertRaises(ep.ExecutionPlanInternalError):
                oc._update_cleanup_intent_state(
                    str(self.outdir.resolve()),
                    intent_rel,
                    manifest_abs,
                    "executing",
                    expected_binding=expected_binding,
                    hooks=oc.CleanupHooks(),
                )
        with self.subTest("mismatched-owner-pid-binding"):
            bad_bind = dict(expected_binding, owner_pid=os.getpid() + 999)
            with self.assertRaises(ep.ExecutionPlanInternalError):
                oc._update_cleanup_intent_state(
                    str(self.outdir.resolve()),
                    intent_rel,
                    manifest_abs,
                    "COMPLETE",
                    expected_binding=bad_bind,
                    hooks=oc.CleanupHooks(),
                )

    def test_05_rewriting_run_id_and_recomputing_manifest_hashes_cannot_bypass_live_ownership(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_original_owner")
        with oc.F06RunLock(self.outdir, "run_original_owner") as lk_orig:
            req_orig = oc.build_cleanup_request("run_original_owner", "execute", "stage-only", "02_megahit")
            r_orig = oc.execute_cleanup(str(self.outdir), req_orig, cleanup_id="cln_orig", lock_obj=lk_orig)
            self.assertEqual(r_orig["status"], "COMPLETE")

        # Attacker moves .cleanup/run_original_owner/cln_orig -> .cleanup/run_forged_owner/cln_orig,
        # rewrites run_id to run_forged_owner across intent/manifest/result, and recomputes manifest_sha256
        orig_ev = self.outdir / ".cleanup" / "run_original_owner" / "cln_orig"
        forged_ev = self.outdir / ".cleanup" / "run_forged_owner" / "cln_orig"
        forged_ev.parent.mkdir(parents=True, exist_ok=True)
        os.rename(orig_ev, forged_ev)
        os.rmdir(self.outdir / ".cleanup" / "run_original_owner")

        m_doc = json.loads((forged_ev / "cleanup-manifest.json").read_text(encoding="utf-8"))
        m_doc["run_id"] = "run_forged_owner"
        new_sha = oc.compute_manifest_sha256(m_doc)
        m_doc["manifest_sha256"] = new_sha
        (forged_ev / "cleanup-manifest.json").write_text(json.dumps(m_doc, indent=2), encoding="utf-8")

        i_doc = json.loads((forged_ev / "cleanup-intent.json").read_text(encoding="utf-8"))
        i_doc["run_id"] = "run_forged_owner"
        i_doc["request"]["run_id"] = "run_forged_owner"
        i_doc["manifest_sha256"] = new_sha
        (forged_ev / "cleanup-intent.json").write_text(json.dumps(i_doc, indent=2), encoding="utf-8")

        r_doc = json.loads((forged_ev / "cleanup-result.json").read_text(encoding="utf-8"))
        r_doc["run_id"] = "run_forged_owner"
        r_doc["manifest_sha256"] = new_sha
        (forged_ev / "cleanup-result.json").write_text(json.dumps(r_doc, indent=2), encoding="utf-8")

        with oc.F06RunLock(self.outdir, "run_forged_owner") as lk_forged:
            req_forged = oc.build_cleanup_request("run_forged_owner", "execute", "stage-only", "02_megahit")
            res_forged = oc.execute_cleanup(
                str(self.outdir), req_forged, cleanup_id="cln_forged_check", lock_obj=lk_forged
            )
            self.assertEqual(res_forged["status"], "RECOVERY_REQUIRED", msg=res_forged)
            self.assertFalse(res_forged["idempotent"])


# ==============================================================================
# 24. TestF09CR1SingleDeletionAuthority (5 methods)
# ==============================================================================


class TestF09CR1SingleDeletionAuthority(_TmpCleanupMixin):
    """F-09C-R1 H-04 / Section 4: All output and checkpoint deletions route through output_cleanup.py."""

    def test_01_bash_script_contains_no_competing_lock_writers_or_direct_checkpoint_rm(self) -> None:
        sh_text = SCRIPT_PATH.read_text(encoding="utf-8")
        with self.subTest("no-competing-lockfile-redirect-writers"):
            self.assertNotIn('> "${_PIPELINE_RUN_LOCK_FILE}"', sh_text)
        with self.subTest("no-find-delete-in-pipeline-script"):
            for line_no, ln in enumerate(sh_text.splitlines(), 1):
                if ln.strip().startswith("#"):
                    continue
                self.assertNotRegex(ln, r"\bfind\b.*-delete", f"Line {line_no} uses find -delete: {ln}")
        with self.subTest("invalidate-checkpoint-and-prepare-stage-execution-delegate-to-f09c"):
            inv_body = ep._extract_bash_function_body(sh_text, "invalidate_checkpoint")
            prep_body = ep._extract_bash_function_body(sh_text, "prepare_stage_execution")
            self.assertIsNotNone(inv_body)
            self.assertIsNotNone(prep_body)
            self.assertNotIn("rm -f", inv_body or "")
            self.assertIn("_f09c_execute_stage_cleanup", inv_body or "")
            self.assertNotIn("rm -f", prep_body or "")
            self.assertIn("clean_stage_outputs", prep_body or "")

    def _run_bash_cleanup_fn(
        self,
        outdir: Path,
        run_id: str,
        bash_snippet: str,
        extra_env: Optional[Dict[str, Any]] = None,
    ) -> subprocess.CompletedProcess[str]:
        sh_text = SCRIPT_PATH.read_text(encoding="utf-8")
        fns = [
            "_f09c_all_template_values_json",
            "_f09c_execute_stage_cleanup",
            "_f09c_execute_restart_cleanup",
            "clean_stage_outputs",
            "prepare_stage_execution",
            "invalidate_checkpoint",
        ]
        extracted: List[str] = []
        for fn in fns:
            body = ep._extract_bash_function_body(sh_text, fn)
            self.assertIsNotNone(body, f"Missing function {fn}")
            extracted.append(body or "")
        script = "\n".join(
            [
                "set -euo pipefail",
                f'OUTDIR={str(outdir.resolve())!r}',
                'CHECKPOINT_DIR="${OUTDIR}/.checkpoints"',
                'LOGS_DIR="${OUTDIR}/logs"',
                'ASSEMBLY_DIR="${OUTDIR}/02_assembly"',
                'KRAKEN2_DIR="${OUTDIR}/03_kraken2"',
                'QC_DIR="${OUTDIR}/01_qc"',
                'MAPPING_DIR="${OUTDIR}/04_mapping"',
                'BINNING_DIR="${OUTDIR}/05_binning"',
                'SEMI_DIR="${OUTDIR}/05_binning/semibin2"',
                'BINETTE_DIR="${OUTDIR}/06_binette"',
                'CHECKM2_DIR="${OUTDIR}/07_checkm2"',
                'COVERM_DIR="${OUTDIR}/08_coverm"',
                'BAKTA_DIR="${OUTDIR}/09_bakta"',
                'ASSEMBLY_IN=""',
                'JGI_DEPTH_FILE_ACTIVE=""',
                f'OUTPUT_CLEANUP_SCRIPT={str(OUTPUT_CLEANUP_SCRIPT)!r}',
                f'RUN_ID={run_id!r}',
                "DRY_RUN=false",
                "declare -A PREPARED_STAGES=()",
                "declare -A STAGE_ACTION=([02_megahit]=run)",
                "log_info() { :; }",
                "log_warn() { :; }",
                "log_error() { echo \"$*\" >&2; }",
                "assert_path_within_outdir() { return 0; }",
                "verify_stage_external_input_frozen() { return 0; }",
                "materialize_stage_directories() { mkdir -p \"${ASSEMBLY_DIR}\"; }",
                "get_transitive_dependents() { :; }",
                "stage_is_active() { return 0; }",
                *extracted,
                bash_snippet,
            ]
        )
        env = _build_protected_child_env(extra_env)
        return subprocess.run(
            ["bash", "-c", script],
            capture_output=True,
            text=True,
            cwd=str(REPO_ROOT),
            env=env,
        )

    def test_02_invalidate_checkpoint_routes_through_f09c_and_persists_cleanup_evidence(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_sda_02")
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())
        self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())

        proc = self._run_bash_cleanup_fn(
            self.outdir,
            "run_sda_02",
            'invalidate_checkpoint "02_megahit" "unit-test-invalidation"',
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.config").exists())
        self.assertFalse((self.outdir / "02_assembly" / "final.contigs.fa").exists())
        results = list((self.outdir / ".cleanup" / "run_sda_02").rglob("cleanup-result.json"))
        self.assertEqual(len(results), 1)
        res_doc = json.loads(results[0].read_text(encoding="utf-8"))
        self.assertEqual(res_doc["status"], "COMPLETE")

    def test_03_prepare_stage_execution_routes_through_f09c_and_persists_cleanup_evidence(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_sda_03")
        proc = self._run_bash_cleanup_fn(
            self.outdir,
            "run_sda_03",
            'prepare_stage_execution "02_megahit"',
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.config").exists())
        self.assertFalse((self.outdir / "02_assembly" / "final.contigs.fa").exists())
        results = list((self.outdir / ".cleanup" / "run_sda_03").rglob("cleanup-result.json"))
        self.assertEqual(len(results), 1)
        res_doc = json.loads(results[0].read_text(encoding="utf-8"))
        self.assertEqual(res_doc["status"], "COMPLETE")

    def test_04_clean_stage_outputs_triggers_f09c_when_only_checkpoints_or_staging_exist(self) -> None:
        sh_text = SCRIPT_PATH.read_text(encoding="utf-8")
        clean_body = ep._extract_bash_function_body(sh_text, "clean_stage_outputs") or ""
        self.assertIn("${CHECKPOINT_DIR}/${id}.done", clean_body)
        self.assertIn("${CHECKPOINT_DIR}/${id}.config", clean_body)
        self.assertIn("${OUTDIR}/.staging/${RUN_ID}/${id}", clean_body)

        with oc.F06RunLock(self.outdir, "run_sda_04") as lk:
            op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_sda_04", lock_obj=lk)
        proc = self._run_bash_cleanup_fn(
            self.outdir,
            "run_sda_04",
            'clean_stage_outputs "02_megahit"',
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertFalse((self.outdir / ".staging" / "run_sda_04" / "02_megahit").exists())

    def test_05_destructive_cleanup_failure_in_bash_propagates_nonzero_never_silenced(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_sda_05")
        (self.outdir / "02_assembly" / "unregistered_blocker.txt").write_text("block\n", encoding="utf-8")
        for fn_call in (
            'invalidate_checkpoint "02_megahit" "blocked-test"',
            'prepare_stage_execution "02_megahit"',
            'clean_stage_outputs "02_megahit"',
        ):
            with self.subTest(bash_call=fn_call):
                proc = self._run_bash_cleanup_fn(self.outdir, "run_sda_05", fn_call)
                self.assertNotEqual(proc.returncode, 0)
                self.assertTrue((self.outdir / "02_assembly" / "final.contigs.fa").is_file())
                self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())


# ==============================================================================
# 25. TestF09CR1CrashReconciliation (5 methods)
# ==============================================================================


class TestF09CR1CrashReconciliation(_TmpCleanupMixin):
    """F-09C-R1 H-02 / Section 5: Real subprocess os._exit crash tests and physical-completion reconciliation."""

    def _run_subprocess_crash_at(self, outdir: Path, run_id: str, stage_id: str, crash_point: str, cleanup_id: str) -> subprocess.CompletedProcess[str]:
        code = f"""
import os
import scripts.output_cleanup as oc
out = {str(outdir)!r}
rid = {run_id!r}
sid = {stage_id!r}
cp = {crash_point!r}
cid = {cleanup_id!r}
def _hook(step, ctx):
    if step == cp:
        os._exit(99)
with oc.F06RunLock(out, rid) as lk:
    req = oc.build_cleanup_request(rid, "execute", "stage-only", sid)
    oc.execute_cleanup(
        out,
        req,
        cleanup_id=cid,
        lock_obj=lk,
        hooks=oc.CleanupHooks(after_step_hook=_hook),
    )
"""
        return _run_py_cli("-c", code)

    def test_01_real_subprocess_os_exit_crashes_across_all_eight_boundaries_inspect_retry_and_restart(self) -> None:
        crash_boundaries = (
            "after-intent",
            "after-done",
            "after-first-product",
            "after-config",
            "after-last-product",
            "after-last-operation",
            "before-complete-result",
            "during-complete-result-fsync",
        )
        for cp in crash_boundaries:
            with self.subTest(crash_boundary=cp):
                sub_out = self.tmp_root / f"crash_{cp}"
                sub_out.mkdir(parents=True, exist_ok=True)
                rid = f"run_cr_{cp.replace('-', '_')}"
                self._publish_stage_via_f09b("03_kraken2", rid, outdir=sub_out)

                proc = self._run_subprocess_crash_at(sub_out, rid, "03_kraken2", cp, "cln_crashed_01")
                self.assertEqual(proc.returncode, 99, msg=(cp, proc.stderr))

                ev = oc.inspect_cleanup_evidence_readonly(str(sub_out), rid)
                self.assertEqual(len(ev["owned_records"]), 1)
                self.assertIsNone(ev["owned_records"][0]["result"])
                crashed_ev_snap = _snapshot_tree(sub_out / ".cleanup" / rid / "cln_crashed_01")

                with oc.F06RunLock(sub_out, rid) as lk:
                    req = oc.build_cleanup_request(rid, "execute", "stage-only", "03_kraken2")
                    r_retry = oc.execute_cleanup(str(sub_out), req, cleanup_id="cln_retry_01", lock_obj=lk)
                    self.assertEqual(r_retry["status"], "COMPLETE", msg=(cp, r_retry))
                    self.assertFalse(r_retry["idempotent"])
                    if cp in (
                        "after-config",
                        "after-last-operation",
                        "before-complete-result",
                        "during-complete-result-fsync",
                    ):
                        self.assertTrue(r_retry["reconciled"], msg=(cp, r_retry))
                        self.assertEqual(r_retry["operations_applied"], [])
                    else:
                        self.assertFalse(r_retry["reconciled"], msg=(cp, r_retry))
                        self.assertGreater(len(r_retry["operations_applied"]), 0)

                    # Prior crashed evidence remains byte-identical
                    self.assertEqual(
                        _snapshot_tree(sub_out / ".cleanup" / rid / "cln_crashed_01"),
                        crashed_ev_snap,
                    )

                    # Restart succeeds after COMPLETE
                    restarted: List[str] = []
                    rst = oc.restart_from_stage(
                        str(sub_out),
                        "03_kraken2",
                        rid,
                        cleanup_id="cln_rst_01",
                        lock_obj=lk,
                        execute_stage_fn=lambda s, _a: restarted.append(s),
                    )
                    self.assertEqual(rst["status"], "COMPLETE")
                    self.assertTrue(rst["restart_permitted"])
                    self.assertEqual(restarted, ["03_kraken2"])

    def test_02_crash_after_last_operation_reconciles_to_complete_reconciled_true_idempotent_false(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_rec_02")
        proc = self._run_subprocess_crash_at(
            self.outdir, "run_r1_rec_02", "02_megahit", "after-last-operation", "cln_crash_last"
        )
        self.assertEqual(proc.returncode, 99)
        self.assertFalse((self.outdir / "02_assembly").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.done").exists())
        self.assertFalse((self.outdir / ".checkpoints" / "02_megahit.config").exists())

        with oc.F06RunLock(self.outdir, "run_r1_rec_02") as lk:
            req = oc.build_cleanup_request("run_r1_rec_02", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_reconciled", lock_obj=lk)

        self.assertEqual(res["status"], "COMPLETE")
        self.assertTrue(res["reconciled"])
        self.assertFalse(res["idempotent"])
        self.assertEqual(res["operations_applied"], [])
        self.assertEqual(res["reconciled_from_cleanup_id"], "cln_crash_last")

    def test_03_reconciliation_refused_when_recreated_product_or_remaining_checkpoint_exists(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_rec_03")
        proc = self._run_subprocess_crash_at(
            self.outdir, "run_r1_rec_03", "02_megahit", "before-complete-result", "cln_crash_03"
        )
        self.assertEqual(proc.returncode, 99)
        # Recreate an unregistered product in 02_assembly before retry
        (self.outdir / "02_assembly").mkdir(parents=True, exist_ok=True)
        (self.outdir / "02_assembly" / "recreated_unexpected.fa").write_text(">r\nACGT\n", encoding="utf-8")

        with oc.F06RunLock(self.outdir, "run_r1_rec_03") as lk:
            req = oc.build_cleanup_request("run_r1_rec_03", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_retry_03", lock_obj=lk)

        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertFalse(res.get("reconciled", False))

    def test_04_reconciliation_refused_when_manifest_hash_tampered_or_foreign_evidence_present(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_rec_04")
        proc = self._run_subprocess_crash_at(
            self.outdir, "run_r1_rec_04", "02_megahit", "after-last-operation", "cln_crash_04"
        )
        self.assertEqual(proc.returncode, 99)
        # Plant foreign cleanup evidence directory
        (self.outdir / ".cleanup" / "run_foreign_intruder").mkdir(parents=True, exist_ok=True)

        with oc.F06RunLock(self.outdir, "run_r1_rec_04") as lk:
            req = oc.build_cleanup_request("run_r1_rec_04", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_retry_04", lock_obj=lk)

        self.assertEqual(res["status"], "RECOVERY_REQUIRED", msg=res)
        self.assertFalse(res.get("reconciled", False))

    def test_05_reconciliation_refused_when_live_ownership_mismatches_crashed_evidence_lock_inode(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_rec_05")
        proc = self._run_subprocess_crash_at(
            self.outdir, "run_r1_rec_05", "02_megahit", "after-last-operation", "cln_crash_05"
        )
        self.assertEqual(proc.returncode, 99)
        # Unlink .metanexus-run.lock so re-acquiring creates a new lock inode
        (self.outdir / ".metanexus-run.lock").unlink()

        with oc.F06RunLock(self.outdir, "run_r1_rec_05") as lk:
            req = oc.build_cleanup_request("run_r1_rec_05", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(str(self.outdir), req, cleanup_id="cln_retry_05", lock_obj=lk)

        self.assertEqual(res["status"], "RECOVERY_REQUIRED", msg=res)
        self.assertFalse(res.get("reconciled", False))


# ==============================================================================
# 26. TestF09CR1EmptyClosure (5 methods)
# ==============================================================================


class TestF09CR1EmptyClosure(_TmpCleanupMixin):
    """F-09C-R1 H-06 & H-10 / Section 5: Clean empty closures vs ambiguous absence and zero-write plan."""

    def test_01_clean_empty_closure_returns_complete_idempotent_true_across_all_cleanup_modes(self) -> None:
        for cmode in ("stage-only", "stage-and-descendants", "restart-preparation"):
            with self.subTest(cleanup_mode=cmode):
                sub_out = self.tmp_root / f"empty_{cmode}"
                sub_out.mkdir(parents=True, exist_ok=True)
                rid = f"run_emp_{cmode.replace('-', '_')}"
                with oc.F06RunLock(sub_out, rid) as lk:
                    req = oc.build_cleanup_request(rid, "execute", cmode, "02_megahit")
                    res = oc.execute_cleanup(str(sub_out), req, lock_obj=lk)
                    self.assertEqual(res["status"], "COMPLETE", msg=res)
                    self.assertTrue(res["idempotent"])
                    self.assertFalse(res["reconciled"])
                    self.assertEqual(res["operations_applied"], [])

    def test_02_clean_empty_closure_for_downstream_stage_with_valid_upstream_checkpoints_succeeds(self) -> None:
        self._publish_stage_via_f09b("01_fastp", "run_emp_02")
        self._publish_stage_via_f09b("02_megahit", "run_emp_02")
        restarted: List[str] = []
        with oc.F06RunLock(self.outdir, "run_emp_02") as lk:
            rst = oc.restart_from_stage(
                str(self.outdir),
                "04_mapping",
                "run_emp_02",
                lock_obj=lk,
                execute_stage_fn=lambda s, _a: restarted.append(s),
            )
        self.assertEqual(rst["status"], "COMPLETE")
        self.assertTrue(rst["restart_permitted"])
        self.assertTrue(rst["cleanup_result"]["idempotent"])
        self.assertEqual(rst["cleanup_result"]["operations_applied"], [])
        self.assertEqual(restarted, ["04_mapping"])
        self.assertTrue((self.outdir / ".checkpoints" / "01_fastp.done").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "02_megahit.done").is_file())

    def test_03_ambiguous_absence_with_foreign_staging_or_foreign_evidence_returns_recovery_required(self) -> None:
        for ambig_kind in ("foreign-staging", "foreign-cleanup-evidence", "f09b-orphan-backup"):
            with self.subTest(ambiguity=ambig_kind):
                sub_out = self.tmp_root / f"ambig_{ambig_kind}"
                sub_out.mkdir(parents=True, exist_ok=True)
                rid = f"run_amb_{ambig_kind.replace('-', '_')}"
                if ambig_kind == "foreign-staging":
                    (sub_out / ".staging" / "run_other" / "02_megahit").mkdir(parents=True, exist_ok=True)
                elif ambig_kind == "foreign-cleanup-evidence":
                    (sub_out / ".cleanup" / "run_other").mkdir(parents=True, exist_ok=True)
                else:
                    bkp = sub_out / ".staging" / rid / "02_megahit" / ".backup"
                    bkp.mkdir(parents=True, exist_ok=True)
                    (bkp / "02_megahit_final_contigs").write_text(">b\nACGT\n", encoding="utf-8")

                with oc.F06RunLock(sub_out, rid) as lk:
                    req = oc.build_cleanup_request(rid, "execute", "stage-only", "02_megahit")
                    res = oc.execute_cleanup(str(sub_out), req, lock_obj=lk)
                self.assertEqual(res["status"], "RECOVERY_REQUIRED", msg=res)
                self.assertFalse(res["idempotent"])

    def test_04_ambiguous_absence_with_prior_failed_cleanup_or_expected_generation_returns_recovery_required(self) -> None:
        with self.subTest("expected-generation-on-empty-closure"):
            sub_out = self.tmp_root / "ambig_exp_gen"
            sub_out.mkdir(parents=True, exist_ok=True)
            with oc.F06RunLock(sub_out, "run_amb_gen") as lk:
                req = oc.build_cleanup_request(
                    "run_amb_gen",
                    "execute",
                    "stage-only",
                    "02_megahit",
                    expected_publication_generation="gen_run_amb_gen_0123456789abcdef",
                )
                res = oc.execute_cleanup(str(sub_out), req, lock_obj=lk)
            self.assertIn(res["status"], {"BLOCKED", "RECOVERY_REQUIRED"})

        with self.subTest("prior-failed-record-with-vanished-objects"):
            sub_out2 = self.tmp_root / "ambig_prior_failed"
            sub_out2.mkdir(parents=True, exist_ok=True)
            self._publish_stage_via_f09b("02_megahit", "run_amb_fail", outdir=sub_out2)
            with oc.F06RunLock(sub_out2, "run_amb_fail") as lk:
                req = oc.build_cleanup_request("run_amb_fail", "execute", "stage-only", "02_megahit")
                r_fail = oc.execute_cleanup(
                    str(sub_out2),
                    req,
                    cleanup_id="cln_fail_1",
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(
                        before_step_hook=lambda s, _c: (_ for _ in ()).throw(RuntimeError("fail"))
                        if s == "before-phase-2"
                        else None
                    ),
                )
                self.assertEqual(r_fail["status"], "FAILED")
                # Now external actor removes 02_assembly and checkpoints outside F-09C
                (sub_out2 / "02_assembly" / "final.contigs.fa").unlink()
                (sub_out2 / "02_assembly").rmdir()
                (sub_out2 / ".checkpoints" / "02_megahit.done").unlink()
                (sub_out2 / ".checkpoints" / "02_megahit.config").unlink()
                r_retry = oc.execute_cleanup(str(sub_out2), req, cleanup_id="cln_fail_2", lock_obj=lk)
                self.assertEqual(r_retry["status"], "RECOVERY_REQUIRED", msg=r_retry)

    def test_05_plan_on_nonexistent_and_existing_outdir_preserves_zero_write_invariants(self) -> None:
        nonexistent = self.tmp_root / "nonexistent_plan_outdir"
        req_ne = oc.build_cleanup_request("run_plan_ne", "plan", "stage-and-descendants", "01_fastp")
        res_ne = oc.plan_cleanup(str(nonexistent), req_ne)
        self.assertEqual(res_ne["status"], "PLANNED")
        self.assertFalse(nonexistent.exists())

        self._publish_stage_via_f09b("02_megahit", "run_plan_ro")
        def _stat_snapshot(root: Path) -> Dict[str, Tuple[int, int, int, int, str]]:
            out: Dict[str, Tuple[int, int, int, int, str]] = {}
            for dirpath, dirnames, filenames in os.walk(str(root), followlinks=False):
                for name in sorted(dirnames + filenames):
                    full = os.path.join(dirpath, name)
                    rel = os.path.relpath(full, str(root))
                    st = os.lstat(full)
                    sha = _sha256_file(Path(full)) if stat.S_ISREG(st.st_mode) else ""
                    out[rel] = (st.st_mode, st.st_size, st.st_mtime_ns, st.st_ctime_ns, sha)
            return out

        before_meta = _stat_snapshot(self.outdir)
        req_ro = oc.build_cleanup_request("run_plan_ro", "plan", "stage-only", "02_megahit")
        res_ro = oc.plan_cleanup(str(self.outdir), req_ro)
        after_meta = _stat_snapshot(self.outdir)
        self.assertEqual(res_ro["status"], "PLANNED")
        self.assertEqual(after_meta, before_meta)


# ==============================================================================
# 27. TestF09CR1ContractRestoration (5 methods)
# ==============================================================================


class TestF09CR1ContractRestoration(_TmpCleanupMixin):
    """F-09C-R1 H-08 / Section 6: Restored registry validation, invalid-state exit 3, and strict generation."""

    def test_01_compute_output_registry_fingerprint_enforces_validate_output_registry(self) -> None:
        mutations = [
            ("unknown-ownership", lambda r: r[0].update({"ownership": "bogus-owner"})),
            ("unknown-cleanup-scope", lambda r: r[0].update({"cleanup_scope": "bogus-scope"})),
            ("missing-required-field", lambda r: r[0].pop("validator", None)),
            ("forbidden-global-log-owned", lambda r: r.append({
                "stage_id": "02_megahit",
                "product_id": "02_megahit_bad_log",
                "relative_path": "logs/rogue.log",
                "path_kind": "file",
                "path_expression": "literal",
                "ownership": "pipeline-owned",
                "publication_class": "final-scientific",
                "required": True,
                "empty_policy": "nonempty-required",
                "member_policy": "single",
                "validator": "nonempty-file",
                "cleanup_scope": "stage-only",
                "checkpoint_relevant": True,
            })),
        ]
        for label, mut_fn in mutations:
            with self.subTest(registry_mutation=label):
                bad_reg = copy.deepcopy(ep.AUTHORITATIVE_OUTPUT_REGISTRY)
                mut_fn(bad_reg)
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    ep.compute_output_registry_fingerprint(bad_reg)

    def test_02_no_injected_registry_fallback_in_output_cleanup(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_r1_cr_02")
        bad_reg = copy.deepcopy(ep.AUTHORITATIVE_OUTPUT_REGISTRY)
        bad_reg[0]["ownership"] = "invalid-ownership"
        req = oc.build_cleanup_request("run_r1_cr_02", "plan", "stage-only", "02_megahit")
        with self.assertRaises(ep.ExecutionPlanInternalError):
            oc.plan_cleanup(str(self.outdir), req, output_registry=bad_reg)
        with oc.F06RunLock(self.outdir, "run_r1_cr_02") as lk:
            req_ex = oc.build_cleanup_request("run_r1_cr_02", "execute", "stage-only", "02_megahit")
            with self.assertRaises(ep.ExecutionPlanInternalError):
                oc.execute_cleanup(str(self.outdir), req_ex, lock_obj=lk, output_registry=bad_reg)

    def test_03_invalid_state_always_exits_3_including_checkpoint_present_with_invalid_finals(self) -> None:
        cases = (
            "done-without-config",
            "empty-config",
            "checkpoint-present-with-invalid-finals",
            "symlink-checkpoints-dir",
        )
        for kind in cases:
            with self.subTest(invalid_state_kind=kind):
                sub_out = self.tmp_root / f"inv_state_{kind}"
                sub_out.mkdir(parents=True, exist_ok=True)
                rid = f"run_inv_{kind.replace('-', '_')}"
                if kind == "done-without-config":
                    (sub_out / ".checkpoints").mkdir(parents=True, exist_ok=True)
                    (sub_out / ".checkpoints" / "02_megahit.done").write_text("ok\n", encoding="utf-8")
                elif kind == "empty-config":
                    (sub_out / ".checkpoints").mkdir(parents=True, exist_ok=True)
                    (sub_out / ".checkpoints" / "02_megahit.config").write_text("", encoding="utf-8")
                    (sub_out / ".checkpoints" / "02_megahit.done").write_text("ok\n", encoding="utf-8")
                elif kind == "checkpoint-present-with-invalid-finals":
                    self._publish_stage_via_f09b("02_megahit", rid, outdir=sub_out)
                    (sub_out / "02_assembly" / "final.contigs.fa").write_text("CORRUPT_NOT_FASTA\n", encoding="utf-8")
                else:
                    ext_d = self.tmp_root / "ext_sym_ckpt"
                    ext_d.mkdir(parents=True, exist_ok=True)
                    (sub_out / ".checkpoints").symlink_to(ext_d)

                with oc.F06RunLock(sub_out, rid) as lk:
                    req = oc.build_cleanup_request(rid, "execute", "stage-only", "02_megahit")
                    with self.assertRaises(ep.ExecutionPlanInternalError):
                        oc.execute_cleanup(str(sub_out), req, lock_obj=lk)

                proc = _run_py_cli(
                    str(OUTPUT_CLEANUP_SCRIPT),
                    "execute",
                    "--outdir",
                    str(sub_out),
                    "--stage",
                    "02_megahit",
                    "--run-id",
                    rid,
                    "--acquire-lock",
                )
                self.assertEqual(proc.returncode, 3, msg=proc.stderr)
                self.assertEqual(proc.stdout, "")

    def test_04_strict_generation_matching_enforced_for_staging_residual(self) -> None:
        with oc.F06RunLock(self.outdir, "run_r1_cr_04") as lk:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_r1_cr_04", lock_obj=lk)
            _populate_staged_stage(self.outdir, "run_r1_cr_04", "02_megahit", prep["plan"])
            actual_gen = prep["intent"]["generation"]
            self.assertFalse(actual_gen.endswith("_init"))

            wrong_gen = "gen_run_r1_cr_04_0000000000000000"
            req_bad = oc.build_cleanup_request(
                "run_r1_cr_04",
                "execute",
                "stage-only",
                "02_megahit",
                expected_publication_generation=wrong_gen,
            )
            res_bad = oc.execute_cleanup(str(self.outdir), req_bad, cleanup_id="cln_stg_bad", lock_obj=lk)
            self.assertEqual(res_bad["status"], "BLOCKED", msg=res_bad)
            self.assertEqual(res_bad["operations_applied"], [])
            self.assertTrue((self.outdir / ".staging" / "run_r1_cr_04" / "02_megahit").is_dir())

            req_ok = oc.build_cleanup_request(
                "run_r1_cr_04",
                "execute",
                "stage-only",
                "02_megahit",
                expected_publication_generation=actual_gen,
            )
            res_ok = oc.execute_cleanup(str(self.outdir), req_ok, cleanup_id="cln_stg_ok", lock_obj=lk)
            self.assertEqual(res_ok["status"], "COMPLETE", msg=res_ok)
            self.assertFalse((self.outdir / ".staging" / "run_r1_cr_04" / "02_megahit").exists())

    def test_05_f09b_generation_formal_schema_lifecycle_and_no_init_placeholder(self) -> None:
        plan = ep.plan_stage_publication("04_mapping", "run_r1_cr_05")
        intent = op.build_initial_intent(plan)
        self.assertEqual(intent["generation_schema_version"], "1")
        self.assertFalse(intent["generation"].endswith("_init"))
        self.assertEqual(
            ep.validate_publication_generation(intent["generation"], run_id="run_r1_cr_05"),
            intent["generation"],
        )
        with self.assertRaises(ep.ExecutionPlanInternalError):
            ep.validate_publication_generation("gen_run_r1_cr_05_04_mapping_init", run_id="run_r1_cr_05")


# ==============================================================================
# 28. TestF09CR1MutationGuards (5 methods)
# ==============================================================================


class TestF09CR1MutationGuards(_TmpCleanupMixin):
    """F-09C-R1 H-07 / Section 6: Mutation guards M2, M3, M5, M6, M10, M11, M12, protected-path execute, and fsync order."""

    def test_01_m2_manifest_rehash_and_m5_ownership_before_phase2_guards(self) -> None:
        with self.subTest("M2-manifest-rehash-before-each-operation"):
            sub_out = self.tmp_root / "m2_guard"
            sub_out.mkdir(parents=True, exist_ok=True)
            self._publish_stage_via_f09b("02_megahit", "run_m2", outdir=sub_out)

            def _tamper_manifest_after_done(step: str, _entry: Dict[str, Any]) -> None:
                if step == "after-done":
                    mf = sub_out / ".cleanup" / "run_m2" / "cln_m2" / "cleanup-manifest.json"
                    doc = json.loads(mf.read_text(encoding="utf-8"))
                    doc["manifest_sha256"] = "a" * 64
                    mf.write_text(json.dumps(doc), encoding="utf-8")

            with oc.F06RunLock(sub_out, "run_m2") as lk:
                req = oc.build_cleanup_request("run_m2", "execute", "stage-only", "02_megahit")
                res = oc.execute_cleanup(
                    str(sub_out),
                    req,
                    cleanup_id="cln_m2",
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(after_step_hook=_tamper_manifest_after_done),
                )
            self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
            self.assertEqual(len(res["operations_applied"]), 1)
            self.assertTrue((sub_out / "02_assembly" / "final.contigs.fa").is_file())
            self.assertTrue(any("manifest-hash-drift-before-operation" in r for r in res["reasons"]))

        with self.subTest("M5-ownership-before-phase-2"):
            sub_out5 = self.tmp_root / "m5_guard"
            sub_out5.mkdir(parents=True, exist_ok=True)
            self._publish_stage_via_f09b("02_megahit", "run_m5", outdir=sub_out5)

            def _corrupt_lock_before_p2(step: str, _ctx: Dict[str, Any]) -> None:
                if step == "before-phase-2":
                    (sub_out5 / ".metanexus-run.lock").write_text("run_id=foreign_intruder\npid=1\n", encoding="utf-8")

            with oc.F06RunLock(sub_out5, "run_m5") as lk:
                req = oc.build_cleanup_request("run_m5", "execute", "stage-only", "02_megahit")
                res = oc.execute_cleanup(
                    str(sub_out5),
                    req,
                    cleanup_id="cln_m5",
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(before_step_hook=_corrupt_lock_before_p2),
                )
            self.assertEqual(res["status"], "FAILED", msg=res)
            self.assertEqual(res["operations_applied"], [])
            self.assertTrue((sub_out5 / ".checkpoints" / "02_megahit.done").is_file())
            self.assertTrue(any("phase2-ownership-failed:before-phase-2" in r for r in res["reasons"]))

    def test_02_m3_hardlink_and_m11_symlink_target_containment_guards(self) -> None:
        with self.subTest("M3-hardlink-check-phase1-and-phase2"):
            sub_out3 = self.tmp_root / "m3_guard"
            sub_out3.mkdir(parents=True, exist_ok=True)
            self._publish_stage_via_f09b("02_megahit", "run_m3", outdir=sub_out3)
            hl_peer = self.tmp_root / "m3_external_hardlink.fa"

            def _inject_hardlink_before_unlink(step: str, _entry: Dict[str, Any]) -> None:
                if step == "before-path:02_assembly/final.contigs.fa":
                    os.link(sub_out3 / "02_assembly" / "final.contigs.fa", hl_peer)

            with oc.F06RunLock(sub_out3, "run_m3") as lk:
                req = oc.build_cleanup_request("run_m3", "execute", "stage-only", "02_megahit")
                res = oc.execute_cleanup(
                    str(sub_out3),
                    req,
                    cleanup_id="cln_m3",
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(before_step_hook=_inject_hardlink_before_unlink),
                )
            self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
            self.assertTrue((sub_out3 / "02_assembly" / "final.contigs.fa").is_file())
            self.assertTrue(hl_peer.is_file())

        with self.subTest("M11-symlink-target-containment-phase1-and-phase2"):
            sub_out11 = self.tmp_root / "m11_guard"
            sub_out11.mkdir(parents=True, exist_ok=True)
            outside_target = self.tmp_root / "m11_outside_secret.fa"
            outside_target.write_text(">outside\nACGT\n", encoding="utf-8")
            with oc.F06RunLock(sub_out11, "run_m11") as lk:
                prep = op.prepare_stage_staging(str(sub_out11), "02_megahit", "run_m11", lock_obj=lk)
                stg_unit_dir = Path(prep["plan"]["units"][0]["staged_unit_dir_abs"])
                (stg_unit_dir / "escaped_link.fa").symlink_to(outside_target)
                req = oc.build_cleanup_request("run_m11", "execute", "stage-only", "02_megahit")
                res = oc.execute_cleanup(str(sub_out11), req, cleanup_id="cln_m11", lock_obj=lk)
            self.assertEqual(res["status"], "BLOCKED", msg=res)
            self.assertEqual(res["operations_applied"], [])
            self.assertTrue(outside_target.is_file())

    def test_03_m6_fsync_checkpoint_parent_after_done_and_m10_post_cleanup_verification_guards(self) -> None:
        with self.subTest("M6-fsync-checkpoint-parent-immediately-after-done-removal"):
            sub_out6 = self.tmp_root / "m6_guard"
            sub_out6.mkdir(parents=True, exist_ok=True)
            self._publish_stage_via_f09b("02_megahit", "run_m6", outdir=sub_out6)
            ckpt_ino = os.lstat(sub_out6 / ".checkpoints").st_ino
            trace: List[str] = []
            orig_fsync = os.fsync

            def _trace_unlink(leaf: str, *, dir_fd: Optional[int] = None) -> None:
                trace.append(f"unlink:{leaf}")
                os.unlink(leaf, dir_fd=dir_fd)

            def _trace_fsync(fd: int) -> None:
                st = os.fstat(fd)
                if st.st_ino == ckpt_ino:
                    trace.append("fsync:.checkpoints")
                orig_fsync(fd)

            with oc.F06RunLock(sub_out6, "run_m6") as lk:
                req = oc.build_cleanup_request("run_m6", "execute", "stage-only", "02_megahit")
                res = oc.execute_cleanup(
                    str(sub_out6),
                    req,
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(unlink_fn=_trace_unlink, fsync_fn=_trace_fsync),
                )
            self.assertEqual(res["status"], "COMPLETE")
            idx_done = trace.index("unlink:02_megahit.done")
            idx_prod = trace.index("unlink:final.contigs.fa")
            self.assertIn("fsync:.checkpoints", trace[idx_done + 1 : idx_prod])

        with self.subTest("M10-post-cleanup-verification-catches-recreated-target"):
            sub_out10 = self.tmp_root / "m10_guard"
            sub_out10.mkdir(parents=True, exist_ok=True)
            self._publish_stage_via_f09b("02_megahit", "run_m10", outdir=sub_out10)

            def _recreate_config_after_last_op(step: str, _entry: Dict[str, Any]) -> None:
                if step == "after-last-operation":
                    (sub_out10 / ".checkpoints" / "02_megahit.config").write_text("recreated\n", encoding="utf-8")

            with oc.F06RunLock(sub_out10, "run_m10") as lk:
                req = oc.build_cleanup_request("run_m10", "execute", "stage-only", "02_megahit")
                res = oc.execute_cleanup(
                    str(sub_out10),
                    req,
                    cleanup_id="cln_m10",
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(after_step_hook=_recreate_config_after_last_op),
                )
            self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
            self.assertTrue(any("final-cleanup-verification-failed" in r for r in res["reasons"]))

    def test_04_m12_dir_fd_parent_containment_and_real_execute_cleanup_protected_path_regression(self) -> None:
        self._seed_protected_infrastructure()
        self._publish_stage_via_f09b("02_megahit", "run_m12")
        mutated_reg = copy.deepcopy(ep.AUTHORITATIVE_OUTPUT_REGISTRY)
        mutated_reg.append(
            {
                "stage_id": "02_megahit",
                "product_id": "02_megahit_protected_db_candidate",
                "relative_path": "db/checkm2/uniref100.KO.1.dmnd",
                "path_kind": "file",
                "path_expression": "literal",
                "ownership": "pipeline-temporary",
                "publication_class": "temporary",
                "required": False,
                "empty_policy": "not-applicable",
                "member_policy": "single",
                "validator": "nonempty-file",
                "cleanup_scope": "stage-only",
                "checkpoint_relevant": False,
            }
        )
        with oc.F06RunLock(self.outdir, "run_m12") as lk:
            fixture_before = {
                k: v for k, v in _snapshot_tree(self.outdir).items() if not k.startswith(".cleanup")
            }
            req = oc.build_cleanup_request(
                "run_m12", "execute", "stage-only", "02_megahit", output_registry=mutated_reg
            )
            res = oc.execute_cleanup(
                str(self.outdir),
                req,
                cleanup_id="cln_m12_prot",
                lock_obj=lk,
                output_registry=mutated_reg,
            )
            fixture_after = {
                k: v for k, v in _snapshot_tree(self.outdir).items() if not k.startswith(".cleanup")
            }
        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertEqual(fixture_after, fixture_before)

    def test_05_exact_end_to_end_fsync_and_operation_ordering(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_fsync_ord")
        ckpt_ino = os.lstat(self.outdir / ".checkpoints").st_ino
        events: List[str] = []
        orig_fsync = os.fsync

        def _unlink_ev(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            events.append(f"unlink:{leaf}")
            os.unlink(leaf, dir_fd=dir_fd)

        def _rmdir_ev(leaf: str, *, dir_fd: Optional[int] = None) -> None:
            events.append(f"rmdir:{leaf}")
            os.rmdir(leaf, dir_fd=dir_fd)

        def _fsync_ev(fd: int) -> None:
            st = os.fstat(fd)
            if st.st_ino == ckpt_ino:
                events.append("fsync:checkpoint_parent")
            else:
                try:
                    p = os.readlink(f"/proc/self/fd/{fd}")
                    if p.endswith("/cln_fsync_ord"):
                        events.append("fsync:evidence_parent")
                    elif p.endswith("/cleanup-intent.json") or ".cleanup-intent.json.tmp." in p:
                        events.append("fsync:intent_file")
                    elif p.endswith("/cleanup-manifest.json") or ".cleanup-manifest.json.tmp." in p:
                        events.append("fsync:manifest_file")
                    elif p.endswith("/cleanup-result.json") or ".cleanup-result.json.tmp." in p:
                        events.append("fsync:result_file")
                except OSError:
                    pass
            orig_fsync(fd)

        with oc.F06RunLock(self.outdir, "run_fsync_ord") as lk:
            req = oc.build_cleanup_request("run_fsync_ord", "execute", "stage-only", "02_megahit")
            res = oc.execute_cleanup(
                str(self.outdir),
                req,
                cleanup_id="cln_fsync_ord",
                lock_obj=lk,
                hooks=oc.CleanupHooks(unlink_fn=_unlink_ev, rmdir_fn=_rmdir_ev, fsync_fn=_fsync_ev),
            )
        self.assertEqual(res["status"], "COMPLETE")

        # Verify strict milestone ordering:
        # persist intent/manifest -> remove .done -> fsync checkpoint parent -> remove products
        # -> remove .config -> fsync checkpoint parent -> persist result -> fsync evidence parent
        i_manifest = events.index("fsync:manifest_file")
        i_done = events.index("unlink:02_megahit.done")
        i_fsync_ckpt1 = events.index("fsync:checkpoint_parent", i_done)
        i_prod_file = events.index("unlink:final.contigs.fa")
        i_prod_dir = events.index("rmdir:02_assembly")
        i_config = events.index("unlink:02_megahit.config")
        i_fsync_ckpt2 = events.index("fsync:checkpoint_parent", i_config)
        i_result = events.index("fsync:result_file")
        i_fsync_ev_end = len(events) - 1 - events[::-1].index("fsync:evidence_parent")

        self.assertLess(i_manifest, i_done)
        self.assertLess(i_done, i_fsync_ckpt1)
        self.assertLess(i_fsync_ckpt1, i_prod_file)
        self.assertLess(i_prod_file, i_prod_dir)
        self.assertLess(i_prod_dir, i_config)
        self.assertLess(i_config, i_fsync_ckpt2)
        self.assertLess(i_fsync_ckpt2, i_result)
        self.assertLess(i_result, i_fsync_ev_end)


# ==============================================================================
# 29. TestF09CR1RestartBlocking (5 methods)
# ==============================================================================


class TestF09CR1RestartBlocking(_TmpCleanupMixin):
    """F-09C-R1 Section 6: CLI restart tests forcing BLOCKED, FAILED, FAILED_PARTIAL, RECOVERY_REQUIRED."""

    def test_01_cli_restart_blocked_when_cleanup_returns_blocked(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "rst_blk_fx")
        p1 = fx.run_cli(fx.base_exec_args() + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit"])
        self.assertEqual(p1.returncode, 0, msg=p1.stderr)
        fx.clear_stub_log()

        # Force BLOCKED via unregistered file in 02_assembly
        (fx.outdir / "02_assembly" / "unregistered_extra.fa").write_text(">u\nACGT\n", encoding="utf-8")
        done_mtime_before = (fx.outdir / ".checkpoints" / "02_megahit.done").stat().st_mtime_ns

        p_rst = fx.run_cli(
            fx.base_exec_args() + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit", "--restart-from", "02_megahit"]
        )
        self.assertNotEqual(p_rst.returncode, 0)
        self.assertEqual(fx.stub_invocations(), [])
        self.assertEqual((fx.outdir / ".checkpoints" / "02_megahit.done").stat().st_mtime_ns, done_mtime_before)

    def test_02_cli_restart_blocked_when_cleanup_returns_failed(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_cli_rst_fail")
        # Make .checkpoints read-only (0o555) so unlinking .done in Phase 2 fails before any completed operation -> FAILED
        ckpt_dir = self.outdir / ".checkpoints"
        ckpt_dir.chmod(0o555)
        try:
            proc = _run_py_cli(
                str(OUTPUT_CLEANUP_SCRIPT),
                "restart",
                "--outdir",
                str(self.outdir),
                "--stage",
                "02_megahit",
                "--run-id",
                "run_cli_rst_fail",
                "--acquire-lock",
            )
            self.assertNotEqual(proc.returncode, 0)
            doc = json.loads(proc.stdout)
            self.assertEqual(doc["status"], "FAILED", msg=doc)
            self.assertFalse(doc["restart_permitted"])
            self.assertFalse(doc["restart_executed"])
            self.assertEqual(doc["cleanup_result"]["operations_applied"], [])
        finally:
            ckpt_dir.chmod(0o755)

    def test_03_cli_restart_blocked_when_cleanup_returns_failed_partial(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "rst_fp_fx")
        p1 = fx.run_cli(fx.base_exec_args() + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit"])
        self.assertEqual(p1.returncode, 0, msg=p1.stderr)
        fx.clear_stub_log()

        # Make 02_assembly read-only (0o555) so .done is removed in step 1, then unlinking final.contigs.fa fails -> FAILED_PARTIAL
        asm_dir = fx.outdir / "02_assembly"
        asm_dir.chmod(0o555)
        try:
            p_rst = fx.run_cli(
                fx.base_exec_args() + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit", "--restart-from", "02_megahit"]
            )
            self.assertNotEqual(p_rst.returncode, 0)
            self.assertEqual(fx.stub_invocations(), [])
            self.assertFalse((fx.outdir / ".checkpoints" / "02_megahit.done").exists())
            results = [
                json.loads(p.read_text(encoding="utf-8"))
                for p in (fx.outdir / ".cleanup").rglob("cleanup-result.json")
            ]
            self.assertTrue(any(r["status"] == "FAILED_PARTIAL" for r in results), msg=results)
        finally:
            asm_dir.chmod(0o755)

    def test_04_cli_restart_blocked_when_cleanup_returns_recovery_required(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "rst_rr_fx")
        p1 = fx.run_cli(fx.base_exec_args() + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit"])
        self.assertEqual(p1.returncode, 0, msg=p1.stderr)
        fx.clear_stub_log()

        # Inject orphan F-09B private backup for 02_megahit -> RECOVERY_REQUIRED
        bkp_dir = fx.outdir / ".staging" / "run_orphan_rr" / "02_megahit" / ".backup"
        bkp_dir.mkdir(parents=True, exist_ok=True)
        (bkp_dir / "02_megahit_final_contigs").write_text(">bkp\nACGT\n", encoding="utf-8")
        done_mtime_before = (fx.outdir / ".checkpoints" / "02_megahit.done").stat().st_mtime_ns

        # 1. Direct output_cleanup.py restart CLI returns status=RECOVERY_REQUIRED and nonzero exit
        cln_proc = _run_py_cli(
            str(OUTPUT_CLEANUP_SCRIPT),
            "restart",
            "--outdir",
            str(fx.outdir),
            "--stage",
            "02_megahit",
            "--run-id",
            "run_cli_rst_rr",
            "--acquire-lock",
        )
        self.assertNotEqual(cln_proc.returncode, 0)
        cln_doc = json.loads(cln_proc.stdout)
        self.assertEqual(cln_doc["status"], "RECOVERY_REQUIRED", msg=cln_doc)
        self.assertFalse(cln_doc["restart_permitted"])
        self.assertFalse(cln_doc["restart_executed"])

        # 2. Full pipeline CLI --restart-from 02_megahit exits nonzero without invoking stage or recreating checkpoint
        p_rst = fx.run_cli(
            fx.base_exec_args() + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit", "--restart-from", "02_megahit"]
        )
        self.assertNotEqual(p_rst.returncode, 0)
        self.assertEqual(fx.stub_invocations(), [])
        self.assertEqual((fx.outdir / ".checkpoints" / "02_megahit.done").stat().st_mtime_ns, done_mtime_before)

    def test_05_cli_restart_proceeds_and_recreates_checkpoint_only_after_complete(self) -> None:
        fx = StubPipelineFixture(self.tmp_root / "rst_ok_fx")
        p1 = fx.run_cli(fx.base_exec_args() + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit"])
        self.assertEqual(p1.returncode, 0, msg=p1.stderr)
        fx.clear_stub_log()

        p_rst = fx.run_cli(
            fx.base_exec_args() + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit", "--restart-from", "02_megahit"]
        )
        self.assertEqual(p_rst.returncode, 0, msg=p_rst.stderr)
        self.assertEqual(fx.stub_invocations(), ["megahit"])
        self.assertTrue((fx.outdir / ".checkpoints" / "02_megahit.done").is_file())


# ==============================================================================
# 30. TestF09CR1LiteralMemberNames (5 methods)
# ==============================================================================


class TestF09CR1LiteralMemberNames(_TmpCleanupMixin):
    """F-09C-R1 H-11 / Section 7: Literal frozen member names with [ ] < > { }, spaces, Unicode, leading hyphens, and special files."""

    def test_01_literal_frozen_members_with_brackets_angles_braces_spaces_unicode_and_leading_hyphen(self) -> None:
        literal_names = (
            "sample[1].fa",
            "sample<1>.fa",
            "sample{1}.fa",
            "muestra ñ.fa",
            "-leading.fa",
        )
        for name in literal_names:
            with self.subTest(validate_literal_name=name):
                self.assertEqual(oc.validate_literal_frozen_member_name(name), name)

        with oc.F06RunLock(self.outdir, "run_lit_01") as lk:
            prep = op.prepare_stage_staging(str(self.outdir), "09_filter_mags", "run_lit_01", lock_obj=lk)
            stg_dir = Path(prep["plan"]["units"][0]["staged_path_abs"])
            stg_dir.mkdir(parents=True, exist_ok=True)
            manifest_rows = [
                "mag_id\tcompleteness\tcontamination\tmin_completeness\tmax_contamination\tretained\treason\tsource_path\toutput_path"
            ]
            for name in literal_names:
                (stg_dir / name).write_text(f">{name}\nACGTACGT\n", encoding="utf-8")
                stem = name[:-3]
                manifest_rows.append(
                    f"{stem}\t96.0\t1.0\t50\t10\ttrue\tretained\t/in/{name}\t{stg_dir}/{name}"
                )
            (stg_dir / "mag_filter_manifest.tsv").write_text("\n".join(manifest_rows) + "\n", encoding="utf-8")

            op.validate_staged_stage(str(self.outdir), "09_filter_mags", "run_lit_01", lock_obj=lk)
            op.publish_stage_units(str(self.outdir), "09_filter_mags", "run_lit_01", lock_obj=lk)
            op.publish_stage_checkpoints(
                str(self.outdir),
                "09_filter_mags",
                "run_lit_01",
                "stage=09_filter_mags\n",
                cleanup_completed_staging=True,
                lock_obj=lk,
            )

            for name in literal_names:
                self.assertTrue((self.outdir / "09_mags" / name).is_file(), f"Missing published {name}")

            req = oc.build_cleanup_request("run_lit_01", "execute", "stage-only", "09_filter_mags")
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
            self.assertEqual(res["status"], "COMPLETE", msg=res)
            self.assertFalse((self.outdir / "09_mags").exists())
            self.assertFalse((self.outdir / ".checkpoints" / "09_filter_mags.done").exists())
            self.assertFalse((self.outdir / ".checkpoints" / "09_filter_mags.config").exists())

    def test_02_declarative_path_expressions_continue_rejecting_unresolved_globs_and_placeholders(self) -> None:
        self._publish_stage_via_f09b("02_megahit", "run_lit_02")
        plan_doc = oc.plan_cleanup(
            str(self.outdir),
            oc.build_cleanup_request("run_lit_02", "plan", "stage-only", "02_megahit"),
        )
        unresolved_exprs = (
            "02_assembly/*.fa",
            "02_assembly/sample?.fa",
            "02_assembly/<sample>.fa",
            "02_assembly/contigs_<min_contig_len>.fa",
            "02_assembly/bins_<completeness>_<contamination>.fa",
            "02_assembly/part_<part>.fa",
            "02_assembly/<stage_or_sample>.fa",
        )
        for bad_rel in unresolved_exprs:
            with self.subTest(unresolved_declarative=bad_rel):
                m = copy.deepcopy(plan_doc["manifest"])
                m["entries"][1]["relative_path"] = bad_rel
                m["manifest_sha256"] = oc.compute_manifest_sha256(m)
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    oc.validate_cleanup_manifest(m, internal=True)

    def test_03_continues_rejecting_nul_slash_backslash_absolute_dot_dotdot_and_control_chars(self) -> None:
        bad_names = (
            "",
            ".",
            "..",
            "/abs.fa",
            "sub/file.fa",
            "sub\\file.fa",
            "nul\x00file.fa",
            "newline\nfile.fa",
            "cr\rfile.fa",
            "tab\tfile.fa",
            "ctrl\x1ffile.fa",
            "del\x7ffile.fa",
            "*.fa",
            "sample?.fa",
            "<sample>.fa",
        )
        for bad in bad_names:
            with self.subTest(bad_member_name=repr(bad)):
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    oc.validate_literal_frozen_member_name(bad, internal=False)
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    oc.validate_literal_frozen_member_name(bad, internal=True)

    def test_04_special_files_sockets_fifos_devices_and_hardlinks_fail_closed(self) -> None:
        with self.subTest("unix-domain-socket-blocked"):
            import socket
            sub_sock = self.tmp_root / "spec_sock"
            sub_sock.mkdir(parents=True, exist_ok=True)
            self._publish_stage_via_f09b("02_megahit", "run_sock", outdir=sub_sock)
            sock_path = sub_sock / "02_assembly" / "ipc.sock"
            s = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
            try:
                s.bind(str(sock_path))
                with oc.F06RunLock(sub_sock, "run_sock") as lk:
                    req = oc.build_cleanup_request("run_sock", "execute", "stage-only", "02_megahit")
                    res = oc.execute_cleanup(str(sub_sock), req, lock_obj=lk)
                self.assertEqual(res["status"], "BLOCKED", msg=res)
                self.assertEqual(res["operations_applied"], [])
                self.assertTrue(sock_path.exists())
            finally:
                s.close()

        with self.subTest("fifo-named-pipe-blocked"):
            sub_fifo = self.tmp_root / "spec_fifo"
            sub_fifo.mkdir(parents=True, exist_ok=True)
            self._publish_stage_via_f09b("02_megahit", "run_fifo", outdir=sub_fifo)
            fifo_path = sub_fifo / "02_assembly" / "pipe.fifo"
            os.mkfifo(fifo_path)
            with oc.F06RunLock(sub_fifo, "run_fifo") as lk:
                req = oc.build_cleanup_request("run_fifo", "execute", "stage-only", "02_megahit")
                res = oc.execute_cleanup(str(sub_fifo), req, lock_obj=lk)
            self.assertEqual(res["status"], "BLOCKED", msg=res)
            self.assertEqual(res["operations_applied"], [])
            self.assertTrue(fifo_path.exists())

        for dev_label, dev_mode in (("block-device", stat.S_IFBLK | 0o660), ("char-device", stat.S_IFCHR | 0o660)):
            with self.subTest(special_device=dev_label):
                sub_dev = self.tmp_root / f"spec_{dev_label}"
                sub_dev.mkdir(parents=True, exist_ok=True)
                self._publish_stage_via_f09b("02_megahit", "run_dev", outdir=sub_dev)
                dev_target = sub_dev / "02_assembly" / "fake_dev"
                dev_target.write_text("dev\n", encoding="utf-8")
                orig_lstat = os.lstat

                class _FakeModeStat:
                    def __init__(self, real_st: os.stat_result, mode_override: int) -> None:
                        self._real = real_st
                        self.st_mode = mode_override

                    def __getattr__(self, name: str) -> Any:
                        return getattr(self._real, name)

                def _lstat_dev(p: str, target_s: str = str(dev_target.resolve()), m: int = dev_mode) -> Any:
                    rst = orig_lstat(p)
                    if os.path.abspath(p) == target_s:
                        return _FakeModeStat(rst, m)
                    return rst

                with oc.F06RunLock(sub_dev, "run_dev") as lk:
                    req = oc.build_cleanup_request("run_dev", "execute", "stage-only", "02_megahit")
                    res = oc.execute_cleanup(
                        str(sub_dev),
                        req,
                        lock_obj=lk,
                        hooks=oc.CleanupHooks(lstat_fn=_lstat_dev),
                    )
                self.assertEqual(res["status"], "BLOCKED", msg=res)
                self.assertEqual(res["operations_applied"], [])

    def test_05_mount_points_and_device_changes_fail_closed_in_phase1_and_phase2(self) -> None:
        with self.subTest("phase1-mountpoint-blocked"):
            sub_m1 = self.tmp_root / "mnt_p1"
            sub_m1.mkdir(parents=True, exist_ok=True)
            self._publish_stage_via_f09b("02_megahit", "run_mnt1", outdir=sub_m1)
            asm_abs = str((sub_m1 / "02_assembly").resolve())
            with oc.F06RunLock(sub_m1, "run_mnt1") as lk:
                req = oc.build_cleanup_request("run_mnt1", "execute", "stage-only", "02_megahit")
                res = oc.execute_cleanup(
                    str(sub_m1),
                    req,
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(ismount_fn=lambda p: os.path.abspath(p) == asm_abs),
                )
            self.assertEqual(res["status"], "BLOCKED", msg=res)
            self.assertEqual(res["operations_applied"], [])

        with self.subTest("phase2-mountpoint-and-device-drift-fails-closed"):
            sub_m2 = self.tmp_root / "mnt_p2"
            sub_m2.mkdir(parents=True, exist_ok=True)
            self._publish_stage_via_f09b("02_megahit", "run_mnt2", outdir=sub_m2)
            asm_abs2 = str((sub_m2 / "02_assembly").resolve())
            in_phase2 = False

            def _enter_p2(step: str, _ctx: Dict[str, Any]) -> None:
                nonlocal in_phase2
                if step == "before-phase-2":
                    in_phase2 = True

            with oc.F06RunLock(sub_m2, "run_mnt2") as lk:
                req = oc.build_cleanup_request("run_mnt2", "execute", "stage-only", "02_megahit")
                res = oc.execute_cleanup(
                    str(sub_m2),
                    req,
                    lock_obj=lk,
                    hooks=oc.CleanupHooks(
                        before_step_hook=_enter_p2,
                        ismount_fn=lambda p: in_phase2 and os.path.abspath(p) == asm_abs2,
                    ),
                )
            self.assertEqual(res["status"], "FAILED_PARTIAL", msg=res)
            self.assertTrue((sub_m2 / "02_assembly" / "final.contigs.fa").is_file())


# ==============================================================================
# 31. TestF09CR2InfrastructureRegressions (8 methods)
# ==============================================================================


class TestF09CR2InfrastructureRegressions(_TmpCleanupMixin):
    """F-09C-R2 focused regressions: F09CR2-F06-01..04 and F09CR2-PYC-01..04 (/tmp fixtures only)."""

    @staticmethod
    def _repo_bytecode_snapshot() -> Dict[str, Dict[str, Any]]:
        snap: Dict[str, Dict[str, Any]] = {}
        for root, dirnames, filenames in os.walk(str(REPO_ROOT), topdown=True, followlinks=False):
            if ".git" in dirnames:
                dirnames.remove(".git")
            dirnames.sort()
            filenames.sort()
            for name in dirnames + filenames:
                full = Path(root) / name
                rel = str(full.relative_to(REPO_ROOT))
                if "__pycache__" in rel.split(os.sep) or rel.endswith((".pyc", ".pyo")):
                    st = os.lstat(full)
                    is_reg = stat.S_ISREG(st.st_mode)
                    snap[rel] = {
                        "type": "file" if is_reg else ("dir" if stat.S_ISDIR(st.st_mode) else "other"),
                        "size": st.st_size,
                        "mtime_ns": st.st_mtime_ns,
                        "sha256": _sha256_file(full) if is_reg else "",
                    }
        return snap

    def _assert_bytecode_unchanged(
        self,
        before: Dict[str, Dict[str, Any]],
        after: Dict[str, Dict[str, Any]],
        context: str = "",
    ) -> None:
        self.assertEqual(
            set(before.keys()),
            set(after.keys()),
            f"Bytecode paths added or removed ({context}): added={set(after) - set(before)}, removed={set(before) - set(after)}",
        )
        for rel_path, b_meta in before.items():
            a_meta = after[rel_path]
            self.assertEqual(b_meta["type"], a_meta["type"], f"Bytecode type changed for {rel_path} ({context})")
            self.assertEqual(b_meta["size"], a_meta["size"], f"Bytecode size changed for {rel_path} ({context})")
            self.assertEqual(b_meta["sha256"], a_meta["sha256"], f"Bytecode SHA-256 changed for {rel_path} ({context})")
            self.assertEqual(
                b_meta["mtime_ns"], a_meta["mtime_ns"], f"Bytecode mtime_ns changed for {rel_path} ({context})"
            )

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
    def _terminate_process_group(cls, proc: subprocess.Popen[str], release_marker: Optional[Path] = None) -> None:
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
            kill_deadline = time.monotonic() + 2.0
            while time.monotonic() < kill_deadline:
                if not cls._live_pids_in_pgid(pgid):
                    break
                time.sleep(0.02)
        if proc.stdout is not None:
            proc.stdout.close()
        if proc.stderr is not None:
            proc.stderr.close()

    def test_01_f09cr2_f06_01_artificial_startup_delay_observable_markers_synchronization(self) -> None:
        """F09CR2-F06-01: Original F-06 cache-lock case with artificial startup delay driven by observable markers."""
        fx = StubPipelineFixture(self.tmp_root / "f06_01_fx")
        outdir_a = fx.root / "outdir_a"
        outdir_b = fx.root / "outdir_b"
        cache_a = outdir_a / "00_inputs" / "external_bins"
        cache_a.mkdir(parents=True, exist_ok=True)
        lock_a = cache_a / ".cache.lock"

        entered = fx.root / "holder_entered.marker"
        lock_held = fx.root / "holder_lock_held.marker"
        release = fx.root / "holder_release.marker"
        completed = fx.root / "holder_completed.marker"

        flock_bin = shutil.which("flock")
        self.assertIsNotNone(flock_bin)

        holder_script = (
            "set -euo pipefail\n"
            "sleep 0.25\n"
            f': > "{entered}"\n'
            f'exec {{lock_fd}}>>"{lock_a}"\n'
            f'"{flock_bin}" -x "${{lock_fd}}"\n'
            f'if "{flock_bin}" -n "{lock_a}" true 2>/dev/null; then\n'
            '    echo "Lock ownership check failed" >&2\n'
            "    exit 91\n"
            "fi\n"
            f': > "{lock_held}"\n'
            f'while [[ ! -f "{release}" ]]; do\n'
            "    sleep 0.05\n"
            "done\n"
            f': > "{completed}"\n'
        )

        holder = subprocess.Popen(
            ["bash", "-c", holder_script],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(fx.root),
            env=_build_protected_child_env(fx.build_env()),
            start_new_session=True,
        )
        try:
            self._wait_for_marker(entered, holder, "entered")
            self._wait_for_marker(lock_held, holder, "lock-held")

            rb = fx.run_cli(
                fx.base_exec_args(outdir=outdir_b) + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit"]
            )
            self.assertEqual(rb.returncode, 0, rb.stderr)
            self.assertTrue((outdir_b / ".checkpoints" / "02_megahit.done").is_file())
            self.assertIsNone(holder.poll())
            self.assertFalse(completed.exists())

            release.write_text("release\n", encoding="utf-8")
            self._wait_for_marker(completed, holder, "completed")
            h_out, h_err = holder.communicate(timeout=10.0)
            self.assertEqual(holder.returncode, 0, f"Holder failed:\n{h_out}\n{h_err}")
        finally:
            self._terminate_process_group(holder, release_marker=release)

        self.assertEqual(
            subprocess.run(
                [str(flock_bin), "-n", str(lock_a), "true"],
                env=_build_protected_child_env(),
            ).returncode,
            0,
        )

    def test_02_f09cr2_f06_02_same_outdir_contention_exclusion(self) -> None:
        """F09CR2-F06-02: Two processes target the same OUTDIR; owner proceeds and contender fails on lock."""
        fx = StubPipelineFixture(self.tmp_root / "f06_02_fx")
        out_same = fx.root / "outdir_same"
        entered = fx.root / "owner_entered.marker"
        lock_held = fx.root / "owner_lock_held.marker"
        release = fx.root / "owner_release.marker"
        completed = fx.root / "owner_completed.marker"

        orig_megahit = (fx.stub_bin / "megahit").read_text(encoding="utf-8")
        hook = (
            'if [[ "${1:-}" != "--version" && "${1:-}" != "-v" ]]; then\n'
            f'    : > "{entered}"\n'
            f'    if [[ -f "{out_same}/.metanexus-run.lock" ]]; then\n'
            f'        : > "{lock_held}"\n'
            "    fi\n"
            f'    while [[ ! -f "{release}" ]]; do sleep 0.05; done\n'
            f'    : > "{completed}"\n'
            "fi\n"
        )
        m_lines = orig_megahit.splitlines(keepends=True)
        (fx.stub_bin / "megahit").write_text("".join(m_lines[:2]) + hook + "".join(m_lines[2:]), encoding="utf-8")
        (fx.stub_bin / "megahit").chmod(0o755)

        args = fx.base_exec_args(outdir=out_same) + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit"]
        owner = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + args,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(fx.root),
            env=_build_protected_child_env(fx.build_env()),
            start_new_session=True,
        )
        try:
            self._wait_for_marker(entered, owner, "owner-entered")
            self._wait_for_marker(lock_held, owner, "owner-lock-held")

            contender = fx.run_cli(args)
            self.assertEqual(contender.returncode, 1, contender.stderr)
            self.assertTrue(
                "currently owns" in contender.stderr or "Contention on output directory" in contender.stderr,
                f"Unexpected contender stderr: {contender.stderr}",
            )
            self.assertFalse((out_same / ".checkpoints" / "02_megahit.done").exists())

            release.write_text("release\n", encoding="utf-8")
            self._wait_for_marker(completed, owner, "owner-completed")
            o_out, o_err = owner.communicate(timeout=30.0)
            self.assertEqual(owner.returncode, 0, f"Owner failed:\n{o_out}\n{o_err}")
            self.assertTrue((out_same / ".checkpoints" / "02_megahit.done").is_file())
        finally:
            self._terminate_process_group(owner, release_marker=release)

        flock_bin = shutil.which("flock")
        self.assertIsNotNone(flock_bin)
        self.assertEqual(
            subprocess.run(
                [str(flock_bin), "-n", str(out_same / ".metanexus-run.lock"), "true"],
                env=_build_protected_child_env(),
            ).returncode,
            0,
        )

    def test_03_f09cr2_f06_03_independent_outdir_concurrent_execution(self) -> None:
        """F09CR2-F06-03: Processes targeting independent OUTDIR values execute concurrently without blocking."""
        fx = StubPipelineFixture(self.tmp_root / "f06_03_fx")
        out_1 = fx.root / "outdir_indep_1"
        out_2 = fx.root / "outdir_indep_2"

        entered_1 = fx.root / "p1_entered.marker"
        lock_held_1 = fx.root / "p1_lock_held.marker"
        release_1 = fx.root / "p1_release.marker"
        completed_1 = fx.root / "p1_completed.marker"

        entered_2 = fx.root / "p2_entered.marker"
        lock_held_2 = fx.root / "p2_lock_held.marker"
        release_2 = fx.root / "p2_release.marker"
        completed_2 = fx.root / "p2_completed.marker"

        orig_megahit = (fx.stub_bin / "megahit").read_text(encoding="utf-8")
        hook = (
            'if [[ "${1:-}" != "--version" && "${1:-}" != "-v" ]]; then\n'
            '    if [[ -n "${F09CR2_MARKER_PREFIX:-}" ]]; then\n'
            '        : > "${F09CR2_MARKER_PREFIX}_entered.marker"\n'
            '        : > "${F09CR2_MARKER_PREFIX}_lock_held.marker"\n'
            '        while [[ ! -f "${F09CR2_MARKER_PREFIX}_release.marker" ]]; do sleep 0.05; done\n'
            '        : > "${F09CR2_MARKER_PREFIX}_completed.marker"\n'
            "    fi\n"
            "fi\n"
        )
        m_lines = orig_megahit.splitlines(keepends=True)
        (fx.stub_bin / "megahit").write_text("".join(m_lines[:2]) + hook + "".join(m_lines[2:]), encoding="utf-8")
        (fx.stub_bin / "megahit").chmod(0o755)

        args_1 = fx.base_exec_args(outdir=out_1) + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit"]
        args_2 = fx.base_exec_args(outdir=out_2) + ["--no-fastp", "--no-kraken2", "--stop-after", "02_megahit"]

        p1 = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + args_1,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(fx.root),
            env=_build_protected_child_env(fx.build_env(extra_env={"F09CR2_MARKER_PREFIX": str(fx.root / "p1")})),
            start_new_session=True,
        )
        p2 = subprocess.Popen(
            ["bash", str(SCRIPT_PATH)] + args_2,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(fx.root),
            env=_build_protected_child_env(fx.build_env(extra_env={"F09CR2_MARKER_PREFIX": str(fx.root / "p2")})),
            start_new_session=True,
        )
        try:
            self._wait_for_marker(entered_1, p1, "p1-entered")
            self._wait_for_marker(lock_held_1, p1, "p1-lock-held")
            self._wait_for_marker(entered_2, p2, "p2-entered")
            self._wait_for_marker(lock_held_2, p2, "p2-lock-held")

            release_1.write_text("release\n", encoding="utf-8")
            release_2.write_text("release\n", encoding="utf-8")
            self._wait_for_marker(completed_1, p1, "p1-completed")
            self._wait_for_marker(completed_2, p2, "p2-completed")

            out1_s, err1_s = p1.communicate(timeout=30.0)
            out2_s, err2_s = p2.communicate(timeout=30.0)
            self.assertEqual(p1.returncode, 0, f"p1 failed:\n{out1_s}\n{err1_s}")
            self.assertEqual(p2.returncode, 0, f"p2 failed:\n{out2_s}\n{err2_s}")
            self.assertTrue((out_1 / ".checkpoints" / "02_megahit.done").is_file())
            self.assertTrue((out_2 / ".checkpoints" / "02_megahit.done").is_file())
        finally:
            self._terminate_process_group(p1, release_marker=release_1)
            self._terminate_process_group(p2, release_marker=release_2)

    def test_04_f09cr2_f06_04_forced_assertion_failure_terminates_process_group_and_prevents_delayed_writes(self) -> None:
        """F09CR2-F06-04: Forced assertion failure after child startup cleans up process group with 3.5s observation window."""
        sub_dir = self.tmp_root / "f06_04_lifecycle"
        sub_dir.mkdir(parents=True, exist_ok=True)
        lock_file = sub_dir / ".cache.lock"
        entered = sub_dir / "entered.marker"
        lock_held = sub_dir / "lock_held.marker"
        release = sub_dir / "release.marker"
        delayed_file = self.tmp_root / "delayed_after_teardown.txt"

        flock_bin = shutil.which("flock")
        self.assertIsNotNone(flock_bin)

        child_script = (
            "set -euo pipefail\n"
            'trap "kill $(jobs -p) 2>/dev/null || true; wait 2>/dev/null || true; exit 143" TERM INT\n'
            f': > "{entered}"\n'
            f'exec {{lock_fd}}>>"{lock_file}"\n'
            f'"{flock_bin}" -x "${{lock_fd}}"\n'
            f': > "{lock_held}"\n'
            f'PYTHONDONTWRITEBYTECODE=1 "{sys.executable}" -B -c '
            f'"import pathlib, time; time.sleep(1.5); pathlib.Path({str(delayed_file)!r}).write_text(\'x\')" &\n'
            f'while [[ ! -f "{release}" ]]; do sleep 0.05; done\n'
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
                env=_build_protected_child_env(),
                start_new_session=True,
            )
            try:
                child_pid = holder.pid
                child_pgid = os.getpgid(child_pid)
                self._wait_for_marker(entered, holder, "child-entered")
                self._wait_for_marker(lock_held, holder, "child-lock-held")
                raise AssertionError("forced assertion failure after child startup")
            finally:
                self._terminate_process_group(holder)
                shutil.rmtree(sub_dir)

        self.assertGreater(child_pid, 0)
        with self.assertRaises(ProcessLookupError):
            os.kill(child_pid, 0)
        self.assertEqual(self._live_pids_in_pgid(child_pgid), [])
        with self.assertRaises(ProcessLookupError):
            os.killpg(child_pgid, 0)

        # Post-teardown observation window (3.5 seconds, satisfying the 3-5s requirement)
        obs_deadline = time.monotonic() + 3.5
        while time.monotonic() < obs_deadline:
            self.assertFalse(delayed_file.exists(), "Descendant process created delayed file after teardown")
            self.assertFalse(sub_dir.exists(), "Descendant process recreated fixture directory after teardown")
            time.sleep(0.1)

    def test_05_f09cr2_pyc_01_static_inventory_of_repository_python_launches(self) -> None:
        """F09CR2-PYC-01: Static inventory verifies every Category-A Python launch has -B and explicit environment."""
        copy_root = self.tmp_root / "pyc01_static_inventory"
        copy_root.mkdir(parents=True, exist_ok=True)

        # 1. Makefile audit
        mk_copy = copy_root / "Makefile"
        shutil.copy2(REPO_ROOT / "Makefile", mk_copy)
        mk_text = mk_copy.read_text(encoding="utf-8")
        self.assertIn("export PYTHONDONTWRITEBYTECODE := 1", mk_text)
        for line_no, raw_line in enumerate(mk_text.splitlines(), 1):
            stripped = raw_line.strip()
            if not stripped or stripped.startswith("#") or stripped.startswith("PYTHON"):
                continue
            if "python3" in stripped or "$(PYTHON)" in stripped:
                self.assertIn("-B", stripped, f"Makefile:{line_no} missing -B: {stripped}")
                self.assertIn(
                    "PYTHONDONTWRITEBYTECODE=1",
                    stripped,
                    f"Makefile:{line_no} missing explicit PYTHONDONTWRITEBYTECODE=1: {stripped}",
                )

        # 2. run_metagenomics_pipeline.sh audit
        sh_copy = copy_root / "run_metagenomics_pipeline.sh"
        shutil.copy2(SCRIPT_PATH, sh_copy)
        sh_text = sh_copy.read_text(encoding="utf-8")
        self.assertIn("export PYTHONDONTWRITEBYTECODE=1", sh_text.splitlines()[:40])
        protected_script_refs = (
            "${PIPELINE_SCRIPTS_DIR}/resolve_config.py",
            "${PIPELINE_SCRIPTS_DIR}/inspect_versions.py",
            "${PIPELINE_SCRIPTS_DIR}/execution_plan.py",
            "${OUTPUT_PUBLICATION_SCRIPT}",
            "${OUTPUT_CLEANUP_SCRIPT}",
            "${WRITE_DISK_SPACE_REPORT}",
            "${BENCHMARK_WRITER}",
            "${b_writer}",
            "${WRITE_ERROR_RECORD}",
            "${SUMMARY_GENERATOR}",
            "${_rei_helper}",
            "${_rei_decoder}",
        )
        for line_no, raw_line in enumerate(sh_text.splitlines(), 1):
            stripped = raw_line.strip()
            if stripped.startswith("#") or "python3" not in stripped:
                continue
            if any(ref in stripped for ref in protected_script_refs):
                self.assertIn("python3 -B", stripped, f"run_metagenomics_pipeline.sh:{line_no} missing -B: {stripped}")

        # 3. tests/**/*.py AST audit for sys.executable and subprocess calls in F-09 modules
        documented_cat_c = {"tests/unit/test_inspect_versions_unit.py"}
        f09_test_modules = {
            "tests/test_f09_output_registry.py",
            "tests/test_f09_staging_publication.py",
            "tests/test_f09_cleanup_restart.py",
        }
        classified_count = 0
        for rel_p in sorted(p.relative_to(REPO_ROOT) for p in (REPO_ROOT / "tests").rglob("*.py")):
            rel_str = str(rel_p)
            dst = copy_root / rel_str
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(REPO_ROOT / rel_p, dst)
            src_text = dst.read_text(encoding="utf-8")
            tree = ast.parse(src_text, filename=str(dst))
            for node in ast.walk(tree):
                if (
                    isinstance(node, ast.List)
                    and node.elts
                    and isinstance(node.elts[0], ast.Attribute)
                    and node.elts[0].attr == "executable"
                    and isinstance(node.elts[0].value, ast.Name)
                    and node.elts[0].value.id == "sys"
                ):
                    classified_count += 1
                    if rel_str in documented_cat_c:
                        self.assertGreaterEqual(len(node.elts), 2)
                        self.assertTrue(
                            isinstance(node.elts[1], ast.Constant) and node.elts[1].value == "-c",
                            f"Unexpected Category-C launch in {rel_str}:{node.lineno}",
                        )
                    else:
                        self.assertGreaterEqual(len(node.elts), 2, f"{rel_str}:{node.lineno} bare [sys.executable]")
                        second = node.elts[1]
                        self.assertTrue(
                            isinstance(second, ast.Constant) and second.value == "-B",
                            f"{rel_str}:{node.lineno} Category-A launch missing '-B' after sys.executable",
                        )
                if (
                    rel_str == "tests/test_f09_cleanup_restart.py"
                    and isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)
                    and isinstance(node.func.value, ast.Name)
                    and node.func.value.id == "subprocess"
                    and node.func.attr in {"run", "Popen", "check_call", "check_output"}
                ):
                    kw_names = {kw.arg for kw in node.keywords if kw.arg is not None}
                    self.assertIn(
                        "env",
                        kw_names,
                        f"{rel_str}:{node.lineno} subprocess.{node.func.attr} must pass explicit env=",
                    )
            if rel_str in f09_test_modules:
                self.assertIn('["PYTHONDONTWRITEBYTECODE"] = "1"', src_text)

        self.assertGreaterEqual(classified_count, 20)

    def test_06_f09cr2_pyc_02_f09c_suite_without_ambient_pythondontwritebytecode(self) -> None:
        """F09CR2-PYC-02: Run F-09C suite classes without ambient PYTHONDONTWRITEBYTECODE and verify zero bytecode mutation."""
        before = self._repo_bytecode_snapshot()
        env_no_ambient = os.environ.copy()
        env_no_ambient.pop("PYTHONDONTWRITEBYTECODE", None)
        self.assertNotIn("PYTHONDONTWRITEBYTECODE", env_no_ambient)

        target_classes = [
            "tests.test_f09_cleanup_restart.TestF09CRequestSchemaAndEnumSeparation",
            "tests.test_f09_cleanup_restart.TestF09CRepositoryPreservation",
            "tests.test_f09_cleanup_restart.TestF09CR1DirFdContainment",
            "tests.test_f09_cleanup_restart.TestF09CR1CleanupIdExclusivity",
            "tests.test_f09_cleanup_restart.TestF09CR1OwnershipBinding",
            "tests.test_f09_cleanup_restart.TestF09CR1SingleDeletionAuthority",
            "tests.test_f09_cleanup_restart.TestF09CR1EmptyClosure",
            "tests.test_f09_cleanup_restart.TestF09CR1ContractRestoration",
            "tests.test_f09_cleanup_restart.TestF09CR1MutationGuards",
            "tests.test_f09_cleanup_restart.TestF09CR1LiteralMemberNames",
        ]
        proc = subprocess.run(
            [sys.executable, "-B", "-m", "unittest", "-v", *target_classes],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            env=env_no_ambient,
        )
        self.assertEqual(proc.returncode, 0, f"F-09C no-ambient run failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
        after = self._repo_bytecode_snapshot()
        self._assert_bytecode_unchanged(before, after, context="F09CR2-PYC-02")

    def test_07_f09cr2_pyc_03_principal_python_helpers_without_ambient_protection(self) -> None:
        """F09CR2-PYC-03: Run output_cleanup, output_publication, execution_plan CLIs and _run_py_cli without ambient protection."""
        before = self._repo_bytecode_snapshot()
        env_no_ambient = os.environ.copy()
        env_no_ambient.pop("PYTHONDONTWRITEBYTECODE", None)
        self.assertNotIn("PYTHONDONTWRITEBYTECODE", env_no_ambient)

        cli_invocations = [
            ("output_cleanup", [str(OUTPUT_CLEANUP_SCRIPT), "plan", "--outdir", str(self.outdir), "--stage", "02_megahit", "--run-id", "run_pyc03"]),
            ("output_publication", [str(OUTPUT_PUB_SCRIPT), "inspect", "--outdir", str(self.outdir), "--stage", "02_megahit", "--run-id", "run_pyc03"]),
            ("execution_plan", [str(EXECUTION_PLAN_SCRIPT), "output-registry", "--format", "json"]),
        ]
        for label, cmd_args in cli_invocations:
            with self.subTest(helper=label):
                proc = subprocess.run(
                    [sys.executable, "-B", *cmd_args],
                    cwd=str(REPO_ROOT),
                    capture_output=True,
                    text=True,
                    env=env_no_ambient,
                )
                self.assertEqual(proc.returncode, 0, f"{label} CLI failed:\n{proc.stderr}")

        with mock.patch.dict(os.environ, {}, clear=False):
            os.environ.pop("PYTHONDONTWRITEBYTECODE", None)
            self.assertNotIn("PYTHONDONTWRITEBYTECODE", os.environ)
            p_helper = _run_py_cli(
                str(OUTPUT_CLEANUP_SCRIPT),
                "plan",
                "--outdir",
                str(self.outdir),
                "--stage",
                "02_megahit",
                "--run-id",
                "run_pyc03_helper",
            )
            self.assertEqual(p_helper.returncode, 0, p_helper.stderr)

        after = self._repo_bytecode_snapshot()
        self._assert_bytecode_unchanged(before, after, context="F09CR2-PYC-03")

    def test_08_f09cr2_pyc_04_child_env_override_forces_pythondontwritebytecode_to_one(self) -> None:
        """F09CR2-PYC-04: Supplying a child environment that omits or changes PYTHONDONTWRITEBYTECODE forces final value to '1'."""
        before = self._repo_bytecode_snapshot()
        override_cases: List[Tuple[str, Optional[Dict[str, Any]]]] = [
            ("none-dict", None),
            ("empty-dict", {}),
            ("omitted-key", {"PYTHONDONTWRITEBYTECODE": None}),
            ("zero-value", {"PYTHONDONTWRITEBYTECODE": "0"}),
            ("empty-string", {"PYTHONDONTWRITEBYTECODE": ""}),
            ("false-string", {"PYTHONDONTWRITEBYTECODE": "false"}),
        ]
        probe_code = (
            "import json, os, sys; "
            "import scripts.output_cleanup as oc; "
            "print(json.dumps({'env': os.environ.get('PYTHONDONTWRITEBYTECODE'), "
            "'dont_write_bytecode': sys.dont_write_bytecode, "
            "'version': oc.PIPELINE_VERSION}))"
        )
        for label, bad_env in override_cases:
            with self.subTest(override_case=label):
                built = _build_protected_child_env(bad_env)
                self.assertEqual(built.get("PYTHONDONTWRITEBYTECODE"), "1")
                proc = _run_py_cli("-c", probe_code, extra_env=bad_env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                payload = json.loads(proc.stdout.strip())
                self.assertEqual(payload["env"], "1")
                self.assertTrue(payload["dont_write_bytecode"])
                self.assertEqual(payload["version"], "0.3.2")

        after = self._repo_bytecode_snapshot()
        self._assert_bytecode_unchanged(before, after, context="F09CR2-PYC-04")


if __name__ == "__main__":
    unittest.main()
