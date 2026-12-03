#!/usr/bin/env python3
"""Focused MetaNexus F-08 stage-graph, applicability, and execution-range tests."""

from __future__ import annotations

import copy
import gzip
import json
import os
import random
import shutil
import struct
import subprocess
import sys
import tempfile
import time
import tracemalloc
import unittest
import zlib
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from unittest import mock

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = REPO_ROOT / "run_metagenomics_pipeline.sh"
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import execution_plan  # noqa: E402
from tests.test_execution_checkpoint_cycle import StubPipelineFixture  # noqa: E402


def _run_repo_python_subprocess(
    *args: str,
    cwd: Path | str = REPO_ROOT,
    input_text: Optional[str] = None,
    env_extra: Optional[Dict[str, str]] = None,
) -> subprocess.CompletedProcess[str]:
    """Centralized repository Python subprocess helper enforcing -B and PYTHONDONTWRITEBYTECODE=1."""
    env = dict(os.environ)
    if env_extra:
        env.update(env_extra)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run(
        [sys.executable, "-B", *args],
        input=input_text,
        capture_output=True,
        text=True,
        cwd=str(cwd),
        env=env,
    )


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

REQUIRED_REGISTRY_FIELDS = (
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

REQUIRED_ORTHOGONAL_FIELDS = (
    "enabled",
    "applicability",
    "range_status",
    "planned_action",
    "reason_code",
    "blocked_by",
    "direct_dependencies",
    "checkpoint_status",
    "input_status",
    "runtime_status",
    "database_status",
)


def _run_plan_json(
    fixture: StubPipelineFixture,
    extra_args: List[str],
    *,
    strict_plan: bool = False,
    extra_env: Optional[Dict[str, str]] = None,
) -> tuple[subprocess.CompletedProcess[str], Optional[dict]]:
    args = [
        "--plan",
        "--plan-format",
        "json",
        "--kraken2-db",
        str(fixture.kraken_db),
        "--checkm2-db",
        str(fixture.checkm2_db),
        "--outdir",
        str(fixture.outdir),
        "--engine",
        "mamba",
        "--threads",
        "2",
        "--memory",
        "4",
        "--tmpdir",
        str(fixture.tmpdir),
    ]
    if "--clean-reads-dir" not in extra_args and "--reads-dir" not in extra_args and "-r" not in extra_args:
        args.extend(["--reads-dir", str(fixture.reads_dir)])
    if strict_plan:
        args.append("--strict-plan")
    args.extend(extra_args)
    res = fixture.run_cli(args, extra_env=extra_env)
    doc = json.loads(res.stdout) if res.stdout.strip().startswith("{") else None
    return res, doc


def _stage_map(doc: dict) -> Dict[str, dict]:
    return {entry["stage_id"]: entry for entry in doc["plan"]}


def _write_clean_reads_dir(directory: Path, sample_id: str = "sample1") -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    import gzip

    for mate in ("R1", "R2"):
        with gzip.open(directory / f"{sample_id}_clean_{mate}.fastq.gz", "wt", encoding="utf-8") as fh:
            fh.write(f"@{sample_id}_read1/1\nACGTACGTACGTACGT\n+\nFFFFFFFFFFFFFFFF\n")
    return directory


def _write_valid_assembly(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f">sample1Ck141_1 flag=1 multi=2.0 len=2400\n{'ACGT' * 600}\n", encoding="utf-8")
    return path


def _write_valid_bins_dir(directory: Path) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "bin_01.fa").write_text(f">bin01_ctg1\n{'ACGT' * 400}\n", encoding="utf-8")
    return directory


class TestF08StageRegistry(unittest.TestCase):
    """Authoritative stage registry and Bash/Python structural parity."""

    def test_python_registry_completeness_and_topological_order(self) -> None:
        self.assertEqual(execution_plan.STAGE_IDS, EXPECTED_STAGE_ORDER)
        registry = execution_plan.AUTHORITATIVE_STAGE_REGISTRY
        self.assertEqual([row["stage_id"] for row in registry], EXPECTED_STAGE_ORDER)
        self.assertEqual([row["display_order"] for row in registry], list(range(1, 17)))
        order_by_id = {row["stage_id"]: row["display_order"] for row in registry}
        for row in registry:
            for field in REQUIRED_REGISTRY_FIELDS:
                self.assertIn(field, row)
            for dep in row["direct_functional_dependencies"]:
                self.assertIn(dep, order_by_id)
                self.assertLess(order_by_id[dep], row["display_order"])
        execution_plan.validate_stage_registry(registry)

    def test_bash_emitted_registry_matches_python_authoritative_registry(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            script = (
                'set -euo pipefail; '
                'script_path="$1"; shift; '
                'source "${script_path}" "$@"; '
                'init_stage_registry; '
                'emit_bash_stage_registry_tsv'
            )
            proc = subprocess.run(
                [
                    "bash",
                    "-c",
                    script,
                    "bash",
                    str(SCRIPT_PATH),
                    "--engine",
                    "mamba",
                    "--reads-dir",
                    str(fix.reads_dir),
                    "--outdir",
                    str(fix.outdir),
                    "--plan",
                ],
                capture_output=True,
                text=True,
                cwd=str(REPO_ROOT),
                env=fix.build_env(),
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            execution_plan.validate_registry_parity(proc.stdout)


class TestF08GraphValidation(unittest.TestCase):
    """Registry corruption, cycles, orphans, and invalid reason codes fail with exit code 3."""

    def _run_registry_case(self, mutate_fn) -> None:
        reg = copy.deepcopy(execution_plan.AUTHORITATIVE_STAGE_REGISTRY)
        mutate_fn(reg)
        with self.assertRaises(execution_plan.ExecutionPlanInternalError):
            execution_plan.validate_stage_registry(reg)

    def test_rejects_duplicate_stage_ids(self) -> None:
        def mutate(reg):
            reg[1]["stage_id"] = reg[0]["stage_id"]
        self._run_registry_case(mutate)

    def test_rejects_duplicate_or_gap_display_order(self) -> None:
        def mutate(reg):
            reg[1]["display_order"] = reg[0]["display_order"]
        self._run_registry_case(mutate)

    def test_rejects_unknown_dependency(self) -> None:
        def mutate(reg):
            reg[2]["direct_functional_dependencies"].append("99_nonexistent")
        self._run_registry_case(mutate)

    def test_rejects_self_dependency(self) -> None:
        def mutate(reg):
            reg[2]["direct_functional_dependencies"].append(reg[2]["stage_id"])
        self._run_registry_case(mutate)

    def test_rejects_dependency_cycle(self) -> None:
        def mutate(reg):
            reg[0]["direct_functional_dependencies"].append("12c_run_overview")
        self._run_registry_case(mutate)

    def test_rejects_missing_execution_function(self) -> None:
        def mutate(reg):
            reg[0]["execution_function"] = ""
        self._run_registry_case(mutate)

    def test_rejects_orphan_checkpoint_and_unknown_external_owner(self) -> None:
        valid_tsv = "\n".join(
            [
                "\t".join(
                    [
                        "STAGE",
                        row["stage_id"],
                        str(row["display_order"]),
                        row["execution_function"],
                        row["enable_state_source"],
                        row["applicability_resolver"],
                        ",".join(row["direct_functional_dependencies"]) or "none",
                        ",".join(row["alternative_input_sources"]) or "none",
                        ",".join(row["required_product_kinds"]) or "none",
                        row["runtime_requirement"],
                        row["database_requirement"],
                        "true" if row["checkpoint_support"] else "false",
                        row["direct_external_input_kind"],
                    ]
                )
                for row in execution_plan.AUTHORITATIVE_STAGE_REGISTRY
            ]
        )
        with self.assertRaises(execution_plan.ExecutionPlanInternalError):
            execution_plan.validate_registry_parity(valid_tsv + "\nCKPT\t99_orphan_stage\n")
        with self.assertRaises(execution_plan.ExecutionPlanInternalError):
            execution_plan.validate_registry_parity(valid_tsv + "\nEXT_OWNER\tbins_dir\t99_unknown\n")
        cli_proc = _run_repo_python_subprocess(
            str(REPO_ROOT / "scripts" / "execution_plan.py"),
            "validate-registry",
            "--input",
            "-",
            input_text=valid_tsv + "\nCKPT\t99_orphan_stage\n",
        )
        self.assertEqual(cli_proc.returncode, 3, cli_proc.stderr)

    def test_rejects_unknown_reason_code(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            res, doc = _run_plan_json(fix, ["--stop-after", "01_fastp"])
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            doc["plan"][0]["reason_code"] = "totally-unknown-reason-code"
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_execution_plan(doc)

    def test_bash_graph_validation_failure_exits_3_without_creating_outdir(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            # Inject an extra orphan checkpoint ID into Bash environment via wrapper sourced before main
            cmd = (
                f'set -euo pipefail; '
                f'export STAGE_REG_EXTRA_CKPT_IDS="99_orphan_stage"; '
                f'exec bash "{SCRIPT_PATH}" --plan --reads-dir "{fix.reads_dir}" '
                f'--outdir "{fix.outdir}" --kraken2-db "{fix.kraken_db}"'
            )
            proc = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True, env=fix.build_env())
            self.assertEqual(proc.returncode, 3, proc.stderr)
            self.assertFalse(fix.outdir.exists())


class TestF08StartFrom(unittest.TestCase):
    """Inclusive --start-from contract, invalid IDs (exit 2), and prior-stage validation."""

    def test_invalid_or_ambiguous_or_legacy_start_from_exits_2_no_outdir(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            for bad_id in ("nonexistent_stage", "05", "12", "binning", "05_binning", "summary", "12_summary"):
                with self.subTest(start_from=bad_id):
                    for mode_args in (["--plan"], ["--dry-run"], []):
                        res = fix.run_cli(
                            fix.base_exec_args() + ["--start-from", bad_id] + mode_args
                        )
                        self.assertEqual(res.returncode, 2, f"{bad_id} {mode_args}: {res.stderr}")
                        self.assertIn("01_fastp", res.stderr)
                        self.assertFalse(fix.outdir.exists())

    def test_start_after_stop_exits_2_no_outdir(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            for mode_args in (["--plan"], ["--dry-run"]):
                res = fix.run_cli(
                    fix.base_exec_args()
                    + ["--start-from", "04_mapping", "--stop-after", "02_megahit"]
                    + mode_args
                )
                self.assertEqual(res.returncode, 2, res.stderr)
                self.assertFalse(fix.outdir.exists())

    def test_start_equals_stop_keeps_single_ordinal_stage_in_range(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            clean_dir = _write_clean_reads_dir(fix.root / "clean_reads")
            res, doc = _run_plan_json(
                fix,
                [
                    "--clean-reads-dir",
                    str(clean_dir),
                    "--start-from",
                    "02_megahit",
                    "--stop-after",
                    "02_megahit",
                ],
                strict_plan=True,
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            by_id = _stage_map(doc)
            self.assertEqual(by_id["02_megahit"]["range_status"], "in-range")
            self.assertEqual(by_id["02_megahit"]["planned_action"], "run")
            for sid in ("01_fastp", "03_kraken2"):
                self.assertEqual(by_id[sid]["range_status"], "before-start")
                self.assertEqual(by_id[sid]["planned_action"], "out-of-range")
                self.assertFalse(by_id[sid]["required"])
            for sid in EXPECTED_STAGE_ORDER[3:]:
                self.assertEqual(by_id[sid]["range_status"], "after-stop")
                self.assertEqual(by_id[sid]["planned_action"], "out-of-range")
                self.assertFalse(by_id[sid]["required"])

    def test_missing_prior_stage_output_blocks_consumer_without_running_producer(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            res, doc = _run_plan_json(
                fix,
                ["--start-from", "04_mapping", "--stop-after", "04_mapping"],
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            by_id = _stage_map(doc)
            self.assertEqual(by_id["01_fastp"]["range_status"], "before-start")
            self.assertEqual(by_id["02_megahit"]["range_status"], "before-start")
            self.assertEqual(by_id["04_mapping"]["planned_action"], "blocked")
            self.assertEqual(by_id["04_mapping"]["reason_code"], "missing-prior-stage-output")
            self.assertIn("01_fastp", by_id["04_mapping"]["blocked_by"])
            self.assertIn("02_megahit", by_id["04_mapping"]["blocked_by"])

    def test_before_start_satisfied_by_alternative_external_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            clean_dir = _write_clean_reads_dir(fix.root / "clean_reads")
            assembly = _write_valid_assembly(fix.root / "ext_contigs.fa")
            res, doc = _run_plan_json(
                fix,
                [
                    "--clean-reads-dir",
                    str(clean_dir),
                    "--assembly-in",
                    str(assembly),
                    "--start-from",
                    "04_mapping",
                    "--stop-after",
                    "04_mapping",
                ],
                strict_plan=True,
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            by_id = _stage_map(doc)
            self.assertEqual(by_id["01_fastp"]["planned_action"], "out-of-range")
            self.assertEqual(by_id["02_megahit"]["planned_action"], "out-of-range")
            self.assertEqual(by_id["04_mapping"]["planned_action"], "run")


class TestF08StopAfter(unittest.TestCase):
    """Inclusive --stop-after boundary and suppression of downstream validation."""

    def test_after_stop_stages_do_not_validate_missing_dbs_or_runtimes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            # Point downstream DBs & tools to missing locations and omit --bam-dir on stop-after 03_kraken2
            res, doc = _run_plan_json(
                fix,
                [
                    "--stop-after",
                    "03_kraken2",
                    "--checkm2-db",
                    str(fix.root / "missing_checkm2.dmnd"),
                    "--gtdbtk-data-path",
                    str(fix.root / "missing_gtdbtk_dir"),
                    "--bam-dir",
                    str(fix.root / "missing_bam_dir"),
                ],
                strict_plan=True,
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            self.assertTrue(doc["executable"])
            by_id = _stage_map(doc)
            self.assertEqual(by_id["01_fastp"]["range_status"], "in-range")
            self.assertEqual(by_id["03_kraken2"]["range_status"], "in-range")
            for sid in EXPECTED_STAGE_ORDER[2:]:
                stg = by_id[sid]
                self.assertEqual(stg["range_status"], "after-stop")
                self.assertEqual(stg["planned_action"], "out-of-range")
                self.assertFalse(stg["required"])
                self.assertIn(stg["input_status"], ("not-checked", "not-applicable"))
                self.assertIn(stg["runtime_status"], ("not-checked", "not-applicable"))
                self.assertIn(stg["database_status"], ("not-checked", "not-applicable"))

    def test_stop_after_disabled_or_not_applicable_stage_keeps_ordinal_boundary(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            clean_dir = _write_clean_reads_dir(fix.root / "clean_reads")
            # 03_kraken2 is disabled while STOP_AFTER=03_kraken2 -> must stop at order 2, not run 02_megahit
            res1, doc1 = _run_plan_json(
                fix,
                ["--no-kraken2", "--stop-after", "03_kraken2"],
                strict_plan=True,
            )
            self.assertEqual(res1.returncode, 0, res1.stderr)
            assert doc1 is not None
            by_id1 = _stage_map(doc1)
            self.assertEqual(by_id1["03_kraken2"]["planned_action"], "disabled")
            self.assertEqual(by_id1["03_kraken2"]["range_status"], "in-range")
            self.assertEqual(by_id1["02_megahit"]["range_status"], "after-stop")
            self.assertEqual(by_id1["02_megahit"]["planned_action"], "out-of-range")

            # 01_fastp is not-applicable (--clean-reads-dir) while STOP_AFTER=01_fastp -> must run nothing!
            res2, doc2 = _run_plan_json(
                fix,
                ["--clean-reads-dir", str(clean_dir), "--stop-after", "01_fastp"],
                strict_plan=True,
            )
            self.assertEqual(res2.returncode, 0, res2.stderr)
            assert doc2 is not None
            by_id2 = _stage_map(doc2)
            self.assertEqual(by_id2["01_fastp"]["applicability"], "not-applicable")
            self.assertEqual(by_id2["01_fastp"]["planned_action"], "not-applicable")
            self.assertEqual(by_id2["03_kraken2"]["range_status"], "after-stop")

            # Execute in real stub mode with --clean-reads-dir --stop-after 01_fastp -> 0 stub tool calls!
            clean_exec_args = [
                "--engine",
                "mamba",
                "--clean-reads-dir",
                str(clean_dir),
                "--outdir",
                str(fix.outdir),
                "--threads",
                "2",
                "--memory",
                "4",
                "--tmpdir",
                str(fix.tmpdir),
                "--kraken2-db",
                str(fix.kraken_db),
                "--stop-after",
                "01_fastp",
            ]
            exec_res = fix.run_cli(clean_exec_args)
            self.assertEqual(exec_res.returncode, 0, exec_res.stderr)
            self.assertEqual(fix.stub_invocations(), [])


class TestF08RangeDependencies(unittest.TestCase):
    """Subgraph execution within [start, stop] and functional-only dependency propagation."""

    def test_combined_start_and_stop_executes_only_in_range_stages(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            clean_dir = _write_clean_reads_dir(fix.root / "clean_reads")
            args = [
                "--engine",
                "mamba",
                "--clean-reads-dir",
                str(clean_dir),
                "--outdir",
                str(fix.outdir),
                "--threads",
                "2",
                "--memory",
                "4",
                "--tmpdir",
                str(fix.tmpdir),
                "--kraken2-db",
                str(fix.kraken_db),
                "--no-binning",
                "--no-reassembly",
                "--no-checkm2",
                "--no-mag-filtering",
                "--no-gtdbtk",
                "--no-coverm",
                "--no-summary",
                "--start-from",
                "kraken2",
                "--stop-after",
                "mapping",
            ]
            res = fix.run_cli(args)
            self.assertEqual(res.returncode, 0, res.stderr)
            calls = fix.stub_invocations()
            self.assertNotIn("fastp", calls)
            self.assertIn("kraken2", calls)
            self.assertIn("megahit", calls)
            self.assertIn("bowtie2", calls)

    def test_blocked_taxonomy_branch_does_not_block_independent_assembly_branch(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            res, doc = _run_plan_json(
                fix,
                [
                    "--kraken2-db",
                    str(fix.root / "missing_kraken_db"),
                    "--stop-after",
                    "12c_run_overview",
                    "--no-checkm2",
                    "--no-mag-filtering",
                    "--no-gtdbtk",
                    "--no-coverm",
                    "--no-reassembly",
                    "--binners",
                    "vamb",
                ],
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            by_id = _stage_map(doc)
            self.assertEqual(by_id["03_kraken2"]["planned_action"], "blocked")
            self.assertEqual(by_id["12a_taxonomy_summary"]["planned_action"], "blocked")
            self.assertEqual(by_id["12a_taxonomy_summary"]["reason_code"], "dependency-blocked")
            self.assertEqual(by_id["12a_taxonomy_summary"]["blocked_by"], "03_kraken2")
            self.assertEqual(by_id["12c_run_overview"]["planned_action"], "blocked")
            self.assertEqual(by_id["12c_run_overview"]["reason_code"], "dependency-blocked")
            # Assembly -> Mapping -> VAMB remain runnable and NOT blocked by 03_kraken2!
            self.assertEqual(by_id["02_megahit"]["planned_action"], "run")
            self.assertEqual(by_id["04_mapping"]["planned_action"], "run")
            self.assertEqual(by_id["05a_vamb"]["planned_action"], "run")


class TestF08Applicability(unittest.TestCase):
    """Enabled vs applicable semantics and optional branches."""

    def test_clean_reads_and_assembly_in_make_producers_not_applicable_even_when_enabled(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            clean_dir = _write_clean_reads_dir(fix.root / "clean_reads")
            assembly = _write_valid_assembly(fix.root / "ext_contigs.fa")
            res, doc = _run_plan_json(
                fix,
                [
                    "--clean-reads-dir",
                    str(clean_dir),
                    "--assembly-in",
                    str(assembly),
                    "--binners",
                    "vamb",
                    "--stop-after",
                    "05a_vamb",
                ],
                strict_plan=True,
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            by_id = _stage_map(doc)
            self.assertTrue(by_id["01_fastp"]["enabled"])
            self.assertEqual(by_id["01_fastp"]["applicability"], "not-applicable")
            self.assertEqual(by_id["01_fastp"]["planned_action"], "not-applicable")
            self.assertTrue(by_id["02_megahit"]["enabled"])
            self.assertEqual(by_id["02_megahit"]["applicability"], "not-applicable")
            self.assertEqual(by_id["02_megahit"]["planned_action"], "not-applicable")
            self.assertEqual(by_id["04_mapping"]["planned_action"], "run")
            self.assertEqual(by_id["05a_vamb"]["planned_action"], "run")

    def test_disabled_distinct_from_not_applicable(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            res, doc = _run_plan_json(
                fix,
                ["--no-fastp", "--no-gtdbtk", "--no-reassembly", "--binners", "vamb"],
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            by_id = _stage_map(doc)
            self.assertFalse(by_id["01_fastp"]["enabled"])
            self.assertEqual(by_id["01_fastp"]["planned_action"], "disabled")
            self.assertFalse(by_id["07_reassembly"]["enabled"])
            self.assertEqual(by_id["07_reassembly"]["planned_action"], "disabled")
            self.assertFalse(by_id["10_gtdbtk"]["enabled"])
            self.assertEqual(by_id["10_gtdbtk"]["planned_action"], "disabled")
            # Optional refinement is not-applicable for single binner while GTDB-Tk disabled doesn't block 11_coverm
            self.assertEqual(by_id["06_refinement"]["applicability"], "not-applicable")
            self.assertEqual(by_id["08_checkm2"]["planned_action"], "run")
            self.assertIn(by_id["11_coverm"]["planned_action"], ("run", "blocked"))
            self.assertNotEqual(by_id["11_coverm"]["reason_code"], "dependency-blocked")


class TestF08ParallelBranches(unittest.TestCase):
    """Binner canonicalization, unknown binner error 2, and branch independence."""

    def test_unknown_binner_exits_2_in_all_modes_without_outdir(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            for mode in (["--plan"], ["--dry-run"], []):
                res = fix.run_cli(
                    fix.base_exec_args() + ["--binners", "vamb,bogusbinner"] + mode
                )
                self.assertEqual(res.returncode, 2, f"{mode}: {res.stderr}")
                self.assertFalse(fix.outdir.exists())

    def test_duplicate_and_reordered_binners_produce_identical_effective_graph(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            r1, d1 = _run_plan_json(
                fix, ["--binners", "comebin,vamb,comebin", "--stop-after", "06_refinement"]
            )
            r2, d2 = _run_plan_json(
                fix, ["--binners", "vamb,comebin", "--stop-after", "06_refinement"]
            )
            self.assertEqual(r1.returncode, 0, r1.stderr)
            self.assertEqual(r2.returncode, 0, r2.stderr)
            assert d1 is not None and d2 is not None
            self.assertEqual(
                [(s["stage_id"], s["planned_action"], s["direct_dependencies"]) for s in d1["plan"]],
                [(s["stage_id"], s["planned_action"], s["direct_dependencies"]) for s in d2["plan"]],
            )

    def test_blocking_one_binner_does_not_block_parallel_binner(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            # Remove run_comebin.sh so 05c_comebin runtime is unavailable while vamb works.
            (fix.stub_bin / "run_comebin.sh").unlink()
            res, doc = _run_plan_json(
                fix,
                [
                    "--binners",
                    "vamb,comebin",
                    "--refinement-mode",
                    "never",
                    "--bins-source",
                    "vamb",
                    "--stop-after",
                    "06_refinement",
                ],
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            by_id = _stage_map(doc)
            self.assertEqual(by_id["05a_vamb"]["planned_action"], "run")
            self.assertEqual(by_id["05c_comebin"]["planned_action"], "blocked")


class TestF08ExternalInputs(unittest.TestCase):
    """F-06 ownership preservation and orthogonal field contract."""

    def _probe_external_ownership(
        self, fix: StubPipelineFixture, extra_args: List[str]
    ) -> tuple[str, Dict[str, tuple[str, str]]]:
        probe = (
            'set -euo pipefail; '
            'script_path="$1"; shift; '
            'source "${script_path}" "$@"; '
            'resolve_binning_configuration; '
            'resolve_coverage_inputs; '
            'calculate_stage_needs; '
            'resolve_execution_range; '
            'collect_execution_plan; '
            'ext_owner=""; '
            '_resolve_external_bins_direct_consumer ext_owner || ext_owner=""; '
            'printf "BINS_OWNER\\t%s\\n" "${ext_owner}"; '
            'for sid in "${STAGE_IDS[@]}"; do '
            'printf "%s\\t%s\\t%s\\n" "${sid}" "${STAGE_EXTERNAL_STATUS[$sid]:-none}" "${STAGE_EXTERNAL_METHOD[$sid]:-none}"; '
            'done'
        )
        base = [
            "bash",
            "-c",
            probe,
            "bash",
            str(SCRIPT_PATH),
            "--engine",
            "mamba",
            "--reads-dir",
            str(fix.reads_dir),
            "--kraken2-db",
            str(fix.kraken_db),
            "--checkm2-db",
            str(fix.checkm2_db),
            "--outdir",
            str(fix.outdir),
            "--plan",
        ] + extra_args
        res = subprocess.run(base, capture_output=True, text=True, cwd=str(REPO_ROOT), env=fix.build_env())
        self.assertEqual(res.returncode, 0, res.stderr)
        bins_owner = ""
        out: Dict[str, tuple[str, str]] = {}
        for ln in res.stdout.splitlines():
            parts = ln.split("\t")
            if len(parts) == 2 and parts[0] == "BINS_OWNER":
                bins_owner = parts[1]
            elif len(parts) == 3:
                out[parts[0]] = (parts[1], parts[2])
        return bins_owner, out

    def test_external_bins_ownership_follows_reassembly_flag_and_orthogonal_fields_present(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            bins_dir = _write_valid_bins_dir(fix.root / "ext_bins")

            r_re, d_re = _run_plan_json(
                fix, ["--bins-dir", str(bins_dir), "--reassembly", "--stop-after", "08_checkm2"]
            )
            self.assertEqual(r_re.returncode, 0, r_re.stderr)
            assert d_re is not None
            by_re = _stage_map(d_re)
            for bypass in ("05a_vamb", "05b_metabinner", "05c_comebin", "06_refinement"):
                self.assertEqual(by_re[bypass]["applicability"], "not-applicable")
                self.assertEqual(by_re[bypass]["planned_action"], "not-applicable")
            self.assertEqual(by_re["07_reassembly"]["applicability"], "applicable")
            self.assertEqual(by_re["07_reassembly"]["input_status"], "available")

            owner_re, own_re = self._probe_external_ownership(
                fix, ["--bins-dir", str(bins_dir), "--reassembly", "--stop-after", "08_checkm2"]
            )
            self.assertEqual(owner_re, "07_reassembly")
            self.assertEqual(own_re["07_reassembly"][0], "resolved")
            self.assertEqual(own_re["07_reassembly"][1], "metadata-v1")
            self.assertNotEqual(own_re["08_checkm2"][0], "resolved")
            self.assertEqual(own_re["08_checkm2"][0], "not-checked")

            r_nore, d_nore = _run_plan_json(
                fix, ["--bins-dir", str(bins_dir), "--no-reassembly", "--stop-after", "08_checkm2"]
            )
            self.assertEqual(r_nore.returncode, 0, r_nore.stderr)
            assert d_nore is not None
            by_nore = _stage_map(d_nore)
            self.assertEqual(by_nore["07_reassembly"]["planned_action"], "disabled")
            self.assertEqual(by_nore["08_checkm2"]["applicability"], "applicable")
            self.assertEqual(by_nore["08_checkm2"]["input_status"], "available")

            owner_nore, own_nore = self._probe_external_ownership(
                fix, ["--bins-dir", str(bins_dir), "--no-reassembly", "--stop-after", "08_checkm2"]
            )
            self.assertEqual(owner_nore, "08_checkm2")
            self.assertEqual(own_nore["08_checkm2"][0], "resolved")
            self.assertEqual(own_nore["08_checkm2"][1], "metadata-v1")
            self.assertEqual(own_nore["07_reassembly"][0], "not-applicable")

            for row in d_nore["plan"]:
                for field in REQUIRED_ORTHOGONAL_FIELDS:
                    self.assertIn(field, row)
                    self.assertNotEqual(row[field], "")

    def test_external_bam_manifest_owned_by_05c_comebin(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            bam_dir = fix.root / "ext_bams"
            bam_dir.mkdir()
            bam_path = bam_dir / "sample1.sorted.bam"
            bai_path = bam_dir / "sample1.sorted.bam.bai"
            bam_path.write_bytes(b"STUB_BAM")
            bai_path.write_bytes(b"STUB_BAI")
            manifest = fix.root / "bam_manifest.tsv"
            manifest.write_text(f"sample_id\tbam\tindex\nsample1\t{bam_path}\t{bai_path}\n", encoding="utf-8")
            assembly = _write_valid_assembly(fix.root / "contigs.fa")
            extra = [
                "--assembly-in",
                str(assembly),
                "--bam-manifest",
                str(manifest),
                "--binners",
                "comebin",
                "--stop-after",
                "05c_comebin",
            ]
            res, doc = _run_plan_json(fix, extra)
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            by_id = _stage_map(doc)
            self.assertEqual(by_id["04_mapping"]["applicability"], "not-applicable")
            self.assertEqual(by_id["05c_comebin"]["applicability"], "applicable")
            _owner, own = self._probe_external_ownership(fix, extra)
            self.assertEqual(own["05c_comebin"][0], "resolved")
            self.assertEqual(own["05c_comebin"][1], "metadata-v1")
            self.assertEqual(own["04_mapping"][0], "not-applicable")


class TestF08RuntimeDatabaseRelevance(unittest.TestCase):
    """Disabled, out-of-range, and dependency-blocked stages must not probe irrelevant resources."""

    def test_taxonomy_only_stop_after_ignores_missing_downstream_dbs_and_tools(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            # Remove vamb and checkm2 from stub_bin & set PATH only to stub_bin + minimal system
            (fix.stub_bin / "vamb").unlink()
            res = fix.run_cli(
                [
                    "--engine",
                    "mamba",
                    "--profile",
                    "taxonomy",
                    "--reads-dir",
                    str(fix.reads_dir),
                    "--kraken2-db",
                    str(fix.kraken_db),
                    "--checkm2-db",
                    str(fix.root / "absent.dmnd"),
                    "--gtdbtk-data-path",
                    str(fix.root / "absent_gtdb"),
                    "--outdir",
                    str(fix.outdir),
                    "--threads",
                    "2",
                    "--memory",
                    "4",
                    "--tmpdir",
                    str(fix.tmpdir),
                    "--stop-after",
                    "03_kraken2",
                    "--plan",
                    "--strict-plan",
                ]
            )
            self.assertEqual(res.returncode, 0, res.stderr)

    def test_blocked_stage_prevents_downstream_dependency_blocked_from_failing_db_checks(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            clean_dir = _write_clean_reads_dir(fix.root / "clean_reads")
            res, doc = _run_plan_json(
                fix,
                [
                    "--clean-reads-dir",
                    str(clean_dir),
                    "--no-megahit",
                    "--no-reassembly",
                    "--binners",
                    "vamb",
                    "--checkm2-db",
                    str(fix.root / "missing_checkm2.dmnd"),
                    "--stop-after",
                    "08_checkm2",
                ],
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            by_id = _stage_map(doc)
            self.assertEqual(by_id["02_megahit"]["planned_action"], "disabled")
            self.assertEqual(by_id["04_mapping"]["planned_action"], "blocked")
            self.assertEqual(by_id["04_mapping"]["reason_code"], "dependency-blocked")
            self.assertEqual(by_id["08_checkm2"]["planned_action"], "blocked")
            self.assertEqual(by_id["08_checkm2"]["reason_code"], "dependency-blocked")
            self.assertEqual(by_id["08_checkm2"]["database_status"], "not-checked")


class TestF08ModeParity(unittest.TestCase):
    """Exact mode parity across --plan, --plan --strict-plan, --dry-run, and execution."""

    def test_parity_executable_vs_blocked_across_all_modes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            exec_args = fix.base_exec_args() + ["--stop-after", "03_kraken2"]
            plan_res, doc = _run_plan_json(
                fix, ["--stop-after", "03_kraken2", "--no-binning", "--no-reassembly", "--no-checkm2", "--no-mag-filtering", "--no-gtdbtk", "--no-coverm", "--no-summary"],
                strict_plan=True,
            )
            self.assertEqual(plan_res.returncode, 0, plan_res.stderr)
            assert doc is not None and doc["executable"]
            dry_res = fix.run_cli(exec_args + ["--dry-run"])
            self.assertEqual(dry_res.returncode, 0, dry_res.stderr)
            real_res = fix.run_cli(exec_args)
            self.assertEqual(real_res.returncode, 0, real_res.stderr)

            # Blocked case (missing Kraken2 DB): --plan=0, --strict-plan=1, --dry-run=1, exec=1
            shutil.rmtree(fix.outdir, ignore_errors=True)
            blocked_base = fix.base_exec_args(include_db=False) + [
                "--kraken2-db",
                str(fix.root / "missing_k2"),
                "--stop-after",
                "03_kraken2",
            ]
            p0 = fix.run_cli(blocked_base + ["--plan"])
            ps = fix.run_cli(blocked_base + ["--plan", "--strict-plan"])
            dr = fix.run_cli(blocked_base + ["--dry-run"])
            ex = fix.run_cli(blocked_base)
            self.assertEqual(p0.returncode, 0, p0.stderr)
            self.assertEqual(ps.returncode, 1, ps.stderr)
            self.assertEqual(dr.returncode, 1, dr.stderr)
            self.assertEqual(ex.returncode, 1, ex.stderr)
            self.assertFalse(fix.outdir.exists())


class TestF08ReadOnly(unittest.TestCase):
    """--plan and --dry-run must never create OUTDIR, legacy markers, caches, or run tools."""

    def test_plan_and_dry_run_do_not_create_outdir_or_legacy_touch(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            for mode in (["--plan"], ["--plan", "--strict-plan"], ["--dry-run"]):
                res = fix.run_cli(fix.base_exec_args() + ["--stop-after", "02_megahit"] + mode)
                self.assertEqual(res.returncode, 0, f"{mode}: {res.stderr}")
                self.assertFalse(fix.outdir.exists(), f"OUTDIR created in {mode}")
                self.assertEqual(fix.stub_invocations(), [])

            # Existing OUTDIR with legacy 12_summary.done must not gain 12_summary.legacy in read-only mode
            ckpt_dir = fix.outdir / ".checkpoints"
            ckpt_dir.mkdir(parents=True, exist_ok=True)
            (ckpt_dir / "12_summary.done").write_text("legacy\n", encoding="utf-8")
            dr = fix.run_cli(fix.base_exec_args() + ["--stop-after", "02_megahit", "--dry-run"])
            self.assertEqual(dr.returncode, 0, dr.stderr)
            self.assertFalse((ckpt_dir / "12_summary.legacy").exists())


class TestF08CheckpointRangeSemantics(unittest.TestCase):
    """Incremental --stop-after runs, checkpoint reuse under --start-from, and legacy .done rejection."""

    def test_checkpoint_reuse_and_forced_restart_within_range(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            args_stage2 = fix.base_exec_args() + ["--stop-after", "02_megahit"]
            res1 = fix.run_cli(args_stage2)
            self.assertEqual(res1.returncode, 0, res1.stderr)
            self.assertTrue((fix.outdir / ".checkpoints" / "01_fastp.done").exists())
            self.assertTrue((fix.outdir / ".checkpoints" / "03_kraken2.done").exists())
            self.assertTrue((fix.outdir / ".checkpoints" / "02_megahit.done").exists())
            self.assertFalse((fix.outdir / ".checkpoints" / "04_mapping.done").exists())

            # Resume only 03_kraken2 -> must reuse cleanly with zero stub executions
            fix.clear_stub_log()
            res2 = fix.run_cli(
                fix.base_exec_args() + ["--start-from", "03_kraken2", "--stop-after", "03_kraken2"]
            )
            self.assertEqual(res2.returncode, 0, res2.stderr)
            self.assertEqual(fix.stub_invocations(), [])

            # Force only 02_megahit -> executes megahit ONLY, never before-start fastp or kraken2
            fix.clear_stub_log()
            res3 = fix.run_cli(
                fix.base_exec_args()
                + ["--start-from", "02_megahit", "--stop-after", "02_megahit", "--force-stage", "02_megahit"]
            )
            self.assertEqual(res3.returncode, 0, res3.stderr)
            self.assertEqual(fix.stub_invocations(), ["megahit"])

    def test_legacy_done_without_config_is_rejected_by_prior_stage_validation(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fix = StubPipelineFixture(Path(td))
            # Write clean fastq outputs and a legacy .done WITHOUT .config
            clean_dir = fix.outdir / "01_fastp"
            _write_clean_reads_dir(clean_dir)
            ckpt = fix.outdir / ".checkpoints"
            ckpt.mkdir(parents=True, exist_ok=True)
            (ckpt / "01_fastp.done").write_text("legacy\n", encoding="utf-8")

            res, doc = _run_plan_json(
                fix,
                ["--start-from", "02_megahit", "--stop-after", "02_megahit"],
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            assert doc is not None
            by_id = _stage_map(doc)
            self.assertEqual(by_id["02_megahit"]["planned_action"], "blocked")
            self.assertEqual(by_id["02_megahit"]["reason_code"], "missing-prior-stage-output")


F08R_TRACEABILITY_MATRIX = {
    "F08-01": {
        "method": "test_f08r_01_multi_binner_direct_bins_source_dependency_and_blocking",
        "matrix_ids": [
            "TestF08RangeDependencies",
            "TestF08Applicability",
            "TestF08ParallelBranches",
            "TestF08GraphValidation",
        ],
    },
    "F08-02": {
        "method": "test_f08r_02_strict_before_start_prior_product_and_checkpoint_contract",
        "matrix_ids": [
            "TestF08StartFrom",
            "TestF08RangeDependencies",
            "TestF08CheckpointRangeSemantics",
            "TestF08RuntimeDatabaseRelevance",
            "TestF08ModeParity",
            "TestF08ReadOnly",
        ],
    },
    "F08-03": {
        "method": "test_f08r_03_refinement_with_reassembly_e2e_and_reuse",
        "matrix_ids": [
            "TestF08RangeDependencies",
            "TestF08CheckpointRangeSemantics",
            "TestF08ModeParity",
        ],
    },
    "F08-04": {
        "method": "test_f08r_04_external_bins_dir_ignored_when_consumer_after_stop",
        "matrix_ids": [
            "TestF08StopAfter",
            "TestF08Applicability",
            "TestF08ExternalInputs",
            "TestF08ModeParity",
            "TestF08ReadOnly",
        ],
    },
    "F08-05": {
        "method": "test_f08r_05_unused_reads_dir_and_clean_reads_dir_skipped_across_modes",
        "matrix_ids": [
            "TestF08StartFrom",
            "TestF08StopAfter",
            "TestF08ExternalInputs",
            "TestF08ModeParity",
            "TestF08ReadOnly",
        ],
    },
    "F08-06": {
        "method": "test_f08r_06_empty_and_whitespace_binners_exit_2_across_modes",
        "matrix_ids": [
            "TestF08StageRegistry",
            "TestF08ModeParity",
            "TestF08ReadOnly",
        ],
    },
}


class TestF08RConfirmedDefects(unittest.TestCase):
    """Focused F-08R regressions for defects F08-01 through F08-06.

    Traceability Matrix:
    - F08-01 -> test_f08r_01_multi_binner_direct_bins_source_dependency_and_blocking
      (TestF08RangeDependencies, TestF08Applicability, TestF08ParallelBranches, TestF08GraphValidation)
    - F08-02 -> test_f08r_02_strict_before_start_prior_product_and_checkpoint_contract
      (TestF08StartFrom, TestF08RangeDependencies, TestF08CheckpointRangeSemantics, TestF08RuntimeDatabaseRelevance, TestF08ModeParity, TestF08ReadOnly)
    - F08-03 -> test_f08r_03_refinement_with_reassembly_e2e_and_reuse
      (TestF08RangeDependencies, TestF08CheckpointRangeSemantics, TestF08ModeParity)
    - F08-04 -> test_f08r_04_external_bins_dir_ignored_when_consumer_after_stop
      (TestF08StopAfter, TestF08Applicability, TestF08ExternalInputs, TestF08ModeParity, TestF08ReadOnly)
    - F08-05 -> test_f08r_05_unused_reads_dir_and_clean_reads_dir_skipped_across_modes
      (TestF08StartFrom, TestF08StopAfter, TestF08ExternalInputs, TestF08ModeParity, TestF08ReadOnly)
    - F08-06 -> test_f08r_06_empty_and_whitespace_binners_exit_2_across_modes
      (TestF08StageRegistry, TestF08ModeParity, TestF08ReadOnly)
    """

    def _install_extended_binner_and_metawrap_stubs(self, fix: StubPipelineFixture) -> Dict[str, str]:
        """Install MetaBinner, MetaWRAP, and mamba wrapper stubs inside fix.root."""
        mw_prefix = fix.root / "fake_metawrap_prefix"
        mb_prefix = fix.root / "fake_metabinner_prefix"
        mb_scripts = fix.root / "metabinner_scripts"
        extra_bin = fix.root / "extra_stub_bin"
        for d in (mw_prefix / "conda-meta", mb_prefix / "conda-meta", mb_scripts, extra_bin):
            d.mkdir(parents=True, exist_ok=True)
        fix.write_conda_meta(pkg_version="1.3.2", build="mw_0", prefix=mw_prefix, pkg_name="metawrap")
        fix.write_conda_meta(pkg_version="1.4.4", build="mb_0", prefix=mb_prefix, pkg_name="metabinner")

        def write_exec(path: Path, text: str) -> None:
            path.write_text(text, encoding="utf-8")
            path.chmod(0o755)

        write_exec(
            extra_bin / "mamba",
            f"""#!/usr/bin/env bash
if [[ "${{1:-}}" == "env" && "${{2:-}}" == "list" ]]; then
    "{fix.stub_bin}/mamba" env list
    printf 'metawrap_env          %s\\n' "{mw_prefix}"
    printf 'metabinner_env        %s\\n' "{mb_prefix}"
    exit 0
fi
if [[ "${{1:-}}" == "run" && "${{2:-}}" == "-n" ]]; then
    case "${{3:-}}" in
        metawrap_env)
            shift 3
            export CONDA_PREFIX="{mw_prefix}"
            exec "$@"
            ;;
        metabinner_env)
            shift 3
            export CONDA_PREFIX="{mb_prefix}"
            exec "$@"
            ;;
    esac
fi
exec "{fix.stub_bin}/mamba" "$@"
""",
        )
        write_exec(
            extra_bin / "metawrap",
            """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" || "${1:-}" == "-v" ]]; then
    echo "metaWRAP v1.3.2"
    exit 0
fi
echo "metawrap" >> "${STUB_INVOCATION_LOG}"
sub="${1:-}"; shift || true
outdir=""
while (( $# > 0 )); do
    case "$1" in
        -o) outdir="$2"; shift 2 ;;
        *) shift ;;
    esac
done
if [[ "${sub}" == "bin_refinement" ]]; then
    mkdir -p "${outdir}/metawrap_50_10_bins"
    python3 -B -c 'import sys; open(sys.argv[1], "w").write(">sample1Ck141_1\\n" + ("ACGT" * 600) + "\\n")' "${outdir}/metawrap_50_10_bins/bin_1.fa"
elif [[ "${sub}" == "reassemble_bins" ]]; then
    mkdir -p "${outdir}/reassembled_bins"
    python3 -B -c 'import sys; open(sys.argv[1], "w").write(">sample1Ck141_1\\n" + ("ACGT" * 600) + "\\n")' "${outdir}/reassembled_bins/bin_1.fa"
fi
""",
        )
        write_exec(
            extra_bin / "metabinner",
            "#!/usr/bin/env bash\n[[ \"${1:-}\" == \"--version\" ]] && echo \"MetaBinner 1.4.4\"\nexit 0\n",
        )
        write_exec(
            extra_bin / "run_metabinner.sh",
            """#!/usr/bin/env bash
set -euo pipefail
echo "metabinner" >> "${STUB_INVOCATION_LOG}"
out=""
while (( $# > 0 )); do
    case "$1" in
        -o) out="$2"; shift 2 ;;
        *) shift ;;
    esac
done
mkdir -p "${out}/metabinner_res/unitem_profile/kmeans_length_weight_X_t_lognorm_result"
python3 -B -c 'import sys; open(sys.argv[1], "w").write(">sample1Ck141_1\\n" + ("ACGT" * 600) + "\\n")' "${out}/metabinner_res/unitem_profile/kmeans_length_weight_X_t_lognorm_result/bin_1.fa"
""",
        )
        (mb_scripts / "Filter_tooshort.py").write_text("import sys\n", encoding="utf-8")
        return {
            "PATH": f"{extra_bin}:{fix.stub_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}",
            "METABINNER_SCRIPTS_DIR": str(mb_scripts),
        }

    def _make_filtered_path(self, fix: StubPipelineFixture, tag: str, exclude_exes: tuple) -> str:
        dst_dir = fix.root / f"path_{tag}"
        dst_dir.mkdir(parents=True, exist_ok=True)
        excluded = set(exclude_exes)
        for src_dir in (fix.root / "extra_stub_bin", fix.stub_bin):
            if not src_dir.is_dir():
                continue
            for exe in src_dir.iterdir():
                if exe.name in excluded:
                    continue
                dst = dst_dir / exe.name
                if not dst.exists():
                    os.symlink(exe, dst)
        return f"{dst_dir}:{os.environ.get('PATH', '/usr/bin:/bin')}"

    def test_f08r_01_multi_binner_direct_bins_source_dependency_and_blocking(self) -> None:
        """Multi-binner + explicit --bins-source wires ONLY selected binner to consumer & propagates block."""
        with tempfile.TemporaryDirectory(prefix="f08r_01_") as tmp:
            fix = StubPipelineFixture(Path(tmp))
            ext_env = self._install_extended_binner_and_metawrap_stubs(fix)
            mb_scripts = ext_env["METABINNER_SCRIPTS_DIR"]
            base_path = ext_env["PATH"]

            # 1) Direct source across 1, 2, and 3 binners with reassembly enabled & disabled, plus textual order invariance.
            cases = [
                ("vamb", "05a_vamb", "vamb", ("vamb", "vamb,comebin", "comebin,vamb", "vamb,metabinner,comebin", "comebin,vamb,metabinner")),
                ("metabinner", "05b_metabinner", "run_metabinner.sh", ("metabinner", "metabinner,comebin", "comebin,metabinner", "vamb,metabinner,comebin", "comebin,vamb,metabinner")),
                ("comebin", "05c_comebin", "run_comebin.sh", ("comebin", "vamb,comebin", "comebin,vamb", "vamb,metabinner,comebin", "comebin,vamb,metabinner")),
            ]
            binner_stage = {"vamb": "05a_vamb", "metabinner": "05b_metabinner", "comebin": "05c_comebin"}
            for bsrc, bstage, b_exe, order_variants in cases:
                blocked_path = self._make_filtered_path(fix, f"no_{bsrc}", (b_exe,))
                case_mb_scripts = str(fix.root / "missing_metabinner_scripts") if bsrc == "metabinner" else mb_scripts
                for reasm_flag, consumer in (("--reassembly", "07_reassembly"), ("--no-reassembly", "08_checkm2")):
                    graphs_by_arity: Dict[int, list] = {}
                    for b_order in order_variants:
                        sel_tokens = b_order.split(",")
                        other_stages = [binner_stage[t] for t in sel_tokens if binner_stage[t] != bstage]
                        with self.subTest(bins_source=bsrc, reassembly=reasm_flag, order=b_order):
                            out_dir = fix.root / f"out_{bsrc}_{consumer}_{b_order.replace(',', '_')}"
                            res = fix.run_cli(
                                [
                                    "--engine", "mamba",
                                    "--reads-dir", str(fix.reads_dir),
                                    "--outdir", str(out_dir),
                                    "--threads", "2", "--memory", "4",
                                    "--tmpdir", str(fix.tmpdir),
                                    "--kraken2-db", str(fix.kraken_db),
                                    "--checkm2-db", str(fix.checkm2_db),
                                    "--metabinner-scripts-dir", case_mb_scripts,
                                    "--binners", b_order,
                                    "--bins-source", bsrc,
                                    reasm_flag,
                                    "--plan", "--plan-format", "json",
                                ],
                                path_override=blocked_path,
                                extra_env={"METABINNER_SCRIPTS_DIR": case_mb_scripts},
                            )
                            self.assertEqual(res.returncode, 0, res.stderr)
                            doc = json.loads(res.stdout)
                            by_id = _stage_map(doc)

                            self.assertEqual(by_id[bstage]["planned_action"], "blocked")
                            for o_stage in other_stages:
                                self.assertEqual(by_id[o_stage]["planned_action"], "run")
                                self.assertEqual(by_id[o_stage]["blocked_by"], "none")
                            for u_stage in set(binner_stage.values()) - {binner_stage[t] for t in sel_tokens}:
                                self.assertEqual(by_id[u_stage]["planned_action"], "disabled")
                                self.assertNotIn(u_stage, by_id[consumer]["direct_dependencies"])
                            self.assertEqual(by_id["06_refinement"]["planned_action"], "not-applicable")

                            expected_deps = ["01_fastp", bstage] if consumer == "07_reassembly" else [bstage]
                            self.assertEqual(by_id[consumer]["direct_dependencies"], expected_deps)
                            self.assertEqual(by_id[consumer]["planned_action"], "blocked")
                            self.assertEqual(by_id[consumer]["reason_code"], "dependency-blocked")
                            self.assertEqual(by_id[consumer]["blocked_by"], bstage)
                            graphs_by_arity.setdefault(len(sel_tokens), []).append({
                                sid: (rec["direct_dependencies"], rec["planned_action"], rec["reason_code"], rec["blocked_by"])
                                for sid, rec in by_id.items()
                            })
                    for arity, graphs in graphs_by_arity.items():
                        if len(graphs) > 1:
                            self.assertEqual(graphs[0], graphs[1], f"Graph differed across binner text order for {bsrc}/{consumer} (n={arity})")

            # 2) Blocking a non-source binner keeps the direct-source consumer runnable.
            no_comebin_path = self._make_filtered_path(fix, "no_comebin_inv", ("run_comebin.sh",))
            for reasm_flag, consumer in (("--reassembly", "07_reassembly"), ("--no-reassembly", "08_checkm2")):
                with self.subTest(inverse_non_source_block=reasm_flag):
                    res_inv = fix.run_cli(
                        [
                            "--engine", "mamba",
                            "--reads-dir", str(fix.reads_dir),
                            "--outdir", str(fix.root / f"out_inv_{consumer}"),
                            "--threads", "2", "--memory", "4",
                            "--tmpdir", str(fix.tmpdir),
                            "--kraken2-db", str(fix.kraken_db),
                            "--checkm2-db", str(fix.checkm2_db),
                            "--binners", "vamb,comebin",
                            "--bins-source", "vamb",
                            reasm_flag,
                            "--no-gtdbtk", "--no-coverm",
                            "--plan", "--plan-format", "json",
                        ],
                        path_override=no_comebin_path,
                    )
                    self.assertEqual(res_inv.returncode, 0, res_inv.stderr)
                    doc_inv = json.loads(res_inv.stdout)
                    by_inv = _stage_map(doc_inv)
                    self.assertFalse(doc_inv["executable"], doc_inv["plan"])
                    self.assertEqual(by_inv["05c_comebin"]["planned_action"], "blocked")
                    self.assertEqual(by_inv["05a_vamb"]["planned_action"], "run")
                    self.assertEqual(by_inv[consumer]["planned_action"], "run")
                    self.assertEqual(by_inv[consumer]["blocked_by"], "none")
                    self.assertEqual(by_inv["08_checkm2"]["planned_action"], "run")

            # 3) Explicit --bins-source refined still wires consumer to 06_refinement.
            no_vamb_path = self._make_filtered_path(fix, "no_vamb_refined", ("vamb",))
            for reasm_flag, consumer in (("--reassembly", "07_reassembly"), ("--no-reassembly", "08_checkm2")):
                with self.subTest(refined_source=reasm_flag):
                    res_ref = fix.run_cli(
                        [
                            "--engine", "mamba",
                            "--reads-dir", str(fix.reads_dir),
                            "--outdir", str(fix.root / f"out_ref_{consumer}"),
                            "--threads", "2", "--memory", "4",
                            "--tmpdir", str(fix.tmpdir),
                            "--kraken2-db", str(fix.kraken_db),
                            "--checkm2-db", str(fix.checkm2_db),
                            "--binners", "vamb,comebin",
                            "--bins-source", "refined",
                            reasm_flag,
                            "--plan", "--plan-format", "json",
                        ],
                        path_override=no_vamb_path,
                    )
                    self.assertEqual(res_ref.returncode, 0, res_ref.stderr)
                    by_ref = _stage_map(json.loads(res_ref.stdout))
                    expected_deps = ["01_fastp", "06_refinement"] if consumer == "07_reassembly" else ["06_refinement"]
                    self.assertEqual(by_ref[consumer]["direct_dependencies"], expected_deps)
                    self.assertEqual(by_ref["06_refinement"]["planned_action"], "blocked")
                    self.assertEqual(by_ref["06_refinement"]["blocked_by"], "05a_vamb")
                    self.assertEqual(by_ref[consumer]["planned_action"], "blocked")
                    self.assertEqual(by_ref[consumer]["blocked_by"], "06_refinement")
                    self.assertTrue(base_path)

    def test_f08r_02_strict_before_start_prior_product_and_checkpoint_contract(self) -> None:
        """Before-start validation rejects missing/incompatible checkpoints and malformed products, without checking runtime/DB."""
        with tempfile.TemporaryDirectory(prefix="f08r_02_") as tmp:
            fix = StubPipelineFixture(Path(tmp))
            full_args = [
                "--engine", "mamba",
                "--reads-dir", str(fix.reads_dir),
                "--outdir", str(fix.outdir),
                "--threads", "2", "--memory", "4",
                "--tmpdir", str(fix.tmpdir),
                "--kraken2-db", str(fix.kraken_db),
                "--checkm2-db", str(fix.checkm2_db),
                "--binners", "vamb",
                "--no-reassembly", "--no-gtdbtk", "--no-coverm",
            ]
            r_init = fix.run_cli(full_args)
            self.assertEqual(r_init.returncode, 0, r_init.stderr)

            def check_start(outdir_path: Path, start_from: str, stop_after: str, extra_flags: Optional[List[str]] = None, omit_flags: tuple = (), omit_path_tools: bool = False) -> dict:
                args = [
                    "--engine", "mamba",
                    "--reads-dir", str(fix.reads_dir),
                    "--outdir", str(outdir_path),
                    "--threads", "4", "--memory", "8",
                    "--tmpdir", str(fix.tmpdir),
                    "--kraken2-db", str(fix.kraken_db),
                    "--checkm2-db", str(fix.checkm2_db),
                    "--binners", "vamb",
                    "--no-reassembly", "--no-gtdbtk", "--no-coverm",
                    "--start-from", start_from, "--stop-after", stop_after,
                    "--plan", "--plan-format", "json",
                ]
                for opt in omit_flags:
                    if opt in args:
                        idx = args.index(opt)
                        del args[idx:idx + 2]
                if extra_flags:
                    args.extend(extra_flags)
                path_ovr = f"{os.path.dirname(shutil.which('bash'))}:/usr/bin:/bin" if omit_path_tools else None
                res = fix.run_cli(args, path_override=path_ovr)
                self.assertEqual(res.returncode, 0, f"Plan failed unexpectedly: {res.stderr}")
                return json.loads(res.stdout)

            # Positive checks: before-start disabled (--no-megahit), missing DBs (--kraken2-db / --checkm2-db omitted), operational thread change
            doc_pos_map = check_start(
                fix.outdir, "04_mapping", "04_mapping",
                extra_flags=["--no-megahit"], omit_flags=("--kraken2-db", "--checkm2-db"),
            )
            self.assertTrue(doc_pos_map["executable"], doc_pos_map["plan"])

            doc_pos_filt = check_start(
                fix.outdir, "09_filter_mags", "09_filter_mags",
                omit_flags=("--kraken2-db", "--checkm2-db", "--reads-dir"),
            )
            self.assertTrue(doc_pos_filt["executable"], doc_pos_filt["plan"])
            self.assertEqual(_stage_map(doc_pos_filt)["08_checkm2"]["database_status"], "not-checked")
            self.assertEqual(_stage_map(doc_pos_filt)["08_checkm2"]["runtime_status"], "not-checked")

            backup_out = fix.root / "baseline_outdir"
            shutil.copytree(fix.outdir, backup_out, symlinks=True)

            # Helper to restore clean outdir at original path and mutate one before-start artifact
            def assert_blocked(case_name: str, start_from: str, stop_after: str, expected_blocker: str, mutate_fn, extra_flags: Optional[List[str]] = None) -> None:
                with self.subTest(case=case_name):
                    if fix.outdir.exists():
                        shutil.rmtree(fix.outdir)
                    shutil.copytree(backup_out, fix.outdir, symlinks=True)
                    mutate_fn(fix.outdir)
                    doc = check_start(fix.outdir, start_from, stop_after, extra_flags=extra_flags)
                    by_id = _stage_map(doc)
                    self.assertFalse(doc["executable"], f"{case_name} should not be executable")
                    self.assertEqual(by_id[start_from]["planned_action"], "blocked", by_id[start_from])
                    self.assertEqual(by_id[start_from]["reason_code"], "missing-prior-stage-output", by_id[start_from])
                    self.assertEqual(by_id[start_from]["blocked_by"], expected_blocker, by_id[start_from])

            # 1) Untracked preexisting output dir without checkpoints
            assert_blocked(
                "untracked_megahit_dir", "04_mapping", "04_mapping", "02_megahit",
                lambda o: ((o / ".checkpoints" / "02_megahit.done").unlink(), (o / ".checkpoints" / "02_megahit.config").unlink()),
            )
            # 2) Legacy .done without .config
            assert_blocked(
                "legacy_done_without_config", "04_mapping", "04_mapping", "02_megahit",
                lambda o: (o / ".checkpoints" / "02_megahit.config").unlink(),
            )
            # 3) Missing .done while .config exists
            assert_blocked(
                "missing_done_with_config", "04_mapping", "04_mapping", "02_megahit",
                lambda o: (o / ".checkpoints" / "02_megahit.done").unlink(),
            )
            # 4) Mismatched step= in .config
            assert_blocked(
                "wrong_step_in_config", "04_mapping", "04_mapping", "02_megahit",
                lambda o: (o / ".checkpoints" / "02_megahit.config").write_text(
                    (o / ".checkpoints" / "02_megahit.config").read_text().replace("step=02_megahit", "step=03_kraken2"),
                    encoding="utf-8",
                ),
            )
            # 5) Truncated .config containing only step=02_megahit
            assert_blocked(
                "truncated_config_only_step", "04_mapping", "04_mapping", "02_megahit",
                lambda o: (o / ".checkpoints" / "02_megahit.config").write_text("step=02_megahit\n", encoding="utf-8"),
            )
            # 5b) Valid .config header missing ONLY step= (must reject even when all canonical metadata keys exist)
            assert_blocked(
                "config_without_step_key", "04_mapping", "04_mapping", "02_megahit",
                lambda o: (o / ".checkpoints" / "02_megahit.config").write_text(
                    "\n".join(
                        ln for ln in (o / ".checkpoints" / "02_megahit.config").read_text(encoding="utf-8").splitlines()
                        if not ln.startswith("step=")
                    ) + "\n",
                    encoding="utf-8",
                ),
            )
            # 6) Incompatible functional parameter in .config
            assert_blocked(
                "incompatible_functional_param", "04_mapping", "04_mapping", "02_megahit",
                lambda o: (o / ".checkpoints" / "02_megahit.config").write_text(
                    (o / ".checkpoints" / "02_megahit.config").read_text().replace("min_contig_len=1000", "min_contig_len=2500"),
                    encoding="utf-8",
                ),
            )
            # 7) Incompatible external-input fingerprint (mutated raw reads while 01_fastp is before-start)
            assert_blocked(
                "incompatible_01_fastp_ext_fp", "03_kraken2", "03_kraken2", "01_fastp",
                lambda o: (o / ".checkpoints" / "01_fastp.config").write_text(
                    (o / ".checkpoints" / "01_fastp.config").read_text().replace("external_input_fingerprint=", "external_input_fingerprint=0000"),
                    encoding="utf-8",
                ),
            )
            # 8) Corrupt trimmed FASTQ (01_fastp) & missing product with valid checkpoint
            assert_blocked(
                "corrupt_01_fastp_fastq", "03_kraken2", "03_kraken2", "01_fastp",
                lambda o: (o / "01_qc" / "trimmed" / "sample1_R1.fastq.gz").write_bytes(b"NOT_GZIP_FASTQ"),
            )
            assert_blocked(
                "missing_02_megahit_fasta_with_valid_ckpt", "04_mapping", "04_mapping", "02_megahit",
                lambda o: (o / "02_assembly" / "final.contigs.fa").unlink(),
            )
            # 9) Corrupt assembly FASTA (02_megahit)
            assert_blocked(
                "corrupt_02_megahit_fasta", "04_mapping", "04_mapping", "02_megahit",
                lambda o: (o / "02_assembly" / "final.contigs.fa").write_text("NOT A FASTA FILE\n", encoding="utf-8"),
            )
            # 10) Arbitrary text in Kraken2 output, report, and Bracken TSV (03_kraken2)
            assert_blocked(
                "corrupt_03_kraken2_output", "12a_taxonomy_summary", "12a_taxonomy_summary", "03_kraken2",
                lambda o: (o / "03_kraken2" / "kraken_output_sample1.txt").write_text("ARBITRARY_TEXT\n", encoding="utf-8"),
            )
            assert_blocked(
                "corrupt_03_kraken2_report", "12a_taxonomy_summary", "12a_taxonomy_summary", "03_kraken2",
                lambda o: (o / "03_kraken2" / "kraken_report_sample1.txt").write_text("ARBITRARY_REPORT\n", encoding="utf-8"),
            )
            assert_blocked(
                "corrupt_03_kraken2_bracken", "12a_taxonomy_summary", "12a_taxonomy_summary", "03_kraken2",
                lambda o: (o / "03_kraken2" / "bracken_sample1.txt").write_text("MALFORMED_BRACKEN\n", encoding="utf-8"),
            )
            # 11) Corrupt or missing BAM, BAI, and depth_matrix.txt (04_mapping)
            assert_blocked(
                "corrupt_04_mapping_bam_text", "05a_vamb", "05a_vamb", "04_mapping",
                lambda o: (o / "04_mapping" / "sample1_sorted.bam").write_text("NOT_A_BAM_TEXT\n", encoding="utf-8"),
            )
            assert_blocked(
                "corrupt_04_mapping_bai_text", "05a_vamb", "05a_vamb", "04_mapping",
                lambda o: (o / "04_mapping" / "sample1_sorted.bam.bai").write_text("NOT_A_BAI_TEXT\n", encoding="utf-8"),
            )
            assert_blocked(
                "missing_04_mapping_bai", "05a_vamb", "05a_vamb", "04_mapping",
                lambda o: (o / "04_mapping" / "sample1_sorted.bam.bai").unlink(),
            )
            assert_blocked(
                "corrupt_04_mapping_depth", "05a_vamb", "05a_vamb", "04_mapping",
                lambda o: (o / "05_binning" / "depth_matrix.txt").write_text("NOT_JGI_DEPTH\n", encoding="utf-8"),
            )
            # 12) Corrupt CheckM2 quality_report.tsv including arbitrary 2-line TSV (08_checkm2)
            assert_blocked(
                "corrupt_08_checkm2_report", "09_filter_mags", "09_filter_mags", "08_checkm2",
                lambda o: (o / "08_checkm2" / "quality_report.tsv").write_text("Name\tCompleteness\tContamination\n", encoding="utf-8"),
            )
            assert_blocked(
                "arbitrary_two_line_tsv_08_checkm2", "09_filter_mags", "09_filter_mags", "08_checkm2",
                lambda o: (o / "08_checkm2" / "quality_report.tsv").write_text("colA\tcolB\nfoo\tbar\n", encoding="utf-8"),
            )
            # 13) Corrupt Vamb normalized bin FASTA (05a_vamb)
            assert_blocked(
                "corrupt_05a_vamb_bin", "08_checkm2", "08_checkm2", "05a_vamb",
                lambda o: ((o / "05_binning" / "vamb" / "final_bins" / "bin_1.fa").unlink(), (o / "05_binning" / "vamb" / "final_bins" / "bin_1.fa").write_text("NOT FASTA\n", encoding="utf-8")),
            )
            # 14) Corrupt retained MAG FASTA, manifest, and retained-MAG mismatch (09_filter_mags)
            assert_blocked(
                "corrupt_09_filter_mags_fasta", "12b_mag_summary", "12b_mag_summary", "09_filter_mags",
                lambda o: ((o / "09_mags" / "bin_1.fa").unlink(), (o / "09_mags" / "bin_1.fa").write_text("NOT FASTA\n", encoding="utf-8")),
            )
            assert_blocked(
                "corrupt_09_filter_mags_manifest", "12b_mag_summary", "12b_mag_summary", "09_filter_mags",
                lambda o: (o / "09_mags" / "mag_filter_manifest.tsv").write_text("BAD_MANIFEST\n", encoding="utf-8"),
            )
            assert_blocked(
                "missing_retained_mag_referenced_in_manifest", "12b_mag_summary", "12b_mag_summary", "09_filter_mags",
                lambda o: (
                    (o / "09_mags" / "bin_1.fa").unlink(),
                    (o / "09_mags" / "decoy.fa").write_text(">decoy_1\n" + ("ACGT" * 200) + "\n", encoding="utf-8"),
                ),
            )

            # 15) No product and no external substitute in an empty OUTDIR -> blocked; explicit external substitute -> accepted.
            empty_out = fix.root / "empty_outdir_contract"
            doc_no_sub = check_start(empty_out, "04_mapping", "04_mapping")
            by_no_sub = _stage_map(doc_no_sub)
            self.assertFalse(doc_no_sub["executable"])
            self.assertEqual(by_no_sub["04_mapping"]["planned_action"], "blocked")
            self.assertEqual(by_no_sub["04_mapping"]["reason_code"], "missing-prior-stage-output")
            self.assertFalse(empty_out.exists())

            # Dry-run & normal mode must also fail (exit 1) when before-start producer is blocked, without runtime/DB probes.
            dry_blk = fix.run_cli([
                "--engine", "mamba", "--reads-dir", str(fix.reads_dir), "--outdir", str(empty_out),
                "--threads", "2", "--memory", "4", "--tmpdir", str(fix.tmpdir),
                "--binners", "vamb", "--no-reassembly", "--no-gtdbtk", "--no-coverm",
                "--start-from", "04_mapping", "--stop-after", "04_mapping", "--dry-run",
            ])
            self.assertEqual(dry_blk.returncode, 1)
            self.assertFalse(empty_out.exists())

            ext_clean = fix.root / "sub_clean_reads"
            ext_clean.mkdir(parents=True, exist_ok=True)
            shutil.copy2(fix.reads_dir / "sample1_R1.fastq.gz", ext_clean / "sample1_R1.fastq.gz")
            shutil.copy2(fix.reads_dir / "sample1_R2.fastq.gz", ext_clean / "sample1_R2.fastq.gz")
            ext_asm = fix.root / "sub_assembly.fa"
            ext_asm.write_text(">sample1Ck141_1\n" + ("ACGT" * 600) + "\n", encoding="utf-8")
            ext_depth = fix.root / "sub_depth.txt"
            ext_depth.write_text("contigName\tcontigLen\ttotalAvgDepth\tsample1_sorted.bam\tsample1_sorted.bam-var\nsample1Ck141_1\t2400\t12.5\t12.5\t0.1\n", encoding="utf-8")
            doc_sub_vamb = check_start(
                empty_out, "05a_vamb", "05a_vamb",
                omit_flags=("--reads-dir",),
                extra_flags=["--clean-reads-dir", str(ext_clean), "--assembly-in", str(ext_asm), "--jgi-depth-file", str(ext_depth)],
            )
            self.assertTrue(doc_sub_vamb["executable"], doc_sub_vamb["plan"])

            # 16) Multi-binner + reassembly contract for 06_refinement and 07_reassembly before-start producers
            ext_env = self._install_extended_binner_and_metawrap_stubs(fix)
            reasm_out = fix.root / "reasm_baseline_out"
            r_reasm = fix.run_cli([
                "--engine", "mamba", "--reads-dir", str(fix.reads_dir), "--outdir", str(reasm_out),
                "--threads", "2", "--memory", "4", "--tmpdir", str(fix.tmpdir),
                "--kraken2-db", str(fix.kraken_db), "--checkm2-db", str(fix.checkm2_db),
                "--binners", "vamb,comebin", "--reassembly", "--no-gtdbtk", "--no-coverm",
            ], path_override=ext_env["PATH"])
            self.assertEqual(r_reasm.returncode, 0, r_reasm.stderr)
            reasm_backup = fix.root / "reasm_baseline_backup"
            shutil.copytree(reasm_out, reasm_backup, symlinks=True)

            def check_reasm_start(start_from: str, stop_after: str, extra_flags: Optional[List[str]] = None) -> dict:
                args = [
                    "--engine", "mamba", "--reads-dir", str(fix.reads_dir), "--outdir", str(reasm_out),
                    "--threads", "2", "--memory", "4", "--tmpdir", str(fix.tmpdir),
                    "--kraken2-db", str(fix.kraken_db), "--checkm2-db", str(fix.checkm2_db),
                    "--binners", "vamb,comebin", "--no-gtdbtk", "--no-coverm",
                    "--start-from", start_from, "--stop-after", stop_after,
                    "--plan", "--plan-format", "json",
                ] + (extra_flags or [])
                res = fix.run_cli(args, path_override=ext_env["PATH"])
                self.assertEqual(res.returncode, 0, res.stderr)
                return json.loads(res.stdout)

            # Positive: 06_refinement before-start -> 07_reassembly runnable; 07_reassembly before-start -> 08_checkm2 runnable.
            self.assertTrue(check_reasm_start("07_reassembly", "07_reassembly", ["--reassembly"])["executable"])
            self.assertTrue(check_reasm_start("08_checkm2", "08_checkm2", ["--reassembly"])["executable"])

            def assert_reasm_blocked(name: str, start_from: str, blocker: str, extra: List[str], mut_fn) -> None:
                with self.subTest(case=name):
                    if reasm_out.exists():
                        shutil.rmtree(reasm_out)
                    shutil.copytree(reasm_backup, reasm_out, symlinks=True)
                    mut_fn(reasm_out)
                    doc = check_reasm_start(start_from, start_from, extra)
                    by_id = _stage_map(doc)
                    self.assertFalse(doc["executable"], name)
                    self.assertEqual(by_id[start_from]["planned_action"], "blocked", by_id[start_from])
                    self.assertEqual(by_id[start_from]["reason_code"], "missing-prior-stage-output", by_id[start_from])
                    self.assertEqual(by_id[start_from]["blocked_by"], blocker, by_id[start_from])

            assert_reasm_blocked(
                "06_refinement_done_without_config", "07_reassembly", "06_refinement", ["--reassembly"],
                lambda o: (o / ".checkpoints" / "06_refinement.config").unlink(),
            )
            assert_reasm_blocked(
                "06_refinement_missing_done", "07_reassembly", "06_refinement", ["--reassembly"],
                lambda o: (o / ".checkpoints" / "06_refinement.done").unlink(),
            )
            assert_reasm_blocked(
                "06_refinement_wrong_step", "07_reassembly", "06_refinement", ["--reassembly"],
                lambda o: (o / ".checkpoints" / "06_refinement.config").write_text(
                    (o / ".checkpoints" / "06_refinement.config").read_text().replace("step=06_refinement", "step=05a_vamb"),
                    encoding="utf-8",
                ),
            )
            assert_reasm_blocked(
                "06_refinement_corrupt_product", "08_checkm2", "06_refinement", ["--no-reassembly", "--bins-source", "refined"],
                lambda o: (o / "06_refinement" / "metawrap_50_10_bins" / "bin_1.fa").write_text("NOT FASTA\n", encoding="utf-8"),
            )
            assert_reasm_blocked(
                "07_reassembly_config_without_step", "08_checkm2", "07_reassembly", ["--reassembly"],
                lambda o: (o / ".checkpoints" / "07_reassembly.config").write_text(
                    "\n".join(
                        ln for ln in (o / ".checkpoints" / "07_reassembly.config").read_text(encoding="utf-8").splitlines()
                        if not ln.startswith("step=")
                    ) + "\n",
                    encoding="utf-8",
                ),
            )
            assert_reasm_blocked(
                "07_reassembly_missing_product", "08_checkm2", "07_reassembly", ["--reassembly"],
                lambda o: (o / "07_reassembly" / "reassembled_bins" / "bin_1.fa").unlink(),
            )
            assert_reasm_blocked(
                "07_reassembly_corrupt_product", "08_checkm2", "07_reassembly", ["--reassembly"],
                lambda o: (o / "07_reassembly" / "reassembled_bins" / "bin_1.fa").write_text("NOT FASTA\n", encoding="utf-8"),
            )

            # Explicit external substitute --bins-dir accepted for 08_checkm2 without prior binning/refinement checkpoints.
            ext_bins_sub = fix.root / "ext_bins_substitute"
            ext_bins_sub.mkdir(parents=True, exist_ok=True)
            (ext_bins_sub / "bin_1.fa").write_text(">contig1\n" + ("ACGT" * 300) + "\n", encoding="utf-8")
            doc_ext_sub = check_start(
                empty_out, "08_checkm2", "08_checkm2",
                omit_flags=("--binners", "--reads-dir"),
                extra_flags=["--bins-dir", str(ext_bins_sub)],
            )
            self.assertTrue(doc_ext_sub["executable"], doc_ext_sub["plan"])

    def test_f08r_03_refinement_with_reassembly_e2e_and_reuse(self) -> None:
        """06_refinement + --reassembly passes plan/dry-run/normal execution, chains paths accurately, and reuses."""
        with tempfile.TemporaryDirectory(prefix="f08r_03_") as tmp:
            fix = StubPipelineFixture(Path(tmp))
            ext_env = self._install_extended_binner_and_metawrap_stubs(fix)
            args = [
                "--engine", "mamba",
                "--reads-dir", str(fix.reads_dir),
                "--outdir", str(fix.outdir),
                "--threads", "2", "--memory", "4",
                "--tmpdir", str(fix.tmpdir),
                "--kraken2-db", str(fix.kraken_db),
                "--checkm2-db", str(fix.checkm2_db),
                "--binners", "vamb,comebin",
                "--reassembly",
                "--no-gtdbtk", "--no-coverm",
            ]
            r_pre_plan = fix.run_cli(args + ["--plan", "--plan-format", "json"], path_override=ext_env["PATH"])
            self.assertEqual(r_pre_plan.returncode, 0, r_pre_plan.stderr)
            doc_pre = json.loads(r_pre_plan.stdout)
            self.assertTrue(doc_pre["executable"], doc_pre["plan"])
            pre_map = _stage_map(doc_pre)
            self.assertEqual(pre_map["06_refinement"]["direct_dependencies"], ["05a_vamb", "05c_comebin"])
            self.assertEqual(pre_map["07_reassembly"]["direct_dependencies"], ["01_fastp", "06_refinement"])
            self.assertEqual(pre_map["08_checkm2"]["direct_dependencies"], ["07_reassembly"])
            self.assertFalse(fix.outdir.exists())

            r_pre_dry = fix.run_cli(args + ["--dry-run"], path_override=ext_env["PATH"])
            self.assertEqual(r_pre_dry.returncode, 0, r_pre_dry.stderr)
            self.assertFalse(fix.outdir.exists())

            r1 = fix.run_cli(args, path_override=ext_env["PATH"])
            self.assertEqual(r1.returncode, 0, f"Run 1 failed:\n{r1.stderr}")
            for sid in ("06_refinement", "07_reassembly", "08_checkm2", "09_filter_mags", "12b_mag_summary", "12c_run_overview"):
                self.assertTrue((fix.outdir / ".checkpoints" / f"{sid}.done").is_file(), f"Missing {sid}.done")

            cfg_07 = (fix.outdir / ".checkpoints" / "07_reassembly.config").read_text(encoding="utf-8")
            cfg_08 = (fix.outdir / ".checkpoints" / "08_checkm2.config").read_text(encoding="utf-8")
            refined_dir = str((fix.outdir / "06_refinement" / "metawrap_50_10_bins").resolve())
            reassembled_dir = str((fix.outdir / "07_reassembly" / "reassembled_bins").resolve())
            self.assertIn(f"bins_for_reassembly={refined_dir}", cfg_07)
            self.assertIn(f"bins_for_qc={reassembled_dir}", cfg_07)
            self.assertIn("bins_source_resolved=refined", cfg_08)
            self.assertIn(f"bins={reassembled_dir}", cfg_08)

            fix.clear_stub_log()
            r_plan = fix.run_cli(args + ["--plan", "--plan-format", "json"], path_override=ext_env["PATH"])
            self.assertEqual(r_plan.returncode, 0, r_plan.stderr)
            by_id = _stage_map(json.loads(r_plan.stdout))
            self.assertEqual(by_id["06_refinement"]["planned_action"], "reuse")
            self.assertEqual(by_id["07_reassembly"]["planned_action"], "reuse")
            self.assertEqual(by_id["08_checkm2"]["planned_action"], "reuse")

            r_dry2 = fix.run_cli(args + ["--dry-run"], path_override=ext_env["PATH"])
            self.assertEqual(r_dry2.returncode, 0, r_dry2.stderr)

            r2 = fix.run_cli(args, path_override=ext_env["PATH"])
            self.assertEqual(r2.returncode, 0, r2.stderr)
            self.assertEqual(fix.stub_invocations(), [])

    def test_f08r_04_external_bins_dir_ignored_when_consumer_after_stop(self) -> None:
        """External --bins-dir & cycle checks are skipped when direct consumers are after-stop, disabled, or blocked."""
        with tempfile.TemporaryDirectory(prefix="f08r_04_") as tmp:
            fix = StubPipelineFixture(Path(tmp))
            bad_bins = fix.root / "nonexistent_external_bins"
            after_stop_stages = (
                "05a_vamb", "05b_metabinner", "05c_comebin", "06_refinement",
                "07_reassembly", "08_checkm2", "09_filter_mags", "10_gtdbtk",
                "11_coverm", "12a_taxonomy_summary", "12b_mag_summary", "12c_run_overview",
            )
            for label_prefix, make_bins in (
                ("missing_bins", lambda o: bad_bins),
                ("outdir_cycle", lambda o: o / "00_inputs" / "external_bins" / "cycle_input"),
            ):
                for reasm_flag in ("--no-reassembly", "--reassembly"):
                    with self.subTest(case=label_prefix, reassembly=reasm_flag):
                        out_dir = fix.root / f"out_{label_prefix}_{reasm_flag.strip('-')}"
                        common = [
                            "--engine", "mamba",
                            "--reads-dir", str(fix.reads_dir),
                            "--outdir", str(out_dir),
                            "--threads", "2", "--memory", "4",
                            "--tmpdir", str(fix.tmpdir),
                            "--kraken2-db", str(fix.kraken_db),
                            "--checkm2-db", str(fix.checkm2_db),
                            "--bins-dir", str(make_bins(out_dir)),
                            reasm_flag,
                            "--stop-after", "04_mapping",
                        ]
                        r_plan = fix.run_cli(common + ["--plan", "--plan-format", "json"])
                        self.assertEqual(r_plan.returncode, 0, r_plan.stderr)
                        self.assertFalse(out_dir.exists())
                        doc = json.loads(r_plan.stdout)
                        self.assertTrue(doc["executable"], doc["plan"])
                        by_id = _stage_map(doc)
                        for sid in after_stop_stages:
                            self.assertEqual(by_id[sid]["range_status"], "after-stop", sid)
                            self.assertEqual(by_id[sid]["planned_action"], "out-of-range", sid)
                            self.assertIn(by_id[sid]["input_status"], ("not-checked", "not-applicable"), sid)

                        r_strict = fix.run_cli(common + ["--plan", "--strict-plan", "--plan-format", "json"])
                        self.assertEqual(r_strict.returncode, 0, r_strict.stderr)
                        self.assertFalse(out_dir.exists())

                        r_dry = fix.run_cli(["--dry-run"] + common)
                        self.assertEqual(r_dry.returncode, 0, r_dry.stderr)
                        self.assertFalse(out_dir.exists())

                        r_exec = fix.run_cli(common)
                        self.assertEqual(r_exec.returncode, 0, r_exec.stderr)
                        self.assertTrue((out_dir / ".checkpoints" / "04_mapping.done").is_file())
                        self.assertFalse((out_dir / ".checkpoints" / "08_checkm2.done").exists())
                        self.assertFalse((out_dir / "00_inputs" / "external_bins").exists())

            # Disabled direct consumers in-range also ignore missing --bins-dir across modes without cache materialization.
            disabled_out = fix.root / "out_disabled_consumer"
            dis_args = [
                "--engine", "mamba", "--outdir", str(disabled_out),
                "--threads", "2", "--memory", "4", "--tmpdir", str(fix.tmpdir),
                "--bins-dir", str(bad_bins),
                "--no-fastp", "--no-kraken2", "--no-megahit", "--no-mapping",
                "--no-reassembly", "--no-checkm2", "--no-mag-filtering", "--no-gtdbtk", "--no-coverm",
                "--stop-after", "08_checkm2",
            ]
            r_dis_plan = fix.run_cli(dis_args + ["--plan", "--strict-plan", "--plan-format", "json"])
            self.assertEqual(r_dis_plan.returncode, 0, r_dis_plan.stderr)
            dis_map = _stage_map(json.loads(r_dis_plan.stdout))
            self.assertEqual(dis_map["07_reassembly"]["planned_action"], "disabled")
            self.assertEqual(dis_map["08_checkm2"]["planned_action"], "disabled")
            self.assertFalse(disabled_out.exists())
            self.assertEqual(fix.run_cli(dis_args + ["--dry-run"]).returncode, 0)
            self.assertFalse(disabled_out.exists())
            self.assertEqual(fix.run_cli(dis_args).returncode, 0)
            self.assertFalse((disabled_out / "00_inputs" / "external_bins").exists())

            # Blocked/unreachable consumer (missing-prior-stage-output on 07_reassembly) does not trigger cycle/cache work.
            blk_out = fix.root / "out_blocked_ext_consumer"
            blk_args = [
                "--engine", "mamba", "--reads-dir", str(fix.reads_dir), "--outdir", str(blk_out),
                "--threads", "2", "--memory", "4", "--tmpdir", str(fix.tmpdir),
                "--bins-dir", str(blk_out / "00_inputs" / "external_bins" / "cycle"),
                "--reassembly", "--start-from", "07_reassembly", "--stop-after", "07_reassembly",
            ]
            r_blk_plan = fix.run_cli(blk_args + ["--plan", "--plan-format", "json"])
            self.assertEqual(r_blk_plan.returncode, 0, r_blk_plan.stderr)
            doc_blk = json.loads(r_blk_plan.stdout)
            self.assertFalse(doc_blk["executable"])
            self.assertEqual(_stage_map(doc_blk)["07_reassembly"]["reason_code"], "missing-prior-stage-output")
            self.assertEqual(fix.run_cli(blk_args).returncode, 1)
            self.assertFalse((blk_out / "00_inputs" / "external_bins").exists())

    def test_f08r_05_unused_reads_dir_and_clean_reads_dir_skipped_across_modes(self) -> None:
        """Plan, strict-plan, dry-run, and normal mode skip reads validation when no reachable in-range stage needs reads."""
        with tempfile.TemporaryDirectory(prefix="f08r_05_") as tmp:
            fix = StubPipelineFixture(Path(tmp))
            ext_bins = fix.root / "valid_ext_bins"
            ext_bins.mkdir(parents=True, exist_ok=True)
            (ext_bins / "bin_1.fa").write_text(">contig1\n" + ("ACGT" * 300) + "\n", encoding="utf-8")
            bad_reads = fix.root / "nonexistent_reads"
            bad_clean = fix.root / "nonexistent_clean_reads"

            scenarios = [
                ("08_only_reads", "--reads-dir", bad_reads, True, ["--bins-dir", str(ext_bins), "--no-reassembly", "--no-coverm", "--checkm2-db", str(fix.checkm2_db), "--start-from", "08_checkm2", "--stop-after", "08_checkm2"]),
                ("08_only_clean", "--clean-reads-dir", bad_clean, True, ["--bins-dir", str(ext_bins), "--no-reassembly", "--no-coverm", "--checkm2-db", str(fix.checkm2_db), "--start-from", "08_checkm2", "--stop-after", "08_checkm2"]),
                ("08_to_09_coverm_after_stop", "--reads-dir", bad_reads, True, ["--bins-dir", str(ext_bins), "--no-reassembly", "--coverm", "--checkm2-db", str(fix.checkm2_db), "--start-from", "08_checkm2", "--stop-after", "09_filter_mags"]),
                ("summary_only_clean", "--clean-reads-dir", bad_clean, False, ["--no-fastp", "--no-kraken2", "--no-megahit", "--no-mapping", "--no-binning", "--no-reassembly", "--no-checkm2", "--no-mag-filtering", "--no-gtdbtk", "--no-coverm", "--summary"]),
            ]
            for label, read_flag, read_path, runs_checkm2, extra in scenarios:
                for mode_name, mode_flags in (
                    ("plan", ["--plan", "--plan-format", "json"]),
                    ("strict-plan", ["--plan", "--strict-plan", "--plan-format", "json"]),
                    ("dry-run", ["--dry-run"]),
                    ("normal", []),
                ):
                    with self.subTest(scenario=label, mode=mode_name):
                        out_dir = fix.root / f"out_{label}_{mode_name}"
                        fix.clear_stub_log()
                        args = [
                            "--engine", "mamba",
                            read_flag, str(read_path),
                            "--outdir", str(out_dir),
                            "--threads", "2", "--memory", "4",
                            "--tmpdir", str(fix.tmpdir),
                        ] + extra + mode_flags
                        res = fix.run_cli(args)
                        self.assertEqual(res.returncode, 0, f"{label} ({mode_name}) failed:\n{res.stderr}")
                        if mode_name in ("plan", "strict-plan", "dry-run"):
                            self.assertFalse(out_dir.exists())
                        elif runs_checkm2:
                            self.assertTrue((out_dir / ".checkpoints" / "08_checkm2.done").is_file())
                            self.assertIn("checkm2", fix.stub_invocations())

            # Unreachable in-range read consumer (11_coverm dependency-blocked) must NOT trigger read-directory inspection.
            for read_flag, read_path in (("--reads-dir", bad_reads), ("--clean-reads-dir", bad_clean)):
                with self.subTest(unreachable_coverm_with=read_flag):
                    out_unreach = fix.root / f"out_unreach_{read_flag.strip('-')}"
                    base_unreach = [
                        "--engine", "mamba", read_flag, str(read_path),
                        "--outdir", str(out_unreach), "--threads", "2", "--memory", "4", "--tmpdir", str(fix.tmpdir),
                        "--checkm2-db", str(fix.checkm2_db), "--binners", "vamb", "--bins-source", "vamb",
                        "--no-reassembly", "--coverm", "--start-from", "08_checkm2",
                    ]
                    r_p = fix.run_cli(base_unreach + ["--plan", "--plan-format", "json"])
                    self.assertEqual(r_p.returncode, 0, r_p.stderr)
                    doc_u = json.loads(r_p.stdout)
                    by_u = _stage_map(doc_u)
                    self.assertFalse(doc_u["executable"])
                    self.assertEqual(by_u["11_coverm"]["planned_action"], "blocked")
                    self.assertEqual(by_u["11_coverm"]["reason_code"], "dependency-blocked")
                    for m_flags in (["--plan", "--strict-plan"], ["--dry-run"], []):
                        r_fail = fix.run_cli(base_unreach + m_flags)
                        self.assertEqual(r_fail.returncode, 1)
                        self.assertFalse(out_unreach.exists())
                        self.assertNotIn("Read directory does not exist", r_fail.stderr)
                        self.assertNotIn("No valid paired", r_fail.stderr)

            # Negative check: when a reachable in-range stage DOES need reads, validation must still fail.
            for read_flag, read_path, extra in (
                ("--reads-dir", bad_reads, ["--stop-after", "01_fastp"]),
                ("--clean-reads-dir", bad_clean, ["--no-fastp", "--kraken2-db", str(fix.kraken_db), "--stop-after", "02_megahit"]),
                ("--clean-reads-dir", bad_clean, ["--bins-dir", str(ext_bins), "--no-reassembly", "--checkm2-db", str(fix.checkm2_db), "--start-from", "08_checkm2"]),
            ):
                for mode_flags in (["--dry-run"], []):
                    res_fail = fix.run_cli([
                        "--engine", "mamba", read_flag, str(read_path),
                        "--outdir", str(fix.root / "out_should_fail"),
                        "--threads", "2", "--memory", "4", "--tmpdir", str(fix.tmpdir),
                    ] + extra + mode_flags)
                    self.assertNotEqual(res_fail.returncode, 0)

    def test_f08r_06_empty_and_whitespace_binners_exit_2_across_modes(self) -> None:
        """Empty or whitespace-only --binners fails with exit code 2, prints valid binner guidance, and emits no partial plan or OUTDIR."""
        with tempfile.TemporaryDirectory(prefix="f08r_06_") as tmp:
            fix = StubPipelineFixture(Path(tmp))
            for idx, bad_binners in enumerate(("", "   ", " , ")):
                for mode_name, mode_flags in (
                    ("plan", ["--plan", "--plan-format", "json"]),
                    ("strict-plan", ["--plan", "--strict-plan", "--plan-format", "json"]),
                    ("dry-run", ["--dry-run"]),
                    ("normal", []),
                ):
                    with self.subTest(binners=repr(bad_binners), mode=mode_name):
                        out_dir = fix.root / f"out_b_{idx}_{mode_name}"
                        res = fix.run_cli(fix.base_exec_args(outdir=out_dir) + ["--binners", bad_binners] + mode_flags)
                        self.assertEqual(res.returncode, 2, f"Expected exit 2 for --binners {bad_binners!r} ({mode_name}), got {res.returncode}: {res.stderr}")
                        self.assertFalse(out_dir.exists())
                        self.assertEqual(res.stdout.strip(), "", f"Expected no partial plan on stdout for {mode_name}")
                        self.assertIn("--binners", res.stderr)
                        self.assertIn("vamb", res.stderr)
                        self.assertIn("metabinner", res.stderr)
                        self.assertIn("comebin", res.stderr)

            # Duplicate normalization and deterministic ordering remain intact.
            norm_out = fix.root / "out_norm_binners"
            r_norm = fix.run_cli([
                "--engine", "mamba",
                "--reads-dir", str(fix.reads_dir),
                "--outdir", str(norm_out),
                "--threads", "2", "--memory", "4",
                "--tmpdir", str(fix.tmpdir),
                "--kraken2-db", str(fix.kraken_db),
                "--checkm2-db", str(fix.checkm2_db),
                "--no-gtdbtk", "--no-coverm",
                "--binners", " comebin , vamb , comebin ",
                "--plan", "--plan-format", "json",
            ])
            self.assertEqual(r_norm.returncode, 0, r_norm.stderr)
            by_norm = _stage_map(json.loads(r_norm.stdout))
            self.assertEqual(by_norm["05a_vamb"]["planned_action"], "run")
            self.assertEqual(by_norm["05b_metabinner"]["planned_action"], "disabled")
            self.assertEqual(by_norm["05c_comebin"]["planned_action"], "run")
            self.assertEqual(by_norm["06_refinement"]["direct_dependencies"], ["05a_vamb", "05c_comebin"])


_F08S_BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def _f08s_build_bgzf_block(
    data: bytes,
    *,
    mtime: int = 0,
    xfl: int = 0,
    os_byte: int = 255,
    flg: int = 4,
    extra_subfields: Optional[bytes] = None,
    extra_after_extra: bytes = b"",
    override_bsize: Optional[int] = None,
    override_crc: Optional[int] = None,
    override_isize: Optional[int] = None,
    raw_cdata: Optional[bytes] = None,
    omit_bc: bool = False,
) -> bytes:
    """Independent BGZF block builder following RFC 1952 + SAMv1 Section 4.1."""
    if raw_cdata is None:
        comp = zlib.compressobj(level=6, wbits=-zlib.MAX_WBITS)
        cdata = comp.compress(data) + comp.flush()
    else:
        cdata = raw_cdata

    if extra_subfields is None:
        prefix_subfields = b""
    else:
        prefix_subfields = extra_subfields

    bc_placeholder_len = 0 if omit_bc else 6
    xlen = len(prefix_subfields) + bc_placeholder_len
    total_len = 12 + xlen + len(extra_after_extra) + len(cdata) + 8
    bsize = (total_len - 1) if override_bsize is None else override_bsize

    bc_subfield = b"" if omit_bc else struct.pack("<BBHH", ord("B"), ord("C"), 2, bsize & 0xFFFF)
    extra = prefix_subfields + bc_subfield
    hdr = struct.pack("<BBBBIBBH", 0x1F, 0x8B, 8, flg, mtime, xfl, os_byte, xlen) + extra + extra_after_extra
    crc = (zlib.crc32(data) & 0xFFFFFFFF) if override_crc is None else override_crc
    isize = (len(data) & 0xFFFFFFFF) if override_isize is None else override_isize
    ftr = struct.pack("<II", crc, isize)
    return hdr + cdata + ftr


def _f08s_build_bam_payload(
    header_text: bytes,
    refs: List[Tuple[bytes, int]],
    trailing_body: bytes = b"",
) -> bytes:
    """Build uncompressed BAM binary header + optional body bytes."""
    buf = bytearray(b"BAM\x01")
    buf += struct.pack("<i", len(header_text))
    buf += header_text
    buf += struct.pack("<i", len(refs))
    for name, ref_len in refs:
        buf += struct.pack("<i", len(name))
        buf += name
        buf += struct.pack("<i", ref_len)
    buf += trailing_body
    return bytes(buf)


def _f08s_build_bgzf_bam(
    header_text: bytes = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg1\tLN:2400\n",
    refs: Optional[List[Tuple[bytes, int]]] = None,
    trailing_body: bytes = b"",
    *,
    include_eof: bool = True,
    chunk_size: int = 65280,
) -> bytes:
    """Build a complete BGZF-framed BAM binary stream."""
    if refs is None:
        refs = [(b"ctg1\x00", 2400)]
    stream = _f08s_build_bam_payload(header_text, refs, trailing_body)
    out = bytearray()
    for off in range(0, len(stream), chunk_size):
        out += _f08s_build_bgzf_block(stream[off : off + chunk_size])
    if not stream:
        out += _f08s_build_bgzf_block(b"")
    if include_eof:
        out += _F08S_BGZF_EOF
    return bytes(out)


def _f08s_build_bai(
    refs: List[Tuple[List[Tuple[int, List[Tuple[int, int]]]], List[int]]],
    *,
    n_no_coor: Optional[int] = None,
) -> bytes:
    """Build BAI binary framing bytes from SAMv1 specification."""
    out = bytearray(b"BAI\x01")
    out += struct.pack("<i", len(refs))
    for bins, intervals in refs:
        out += struct.pack("<i", len(bins))
        for bin_id, chunks in bins:
            out += struct.pack("<Ii", bin_id, len(chunks))
            for cbeg, cend in chunks:
                out += struct.pack("<QQ", cbeg, cend)
        out += struct.pack("<i", len(intervals))
        for voff in intervals:
            out += struct.pack("<Q", voff)
    if n_no_coor is not None:
        out += struct.pack("<Q", n_no_coor)
    return bytes(out)


def _f08s_build_csi(
    min_shift: int,
    depth: int,
    aux: bytes,
    refs: List[List[Tuple[int, int, List[Tuple[int, int]]]]],
    *,
    n_no_coor: Optional[int] = None,
    bgzf: bool = True,
    include_eof: bool = True,
) -> bytes:
    """Build CSI binary framing bytes from CSIv1 specification (raw or BGZF)."""
    payload = bytearray(b"CSI\x01")
    payload += struct.pack("<iii", min_shift, depth, len(aux))
    payload += aux
    payload += struct.pack("<i", len(refs))
    for bins in refs:
        payload += struct.pack("<i", len(bins))
        for bin_id, loffset, chunks in bins:
            payload += struct.pack("<IQi", bin_id, loffset, len(chunks))
            for cbeg, cend in chunks:
                payload += struct.pack("<QQ", cbeg, cend)
    if n_no_coor is not None:
        payload += struct.pack("<Q", n_no_coor)
    if not bgzf:
        return bytes(payload)
    out = bytearray()
    for off in range(0, len(payload), 65280):
        out += _f08s_build_bgzf_block(bytes(payload[off : off + 65280]))
    if include_eof:
        out += _F08S_BGZF_EOF
    return bytes(out)


class TestF08SStructuralPriorProducts(unittest.TestCase):
    """Focused F-08S structural validation and before-start integration tests."""

    EXECUTION_PLAN_SCRIPT = REPO_ROOT / "scripts" / "execution_plan.py"

    def _run_validator_cli(self, product_type: str, path: Path | str) -> subprocess.CompletedProcess[str]:
        return _run_repo_python_subprocess(
            str(self.EXECUTION_PLAN_SCRIPT),
            "validate-product",
            f"--type={product_type}",
            f"--path={path}",
        )

    def _assert_diag_clean(self, proc: subprocess.CompletedProcess[str], product_type: str) -> None:
        self.assertEqual(proc.stdout, "", f"Validator leaked onto stdout: {proc.stdout!r}")
        self.assertIn(f"[Validation:{product_type}]", proc.stderr)
        self.assertLessEqual(len(proc.stderr), 320)
        for ch in proc.stderr.rstrip("\n"):
            self.assertTrue(0x20 <= ord(ch) <= 0x7E, f"Non-printable byte in stderr: {ord(ch):#x}")

    def test_validator_cli_contract_exit_codes_and_bounded_stderr(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f08s_cli_") as td:
            root = Path(td)
            valid_fq = root / "ok.fastq"
            valid_fq.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")

            # 0 = valid product, silent stdout & stderr
            r_ok = self._run_validator_cli("fastq", valid_fq)
            self.assertEqual(r_ok.returncode, 0, r_ok.stderr)
            self.assertEqual(r_ok.stdout, "")
            self.assertEqual(r_ok.stderr, "")

            # 1 = missing file and broken symlink
            missing = root / "missing.fastq"
            r_miss = self._run_validator_cli("fastq", missing)
            self.assertEqual(r_miss.returncode, 1)
            self._assert_diag_clean(r_miss, "fastq")

            broken_link = root / "broken.bai"
            broken_link.symlink_to(root / "nonexistent_target.bai")
            r_brk = self._run_validator_cli("bai", broken_link)
            self.assertEqual(r_brk.returncode, 1)
            self._assert_diag_clean(r_brk, "bai")

            # 2 = empty file, directory, binary payload sanitization, invalid CLI type
            empty = root / "empty.bam"
            empty.write_bytes(b"")
            r_emp = self._run_validator_cli("bam", empty)
            self.assertEqual(r_emp.returncode, 2)
            self._assert_diag_clean(r_emp, "bam")

            subdir = root / "subdir"
            subdir.mkdir()
            r_dir = self._run_validator_cli("csi", subdir)
            self.assertEqual(r_dir.returncode, 2)
            self._assert_diag_clean(r_dir, "csi")

            bin_garbage = root / "garbage.txt"
            bin_garbage.write_bytes(b"\x00\x01\x02\xfe\xffBINARY_PAYLOAD_" + (b"\x99" * 400))
            r_bin = self._run_validator_cli("kraken-output", bin_garbage)
            self.assertEqual(r_bin.returncode, 2)
            self._assert_diag_clean(r_bin, "kraken-output")

            r_bad_type = _run_repo_python_subprocess(
                str(self.EXECUTION_PLAN_SCRIPT),
                "validate-product",
                "--type=bogus",
                f"--path={valid_fq}",
            )
            self.assertEqual(r_bad_type.returncode, 2)
            self.assertEqual(r_bad_type.stdout, "")

            # 3 = unexpected internal failure
            with mock.patch.dict(
                execution_plan._PRODUCT_VALIDATOR_DISPATCH,
                {"fastq": mock.Mock(side_effect=RuntimeError("boom\x00internal"))},
            ):
                rc_int, msg_int = execution_plan.validate_product("fastq", str(valid_fq))
                self.assertEqual(rc_int, 3)
                self.assertIn("internal validator failure", msg_int)
                self.assertNotIn("\x00", msg_int)

    def test_fastq_full_stream_structural_matrix(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f08s_fastq_") as td:
            root = Path(td)
            # Valid variants
            multi_gz = root / "multi_member.fastq.gz"
            m1 = gzip.compress(b"@r1 desc length=4\nACGT\n+r1\n@+@+\n", mtime=0)
            m2 = gzip.compress(b"@r2 extra info\r\nACGTURYSWKMBDHVN*.\r\n+\r\nIIIIIIIIIIIIIIIIII\r\n", mtime=0)
            multi_gz.write_bytes(m1 + m2)

            large_valid_records = b"".join(
                f"@read_{i} lane=1\n{'ACGT' * 25}\n+\n{'F' * 100}\n".encode("utf-8")
                for i in range(600)
            )
            valid_cases: List[Tuple[str, bytes]] = [
                ("uncompressed_lf.fastq", b"@r1\nACGT\n+\nIIII\n"),
                ("uncompressed_crlf.fq", b"@r1 desc\r\nACGTN\r\n+r1\r\n!#$%&\r\n@r2\r\nTTTT\r\n+\r\n@+@+\r\n"),
                ("extended_alphabet.fastq", b"@r1\nACGTURYSWKMBDHVNacgt*-\n+\nIIIIIIIIIIIIIIIIIIIIII\n"),
                ("qual_symbols_at_plus.fastq", b"@r1\nACGT\n+\n@+@+\n"),
                ("valid_gz.fastq.gz", gzip.compress(b"@r1 info\nACGT\n+\nIIII\n@r2\nTTTT\n+\n@@@@\n", mtime=0)),
                ("large_stream.fastq.gz", gzip.compress(large_valid_records, mtime=0)),
            ]
            for name, payload in valid_cases:
                with self.subTest(valid_fastq=name):
                    p = root / name
                    p.write_bytes(payload)
                    r = self._run_validator_cli("fastq", p)
                    self.assertEqual(r.returncode, 0, f"{name} failed: {r.stderr}")
            r_multi = self._run_validator_cli("fastq", multi_gz)
            self.assertEqual(r_multi.returncode, 0, r_multi.stderr)

            # Invalid variants (including full-stream tail mismatch > 100KB into file)
            valid_gz = gzip.compress(b"@r1\nACGT\n+\nIIII\n", mtime=0)
            bad_crc_gz = valid_gz[:-8] + struct.pack("<I", 0xDEADBEEF) + valid_gz[-4:]
            large_tail_mismatch = large_valid_records + b"@tail_bad\nACGTACGT\n+\nIIII\n"
            invalid_cases: List[Tuple[str, bytes]] = [
                ("empty.fastq", b""),
                ("one_line.fastq", b"@r1\n"),
                ("two_lines.fastq", b"@r1\nACGT\n"),
                ("three_lines.fastq", b"@r1\nACGT\n+\n"),
                ("five_lines.fastq", b"@r1\nACGT\n+\nIIII\n@r2\n"),
                ("truncated_second_record.fastq", b"@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\n"),
                ("invalid_header_fasta.fastq", b">r1\nACGT\n+\nIIII\n"),
                ("invalid_header_no_at.fastq", b"r1\nACGT\n+\nIIII\n"),
                ("invalid_header_bare_at.fastq", b"@\nACGT\n+\nIIII\n"),
                ("invalid_header_blank_at.fastq", b"@   \nACGT\n+\nIIII\n"),
                ("invalid_plus.fastq", b"@r1\nACGT\n-\nIIII\n"),
                ("empty_seq.fastq", b"@r1\n\n+\nIIII\n"),
                ("empty_qual.fastq", b"@r1\nACGT\n+\n\n"),
                ("shorter_qual.fastq", b"@r1\nACGTACGT\n+\nIIII\n"),
                ("longer_qual.fastq", b"@r1\nACGT\n+\nIIIIIIII\n"),
                ("second_rec_mismatch.fastq", b"@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIII\n"),
                ("large_tail_mismatch.fastq.gz", gzip.compress(large_tail_mismatch, mtime=0)),
                ("plain_named_gz.fastq.gz", b"@r1\nACGT\n+\nIIII\n"),
                ("truncated_gz.fastq.gz", valid_gz[:-4]),
                ("corrupt_gz.fastq.gz", b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xffCORRUPT"),
                ("bad_crc_gz.fastq.gz", bad_crc_gz),
                ("trailing_junk_gz.fastq.gz", valid_gz + b"TRAILING_BYTES"),
            ]
            for name, payload in invalid_cases:
                with self.subTest(invalid_fastq=name):
                    p = root / name
                    p.write_bytes(payload)
                    r = self._run_validator_cli("fastq", p)
                    self.assertEqual(r.returncode, 2, f"{name} unexpectedly got {r.returncode}: {r.stderr}")
                    self._assert_diag_clean(r, "fastq")

    def test_bgzf_and_bam_block_and_header_matrix(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f08s_bam_") as td:
            root = Path(td)
            # Valid minimal BAM
            min_bam = _f08s_build_bgzf_bam(header_text=b"", refs=[])
            # Valid large-header BAM (200 KB header text across multiple BGZF blocks)
            large_hdr_text = b"@HD\tVN:1.6\tSO:coordinate\n" + (b"@CO\t" + (b"H" * 199900) + b"\n")
            large_hdr_bam = _f08s_build_bgzf_bam(header_text=large_hdr_text, refs=[(b"ctg1\x00", 5000)])
            # Valid > 1 MiB BAM on disk (incompressible PRNG body blocks)
            rng = random.Random(20261117)
            incomp_body = rng.randbytes(1_200_000)
            large_file_bam = _f08s_build_bgzf_bam(
                header_text=b"@HD\tVN:1.6\tSO:coordinate\n",
                refs=[(b"ctg1\x00", 2400), (b"ctg2\x00", 3600)],
                trailing_body=incomp_body,
            )
            self.assertGreater(len(large_file_bam), 1_048_576)

            # Valid BGZF block with extra subfield before BC and optional FNAME/FCOMMENT/FHCRC
            bam_payload = _f08s_build_bam_payload(b"@HD\tVN:1.6\n", [(b"c1\x00", 100)])
            extra_before = struct.pack("<BBH", ord("Z"), ord("Z"), 2) + b"\x11\x22"
            fname_fcomment = b"test.bam\x00comment\x00"
            # Compute FHCRC over header before FHCRC
            pre_blk = _f08s_build_bgzf_block(
                bam_payload,
                flg=4 | 8 | 16 | 2,
                extra_subfields=extra_before,
                extra_after_extra=fname_fcomment + b"\x00\x00",
            )
            hdr_before_hcrc = pre_blk[: 12 + len(extra_before) + 6 + len(fname_fcomment)]
            hcrc = zlib.crc32(hdr_before_hcrc) & 0xFFFF
            blk_with_flags = _f08s_build_bgzf_block(
                bam_payload,
                flg=4 | 8 | 16 | 2,
                extra_subfields=extra_before,
                extra_after_extra=fname_fcomment + struct.pack("<H", hcrc),
            ) + _F08S_BGZF_EOF

            for name, payload in (
                ("min.bam", min_bam),
                ("large_hdr.bam", large_hdr_bam),
                ("over_1mib.bam", large_file_bam),
                ("optional_flags.bam", blk_with_flags),
            ):
                with self.subTest(valid_bam=name):
                    p = root / name
                    p.write_bytes(payload)
                    r = self._run_validator_cli("bam", p)
                    self.assertEqual(r.returncode, 0, f"{name} failed: {r.stderr}")

            # Invalid BAM / BGZF cases
            raw_bam = _f08s_build_bam_payload(b"@HD\tVN:1.6\n", [(b"ctg1\x00", 100)])
            plain_gz_bam = gzip.compress(raw_bam, mtime=0)
            valid_std_bam = _f08s_build_bgzf_bam()
            two_block_bam = _f08s_build_bgzf_bam(trailing_body=b"\x01" * 70000)

            bad_magic_bgzf = _f08s_build_bgzf_block(b"SAM\x01" + raw_bam[4:]) + _F08S_BGZF_EOF
            missing_bc = _f08s_build_bgzf_block(
                raw_bam, extra_subfields=struct.pack("<BBH", ord("X"), ord("Y"), 2) + b"\x00\x00", omit_bc=True
            ) + _F08S_BGZF_EOF
            bad_bsize = _f08s_build_bgzf_block(raw_bam, override_bsize=10) + _F08S_BGZF_EOF
            bad_crc = _f08s_build_bgzf_block(raw_bam, override_crc=0x12345678) + _F08S_BGZF_EOF
            bad_isize = _f08s_build_bgzf_block(raw_bam, override_isize=len(raw_bam) + 1) + _F08S_BGZF_EOF
            bad_deflate = _f08s_build_bgzf_block(raw_bam, raw_cdata=b"\xff\xff\xff\xff") + _F08S_BGZF_EOF
            non_canon_eof = _f08s_build_bgzf_bam(include_eof=False) + _f08s_build_bgzf_block(b"", mtime=1)
            dup_bc = (
                _f08s_build_bgzf_block(
                    raw_bam,
                    extra_subfields=struct.pack("<BBHH", ord("B"), ord("C"), 2, 100),
                )
                + _F08S_BGZF_EOF
            )
            bad_bc_len = (
                _f08s_build_bgzf_block(
                    raw_bam,
                    extra_subfields=struct.pack("<BBH", ord("B"), ord("C"), 1) + b"\x00",
                    omit_bc=True,
                )
                + _F08S_BGZF_EOF
            )

            incomplete_headers: List[Tuple[str, bytes]] = [
                ("hdr_only_magic", b"BAM\x01"),
                ("hdr_neg_l_text", b"BAM\x01" + struct.pack("<i", -1)),
                ("hdr_trunc_text", b"BAM\x01" + struct.pack("<i", 20) + b"SHORT"),
                ("hdr_no_nref", b"BAM\x01" + struct.pack("<i", 0)),
                ("hdr_neg_nref", b"BAM\x01" + struct.pack("<ii", 0, -1)),
                ("hdr_zero_lname", b"BAM\x01" + struct.pack("<iii", 0, 1, 0) + struct.pack("<i", 10)),
                ("hdr_huge_lname", b"BAM\x01" + struct.pack("<iii", 0, 1, 2_000_000) + b"x\x00" + struct.pack("<i", 10)),
                ("hdr_trunc_refname", b"BAM\x01" + struct.pack("<iii", 0, 1, 10) + b"ctg1\x00"),
                ("hdr_non_nul_refname", b"BAM\x01" + struct.pack("<iii", 0, 1, 4) + b"ctg1" + struct.pack("<i", 10)),
                ("hdr_neg_lref", b"BAM\x01" + struct.pack("<iii", 0, 1, 5) + b"ctg1\x00" + struct.pack("<i", -5)),
                ("hdr_missing_lref", b"BAM\x01" + struct.pack("<iii", 0, 1, 5) + b"ctg1\x00"),
            ]

            invalid_bams: List[Tuple[str, bytes]] = [
                ("empty.bam", b""),
                ("raw_uncompressed.bam", raw_bam),
                ("plain_gzip.bam", plain_gz_bam),
                ("not_bam_magic.bam", bad_magic_bgzf),
                ("missing_bc.bam", missing_bc),
                ("dup_bc.bam", dup_bc),
                ("bad_bc_len.bam", bad_bc_len),
                ("bad_bsize.bam", bad_bsize),
                ("bad_crc.bam", bad_crc),
                ("bad_isize.bam", bad_isize),
                ("bad_deflate.bam", bad_deflate),
                ("trunc_hdr.bam", valid_std_bam[:8]),
                ("trunc_mid_block.bam", two_block_bam[:40]),
                ("trunc_final_block.bam", valid_std_bam[:-5]),
                ("missing_eof.bam", _f08s_build_bgzf_bam(include_eof=False)),
                ("non_canonical_eof.bam", non_canon_eof),
                ("trailing_after_eof_byte.bam", valid_std_bam + b"\x00"),
                ("trailing_after_eof_block.bam", valid_std_bam + _F08S_BGZF_EOF),
            ] + [
                (f"{lbl}.bam", _f08s_build_bgzf_block(pl) + _F08S_BGZF_EOF)
                for lbl, pl in incomplete_headers
            ]

            for name, payload in invalid_bams:
                with self.subTest(invalid_bam=name):
                    p = root / name
                    p.write_bytes(payload)
                    r = self._run_validator_cli("bam", p)
                    self.assertEqual(r.returncode, 2, f"{name} unexpectedly got {r.returncode}: {r.stderr}")
                    self._assert_diag_clean(r, "bam")

    def test_bai_and_csi_framing_matrix(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f08s_idx_") as td:
            root = Path(td)
            # Valid BAI cases (including pseudo-bin 37450 with n_mapped > n_unmapped in chunk 1)
            valid_bai_cases: List[Tuple[str, bytes]] = [
                ("empty_refs.bai", _f08s_build_bai([])),
                ("standard.bai", _f08s_build_bai([([(4681, [(100, 200)])], [100, 150])])),
                ("with_nocoor.bai", _f08s_build_bai([([(0, [(10, 50)])], [10])], n_no_coor=42)),
                (
                    "pseudo_bin_counts.bai",
                    _f08s_build_bai(
                        [([(4681, [(100, 200)]), (37450, [(100, 200), (500, 0)])], [100])],
                        n_no_coor=0,
                    ),
                ),
            ]
            for name, payload in valid_bai_cases:
                with self.subTest(valid_bai=name):
                    p = root / name
                    p.write_bytes(payload)
                    self.assertEqual(self._run_validator_cli("bai", p).returncode, 0)

            valid_std_bai = valid_bai_cases[1][1]
            invalid_bai_cases: List[Tuple[str, bytes]] = [
                ("empty.bai", b""),
                ("magic_only.bai", b"BAI\x01"),
                ("trunc_nref.bai", b"BAI\x01\x01\x00"),
                ("neg_nref.bai", b"BAI\x01" + struct.pack("<i", -1)),
                ("huge_nref.bai", b"BAI\x01" + struct.pack("<i", 1_000_000)),
                ("neg_nbin.bai", b"BAI\x01" + struct.pack("<ii", 1, -1)),
                ("huge_nbin.bai", b"BAI\x01" + struct.pack("<ii", 1, 500_000)),
                ("trunc_bin.bai", valid_std_bai[:14]),
                ("neg_nchunk.bai", b"BAI\x01" + struct.pack("<iiIi", 1, 1, 0, -1)),
                ("huge_nchunk.bai", b"BAI\x01" + struct.pack("<iiIi", 1, 1, 0, 500_000)),
                ("trunc_chunk.bai", valid_std_bai[:24]),
                ("reversed_chunk.bai", _f08s_build_bai([([(4681, [(200, 100)])], [])])),
                ("reversed_pseudobin_chunk0.bai", _f08s_build_bai([([(37450, [(300, 100), (5, 0)])], [])])),
                ("neg_nintv.bai", b"BAI\x01" + struct.pack("<iii", 1, 0, -1)),
                ("huge_nintv.bai", b"BAI\x01" + struct.pack("<iii", 1, 0, 500_000)),
                ("trunc_intv.bai", valid_std_bai[:-4]),
                ("trailing_3b.bai", valid_std_bai + b"\x01\x02\x03"),
                ("trailing_16b.bai", valid_std_bai + (b"\x00" * 16)),
                ("raw_csi_as_bai.bai", _f08s_build_csi(14, 5, b"", [], bgzf=False)),
                ("bgzf_csi_as_bai.bai", _f08s_build_csi(14, 5, b"", [], bgzf=True)),
            ]
            for name, payload in invalid_bai_cases:
                with self.subTest(invalid_bai=name):
                    p = root / name
                    p.write_bytes(payload)
                    r = self._run_validator_cli("bai", p)
                    self.assertEqual(r.returncode, 2, f"{name} unexpectedly got {r.returncode}: {r.stderr}")
                    self._assert_diag_clean(r, "bai")

            # Valid CSI cases (raw + BGZF + aux + n_no_coor + meta_bin counts)
            meta_bin_d5 = ((1 << (3 * (5 + 1))) - 1) // 7 + 1
            valid_csi_cases: List[Tuple[str, bytes]] = [
                ("raw_empty.csi", _f08s_build_csi(14, 5, b"", [], bgzf=False)),
                (
                    "raw_full.csi",
                    _f08s_build_csi(14, 5, b"AUX_DATA", [[(4681, 100, [(100, 200)])]], n_no_coor=7, bgzf=False),
                ),
                (
                    "bgzf_full.csi",
                    _f08s_build_csi(
                        14, 5, b"AUX", [[(4681, 100, [(100, 200)]), (meta_bin_d5, 0, [(100, 200), (25, 0)])]], n_no_coor=0, bgzf=True
                    ),
                ),
                ("bgzf_d0.csi", _f08s_build_csi(14, 0, b"", [[(2, 0, [(10, 20), (5, 0)])]], n_no_coor=0, bgzf=True)),
            ]
            for name, payload in valid_csi_cases:
                with self.subTest(valid_csi=name):
                    p = root / name
                    p.write_bytes(payload)
                    self.assertEqual(self._run_validator_cli("csi", p).returncode, 0)

            raw_csi = valid_csi_cases[1][1]
            bgzf_csi = valid_csi_cases[2][1]
            plain_gz_csi = gzip.compress(raw_csi, mtime=0)
            invalid_csi_cases: List[Tuple[str, bytes]] = [
                ("empty.csi", b""),
                ("magic_only.csi", b"CSI\x01"),
                ("trunc_hdr.csi", raw_csi[:10]),
                ("neg_min_shift.csi", _f08s_build_csi(-1, 5, b"", [], bgzf=False)),
                ("huge_min_shift.csi", _f08s_build_csi(99, 5, b"", [], bgzf=False)),
                ("neg_depth.csi", _f08s_build_csi(14, -1, b"", [], bgzf=False)),
                ("huge_depth.csi", _f08s_build_csi(14, 11, b"", [], bgzf=False)),
                ("neg_laux.csi", b"CSI\x01" + struct.pack("<iii", 14, 5, -1)),
                ("huge_laux.csi", b"CSI\x01" + struct.pack("<iii", 14, 5, 1_000_000)),
                ("trunc_aux.csi", b"CSI\x01" + struct.pack("<iii", 14, 5, 20) + b"SHORT"),
                ("neg_nref.csi", b"CSI\x01" + struct.pack("<iiii", 14, 5, 0, -1)),
                ("huge_nref.csi", b"CSI\x01" + struct.pack("<iiii", 14, 5, 0, 1_000_000)),
                ("trunc_bin.csi", raw_csi[:28]),
                ("neg_nbin.csi", b"CSI\x01" + struct.pack("<iiiii", 14, 5, 0, 1, -1)),
                ("huge_nbin.csi", b"CSI\x01" + struct.pack("<iiiii", 14, 5, 0, 1, 500_000)),
                ("neg_nchunk.csi", b"CSI\x01" + struct.pack("<iiiiiIQi", 14, 5, 0, 1, 1, 0, 0, -1)),
                ("huge_nchunk.csi", b"CSI\x01" + struct.pack("<iiiiiIQi", 14, 5, 0, 1, 1, 0, 0, 500_000)),
                ("reversed_chunk.csi", _f08s_build_csi(14, 5, b"", [[(4681, 100, [(500, 100)])]], bgzf=False)),
                ("trailing_4b.csi", raw_csi[:-4]),
                ("trailing_12b.csi", raw_csi + b"EXTRA_BYTES!"),
                ("bgzf_trunc.csi", bgzf_csi[:-5]),
                ("bgzf_missing_eof.csi", _f08s_build_csi(14, 5, b"", [], bgzf=True, include_eof=False)),
                ("plain_gz.csi", plain_gz_csi),
                ("bai_as_csi.csi", valid_std_bai),
                ("bgzf_bam_as_csi.csi", _f08s_build_bgzf_bam()),
            ]
            for name, payload in invalid_csi_cases:
                with self.subTest(invalid_csi=name):
                    p = root / name
                    p.write_bytes(payload)
                    r = self._run_validator_cli("csi", p)
                    self.assertEqual(r.returncode, 2, f"{name} unexpectedly got {r.returncode}: {r.stderr}")
                    self._assert_diag_clean(r, "csi")

    def test_binary_validators_bounded_adversarial_and_truncation_fuzz(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f08s_fuzz_") as td:
            root = Path(td)
            rng = random.Random(4242)
            sample_path = root / "fuzz.bin"

            # 1) Exhaustive byte-by-byte truncation on valid BAM, BAI, and BGZF-CSI
            valid_bam = _f08s_build_bgzf_bam(header_text=b"@HD\tVN:1.6\n", refs=[(b"c1\x00", 500)])
            valid_bai = _f08s_build_bai([([(4681, [(10, 20)])], [10])], n_no_coor=0)
            valid_csi = _f08s_build_csi(14, 5, b"aux", [[(4681, 10, [(10, 20)])]], n_no_coor=0, bgzf=True)
            for ptype, full_bytes in (("bam", valid_bam), ("bai", valid_bai), ("csi", valid_csi)):
                for cut in range(len(full_bytes)):
                    # Valid BAI without n_no_coor is valid at len(full_bytes) - 8
                    if ptype == "bai" and cut == len(valid_bai) - 8:
                        continue
                    sample_path.write_bytes(full_bytes[:cut])
                    rc, msg = execution_plan.validate_product(ptype, str(sample_path))
                    self.assertEqual(rc, 2, f"{ptype} truncated at {cut}/{len(full_bytes)} got rc={rc}: {msg}")

            # 2) Random short inputs, valid magic + random bytes, all-0xff counts, and huge counts
            adversarial_payloads: List[bytes] = [
                b"\xff" * 64,
                b"BAI\x01" + (b"\xff" * 64),
                b"CSI\x01" + (b"\xff" * 64),
                b"BAI\x01" + struct.pack("<i", 0x7FFFFFFF) + (b"\x00" * 32),
                b"CSI\x01" + struct.pack("<iiii", 14, 5, 0x7FFFFFFF, 0x7FFFFFFF) + (b"\x00" * 32),
                _f08s_build_bgzf_block(b"BAM\x01" + struct.pack("<i", 0x7FFFFFFF) + b"\x00" * 16) + _F08S_BGZF_EOF,
                _f08s_build_bgzf_block(b"BAM\x01" + struct.pack("<ii", 0, 0x7FFFFFFF) + b"\x00" * 16) + _F08S_BGZF_EOF,
                _f08s_build_bgzf_block(b"CSI\x01" + struct.pack("<iiii", 14, 5, 0, 0x7FFFFFFF)) + _F08S_BGZF_EOF,
            ]
            for i in range(25):
                ln = rng.randint(1, 48)
                adversarial_payloads.append(rng.randbytes(ln))
                adversarial_payloads.append(b"BAI\x01" + rng.randbytes(ln))
                adversarial_payloads.append(b"CSI\x01" + rng.randbytes(ln))
                adversarial_payloads.append(b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00" + rng.randbytes(ln))

            for idx, payload in enumerate(adversarial_payloads):
                sample_path.write_bytes(payload)
                for ptype in ("bam", "bai", "csi"):
                    rc, msg = execution_plan.validate_product(ptype, str(sample_path))
                    self.assertEqual(rc, 2, f"Adversarial #{idx} under {ptype} returned rc={rc} ({msg})")
                    self.assertLessEqual(len(msg), 240)

    def test_kraken_bracken_and_jgi_depth_typed_matrix(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f08s_tsv_") as td:
            root = Path(td)

            # Kraken output
            valid_ko = [
                "C\tread_1\t562\t100\t562:66\n",
                "U\tread_2\t0\t150|150\t0:116 |:| 0:116\nC\tread_3\t562\t150|150\t562:100 A:16 |:| 562:116\n",
            ]
            invalid_ko = [
                "",
                "C\tread_1\t562\t100\n",  # missing hit-list
                "C\tread_1\t562\t100\t562:66\textra_col\n",  # extra tab column
                "X\tread_1\t562\t100\t562:66\n",  # invalid classification code
                "C\t\t562\t100\t562:66\n",  # empty read ID
                "C\tread_1\tabc\t100\t562:66\n",  # nonnumeric taxid
                "C\tread_1\t-5\t100\t562:66\n",  # negative taxid
                "C\tread_1\t562\t0\t562:66\n",  # zero length
                "C\tread_1\t562\t-100\t562:66\n",  # negative length
                "C\tread_1\t562\t100|0\t562:66\n",  # zero paired length
                "C\tread_1\t562\t100|\t562:66\n",  # malformed paired length
                "C\tread_1\t562\t100|100|100\t562:66\n",  # triple length
                "C\tread_1\t562\t100\t   \n",  # blank hit-list
            ]
            for i, text in enumerate(valid_ko):
                p = root / f"ko_ok_{i}.txt"
                p.write_text(text, encoding="utf-8")
                self.assertEqual(self._run_validator_cli("kraken-output", p).returncode, 0)
            for i, text in enumerate(invalid_ko):
                p = root / f"ko_bad_{i}.txt"
                p.write_text(text, encoding="utf-8")
                self.assertEqual(self._run_validator_cli("kraken-output", p).returncode, 2, f"ko_bad_{i}")

            # Kraken report
            valid_kr = [
                "100.00\t10\t0\tR\t1\troot\n 50.00\t5\t5\tS\t562\t    Escherichia coli\n  0.00\t0\t0\tU\t0\tunclassified\n",
            ]
            invalid_kr = [
                "",
                "pct\tclade\tdirect\trank\ttaxid\tname\n",  # header-only
                "NaN\t2\t2\tS\t562\tEscherichia coli\n",
                "Infinity\t2\t2\tS\t562\tEscherichia coli\n",
                "-inf\t2\t2\tS\t562\tEscherichia coli\n",
                "-1.0\t2\t2\tS\t562\tEscherichia coli\n",
                "100.01\t2\t2\tS\t562\tEscherichia coli\n",
                "50.0\t-2\t0\tS\t562\tEscherichia coli\n",
                "50.0\t2\t-1\tS\t562\tEscherichia coli\n",
                "50.0\t2\t3\tS\t562\tEscherichia coli\n",  # direct > clade
                "50.0\t2\t2\t\t562\tEscherichia coli\n",  # empty rank
                "50.0\t2\t2\tS\t-5\tEscherichia coli\n",  # negative taxid
                "50.0\t2\t2\tS\t562\t   \n",  # empty name
                "50.0\t2\t2\tS\t562\n",  # missing column
            ]
            for i, text in enumerate(valid_kr):
                p = root / f"kr_ok_{i}.txt"
                p.write_text(text, encoding="utf-8")
                self.assertEqual(self._run_validator_cli("kraken-report", p).returncode, 0)
            for i, text in enumerate(invalid_kr):
                p = root / f"kr_bad_{i}.txt"
                p.write_text(text, encoding="utf-8")
                self.assertEqual(self._run_validator_cli("kraken-report", p).returncode, 2, f"kr_bad_{i}")

            # Bracken
            br_hdr = "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
            valid_br = [
                br_hdr + "Escherichia coli\t562\tS\t10\t2\t12\t1.00000\n",
                br_hdr.rstrip("\n") + "\textra_note\nEscherichia coli\t562\tS\t10\t0\t10\t0.0\tok\n",
            ]
            invalid_br = [
                "",
                br_hdr,  # header-only
                "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\nE. coli\t562\tS\t2\t0\t2\n",  # missing col
                br_hdr + "\t562\tS\t2\t0\t2\t1.0\n",  # empty name
                br_hdr + "E. coli\t-5\tS\t2\t0\t2\t1.0\n",  # negative taxid
                br_hdr + "E. coli\t562\t\t2\t0\t2\t1.0\n",  # empty level
                br_hdr + "E. coli\t562\tS\tNaN\t0\t2\t1.0\n",
                br_hdr + "E. coli\t562\tS\t2\t-1\t2\t1.0\n",
                br_hdr + "E. coli\t562\tS\t2\t0\tInfinity\t1.0\n",
                br_hdr + "E. coli\t562\tS\t2\t0\t2\tNaN\n",
                br_hdr + "E. coli\t562\tS\t2\t0\t2\t1.05\n",  # fraction > 1
                br_hdr + "E. coli\t562\tS\t2\t0\t2\t-0.1\n",  # fraction < 0
                br_hdr + "E. coli\t562\tS\t2\t0\t2\ttext\n",
                br_hdr + "E. coli\t562\tS\t2\t0\t2\n",  # inconsistent row width
            ]
            for i, text in enumerate(valid_br):
                p = root / f"br_ok_{i}.txt"
                p.write_text(text, encoding="utf-8")
                self.assertEqual(self._run_validator_cli("bracken", p).returncode, 0)
            for i, text in enumerate(invalid_br):
                p = root / f"br_bad_{i}.txt"
                p.write_text(text, encoding="utf-8")
                self.assertEqual(self._run_validator_cli("bracken", p).returncode, 2, f"br_bad_{i}")

            # JGI depth
            jgi_hdr = "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\n"
            valid_jgi = [
                jgi_hdr + "ctg1\t2400\t12.5\t12.5\t0.1\nctg2\t1000\t0\t0.0\t1.5e-3\n",
                "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\nctg1\t2400\t12.5\t12.5\n",
            ]
            invalid_jgi = [
                "",
                jgi_hdr,  # header-only
                "contigName\tcontigLen\ttotalAvgDepth\nctg1\t2400\t12.5\n",  # missing sample column
                "contigName\tcontigLen\ttotalAvgDepth\ts1.bam-var\nctg1\t2400\t12.5\t0.1\n",  # orphan -var
                jgi_hdr + "\t2400\t12.5\t12.5\t0.1\n",  # empty contigName
                jgi_hdr + "ctg1\t2400\t12.5\t12.5\t0.1\nctg1\t2400\t1.0\t1.0\t0.0\n",  # duplicate contigName
                jgi_hdr + "ctg1\t0\t12.5\t12.5\t0.1\n",  # contigLen <= 0
                jgi_hdr + "ctg1\t-100\t12.5\t12.5\t0.1\n",
                jgi_hdr + "ctg1\t2400\tNaN\t12.5\t0.1\n",
                jgi_hdr + "ctg1\t2400\tInfinity\t12.5\t0.1\n",
                jgi_hdr + "ctg1\t2400\t-1.0\t12.5\t0.1\n",
                jgi_hdr + "ctg1\t2400\t12.5\t-0.5\t0.1\n",  # negative sample depth
                jgi_hdr + "ctg1\t2400\t12.5\t12.5\t-0.1\n",  # negative variance
                jgi_hdr + "ctg1\t2400\t12.5\tNaN\t0.1\n",
                jgi_hdr + "ctg1\t2400\t12.5\t12.5\tInf\n",
                jgi_hdr + "ctg1\t2400\t12.5\t12.5\n",  # inconsistent row width
            ]
            for i, text in enumerate(valid_jgi):
                p = root / f"jgi_ok_{i}.txt"
                p.write_text(text, encoding="utf-8")
                self.assertEqual(self._run_validator_cli("jgi-depth", p).returncode, 0)
            for i, text in enumerate(invalid_jgi):
                p = root / f"jgi_bad_{i}.txt"
                p.write_text(text, encoding="utf-8")
                self.assertEqual(self._run_validator_cli("jgi-depth", p).returncode, 2, f"jgi_bad_{i}")

    def test_retained_structural_validators_section11(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f08s_sec11_") as td:
            fix = StubPipelineFixture(Path(td))
            full_args = [
                "--engine", "mamba",
                "--reads-dir", str(fix.reads_dir),
                "--outdir", str(fix.outdir),
                "--threads", "2", "--memory", "4",
                "--tmpdir", str(fix.tmpdir),
                "--kraken2-db", str(fix.kraken_db),
                "--checkm2-db", str(fix.checkm2_db),
                "--binners", "vamb",
                "--no-reassembly", "--no-gtdbtk", "--no-coverm",
            ]
            self.assertEqual(fix.run_cli(full_args).returncode, 0)

            # Seed valid GTDB-Tk and CoverM checkpoint + outputs to test retained Section 11 contracts
            gtdb_dir = fix.outdir / "10_gtdbtk"
            gtdb_dir.mkdir(parents=True, exist_ok=True)
            (gtdb_dir / "gtdbtk.bac120.summary.tsv").write_text(
                "user_genome\tclassification\nbin_1\td__Bacteria;p__Pseudomonadota\n", encoding="utf-8"
            )
            cov_dir = fix.outdir / "11_abundance"
            cov_dir.mkdir(parents=True, exist_ok=True)
            (cov_dir / "abundance_sample1.tsv").write_text("Genome\tRelative Abundance (%)\nbin_1\t100.0\n", encoding="utf-8")

            # Verify valid fixtures pass validate_step_products and corrupt cases fail
            def check_step_product(step: str, mutator, expected_ok: bool, tag: str) -> None:
                work = fix.root / f"sec11_{tag}"
                shutil.copytree(fix.outdir, work, symlinks=True)
                mutator(work)
                probe = (
                    'set -euo pipefail; script_path="$1"; shift; '
                    'source "${script_path}" "$@" >/dev/null 2>&1; '
                    'validate_step_products "${STEP_TO_CHECK}"'
                )
                env = fix.build_env()
                env["STEP_TO_CHECK"] = step
                res = subprocess.run(
                    [
                        "bash", "-c", probe, "bash", str(SCRIPT_PATH),
                        "--engine", "mamba", "--reads-dir", str(fix.reads_dir),
                        "--outdir", str(work), "--threads", "2", "--memory", "4",
                        "--tmpdir", str(fix.tmpdir), "--kraken2-db", str(fix.kraken_db),
                        "--checkm2-db", str(fix.checkm2_db), "--binners", "vamb",
                        "--no-reassembly",
                    ],
                    capture_output=True, text=True, env=env, cwd=str(REPO_ROOT),
                )
                if expected_ok:
                    self.assertEqual(res.returncode, 0, f"{tag} failed: {res.stderr}")
                else:
                    self.assertNotEqual(res.returncode, 0, f"{tag} unexpectedly passed")

            check_step_product("02_megahit", lambda o: None, True, "valid_fasta")
            check_step_product(
                "02_megahit",
                lambda o: (o / "02_assembly" / "final.contigs.fa").write_text(">only_hdr\n", encoding="utf-8"),
                False,
                "fasta_header_without_seq",
            )
            check_step_product("08_checkm2", lambda o: None, True, "valid_checkm2")
            check_step_product(
                "08_checkm2",
                lambda o: (o / "08_checkm2" / "quality_report.tsv").write_text("a\tb\n1\t2\n", encoding="utf-8"),
                False,
                "checkm2_two_line_arbitrary",
            )
            check_step_product("09_filter_mags", lambda o: None, True, "valid_mag_filter")
            check_step_product(
                "09_filter_mags",
                lambda o: (o / "09_mags" / "bin_1.fa").unlink(),
                False,
                "retained_mag_missing",
            )
            check_step_product(
                "09_filter_mags",
                lambda o: (o / "09_mags" / "mag_filter_manifest.tsv").write_text(
                    (o / "09_mags" / "mag_filter_manifest.tsv").read_text(encoding="utf-8")
                    + (o / "09_mags" / "mag_filter_manifest.tsv").read_text(encoding="utf-8").splitlines(True)[1],
                    encoding="utf-8",
                ),
                False,
                "duplicate_retained_mag",
            )
            check_step_product("10_gtdbtk", lambda o: None, True, "valid_gtdbtk")
            check_step_product(
                "10_gtdbtk",
                lambda o: (o / "10_gtdbtk" / "gtdbtk.bac120.summary.tsv").write_text("col1\tcol2\nbin_1\tbac\n", encoding="utf-8"),
                False,
                "gtdbtk_missing_header",
            )
            check_step_product("11_coverm", lambda o: None, True, "valid_coverm")
            check_step_product(
                "11_coverm",
                lambda o: (o / "11_abundance" / "abundance_sample1.tsv").write_text("Genome\tRel\n", encoding="utf-8"),
                False,
                "coverm_header_only",
            )

    def test_production_before_start_integration_matrix(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f08s_prod_") as td:
            fix = StubPipelineFixture(Path(td))
            init_args = [
                "--engine", "mamba",
                "--reads-dir", str(fix.reads_dir),
                "--outdir", str(fix.outdir),
                "--threads", "2", "--memory", "4",
                "--tmpdir", str(fix.tmpdir),
                "--kraken2-db", str(fix.kraken_db),
                "--checkm2-db", str(fix.checkm2_db),
                "--binners", "vamb",
                "--no-reassembly", "--no-gtdbtk", "--no-coverm",
            ]
            r_init = fix.run_cli(init_args)
            self.assertEqual(r_init.returncode, 0, r_init.stderr)

            # Build a PATH without samtools so we prove before-start validation never invokes samtools
            no_samtools_bin = fix.root / "no_samtools_bin"
            no_samtools_bin.mkdir()
            for exe in fix.stub_bin.iterdir():
                if exe.name != "samtools":
                    (no_samtools_bin / exe.name).symlink_to(exe)
            filtered_path = f"{no_samtools_bin}:/usr/bin:/bin"
            # Wait: /usr/bin might contain host samtools, so provide a trap samtools in no_samtools_bin that fails hard if invoked
            trap_samtools = no_samtools_bin / "samtools"
            trap_samtools.write_text("#!/usr/bin/env bash\necho 'SAMTOOLS_MUST_NOT_RUN' >&2\nexit 97\n", encoding="utf-8")
            trap_samtools.chmod(0o755)
            filtered_path = f"{no_samtools_bin}:/bin:/usr/bin"

            baseline_out = fix.root / "baseline_out"
            shutil.copytree(fix.outdir, baseline_out, symlinks=True)

            def run_case(
                name: str,
                start_from: str,
                stop_after: str,
                producer: str,
                target_relpath: str,
                mutate_fn,
                expect_executable: bool,
                *,
                extra_cli: Optional[List[str]] = None,
            ) -> None:
                with self.subTest(case=name):
                    if fix.outdir.exists():
                        shutil.rmtree(fix.outdir)
                    shutil.copytree(baseline_out, fix.outdir, symlinks=True)
                    mutate_fn(fix.outdir)

                    watched = fix.outdir / target_relpath
                    snap_before = (watched.read_bytes(), watched.stat().st_mtime_ns) if watched.exists() else None
                    manifest_file = fix.outdir / "logs" / "run_manifest.tsv"
                    manifest_before = (manifest_file.read_bytes(), manifest_file.stat().st_mtime_ns) if manifest_file.exists() else None
                    resume_file = fix.outdir / "resume_plan.tsv"
                    resume_before = (resume_file.read_bytes(), resume_file.stat().st_mtime_ns) if resume_file.exists() else None
                    base_cmd = [
                        "--engine", "mamba",
                        "--reads-dir", str(fix.reads_dir),
                        "--outdir", str(fix.outdir),
                        "--threads", "2", "--memory", "4",
                        "--tmpdir", str(fix.tmpdir),
                        "--kraken2-db", str(fix.kraken_db),
                        "--checkm2-db", str(fix.checkm2_db),
                        "--binners", "vamb",
                        "--no-reassembly", "--no-gtdbtk", "--no-coverm",
                        "--start-from", start_from,
                        "--stop-after", stop_after,
                    ] + (extra_cli or [])

                    # 1. --plan --plan-format json
                    r_plan = fix.run_cli(base_cmd + ["--plan", "--plan-format", "json"], path_override=filtered_path)
                    self.assertEqual(r_plan.returncode, 0, r_plan.stderr)
                    doc = json.loads(r_plan.stdout)
                    by_id = _stage_map(doc)
                    self.assertEqual(by_id[producer]["range_status"], "before-start")
                    self.assertEqual(by_id[producer]["planned_action"], "out-of-range")
                    if expect_executable:
                        self.assertTrue(doc["executable"], doc["plan"])
                        self.assertIn(by_id[start_from]["planned_action"], ("run", "reuse"))
                    else:
                        self.assertFalse(doc["executable"], doc["plan"])
                        self.assertEqual(by_id[start_from]["planned_action"], "blocked")
                        self.assertEqual(by_id[start_from]["reason_code"], "missing-prior-stage-output")
                        self.assertEqual(by_id[start_from]["blocked_by"], producer)

                    # 2. --plan --strict-plan
                    r_strict = fix.run_cli(base_cmd + ["--plan", "--strict-plan"], path_override=filtered_path)
                    self.assertEqual(r_strict.returncode, 0 if expect_executable else 1, r_strict.stderr)

                    # 3. --dry-run
                    fix.clear_stub_log()
                    r_dry = fix.run_cli(base_cmd + ["--dry-run"], path_override=filtered_path)
                    self.assertEqual(r_dry.returncode, 0 if expect_executable else 1, r_dry.stderr)
                    self.assertEqual(fix.stub_invocations(), [])

                    # 4. Normal execution
                    fix.clear_stub_log()
                    r_exec = fix.run_cli(base_cmd, path_override=filtered_path)
                    self.assertEqual(r_exec.returncode, 0 if expect_executable else 1, r_exec.stderr)
                    self.assertNotIn("SAMTOOLS_MUST_NOT_RUN", r_exec.stderr)
                    if not expect_executable:
                        self.assertEqual(fix.stub_invocations(), [])
                        if snap_before is not None:
                            self.assertEqual((watched.read_bytes(), watched.stat().st_mtime_ns), snap_before)
                        if manifest_before is not None:
                            self.assertEqual((manifest_file.read_bytes(), manifest_file.stat().st_mtime_ns), manifest_before)
                        if resume_before is not None:
                            self.assertEqual((resume_file.read_bytes(), resume_file.stat().st_mtime_ns), resume_before)

            # Corresponding valid cases (including >1 MiB BAM and BGZF CSI index without .bai)
            run_case(
                "valid_01_fastp", "02_megahit", "02_megahit", "01_fastp",
                "01_qc/trimmed/sample1_R1.fastq.gz", lambda o: None, True,
            )
            rng = random.Random(99)
            big_valid_bam = _f08s_build_bgzf_bam(
                header_text=b"@HD\tVN:1.6\tSO:coordinate\n",
                refs=[(b"sample1Ck141_1\x00", 2400)],
                trailing_body=rng.randbytes(1_200_000),
            )
            run_case(
                "valid_04_mapping_over_1mib_bam", "05a_vamb", "05a_vamb", "04_mapping",
                "04_mapping/sample1_sorted.bam",
                lambda o: (o / "04_mapping" / "sample1_sorted.bam").write_bytes(big_valid_bam),
                True,
            )
            valid_csi = _f08s_build_csi(14, 5, b"", [[(4681, 0, [(10, 20)])]], n_no_coor=0, bgzf=True)
            run_case(
                "valid_04_mapping_csi", "05a_vamb", "05a_vamb", "04_mapping",
                "04_mapping/sample1_sorted.bam.csi",
                lambda o: (
                    (o / "04_mapping" / "sample1_sorted.bam.bai").unlink(),
                    (o / "04_mapping" / "sample1_sorted.bam.csi").write_bytes(valid_csi),
                ),
                True,
            )
            run_case(
                "valid_03_kraken2", "12a_taxonomy_summary", "12a_taxonomy_summary", "03_kraken2",
                "03_kraken2/kraken_report_sample1.txt", lambda o: None, True,
            )

            # Required 7 Section 12 corrupt regressions
            run_case(
                "corrupt_01_fastp_fastq_length_mismatch", "02_megahit", "02_megahit", "01_fastp",
                "01_qc/trimmed/sample1_R1.fastq.gz",
                lambda o: (o / "01_qc" / "trimmed" / "sample1_R1.fastq.gz").write_bytes(
                    gzip.compress(b"@read1\nACGTACGT\n+\nIIII\n", mtime=0)
                ),
                False,
            )
            run_case(
                "corrupt_04_mapping_truncated_bam", "05a_vamb", "05a_vamb", "04_mapping",
                "04_mapping/sample1_sorted.bam",
                lambda o: (o / "04_mapping" / "sample1_sorted.bam").write_bytes(
                    _f08s_build_bgzf_bam(include_eof=False)[:-8]
                ),
                False,
            )
            run_case(
                "corrupt_04_mapping_magic_only_bai", "05a_vamb", "05a_vamb", "04_mapping",
                "04_mapping/sample1_sorted.bam.bai",
                lambda o: (o / "04_mapping" / "sample1_sorted.bam.bai").write_bytes(b"BAI\x01"),
                False,
            )
            run_case(
                "corrupt_04_mapping_malformed_csi", "05a_vamb", "05a_vamb", "04_mapping",
                "04_mapping/sample1_sorted.bam.csi",
                lambda o: (
                    (o / "04_mapping" / "sample1_sorted.bam.bai").unlink(),
                    (o / "04_mapping" / "sample1_sorted.bam.csi").write_bytes(b"CSI\x01"),
                ),
                False,
            )
            run_case(
                "corrupt_03_kraken2_output_invalid_numeric", "12a_taxonomy_summary", "12a_taxonomy_summary", "03_kraken2",
                "03_kraken2/kraken_output_sample1.txt",
                lambda o: (o / "03_kraken2" / "kraken_output_sample1.txt").write_text(
                    "C\tread_1\t-5\t100|0\t562:66\n", encoding="utf-8"
                ),
                False,
            )
            run_case(
                "corrupt_03_kraken2_invalid_numeric", "12a_taxonomy_summary", "12a_taxonomy_summary", "03_kraken2",
                "03_kraken2/kraken_report_sample1.txt",
                lambda o: (o / "03_kraken2" / "kraken_report_sample1.txt").write_text(
                    "150.00\t2\t5\tS\t-1\tEscherichia coli\n", encoding="utf-8"
                ),
                False,
            )
            run_case(
                "corrupt_03_bracken_invalid_numeric", "12a_taxonomy_summary", "12a_taxonomy_summary", "03_kraken2",
                "03_kraken2/bracken_sample1.txt",
                lambda o: (o / "03_kraken2" / "bracken_sample1.txt").write_text(
                    "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
                    "Escherichia coli\t562\tS\t2\t0\t2\tNaN\n",
                    encoding="utf-8",
                ),
                False,
            )
            run_case(
                "corrupt_04_jgi_depth_invalid_numeric", "05a_vamb", "05a_vamb", "04_mapping",
                "05_binning/depth_matrix.txt",
                lambda o: (o / "05_binning" / "depth_matrix.txt").write_text(
                    "contigName\tcontigLen\ttotalAvgDepth\tsample1_sorted.bam\tsample1_sorted.bam-var\n"
                    "sample1Ck141_1\t2400\t12.5\t-1.0\tNaN\n",
                    encoding="utf-8",
                ),
                False,
            )


class TestF08FollowUpIntegerBounds(unittest.TestCase):
    """Focused F08-FU-01 regression tests for bounded decimal integer parsing and code-3 propagation."""

    EXECUTION_PLAN_SCRIPT = REPO_ROOT / "scripts" / "execution_plan.py"

    def _run_validator_cli(self, product_type: str, path: Path | str) -> subprocess.CompletedProcess[str]:
        return _run_repo_python_subprocess(
            str(self.EXECUTION_PLAN_SCRIPT),
            "validate-product",
            f"--type={product_type}",
            f"--path={path}",
        )

    def _assert_bounded_printable_diag(
        self,
        stderr: str,
        product_type: str,
        *,
        expected_substr: Optional[str] = None,
        forbidden_tokens: Tuple[str, ...] = (),
    ) -> None:
        self.assertIn(f"[Validation:{product_type}]", stderr)
        self.assertLessEqual(len(stderr), 320)
        for ch in stderr.rstrip("\n"):
            self.assertTrue(0x20 <= ord(ch) <= 0x7E, f"Non-printable character in stderr: {ord(ch):#x}")
        if expected_substr:
            self.assertIn(expected_substr, stderr)
        self.assertNotIn("Exceeds the limit", stderr)
        self.assertNotIn("ValueError", stderr)
        self.assertNotIn("internal validator failure", stderr)
        for tok in forbidden_tokens:
            self.assertNotIn(tok, stderr)

    @staticmethod
    def _build_product_payload(product_type: str, field: str, token: str) -> str:
        if product_type == "kraken-output":
            taxid = token if field == "taxonomy_id" else "562"
            if field == "read_length":
                read_len = token
            elif field == "read_length_1":
                read_len = f"{token}|100"
            elif field == "read_length_2":
                read_len = f"100|{token}"
            else:
                read_len = "100"
            return f"C\tread_1\t{taxid}\t{read_len}\t562:66\n"
        if product_type == "kraken-report":
            if field == "direct_reads":
                clade = "9" * execution_plan.MAX_PRODUCT_INT_DIGITS
                direct = token
            else:
                clade = token if field == "clade_reads" else "10"
                direct = "0"
            taxid = token if field == "taxonomy_id" else "562"
            return f"50.00\t{clade}\t{direct}\tS\t{taxid}\tEscherichia coli\n"
        if product_type == "bracken":
            taxid = token if field == "taxonomy_id" else "562"
            assigned = token if field == "kraken_assigned_reads" else "10"
            added = token if field == "added_reads" else "0"
            new_est = token if field == "new_est_reads" else "10"
            return (
                "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
                f"Escherichia coli\t{taxid}\tS\t{assigned}\t{added}\t{new_est}\t1.00000\n"
            )
        if product_type == "jgi-depth":
            contig_len = token if field == "contigLen" else "2400"
            return (
                "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\n"
                f"ctg1\t{contig_len}\t12.5\t12.5\t0.1\n"
            )
        raise ValueError(f"Unsupported product type in test helper: {product_type}")

    def test_safe_integer_parser_bounds_and_syntax_rejection(self) -> None:
        bound = execution_plan.MAX_PRODUCT_INT_DIGITS
        self.assertIsInstance(bound, int)
        self.assertGreaterEqual(bound, 1)
        self.assertLessEqual(bound, 20)

        # Boundary - 1 and boundary succeed cleanly
        self.assertEqual(
            execution_plan._parse_nonneg_int("0", "taxonomy_id", 1, product_type="kraken-output"),
            0,
        )
        tok_b_minus_1 = "9" * (bound - 1)
        tok_b = "9" * bound
        self.assertEqual(
            execution_plan._parse_nonneg_int(tok_b_minus_1, "taxonomy_id", 1, product_type="kraken-output"),
            int(tok_b_minus_1),
        )
        self.assertEqual(
            execution_plan._parse_nonneg_int(tok_b, "taxonomy_id", 1, product_type="kraken-output"),
            int(tok_b),
        )

        # Boundary + 1 and pathological digit lengths raise _ProductInvalidError without raw token or ValueError leak
        for length in (bound + 1, 4300, 4301, 5000, 100000):
            tok = "9" * length
            with self.subTest(overlong_digits=length):
                with self.assertRaises(execution_plan._ProductInvalidError) as ctx:
                    execution_plan._parse_nonneg_int(tok, "taxonomy_id", 7, product_type="bracken")
                msg = str(ctx.exception)
                self.assertIn("bracken", msg)
                self.assertIn("taxonomy_id", msg)
                self.assertRegex(msg.lower(), r"malformed|too long")
                self.assertNotIn("9" * (bound + 1), msg)
                self.assertNotIn("Exceeds the limit", msg)
                self.assertLessEqual(len(msg), 240)

        # Strict syntax rejections
        malformed_tokens = [
            "",
            "+1",
            "-1",
            " 1",
            "1 ",
            " 1 ",
            "\t1",
            "1\n",
            "\xa01",
            "1.0",
            "1e3",
            "NaN",
            "Infinity",
            "١٢٣",
            "０１",
            "²",
        ]
        for bad in malformed_tokens:
            with self.subTest(malformed_token=bad):
                with self.assertRaises(execution_plan._ProductInvalidError) as ctx:
                    execution_plan._parse_nonneg_int(bad, "contigLen", 2, product_type="jgi-depth")
                msg = str(ctx.exception)
                self.assertIn("jgi-depth", msg)
                self.assertIn("contigLen", msg)
                self.assertRegex(msg.lower(), r"malformed|too long")

        # Defensive ValueError translation if int() raises ValueError despite pre-check
        over_python_limit = sys.get_int_max_str_digits() + 100
        with self.assertRaises(execution_plan._ProductInvalidError) as ctx:
            execution_plan._parse_nonneg_int(
                "9" * over_python_limit,
                "taxonomy_id",
                3,
                product_type="kraken-output",
                max_digits=over_python_limit + 100,
            )
        msg = str(ctx.exception)
        self.assertIn("kraken-output", msg)
        self.assertIn("taxonomy_id", msg)
        self.assertNotIn("Exceeds the limit", msg)
        self.assertNotIn("9" * 21, msg)

    def test_direct_validator_integer_length_and_malformed_matrix(self) -> None:
        bound = execution_plan.MAX_PRODUCT_INT_DIGITS
        field_specs: List[Tuple[str, str, bool]] = [
            ("kraken-output", "taxonomy_id", True),
            ("kraken-output", "read_length", False),
            ("kraken-output", "read_length_1", False),
            ("kraken-output", "read_length_2", False),
            ("kraken-report", "clade_reads", True),
            ("kraken-report", "direct_reads", True),
            ("kraken-report", "taxonomy_id", True),
            ("bracken", "taxonomy_id", True),
            ("bracken", "kraken_assigned_reads", True),
            ("bracken", "added_reads", True),
            ("bracken", "new_est_reads", True),
            ("jgi-depth", "contigLen", False),
        ]
        lengths = [bound - 1, bound, bound + 1, 4300, 4301, 5000, 100000]

        with tempfile.TemporaryDirectory(prefix="f08fu01_matrix_") as td:
            root = Path(td)
            for ptype, field, allows_zero in field_specs:
                # Semantic boundary check: zero-padded boundary token
                zero_tok = "0" * bound
                zp = root / f"zero_{ptype}_{field}.txt"
                zp.write_text(self._build_product_payload(ptype, field, zero_tok), encoding="utf-8")
                z_rc, z_msg = execution_plan.validate_product(ptype, str(zp))
                self.assertEqual(z_rc, 0 if allows_zero else 2, f"{ptype}.{field} zero boundary: {z_msg}")

                # Kraken report semantic check at boundary digits: direct_reads > clade_reads
                if ptype == "kraken-report" and field == "direct_reads":
                    kr_bad = root / "kr_direct_gt_clade_boundary.txt"
                    kr_bad.write_text(
                        f"50.00\t{'1' + '0' * (bound - 1)}\t{'9' * bound}\tS\t562\tEscherichia coli\n",
                        encoding="utf-8",
                    )
                    rc_gt, _ = execution_plan.validate_product("kraken-report", str(kr_bad))
                    self.assertEqual(rc_gt, 2)

                for length in lengths:
                    tok = "9" * length
                    p = root / f"{ptype}_{field}_{length}.txt"
                    p.write_text(self._build_product_payload(ptype, field, tok), encoding="utf-8")
                    with self.subTest(product_type=ptype, field=field, digits=length):
                        proc = self._run_validator_cli(ptype, p)
                        if length <= bound:
                            self.assertEqual(proc.returncode, 0, proc.stderr)
                            self.assertEqual(proc.stdout, "")
                            self.assertEqual(proc.stderr, "")
                        else:
                            self.assertEqual(proc.returncode, 2, proc.stderr)
                            self.assertEqual(proc.stdout, "")
                            self._assert_bounded_printable_diag(
                                proc.stderr,
                                ptype,
                                expected_substr=field,
                                forbidden_tokens=("9" * (bound + 1),),
                            )
                            self.assertRegex(proc.stderr.lower(), r"malformed|too long")

                # Malformed non-overlong variants across every field
                malformed_tsv_tokens = [
                    "+1",
                    "-1",
                    " 1",
                    "1 ",
                    " 1 ",
                    "\xa01",
                    "1.0",
                    "1e3",
                    "NaN",
                    "Infinity",
                    "١٢٣",
                    "０１",
                    "",
                ]
                for idx, bad_tok in enumerate(malformed_tsv_tokens):
                    with self.subTest(product_type=ptype, field=field, malformed=bad_tok):
                        mp = root / f"bad_{ptype}_{field}_{idx}.txt"
                        mp.write_text(self._build_product_payload(ptype, field, bad_tok), encoding="utf-8")
                        rc_bad, msg_bad = execution_plan.validate_product(ptype, str(mp))
                        self.assertEqual(rc_bad, 2, f"{ptype}.{field} bad={bad_tok!r} got rc={rc_bad}: {msg_bad}")
                        self.assertLessEqual(len(msg_bad), 240)
                        for ch in msg_bad:
                            self.assertTrue(0x20 <= ord(ch) <= 0x7E)

            # Representative malformed CLI check verifying empty stdout and clean bounded stderr
            for ptype, field in (
                ("kraken-output", "read_length_2"),
                ("kraken-report", "clade_reads"),
                ("bracken", "added_reads"),
                ("jgi-depth", "contigLen"),
            ):
                mp = root / f"cli_bad_{ptype}_{field}.txt"
                mp.write_text(self._build_product_payload(ptype, field, " 1 "), encoding="utf-8")
                proc = self._run_validator_cli(ptype, mp)
                self.assertEqual(proc.returncode, 2)
                self.assertEqual(proc.stdout, "")
                self._assert_bounded_printable_diag(proc.stderr, ptype)

    def test_overlong_integer_performance_and_memory_sanity(self) -> None:
        huge_tok = "9" * 100000
        with tempfile.TemporaryDirectory(prefix="f08fu01_perf_") as td:
            root = Path(td)
            files = [
                ("kraken-output", root / "ko_huge.txt", self._build_product_payload("kraken-output", "read_length_2", huge_tok)),
                ("kraken-report", root / "kr_huge.txt", self._build_product_payload("kraken-report", "clade_reads", huge_tok)),
                ("bracken", root / "br_huge.txt", self._build_product_payload("bracken", "new_est_reads", huge_tok)),
                ("jgi-depth", root / "jgi_huge.txt", self._build_product_payload("jgi-depth", "contigLen", huge_tok)),
            ]
            for _, path, payload in files:
                path.write_text(payload, encoding="utf-8")

            tracemalloc.start()
            t0 = time.monotonic()
            for ptype, path, _ in files:
                rc, msg = execution_plan.validate_product(ptype, str(path))
                self.assertEqual(rc, 2)
                self.assertLessEqual(len(msg), 240)
            elapsed_inproc = time.monotonic() - t0
            _, peak_bytes = tracemalloc.get_traced_memory()
            tracemalloc.stop()

            self.assertLess(elapsed_inproc, 1.0, f"In-process 100k-digit validation too slow: {elapsed_inproc:.3f}s")
            self.assertLess(peak_bytes, 8 * 1024 * 1024, f"Peak memory too high: {peak_bytes} bytes")

            t1 = time.monotonic()
            proc = self._run_validator_cli("kraken-output", files[0][1])
            elapsed_cli = time.monotonic() - t1
            self.assertEqual(proc.returncode, 2)
            self.assertLess(elapsed_cli, 2.0, f"CLI 100k-digit validation too slow: {elapsed_cli:.3f}s")

    def test_production_before_start_overlong_integer_regressions(self) -> None:
        huge_5000 = "9" * 5000
        with tempfile.TemporaryDirectory(prefix="f08fu01_prod_") as td:
            fix = StubPipelineFixture(Path(td))
            init_args = [
                "--engine", "mamba",
                "--reads-dir", str(fix.reads_dir),
                "--outdir", str(fix.outdir),
                "--threads", "2", "--memory", "4",
                "--tmpdir", str(fix.tmpdir),
                "--kraken2-db", str(fix.kraken_db),
                "--checkm2-db", str(fix.checkm2_db),
                "--binners", "vamb",
                "--no-reassembly", "--no-gtdbtk", "--no-coverm",
            ]
            r_init = fix.run_cli(init_args)
            self.assertEqual(r_init.returncode, 0, r_init.stderr)

            trap_bin = fix.root / "trap_bin"
            trap_bin.mkdir()
            for exe in fix.stub_bin.iterdir():
                if exe.name != "samtools":
                    (trap_bin / exe.name).symlink_to(exe)
            trap_samtools = trap_bin / "samtools"
            trap_samtools.write_text("#!/usr/bin/env bash\necho 'SAMTOOLS_MUST_NOT_RUN' >&2\nexit 97\n", encoding="utf-8")
            trap_samtools.chmod(0o755)
            filtered_path = f"{trap_bin}:/bin:/usr/bin"

            baseline_out = fix.root / "baseline_out"
            shutil.copytree(fix.outdir, baseline_out, symlinks=True)

            cases = [
                (
                    "kraken_output_5000_taxid",
                    "12a_taxonomy_summary",
                    "12a_taxonomy_summary",
                    "03_kraken2",
                    "03_kraken2/kraken_output_sample1.txt",
                    self._build_product_payload("kraken-output", "taxonomy_id", huge_5000),
                ),
                (
                    "kraken_output_5000_paired_len",
                    "12a_taxonomy_summary",
                    "12a_taxonomy_summary",
                    "03_kraken2",
                    "03_kraken2/kraken_output_sample1.txt",
                    self._build_product_payload("kraken-output", "read_length_2", huge_5000),
                ),
                (
                    "kraken_report_5000_clade",
                    "12a_taxonomy_summary",
                    "12a_taxonomy_summary",
                    "03_kraken2",
                    "03_kraken2/kraken_report_sample1.txt",
                    self._build_product_payload("kraken-report", "clade_reads", huge_5000),
                ),
                (
                    "bracken_5000_new_est_reads",
                    "12a_taxonomy_summary",
                    "12a_taxonomy_summary",
                    "03_kraken2",
                    "03_kraken2/bracken_sample1.txt",
                    self._build_product_payload("bracken", "new_est_reads", huge_5000),
                ),
                (
                    "jgi_depth_5000_contig_len",
                    "05a_vamb",
                    "05a_vamb",
                    "04_mapping",
                    "05_binning/depth_matrix.txt",
                    (
                        "contigName\tcontigLen\ttotalAvgDepth\tsample1_sorted.bam\tsample1_sorted.bam-var\n"
                        f"sample1Ck141_1\t{huge_5000}\t12.5\t12.5\t0.1\n"
                    ),
                ),
            ]

            for name, start_from, stop_after, producer, relpath, content in cases:
                with self.subTest(case=name):
                    if fix.outdir.exists():
                        shutil.rmtree(fix.outdir)
                    shutil.copytree(baseline_out, fix.outdir, symlinks=True)
                    target = fix.outdir / relpath
                    target.write_text(content, encoding="utf-8")

                    snap_before = {
                        str(p.relative_to(fix.outdir)): (p.stat().st_size, p.stat().st_mtime_ns)
                        for p in sorted(fix.outdir.rglob("*"))
                        if p.is_file()
                    }
                    target_before = (target.read_bytes(), target.stat().st_mtime_ns)

                    base_cmd = [
                        "--engine", "mamba",
                        "--reads-dir", str(fix.reads_dir),
                        "--outdir", str(fix.outdir),
                        "--threads", "2", "--memory", "4",
                        "--tmpdir", str(fix.tmpdir),
                        "--kraken2-db", str(fix.kraken_db),
                        "--checkm2-db", str(fix.checkm2_db),
                        "--binners", "vamb",
                        "--no-reassembly", "--no-gtdbtk", "--no-coverm",
                        "--start-from", start_from,
                        "--stop-after", stop_after,
                    ]

                    r_plan = fix.run_cli(base_cmd + ["--plan", "--plan-format", "json"], path_override=filtered_path)
                    self.assertEqual(r_plan.returncode, 0, r_plan.stderr)
                    doc = json.loads(r_plan.stdout)
                    self.assertFalse(doc["executable"])
                    by_id = _stage_map(doc)
                    self.assertEqual(by_id[producer]["range_status"], "before-start")
                    self.assertEqual(by_id[producer]["planned_action"], "out-of-range")
                    self.assertEqual(by_id[start_from]["planned_action"], "blocked")
                    self.assertEqual(by_id[start_from]["reason_code"], "missing-prior-stage-output")
                    self.assertEqual(by_id[start_from]["blocked_by"], producer)
                    self.assertNotIn("Exceeds the limit", r_plan.stderr)
                    self.assertNotIn("9" * 50, r_plan.stdout + r_plan.stderr)

                    r_strict = fix.run_cli(base_cmd + ["--plan", "--strict-plan"], path_override=filtered_path)
                    self.assertEqual(r_strict.returncode, 1, r_strict.stderr)

                    fix.clear_stub_log()
                    r_dry = fix.run_cli(base_cmd + ["--dry-run"], path_override=filtered_path)
                    self.assertEqual(r_dry.returncode, 1, r_dry.stderr)
                    self.assertEqual(fix.stub_invocations(), [])

                    fix.clear_stub_log()
                    r_exec = fix.run_cli(base_cmd, path_override=filtered_path)
                    self.assertEqual(r_exec.returncode, 1, r_exec.stderr)
                    self.assertEqual(fix.stub_invocations(), [])
                    self.assertNotIn("SAMTOOLS_MUST_NOT_RUN", r_exec.stderr)
                    self.assertNotIn("Exceeds the limit", r_exec.stderr)
                    self.assertEqual((target.read_bytes(), target.stat().st_mtime_ns), target_before)

                    snap_after = {
                        str(p.relative_to(fix.outdir)): (p.stat().st_size, p.stat().st_mtime_ns)
                        for p in sorted(fix.outdir.rglob("*"))
                        if p.is_file()
                    }
                    self.assertEqual(snap_after, snap_before)

    def test_genuine_internal_validator_failure_preserves_exit_3_and_diagnostics(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f08fu01_int3_") as td:
            fix = StubPipelineFixture(Path(td))
            init_args = [
                "--engine", "mamba",
                "--reads-dir", str(fix.reads_dir),
                "--outdir", str(fix.outdir),
                "--threads", "2", "--memory", "4",
                "--tmpdir", str(fix.tmpdir),
                "--kraken2-db", str(fix.kraken_db),
                "--checkm2-db", str(fix.checkm2_db),
                "--binners", "vamb",
                "--no-reassembly", "--no-gtdbtk", "--no-coverm",
            ]
            r_init = fix.run_cli(init_args)
            self.assertEqual(r_init.returncode, 0, r_init.stderr)

            ko_file = fix.outdir / "03_kraken2" / "kraken_output_sample1.txt"

            # 1. Direct unit-level mock on validate_product()
            with mock.patch.dict(
                execution_plan._PRODUCT_VALIDATOR_DISPATCH,
                {"kraken-output": mock.Mock(side_effect=RuntimeError("boom\x00internal"))},
            ):
                rc_int, msg_int = execution_plan.validate_product("kraken-output", str(ko_file))
                self.assertEqual(rc_int, 3)
                self.assertIn("internal validator failure", msg_int)
                self.assertNotIn("\x00", msg_int)
                self.assertLessEqual(len(msg_int), 240)

            # 2. Direct CLI validate-product with forced validator exception
            cli_hook_code = (
                "import sys; sys.path.insert(0, sys.argv[1]); "
                "import execution_plan; "
                "execution_plan._PRODUCT_VALIDATOR_DISPATCH['kraken-output'] = "
                "lambda _p: (_ for _ in ()).throw(RuntimeError('forced cli boom')); "
                "sys.argv = [sys.argv[2], 'validate-product', '--type=kraken-output', f'--path={sys.argv[3]}']; "
                "execution_plan.main()"
            )
            r_cli3 = _run_repo_python_subprocess(
                "-c",
                cli_hook_code,
                str(REPO_ROOT / "scripts"),
                str(self.EXECUTION_PLAN_SCRIPT),
                str(ko_file),
            )
            self.assertEqual(r_cli3.returncode, 3)
            self.assertEqual(r_cli3.stdout, "")
            self.assertIn("[Validation:kraken-output]", r_cli3.stderr)
            self.assertIn("internal validator failure (RuntimeError): forced cli boom", r_cli3.stderr)
            self.assertLessEqual(len(r_cli3.stderr), 320)

            # 3. Bash planning and dry-run paths with forced validator code-3 failure
            real_python3 = shutil.which("python3")
            self.assertIsNotNone(real_python3)
            wrapper_bin = fix.root / "wrapper_bin"
            wrapper_bin.mkdir()
            for exe in fix.stub_bin.iterdir():
                (wrapper_bin / exe.name).symlink_to(exe)
            py_wrapper = wrapper_bin / "python3"
            py_wrapper.write_text(
                f"""#!/usr/bin/env bash
export PYTHONDONTWRITEBYTECODE=1
if [[ "${{1:-}}" == *"execution_plan.py" && "${{2:-}}" == "validate-product" && "${{3:-}}" == "--type=kraken-output" ]]; then
    exec "{real_python3}" -B -c '
import os, sys
sys.dont_write_bytecode = True
script_path = sys.argv[1]
sys.path.insert(0, os.path.dirname(script_path))
import execution_plan
def _forced_internal_failure(_path: str) -> None:
    raise RuntimeError("forced bash-path validator failure")
execution_plan._PRODUCT_VALIDATOR_DISPATCH["kraken-output"] = _forced_internal_failure
sys.argv = sys.argv[1:]
execution_plan.main()
' "$@"
fi
exec "{real_python3}" -B "$@"
""",
                encoding="utf-8",
            )
            py_wrapper.chmod(0o755)
            hooked_path = f"{wrapper_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"

            # 3a. Before-start stage validation path (validate_prior_stage_product)
            before_start_args = init_args + ["--start-from", "12a_taxonomy_summary", "--stop-after", "12a_taxonomy_summary"]
            r_bs_plan = fix.run_cli(before_start_args + ["--plan", "--plan-format", "json"], path_override=hooked_path)
            self.assertEqual(r_bs_plan.returncode, 3, r_bs_plan.stderr)
            self.assertEqual(r_bs_plan.stdout, "", f"Code 3 must emit no partial JSON: {r_bs_plan.stdout!r}")
            self.assertIn("[Validation] Internal validator failure", r_bs_plan.stderr)
            self.assertIn("forced bash-path validator failure", r_bs_plan.stderr)

            fix.clear_stub_log()
            r_bs_dry = fix.run_cli(before_start_args + ["--dry-run"], path_override=hooked_path)
            self.assertEqual(r_bs_dry.returncode, 3, r_bs_dry.stderr)
            self.assertIn("forced bash-path validator failure", r_bs_dry.stderr)
            self.assertEqual(fix.stub_invocations(), [])

            # 3b. In-range checkpoint validation path (evaluate_checkpoints_and_assign_actions)
            in_range_args = init_args + ["--start-from", "03_kraken2", "--stop-after", "12a_taxonomy_summary"]
            r_ir_plan = fix.run_cli(in_range_args + ["--plan", "--plan-format", "json"], path_override=hooked_path)
            self.assertEqual(r_ir_plan.returncode, 3, r_ir_plan.stderr)
            self.assertEqual(r_ir_plan.stdout, "", f"Code 3 must emit no partial JSON: {r_ir_plan.stdout!r}")
            self.assertIn("[Validation] Internal validator failure", r_ir_plan.stderr)
            self.assertIn("forced bash-path validator failure", r_ir_plan.stderr)


if __name__ == "__main__":
    unittest.main()
