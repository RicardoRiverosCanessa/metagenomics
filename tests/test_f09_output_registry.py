#!/usr/bin/env python3
"""F-09A Declarative Output-Ownership Registry Test Suite."""

import ast
import copy
import glob
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any, Callable, Dict, List, Set
from unittest import mock

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import execution_plan  # noqa: E402
from tests.helpers import f09ar_rollback  # noqa: E402
from tests.test_execution_checkpoint_cycle import (  # noqa: E402
    StubPipelineFixture,
    _parse_kv_manifest,
    _parse_tsv_rows,
)

SCRIPT_PATH = REPO_ROOT / "run_metagenomics_pipeline.sh"
EXECUTION_PLAN_SCRIPT = REPO_ROOT / "scripts" / "execution_plan.py"


def _run_repo_python_subprocess(
    *args: str,
    cwd: Path | str = REPO_ROOT,
    input_text: str | None = None,
    env_extra: Dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    if env_extra:
        env.update(env_extra)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run(
        [sys.executable, "-B", *args],
        cwd=str(cwd),
        input=input_text,
        capture_output=True,
        text=True,
        env=env,
    )


def _run_output_registry_cli(
    *args: str, cwd: Path = REPO_ROOT, env_extra: Dict[str, str] | None = None
) -> subprocess.CompletedProcess[str]:
    return _run_repo_python_subprocess(
        str(EXECUTION_PLAN_SCRIPT),
        "output-registry",
        *args,
        cwd=cwd,
        env_extra=env_extra,
    )


def _extract_clean_stage_arms(script_text: str) -> Dict[str, List[str]]:
    body = execution_plan._extract_bash_function_body(script_text, "clean_stage_outputs")
    assert body is not None
    arms = execution_plan._extract_case_arms(body, "id")
    out: Dict[str, List[str]] = {}
    for sid in execution_plan.STAGE_IDS:
        arm = arms[sid]
        m = arm.split("paths=(", 1)[1].split(")", 1)[0]
        raw_tokens = [tok.strip().strip('"') for tok in m.split() if tok.strip()]
        norm_tokens: List[str] = []
        for tok in raw_tokens:
            norm = execution_plan._normalize_bash_expr(sid, tok)
            if norm is not None:
                norm_tokens.append(norm)
        out[sid] = norm_tokens
    return out


class TestF09ARegistrySchema(unittest.TestCase):
    """F09A-REG: Canonical registry schema, closed enums, fields, and relationship invariants."""

    def test_f09a_reg_01_identity_and_schema_version_preserved(self) -> None:
        with self.subTest(scenario="F09A-REG-01"):
            self.assertEqual(execution_plan.OUTPUT_REGISTRY_SCHEMA_VERSION, "1")
            self.assertEqual(execution_plan.PIPELINE_NAME, "MetaNexus")
            self.assertEqual(execution_plan.PIPELINE_VERSION, "0.3.2")
            self.assertEqual(execution_plan.PIPELINE_RELEASE_STATUS, "development")
            execution_plan.validate_output_registry(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)

    def test_f09a_reg_02_required_and_closed_fields_enforced(self) -> None:
        with self.subTest(scenario="F09A-REG-02-missing-required-fields"):
            for req_field in execution_plan.REQUIRED_OUTPUT_REGISTRY_FIELDS:
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                del reg[0][req_field]
                with self.assertRaises(execution_plan.ExecutionPlanInternalError, msg=req_field):
                    execution_plan.validate_output_registry(reg)
        with self.subTest(scenario="F09A-REG-02-unknown-extra-field"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            reg[0]["unexpected_field"] = "forbidden"
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

    def test_f09a_reg_03_closed_enums_and_product_id_validation(self) -> None:
        enum_cases = [
            ("ownership", "arbitrary-owner"),
            ("path_kind", "fifo-pipe"),
            ("publication_class", "ephemeral"),
            ("empty_policy", "allow-maybe"),
            ("member_policy", "unlimited"),
            ("cleanup_scope", "delete-everything"),
        ]
        with self.subTest(scenario="F09A-REG-03-unknown-enums"):
            for fld, bad_val in enum_cases:
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                reg[0][fld] = bad_val
                with self.assertRaises(execution_plan.ExecutionPlanInternalError, msg=fld):
                    execution_plan.validate_output_registry(reg)
        with self.subTest(scenario="F09A-REG-03-invalid-product-ids"):
            for bad_pid in ("", "UPPER_CASE", "bad/slash", "has space", "bad\x00id"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                reg[0]["product_id"] = bad_pid
                with self.assertRaises(execution_plan.ExecutionPlanInternalError, msg=repr(bad_pid)):
                    execution_plan.validate_output_registry(reg)
        with self.subTest(scenario="F09A-REG-03-duplicate-pid"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            reg[1]["product_id"] = reg[0]["product_id"]
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

    def test_f09a_reg_04_parent_and_contains_relationship_invariants(self) -> None:
        def _mutate_and_expect(tag: str, mutator: Callable[[List[Dict[str, Any]]], None]) -> None:
            with self.subTest(scenario=f"F09A-REG-04-{tag}"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                mutator(reg)
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)

        _mutate_and_expect(
            "unknown-parent",
            lambda r: next(x for x in r if x["product_id"] == "01_fastp_trimmed_dir").update(
                {"parent_product_id": "missing_parent"}
            ),
        )
        _mutate_and_expect(
            "self-parent",
            lambda r: next(x for x in r if x["product_id"] == "01_fastp_trimmed_dir").update(
                {"parent_product_id": "01_fastp_trimmed_dir"}
            ),
        )
        _mutate_and_expect(
            "unknown-contains",
            lambda r: next(x for x in r if x["product_id"] == "01_fastp_root_dir")["contains_products"].append(
                "missing_child"
            ),
        )
        _mutate_and_expect(
            "duplicate-contains",
            lambda r: next(x for x in r if x["product_id"] == "01_fastp_root_dir")["contains_products"].append(
                "01_fastp_trimmed_dir"
            ),
        )


class TestF09AStageCoverage(unittest.TestCase):
    """F09A-STG: All 16 F-08 stages registered in exact order with analytical & checkpoint products."""

    def test_f09a_stg_01_all_16_stages_registered_in_f08_order(self) -> None:
        with self.subTest(scenario="F09A-STG-01-order-and-count"):
            doc = execution_plan.build_output_registry_document()
            self.assertEqual(len(doc["stages"]), 16)
            self.assertEqual([s["stage_id"] for s in doc["stages"]], execution_plan.STAGE_IDS)
            self.assertEqual([s["display_order"] for s in doc["stages"]], list(range(1, 17)))
            for stg in doc["stages"]:
                self.assertGreaterEqual(len(stg["product_ids"]), 1, stg["stage_id"])
                self.assertEqual(len(stg["checkpoint_product_ids"]), 2, stg["stage_id"])

    def test_f09a_stg_02_rejects_unknown_and_legacy_stage_ids(self) -> None:
        for bad_sid in ("99_unknown", "12_summary", "", None):
            with self.subTest(scenario=f"F09A-STG-02-{bad_sid!r}"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                reg[0]["stage_id"] = bad_sid
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)

    def test_f09a_stg_03_rejects_stage_without_analytical_products(self) -> None:
        with self.subTest(scenario="F09A-STG-03-only-checkpoints"):
            reg = [
                copy.deepcopy(x)
                for x in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY
                if not (x["stage_id"] == "02_megahit" and x["ownership"] != "checkpoint-metadata")
            ]
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)
        with self.subTest(scenario="F09A-STG-03-no-products-at-all"):
            reg = [
                copy.deepcopy(x)
                for x in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY
                if x["stage_id"] != "02_megahit"
            ]
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

    def test_f09a_stg_04_checkpointable_stages_require_done_and_config(self) -> None:
        for kind in ("done", "config"):
            with self.subTest(scenario=f"F09A-STG-04-missing-{kind}"):
                target_pid = f"03_kraken2_checkpoint_{kind}"
                reg = []
                for x in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY:
                    if x["product_id"] == target_pid:
                        continue
                    item = copy.deepcopy(x)
                    if item["product_id"] == "pipeline_checkpoints_root_dir" and target_pid in item["contains_products"]:
                        item["contains_products"].remove(target_pid)
                    reg.append(item)
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)


class TestF09APathContainment(unittest.TestCase):
    """F09A-PATH: Path-component containment, traversal rejection, safe chars, and symlink checks."""

    def test_f09a_path_01_component_containment_vs_prefix_collision(self) -> None:
        cases = [
            ("/tmp/out/stage", True, "inside"),
            ("/tmp/outside", False, "outside-sibling"),
            ("/tmp/out-evil", False, "prefix-collision"),
            ("/tmp/out", False, "outdir-root"),
            ("01_qc/trimmed", True, "relative-inside"),
        ]
        for cand, expected, label in cases:
            with self.subTest(scenario=f"F09A-PATH-01-{label}"):
                self.assertEqual(execution_plan.path_is_inside_outdir("/tmp/out", cand), expected)

    def test_f09a_path_02_rejects_traversal_absolute_root_git_nul_newlines(self) -> None:
        bad_declared_paths = [
            "",
            "   ",
            ".",
            "./01_qc",
            "/tmp/out/01_qc",
            "../outside",
            "01_qc/../02_assembly",
            ".git",
            "01_qc/.git/config",
            "01_qc/bad\x00file",
            "01_qc/bad\nfile",
            "01_qc/bad\rfile",
            "01_qc/",
            "01_qc//trimmed",
        ]
        with self.subTest(scenario="F09A-PATH-02-reject-declared-invalid"):
            for bad in bad_declared_paths:
                with self.assertRaises(execution_plan.ExecutionPlanInternalError, msg=repr(bad)):
                    execution_plan.validate_declared_output_path(bad)

        unsafe_containment = [
            "",
            "   ",
            ".",
            "/tmp/out",
            "/etc/passwd",
            "../outside",
            "01_qc/../02_assembly",
            ".git",
            "01_qc/.git/config",
            "01_qc/bad\x00file",
            "01_qc/bad\nfile",
            "01_qc/bad\rfile",
        ]
        with self.subTest(scenario="F09A-PATH-02-reject-unsafe-containment"):
            for bad in unsafe_containment:
                self.assertFalse(execution_plan.path_is_inside_outdir("/tmp/out", bad), repr(bad))

        with self.subTest(scenario="F09A-PATH-02-containment-allows-normalized-inside"):
            for cand in ("./01_qc", "/tmp/out/01_qc", "01_qc/", "01_qc//trimmed"):
                self.assertTrue(execution_plan.path_is_inside_outdir("/tmp/out", cand), repr(cand))

    def test_f09a_path_03_allows_safe_spaces_unicode_brackets_leading_hyphens(self) -> None:
        safe_paths = [
            "01_qc/sample [1] (μ) -test/-lead.fastq.gz",
            "09_mags/MAG α [HQ]/-bin.fa",
            "03_kraken2/sample_áéíóú_🧬.txt",
        ]
        with tempfile.TemporaryDirectory(prefix="f09a_safe_paths_") as td:
            outdir = Path(td) / "out"
            outdir.mkdir()
            for sp in safe_paths:
                with self.subTest(scenario=f"F09A-PATH-03-{sp}"):
                    self.assertEqual(execution_plan.validate_declared_output_path(sp), sp)
                    resolved = execution_plan.canonical_output_path(outdir, sp)
                    self.assertTrue(execution_plan.path_is_inside_outdir(outdir, resolved))

    def test_f09a_path_04_symlinks_and_parent_escape_containment_in_tempdir(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09a_sym_path_") as td:
            root = Path(td)
            outdir = root / "outdir"
            outside = root / "outside"
            outdir.mkdir()
            outside.mkdir()
            ext_file = outside / "assembly.fa"
            ext_file.write_text(">ctg1\nACGT\n", encoding="utf-8")

            with self.subTest(scenario="F09A-PATH-04-escaping-parent-symlink"):
                esc_dir = outdir / "escape_dir"
                esc_dir.symlink_to(outside)
                self.assertFalse(execution_plan.path_is_inside_outdir(outdir, esc_dir / "nested.fa"))
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.canonical_output_path(outdir, "escape_dir/nested.fa")

            with self.subTest(scenario="F09A-PATH-04-leaf-symlink-link-object-only"):
                mb_dir = outdir / "05_binning" / "metabinner"
                mb_dir.mkdir(parents=True)
                leaf_link = mb_dir / "assembly.fa"
                leaf_link.symlink_to(ext_file)
                canon = execution_plan.canonical_output_path(outdir, "05_binning/metabinner/assembly.fa")
                self.assertEqual(canon, str(leaf_link.parent.resolve() / "assembly.fa"))
                self.assertTrue(execution_plan.path_is_inside_outdir(outdir, canon))
                self.assertFalse(execution_plan.symlink_target_is_inside_outdir(outdir, leaf_link))


class TestF09AOwnershipConflicts(unittest.TestCase):
    """F09A-OWN: Exclusive vs shared ownership, cross-stage roots, checkpoints, logs, and cache."""

    def test_f09a_own_01_rejects_duplicate_exclusive_owners_and_cross_stage_containment(self) -> None:
        with self.subTest(scenario="F09A-OWN-01-two-exclusive-owners"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            reg.append(
                {
                    "stage_id": "03_kraken2",
                    "product_id": "03_kraken2_conflict_contig",
                    "relative_path": "02_assembly/final.contigs.fa",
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
                }
            )
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

        with self.subTest(scenario="F09A-OWN-01-stage-root-contains-other-stage-exclusive"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            reg.append(
                {
                    "stage_id": "02_megahit",
                    "product_id": "02_megahit_intruder",
                    "relative_path": "01_qc/intruder.txt",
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
                    "parent_product_id": "01_fastp_root_dir",
                }
            )
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

    def test_f09a_own_02_rejects_unlinked_overlap_and_mixed_shared_exclusive(self) -> None:
        with self.subTest(scenario="F09A-OWN-02-unlinked-same-stage-overlap"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            root = next(x for x in reg if x["product_id"] == "02_megahit_root_dir")
            root["contains_products"] = []
            child = next(x for x in reg if x["product_id"] == "02_megahit_final_contigs")
            del child["parent_product_id"]
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

        with self.subTest(scenario="F09A-OWN-02-shared-without-group"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            shared = next(x for x in reg if x["product_id"] == "pipeline_binning_root_dir")
            del shared["shared_group"]
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

        with self.subTest(scenario="F09A-OWN-02-mixed-shared-exclusive-same-path"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            reg.append(
                {
                    "stage_id": "05a_vamb",
                    "product_id": "05a_mixed_binning_claim",
                    "relative_path": "05_binning",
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
                }
            )
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

    def test_f09a_own_03_rejects_cross_stage_checkpoint_and_stage_global_log_ownership(self) -> None:
        with self.subTest(scenario="F09A-OWN-03-wrong-stage-checkpoint"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            ck = next(x for x in reg if x["product_id"] == "01_fastp_checkpoint_done")
            ck["stage_id"] = "02_megahit"
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

        with self.subTest(scenario="F09A-OWN-03-stage-owns-global-log-status"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            log_item = next(x for x in reg if x["product_id"] == "pipeline_errors_tsv")
            log_item["stage_id"] = "01_fastp"
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

        with self.subTest(scenario="F09A-OWN-03-stage-product-under-logs"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            reg.append(
                {
                    "stage_id": "01_fastp",
                    "product_id": "01_fastp_log_hijack",
                    "relative_path": "logs/stage_hijack.tsv",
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
                    "parent_product_id": "pipeline_logs_dir",
                }
            )
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

    def test_f09a_own_04_external_inputs_databases_containers_and_f06_cache_non_cleanable(self) -> None:
        with self.subTest(scenario="F09A-OWN-04-f06-cache"):
            cache_entries = [
                p
                for p in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY
                if p["relative_path"].startswith("00_inputs/external_bins")
            ]
            self.assertGreaterEqual(len(cache_entries), 4)
            for item in cache_entries:
                self.assertEqual(item["ownership"], "external-cache")
                self.assertEqual(item["cleanup_scope"], "never")

        for own_kind in ("user-input", "database-container"):
            with self.subTest(scenario=f"F09A-OWN-04-{own_kind}-cleanable-rejected"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                reg.append(
                    {
                        "stage_id": "pipeline",
                        "product_id": f"ext_{own_kind.replace('-', '_')}_bad",
                        "relative_path": f"external_ref_{own_kind}",
                        "path_kind": "directory",
                        "path_expression": "literal",
                        "ownership": own_kind,
                        "publication_class": "auxiliary",
                        "required": False,
                        "empty_policy": "not-applicable",
                        "member_policy": "open",
                        "validator": "none",
                        "cleanup_scope": "stage-only",
                        "checkpoint_relevant": False,
                    }
                )
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)


class TestF09AValidatorReferences(unittest.TestCase):
    """F09A-VAL: Closed validator registry, F-08S coverage, path_kind compatibility, and none rules."""

    def test_f09a_val_01_f08s_validators_closed_and_referenced(self) -> None:
        used_validators = {p["validator"] for p in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY}
        f08s_types = ("fastq", "bam", "bai", "csi", "kraken-output", "kraken-report", "bracken", "jgi-depth")
        with self.subTest(scenario="F09A-VAL-01-f08s-validators"):
            for v_id in f08s_types:
                self.assertIn(v_id, execution_plan.AUTHORITATIVE_VALIDATOR_REGISTRY)
                self.assertEqual(execution_plan.AUTHORITATIVE_VALIDATOR_REGISTRY[v_id]["kind"], "f08s-python")
                self.assertIn(v_id, used_validators)

    def test_f09a_val_02_existing_stage_validators_referenced(self) -> None:
        used_validators = {p["validator"] for p in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY}
        expected = (
            "fasta",
            "sample-manifest",
            "bins-dir",
            "vamb-abundance-tsv",
            "checkm2-tsv",
            "mag-filter-manifest",
            "retained-mags-dir",
            "gtdbtk-tsv",
            "coverm-abundance-tsv",
            "summary-tsv",
            "summary-meta-json",
            "checkpoint-done-marker",
            "checkpoint-config-manifest",
        )
        with self.subTest(scenario="F09A-VAL-02-stage-validators"):
            for v_id in expected:
                self.assertIn(v_id, execution_plan.AUTHORITATIVE_VALIDATOR_REGISTRY)
                self.assertIn(v_id, used_validators)

    def test_f09a_val_03_rejects_unknown_and_incompatible_validators(self) -> None:
        with self.subTest(scenario="F09A-VAL-03-unknown-validator"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            next(x for x in reg if x["product_id"] == "02_megahit_final_contigs")["validator"] = "magic-checker"
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

        for pid, bad_kind in (("01_fastp_clean_r1", "directory"), ("06_refinement_refined_bins", "file")):
            with self.subTest(scenario=f"F09A-VAL-03-incompat-{pid}-{bad_kind}"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                item = next(x for x in reg if x["product_id"] == pid)
                item["path_kind"] = bad_kind
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)

    def test_f09a_val_04_none_validator_restricted_to_auxiliary_non_checkpoint(self) -> None:
        with self.subTest(scenario="F09A-VAL-04-none-on-required"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            item = next(x for x in reg if x["product_id"] == "01_fastp_reports_html")
            item["required"] = True
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

        with self.subTest(scenario="F09A-VAL-04-none-on-checkpoint-relevant"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            item = next(x for x in reg if x["product_id"] == "01_fastp_reports_html")
            item["checkpoint_relevant"] = True
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

        with self.subTest(scenario="F09A-VAL-04-none-on-final"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            item = next(x for x in reg if x["product_id"] == "10_gtdbtk_ar53_summary")
            item["checkpoint_relevant"] = False
            item["validator"] = "none"
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)


class TestF09ACheckpointParity(unittest.TestCase):
    """F09A-CKP: Parity against mark_done, checkpoint_config_manifest, validate_step_products, and checkpoint validity."""

    def test_f09a_ckp_01_live_bash_parity_passes(self) -> None:
        with self.subTest(scenario="F09A-CKP-01-live-script"):
            res = execution_plan.validate_bash_output_parity(str(SCRIPT_PATH), is_path=True)
            self.assertEqual(res["status"], "valid")
            self.assertEqual(res["stages_checked"], execution_plan.STAGE_IDS)

    def test_f09a_ckp_02_detects_bash_validated_product_absent_from_registry(self) -> None:
        src = SCRIPT_PATH.read_text(encoding="utf-8")
        with self.subTest(scenario="F09A-CKP-02-unregistered-bash-validation"):
            mutated = src.replace(
                'validate_fasta_file "${ASSEMBLY_DIR}/final.contigs.fa" "MEGAHIT assembly" ;;',
                'validate_fasta_file "${ASSEMBLY_DIR}/final.contigs.fa" "MEGAHIT assembly"\n'
                '            validate_fasta_file "${ASSEMBLY_DIR}/extra_unregistered.fa" "Extra" ;;',
                1,
            )
            self.assertNotEqual(mutated, src)
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_bash_output_parity(mutated, is_path=False)

    def test_f09a_ckp_03_detects_registry_checkpoint_product_absent_from_bash_checks(self) -> None:
        with self.subTest(scenario="F09A-CKP-03-unrepresented-checkpoint-relevant"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            reg.append(
                {
                    "stage_id": "02_megahit",
                    "product_id": "02_megahit_phantom_ckpt",
                    "relative_path": "02_assembly/phantom.tsv",
                    "path_kind": "file",
                    "path_expression": "literal",
                    "ownership": "pipeline-owned",
                    "publication_class": "auxiliary",
                    "required": True,
                    "empty_policy": "not-applicable",
                    "member_policy": "single",
                    "validator": "nonempty-file",
                    "cleanup_scope": "stage-only",
                    "checkpoint_relevant": True,
                    "parent_product_id": "02_megahit_root_dir",
                }
            )
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg, bash_script_path=str(SCRIPT_PATH))

        with self.subTest(scenario="F09A-CKP-03-mark-done-missing-validate"):
            src = SCRIPT_PATH.read_text(encoding="utf-8")
            mutated = src.replace('validate_step_products "${step}" || return 1', "# disabled", 1)
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_bash_output_parity(mutated, is_path=False)

    def test_f09a_ckp_04_rejects_temporary_product_marked_checkpoint_relevant(self) -> None:
        for pid in ("02_megahit_raw_dir", "10_gtdbtk_tmp_dir"):
            with self.subTest(scenario=f"F09A-CKP-04-{pid}"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                item = next(x for x in reg if x["product_id"] == pid)
                item["checkpoint_relevant"] = True
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)


class TestF09AObservedOutputCoverage(unittest.TestCase):
    """F09A-COV: Coverage of all 16 stages' observed scientific outputs, cleanup paths, logs, and cache."""

    def test_f09a_cov_01_all_16_stages_scientific_products_registered(self) -> None:
        by_stage_paths: Dict[str, Set[str]] = {}
        for item in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY:
            by_stage_paths.setdefault(item["stage_id"], set()).add(item["relative_path"])

        required_observations = {
            "01_fastp": {"01_qc/trimmed/<sample>_R1.fastq.gz", "01_qc/trimmed/<sample>_R2.fastq.gz", "01_qc/fastp_clean_samples.tsv", "01_qc/reports/html/<sample>.html", "01_qc/reports/json/<sample>.json"},
            "03_kraken2": {"03_kraken2/kraken_output_<sample>.txt", "03_kraken2/kraken_report_<sample>.txt", "03_kraken2/bracken_<sample>.txt"},
            "02_megahit": {"02_assembly/final.contigs.fa"},
            "04_mapping": {"04_mapping/<sample>_sorted.bam", "04_mapping/<sample>_sorted.bam.bai", "04_mapping/<sample>_sorted.bam.csi", "05_binning/depth_matrix.txt"},
            "05a_vamb": {"05_binning/vamb/final_bins", "05_binning/vamb/vamb_abundance.tsv", "05_binning/vamb/vamb_out/bins"},
            "05b_metabinner": {"05_binning/metabinner/final_bins", "05_binning/metabinner/assembly_<min_contig_len>.fa", "05_binning/metabinner/assembly_<min_contig_len>_kmer_4_f<min_contig_len>.csv"},
            "05c_comebin": {"05_binning/comebin/final_bins", "05_binning/comebin/comebin_res/comebin_res_bins"},
            "06_refinement": {"06_refinement/metawrap_<completeness>_<contamination>_bins", "06_refinement/metawrap_<completeness>_<contamination>_bins.stats"},
            "07_reassembly": {"07_reassembly/reassembled_bins", "07_reassembly/reassembled_bins.stats"},
            "08_checkm2": {"08_checkm2/quality_report.tsv"},
            "09_filter_mags": {"09_mags/*.fa", "09_mags/mag_filter_manifest.tsv"},
            "10_gtdbtk": {"10_gtdbtk/gtdbtk.bac120.summary.tsv", "10_gtdbtk/gtdbtk.ar53.summary.tsv"},
            "11_coverm": {"11_abundance/abundance_<sample>.tsv"},
            "12a_taxonomy_summary": {"12_summary/taxonomy_summary.tsv", "12_summary/taxonomy_summary.meta.json"},
            "12b_mag_summary": {"12_summary/mag_summary.tsv", "12_summary/mag_summary.meta.json"},
            "12c_run_overview": {"12_summary/run_overview.tsv", "12_summary/run_overview.meta.json"},
        }
        for sid, expected_paths in required_observations.items():
            with self.subTest(scenario=f"F09A-COV-01-{sid}"):
                self.assertTrue(expected_paths.issubset(by_stage_paths.get(sid, set())), f"{sid} missing {expected_paths - by_stage_paths.get(sid, set())}")

    def test_f09a_cov_02_clean_stage_outputs_paths_covered(self) -> None:
        script_text = SCRIPT_PATH.read_text(encoding="utf-8")
        clean_arms = _extract_clean_stage_arms(script_text)
        by_stage_paths: Dict[str, Set[str]] = {}
        for item in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY:
            by_stage_paths.setdefault(item["stage_id"], set()).add(item["relative_path"])
        with self.subTest(scenario="F09A-COV-02-clean-stage-parity"):
            for sid, paths in clean_arms.items():
                self.assertTrue(set(paths).issubset(by_stage_paths.get(sid, set())), (sid, paths))

    def test_f09a_cov_03_global_logs_status_and_manifests_classified(self) -> None:
        by_path = {p["relative_path"]: p for p in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY}
        expected_logs = (
            "resume_plan.tsv",
            "run_status.tsv",
            "logs/run_manifest.tsv",
            "logs/stage_status.tsv",
            "logs/disk_space.tsv",
            "logs/errors.tsv",
            "logs/last_error.json",
            "logs/software_versions.tsv",
            "logs/database_versions.tsv",
            "logs/checkpoint_state",
            "logs/last_valid_checkpoint.state",
        )
        with self.subTest(scenario="F09A-COV-03-global-logs"):
            for rel in expected_logs:
                self.assertIn(rel, by_path)
                self.assertEqual(by_path[rel]["ownership"], "log-status")
                self.assertEqual(by_path[rel]["cleanup_scope"], "never")

    def test_f09a_cov_04_f06_external_bins_cache_and_input_manifests_classified(self) -> None:
        by_path = {p["relative_path"]: p for p in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY}
        with self.subTest(scenario="F09A-COV-04-external-caches"):
            for rel in (
                "00_inputs/external_bins",
                "00_inputs/external_bins/current",
                "00_inputs/external_bins/current/final_bins",
                "00_inputs/external_bins/current/external_bins_manifest.tsv",
                "00_inputs/manifests/raw_samples.tsv",
                "00_inputs/manifests/external_clean_samples.tsv",
            ):
                self.assertIn(rel, by_path)
                self.assertEqual(by_path[rel]["ownership"], "external-cache")
                self.assertEqual(by_path[rel]["cleanup_scope"], "never")


class TestF09AEmptyPolicies(unittest.TestCase):
    """F09A-EMP: Explicit final empty policies and deterministic F09A_UNRESOLVED_EMPTY_POLICIES allowlist."""

    def test_f09a_emp_01_every_final_product_has_explicit_empty_policy(self) -> None:
        finals = [p for p in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY if p["publication_class"] == "final"]
        with self.subTest(scenario="F09A-EMP-01-all-finals-explicit"):
            self.assertGreaterEqual(len(finals), 18)
            for p in finals:
                self.assertNotEqual(p["empty_policy"], "not-applicable", p["product_id"])
        with self.subTest(scenario="F09A-EMP-01-rejects-final-not-applicable"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            next(x for x in reg if x["product_id"] == "08_checkm2_quality_report")["empty_policy"] = "not-applicable"
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

    def test_f09a_emp_02_unresolved_allowlist_schema_and_deterministic_sort(self) -> None:
        allowlist = execution_plan.F09A_UNRESOLVED_EMPTY_POLICIES
        with self.subTest(scenario="F09A-EMP-02-sorted-and-well-formed"):
            ids = [x["product_id"] for x in allowlist]
            self.assertEqual(ids, sorted(ids))
            for item in allowlist:
                self.assertEqual(set(item.keys()), {"product_id", "justification", "planned_resolution_phase"})
                self.assertEqual(item["planned_resolution_phase"], "F-09D")
        with self.subTest(scenario="F09A-EMP-02-rejects-unsorted"):
            rev = list(reversed(copy.deepcopy(allowlist)))
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(unresolved_allowlist=rev)

    def test_f09a_emp_03_prevents_silent_expansion_of_unresolved_policies(self) -> None:
        expected_ids = {
            "05a_vamb_final_bins",
            "05b_metabinner_final_bins",
            "05c_comebin_final_bins",
            "06_refinement_refined_bins",
            "09_filter_mags_retained_fastas",
        }
        with self.subTest(scenario="F09A-EMP-03-frozen-allowlist-set"):
            actual_ids = {x["product_id"] for x in execution_plan.F09A_UNRESOLVED_EMPTY_POLICIES}
            self.assertEqual(actual_ids, expected_ids)
        with self.subTest(scenario="F09A-EMP-03-rejects-silent-expansion"):
            reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
            next(x for x in reg if x["product_id"] == "02_megahit_final_contigs")["empty_policy"] = "unresolved"
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(reg)

    def test_f09a_emp_04_gtdbtk_domain_summaries_and_nonempty_contracts(self) -> None:
        by_id = {p["product_id"]: p for p in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY}
        with self.subTest(scenario="F09A-EMP-04-gtdbtk-empty-valid"):
            self.assertEqual(by_id["10_gtdbtk_bac120_summary"]["empty_policy"], "empty-valid")
            self.assertEqual(by_id["10_gtdbtk_ar53_summary"]["empty_policy"], "empty-valid")
        with self.subTest(scenario="F09A-EMP-04-nonempty-required"):
            for pid in ("01_fastp_clean_r1", "02_megahit_final_contigs", "04_mapping_jgi_depth_tsv", "08_checkm2_quality_report", "12c_run_overview_tsv"):
                self.assertEqual(by_id[pid]["empty_policy"], "nonempty-required")


class TestF09ACleanupPlanning(unittest.TestCase):
    """F09A-CLN: Read-only graph-based cleanup planning, branch isolation, and exclusions."""

    def test_f09a_cln_01_05a_vamb_invalidation_preserves_independent_comebin_and_metabinner(self) -> None:
        plan = execution_plan.plan_cleanup_candidates("05a_vamb", True)
        with self.subTest(scenario="F09A-CLN-01-affected-stages"):
            self.assertEqual(
                plan["affected_stages"],
                [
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
            )
            self.assertIn("05c_comebin", plan["preserved_stages"])
            self.assertIn("05b_metabinner", plan["preserved_stages"])
            self.assertIn("12a_taxonomy_summary", plan["preserved_stages"])
        with self.subTest(scenario="F09A-CLN-01-candidates-preserve-comebin"):
            cand_stages = {c["stage_id"] for c in plan["candidates"]}
            self.assertNotIn("05c_comebin", cand_stages)
            self.assertNotIn("05b_metabinner", cand_stages)
            self.assertNotIn("04_mapping", cand_stages)
            self.assertIn(".checkpoints/05a_vamb.done", {c["relative_path"] for c in plan["candidates"]})
            self.assertIn(".checkpoints/05a_vamb.config", {c["relative_path"] for c in plan["candidates"]})

    def test_f09a_cln_02_06_refinement_invalidation_includes_reassembly_checkm2_and_descendants(self) -> None:
        plan = execution_plan.plan_cleanup_candidates("06_refinement", True)
        with self.subTest(scenario="F09A-CLN-02-affected-and-preserved"):
            self.assertEqual(
                plan["affected_stages"],
                [
                    "06_refinement",
                    "07_reassembly",
                    "08_checkm2",
                    "09_filter_mags",
                    "10_gtdbtk",
                    "11_coverm",
                    "12b_mag_summary",
                    "12c_run_overview",
                ],
            )
            for kept in ("01_fastp", "03_kraken2", "02_megahit", "04_mapping", "05a_vamb", "05b_metabinner", "05c_comebin", "12a_taxonomy_summary"):
                self.assertIn(kept, plan["preserved_stages"])

    def test_f09a_cln_03_10_gtdbtk_invalidation_preserves_earlier_and_independent_stages(self) -> None:
        plan = execution_plan.plan_cleanup_candidates("10_gtdbtk", True)
        with self.subTest(scenario="F09A-CLN-03-include-descendants"):
            self.assertEqual(plan["affected_stages"], ["10_gtdbtk", "12b_mag_summary", "12c_run_overview"])
            self.assertIn("11_coverm", plan["preserved_stages"])
            self.assertIn("09_filter_mags", plan["preserved_stages"])
            self.assertIn("12a_taxonomy_summary", plan["preserved_stages"])
        with self.subTest(scenario="F09A-CLN-03-stage-only"):
            single = execution_plan.plan_cleanup_candidates("10_gtdbtk", False)
            self.assertEqual(single["affected_stages"], ["10_gtdbtk"])
            self.assertEqual({c["stage_id"] for c in single["candidates"]}, {"10_gtdbtk"})

    def test_f09a_cln_04_candidate_fields_shared_exclusion_and_symlink_safety(self) -> None:
        plan = execution_plan.plan_cleanup_candidates("01_fastp", True)
        with self.subTest(scenario="F09A-CLN-04-candidate-fields-and-exclusions"):
            for c in plan["candidates"]:
                self.assertTrue({"stage_id", "product_id", "relative_path", "ownership", "reason"}.issubset(c.keys()))
                self.assertNotIn(c["ownership"], {"user-input", "database-container", "log-status", "external-cache"})
                self.assertNotIn(c["relative_path"], {"05_binning", "12_summary", ".checkpoints"})
            excl_paths = {e["relative_path"] for e in plan["excluded"]}
            self.assertIn("05_binning", excl_paths)
            self.assertIn("12_summary", excl_paths)
            self.assertIn("logs/errors.tsv", excl_paths)
            self.assertIn("00_inputs/external_bins", excl_paths)
        with self.subTest(scenario="F09A-CLN-04-symlink-lists-link-only"):
            mb_plan = execution_plan.plan_cleanup_candidates("05b_metabinner", False)
            link_cands = [c for c in mb_plan["candidates"] if c["product_id"] == "05b_metabinner_assembly_symlink"]
            self.assertEqual(len(link_cands), 1)
            self.assertEqual(link_cands[0]["relative_path"], "05_binning/metabinner/assembly.fa")
            self.assertIn("symlink-link-object-only", link_cands[0]["reason"])


class TestF09ARegistryCLI(unittest.TestCase):
    """F09A-CLI: output-registry CLI inspection contracts and exit codes 0/2/3."""

    def test_f09a_cli_01_output_registry_json_success(self) -> None:
        with self.subTest(scenario="F09A-CLI-01-base-json"):
            res = _run_output_registry_cli("--format", "json")
            self.assertEqual(res.returncode, 0, res.stderr)
            doc = json.loads(res.stdout)
            self.assertEqual(
                list(doc.keys()),
                ["schema_version", "pipeline", "stages", "products", "unresolved_empty_policies", "cleanup_plan"],
            )
            self.assertIsNone(doc["cleanup_plan"])
            self.assertEqual(len(doc["stages"]), 16)

    def test_f09a_cli_02_cleanup_from_with_and_without_descendants_and_alias(self) -> None:
        with self.subTest(scenario="F09A-CLI-02-with-descendants"):
            res = _run_output_registry_cli("--cleanup-from", "05a_vamb", "--include-descendants", "--format", "json")
            self.assertEqual(res.returncode, 0, res.stderr)
            doc = json.loads(res.stdout)
            self.assertEqual(doc["cleanup_plan"]["root_stage_id"], "05a_vamb")
            self.assertTrue(doc["cleanup_plan"]["include_descendants"])
            self.assertIn("06_refinement", doc["cleanup_plan"]["affected_stages"])
        with self.subTest(scenario="F09A-CLI-02-alias-without-descendants"):
            res = _run_output_registry_cli("--cleanup-from", "vamb", "--format", "json")
            self.assertEqual(res.returncode, 0, res.stderr)
            doc = json.loads(res.stdout)
            self.assertEqual(doc["cleanup_plan"]["affected_stages"], ["05a_vamb"])

    def test_f09a_cli_03_invalid_public_arguments_exit_2_empty_stdout(self) -> None:
        bad_argvs = [
            ["--cleanup-from", "nonexistent_stage", "--format", "json"],
            ["--include-descendants", "--format", "json"],
            ["--format", "yaml"],
            ["--unknown-flag"],
        ]
        for argv in bad_argvs:
            with self.subTest(scenario=f"F09A-CLI-03-{'_'.join(argv)}"):
                res = _run_output_registry_cli(*argv)
                self.assertEqual(res.returncode, 2, res.stderr)
                self.assertEqual(res.stdout, "")
                self.assertNotEqual(res.stderr.strip(), "")

    def test_f09a_cli_04_internal_registry_failure_exit_3_no_partial_json(self) -> None:
        with self.subTest(scenario="F09A-CLI-04-exit-3-empty-stdout"):
            code = (
                "import sys; "
                f"sys.path.insert(0, {str(REPO_ROOT)!r}); "
                "from scripts import execution_plan as ep; "
                "ep.AUTHORITATIVE_OUTPUT_REGISTRY[0]['stage_id'] = '99_broken'; "
                "sys.argv = ['execution_plan.py', 'output-registry', '--format', 'json']; "
                "ep.main()"
            )
            proc = _run_repo_python_subprocess("-c", code)
            self.assertEqual(proc.returncode, 3)
            self.assertEqual(proc.stdout, "")
            self.assertIn("invariant failure", proc.stderr.lower())


class TestF09AReadOnly(unittest.TestCase):
    """F09A-RO: Strictly read-only execution without OUTDIR, filesystem touches, or mutations."""

    def test_f09a_ro_01_cli_works_without_outdir_and_zero_cwd_writes(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09a_ro_empty_") as td:
            empty_cwd = Path(td)
            with self.subTest(scenario="F09A-RO-01-empty-cwd"):
                res = _run_output_registry_cli(
                    "--cleanup-from", "05a_vamb", "--include-descendants", "--format", "json", cwd=empty_cwd
                )
                self.assertEqual(res.returncode, 0, res.stderr)
                self.assertEqual(list(empty_cwd.iterdir()), [])

    def test_f09a_ro_02_plan_cleanup_and_validation_make_zero_filesystem_calls(self) -> None:
        with self.subTest(scenario="F09A-RO-02-zero-fs-syscalls"):
            def _forbid(*_a: Any, **_kw: Any) -> Any:
                raise AssertionError("Filesystem operation forbidden in F-09A read-only functions")

            with mock.patch("os.path.exists", side_effect=_forbid), \
                 mock.patch("os.stat", side_effect=_forbid), \
                 mock.patch("os.lstat", side_effect=_forbid), \
                 mock.patch("os.unlink", side_effect=_forbid), \
                 mock.patch("os.remove", side_effect=_forbid), \
                 mock.patch("shutil.rmtree", side_effect=_forbid):
                execution_plan.validate_output_registry()
                plan = execution_plan.plan_cleanup_candidates("06_refinement", True)
                doc = execution_plan.build_output_registry_document("05a_vamb", True)
                self.assertEqual(plan["root_stage_id"], "06_refinement")
                self.assertEqual(doc["cleanup_plan"]["root_stage_id"], "05a_vamb")

    def test_f09a_ro_03_does_not_inspect_or_modify_existing_outdir_on_disk(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09a_ro_outdir_") as td:
            root = Path(td)
            outdir = root / "outdir"
            ext_target = root / "external.fa"
            ext_target.write_text(">c1\nACGT\n", encoding="utf-8")
            (outdir / "05_binning" / "vamb").mkdir(parents=True)
            (outdir / "05_binning" / "metabinner").mkdir(parents=True)
            (outdir / "05_binning" / "metabinner" / "assembly.fa").symlink_to(ext_target)
            marker = outdir / "05_binning" / "vamb" / "keep.txt"
            marker.write_text("intact", encoding="utf-8")
            before_stat = marker.stat()
            with self.subTest(scenario="F09A-RO-03-preserve-disk"):
                res = _run_output_registry_cli("--cleanup-from", "05a_vamb", "--include-descendants", "--format", "json", cwd=outdir)
                self.assertEqual(res.returncode, 0, res.stderr)
                self.assertEqual(marker.read_text(encoding="utf-8"), "intact")
                self.assertEqual(marker.stat().st_mtime_ns, before_stat.st_mtime_ns)
                self.assertTrue(ext_target.is_file())

    def test_f09a_ro_04_repo_tree_untouched_by_registry_cli(self) -> None:
        with self.subTest(scenario="F09A-RO-04-no-repo-writes"):
            before_scripts = sorted(p.name for p in (REPO_ROOT / "scripts").iterdir())
            res = _run_output_registry_cli("--format", "json", cwd=REPO_ROOT)
            self.assertEqual(res.returncode, 0, res.stderr)
            after_scripts = sorted(p.name for p in (REPO_ROOT / "scripts").iterdir())
            self.assertEqual(before_scripts, after_scripts)


class TestF09ADeterminism(unittest.TestCase):
    """F09A-DET: Deterministic output ordering, zero timestamps, and CWD independence."""

    def test_f09a_det_01_repeated_cli_runs_byte_identical(self) -> None:
        with self.subTest(scenario="F09A-DET-01-repeat-runs"):
            r1 = _run_output_registry_cli("--cleanup-from", "06_refinement", "--include-descendants", "--format", "json")
            r2 = _run_output_registry_cli("--cleanup-from", "06_refinement", "--include-descendants", "--format", "json")
            self.assertEqual(r1.returncode, 0)
            self.assertEqual(r1.stdout, r2.stdout)

    def test_f09a_det_02_cwd_independent_and_no_timestamps(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09a_det_a_") as d1, tempfile.TemporaryDirectory(prefix="f09a_det_b_") as d2:
            with self.subTest(scenario="F09A-DET-02-cwd-and-no-timestamps"):
                r1 = _run_output_registry_cli("--format", "json", cwd=Path(d1))
                r2 = _run_output_registry_cli("--format", "json", cwd=Path(d2))
                self.assertEqual(r1.stdout, r2.stdout)
                self.assertNotIn(d1, r1.stdout)
                self.assertNotIn(d2, r1.stdout)
                doc = json.loads(r1.stdout)
                self.assertNotIn("timestamp", doc)
                self.assertNotIn("created_at", doc)

    def test_f09a_det_03_permuted_registry_produces_identical_canonical_order(self) -> None:
        with self.subTest(scenario="F09A-DET-03-reversed-registry"):
            canon = execution_plan.build_output_registry_document("05a_vamb", True)
            rev = list(reversed(copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)))
            permuted = execution_plan.build_output_registry_document("05a_vamb", True, output_registry=rev)
            self.assertEqual(json.dumps(canon, sort_keys=True), json.dumps(permuted, sort_keys=True))

    def test_f09a_det_04_unresolved_allowlist_order_deterministic(self) -> None:
        with self.subTest(scenario="F09A-DET-04-allowlist-sort"):
            doc = execution_plan.build_output_registry_document()
            pids = [item["product_id"] for item in doc["unresolved_empty_policies"]]
            self.assertEqual(pids, sorted(pids))


class TestF09ARegistrySecurity(unittest.TestCase):
    """F09A-SEC: Traversal, symlink target isolation, and protected class non-cleanability."""

    def test_f09a_sec_01_rejects_adversarial_traversal_and_special_payloads(self) -> None:
        payloads = [
            "../etc/passwd",
            "01_qc/../../secret",
            ".git/config",
            "01_qc/.git",
            "/etc/shadow",
            "01_qc/x\x00y",
            "01_qc/x\nrm -rf /",
        ]
        for p in payloads:
            with self.subTest(scenario=f"F09A-SEC-01-{p!r}"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                reg[0]["relative_path"] = p
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)

    def test_f09a_sec_02_external_symlink_target_never_owned_or_cleaned(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09a_sec_sym_") as td:
            root = Path(td)
            outdir = root / "outdir"
            ext_dir = root / "external_inputs"
            ext_dir.mkdir()
            ext_bam = ext_dir / "s1_sorted.bam"
            ext_bam.write_bytes(b"EXT_BAM")
            cb_ext = outdir / "05_binning" / "comebin" / "external_bams"
            cb_ext.mkdir(parents=True)
            link_bam = cb_ext / "s1_sorted.bam"
            link_bam.symlink_to(ext_bam)
            with self.subTest(scenario="F09A-SEC-02-symlink-target-isolated"):
                self.assertFalse(execution_plan.symlink_target_is_inside_outdir(outdir, link_bam))
                plan = execution_plan.plan_cleanup_candidates("05c_comebin", True)
                all_cands = {c["relative_path"] for c in plan["candidates"]}
                self.assertIn("05_binning/comebin/external_bams", all_cands)
                self.assertFalse(any("external_inputs" in p for p in all_cands))

    def test_f09a_sec_03_parent_symlink_escape_blocked(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09a_sec_par_") as td:
            root = Path(td)
            outdir = root / "outdir"
            ext_dir = root / "outside_target"
            outdir.mkdir()
            ext_dir.mkdir()
            (outdir / "01_qc").symlink_to(ext_dir)
            with self.subTest(scenario="F09A-SEC-03-parent-symlink-escape"):
                self.assertFalse(execution_plan.path_is_inside_outdir(outdir, outdir / "01_qc" / "trimmed"))
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.canonical_output_path(outdir, "01_qc/trimmed")

    def test_f09a_sec_04_protected_user_db_container_log_never_cleanup_candidates(self) -> None:
        reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
        for idx, own in enumerate(("user-input", "database-container")):
            reg.append(
                {
                    "stage_id": "pipeline",
                    "product_id": f"protected_ext_{idx}",
                    "relative_path": f"protected_ref_{own}",
                    "path_kind": "directory",
                    "path_expression": "literal",
                    "ownership": own,
                    "publication_class": "auxiliary",
                    "required": False,
                    "empty_policy": "not-applicable",
                    "member_policy": "open",
                    "validator": "none",
                    "cleanup_scope": "never",
                    "checkpoint_relevant": False,
                }
            )
        with self.subTest(scenario="F09A-SEC-04-never-in-candidates"):
            plan = execution_plan.plan_cleanup_candidates("01_fastp", True, output_registry=reg)
            cand_owns = {c["ownership"] for c in plan["candidates"]}
            self.assertTrue(cand_owns.isdisjoint({"user-input", "database-container", "log-status", "external-cache"}))


class TestF09AF08Integration(unittest.TestCase):
    """F09A-F08: F-08 stage-graph parity, non-duplication, and startup validation integration."""

    def test_f09a_f08_01_stages_match_f08_registry_without_duplicating_graph(self) -> None:
        with self.subTest(scenario="F09A-F08-01-no-graph-duplication"):
            doc = execution_plan.build_output_registry_document()
            self.assertEqual([s["stage_id"] for s in doc["stages"]], execution_plan.STAGE_IDS)
            for stg_out, stg_f08 in zip(doc["stages"], execution_plan.AUTHORITATIVE_STAGE_REGISTRY):
                self.assertEqual(stg_out["stage_id"], stg_f08["stage_id"])
                self.assertEqual(stg_out["display_order"], stg_f08["display_order"])
                self.assertEqual(stg_out["public_alias"], stg_f08["public_alias"])
                self.assertEqual(stg_out["execution_function"], stg_f08["execution_function"])
                self.assertNotIn("direct_functional_dependencies", stg_out)
                self.assertNotIn("dependencies", stg_out)
                self.assertNotIn("downstream", stg_out)

    def test_f09a_f08_02_validate_registry_cli_enforces_output_registry_and_bash_parity(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09a_f08_par_") as td:
            bad_script = Path(td) / "bad_pipeline.sh"
            bad_script.write_text(
                SCRIPT_PATH.read_text(encoding="utf-8").replace(
                    'validate_fasta_file "${ASSEMBLY_DIR}/final.contigs.fa" "MEGAHIT assembly" ;;',
                    'validate_fasta_file "${ASSEMBLY_DIR}/final.contigs.fa" "MEGAHIT assembly"\n'
                    '            validate_fasta_file "${ASSEMBLY_DIR}/drift.fa" "Drift" ;;',
                    1,
                ),
                encoding="utf-8",
            )
            with self.subTest(scenario="F09A-F08-02-valid-cli"):
                r_ok = _run_repo_python_subprocess(
                    str(EXECUTION_PLAN_SCRIPT),
                    "validate-registry",
                    "--input",
                    "-",
                    "--pipeline-script",
                    str(SCRIPT_PATH),
                    input_text="",
                )
                self.assertEqual(r_ok.returncode, 0, r_ok.stderr)
            with self.subTest(scenario="F09A-F08-02-drift-exit-3"):
                r_bad = _run_repo_python_subprocess(
                    str(EXECUTION_PLAN_SCRIPT),
                    "validate-registry",
                    "--input",
                    "-",
                    "--pipeline-script",
                    str(bad_script),
                    input_text="",
                )
                self.assertEqual(r_bad.returncode, 3, r_bad.stderr)

    def test_f09a_f08_03_pipeline_plan_mode_enforces_parity_without_creating_outdir(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09a_f08_plan_") as td:
            root = Path(td)
            outdir = root / "outdir_should_not_exist"
            reads_dir = root / "reads"
            reads_dir.mkdir()
            (reads_dir / "s1_R1.fastq.gz").write_bytes(b"")
            (reads_dir / "s1_R2.fastq.gz").write_bytes(b"")
            with self.subTest(scenario="F09A-F08-03-real-plan-json"):
                proc = subprocess.run(
                    ["bash", str(SCRIPT_PATH), "--plan", "--plan-format", "json", "--reads-dir", str(reads_dir), "--outdir", str(outdir)],
                    capture_output=True,
                    text=True,
                    cwd=str(REPO_ROOT),
                    env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertFalse(outdir.exists())
                plan_doc = json.loads(proc.stdout)
                self.assertEqual([s["stage_id"] for s in plan_doc["plan"]], execution_plan.STAGE_IDS)
            with self.subTest(scenario="F09A-F08-03-drifted-script-exit-3"):
                bad_script = root / "drifted_pipeline.sh"
                bad_script.write_text(
                    SCRIPT_PATH.read_text(encoding="utf-8")
                    .replace('PIPELINE_SCRIPTS_DIR="${PIPELINE_DIR}/scripts"', f'PIPELINE_SCRIPTS_DIR="{REPO_ROOT / "scripts"}"', 1)
                    .replace('validate_fasta_file "${ASSEMBLY_DIR}/final.contigs.fa" "MEGAHIT assembly" ;;',
                             'validate_fasta_file "${ASSEMBLY_DIR}/final.contigs.fa" "MEGAHIT assembly"\n            validate_fasta_file "${ASSEMBLY_DIR}/drift.fa" "Drift" ;;', 1),
                    encoding="utf-8",
                )
                proc_bad = subprocess.run(
                    ["bash", str(bad_script), "--plan", "--reads-dir", str(reads_dir), "--outdir", str(outdir)],
                    capture_output=True,
                    text=True,
                    cwd=str(REPO_ROOT),
                    env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
                )
                self.assertEqual(proc_bad.returncode, 3, proc_bad.stderr)
                self.assertFalse(outdir.exists())

    def test_f09a_f08_04_cleanup_plan_matches_f08_dependency_graph_edges(self) -> None:
        children: Dict[str, List[str]] = {sid: [] for sid in execution_plan.STAGE_IDS}
        for stg in execution_plan.AUTHORITATIVE_STAGE_REGISTRY:
            for dep in stg["direct_functional_dependencies"]:
                children[dep].append(stg["stage_id"])
        order = {sid: idx for idx, sid in enumerate(execution_plan.STAGE_IDS)}

        def _expected_closure(root_sid: str) -> List[str]:
            seen = {root_sid}
            q = [root_sid]
            while q:
                cur = q.pop(0)
                for nxt in children[cur]:
                    if nxt not in seen:
                        seen.add(nxt)
                        q.append(nxt)
            return sorted(seen, key=lambda s: order[s])

        with self.subTest(scenario="F09A-F08-04-all-16-closures"):
            for sid in execution_plan.STAGE_IDS:
                plan = execution_plan.plan_cleanup_candidates(sid, True)
                self.assertEqual(plan["affected_stages"], _expected_closure(sid), sid)


class TestF09ARKrakenPrimaryOutput(unittest.TestCase):
    """F09AR-KRK: Kraken2 primary output uses 03_kraken2/ rather than 03_kraken2/reports."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f09ar_krk_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_f09ar_krk_01_to_04_kraken_primary_output_plan_execution_fingerprint_and_reuse(self) -> None:
        script_src = SCRIPT_PATH.read_text(encoding="utf-8")
        self.assertNotIn("${KRAKEN2_DIR}/reports", script_src)

        with self.subTest(scenario="F09AR-KRK-01-plan-json-primary-output"):
            plan_res = self.fx.run_cli(["--plan", "--plan-format", "json"] + self.fx.base_exec_args())
            self.assertEqual(plan_res.returncode, 0, plan_res.stderr)
            plan_doc = json.loads(plan_res.stdout)
            stages = {s["stage_id"]: s for s in plan_doc["plan"]}
            expected_kraken_dir = str(self.fx.outdir / "03_kraken2")
            self.assertEqual(stages["03_kraken2"]["primary_output"].rstrip("/"), expected_kraken_dir)
            self.assertNotIn("reports", stages["03_kraken2"]["primary_output"])

        # F09AR-KRK-02 & F09AR-KRK-03: Run 1 stopping right after 03_kraken2
        run_args = self.fx.base_exec_args() + ["--stop-after", "03_kraken2"]
        res1 = self.fx.run_cli(run_args)
        self.assertEqual(res1.returncode, 0, f"Run 1 failed:\nSTDOUT:\n{res1.stdout}\nSTDERR:\n{res1.stderr}")

        expected_kraken_dir_path = self.fx.outdir / "03_kraken2"
        with self.subTest(scenario="F09AR-KRK-02-files-written-directly-under-03_kraken2"):
            for fname in ("kraken_output_sample1.txt", "kraken_report_sample1.txt", "bracken_sample1.txt"):
                fpath = expected_kraken_dir_path / fname
                self.assertTrue(fpath.is_file(), f"Missing Kraken/Bracken output {fpath}")
                self.assertGreater(fpath.stat().st_size, 0, f"Empty Kraken/Bracken output {fpath}")
            self.assertFalse((expected_kraken_dir_path / "reports").exists())

        with self.subTest(scenario="F09AR-KRK-03-fingerprint-and-state-files-not-na-or-none"):
            stage_rows = {r["stage_id"]: r for r in _parse_tsv_rows(self.fx.outdir / "logs" / "stage_status.tsv")}
            self.assertIn("03_kraken2", stage_rows)
            krk_stage = stage_rows["03_kraken2"]
            self.assertEqual(krk_stage["primary_output"].rstrip("/"), str(expected_kraken_dir_path))
            fp_run1 = krk_stage["output_fingerprint"]
            self.assertNotIn(fp_run1, ("", "NA", "none"))
            self.assertRegex(fp_run1, r"^[0-9a-f]{64}$")

            run_rows = {r["stage_internal_id"]: r for r in _parse_tsv_rows(self.fx.outdir / "run_status.tsv")}
            self.assertIn("03_kraken2", run_rows)
            self.assertEqual(run_rows["03_kraken2"]["checkpoint_written"], "true")

            chk_files = list((self.fx.outdir / "logs" / "checkpoint_state").glob("*.tsv"))
            self.assertGreaterEqual(len(chk_files), 1)
            chk_rows = [r for r in _parse_tsv_rows(chk_files[0]) if r.get("checkpoint_id") == "03_kraken2"]
            self.assertEqual(len(chk_rows), 1)
            self.assertEqual(chk_rows[0]["product"].rstrip("/"), str(expected_kraken_dir_path))
            self.assertNotIn(chk_rows[0]["product_fingerprint"], ("", "NA", "none"))
            self.assertEqual(chk_rows[0]["product_fingerprint"], fp_run1)

            last_state = _parse_kv_manifest(self.fx.outdir / "logs" / "last_valid_checkpoint.state")
            self.assertEqual(last_state.get("checkpoint_id"), "03_kraken2")
            self.assertEqual(last_state.get("product", "").rstrip("/"), str(expected_kraken_dir_path))
            self.assertNotIn(last_state.get("product_fingerprint", ""), ("", "NA", "none"))
            self.assertEqual(last_state.get("product_fingerprint"), fp_run1)

        with self.subTest(scenario="F09AR-KRK-04-run2-reuses-checkpoint-and-retains-primary-output"):
            self.fx.clear_stub_log()
            res2 = self.fx.run_cli(run_args)
            self.assertEqual(res2.returncode, 0, f"Run 2 failed:\nSTDOUT:\n{res2.stdout}\nSTDERR:\n{res2.stderr}")
            self.assertEqual(self.fx.stub_invocations(), [])

            stage_rows2 = {r["stage_id"]: r for r in _parse_tsv_rows(self.fx.outdir / "logs" / "stage_status.tsv")}
            self.assertEqual(stage_rows2["03_kraken2"]["checkpoint_action"], "reused")
            self.assertEqual(stage_rows2["03_kraken2"]["primary_output"].rstrip("/"), str(expected_kraken_dir_path))
            self.assertEqual(stage_rows2["03_kraken2"]["output_fingerprint"], fp_run1)

            chk_files2 = sorted(
                (self.fx.outdir / "logs" / "checkpoint_state").glob("*.tsv"),
                key=lambda p: p.stat().st_mtime_ns,
            )
            chk_rows2 = [r for r in _parse_tsv_rows(chk_files2[-1]) if r.get("checkpoint_id") == "03_kraken2"]
            self.assertGreaterEqual(len(chk_rows2), 1)
            self.assertEqual(chk_rows2[-1]["product"].rstrip("/"), str(expected_kraken_dir_path))
            self.assertEqual(chk_rows2[-1]["product_fingerprint"], fp_run1)

            last_state2 = _parse_kv_manifest(self.fx.outdir / "logs" / "last_valid_checkpoint.state")
            self.assertEqual(last_state2.get("checkpoint_id"), "03_kraken2")
            self.assertEqual(last_state2.get("product", "").rstrip("/"), str(expected_kraken_dir_path))
            self.assertEqual(last_state2.get("product_fingerprint"), fp_run1)

    def test_f09ar2_krk_product_mutation_changes_fingerprint_and_validation(self) -> None:
        run_args = self.fx.base_exec_args() + ["--stop-after", "03_kraken2"]
        res1 = self.fx.run_cli(run_args)
        self.assertEqual(res1.returncode, 0, res1.stderr)
        stage_rows1 = {r["stage_id"]: r for r in _parse_tsv_rows(self.fx.outdir / "logs" / "stage_status.tsv")}
        fp_before = stage_rows1["03_kraken2"]["output_fingerprint"]
        self.assertRegex(fp_before, r"^[0-9a-f]{64}$")

        # Valid content mutation on a Kraken product must change the primary output fingerprint
        report_path = self.fx.outdir / "03_kraken2" / "kraken_report_sample1.txt"
        orig_report = report_path.read_text(encoding="utf-8")
        mutated_report = orig_report + "10.00\t10\t10\tS\t562\tEscherichia coli\n"
        report_path.write_text(mutated_report, encoding="utf-8")

        fp_proc = subprocess.run(
            [
                "bash",
                "-c",
                f'source "{SCRIPT_PATH}"; OUTDIR="{self.fx.outdir}"; KRAKEN2_DIR="${{OUTDIR}}/03_kraken2"; '
                'stage_primary_output_fingerprint "03_kraken2"',
            ],
            capture_output=True,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(),
        )
        self.assertEqual(fp_proc.returncode, 0, fp_proc.stderr)
        fp_after = fp_proc.stdout.strip()
        self.assertRegex(fp_after, r"^[0-9a-f]{64}$")
        self.assertNotEqual(fp_after, fp_before)

        # Corrupting a Kraken product must fail product validation and invalidate checkpoint reuse
        kraken_out_path = self.fx.outdir / "03_kraken2" / "kraken_output_sample1.txt"
        kraken_out_path.write_text("CORRUPT_SINGLE_COL\n", encoding="utf-8")
        plan_res = self.fx.run_cli(["--plan", "--plan-format", "json"] + run_args)
        self.assertEqual(plan_res.returncode, 0, plan_res.stderr)
        plan_stages = {s["stage_id"]: s for s in json.loads(plan_res.stdout)["plan"]}
        self.assertEqual(plan_stages["03_kraken2"]["planned_action"], "run")
        self.assertNotEqual(plan_stages["03_kraken2"]["planned_action"], "reuse")


class TestF09ARTemplatesAndGlobs(unittest.TestCase):
    """F09AR-TPL: Closed path_expression classification, closed placeholders, substitute helper, and globs."""

    def test_f09ar_tpl_01_all_live_entries_declare_closed_path_expression(self) -> None:
        self.assertEqual(set(execution_plan.PATH_EXPRESSION_TYPES), {"literal", "template", "glob"})
        self.assertEqual(
            execution_plan.ALLOWED_TEMPLATE_PLACEHOLDERS,
            frozenset({"sample", "completeness", "contamination", "min_contig_len", "part", "stage_or_sample"}),
        )
        by_path = {e["relative_path"]: e for e in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY}
        for entry in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY:
            self.assertIn(entry["path_expression"], execution_plan.PATH_EXPRESSION_TYPES)
        self.assertEqual(by_path["01_qc/trimmed/<sample>_R1.fastq.gz"]["path_expression"], "template")
        self.assertEqual(by_path["06_refinement/metawrap_<completeness>_<contamination>_bins"]["path_expression"], "template")
        self.assertEqual(by_path["09_mags/*.fa"]["path_expression"], "glob")

    def test_f09ar_tpl_02_rejects_invalid_templates_placeholders_and_literal_globs(self) -> None:
        valid_lit = "01_qc/samplea.txt"
        self.assertEqual(execution_plan.validate_declared_output_path(valid_lit), valid_lit)
        reg_lit = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
        reg_lit.append(
            {
                "stage_id": "01_fastp",
                "product_id": "01_fastp_literal_samplea",
                "relative_path": valid_lit,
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
                "parent_product_id": "01_fastp_root_dir",
            }
        )
        execution_plan.validate_output_registry(reg_lit)
        bracket_lit = "01_qc/sample [1].txt"
        self.assertEqual(execution_plan.validate_declared_output_path(bracket_lit), bracket_lit)

        invalid_templates = [
            "01_qc/trimmed/<unknown>_R1.fastq.gz",
            "01_qc/trimmed/<../evil>_R1.fastq.gz",
            "01_qc/trimmed/<sample/path>_R1.fastq.gz",
            "01_qc/trimmed/<sample_R1.fastq.gz",
            "01_qc/trimmed/sample>_R1.fastq.gz",
            "01_qc/trimmed/<>_R1.fastq.gz",
            "01_qc/trimmed/<<sample>>_R1.fastq.gz",
            "01_qc/trimmed/<a<sample>>_R1.fastq.gz",
            "01_qc/trimmed/<sample>_<sample>_R1.fastq.gz",
            "01_qc/trimmed/<sample>_*.fastq.gz",
            "01_qc/trimmed/<sample>_?.fastq.gz",
            "01_qc/trimmed/<sample>_[1].fastq.gz",
        ]
        for bad_path in invalid_templates:
            with self.subTest(scenario=f"F09AR-TPL-bad-template-{bad_path}"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                item = next(x for x in reg if x["product_id"] == "01_fastp_clean_r1")
                item["relative_path"] = bad_path
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)

        for bad_lit in ("01_qc/<sample>.txt", "01_qc/*.txt", "01_qc/file?.txt"):
            with self.subTest(scenario=f"F09AR-TPL-bad-literal-{bad_lit}"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                item = next(x for x in reg if x["product_id"] == "01_fastp_clean_sample_manifest")
                item["relative_path"] = bad_lit
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)

    def test_f09ar_tpl_03_substitute_output_template_pure_readonly_and_safe(self) -> None:
        by_id = {e["product_id"]: e for e in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY}
        r1_prod = by_id["01_fastp_clean_r1"]
        refine_prod = by_id["06_refinement_refined_bins"]
        mb_kmer_prod = by_id["05b_metabinner_kmer_table"]

        with mock.patch("os.path.exists", side_effect=AssertionError("unexpected fs")), mock.patch(
            "os.stat", side_effect=AssertionError("unexpected stat")
        ), mock.patch("glob.glob", side_effect=AssertionError("unexpected glob")), mock.patch(
            "pathlib.Path.glob", side_effect=AssertionError("unexpected Path.glob")
        ):
            self.assertEqual(
                execution_plan.substitute_output_template(r1_prod, {"sample": "sampleA"}),
                "01_qc/trimmed/sampleA_R1.fastq.gz",
            )
            self.assertEqual(
                execution_plan.substitute_output_template(
                    refine_prod, {"completeness": "50", "contamination": "10"}
                ),
                "06_refinement/metawrap_50_10_bins",
            )
            self.assertEqual(
                execution_plan.substitute_output_template(mb_kmer_prod, {"min_contig_len": "1500"}),
                "05_binning/metabinner/assembly_1500_kmer_4_f1500.csv",
            )

        bad_values = ["", ".", "..", "a/b", "a\\b", "a\x00b", "a\rb", "a\nb", "../evil", "x/../y"]
        for bad_val in bad_values:
            with self.subTest(scenario=f"F09AR-TPL-bad-sub-val-{bad_val!r}"):
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.substitute_output_template(r1_prod, {"sample": bad_val})

        with self.assertRaises(execution_plan.ExecutionPlanInternalError):
            execution_plan.substitute_output_template(r1_prod, {})
        with self.assertRaises(execution_plan.ExecutionPlanInternalError):
            execution_plan.substitute_output_template(by_id["02_megahit_final_contigs"], {"sample": "x"})

    def test_f09ar_tpl_04_glob_restrictions_unexpanded_planning_and_no_live_globbing(self) -> None:
        invalid_glob_cases = [
            ("02_megahit", "02_assembly/**/*.fa", "file-set", "02_megahit_root_dir"),
            ("02_megahit", "/tmp/02_assembly/*.fa", "file-set", "02_megahit_root_dir"),
            ("02_megahit", "*.fa", "file-set", None),
            ("02_megahit", "02_assembly/../*.fa", "file-set", "02_megahit_root_dir"),
            ("02_megahit", "02_assembly/*.fa\x00x", "file-set", "02_megahit_root_dir"),
            ("02_megahit", "02_assembly/*.fa\nx", "file-set", "02_megahit_root_dir"),
            ("02_megahit", "02_assembly/*.tmp", "file", "02_megahit_root_dir"),
            ("02_megahit", "02_assembly/[abc.fa", "file-set", "02_megahit_root_dir"),
            ("02_megahit", "01_qc/*.fa", "file-set", "02_megahit_root_dir"),  # root belongs to 01_fastp
        ]
        for sid, pat, pkind, parent_id in invalid_glob_cases:
            with self.subTest(scenario=f"F09AR-TPL-bad-glob-{sid}-{pat!r}-{pkind}"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                entry = {
                    "stage_id": sid,
                    "product_id": "test_bad_glob",
                    "relative_path": pat,
                    "path_kind": pkind,
                    "path_expression": "glob",
                    "ownership": "pipeline-owned",
                    "publication_class": "auxiliary",
                    "required": False,
                    "empty_policy": "not-applicable",
                    "member_policy": "open" if pkind == "file-set" else "single",
                    "validator": "none",
                    "cleanup_scope": "stage-only",
                    "checkpoint_relevant": False,
                }
                if parent_id is not None:
                    entry["parent_product_id"] = parent_id
                reg.append(entry)
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)

        # Cleanup planning returns 09_mags/*.fa literally without glob expansion
        with mock.patch("glob.glob", side_effect=AssertionError("unexpected glob.glob")), mock.patch(
            "pathlib.Path.glob", side_effect=AssertionError("unexpected Path.glob")
        ), mock.patch("os.scandir", side_effect=AssertionError("unexpected os.scandir")):
            plan = execution_plan.plan_cleanup_candidates("09_filter_mags", True)
            cand_paths = [c["relative_path"] for c in plan["candidates"] if c["product_id"] == "09_filter_mags_retained_fastas"]
            self.assertEqual(cand_paths, ["09_mags/*.fa"])

    def test_f09ar2_live_tmp_glob_non_expansion_with_internal_external_and_symlink(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09ar2_live_glob_") as td:
            root = Path(td)
            outdir = root / "outdir"
            mags_dir = outdir / "09_mags"
            outside_dir = root / "outside_external"
            mags_dir.mkdir(parents=True)
            outside_dir.mkdir(parents=True)

            internal_fa = mags_dir / "mag_internal.fa"
            external_fa = outside_dir / "mag_external.fa"
            symlink_fa = mags_dir / "mag_link.fa"
            internal_fa.write_text(">c1\nACGT\n", encoding="utf-8")
            external_fa.write_text(">ext1\nTGCA\n", encoding="utf-8")
            symlink_fa.symlink_to(external_fa)

            int_stat_before = internal_fa.lstat()
            ext_stat_before = external_fa.lstat()
            sym_target_before = os.readlink(symlink_fa)

            res = _run_output_registry_cli(
                "--cleanup-from", "09_filter_mags", "--include-descendants", "--format", "json", cwd=outdir
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            doc = json.loads(res.stdout)
            cand_paths = [c["relative_path"] for c in doc["cleanup_plan"]["candidates"]]
            self.assertIn("09_mags/*.fa", cand_paths)
            self.assertNotIn("09_mags/mag_internal.fa", cand_paths)
            self.assertNotIn("09_mags/mag_link.fa", cand_paths)
            self.assertFalse(any("outside_external" in p or "mag_external.fa" in p for p in cand_paths))

            self.assertEqual(internal_fa.read_text(encoding="utf-8"), ">c1\nACGT\n")
            self.assertEqual(internal_fa.lstat().st_mtime_ns, int_stat_before.st_mtime_ns)
            self.assertEqual(external_fa.read_text(encoding="utf-8"), ">ext1\nTGCA\n")
            self.assertEqual(external_fa.lstat().st_mtime_ns, ext_stat_before.st_mtime_ns)
            self.assertTrue(symlink_fa.is_symlink())
            self.assertEqual(os.readlink(symlink_fa), sym_target_before)


class TestF09AROwnershipMatrix(unittest.TestCase):
    """F09AR-OWN: Closed 7-class ownership matrix and graph-derived cleanup scopes."""

    def test_f09ar_own_01_pipeline_published_removed_and_invalid_combinations_rejected(self) -> None:
        self.assertNotIn("pipeline-published", execution_plan.OUTPUT_OWNERSHIP_VALUES)
        self.assertNotIn("pipeline-published", execution_plan.OWNERSHIP_PUBLICATION_MATRIX)
        self.assertNotIn("pipeline-published", execution_plan.OWNERSHIP_CLEANUP_MATRIX)
        self.assertFalse(any(e["ownership"] == "pipeline-published" for e in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY))

        invalid_matrix_cases = [
            ("pipeline", "external-cache", "auxiliary", "stage-only"),
            ("pipeline", "external-cache", "metadata", "shared"),
            ("02_megahit", "pipeline-owned", "temporary", "stage-only"),
            ("02_megahit", "pipeline-temporary", "final", "stage-only"),
            ("02_megahit", "pipeline-temporary", "auxiliary", "stage-only"),
            ("02_megahit", "pipeline-temporary", "metadata", "stage-only"),
            ("pipeline", "log-status", "final", "never"),
            ("pipeline", "log-status", "temporary", "never"),
            ("pipeline", "log-status", "metadata", "stage-only"),
            ("pipeline", "user-input", "final", "never"),
            ("pipeline", "user-input", "temporary", "never"),
            ("pipeline", "user-input", "auxiliary", "stage-only"),
            ("pipeline", "database-container", "final", "never"),
            ("pipeline", "database-container", "temporary", "never"),
            ("pipeline", "database-container", "auxiliary", "stage-only"),
            ("02_megahit", "pipeline-published", "temporary", "stage-only"),
            ("02_megahit", "pipeline-published", "final", "stage-only"),
        ]
        for idx, (sid, own, pub, cln) in enumerate(invalid_matrix_cases):
            with self.subTest(scenario=f"F09AR-OWN-{own}-{pub}-{cln}"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                rel = f"02_assembly/matrix_bad_{idx}.txt" if sid != "pipeline" else f"matrix_bad_{idx}.txt"
                entry = {
                    "stage_id": sid,
                    "product_id": f"matrix_bad_{idx}",
                    "relative_path": rel,
                    "path_kind": "file",
                    "path_expression": "literal",
                    "ownership": own,
                    "publication_class": pub,
                    "required": False,
                    "empty_policy": "nonempty-required" if pub == "final" else "not-applicable",
                    "member_policy": "single",
                    "validator": "nonempty-file" if pub == "final" else "none",
                    "cleanup_scope": cln,
                    "checkpoint_relevant": False,
                }
                if sid != "pipeline":
                    entry["parent_product_id"] = "02_megahit_root_dir"
                reg.append(entry)
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)

    def test_f09ar_own_02_cleanup_scopes_follow_f08_graph_only(self) -> None:
        reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
        reg.append(
            {
                "stage_id": "07_reassembly",
                "product_id": "07_reassembly_stage_only_note",
                "relative_path": "07_reassembly/stage_only_note.txt",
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
                "parent_product_id": "07_reassembly_root_dir",
            }
        )
        # Invalidation of 06_refinement without descendants omits 07_reassembly's stage-only item;
        # with descendants, F-08 graph includes 07_reassembly in affected_stages.
        plan_no_desc = execution_plan.plan_cleanup_candidates("06_refinement", False, output_registry=reg)
        self.assertEqual(plan_no_desc["affected_stages"], ["06_refinement"])
        self.assertNotIn("07_reassembly_stage_only_note", {c["product_id"] for c in plan_no_desc["candidates"]})

        plan_with_desc = execution_plan.plan_cleanup_candidates("06_refinement", True, output_registry=reg)
        self.assertIn("07_reassembly", plan_with_desc["affected_stages"])
        self.assertIn("07_reassembly_stage_only_note", {c["product_id"] for c in plan_with_desc["candidates"]})

        # Changing a leaf product's cleanup_scope to 'stage-and-descendants' does not invent descendants outside F-08 graph
        leaf_item = next(x for x in reg if x["product_id"] == "12c_run_overview_tsv")
        leaf_item["cleanup_scope"] = "stage-and-descendants"
        leaf_plan = execution_plan.plan_cleanup_candidates("12c_run_overview", True, output_registry=reg)
        self.assertEqual(leaf_plan["affected_stages"], ["12c_run_overview"])
        # Protected scopes and shared entries remain conservatively preserved
        plan_full = execution_plan.plan_cleanup_candidates("01_fastp", True, output_registry=reg)
        excl_map = {e["product_id"]: e["reason"] for e in plan_full["excluded"]}
        self.assertIn("pipeline_binning_root_dir", excl_map)
        self.assertIn("shared", excl_map["pipeline_binning_root_dir"])
        self.assertIn("pipeline_errors_tsv", excl_map)

    def test_f09ar2_full_incompatible_cartesian_ownership_matrix(self) -> None:
        # Independent specification of the closed 7x4x4 ownership compatibility matrix
        all_ownerships = (
            "pipeline-owned",
            "pipeline-temporary",
            "checkpoint-metadata",
            "log-status",
            "external-cache",
            "user-input",
            "database-container",
        )
        all_publications = ("final", "auxiliary", "temporary", "metadata")
        all_cleanups = ("stage-only", "stage-and-descendants", "shared", "never")

        expected_allowed_pub = {
            "pipeline-owned": {"final", "auxiliary", "metadata"},
            "pipeline-temporary": {"temporary"},
            "checkpoint-metadata": {"metadata"},
            "log-status": {"auxiliary", "metadata"},
            "external-cache": {"auxiliary", "metadata"},
            "user-input": {"auxiliary"},
            "database-container": {"auxiliary"},
        }
        expected_allowed_cln = {
            "pipeline-owned": {"stage-only", "stage-and-descendants", "shared", "never"},
            "pipeline-temporary": {"stage-only", "never"},
            "checkpoint-metadata": {"stage-only", "stage-and-descendants", "shared", "never"},
            "log-status": {"never"},
            "external-cache": {"never"},
            "user-input": {"never"},
            "database-container": {"never"},
        }

        incompatible_count = 0
        for idx, (own, pub, cln) in enumerate(
            (o, p, c) for o in all_ownerships for p in all_publications for c in all_cleanups
        ):
            is_allowed = (pub in expected_allowed_pub[own]) and (cln in expected_allowed_cln[own])
            if is_allowed:
                continue
            incompatible_count += 1
            with self.subTest(scenario=f"F09AR2-OWN-CARTESIAN-{own}-{pub}-{cln}"):
                reg = copy.deepcopy(execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY)
                sid = "02_megahit" if own in {"pipeline-owned", "pipeline-temporary"} else "pipeline"
                rel = (
                    f"02_assembly/cart_bad_{idx}.txt"
                    if sid == "02_megahit"
                    else f".checkpoints/cart_bad_{idx}.meta"
                    if own == "checkpoint-metadata"
                    else f"cart_bad_{idx}.txt"
                )
                entry: Dict[str, Any] = {
                    "stage_id": sid,
                    "product_id": f"cart_bad_{idx}",
                    "relative_path": rel,
                    "path_kind": "file",
                    "path_expression": "literal",
                    "ownership": own,
                    "publication_class": pub,
                    "required": False,
                    "empty_policy": "nonempty-required" if pub == "final" else "not-applicable",
                    "member_policy": "single",
                    "validator": (
                        "temporary-artifact"
                        if pub == "temporary"
                        else "nonempty-file"
                        if pub in {"final", "metadata"}
                        else "none"
                    ),
                    "cleanup_scope": cln,
                    "checkpoint_relevant": False,
                }
                if sid == "02_megahit":
                    entry["parent_product_id"] = "02_megahit_root_dir"
                elif own == "checkpoint-metadata":
                    entry["parent_product_id"] = "pipeline_checkpoints_root_dir"
                if cln == "shared":
                    entry["shared_group"] = "binning_root"
                reg.append(entry)
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_output_registry(reg)
        # 112 total triples minus 24 valid = 88 incompatible combinations tested
        self.assertEqual(incompatible_count, 88)


class TestF09ARPipelineScope(unittest.TestCase):
    """F09AR-PIPE: Synthetic 'pipeline' scope is rejected as a stage and allowed only for global infra."""

    def test_f09ar_pipe_01_pipeline_rejected_as_stage_dependency_graph_and_cli_target(self) -> None:
        self.assertNotIn("pipeline", execution_plan.STAGE_IDS)
        self.assertFalse((Path("/tmp/nonexistent") / ".checkpoints/pipeline.done").exists())
        self.assertEqual(
            {s["stage_id"] for s in execution_plan.AUTHORITATIVE_STAGE_REGISTRY if s["stage_id"] == "pipeline"},
            set(),
        )
        for stg in execution_plan.AUTHORITATIVE_STAGE_REGISTRY:
            self.assertNotIn("pipeline", stg["direct_functional_dependencies"])

        with self.subTest(scenario="F09AR-PIPE-stage-registry-rejects-pipeline"):
            bad_stages = copy.deepcopy(execution_plan.AUTHORITATIVE_STAGE_REGISTRY)
            bad_stages.append(
                {
                    "stage_id": "pipeline",
                    "display_order": 17,
                    "public_alias": "pipeline",
                    "execution_function": "step_pipeline",
                    "checkpoint_support": False,
                    "direct_functional_dependencies": [],
                }
            )
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_stage_registry(bad_stages)

        with self.subTest(scenario="F09AR-PIPE-dependency-rejects-pipeline"):
            bad_stages = copy.deepcopy(execution_plan.AUTHORITATIVE_STAGE_REGISTRY)
            bad_stages[0]["direct_functional_dependencies"] = ["pipeline"]
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_stage_registry(bad_stages)

        with self.subTest(scenario="F09AR-PIPE-stage-record-and-subprocess-exit-3"):
            rec = {
                k: ("pipeline" if k == "stage_id" else False if k in {"configured_enabled", "required"} else "x")
                for k in execution_plan.ALL_STAGE_FIELDS
            }
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_stage_record(rec, set())

            for mut_code in (
                "ep.AUTHORITATIVE_STAGE_REGISTRY[0]['stage_id'] = 'pipeline'",
                "ep.AUTHORITATIVE_STAGE_REGISTRY[1]['direct_functional_dependencies'].append('pipeline')",
                "ep.AUTHORITATIVE_STAGE_REGISTRY.append(dict(ep.AUTHORITATIVE_STAGE_REGISTRY[0], stage_id='pipeline', display_order=17))",
            ):
                code = (
                    "import sys; "
                    f"sys.path.insert(0, {str(REPO_ROOT)!r}); "
                    "from scripts import execution_plan as ep; "
                    f"{mut_code}; "
                    "sys.argv = ['execution_plan.py', 'validate-registry', '--input', '/dev/null']; "
                    "ep.main()"
                )
                proc = _run_repo_python_subprocess("-c", code)
                self.assertEqual(proc.returncode, 3, f"{mut_code}: {proc.stderr}")

            # Also verify validate-registry TSV stream containing 'pipeline' as a stage exits 3
            proc_tsv = _run_repo_python_subprocess(
                str(EXECUTION_PLAN_SCRIPT),
                "validate-registry",
                "--input",
                "-",
                input_text="STAGE\tpipeline\t17\tstep_pipeline\ttrue\tapplicable\tnone\tnone\tnone\tnone\tnone\tfalse\tnone\n",
            )
            self.assertEqual(proc_tsv.returncode, 3, proc_tsv.stderr)

        with self.subTest(scenario="F09AR-PIPE-cleanup-from-pipeline-exits-2"):
            res = _run_output_registry_cli("--cleanup-from", "pipeline", "--format", "json")
            self.assertEqual(res.returncode, 2, res.stderr)
            self.assertEqual(res.stdout, "")

        with self.subTest(scenario="F09AR-PIPE-infrastructure-valid-and-absent-from-affected-stages"):
            res_ok = _run_output_registry_cli("--format", "json")
            self.assertEqual(res_ok.returncode, 0, res_ok.stderr)
            doc = json.loads(res_ok.stdout)
            self.assertGreater(len([p for p in doc["products"] if p["stage_id"] == "pipeline"]), 0)
            for sid in execution_plan.STAGE_IDS:
                plan = execution_plan.plan_cleanup_candidates(sid, True)
                self.assertNotIn("pipeline", plan["affected_stages"])

        with self.subTest(scenario="F09AR-PIPE-bash-graph-absent"):
            script_src = SCRIPT_PATH.read_text(encoding="utf-8")
            graph_fn = execution_plan._extract_bash_function_body(script_src, "build_effective_dependency_graph")
            self.assertIsNotNone(graph_fn)
            assert graph_fn is not None
            self.assertNotIn("GRAPH_CHILDREN[pipeline]", graph_fn)
            self.assertNotIn("GRAPH_PARENTS[pipeline]", graph_fn)


class TestF09ARParityHardening(unittest.TestCase):
    """F09AR-PAR-01..10: Hardened bounded hybrid parity across all production surfaces (exit 3)."""

    def _assert_mutated_pipeline_exits_3(
        self,
        label: str,
        mutator: Callable[[str], str],
        *,
        summary_mutator: Callable[[str], str] | None = None,
    ) -> None:
        base_script = SCRIPT_PATH.read_text(encoding="utf-8")
        mut_script = mutator(base_script)
        if summary_mutator is None:
            self.assertNotEqual(mut_script, base_script, f"Mutation '{label}' was a no-op")
        summary_path = REPO_ROOT / "scripts" / "generate_pipeline_summaries.py"
        with tempfile.TemporaryDirectory(prefix="f09ar_par_") as td:
            td_path = Path(td)
            p_script = td_path / "mutated_pipeline.sh"
            p_script.write_text(mut_script, encoding="utf-8")
            cmd_args = [
                str(EXECUTION_PLAN_SCRIPT),
                "validate-registry",
                "--input",
                "/dev/null",
                "--pipeline-script",
                str(p_script),
            ]
            if summary_mutator is not None:
                base_sum = summary_path.read_text(encoding="utf-8")
                mut_sum = summary_mutator(base_sum)
                self.assertNotEqual(mut_sum, base_sum, f"Summary mutation '{label}' was a no-op")
                s_script = td_path / "mutated_summaries.py"
                s_script.write_text(mut_sum, encoding="utf-8")
                cmd_args.extend(["--summary-script", str(s_script)])
            proc = _run_repo_python_subprocess(*cmd_args)
            self.assertEqual(proc.returncode, 3, f"{label} returned {proc.returncode}:\n{proc.stderr}")

    def test_f09ar_par_01_to_10_mandatory_mutations_exit_3(self) -> None:
        with self.subTest(scenario="F09AR-PAR-01-new-scientific-output-in-step_02_megahit"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-01",
                lambda s: s.replace(
                    '    mark_done "02_megahit"',
                    '    printf "x\\n" > "${ASSEMBLY_DIR}/rogue_contigs.fa"\n    mark_done "02_megahit"',
                    1,
                ),
            )

        with self.subTest(scenario="F09AR-PAR-02-wrong-mark_done-stage-id"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-02",
                lambda s: s.replace('    mark_done "02_megahit"', '    mark_done "03_kraken2"', 1),
            )

        with self.subTest(scenario="F09AR-PAR-03-changed-stage_primary_output"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-03",
                lambda s: s.replace(
                    '02_megahit) echo "${CONTIGS:-${ASSEMBLY_DIR}/final.contigs.fa}" ;;',
                    '02_megahit) echo "${ASSEMBLY_DIR}/wrong.contigs.fa" ;;',
                    1,
                ),
            )

        with self.subTest(scenario="F09AR-PAR-04-changed-kraken-write-root"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-04",
                lambda s: s.replace(
                    'local kraken_out="${KRAKEN2_DIR}/kraken_output_${base}.txt"',
                    'local kraken_out="${KRAKEN2_DIR}/reports/kraken_output_${base}.txt"',
                    1,
                ),
            )

        with self.subTest(scenario="F09AR-PAR-05-new-dynamic-gtdbtk-loop-output"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-05",
                lambda s: s.replace(
                    'for path in "${GTDBTK_DIR}/gtdbtk.bac120.summary.tsv" "${GTDBTK_DIR}/gtdbtk.ar53.summary.tsv"; do',
                    'for path in "${GTDBTK_DIR}/gtdbtk.bac120.summary.tsv" "${GTDBTK_DIR}/gtdbtk.ar53.summary.tsv" "${GTDBTK_DIR}/gtdbtk.extra.summary.tsv"; do',
                    1,
                ),
            )

        with self.subTest(scenario="F09AR-PAR-06-added-multiline-validation"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-06-add",
                lambda s: s.replace(
                    '        02_megahit)\n            validate_fasta_file "${ASSEMBLY_DIR}/final.contigs.fa" "MEGAHIT assembly" ;;',
                    '        02_megahit)\n            validate_fasta_file "${ASSEMBLY_DIR}/final.contigs.fa" "MEGAHIT assembly" || return 1\n            validate_fasta_file \\\n                "${ASSEMBLY_DIR}/rogue_multival.fa" "Rogue" ;;',
                    1,
                ),
            )

        with self.subTest(scenario="F09AR-PAR-06-removed-validation"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-06-remove",
                lambda s: s.replace(
                    '            validate_fasta_file "${ASSEMBLY_DIR}/final.contigs.fa" "MEGAHIT assembly" ;;',
                    '            : ;;',
                    1,
                ),
            )

        with self.subTest(scenario="F09AR-PAR-07-removed-inner-mag-fasta-validation"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-07",
                lambda s: s.replace(
                    '                validate_fasta_file "${path}" "retained MAG ($(basename "${path}"))" || return 1',
                    '                :',
                    1,
                ),
            )

        with self.subTest(scenario="F09AR-PAR-08-clean_stage_outputs-targets-another-stage"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-08",
                lambda s: s.replace(
                    '03_kraken2) paths=("${KRAKEN2_DIR}") ;;',
                    '03_kraken2) paths=("${KRAKEN2_DIR}" "${ASSEMBLY_DIR}") ;;',
                    1,
                ),
            )

        with self.subTest(scenario="F09AR-PAR-09-summary-generator-rogue-output"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-09",
                lambda s: s,
                summary_mutator=lambda sm: sm.replace(
                    "        atomic_publish_file(tmp_meta, final_meta)",
                    '        atomic_publish_file(tmp_meta, final_meta)\n        atomic_publish_file(tmp_meta, os.path.join(out_dir, "rogue_summary.tsv"))',
                    1,
                ),
            )

        with self.subTest(scenario="F09AR-PAR-10-backslash-continuation-var-indirection-or-heredoc"):
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-10-var-continuation",
                lambda s: s.replace(
                    '    mark_done "02_megahit"',
                    '    local hidden_target="${ASSEMBLY_DIR}/hidden_indirection.txt"\n    printf "x\\n" > \\\n        "${hidden_target}"\n    mark_done "02_megahit"',
                    1,
                ),
            )
            self._assert_mutated_pipeline_exits_3(
                "F09AR-PAR-10-heredoc",
                lambda s: s.replace(
                    'cat > "${gtdbtk_script}" <<GTDBTK_SCRIPT',
                    'printf "x\\n" > "${GTDBTK_DIR}/rogue_pre_heredoc.tsv"\ncat > "${gtdbtk_script}" <<GTDBTK_SCRIPT',
                    1,
                ),
            )


class TestF09ARDynamicOutputAllowlist(unittest.TestCase):
    """F09AR-ALLOW: Closed, deterministic dynamic output allowlist without silent expansion."""

    def test_f09ar_allow_01_allowlist_contract_no_wildcards_or_whole_function_exclusions(self) -> None:
        req_keys = {"stage_id", "construct", "expected_product_ids", "reason", "verification_method"}
        allow = execution_plan.F09A_DYNAMIC_OUTPUT_ALLOWLIST
        self.assertGreaterEqual(len(allow), 11)
        pairs = []
        by_id = {p["product_id"]: p for p in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY}
        for entry in allow:
            self.assertEqual(set(entry.keys()), req_keys)
            self.assertIn(entry["stage_id"], execution_plan.STAGE_IDS)
            self.assertNotIn("*", entry["construct"])
            self.assertNotIn("?", entry["construct"])
            self.assertFalse(entry["construct"].startswith("step_"))
            self.assertTrue(entry["reason"].strip())
            self.assertTrue(entry["verification_method"].strip())
            self.assertGreaterEqual(len(entry["expected_product_ids"]), 1)
            for pid in entry["expected_product_ids"]:
                self.assertIn(pid, by_id)
                self.assertEqual(by_id[pid]["stage_id"], entry["stage_id"])
            pairs.append((entry["stage_id"], entry["construct"]))
        self.assertEqual(pairs, sorted(pairs))

    def test_f09ar_allow_02_prevents_silent_expansion_and_tests_each_exception(self) -> None:
        with self.subTest(scenario="F09AR-ALLOW-silent-new-entry-fails-exit-3"):
            mut = copy.deepcopy(execution_plan.F09A_DYNAMIC_OUTPUT_ALLOWLIST)
            mut.append(
                {
                    "stage_id": "01_fastp",
                    "construct": "silent_extra_construct",
                    "expected_product_ids": ["01_fastp_trimmed_dir"],
                    "reason": "Silent unapproved expansion",
                    "verification_method": "Should fail",
                }
            )
            mut_sorted = sorted(mut, key=lambda x: (x["stage_id"], x["construct"]))
            with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                execution_plan.validate_output_registry(
                    execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY,
                    dynamic_allowlist=mut_sorted,
                    bash_script_path=str(SCRIPT_PATH),
                )

        # Focused fixture for each allowlisted entry: construct maps to owned registered products
        # and removing its product root or injecting an unregistered sibling write fails parity.
        stage_rogue_targets = {
            "02_megahit": ('    mark_done "02_megahit"', '    mkdir -p "${ASSEMBLY_DIR}/rogue_dir"\n    mark_done "02_megahit"'),
            "04_mapping": ('    mark_done "04_mapping"', '    touch "${MAPPING_DIR}/rogue_idx.bin"\n    mark_done "04_mapping"'),
            "05a_vamb": ('    mark_done "05a_vamb"', '    touch "${VAMB_DIR}/rogue_vamb.tsv"\n    mark_done "05a_vamb"'),
            "05b_metabinner": ('    mark_done "05b_metabinner"', '    touch "${METABINNER_DIR}/rogue_mb.tsv"\n    mark_done "05b_metabinner"'),
            "05c_comebin": ('    mark_done "05c_comebin"', '    touch "${COMEBIN_DIR}/rogue_cb.tsv"\n    mark_done "05c_comebin"'),
            "06_refinement": ('    mark_done "06_refinement"', '    touch "${REFINEMENT_DIR}/rogue_ref.tsv"\n    mark_done "06_refinement"'),
            "07_reassembly": ('    mark_done "07_reassembly"', '    touch "${REASSEMBLY_DIR}/rogue_re.tsv"\n    mark_done "07_reassembly"'),
            "08_checkm2": ('    mark_done "08_checkm2"', '    touch "${CHECKM2_DIR}/rogue_cm2.tsv"\n    mark_done "08_checkm2"'),
            "09_filter_mags": ('    mark_done "09_filter_mags"', '    touch "${MAGS_DIR}/rogue_mag.txt"\n    mark_done "09_filter_mags"'),
            "10_gtdbtk": ('    mark_done "10_gtdbtk"', '    touch "${GTDBTK_DIR}/rogue_gtdb.tsv"\n    mark_done "10_gtdbtk"'),
        }
        base_src = SCRIPT_PATH.read_text(encoding="utf-8")
        for entry in execution_plan.F09A_DYNAMIC_OUTPUT_ALLOWLIST:
            sid = entry["stage_id"]
            with self.subTest(scenario=f"F09AR-ALLOW-fixture-{sid}-{entry['construct']}"):
                self.assertIn(sid, stage_rogue_targets)
                old_tok, new_tok = stage_rogue_targets[sid]
                self.assertIn(old_tok, base_src)
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.validate_bash_output_parity(
                        base_src.replace(old_tok, new_tok, 1), is_path=False
                    )


class TestF09ARLintZeroWrite(unittest.TestCase):
    """F09AR-LINT-01..04: Read-only linting and inspection produce zero bytecode writes inside repo."""

    @staticmethod
    def _bytecode_snapshot(root: Path) -> Dict[str, Any]:
        snap: Dict[str, Any] = {}
        for p in sorted(root.rglob("*")):
            if ".git" in p.parts:
                continue
            if p.name == "__pycache__" or p.suffix in {".pyc", ".pyo"}:
                st = p.lstat()
                digest = hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None
                snap[str(p.relative_to(root))] = (p.is_dir(), st.st_size, st.st_mtime_ns, digest)
        return snap

    def test_f09ar_lint_01_make_lint_writes_zero_bytecode_in_repo(self) -> None:
        before = self._bytecode_snapshot(REPO_ROOT)
        env = dict(os.environ)
        env.pop("PYTHONDONTWRITEBYTECODE", None)
        proc = subprocess.run(["make", "lint"], cwd=str(REPO_ROOT), capture_output=True, text=True, env=env)
        self.assertEqual(proc.returncode, 0, f"make lint failed:\n{proc.stdout}\n{proc.stderr}")
        after = self._bytecode_snapshot(REPO_ROOT)
        self.assertEqual(before, after)

    def test_f09ar_lint_02_to_03_ast_lint_in_tempdir_valid_and_syntax_error_zero_bytecode(self) -> None:
        ast_cmd = (
            "import ast, pathlib, sys; "
            "[compile(ast.parse(pathlib.Path(p).read_bytes(), filename=p), p, 'exec', dont_inherit=True) for p in sys.argv[1:]]"
        )
        with tempfile.TemporaryDirectory(prefix="f09ar_lint_") as td:
            td_path = Path(td)
            ok_py = td_path / "valid_mod.py"
            ok_py.write_text("def hello():\n    return 42\n", encoding="utf-8")
            bad_py = td_path / "broken_mod.py"
            bad_py.write_text("def broken(:\n    pass\n", encoding="utf-8")
            res_ok = _run_repo_python_subprocess("-c", ast_cmd, str(ok_py))
            self.assertEqual(res_ok.returncode, 0, res_ok.stderr)
            self.assertEqual(list(td_path.rglob("*.pyc")), [])
            self.assertFalse((td_path / "__pycache__").exists())

            res_bad = _run_repo_python_subprocess("-c", ast_cmd, str(bad_py))
            self.assertNotEqual(res_bad.returncode, 0)
            self.assertEqual(list(td_path.rglob("*.pyc")), [])
            self.assertFalse((td_path / "__pycache__").exists())

    def test_f09ar_lint_04_execution_plan_cli_writes_zero_bytecode(self) -> None:
        before = self._bytecode_snapshot(REPO_ROOT)
        r1 = _run_output_registry_cli("--format", "json")
        self.assertEqual(r1.returncode, 0, r1.stderr)
        r2 = _run_repo_python_subprocess(
            str(EXECUTION_PLAN_SCRIPT), "validate-registry", "--input", "/dev/null"
        )
        self.assertEqual(r2.returncode, 0, r2.stderr)
        after = self._bytecode_snapshot(REPO_ROOT)
        self.assertEqual(before, after)


class TestF09ARRollbackSafety(unittest.TestCase):
    """F09AR-RB: Isolated /tmp baseline snapshot and safe manifest rollback without destructive git."""

    @staticmethod
    def _sha(p: Path) -> str:
        return hashlib.sha256(p.read_bytes()).hexdigest()

    def test_f09ar_rb_01_to_12_isolated_tmp_rollback_and_dirty_repo_preservation(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09ar_rb_fixture_") as td:
            root = Path(td)
            repo = root / "temp_repo"
            base_dir = root / "baseline_copies"
            repo.mkdir()
            base_dir.mkdir()

            # Initialize isolated temp git repo with clean commit + pre-existing dirty edit + untracked dirs
            subprocess.run(["git", "init", "-q"], cwd=str(repo), check=True)
            subprocess.run(["git", "config", "user.email", "test@example.invalid"], cwd=str(repo), check=True)
            subprocess.run(["git", "config", "user.name", "Test"], cwd=str(repo), check=True)

            tracked_ep = repo / "scripts" / "execution_plan.py"
            tracked_sh = repo / "run_metagenomics_pipeline.sh"
            unrelated_dirty = repo / "unrelated.py"
            tracked_ep.parent.mkdir(parents=True)
            tracked_ep.write_text("# committed v1\n", encoding="utf-8")
            tracked_sh.write_text("#!/usr/bin/env bash\n", encoding="utf-8")
            tracked_sh.chmod(0o755)
            unrelated_dirty.write_text("# committed unrelated\n", encoding="utf-8")
            subprocess.run(["git", "add", "."], cwd=str(repo), check=True)
            subprocess.run(["git", "commit", "-q", "-m", "init"], cwd=str(repo), check=True)

            # Pre-existing dirty modification BEFORE F-09A-R + pre-existing untracked artifacts
            tracked_ep.write_text("# pre-existing F09A dirty\n", encoding="utf-8")
            unrelated_dirty.write_text("# pre-existing unrelated dirty\n", encoding="utf-8")
            for udir in ("db", "Prueba", "metagenomics_out", "scripts/__pycache__"):
                (repo / udir).mkdir(parents=True, exist_ok=True)
            (repo / "db" / "taxo.k2d").write_text("DBDATA", encoding="utf-8")
            (repo / "scripts" / "__pycache__" / "mod.cpython-312.pyc").write_bytes(b"PYC0")
            ext_target = root / "external_ref.txt"
            ext_target.write_text("ext", encoding="utf-8")
            sym_path = repo / "link_ref.txt"
            sym_path.symlink_to(ext_target)

            head_before = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=str(repo), text=True).strip()
            snap_before = f09ar_rollback.snapshot_fixture(repo)

            # Copy baseline files (never HEAD)
            shutil.copy2(tracked_ep, base_dir / "execution_plan.py")
            shutil.copy2(tracked_sh, base_dir / "run_metagenomics_pipeline.sh")
            new_f09ar_file = repo / "f09ar_temp_helper.py"

            manifest = [
                {
                    "path": "scripts/execution_plan.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "deleted_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": oct(tracked_ep.lstat().st_mode & 0o777),
                    "baseline_symlink_target": None,
                    "baseline_sha256": self._sha(base_dir / "execution_plan.py"),
                    "current_type": "file",
                    "current_sha256": "",
                    "rollback_source": str(base_dir / "execution_plan.py"),
                    "implementation_block": "S2-S6",
                },
                {
                    "path": "run_metagenomics_pipeline.sh",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "deleted_by_iteration": True,
                    "baseline_type": "file",
                    "baseline_mode": oct(tracked_sh.lstat().st_mode & 0o777),
                    "baseline_symlink_target": None,
                    "baseline_sha256": self._sha(base_dir / "run_metagenomics_pipeline.sh"),
                    "current_type": "absent",
                    "current_sha256": None,
                    "rollback_source": str(base_dir / "run_metagenomics_pipeline.sh"),
                    "implementation_block": "S1",
                },
                {
                    "path": "f09ar_temp_helper.py",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "deleted_by_iteration": False,
                    "baseline_type": None,
                    "baseline_mode": None,
                    "baseline_symlink_target": None,
                    "baseline_sha256": None,
                    "current_type": "file",
                    "current_sha256": "",
                    "rollback_source": None,
                    "implementation_block": "RB-test",
                },
            ]

            # Apply mutations in temp repo (edit, delete, create)
            tracked_ep.write_text("# F09AR modified\n", encoding="utf-8")
            tracked_sh.unlink()
            new_f09ar_file.write_text("# temp created\n", encoding="utf-8")
            manifest[0]["current_sha256"] = self._sha(tracked_ep)
            manifest[2]["current_sha256"] = self._sha(new_f09ar_file)
            self.assertNotEqual(manifest[0]["current_sha256"], manifest[0]["baseline_sha256"])

            # Corrupt baseline copy blocks restoration without overwriting
            corrupt_src = base_dir / "corrupt.py"
            corrupt_src.write_text("CORRUPTED", encoding="utf-8")
            corrupt_res = f09ar_rollback.execute_fixture_rollback(
                repo,
                [{**manifest[0], "rollback_source": str(corrupt_src)}],
            )
            self.assertEqual(corrupt_res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertEqual(tracked_ep.read_text(encoding="utf-8"), "# F09AR modified\n")

            # Perform safe manifest rollback
            rb_res = f09ar_rollback.execute_fixture_rollback(repo, manifest)
            self.assertEqual(rb_res.status, f09ar_rollback.STATUS_COMPLETE, (rb_res.conflicts, rb_res.errors))
            snap_after = f09ar_rollback.snapshot_fixture(repo)
            head_after = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=str(repo), text=True).strip()

            self.assertEqual(head_after, head_before)
            self.assertEqual(tracked_ep.read_text(encoding="utf-8"), "# pre-existing F09A dirty\n")
            self.assertEqual(unrelated_dirty.read_text(encoding="utf-8"), "# pre-existing unrelated dirty\n")
            self.assertFalse(new_f09ar_file.exists())
            self.assertEqual(snap_before, snap_after)


class TestF09AR2ParityFailClosed(unittest.TestCase):
    """F09AR2-PAR-01..10: Fail-closed static Bash & inline-Python parity checks (exit 3, empty stdout, bounded stderr, zero writes)."""

    def _run_parity_cli(self, mutated_script: str) -> subprocess.CompletedProcess[str]:
        with tempfile.TemporaryDirectory(prefix="f09ar2_par_") as td:
            td_path = Path(td)
            p_script = td_path / "mutated_pipeline.sh"
            p_script.write_text(mutated_script, encoding="utf-8")
            before_files = sorted(str(p.relative_to(td_path)) for p in td_path.rglob("*"))
            proc = _run_repo_python_subprocess(
                str(EXECUTION_PLAN_SCRIPT),
                "validate-registry",
                "--input",
                "/dev/null",
                "--pipeline-script",
                str(p_script),
                cwd=td_path,
            )
            after_files = sorted(str(p.relative_to(td_path)) for p in td_path.rglob("*"))
            self.assertEqual(before_files, after_files, "Parity validation must perform zero filesystem writes")
            return proc

    def _inject_in_step_02(self, snippet: str) -> str:
        base_script = SCRIPT_PATH.read_text(encoding="utf-8")
        anchor = '    mark_done "02_megahit"'
        self.assertIn(anchor, base_script)
        mutated = base_script.replace(anchor, f"{snippet}\n{anchor}", 1)
        self.assertNotEqual(mutated, base_script)
        return mutated

    def _assert_fail_closed_exit_3(self, label: str, snippet: str) -> None:
        proc = self._run_parity_cli(self._inject_in_step_02(snippet))
        self.assertEqual(proc.returncode, 3, f"{label}: expected exit 3, got {proc.returncode}\nSTDERR:\n{proc.stderr}")
        self.assertEqual(proc.stdout, "", f"{label}: stdout must be empty on parity failure")
        self.assertTrue(proc.stderr.strip(), f"{label}: stderr diagnostic must be non-empty")
        self.assertLessEqual(len(proc.stderr), 700, f"{label}: stderr diagnostic must be bounded")
        self.assertEqual(len(proc.stderr.strip().splitlines()), 1, f"{label}: stderr diagnostic should be bounded single-line")

    def _assert_valid_exit_0(self, label: str, snippet: str) -> None:
        proc = self._run_parity_cli(self._inject_in_step_02(snippet))
        self.assertEqual(proc.returncode, 0, f"{label}: expected exit 0, got {proc.returncode}\nSTDERR:\n{proc.stderr}")
        self.assertEqual(proc.stdout, "")

    def test_f09ar2_par_01_printf_v_multiple_components_and_unsupported_forms(self) -> None:
        with self.subTest(scenario="F09AR2-PAR-01-composite-unregistered-touch"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-01-touch",
                '    printf -v target \'%s/%s\' "${ASSEMBLY_DIR}" "unexpected.txt"\n'
                '    touch "${target}"',
            )
        with self.subTest(scenario="F09AR2-PAR-01-composite-unregistered-redirect"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-01-redir",
                '    printf -v target \'%s/%s\' "${ASSEMBLY_DIR}" "unexpected.txt"\n'
                '    printf "data\\n" > "${target}"',
            )
        with self.subTest(scenario="F09AR2-PAR-01-unsupported-directive"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-01-bad-directive",
                '    printf -v target \'%s/out_%d.txt\' "${ASSEMBLY_DIR}" 42\n'
                '    touch "${target}"',
            )
        with self.subTest(scenario="F09AR2-PAR-01-missing-arg"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-01-missing-arg",
                '    printf -v target \'%s/%s\' "${ASSEMBLY_DIR}"\n'
                '    touch "${target}"',
            )
        with self.subTest(scenario="F09AR2-PAR-01-dynamic-format"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-01-dynamic-fmt",
                '    printf -v target "${DYN_FMT}" "${ASSEMBLY_DIR}" "unexpected.txt"\n'
                '    touch "${target}"',
            )
        with self.subTest(scenario="F09AR2-PAR-01-ambiguous-unresolved-arg"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-01-unresolved-arg",
                '    printf -v target \'%s/%s\' "${ASSEMBLY_DIR}" "${UNKNOWN_LEAF}"\n'
                '    touch "${target}"',
            )

    def test_f09ar2_par_02_redirect_after_heredoc_delimiter(self) -> None:
        with self.subTest(scenario="F09AR2-PAR-02-quoted-single"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-02-single",
                '    cat <<\'EOF\' > "${ASSEMBLY_DIR}/unexpected.txt"\n'
                'content\n'
                'EOF',
            )
        with self.subTest(scenario="F09AR2-PAR-02-quoted-double"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-02-double",
                '    cat <<"EOF" > "${ASSEMBLY_DIR}/unexpected.txt"\n'
                'content\n'
                'EOF',
            )
        with self.subTest(scenario="F09AR2-PAR-02-tab-stripped"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-02-dash",
                '    cat <<-EOF >> "${ASSEMBLY_DIR}/unexpected.txt"\n'
                '\tcontent\n'
                '\tEOF',
            )
        with self.subTest(scenario="F09AR2-PAR-02-unquoted-heredoc-cmdsub"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-02-unquoted-cmdsub",
                '    cat <<EOF > "${LOGS_DIR}/step_02_megahit.log"\n'
                '$(touch "${ASSEMBLY_DIR}/unexpected.txt")\n'
                'EOF',
            )

    def test_f09ar2_par_03_redirect_inside_command_substitution(self) -> None:
        with self.subTest(scenario="F09AR2-PAR-03-double-quoted-dollar-paren"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-03-dq",
                '    x="$(printf data > "${ASSEMBLY_DIR}/unexpected.txt")"',
            )
        with self.subTest(scenario="F09AR2-PAR-03-backticks"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-03-bt",
                '    x=`printf data > "${ASSEMBLY_DIR}/unexpected.txt"`',
            )
        with self.subTest(scenario="F09AR2-PAR-03-unquoted-dollar-paren"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-03-unq",
                '    x=$(cp "${CONTIGS}" "${ASSEMBLY_DIR}/unexpected.fa")',
            )

    def test_f09ar2_par_04_touch_target_from_array_and_unresolved(self) -> None:
        with self.subTest(scenario="F09AR2-PAR-04-array-touch"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-04-arr",
                '    targets=("${ASSEMBLY_DIR}/a.txt" "${ASSEMBLY_DIR}/b.txt")\n'
                '    touch "${targets[1]}"',
            )
        with self.subTest(scenario="F09AR2-PAR-04-unresolved-touch"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-04-unres",
                '    touch "${UNKNOWN_TOUCH_TARGET}"',
            )
        with self.subTest(scenario="F09AR2-PAR-04-unknown-array-touch"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-04-unknown-arr",
                '    touch "${unknown_targets[0]}"',
            )

    def test_f09ar2_par_05_tee_target_from_array_and_other_write_commands(self) -> None:
        with self.subTest(scenario="F09AR2-PAR-05-array-tee-herestring"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-05-tee-arr",
                '    targets=("${ASSEMBLY_DIR}/a.txt" "${ASSEMBLY_DIR}/b.txt")\n'
                '    tee "${targets[0]}" <<< "data"',
            )
        with self.subTest(scenario="F09AR2-PAR-05-unresolved-tee"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-05-tee-unres",
                '    tee "${UNKNOWN_TEE_TARGET}" <<< "data"',
            )
        with self.subTest(scenario="F09AR2-PAR-05-install-cp-mv-fail-closed"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-05-install",
                '    install -m 0644 "${CONTIGS}" "${ASSEMBLY_DIR}/unexpected_install.fa"',
            )
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-05-cp-unres",
                '    cp "${CONTIGS}" "${UNKNOWN_CP_DST}"',
            )
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-05-mv-unres",
                '    mv "${CONTIGS}" "${UNKNOWN_MV_DST}"',
            )

    def test_f09ar2_par_06_inline_python_open_write_modes_and_executors(self) -> None:
        for mode in ("w", "a", "x", "r+", "w+", "a+", "x+"):
            with self.subTest(scenario=f"F09AR2-PAR-06-open-mode-{mode}"):
                self._assert_fail_closed_exit_3(
                    f"F09AR2-PAR-06-open-{mode}",
                    '    python3 - "${ASSEMBLY_DIR}" <<\'PYEOF\'\n'
                    'import os, sys\n'
                    f'with open(os.path.join(sys.argv[1], "unexpected.txt"), "{mode}") as fh:\n'
                    '    fh.write("x")\n'
                    'PYEOF',
                )
        for py_cmd in ("python -", "env python3 -", "command python3 -", '"${PYTHON}" -'):
            with self.subTest(scenario=f"F09AR2-PAR-06-exec-{py_cmd}"):
                self._assert_fail_closed_exit_3(
                    f"F09AR2-PAR-06-exec-{py_cmd}",
                    f'    {py_cmd} "${{ASSEMBLY_DIR}}" <<\'ARBITRARY_DELIM\'\n'
                    'import os, sys\n'
                    'open(os.path.join(sys.argv[1], "unexpected.txt"), "w").write("x")\n'
                    'ARBITRARY_DELIM',
                )
        with self.subTest(scenario="F09AR2-PAR-06-unresolved-open-target"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-06-unres",
                '    python3 <<\'PYEOF\'\n'
                'import os\n'
                'open(os.environ["UNKNOWN_OUT_VAR"], "w").write("x")\n'
                'PYEOF',
            )

    def test_f09ar2_par_07_inline_python_path_write_text(self) -> None:
        with self.subTest(scenario="F09AR2-PAR-07-write-text"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-07",
                '    python3 - "${ASSEMBLY_DIR}" <<\'PYEOF\'\n'
                'from pathlib import Path\n'
                'import sys\n'
                '(Path(sys.argv[1]) / "unexpected.txt").write_text("data")\n'
                'PYEOF',
            )
        with self.subTest(scenario="F09AR2-PAR-07-inline-c-in-cmdsub"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-07-inline-c",
                '    x=$(python3 -c \'from pathlib import Path; Path("02_assembly/unexpected.txt").write_text("x")\')',
            )

    def test_f09ar2_par_08_inline_python_write_bytes_and_fs_apis(self) -> None:
        with self.subTest(scenario="F09AR2-PAR-08-write-bytes"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-08-write-bytes",
                '    python3 - "${ASSEMBLY_DIR}" <<\'PYEOF\'\n'
                'from pathlib import Path\n'
                'import sys\n'
                '(Path(sys.argv[1]) / "unexpected.bin").write_bytes(b"data")\n'
                'PYEOF',
            )
        api_snippets = {
            "Path.touch": 'from pathlib import Path; import sys; (Path(sys.argv[1]) / "u.txt").touch()',
            "Path.mkdir": 'from pathlib import Path; import sys; (Path(sys.argv[1]) / "udir").mkdir()',
            "os.mkdir": 'import os, sys; os.mkdir(os.path.join(sys.argv[1], "udir"))',
            "os.makedirs": 'import os, sys; os.makedirs(os.path.join(sys.argv[1], "udir"), exist_ok=True)',
            "os.rename": 'import os, sys; os.rename("src", os.path.join(sys.argv[1], "u.fa"))',
            "os.replace": 'import os, sys; os.replace("src", os.path.join(sys.argv[1], "u.fa"))',
            "shutil.copy": 'import os, shutil, sys; shutil.copy("src", os.path.join(sys.argv[1], "u.fa"))',
            "shutil.copy2": 'import os, shutil, sys; shutil.copy2("src", os.path.join(sys.argv[1], "u.fa"))',
            "shutil.copyfile": 'import os, shutil, sys; shutil.copyfile("src", os.path.join(sys.argv[1], "u.fa"))',
            "shutil.copytree": 'import os, shutil, sys; shutil.copytree("src", os.path.join(sys.argv[1], "udir"))',
            "shutil.move": 'import os, shutil, sys; shutil.move("src", os.path.join(sys.argv[1], "u.fa"))',
        }
        for api_name, body in api_snippets.items():
            with self.subTest(scenario=f"F09AR2-PAR-08-{api_name}"):
                self._assert_fail_closed_exit_3(
                    f"F09AR2-PAR-08-{api_name}",
                    f'    python3 - "${{ASSEMBLY_DIR}}" <<\'PYAPI\'\n{body}\nPYAPI',
                )

    def test_f09ar2_par_09_unsafe_default_value_expressions(self) -> None:
        with self.subTest(scenario="F09AR2-PAR-09-colon-dash-bad-root"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-09-bad-root",
                '    mkdir -p "${ASSEMBLY_DIR:-${OUTDIR}/bad_root}"',
            )
        with self.subTest(scenario="F09AR2-PAR-09-known-var-unsafe-fallback"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-09-known-var",
                '    local KNOWN_VAR="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    printf "x\\n" > "${KNOWN_VAR:-${OUTDIR}/unexpected.txt}"',
            )
        with self.subTest(scenario="F09AR2-PAR-09-dash-without-colon"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-09-no-colon",
                '    mkdir -p "${ASSEMBLY_DIR-${OUTDIR}/bad_root}"',
            )
        with self.subTest(scenario="F09AR2-PAR-09-nested-default"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-09-nested",
                '    local KNOWN_VAR="${ASSEMBLY_DIR}"\n'
                '    mkdir -p "${ASSEMBLY_DIR:-${KNOWN_VAR:-${OUTDIR}/nested_bad}}"',
            )

    def test_f09ar2_par_10_multiline_command_substitution(self) -> None:
        with self.subTest(scenario="F09AR2-PAR-10-unquoted-multiline"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-10-unq",
                '    x=$(\n'
                '        touch "${ASSEMBLY_DIR}/unexpected.txt"\n'
                '    )',
            )
        with self.subTest(scenario="F09AR2-PAR-10-quoted-multiline"):
            self._assert_fail_closed_exit_3(
                "F09AR2-PAR-10-dq",
                '    x="$(\n'
                '        mkdir -p "${ASSEMBLY_DIR}/unexpected_dir"\n'
                '    )"',
            )

    def test_f09ar2_par_valid_registered_constructs_no_false_positives(self) -> None:
        with self.subTest(scenario="F09AR2-PAR-VALID-printf-v-registered"):
            self._assert_valid_exit_0(
                "valid-printf-v",
                '    printf -v reg_target \'%s/%s\' "${ASSEMBLY_DIR}" "final.contigs.fa"\n'
                '    touch "${reg_target}"',
            )
        with self.subTest(scenario="F09AR2-PAR-VALID-heredoc-after-redirect-fasta"):
            self._assert_valid_exit_0(
                "valid-heredoc-fasta",
                '    cat <<\'EOF\' > "${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '>contig_1\n'
                'ACGTACGT\n'
                'EOF',
            )
        with self.subTest(scenario="F09AR2-PAR-VALID-cmdsub-registered"):
            self._assert_valid_exit_0(
                "valid-cmdsub",
                '    x="$(printf \'>c1\\nACGT\\n\' > "${ASSEMBLY_DIR}/final.contigs.fa")"',
            )
        with self.subTest(scenario="F09AR2-PAR-VALID-array-touch-tee-registered"):
            self._assert_valid_exit_0(
                "valid-array",
                '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
                '    touch "${targets[0]}"\n'
                '    tee "${targets[0]}" <<< ">c1"',
            )
        with self.subTest(scenario="F09AR2-PAR-VALID-inline-python-registered-and-readonly"):
            self._assert_valid_exit_0(
                "valid-inline-python",
                '    python3 - "${ASSEMBLY_DIR}" <<\'PYOK\'\n'
                'from pathlib import Path\n'
                'import sys\n'
                'p = Path(sys.argv[1]) / "final.contigs.fa"\n'
                'p.write_text(">c1\\nACGT\\n")\n'
                'with open(p, "r") as fh:\n'
                '    _ = fh.read()\n'
                'PYOK',
            )
        with self.subTest(scenario="F09AR2-PAR-VALID-safe-default-both-registered"):
            self._assert_valid_exit_0(
                "valid-default-both-branches",
                '    mkdir -p "${ASSEMBLY_DIR:-${ASSEMBLY_DIR}/megahit_raw}"',
            )


class TestF09AR2TemplateSubstitution(unittest.TestCase):
    """F09AR2-TPL-01..11: Template substitution safety, no global fallback, literal-safe values."""

    def setUp(self) -> None:
        self.by_id = {e["product_id"]: copy.deepcopy(e) for e in execution_plan.AUTHORITATIVE_OUTPUT_REGISTRY}
        self.r1_prod = self.by_id["01_fastp_clean_r1"]

    def test_f09ar2_tpl_01_to_07_rejected_cases(self) -> None:
        rejected_values = [
            ("F09AR2-TPL-01", "<sample>"),
            ("F09AR2-TPL-02", "a<unknown>b"),
            ("F09AR2-TPL-03", "a*b"),
            ("F09AR2-TPL-04", "a?b"),
            ("F09AR2-TPL-05-brackets", "a[b]"),
            ("F09AR2-TPL-05-lbracket", "a[b"),
            ("F09AR2-TPL-05-rbracket", "a]b"),
            ("F09AR2-TPL-whitespace", "   "),
            ("F09AR2-TPL-git", ".git"),
            ("F09AR2-TPL-dot", "."),
            ("F09AR2-TPL-dotdot", ".."),
            ("F09AR2-TPL-slash", "a/b"),
            ("F09AR2-TPL-backslash", "a\\b"),
            ("F09AR2-TPL-nul", "a\x00b"),
            ("F09AR2-TPL-cr", "a\rb"),
            ("F09AR2-TPL-lf", "a\nb"),
        ]
        with mock.patch("os.path.exists", side_effect=AssertionError("fs lookup forbidden")), mock.patch(
            "os.stat", side_effect=AssertionError("stat forbidden")
        ), mock.patch("glob.glob", side_effect=AssertionError("glob forbidden")):
            for tag, bad_val in rejected_values:
                with self.subTest(scenario=tag):
                    with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                        execution_plan.substitute_output_template(self.r1_prod, {"sample": bad_val})

            # F09AR2-TPL-06: unlisted product_id must NOT fall back to global placeholder set
            with self.subTest(scenario="F09AR2-TPL-06-unlisted-product-id"):
                unlisted = copy.deepcopy(self.r1_prod)
                unlisted["product_id"] = "unlisted_custom_template_product"
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.substitute_output_template(unlisted, {"sample": "sample_01"})

            # F09AR2-TPL-07: placeholder not permitted for the product
            with self.subTest(scenario="F09AR2-TPL-07-unpermitted-placeholder-in-path"):
                bad_tpl = copy.deepcopy(self.r1_prod)
                bad_tpl["relative_path"] = "01_qc/trimmed/<part>_R1.fastq.gz"
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.substitute_output_template(bad_tpl, {"part": "1"})

            with self.subTest(scenario="F09AR2-TPL-07-unpermitted-placeholder-in-values"):
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.substitute_output_template(self.r1_prod, {"sample": "sample_01", "part": "1"})

            # Mutated template path escaping product's contractual parent root must fail
            with self.subTest(scenario="F09AR2-TPL-contractual-parent-root-escape"):
                escaped = copy.deepcopy(self.r1_prod)
                escaped["relative_path"] = "02_assembly/<sample>_R1.fastq.gz"
                with self.assertRaises(execution_plan.ExecutionPlanInternalError):
                    execution_plan.substitute_output_template(escaped, {"sample": "sample_01"})

    def test_f09ar2_tpl_08_to_11_valid_cases_and_safe_chars(self) -> None:
        valid_cases = [
            ("F09AR2-TPL-08", "sample_01", "01_qc/trimmed/sample_01_R1.fastq.gz"),
            ("F09AR2-TPL-09", "muestra_ñ", "01_qc/trimmed/muestra_ñ_R1.fastq.gz"),
            ("F09AR2-TPL-10", "sample 01", "01_qc/trimmed/sample 01_R1.fastq.gz"),
            ("F09AR2-TPL-11", "-sample", "01_qc/trimmed/-sample_R1.fastq.gz"),
            ("F09AR2-TPL-unicode-spaces-brackets-hyphen", "-muestra (μ) {1}", "01_qc/trimmed/-muestra (μ) {1}_R1.fastq.gz"),
        ]
        with mock.patch("os.path.exists", side_effect=AssertionError("fs lookup forbidden")), mock.patch(
            "os.stat", side_effect=AssertionError("stat forbidden")
        ), mock.patch("os.lstat", side_effect=AssertionError("lstat forbidden")), mock.patch(
            "glob.glob", side_effect=AssertionError("glob forbidden")
        ):
            for tag, val, expected in valid_cases:
                with self.subTest(scenario=tag):
                    rendered = execution_plan.substitute_output_template(self.r1_prod, {"sample": val})
                    self.assertEqual(rendered, expected)
                    self.assertEqual(execution_plan.validate_declared_output_path(rendered), expected)
                    for forbidden in ("<", ">", "*", "?", "[", "]"):
                        self.assertNotIn(forbidden, rendered)


class TestF09AR2RollbackSafety(unittest.TestCase):
    """F09AR2-RB-01..12: Conflict-aware, symlink-safe, partial-dependency-checked /tmp fixture rollback."""

    @staticmethod
    def _sha(p: Path) -> str:
        return hashlib.sha256(p.read_bytes()).hexdigest()

    def _make_fixture(self) -> tuple[tempfile.TemporaryDirectory[str], Path, Path, Path]:
        td = tempfile.TemporaryDirectory(prefix="f09ar2_rb_")
        root = Path(td.name)
        fixture = root / "fixture_repo"
        baseline = root / "baseline_copies"
        fixture.mkdir()
        baseline.mkdir()
        return td, root, fixture, baseline

    def test_f09ar2_rb_01_concurrent_modification_blocks_restoration(self) -> None:
        td, _, fixture, baseline = self._make_fixture()
        try:
            target = fixture / "scripts" / "execution_plan.py"
            target.parent.mkdir(parents=True)
            target.write_text("# baseline\n", encoding="utf-8")
            base_copy = baseline / "execution_plan.py"
            shutil.copy2(target, base_copy)
            base_sha = self._sha(base_copy)

            target.write_text("# iteration edit\n", encoding="utf-8")
            iter_sha = self._sha(target)
            # Simulate concurrent external edit AFTER manifest recording
            target.write_text("# concurrent external edit\n", encoding="utf-8")

            manifest = [
                {
                    "path": "scripts/execution_plan.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_symlink_target": None,
                    "baseline_sha256": base_sha,
                    "current_type": "file",
                    "current_sha256": iter_sha,
                    "implementation_block": "B1",
                    "rollback_source": str(base_copy),
                }
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.conflicts)
            self.assertEqual(target.read_text(encoding="utf-8"), "# concurrent external edit\n")
        finally:
            td.cleanup()

    def test_f09ar2_rb_02_created_file_modified_later_preserved_and_blocks(self) -> None:
        td, _, fixture, _ = self._make_fixture()
        try:
            created = fixture / "tests" / "new_helper.py"
            created.parent.mkdir(parents=True)
            created.write_text("# created by iteration\n", encoding="utf-8")
            created_sha = self._sha(created)
            # Later edit after creation
            created.write_text("# user edited after creation\n", encoding="utf-8")

            manifest = [
                {
                    "path": "tests/new_helper.py",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "baseline_type": None,
                    "baseline_mode": None,
                    "baseline_symlink_target": None,
                    "baseline_sha256": None,
                    "current_type": "file",
                    "current_sha256": created_sha,
                    "implementation_block": "B1",
                    "rollback_source": None,
                }
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.conflicts)
            self.assertTrue(created.is_file())
            self.assertEqual(created.read_text(encoding="utf-8"), "# user edited after creation\n")
        finally:
            td.cleanup()

    def test_f09ar2_rb_03_and_04_baseline_symlink_restored_and_external_target_untouched(self) -> None:
        td, root, fixture, _ = self._make_fixture()
        try:
            ext_a = root / "external_target_a.txt"
            ext_b = root / "external_target_b.txt"
            ext_a.write_bytes(b"EXTERNAL-TARGET-A-BYTES")
            ext_b.write_bytes(b"EXTERNAL-TARGET-B-BYTES")
            ext_a_sha_before = self._sha(ext_a)
            ext_b_sha_before = self._sha(ext_b)

            link = fixture / "config" / "active.link"
            link.parent.mkdir(parents=True)
            link.symlink_to(str(ext_a))
            # Iteration repoints symlink to ext_b
            link.unlink()
            link.symlink_to(str(ext_b))

            manifest = [
                {
                    "path": "config/active.link",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "symlink",
                    "baseline_mode": None,
                    "baseline_symlink_target": str(ext_a),
                    "baseline_sha256": None,
                    "current_type": "symlink",
                    "current_symlink_target": str(ext_b),
                    "current_sha256": None,
                    "implementation_block": "B1",
                    "rollback_source": None,
                }
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_COMPLETE, (res.conflicts, res.errors))
            self.assertTrue(link.is_symlink())
            self.assertEqual(os.readlink(link), str(ext_a))
            self.assertEqual(self._sha(ext_a), ext_a_sha_before)
            self.assertEqual(self._sha(ext_b), ext_b_sha_before)
        finally:
            td.cleanup()

    def test_f09ar2_rb_05_to_07_protected_and_traversal_paths_rejected(self) -> None:
        td, _, fixture, baseline = self._make_fixture()
        try:
            dummy_src = baseline / "dummy.txt"
            dummy_src.write_text("base", encoding="utf-8")
            dummy_sha = self._sha(dummy_src)
            for tag, bad_path in (
                ("F09AR2-RB-05-db", "db/taxo.k2d"),
                ("F09AR2-RB-06-containers", "containers/fastp.sif"),
                ("F09AR2-RB-07-Prueba", "Prueba/sample.fq"),
                ("F09AR2-RB-07-metagenomics_out", "metagenomics_out/01_qc/a.txt"),
                ("F09AR2-RB-traversal", "../escape.txt"),
                ("F09AR2-RB-absolute", "/tmp/abs.txt"),
                ("F09AR2-RB-nul", "scripts/bad\x00.py"),
                ("F09AR2-RB-cr", "scripts/bad\r.py"),
                ("F09AR2-RB-lf", "scripts/bad\n.py"),
            ):
                with self.subTest(scenario=tag):
                    manifest = [
                        {
                            "path": bad_path,
                            "existed_before": True,
                            "created_by_iteration": False,
                            "baseline_type": "file",
                            "baseline_mode": "0o644",
                            "baseline_symlink_target": None,
                            "baseline_sha256": dummy_sha,
                            "current_type": "absent",
                            "current_sha256": None,
                            "deleted_by_iteration": True,
                            "implementation_block": "B1",
                            "rollback_source": str(dummy_src),
                        }
                    ]
                    res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
                    self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
                    self.assertTrue(res.errors)

            # Never allow operating on real repository root
            with self.subTest(scenario="F09AR2-RB-refuse-real-repo"):
                res_repo = f09ar_rollback.execute_fixture_rollback(
                    REPO_ROOT,
                    [
                        {
                            "path": "Makefile",
                            "existed_before": True,
                            "created_by_iteration": False,
                            "baseline_type": "file",
                            "baseline_mode": "0o644",
                            "baseline_symlink_target": None,
                            "baseline_sha256": dummy_sha,
                            "current_type": "file",
                            "current_sha256": dummy_sha,
                            "implementation_block": "B1",
                            "rollback_source": str(dummy_src),
                        }
                    ],
                )
                self.assertEqual(res_repo.status, f09ar_rollback.STATUS_BLOCKED)
        finally:
            td.cleanup()

    def test_f09ar2_rb_08_manifest_absent_path_rejected(self) -> None:
        td, _, fixture, baseline = self._make_fixture()
        try:
            f1 = fixture / "a.txt"
            f1.write_text("v1", encoding="utf-8")
            b1 = baseline / "a.txt"
            shutil.copy2(f1, b1)
            f1.write_text("v2", encoding="utf-8")
            manifest = [
                {
                    "path": "a.txt",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_symlink_target": None,
                    "baseline_sha256": self._sha(b1),
                    "current_type": "file",
                    "current_sha256": self._sha(f1),
                    "implementation_block": "B1",
                    "rollback_source": str(b1),
                }
            ]
            res = f09ar_rollback.execute_fixture_rollback(
                fixture, manifest, requested_paths=["not_in_manifest.txt"]
            )
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.errors)
            self.assertEqual(f1.read_text(encoding="utf-8"), "v2")
        finally:
            td.cleanup()

    def test_f09ar2_rb_09_file_mode_restored(self) -> None:
        td, _, fixture, baseline = self._make_fixture()
        try:
            script = fixture / "scripts" / "tool.py"
            script.parent.mkdir(parents=True)
            script.write_text("#!/usr/bin/env python3\nprint('base')\n", encoding="utf-8")
            script.chmod(0o755)
            bcopy = baseline / "tool.py"
            shutil.copy2(script, bcopy)

            script.write_text("#!/usr/bin/env python3\nprint('edited')\n", encoding="utf-8")
            script.chmod(0o644)
            manifest = [
                {
                    "path": "scripts/tool.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o755",
                    "baseline_symlink_target": None,
                    "baseline_sha256": self._sha(bcopy),
                    "current_type": "file",
                    "current_sha256": self._sha(script),
                    "implementation_block": "B1",
                    "rollback_source": str(bcopy),
                }
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_COMPLETE, (res.conflicts, res.errors))
            self.assertEqual(script.lstat().st_mode & 0o777, 0o755)
            self.assertEqual(script.read_text(encoding="utf-8"), "#!/usr/bin/env python3\nprint('base')\n")
        finally:
            td.cleanup()

    def test_f09ar2_rb_10_path_type_mismatch_blocks_rollback(self) -> None:
        td, root, fixture, baseline = self._make_fixture()
        try:
            ext = root / "outside_victim.txt"
            ext.write_text("DO_NOT_OVERWRITE", encoding="utf-8")
            orig = fixture / "scripts" / "target.py"
            orig.parent.mkdir(parents=True)
            orig.write_text("# baseline\n", encoding="utf-8")
            bcopy = baseline / "target.py"
            shutil.copy2(orig, bcopy)

            # Replace regular file with a symlink pointing outside fixture
            orig.unlink()
            orig.symlink_to(ext)

            manifest = [
                {
                    "path": "scripts/target.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_symlink_target": None,
                    "baseline_sha256": self._sha(bcopy),
                    "current_type": "file",
                    "current_sha256": self._sha(bcopy),
                    "implementation_block": "B1",
                    "rollback_source": str(bcopy),
                }
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.conflicts)
            self.assertTrue(orig.is_symlink())
            self.assertEqual(ext.read_text(encoding="utf-8"), "DO_NOT_OVERWRITE")
        finally:
            td.cleanup()

    def test_f09ar2_rb_11_partial_rollback_dependency_violation_and_not_complete_status(self) -> None:
        td, _, fixture, baseline = self._make_fixture()
        try:
            f1 = fixture / "block1.py"
            f2 = fixture / "block2.py"
            f1.write_text("# b1 base\n", encoding="utf-8")
            f2.write_text("# b2 base\n", encoding="utf-8")
            b1 = baseline / "block1.py"
            b2 = baseline / "block2.py"
            shutil.copy2(f1, b1)
            shutil.copy2(f2, b2)

            f1.write_text("# b1 edited\n", encoding="utf-8")
            f2.write_text("# b2 edited\n", encoding="utf-8")
            manifest = [
                {
                    "path": "block1.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_symlink_target": None,
                    "baseline_sha256": self._sha(b1),
                    "current_type": "file",
                    "current_sha256": self._sha(f1),
                    "implementation_block": "B1",
                    "rollback_source": str(b1),
                },
                {
                    "path": "block2.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_symlink_target": None,
                    "baseline_sha256": self._sha(b2),
                    "current_type": "file",
                    "current_sha256": self._sha(f2),
                    "implementation_block": "B2",
                    "rollback_source": str(b2),
                },
            ]
            # B2 depends on B1
            deps = {"B2": ["B1"]}

            # Reverting B1 while retaining B2 violates dependency -> BLOCKED, nothing modified
            res_bad = f09ar_rollback.execute_fixture_rollback(
                fixture, manifest, revert_blocks=["B1"], block_dependencies=deps
            )
            self.assertEqual(res_bad.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res_bad.errors)
            self.assertEqual(f1.read_text(encoding="utf-8"), "# b1 edited\n")
            self.assertEqual(f2.read_text(encoding="utf-8"), "# b2 edited\n")

            # Reverting B2 while retaining B1 is coherent -> status MUST be NOT COMPLETE (never COMPLETE)
            res_partial = f09ar_rollback.execute_fixture_rollback(
                fixture, manifest, revert_blocks=["B2"], block_dependencies=deps
            )
            self.assertEqual(res_partial.status, f09ar_rollback.STATUS_NOT_COMPLETE)
            self.assertNotEqual(res_partial.status, f09ar_rollback.STATUS_COMPLETE)
            self.assertTrue(res_partial.is_partial)
            self.assertEqual(f1.read_text(encoding="utf-8"), "# b1 edited\n")
            self.assertEqual(f2.read_text(encoding="utf-8"), "# b2 base\n")
        finally:
            td.cleanup()

    def test_f09ar2_rb_12_successful_rollback_reproduces_exact_fixture_snapshot(self) -> None:
        td, root, fixture, baseline = self._make_fixture()
        try:
            ext_ref = root / "external_keep.txt"
            ext_ref.write_text("KEEP_EXT", encoding="utf-8")
            (fixture / "scripts").mkdir()
            (fixture / "db").mkdir()
            (fixture / "db" / "protected.k2d").write_text("DB_UNTOUCHED", encoding="utf-8")
            f_exec = fixture / "scripts" / "run.py"
            f_exec.write_text("# base run\n", encoding="utf-8")
            f_exec.chmod(0o755)
            f_sym = fixture / "ref.link"
            f_sym.symlink_to(str(ext_ref))

            snap_before = f09ar_rollback.snapshot_fixture(fixture)
            b_exec = baseline / "run.py"
            shutil.copy2(f_exec, b_exec)

            # Iteration mutations: edit+chmod file, repoint symlink, create new file
            f_exec.write_text("# mutated run\n", encoding="utf-8")
            f_exec.chmod(0o644)
            f_sym.unlink()
            f_sym.symlink_to("other_target")
            f_new = fixture / "scripts" / "created_tmp.py"
            f_new.write_text("# created\n", encoding="utf-8")

            manifest = [
                {
                    "path": "scripts/run.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o755",
                    "baseline_symlink_target": None,
                    "baseline_sha256": self._sha(b_exec),
                    "current_type": "file",
                    "current_sha256": self._sha(f_exec),
                    "implementation_block": "B1",
                    "rollback_source": str(b_exec),
                },
                {
                    "path": "ref.link",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "symlink",
                    "baseline_mode": None,
                    "baseline_symlink_target": str(ext_ref),
                    "baseline_sha256": None,
                    "current_type": "symlink",
                    "current_symlink_target": "other_target",
                    "current_sha256": None,
                    "implementation_block": "B1",
                    "rollback_source": None,
                },
                {
                    "path": "scripts/created_tmp.py",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "baseline_type": None,
                    "baseline_mode": None,
                    "baseline_symlink_target": None,
                    "baseline_sha256": None,
                    "current_type": "file",
                    "current_sha256": self._sha(f_new),
                    "implementation_block": "B2",
                    "rollback_source": None,
                },
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_COMPLETE, (res.conflicts, res.errors))
            snap_after = f09ar_rollback.snapshot_fixture(fixture)
            self.assertEqual(snap_before, snap_after)
            self.assertEqual(ext_ref.read_text(encoding="utf-8"), "KEEP_EXT")
        finally:
            td.cleanup()


class TestF09AR3DynamicBindingTaint(unittest.TestCase):
    """F09AR3-PAR-01..15: Per-clause assignment tracking, explicit KNOWN/TAINTED/UNKNOWN binding states, and array mutation taint."""

    def _run_parity_cli(self, mutated_script: str) -> subprocess.CompletedProcess[str]:
        with tempfile.TemporaryDirectory(prefix="f09ar3_par_") as td:
            td_path = Path(td)
            p_script = td_path / "mutated_pipeline.sh"
            p_script.write_text(mutated_script, encoding="utf-8")
            before_files = sorted(str(p.relative_to(td_path)) for p in td_path.rglob("*"))
            proc = _run_repo_python_subprocess(
                str(EXECUTION_PLAN_SCRIPT),
                "validate-registry",
                "--input",
                "/dev/null",
                "--pipeline-script",
                str(p_script),
                cwd=td_path,
            )
            after_files = sorted(str(p.relative_to(td_path)) for p in td_path.rglob("*"))
            self.assertEqual(before_files, after_files, "Parity validation must perform zero filesystem writes")
            return proc

    def _inject_in_step_02(self, snippet: str) -> str:
        base_script = SCRIPT_PATH.read_text(encoding="utf-8")
        anchor = '\n    mark_done "02_megahit"\n}'
        self.assertIn(anchor, base_script)
        mutated = base_script.replace(anchor, f"\n{snippet}{anchor}", 1)
        self.assertNotEqual(mutated, base_script)
        return mutated

    def _assert_tainted_exit_3(
        self,
        label: str,
        snippet: str,
        expected_var_or_array: str,
        expected_construct_substr: str,
    ) -> None:
        proc = self._run_parity_cli(self._inject_in_step_02(snippet))
        self.assertEqual(
            proc.returncode,
            3,
            f"{label}: expected exit 3, got {proc.returncode}\nSTDERR:\n{proc.stderr}",
        )
        self.assertEqual(proc.stdout, "", f"{label}: stdout must be empty on parity failure")
        self.assertTrue(proc.stderr.strip(), f"{label}: stderr diagnostic must be non-empty")
        self.assertLessEqual(len(proc.stderr), 700, f"{label}: stderr diagnostic must be bounded")
        self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
        self.assertIn("02_megahit", proc.stderr)
        self.assertIn(expected_var_or_array, proc.stderr)
        self.assertIn(expected_construct_substr, proc.stderr)

    def _assert_valid_exit_0(self, label: str, snippet: str) -> None:
        proc = self._run_parity_cli(self._inject_in_step_02(snippet))
        self.assertEqual(
            proc.returncode,
            0,
            f"{label}: expected exit 0, got {proc.returncode}\nSTDERR:\n{proc.stderr}",
        )
        self.assertEqual(proc.stdout, "")

    def test_f09ar3_par_01_dynamic_dollar_i_index(self) -> None:
        self.assertEqual(execution_plan.BINDING_STATE_KNOWN, "KNOWN")
        self.assertEqual(execution_plan.BINDING_STATE_TAINTED, "TAINTED")
        self.assertEqual(execution_plan.BINDING_STATE_UNKNOWN, "UNKNOWN")
        self._assert_tainted_exit_3(
            "F09AR3-PAR-01",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    targets[$i]="${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    touch "${targets[0]}"',
            "targets",
            "targets[$i]=",
        )

    def test_f09ar3_par_02_dynamic_braced_idx_index(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-02",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    targets[${idx}]="${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    touch "${targets[0]}"',
            "targets",
            "targets[${idx}]=",
        )

    def test_f09ar3_par_03_symbolic_i_index_and_arith(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-03",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    targets[i]="${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    touch "${targets[0]}"',
            "targets",
            "targets[i]=",
        )
        self._assert_tainted_exit_3(
            "F09AR3-PAR-03-arith",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    targets[$((i+1))]="${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    touch "${targets[0]}"',
            "targets",
            "targets[$((i+1))]=",
        )
        self._assert_tainted_exit_3(
            "F09AR3-PAR-03-idx-append",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    targets[0]+="_unexpected"\n'
            '    touch "${targets[0]}"',
            "targets",
            "targets[0]+=",
        )

    def test_f09ar3_par_04_read_a(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-04",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    read -r -a targets <<< "${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    touch "${targets[0]}"',
            "targets",
            "read -a targets",
        )
        self._assert_tainted_exit_3(
            "F09AR3-PAR-04-plain",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    read -a targets <<< "${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    touch "${targets[0]}"',
            "targets",
            "read -a targets",
        )

    def test_f09ar3_par_05_mapfile(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-05",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    mapfile -t targets <<< "${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    touch "${targets[0]}"',
            "targets",
            "mapfile targets",
        )

    def test_f09ar3_par_06_readarray(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-06",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    readarray -t targets <<< "${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    touch "${targets[0]}"',
            "targets",
            "readarray targets",
        )

    def test_f09ar3_par_07_unset_array_element(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-07-elem0",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    unset \'targets[0]\'\n'
            '    touch "${targets[0]}"',
            "targets",
            "unset targets[0]",
        )
        self._assert_tainted_exit_3(
            "F09AR3-PAR-07-dyn-elem",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    unset "targets[$i]"\n'
            '    touch "${targets[0]}"',
            "targets",
            "unset targets[$i]",
        )
        self._assert_tainted_exit_3(
            "F09AR3-PAR-07-whole-array",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    unset targets\n'
            '    touch "${targets[0]}"',
            "targets",
            "unset targets",
        )

    def test_f09ar3_par_08_loop_append(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-08",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    for x in unexpected.txt; do targets+=("${ASSEMBLY_DIR}/${x}"); done\n'
            '    touch "${targets[0]}"',
            "targets",
            "targets+=(...)",
        )
        self._assert_tainted_exit_3(
            "F09AR3-PAR-08-unresolved-append",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    targets+=("${UNRESOLVED_EXTRA}")\n'
            '    touch "${targets[0]}"',
            "targets",
            "targets+=(...)",
        )

    def test_f09ar3_par_09_if_then_reassignment(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-09",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    if true; then targets=("${ASSEMBLY_DIR}/unexpected.txt"); fi\n'
            '    touch "${targets[0]}"',
            "targets",
            "if/else conditional branch",
        )

    def test_f09ar3_par_10_and_reassignment(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-10",
            '    local target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
            '    [[ -n "${ASSEMBLY_DIR}" ]] && target="${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    touch "${target}"',
            "target",
            "'&&' conditional clause",
        )

    def test_f09ar3_par_11_or_reassignment(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-11",
            '    local target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
            '    false || target="${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    touch "${target}"',
            "target",
            "'||' conditional clause",
        )

    def test_f09ar3_par_12_divergent_branches(self) -> None:
        self._assert_tainted_exit_3(
            "F09AR3-PAR-12",
            '    if [[ -n "${ASSEMBLY_DIR}" ]]; then\n'
            '        target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
            '    else\n'
            '        target="${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    fi\n'
            '    touch "${target}"',
            "target",
            "if/else conditional branch",
        )

    def test_f09ar3_par_13_safe_array_reassignment_clears_taint(self) -> None:
        self._assert_valid_exit_0(
            "F09AR3-PAR-13-const-idx",
            '    targets=("${ASSEMBLY_DIR}/unexpected.txt")\n'
            '    targets[0]="${ASSEMBLY_DIR}/final.contigs.fa"\n'
            '    touch "${targets[0]}"',
        )
        self._assert_valid_exit_0(
            "F09AR3-PAR-13-clear-taint",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    targets[$i]="${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    targets=(\n'
            '      "${ASSEMBLY_DIR}/final.contigs.fa"\n'
            '    )\n'
            '    touch "${targets[0]}"',
        )
        self._assert_tainted_exit_3(
            "F09AR3-PAR-13b-incomplete-clear",
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
            '    targets[$i]="${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    targets=("${ASSEMBLY_DIR}/final.contigs.fa" "${UNRESOLVED_ELEM}")\n'
            '    touch "${targets[0]}"',
            "targets",
            "unresolved element in complete array assignment",
        )

    def test_f09ar3_par_14_safe_scalar_reassignment_clears_taint(self) -> None:
        self._assert_valid_exit_0(
            "F09AR3-PAR-14",
            '    local target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
            '    [[ -n "${ASSEMBLY_DIR}" ]] && target="${ASSEMBLY_DIR}/unexpected.txt"\n'
            '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
            '    touch "${target}"',
        )

    def test_f09ar3_par_15_identical_safe_branches_pass(self) -> None:
        self._assert_valid_exit_0(
            "F09AR3-PAR-15-if-else",
            '    if [[ -n "${ASSEMBLY_DIR}" ]]; then\n'
            '        target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
            '    else\n'
            '        target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
            '    fi\n'
            '    touch "${target}"',
        )


class TestF09AR3DirectoryRollbackPreflight(unittest.TestCase):
    """F09AR3-RB-01..12: Two-phase directory rollback preflight, global zero-write on conflict, and controlled Phase 2 errors."""

    @staticmethod
    def _sha(p: Path) -> str:
        return hashlib.sha256(p.read_bytes()).hexdigest()

    def _make_fixture(self) -> tuple[tempfile.TemporaryDirectory[str], Path, Path, Path]:
        td = tempfile.TemporaryDirectory(prefix="f09ar3_rb_")
        root = Path(td.name)
        fixture = root / "fixture_repo"
        baseline = root / "baseline_copies"
        fixture.mkdir()
        baseline.mkdir()
        return td, root, fixture, baseline

    def test_f09ar3_rb_01_unchanged_preexisting_directory(self) -> None:
        td, _, fixture, baseline = self._make_fixture()
        try:
            d = fixture / "pkg_dir"
            d.mkdir(mode=0o755)
            f = d / "mod.py"
            f.write_text("# base\n", encoding="utf-8")
            snap_before = f09ar_rollback.snapshot_fixture(fixture)
            b_f = baseline / "mod.py"
            shutil.copy2(f, b_f)

            d.chmod(0o700)
            manifest = [
                {
                    "path": "pkg_dir",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "directory",
                    "baseline_mode": "0o755",
                    "current_type": "directory",
                    "implementation_block": "B1",
                },
                {
                    "path": "pkg_dir/mod.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": oct(f.lstat().st_mode & 0o777),
                    "baseline_sha256": self._sha(b_f),
                    "current_type": "file",
                    "current_sha256": self._sha(f),
                    "rollback_source": str(b_f),
                    "implementation_block": "B1",
                },
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_COMPLETE, (res.conflicts, res.errors))
            self.assertEqual(res.conflicts, [])
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar3_rb_02_empty_created_directory(self) -> None:
        td, _, fixture, _ = self._make_fixture()
        try:
            (fixture / "keep.txt").write_text("base", encoding="utf-8")
            snap_before = f09ar_rollback.snapshot_fixture(fixture)

            cdir = fixture / "iter_empty_dir"
            cdir.mkdir()
            manifest = [
                {
                    "path": "iter_empty_dir",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B1",
                }
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_COMPLETE, (res.conflicts, res.errors))
            self.assertFalse(cdir.exists())
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar3_rb_03_created_directory_with_registered_removable_members(self) -> None:
        td, _, fixture, _ = self._make_fixture()
        try:
            (fixture / "keep.txt").write_text("base", encoding="utf-8")
            snap_before = f09ar_rollback.snapshot_fixture(fixture)

            cdir = fixture / "iter_dir"
            sub = cdir / "nested"
            sub.mkdir(parents=True)
            f1 = cdir / "a.txt"
            f2 = sub / "b.txt"
            f1.write_text("a", encoding="utf-8")
            f2.write_text("b", encoding="utf-8")

            manifest = [
                {
                    "path": "iter_dir",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B1",
                },
                {
                    "path": "iter_dir/a.txt",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "file",
                    "current_sha256": self._sha(f1),
                    "implementation_block": "B1",
                },
                {
                    "path": "iter_dir/nested",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B1",
                },
                {
                    "path": "iter_dir/nested/b.txt",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "file",
                    "current_sha256": self._sha(f2),
                    "implementation_block": "B1",
                },
            ]
            with mock.patch("shutil.rmtree", side_effect=AssertionError("rmtree is forbidden")):
                res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_COMPLETE, (res.conflicts, res.errors))
            self.assertFalse(cdir.exists())
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar3_rb_04_created_directory_with_unlisted_member_blocked_zero_writes(self) -> None:
        td, _, fixture, baseline = self._make_fixture()
        try:
            tracked = fixture / "tracked.txt"
            tracked.write_text("baseline", encoding="utf-8")
            b_tracked = baseline / "tracked.txt"
            shutil.copy2(tracked, b_tracked)
            tracked.write_text("iteration_modified", encoding="utf-8")

            cdir = fixture / "created_dir"
            cdir.mkdir()
            unlisted = cdir / "unlisted.txt"
            unlisted.write_text("concurrent_unlisted", encoding="utf-8")

            snap_before = f09ar_rollback.snapshot_fixture(fixture)
            manifest = [
                {
                    "path": "tracked.txt",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_sha256": self._sha(b_tracked),
                    "current_type": "file",
                    "current_sha256": self._sha(tracked),
                    "rollback_source": str(b_tracked),
                    "implementation_block": "B1",
                },
                {
                    "path": "created_dir",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B1",
                },
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.conflicts)
            self.assertEqual(tracked.read_text(encoding="utf-8"), "iteration_modified")
            self.assertEqual(unlisted.read_text(encoding="utf-8"), "concurrent_unlisted")
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar3_rb_05_preexisting_directory_with_concurrent_member_blocked(self) -> None:
        td, _, fixture, baseline = self._make_fixture()
        try:
            pdir = fixture / "pre_dir"
            pdir.mkdir(mode=0o755)
            f1 = pdir / "known.txt"
            f1.write_text("base", encoding="utf-8")
            b_f1 = baseline / "known.txt"
            shutil.copy2(f1, b_f1)
            f1.write_text("iter", encoding="utf-8")

            concurrent = pdir / "concurrent_new.txt"
            concurrent.write_text("concurrent", encoding="utf-8")
            snap_before = f09ar_rollback.snapshot_fixture(fixture)

            manifest = [
                {
                    "path": "pre_dir",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "directory",
                    "baseline_mode": "0o755",
                    "current_type": "directory",
                    "implementation_block": "B1",
                },
                {
                    "path": "pre_dir/known.txt",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_sha256": self._sha(b_f1),
                    "current_type": "file",
                    "current_sha256": self._sha(f1),
                    "rollback_source": str(b_f1),
                    "implementation_block": "B1",
                },
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.conflicts)
            self.assertEqual(f1.read_text(encoding="utf-8"), "iter")
            self.assertEqual(concurrent.read_text(encoding="utf-8"), "concurrent")
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar3_rb_06_directory_converted_into_symlink_blocked(self) -> None:
        td, root, fixture, _ = self._make_fixture()
        try:
            ext_dir = root / "outside_dir"
            ext_dir.mkdir()
            (ext_dir / "keep.txt").write_text("OUTSIDE", encoding="utf-8")

            d_sym = fixture / "converted_dir"
            d_sym.symlink_to(ext_dir)
            snap_before = f09ar_rollback.snapshot_fixture(fixture)

            manifest = [
                {
                    "path": "converted_dir",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "directory",
                    "baseline_mode": "0o755",
                    "current_type": "directory",
                    "implementation_block": "B1",
                }
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.conflicts)
            self.assertTrue(d_sym.is_symlink())
            self.assertEqual((ext_dir / "keep.txt").read_text(encoding="utf-8"), "OUTSIDE")
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar3_rb_07_registered_descendant_with_changed_hash_blocked(self) -> None:
        td, _, fixture, _ = self._make_fixture()
        try:
            cdir = fixture / "created_dir"
            cdir.mkdir()
            f_child = cdir / "child.txt"
            f_child.write_text("recorded_content", encoding="utf-8")
            recorded_sha = self._sha(f_child)
            # Mutate descendant after manifest recording
            f_child.write_text("concurrent_edit_after_manifest", encoding="utf-8")
            snap_before = f09ar_rollback.snapshot_fixture(fixture)

            manifest = [
                {
                    "path": "created_dir",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B1",
                },
                {
                    "path": "created_dir/child.txt",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "file",
                    "current_sha256": recorded_sha,
                    "implementation_block": "B1",
                },
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.conflicts)
            self.assertEqual(f_child.read_text(encoding="utf-8"), "concurrent_edit_after_manifest")
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar3_rb_08_descendant_absent_from_manifest_blocked(self) -> None:
        td, _, fixture, _ = self._make_fixture()
        try:
            cdir = fixture / "created_dir"
            sub = cdir / "sub"
            sub.mkdir(parents=True)
            f_reg = cdir / "registered.txt"
            f_reg.write_text("reg", encoding="utf-8")
            f_unreg = sub / "absent_from_manifest.txt"
            f_unreg.write_text("unreg", encoding="utf-8")
            snap_before = f09ar_rollback.snapshot_fixture(fixture)

            manifest = [
                {
                    "path": "created_dir",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B1",
                },
                {
                    "path": "created_dir/registered.txt",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "file",
                    "current_sha256": self._sha(f_reg),
                    "implementation_block": "B1",
                },
                {
                    "path": "created_dir/sub",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B1",
                },
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.conflicts)
            self.assertTrue(f_reg.is_file())
            self.assertTrue(f_unreg.is_file())
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar3_rb_09_late_conflict_leaves_earlier_files_unchanged(self) -> None:
        td, _, fixture, baseline = self._make_fixture()
        try:
            f1 = fixture / "01_first.txt"
            f2 = fixture / "02_second.txt"
            f1.write_text("base1", encoding="utf-8")
            f2.write_text("base2", encoding="utf-8")
            b1 = baseline / "01_first.txt"
            b2 = baseline / "02_second.txt"
            shutil.copy2(f1, b1)
            shutil.copy2(f2, b2)

            f1.write_text("iter1", encoding="utf-8")
            f2.write_text("iter2", encoding="utf-8")
            late_dir = fixture / "99_late_created_dir"
            late_dir.mkdir()
            (late_dir / "surprise.txt").write_text("surprise", encoding="utf-8")
            snap_before = f09ar_rollback.snapshot_fixture(fixture)

            manifest = [
                {
                    "path": "01_first.txt",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_sha256": self._sha(b1),
                    "current_type": "file",
                    "current_sha256": self._sha(f1),
                    "rollback_source": str(b1),
                    "implementation_block": "B1",
                },
                {
                    "path": "02_second.txt",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_sha256": self._sha(b2),
                    "current_type": "file",
                    "current_sha256": self._sha(f2),
                    "rollback_source": str(b2),
                    "implementation_block": "B1",
                },
                {
                    "path": "99_late_created_dir",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B1",
                },
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.conflicts)
            self.assertEqual(f1.read_text(encoding="utf-8"), "iter1")
            self.assertEqual(f2.read_text(encoding="utf-8"), "iter2")
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar3_rb_10_valid_rollback_reproduces_exact_snapshot(self) -> None:
        td, root, fixture, baseline = self._make_fixture()
        try:
            ext = root / "ext_target.txt"
            ext.write_text("EXTERNAL_UNCHANGED", encoding="utf-8")
            pdir = fixture / "scripts"
            pdir.mkdir(mode=0o755)
            f_main = pdir / "main.py"
            f_main.write_text("# baseline main\n", encoding="utf-8")
            f_main.chmod(0o755)
            sym = fixture / "active.link"
            sym.symlink_to(str(ext))

            snap_before = f09ar_rollback.snapshot_fixture(fixture)
            b_main = baseline / "main.py"
            shutil.copy2(f_main, b_main)

            # Mutate pre-existing dir mode, file content+mode, symlink, and add created dir+file
            pdir.chmod(0o700)
            f_main.write_text("# mutated main\n", encoding="utf-8")
            f_main.chmod(0o644)
            sym.unlink()
            sym.symlink_to("repointed")
            cdir = fixture / "new_pkg"
            cdir.mkdir()
            cfile = cdir / "helper.py"
            cfile.write_text("# new helper\n", encoding="utf-8")

            manifest = [
                {
                    "path": "scripts",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "directory",
                    "baseline_mode": "0o755",
                    "current_type": "directory",
                    "implementation_block": "B1",
                },
                {
                    "path": "scripts/main.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o755",
                    "baseline_sha256": self._sha(b_main),
                    "current_type": "file",
                    "current_sha256": self._sha(f_main),
                    "rollback_source": str(b_main),
                    "implementation_block": "B1",
                },
                {
                    "path": "active.link",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "symlink",
                    "baseline_symlink_target": str(ext),
                    "current_type": "symlink",
                    "current_symlink_target": "repointed",
                    "implementation_block": "B1",
                },
                {
                    "path": "new_pkg",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B2",
                },
                {
                    "path": "new_pkg/helper.py",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "file",
                    "current_sha256": self._sha(cfile),
                    "implementation_block": "B2",
                },
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_COMPLETE, (res.conflicts, res.errors))
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
            self.assertEqual(ext.read_text(encoding="utf-8"), "EXTERNAL_UNCHANGED")
        finally:
            td.cleanup()

    def test_f09ar3_rb_11_unexpected_phase2_error_is_controlled(self) -> None:
        td, _, fixture, _ = self._make_fixture()
        try:
            cdir = fixture / "iter_dir"
            cdir.mkdir()
            manifest = [
                {
                    "path": "iter_dir",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B1",
                }
            ]
            with mock.patch("os.rmdir", side_effect=OSError(5, "Simulated Phase 2 I/O failure")):
                res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_FAILED)
            self.assertNotEqual(res.status, f09ar_rollback.STATUS_COMPLETE)
            self.assertFalse(res.is_partial)
            self.assertEqual(res.operations_applied, [])
            self.assertEqual(res.failed_operation, "rmdir")
            self.assertEqual(res.failed_path, "iter_dir")
            self.assertEqual(res.exception_class, "OSError")
            self.assertTrue(res.bounded_message)
            self.assertTrue(res.errors)
            self.assertIn("Phase 2", res.errors[0])
        finally:
            td.cleanup()

    def test_f09ar3_rb_12_ancestor_symlink_remains_blocked(self) -> None:
        td, root, fixture, baseline = self._make_fixture()
        try:
            ext_dir = root / "external_escape"
            ext_dir.mkdir()
            victim = ext_dir / "file.py"
            victim.write_text("DO_NOT_TOUCH", encoding="utf-8")
            b_file = baseline / "file.py"
            b_file.write_text("OVERWRITE_ATTEMPT", encoding="utf-8")

            (fixture / "scripts").symlink_to(ext_dir)
            snap_before = f09ar_rollback.snapshot_fixture(fixture)

            manifest = [
                {
                    "path": "scripts/file.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_sha256": self._sha(b_file),
                    "current_type": "file",
                    "current_sha256": self._sha(victim),
                    "rollback_source": str(b_file),
                    "implementation_block": "B1",
                }
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertTrue(res.errors)
            self.assertEqual(victim.read_text(encoding="utf-8"), "DO_NOT_TOUCH")
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()


class TestF09AR4LoopZeroIteration(unittest.TestCase):
    """F09AR4-LOOP: Preserve zero-iteration paths for for/while/until loops."""

    def _run_parity_cli(self, mutated_script: str) -> subprocess.CompletedProcess[str]:
        with tempfile.TemporaryDirectory(prefix="f09ar4_loop_") as td:
            td_path = Path(td)
            p_script = td_path / "mutated_pipeline.sh"
            p_script.write_text(mutated_script, encoding="utf-8")
            before_files = sorted(str(p.relative_to(td_path)) for p in td_path.rglob("*"))
            proc = _run_repo_python_subprocess(
                str(EXECUTION_PLAN_SCRIPT),
                "validate-registry",
                "--input",
                "/dev/null",
                "--pipeline-script",
                str(p_script),
                cwd=td_path,
            )
            after_files = sorted(str(p.relative_to(td_path)) for p in td_path.rglob("*"))
            self.assertEqual(before_files, after_files, "Parity validation must perform zero filesystem writes")
            return proc

    def _inject_in_step_02(self, snippet: str) -> str:
        base_script = SCRIPT_PATH.read_text(encoding="utf-8")
        anchor = '\n    mark_done "02_megahit"\n}'
        self.assertIn(anchor, base_script)
        mutated = base_script.replace(anchor, f"\n{snippet}{anchor}", 1)
        self.assertNotEqual(mutated, base_script)
        return mutated

    def _assert_exit_3(self, label: str, snippet: str, expected_substr: str = "target") -> None:
        proc = self._run_parity_cli(self._inject_in_step_02(snippet))
        self.assertEqual(
            proc.returncode,
            3,
            f"{label}: expected exit 3, got {proc.returncode}\nSTDERR:\n{proc.stderr}",
        )
        self.assertEqual(proc.stdout, "", f"{label}: stdout must be empty on parity failure")
        self.assertTrue(proc.stderr.strip(), f"{label}: stderr diagnostic must be non-empty")
        self.assertLessEqual(len(proc.stderr), 700, f"{label}: stderr diagnostic must be bounded")
        self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
        self.assertIn("02_megahit", proc.stderr)
        self.assertIn(expected_substr, proc.stderr)

    def _assert_exit_0(self, label: str, snippet: str) -> None:
        proc = self._run_parity_cli(self._inject_in_step_02(snippet))
        self.assertEqual(
            proc.returncode,
            0,
            f"{label}: expected exit 0, got {proc.returncode}\nSTDERR:\n{proc.stderr}",
        )
        self.assertEqual(proc.stdout, "")
        self.assertEqual(proc.stderr, "")

    def test_f09ar4_loop_01_while_until_empty_for_preserve_pre_loop_unregistered_value(self) -> None:
        with self.subTest(scenario="F09AR4-LOOP-01-while-false-inline"):
            self._assert_exit_3(
                "F09AR4-LOOP-01-while-false-inline",
                '    target="/unregistered/path"\n'
                '    while false; do target="${ASSEMBLY_DIR}/final.contigs.fa"; done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-01-while-false-multiline"):
            self._assert_exit_3(
                "F09AR4-LOOP-01-while-false-multiline",
                '    target="/unregistered/path"\n'
                '    while false\n'
                '    do\n'
                '        target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-01-until-true"):
            self._assert_exit_3(
                "F09AR4-LOOP-01-until-true",
                '    target="/unregistered/path"\n'
                '    until true; do target="${ASSEMBLY_DIR}/final.contigs.fa"; done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-01-empty-for-in"):
            self._assert_exit_3(
                "F09AR4-LOOP-01-empty-for-in",
                '    target="/unregistered/path"\n'
                '    for item in; do target="${ASSEMBLY_DIR}/final.contigs.fa"; done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-01-empty-array-for"):
            self._assert_exit_3(
                "F09AR4-LOOP-01-empty-array-for",
                '    local -a empty_items=()\n'
                '    target="/unregistered/path"\n'
                '    for item in "${empty_items[@]}"; do target="${ASSEMBLY_DIR}/final.contigs.fa"; done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-01-c-style-for"):
            self._assert_exit_3(
                "F09AR4-LOOP-01-c-style-for",
                '    target="/unregistered/path"\n'
                '    for (( i=0; i<0; i++ )); do target="${ASSEMBLY_DIR}/final.contigs.fa"; done\n'
                '    echo x > "${target}"',
            )

    def test_f09ar4_loop_02_differing_or_unresolved_body_taints_safe_pre_loop_value(self) -> None:
        with self.subTest(scenario="F09AR4-LOOP-02-safe-before-unsafe-in-body"):
            self._assert_exit_3(
                "F09AR4-LOOP-02-safe-before-unsafe-in-body",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    while false; do target="/unregistered/path"; done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-02-unresolved-in-body"):
            self._assert_exit_3(
                "F09AR4-LOOP-02-unresolved-in-body",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    for item in a; do target="${UNRESOLVED_LOOP_PATH}"; done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-02-defined-only-in-loop"):
            self._assert_exit_3(
                "F09AR4-LOOP-02-defined-only-in-loop",
                '    while false; do loop_only_target="${ASSEMBLY_DIR}/final.contigs.fa"; done\n'
                '    echo x > "${loop_only_target}"',
                expected_substr="loop_only_target",
            )

    def test_f09ar4_loop_03_identical_registered_pre_loop_and_body_values_pass(self) -> None:
        with self.subTest(scenario="F09AR4-LOOP-03-while-same-registered"):
            self._assert_exit_0(
                "F09AR4-LOOP-03-while-same-registered",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    while false; do target="${ASSEMBLY_DIR}/final.contigs.fa"; done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-03-until-same-registered"):
            self._assert_exit_0(
                "F09AR4-LOOP-03-until-same-registered",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    until true; do target="${ASSEMBLY_DIR}/final.contigs.fa"; done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-03-for-same-registered"):
            self._assert_exit_0(
                "F09AR4-LOOP-03-for-same-registered",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    for item in a b; do target="${ASSEMBLY_DIR}/final.contigs.fa"; done\n'
                '    echo x > "${target}"',
            )

    def test_f09ar4_loop_04_nested_loops_and_array_mutations(self) -> None:
        with self.subTest(scenario="F09AR4-LOOP-04-nested-loops-unsafe-pre"):
            self._assert_exit_3(
                "F09AR4-LOOP-04-nested-loops-unsafe-pre",
                '    target="/unregistered/path"\n'
                '    for outer in a; do\n'
                '        while false; do\n'
                '            until true; do\n'
                '                target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '            done\n'
                '        done\n'
                '    done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-04-nested-loops-inner-mutation-taints"):
            self._assert_exit_3(
                "F09AR4-LOOP-04-nested-loops-inner-mutation-taints",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    for outer in a; do\n'
                '        while false; do\n'
                '            target="/unregistered/path"\n'
                '        done\n'
                '    done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-04-nested-loops-identical-registered-pass"):
            self._assert_exit_0(
                "F09AR4-LOOP-04-nested-loops-identical-registered-pass",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    for outer in a; do\n'
                '        while false; do\n'
                '            target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '        done\n'
                '    done\n'
                '    echo x > "${target}"',
            )
        with self.subTest(scenario="F09AR4-LOOP-04-array-unsafe-pre-safe-loop-reassignment"):
            self._assert_exit_3(
                "F09AR4-LOOP-04-array-unsafe-pre-safe-loop-reassignment",
                '    targets=("/unregistered/path")\n'
                '    while false; do targets=("${ASSEMBLY_DIR}/final.contigs.fa"); done\n'
                '    echo x > "${targets[0]}"',
                expected_substr="targets",
            )
        with self.subTest(scenario="F09AR4-LOOP-04-array-safe-pre-loop-index-mutation"):
            self._assert_exit_3(
                "F09AR4-LOOP-04-array-safe-pre-loop-index-mutation",
                '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
                '    until true; do targets[0]="/unregistered/path"; done\n'
                '    echo x > "${targets[0]}"',
                expected_substr="targets",
            )
        with self.subTest(scenario="F09AR4-LOOP-04-array-identical-registered-pass"):
            self._assert_exit_0(
                "F09AR4-LOOP-04-array-identical-registered-pass",
                '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
                '    while false; do targets=("${ASSEMBLY_DIR}/final.contigs.fa"); done\n'
                '    echo x > "${targets[0]}"',
            )


class TestF09AR4ShellScopes(unittest.TestCase):
    """F09AR4-SCOPE: Subshell (...) isolation, brace group { ...; } preservation, and fail-closed pipelines."""

    def _run_parity_cli(self, mutated_script: str) -> subprocess.CompletedProcess[str]:
        with tempfile.TemporaryDirectory(prefix="f09ar4_scope_") as td:
            td_path = Path(td)
            p_script = td_path / "mutated_pipeline.sh"
            p_script.write_text(mutated_script, encoding="utf-8")
            before_files = sorted(str(p.relative_to(td_path)) for p in td_path.rglob("*"))
            proc = _run_repo_python_subprocess(
                str(EXECUTION_PLAN_SCRIPT),
                "validate-registry",
                "--input",
                "/dev/null",
                "--pipeline-script",
                str(p_script),
                cwd=td_path,
            )
            after_files = sorted(str(p.relative_to(td_path)) for p in td_path.rglob("*"))
            self.assertEqual(before_files, after_files, "Parity validation must perform zero filesystem writes")
            return proc

    def _inject_in_step_02(self, snippet: str) -> str:
        base_script = SCRIPT_PATH.read_text(encoding="utf-8")
        anchor = '\n    mark_done "02_megahit"\n}'
        self.assertIn(anchor, base_script)
        mutated = base_script.replace(anchor, f"\n{snippet}{anchor}", 1)
        self.assertNotEqual(mutated, base_script)
        return mutated

    def _assert_exit_3(self, label: str, snippet: str, expected_substr: str = "02_megahit") -> None:
        proc = self._run_parity_cli(self._inject_in_step_02(snippet))
        self.assertEqual(
            proc.returncode,
            3,
            f"{label}: expected exit 3, got {proc.returncode}\nSTDERR:\n{proc.stderr}",
        )
        self.assertEqual(proc.stdout, "", f"{label}: stdout must be empty on parity failure")
        self.assertTrue(proc.stderr.strip(), f"{label}: stderr diagnostic must be non-empty")
        self.assertLessEqual(len(proc.stderr), 700, f"{label}: stderr diagnostic must be bounded")
        self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
        self.assertIn("02_megahit", proc.stderr)
        self.assertIn(expected_substr, proc.stderr)

    def _assert_exit_0(self, label: str, snippet: str) -> None:
        proc = self._run_parity_cli(self._inject_in_step_02(snippet))
        self.assertEqual(
            proc.returncode,
            0,
            f"{label}: expected exit 0, got {proc.returncode}\nSTDERR:\n{proc.stderr}",
        )
        self.assertEqual(proc.stdout, "")
        self.assertEqual(proc.stderr, "")

    def test_f09ar4_scope_01_subshell_isolation_and_inner_write_validation(self) -> None:
        with self.subTest(scenario="F09AR4-SCOPE-01-unsafe-parent-safe-subshell-outer-write-exits-3"):
            self._assert_exit_3(
                "F09AR4-SCOPE-01-unsafe-parent-safe-subshell-inline",
                '    target="/unregistered/path"\n'
                '    ( target="${ASSEMBLY_DIR}/final.contigs.fa" )\n'
                '    echo x > "${target}"',
                expected_substr="/unregistered/path",
            )
            self._assert_exit_3(
                "F09AR4-SCOPE-01-unsafe-parent-safe-subshell-multiline",
                '    target="/unregistered/path"\n'
                '    (\n'
                '        target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    )\n'
                '    echo x > "${target}"',
                expected_substr="/unregistered/path",
            )

        with self.subTest(scenario="F09AR4-SCOPE-01-safe-parent-unsafe-subshell-outer-write-passes"):
            self._assert_exit_0(
                "F09AR4-SCOPE-01-safe-parent-unsafe-subshell",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    ( target="/unregistered/path"; unset target )\n'
                '    echo x > "${target}"',
            )
            self._assert_exit_0(
                "F09AR4-SCOPE-01-safe-parent-array-unsafe-subshell",
                '    targets=("${ASSEMBLY_DIR}/final.contigs.fa")\n'
                '    ( targets=("/unregistered/path"); unset targets )\n'
                '    echo x > "${targets[0]}"',
            )

        with self.subTest(scenario="F09AR4-SCOPE-01-unsafe-write-inside-subshell-exits-3"):
            self._assert_exit_3(
                "F09AR4-SCOPE-01-unsafe-write-inside-subshell",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    ( target="/unregistered/subshell.fa"; echo x > "${target}" )',
                expected_substr="/unregistered/subshell.fa",
            )
            self._assert_exit_3(
                "F09AR4-SCOPE-01-subshell-outer-redirection-uses-parent-env",
                '    target="/unregistered/outer_redir.fa"\n'
                '    ( target="${ASSEMBLY_DIR}/final.contigs.fa"; echo x ) > "${target}"',
                expected_substr="/unregistered/outer_redir.fa",
            )

        with self.subTest(scenario="F09AR4-SCOPE-01-safe-write-inside-subshell-passes"):
            self._assert_exit_0(
                "F09AR4-SCOPE-01-safe-write-inside-subshell",
                '    target="/unregistered/parent.fa"\n'
                '    ( target="${ASSEMBLY_DIR}/final.contigs.fa"; echo x > "${target}" )',
            )

    def test_f09ar4_scope_02_nested_subshells_brace_groups_and_non_subshell_constructs(self) -> None:
        with self.subTest(scenario="F09AR4-SCOPE-02-nested-subshells-do-not-leak"):
            self._assert_exit_3(
                "F09AR4-SCOPE-02-nested-unsafe-parent",
                '    target="/unregistered/nested_parent.fa"\n'
                '    ( ( target="${ASSEMBLY_DIR}/final.contigs.fa" ) )\n'
                '    echo x > "${target}"',
                expected_substr="/unregistered/nested_parent.fa",
            )
            self._assert_exit_0(
                "F09AR4-SCOPE-02-nested-safe-parent",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    ( target="/unregistered/level1.fa"; ( target="/unregistered/level2.fa"; unset target ) )\n'
                '    echo x > "${target}"',
            )
            self._assert_exit_3(
                "F09AR4-SCOPE-02-nested-inner-unsafe-write",
                '    ( target="${ASSEMBLY_DIR}/final.contigs.fa"; ( target="/unregistered/deep.fa"; echo x > "${target}" ) )',
                expected_substr="/unregistered/deep.fa",
            )

        with self.subTest(scenario="F09AR4-SCOPE-02-brace-group-stays-in-parent-scope"):
            self._assert_exit_0(
                "F09AR4-SCOPE-02-brace-group-safe-reassignment",
                '    target="/unregistered/before_brace.fa"\n'
                '    { target="${ASSEMBLY_DIR}/final.contigs.fa"; }\n'
                '    echo x > "${target}"',
            )
            self._assert_exit_3(
                "F09AR4-SCOPE-02-brace-group-unsafe-reassignment",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    { target="/unregistered/in_brace.fa"; }\n'
                '    echo x > "${target}"',
                expected_substr="/unregistered/in_brace.fa",
            )

        with self.subTest(scenario="F09AR4-SCOPE-02-arithmetic-and-command-substitution-not-confused"):
            self._assert_exit_0(
                "F09AR4-SCOPE-02-arith-and-cmdsub",
                '    local count=0\n'
                '    (( count = count + 1 ))\n'
                '    : "$(( count + 2 ))"\n'
                '    local label="$(basename "${ASSEMBLY_DIR}/final.contigs.fa")"\n'
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    echo "${label}" > "${target}"',
            )

    def test_f09ar4_scope_03_pipelines_fail_closed_on_assignments_and_mutations(self) -> None:
        with self.subTest(scenario="F09AR4-SCOPE-03-pipeline-scalar-assignment"):
            self._assert_exit_3(
                "F09AR4-SCOPE-03-pipe-assign-rhs",
                '    echo x | target="${ASSEMBLY_DIR}/final.contigs.fa"',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR4-SCOPE-03-pipe-assign-lhs",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa" | cat > /dev/null',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR4-SCOPE-03-pipe-brace-assign",
                '    echo x | { target="${ASSEMBLY_DIR}/final.contigs.fa"; }',
                expected_substr="pipeline",
            )

        with self.subTest(scenario="F09AR4-SCOPE-03-pipeline-read"):
            self._assert_exit_3(
                "F09AR4-SCOPE-03-pipe-read",
                '    echo x | read target',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR4-SCOPE-03-pipe-read-r-a",
                '    echo x | read -r -a targets',
                expected_substr="pipeline",
            )

        with self.subTest(scenario="F09AR4-SCOPE-03-pipeline-mapfile-and-readarray"):
            self._assert_exit_3(
                "F09AR4-SCOPE-03-pipe-mapfile",
                '    printf x | mapfile -t targets',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR4-SCOPE-03-pipe-readarray",
                '    printf x | readarray -t targets',
                expected_substr="pipeline",
            )

        with self.subTest(scenario="F09AR4-SCOPE-03-pipeline-unset-and-printf-v"):
            self._assert_exit_3(
                "F09AR4-SCOPE-03-pipe-unset",
                '    true | unset target',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR4-SCOPE-03-pipe-printf-v",
                '    echo x | printf -v target "%s" "${ASSEMBLY_DIR}/final.contigs.fa"',
                expected_substr="pipeline",
            )

        with self.subTest(scenario="F09AR4-SCOPE-03-pipeline-unregistered-write-in-segment"):
            self._assert_exit_3(
                "F09AR4-SCOPE-03-pipe-unregistered-write",
                '    echo x | tee "/unregistered/pipe_out.txt" > /dev/null',
                expected_substr="/unregistered/pipe_out.txt",
            )

        with self.subTest(scenario="F09AR4-SCOPE-03-read-only-and-registered-pipelines-pass"):
            self._assert_exit_0(
                "F09AR4-SCOPE-03-read-only-pipeline",
                '    printf "a\\nb\\n" | grep -v "^$" | wc -l > /dev/null',
            )
            self._assert_exit_0(
                "F09AR4-SCOPE-03-registered-output-pipeline",
                '    printf ">c1\\nACGT\\n" | cat > "${ASSEMBLY_DIR}/final.contigs.fa"',
            )


class TestF09AR4RollbackClassification(unittest.TestCase):
    """F09AR4-RBSTAT: Closed rollback statuses COMPLETE, BLOCKED, FAILED, FAILED_PARTIAL and failure telemetry."""

    @staticmethod
    def _sha(p: Path) -> str:
        return hashlib.sha256(p.read_bytes()).hexdigest()

    def _make_fixture(self) -> tuple[tempfile.TemporaryDirectory[str], Path, Path, Path]:
        td = tempfile.TemporaryDirectory(prefix="f09ar4_rbstat_")
        root = Path(td.name)
        fixture = root / "fixture_repo"
        baseline = root / "baseline_copies"
        fixture.mkdir()
        baseline.mkdir()
        return td, root, fixture, baseline

    def test_f09ar4_rbstat_01_status_constants_and_phase1_blocked_contract(self) -> None:
        self.assertEqual(
            f09ar_rollback.ROLLBACK_STATUSES,
            ("COMPLETE", "BLOCKED", "FAILED", "FAILED_PARTIAL"),
        )
        td, _, fixture, baseline = self._make_fixture()
        try:
            f1 = fixture / "tracked.py"
            f1.write_text("# baseline\n", encoding="utf-8")
            b1 = baseline / "tracked.py"
            shutil.copy2(f1, b1)
            f1.write_text("# concurrent edit\n", encoding="utf-8")
            snap_before = f09ar_rollback.snapshot_fixture(fixture)

            manifest = [
                {
                    "path": "tracked.py",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": "0o644",
                    "baseline_sha256": self._sha(b1),
                    "current_type": "file",
                    "current_sha256": "0" * 64,
                    "rollback_source": str(b1),
                    "implementation_block": "B1",
                }
            ]
            res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
            self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
            self.assertFalse(res.is_partial)
            self.assertEqual(res.operations_applied, [])
            self.assertIsNone(res.failed_operation)
            self.assertIsNone(res.failed_path)
            self.assertIsNone(res.exception_class)
            self.assertTrue(res.bounded_message)
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar4_rbstat_02_phase2_failure_before_mutation_is_failed_non_partial(self) -> None:
        with self.subTest(scenario="F09AR4-RBSTAT-02-unlink-before-op1"):
            td, _, fixture, _ = self._make_fixture()
            try:
                cfile = fixture / "created_first.py"
                cfile.write_text("# created\n", encoding="utf-8")
                snap_before = f09ar_rollback.snapshot_fixture(fixture)
                manifest = [
                    {
                        "path": "created_first.py",
                        "existed_before": False,
                        "created_by_iteration": True,
                        "current_type": "file",
                        "current_sha256": self._sha(cfile),
                        "implementation_block": "B1",
                    }
                ]
                with mock.patch("os.unlink", side_effect=OSError(5, "I/O error on unlink op1")):
                    res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
                self.assertEqual(res.status, f09ar_rollback.STATUS_FAILED)
                self.assertFalse(res.is_partial)
                self.assertEqual(res.operations_applied, [])
                self.assertEqual(res.failed_operation, "unlink")
                self.assertEqual(res.failed_path, "created_first.py")
                self.assertEqual(res.exception_class, "OSError")
                self.assertIsNotNone(res.bounded_message)
                assert res.bounded_message is not None
                self.assertIn("I/O error on unlink op1", res.bounded_message)
                self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
            finally:
                td.cleanup()

        with self.subTest(scenario="F09AR4-RBSTAT-02-atomic-replace-before-op1"):
            td, _, fixture, baseline = self._make_fixture()
            try:
                f1 = fixture / "mod_first.py"
                f1.write_text("# baseline\n", encoding="utf-8")
                b1 = baseline / "mod_first.py"
                shutil.copy2(f1, b1)
                f1.write_text("# mutated\n", encoding="utf-8")
                snap_before = f09ar_rollback.snapshot_fixture(fixture)
                manifest = [
                    {
                        "path": "mod_first.py",
                        "existed_before": True,
                        "created_by_iteration": False,
                        "baseline_type": "file",
                        "baseline_mode": "0o644",
                        "baseline_sha256": self._sha(b1),
                        "current_type": "file",
                        "current_sha256": self._sha(f1),
                        "rollback_source": str(b1),
                        "implementation_block": "B1",
                    }
                ]
                with mock.patch("os.replace", side_effect=OSError(5, "I/O error on atomic replace op1")):
                    res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
                self.assertEqual(res.status, f09ar_rollback.STATUS_FAILED)
                self.assertFalse(res.is_partial)
                self.assertEqual(res.operations_applied, [])
                self.assertEqual(res.failed_operation, "atomic_replace")
                self.assertEqual(res.failed_path, "mod_first.py")
                self.assertEqual(res.exception_class, "OSError")
                self.assertIsNotNone(res.bounded_message)
                self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
            finally:
                td.cleanup()

        with self.subTest(scenario="F09AR4-RBSTAT-02-rmdir-before-op1"):
            td, _, fixture, _ = self._make_fixture()
            try:
                cdir = fixture / "empty_created_dir"
                cdir.mkdir()
                snap_before = f09ar_rollback.snapshot_fixture(fixture)
                manifest = [
                    {
                        "path": "empty_created_dir",
                        "existed_before": False,
                        "created_by_iteration": True,
                        "current_type": "dir",
                        "implementation_block": "B1",
                    }
                ]
                with mock.patch("os.rmdir", side_effect=OSError(16, "Device busy on rmdir op1")):
                    res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
                self.assertEqual(res.status, f09ar_rollback.STATUS_FAILED)
                self.assertFalse(res.is_partial)
                self.assertEqual(res.operations_applied, [])
                self.assertEqual(res.failed_operation, "rmdir")
                self.assertEqual(res.failed_path, "empty_created_dir")
                self.assertEqual(res.exception_class, "OSError")
                self.assertIsNotNone(res.bounded_message)
                self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
            finally:
                td.cleanup()

    def test_f09ar4_rbstat_03_phase2_failure_after_mutation_is_failed_partial(self) -> None:
        with self.subTest(scenario="F09AR4-RBSTAT-03-later-unlink-failure"):
            td, _, fixture, _ = self._make_fixture()
            try:
                keep = fixture / "unrelated.txt"
                keep.write_text("UNTOUCHED", encoding="utf-8")
                c1 = fixture / "a_created.py"
                c2 = fixture / "b_created.py"
                c1.write_text("# c1\n", encoding="utf-8")
                c2.write_text("# c2\n", encoding="utf-8")
                manifest = [
                    {
                        "path": "a_created.py",
                        "existed_before": False,
                        "created_by_iteration": True,
                        "current_type": "file",
                        "current_sha256": self._sha(c1),
                        "implementation_block": "B1",
                    },
                    {
                        "path": "b_created.py",
                        "existed_before": False,
                        "created_by_iteration": True,
                        "current_type": "file",
                        "current_sha256": self._sha(c2),
                        "implementation_block": "B1",
                    },
                ]
                real_unlink = os.unlink
                calls = {"n": 0}

                def _fail_second_unlink(target_path: str | os.PathLike[str]) -> None:
                    calls["n"] += 1
                    if calls["n"] == 2:
                        raise OSError(5, "Second unlink failed")
                    real_unlink(target_path)

                with mock.patch("os.unlink", side_effect=_fail_second_unlink):
                    res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
                self.assertEqual(res.status, f09ar_rollback.STATUS_FAILED_PARTIAL)
                self.assertTrue(res.is_partial)
                self.assertEqual(res.operations_applied, ["unlink:b_created.py"])
                self.assertEqual(res.failed_operation, "unlink")
                self.assertEqual(res.failed_path, "a_created.py")
                self.assertEqual(res.exception_class, "OSError")
                self.assertIsNotNone(res.bounded_message)
                self.assertTrue(c1.exists())
                self.assertFalse(c2.exists())
                self.assertEqual(keep.read_text(encoding="utf-8"), "UNTOUCHED")
            finally:
                td.cleanup()

        with self.subTest(scenario="F09AR4-RBSTAT-03-later-atomic-replace-failure"):
            td, _, fixture, baseline = self._make_fixture()
            try:
                f1 = fixture / "01_mod.py"
                f2 = fixture / "02_mod.py"
                f1.write_text("# base1\n", encoding="utf-8")
                f2.write_text("# base2\n", encoding="utf-8")
                b1 = baseline / "01_mod.py"
                b2 = baseline / "02_mod.py"
                shutil.copy2(f1, b1)
                shutil.copy2(f2, b2)
                f1.write_text("# iter1\n", encoding="utf-8")
                f2.write_text("# iter2\n", encoding="utf-8")

                manifest = [
                    {
                        "path": "01_mod.py",
                        "existed_before": True,
                        "created_by_iteration": False,
                        "baseline_type": "file",
                        "baseline_mode": "0o644",
                        "baseline_sha256": self._sha(b1),
                        "current_type": "file",
                        "current_sha256": self._sha(f1),
                        "rollback_source": str(b1),
                        "implementation_block": "B1",
                    },
                    {
                        "path": "02_mod.py",
                        "existed_before": True,
                        "created_by_iteration": False,
                        "baseline_type": "file",
                        "baseline_mode": "0o644",
                        "baseline_sha256": self._sha(b2),
                        "current_type": "file",
                        "current_sha256": self._sha(f2),
                        "rollback_source": str(b2),
                        "implementation_block": "B1",
                    },
                ]
                real_replace = os.replace
                calls = {"n": 0}

                def _fail_second_replace(src: str | os.PathLike[str], dst: str | os.PathLike[str]) -> None:
                    calls["n"] += 1
                    if calls["n"] == 2:
                        raise OSError(28, "No space left during second atomic replace")
                    real_replace(src, dst)

                with mock.patch("os.replace", side_effect=_fail_second_replace):
                    res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
                self.assertEqual(res.status, f09ar_rollback.STATUS_FAILED_PARTIAL)
                self.assertTrue(res.is_partial)
                self.assertEqual(res.operations_applied, ["atomic_replace:01_mod.py"])
                self.assertEqual(res.failed_operation, "atomic_replace")
                self.assertEqual(res.failed_path, "02_mod.py")
                self.assertEqual(res.exception_class, "OSError")
                self.assertIsNotNone(res.bounded_message)
                self.assertEqual(f1.read_text(encoding="utf-8"), "# base1\n")
                self.assertEqual(f2.read_text(encoding="utf-8"), "# iter2\n")
            finally:
                td.cleanup()

        with self.subTest(scenario="F09AR4-RBSTAT-03-later-rmdir-failure"):
            td, _, fixture, _ = self._make_fixture()
            try:
                cdir = fixture / "created_dir"
                cdir.mkdir()
                cfile = cdir / "child.py"
                cfile.write_text("# child\n", encoding="utf-8")
                manifest = [
                    {
                        "path": "created_dir",
                        "existed_before": False,
                        "created_by_iteration": True,
                        "current_type": "dir",
                        "implementation_block": "B1",
                    },
                    {
                        "path": "created_dir/child.py",
                        "existed_before": False,
                        "created_by_iteration": True,
                        "current_type": "file",
                        "current_sha256": self._sha(cfile),
                        "implementation_block": "B1",
                    },
                ]
                with mock.patch("os.rmdir", side_effect=OSError(5, "rmdir I/O failure after child unlink")):
                    res = f09ar_rollback.execute_fixture_rollback(fixture, manifest)
                self.assertEqual(res.status, f09ar_rollback.STATUS_FAILED_PARTIAL)
                self.assertTrue(res.is_partial)
                self.assertEqual(res.operations_applied, ["unlink:created_dir/child.py"])
                self.assertEqual(res.failed_operation, "rmdir")
                self.assertEqual(res.failed_path, "created_dir")
                self.assertEqual(res.exception_class, "OSError")
                self.assertIsNotNone(res.bounded_message)
                self.assertFalse(cfile.exists())
                self.assertTrue(cdir.is_dir())
            finally:
                td.cleanup()


class TestF09AR4CreatedParentSelection(unittest.TestCase):
    """F09AR4-PARENT: Block child-only rollback beneath an iteration-created parent during Phase 1."""

    @staticmethod
    def _sha(p: Path) -> str:
        return hashlib.sha256(p.read_bytes()).hexdigest()

    def _make_fixture(self) -> tuple[tempfile.TemporaryDirectory[str], Path, Path, Path]:
        td = tempfile.TemporaryDirectory(prefix="f09ar4_parent_")
        root = Path(td.name)
        fixture = root / "fixture_repo"
        baseline = root / "baseline_copies"
        fixture.mkdir()
        baseline.mkdir()
        return td, root, fixture, baseline

    def test_f09ar4_parent_01_created_dirA_selected_child_omitted_dirA_blocked_zero_writes(self) -> None:
        td, _, fixture, _ = self._make_fixture()
        try:
            (fixture / "keep.txt").write_text("KEEP", encoding="utf-8")
            dir_a = fixture / "dirA"
            dir_a.mkdir()
            child = dir_a / "child.txt"
            child.write_text("created_child", encoding="utf-8")
            snap_before = f09ar_rollback.snapshot_fixture(fixture)

            manifest = [
                {
                    "path": "dirA",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B_PARENT",
                },
                {
                    "path": "dirA/child.txt",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "file",
                    "current_sha256": self._sha(child),
                    "implementation_block": "B_CHILD",
                },
            ]

            with self.subTest(scenario="F09AR4-PARENT-01-requested-paths-child-only"):
                res = f09ar_rollback.execute_fixture_rollback(
                    fixture,
                    manifest,
                    requested_paths=["dirA/child.txt"],
                )
                self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
                self.assertFalse(res.is_partial)
                self.assertEqual(res.operations_applied, [])
                self.assertTrue(any("dirA" in c for c in res.conflicts))
                self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)

            with self.subTest(scenario="F09AR4-PARENT-01-revert-blocks-child-only"):
                res_blk = f09ar_rollback.execute_fixture_rollback(
                    fixture,
                    manifest,
                    revert_blocks=["B_CHILD"],
                )
                self.assertEqual(res_blk.status, f09ar_rollback.STATUS_BLOCKED)
                self.assertFalse(res_blk.is_partial)
                self.assertEqual(res_blk.operations_applied, [])
                self.assertTrue(any("dirA" in c for c in res_blk.conflicts))
                self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_before)
        finally:
            td.cleanup()

    def test_f09ar4_parent_02_nested_created_ancestors_validated_transitively(self) -> None:
        td, _, fixture, _ = self._make_fixture()
        try:
            (fixture / "keep.txt").write_text("KEEP", encoding="utf-8")
            snap_baseline = f09ar_rollback.snapshot_fixture(fixture)

            dir_a = fixture / "dirA"
            dir_b = dir_a / "dirB"
            dir_b.mkdir(parents=True)
            child = dir_b / "child.txt"
            child.write_text("deep_child", encoding="utf-8")
            snap_mutated = f09ar_rollback.snapshot_fixture(fixture)

            manifest = [
                {
                    "path": "dirA",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B_A",
                },
                {
                    "path": "dirA/dirB",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "dir",
                    "implementation_block": "B_B",
                },
                {
                    "path": "dirA/dirB/child.txt",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "file",
                    "current_sha256": self._sha(child),
                    "implementation_block": "B_CHILD",
                },
            ]

            for label, selection in (
                ("omit-both-ancestors", ["dirA/dirB/child.txt"]),
                ("omit-top-ancestor-dirA", ["dirA/dirB", "dirA/dirB/child.txt"]),
                ("omit-mid-ancestor-dirB", ["dirA", "dirA/dirB/child.txt"]),
            ):
                with self.subTest(scenario=f"F09AR4-PARENT-02-{label}"):
                    res = f09ar_rollback.execute_fixture_rollback(
                        fixture,
                        manifest,
                        requested_paths=selection,
                    )
                    self.assertEqual(res.status, f09ar_rollback.STATUS_BLOCKED)
                    self.assertFalse(res.is_partial)
                    self.assertEqual(res.operations_applied, [])
                    self.assertTrue(res.conflicts)
                    self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_mutated)

            with self.subTest(scenario="F09AR4-PARENT-02-all-created-ancestors-selected-succeeds"):
                res_ok = f09ar_rollback.execute_fixture_rollback(
                    fixture,
                    manifest,
                    requested_paths=["dirA", "dirA/dirB", "dirA/dirB/child.txt"],
                )
                self.assertEqual(res_ok.status, f09ar_rollback.STATUS_COMPLETE, (res_ok.conflicts, res_ok.errors))
                self.assertFalse(res_ok.is_partial)
                self.assertEqual(
                    res_ok.operations_applied,
                    ["unlink:dirA/dirB/child.txt", "rmdir:dirA/dirB", "rmdir:dirA"],
                )
                self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_baseline)
        finally:
            td.cleanup()

    def test_f09ar4_parent_03_preexisting_parent_with_valid_selected_child_allowed(self) -> None:
        td, _, fixture, baseline = self._make_fixture()
        try:
            dir_a = fixture / "dirA"
            dir_a.mkdir(mode=0o755)
            existing_sibling = dir_a / "sibling.txt"
            existing_sibling.write_text("SIBLING_BASE", encoding="utf-8")
            mod_child = dir_a / "mod_child.txt"
            mod_child.write_text("CHILD_BASE", encoding="utf-8")
            b_mod = baseline / "mod_child.txt"
            shutil.copy2(mod_child, b_mod)
            snap_baseline = f09ar_rollback.snapshot_fixture(fixture)

            mod_child.write_text("CHILD_MUTATED", encoding="utf-8")
            new_child = dir_a / "new_child.txt"
            new_child.write_text("NEW_CHILD", encoding="utf-8")

            manifest = [
                {
                    "path": "dirA",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "directory",
                    "baseline_mode": "0o755",
                    "current_type": "directory",
                    "implementation_block": "B_DIR",
                },
                {
                    "path": "dirA/mod_child.txt",
                    "existed_before": True,
                    "created_by_iteration": False,
                    "baseline_type": "file",
                    "baseline_mode": oct(b_mod.lstat().st_mode & 0o777),
                    "baseline_sha256": self._sha(b_mod),
                    "current_type": "file",
                    "current_sha256": self._sha(mod_child),
                    "rollback_source": str(b_mod),
                    "implementation_block": "B_CHILD",
                },
                {
                    "path": "dirA/new_child.txt",
                    "existed_before": False,
                    "created_by_iteration": True,
                    "current_type": "file",
                    "current_sha256": self._sha(new_child),
                    "implementation_block": "B_CHILD",
                },
            ]

            res = f09ar_rollback.execute_fixture_rollback(
                fixture,
                manifest,
                requested_paths=["dirA/mod_child.txt", "dirA/new_child.txt"],
            )
            self.assertEqual(res.status, f09ar_rollback.STATUS_COMPLETE, (res.conflicts, res.errors))
            self.assertFalse(res.is_partial)
            self.assertEqual(
                res.operations_applied,
                ["atomic_replace:dirA/mod_child.txt", "unlink:dirA/new_child.txt"],
            )
            self.assertEqual(f09ar_rollback.snapshot_fixture(fixture), snap_baseline)
        finally:
            td.cleanup()


class TestF09AR4BytecodePreservation(unittest.TestCase):
    """F09AR4-PYC: Prevent test subprocesses from creating, deleting, or rewriting repository bytecode."""

    @staticmethod
    def _repo_bytecode_snapshot() -> Dict[str, Any]:
        snap: Dict[str, Any] = {}
        for p in sorted(REPO_ROOT.rglob("*")):
            if ".git" in p.parts:
                continue
            if p.name == "__pycache__" or p.suffix in {".pyc", ".pyo"}:
                st = p.lstat()
                digest = hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None
                snap[str(p.relative_to(REPO_ROOT))] = {
                    "is_dir": p.is_dir(),
                    "size": st.st_size,
                    "mtime_ns": st.st_mtime_ns,
                    "sha256": digest,
                }
        return snap

    def test_f09ar4_pyc_01_centralized_helpers_enforce_dash_b_and_env(self) -> None:
        from tests import test_external_input_fingerprints, test_f08_stage_graph

        self.assertTrue(sys.dont_write_bytecode)
        self.assertEqual(os.environ.get("PYTHONDONTWRITEBYTECODE"), "1")

        for mod_name, helper_fn in (
            ("test_f09_output_registry", _run_repo_python_subprocess),
            ("test_f08_stage_graph", test_f08_stage_graph._run_repo_python_subprocess),
            ("test_external_input_fingerprints", test_external_input_fingerprints._run_repo_python_subprocess),
        ):
            with self.subTest(scenario=f"F09AR4-PYC-01-{mod_name}"):
                proc = helper_fn(
                    "-c",
                    "import os, sys; print(f'{sys.dont_write_bytecode}:{os.environ.get(\"PYTHONDONTWRITEBYTECODE\")}')",
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(proc.stdout.strip(), "True:1")

    def test_f09ar4_pyc_02_subprocesses_preserve_all_bytecode_hashes_and_mtimes(self) -> None:
        before = self._repo_bytecode_snapshot()
        with tempfile.TemporaryDirectory(prefix="f09ar4_pyc_") as td:
            td_path = Path(td)
            r_reg = _run_output_registry_cli("--format", "json", cwd=td_path)
            self.assertEqual(r_reg.returncode, 0, r_reg.stderr)

            r_val = _run_repo_python_subprocess(
                str(EXECUTION_PLAN_SCRIPT),
                "validate-registry",
                "--input",
                "/dev/null",
                cwd=td_path,
            )
            self.assertEqual(r_val.returncode, 0, r_val.stderr)

            r_import = _run_repo_python_subprocess(
                "-c",
                "import scripts.execution_plan, tests.helpers.f09ar_rollback, "
                "tests.test_f08_stage_graph, tests.test_external_input_fingerprints",
                cwd=REPO_ROOT,
            )
            self.assertEqual(r_import.returncode, 0, r_import.stderr)
            self.assertEqual(list(td_path.rglob("*.pyc")), [])
            self.assertEqual(list(td_path.rglob("__pycache__")), [])

        after = self._repo_bytecode_snapshot()
        self.assertEqual(set(before.keys()), set(after.keys()), "No new or removed .pyc/.pyo/__pycache__ allowed")
        for rel_path, meta_before in before.items():
            meta_after = after[rel_path]
            self.assertEqual(meta_before["sha256"], meta_after["sha256"], f"Bytecode hash changed for {rel_path}")
            self.assertEqual(meta_before["mtime_ns"], meta_after["mtime_ns"], f"Bytecode mtime_ns changed for {rel_path}")


class TestF09AR5PipeAndPolicy(unittest.TestCase):
    """F09AR5-PIPE-01..15: Recognize Bash |& as one pipeline operator and enforce fail-closed pipeline policy."""

    def _run_parity_cli(self, mutated_script: str) -> subprocess.CompletedProcess[str]:
        with tempfile.TemporaryDirectory(prefix="f09ar5_pipe_") as td:
            td_path = Path(td)
            p_script = td_path / "mutated_pipeline.sh"
            p_script.write_text(mutated_script, encoding="utf-8")
            before_files = sorted(str(p.relative_to(td_path)) for p in td_path.rglob("*"))
            proc = _run_repo_python_subprocess(
                str(EXECUTION_PLAN_SCRIPT),
                "validate-registry",
                "--input",
                "/dev/null",
                "--pipeline-script",
                str(p_script),
                cwd=td_path,
            )
            after_files = sorted(str(p.relative_to(td_path)) for p in td_path.rglob("*"))
            self.assertEqual(before_files, after_files, "Parity validation must perform zero filesystem writes")
            return proc

    def _inject_in_step_02(self, snippet: str) -> str:
        base_script = SCRIPT_PATH.read_text(encoding="utf-8")
        anchor = '\n    mark_done "02_megahit"\n}'
        self.assertIn(anchor, base_script)
        mutated = base_script.replace(anchor, f"\n{snippet}{anchor}", 1)
        self.assertNotEqual(mutated, base_script)
        return mutated

    def _assert_exit_3(self, label: str, snippet: str, expected_substr: str = "02_megahit") -> None:
        proc = self._run_parity_cli(self._inject_in_step_02(snippet))
        self.assertEqual(
            proc.returncode,
            3,
            f"{label}: expected exit 3, got {proc.returncode}\nSTDERR:\n{proc.stderr}",
        )
        self.assertEqual(proc.stdout, "", f"{label}: stdout must be empty on parity failure")
        self.assertTrue(proc.stderr.strip(), f"{label}: stderr diagnostic must be non-empty")
        self.assertLessEqual(len(proc.stderr), 700, f"{label}: stderr diagnostic must be bounded")
        self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
        self.assertIn("02_megahit", proc.stderr)
        self.assertIn(expected_substr, proc.stderr)

    def _assert_exit_0(self, label: str, snippet: str) -> None:
        proc = self._run_parity_cli(self._inject_in_step_02(snippet))
        self.assertEqual(
            proc.returncode,
            0,
            f"{label}: expected exit 0, got {proc.returncode}\nSTDERR:\n{proc.stderr}",
        )
        self.assertEqual(proc.stdout, "")
        self.assertEqual(proc.stderr, "")

    def test_f09ar5_pipe_01_tokenizer_emits_pipe_and_and_preserves_existing_operators(self) -> None:
        cases = [
            ("F09AR5-PIPE-01-spaced", 'echo x |& target="..."', ["echo", "x", "|&", 'target="..."']),
            ("F09AR5-PIPE-01-unspaced", "producer|&grep pattern", ["producer", "|&", "grep", "pattern"]),
            ("F09AR5-PIPE-01-left-attached", "producer|& grep pattern", ["producer", "|&", "grep", "pattern"]),
            ("F09AR5-PIPE-01-right-attached", "producer |&grep pattern", ["producer", "|&", "grep", "pattern"]),
            ("F09AR5-PIPE-01-mixed-pipes", "a | b |& c | d", ["a", "|", "b", "|&", "c", "|", "d"]),
            ("F09AR5-PIPE-01-logical-or-and", "a || b && c", ["a", "||", "b", "&&", "c"]),
            ("F09AR5-PIPE-01-bg-amp", "a & b", ["a", "&", "b"]),
            ("F09AR5-PIPE-01-fd-dup", "cmd 2>&1 >&2", ["cmd", "2>", "&1", ">", "&2"]),
            ("F09AR5-PIPE-01-amp-redir", "cmd &>out.log &>>err.log", ["cmd", "&>", "out.log", "&>>", "err.log"]),
            ("F09AR5-PIPE-01-append-clobber", "cmd >>a.txt >|b.txt 1>|c.txt 2>|d.txt", ["cmd", ">>", "a.txt", ">|", "b.txt", "1>|", "c.txt", "2>|", "d.txt"]),
            ("F09AR5-PIPE-01-herestring", 'cat <<<"hello"', ["cat", "<<<", '"hello"']),
            ("F09AR5-PIPE-01-case-pattern", "foo|bar) echo ok ;;", ["foo", "|", "bar", ")", "echo", "ok", ";;"]),
            ("F09AR5-PIPE-01-double-brackets", '[[ -n "${x}" && "${y}" == "z" ]]', ["[[", "-n", '"${x}"', "&&", '"${y}"', "==", '"z"', "]]"]),
            ("F09AR5-PIPE-01-proc-subst", "diff <(sort a) >(cat > b)", ["diff", "<(sort a)", ">(cat > b)"]),
        ]
        for label, stmt, expected_tokens in cases:
            with self.subTest(scenario=label):
                actual = execution_plan._tokenize_bash_command(stmt)
                self.assertEqual(actual, expected_tokens, f"{label}: unexpected tokens {actual!r}")
                if "|&" in expected_tokens:
                    idx = actual.index("|&")
                    if idx + 1 < len(actual):
                        self.assertNotEqual(actual[idx + 1], "&")
                        self.assertFalse(actual[idx + 1].startswith("&"))

    def test_f09ar5_pipe_02_assignments_after_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-02-scalar-assignment-after-pipe-and"):
            self._assert_exit_3(
                "F09AR5-PIPE-02-rhs-assign",
                '    echo x |& target="${ASSEMBLY_DIR}/final.contigs.fa"',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-02-rhs-assign-unspaced",
                '    echo x|&target="${ASSEMBLY_DIR}/final.contigs.fa"',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-02-lhs-assign",
                '    target="${ASSEMBLY_DIR}/final.contigs.fa" |& cat > /dev/null',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-02-array-assign",
                '    echo x |& targets=("${ASSEMBLY_DIR}/final.contigs.fa")',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-02-array-subscript-assign",
                '    echo x |& targets[0]="${ASSEMBLY_DIR}/final.contigs.fa"',
                expected_substr="pipeline",
            )

    def test_f09ar5_pipe_03_declaration_builtins_after_pipe_and(self) -> None:
        for kw in ("local", "declare", "typeset", "export"):
            with self.subTest(scenario=f"F09AR5-PIPE-03-{kw}"):
                self._assert_exit_3(
                    f"F09AR5-PIPE-03-{kw}",
                    f'    echo x |& {kw} target="${{ASSEMBLY_DIR}}/final.contigs.fa"',
                    expected_substr="pipeline",
                )

    def test_f09ar5_pipe_04_read_builtin_after_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-04-read"):
            self._assert_exit_3(
                "F09AR5-PIPE-04-read-scalar",
                "    echo x |& read target",
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-04-read-array",
                "    echo x |& read -r -a targets",
                expected_substr="pipeline",
            )

    def test_f09ar5_pipe_05_mapfile_and_readarray_after_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-05-mapfile-readarray"):
            self._assert_exit_3(
                "F09AR5-PIPE-05-mapfile",
                "    echo x |& mapfile -t targets",
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-05-readarray",
                "    echo x |& readarray -t targets",
                expected_substr="pipeline",
            )

    def test_f09ar5_pipe_06_unset_and_printf_v_after_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-06-unset-and-printf-v"):
            self._assert_exit_3(
                "F09AR5-PIPE-06-unset",
                "    echo x |& unset target",
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-06-printf-v",
                "    echo x |& printf -v target '%s' value",
                expected_substr="pipeline",
            )

    def test_f09ar5_pipe_07_brace_group_and_compound_assignments_after_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-07-brace-group-assign"):
            self._assert_exit_3(
                "F09AR5-PIPE-07-brace-single",
                '    echo x |& { target="${ASSEMBLY_DIR}/final.contigs.fa"; }',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-07-brace-multi",
                '    echo x |& { echo ok; target="${ASSEMBLY_DIR}/final.contigs.fa"; }',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-07-lhs-brace-assign",
                '    { target="${ASSEMBLY_DIR}/final.contigs.fa"; echo x; } |& grep x',
                expected_substr="pipeline",
            )

    def test_f09ar5_pipe_08_unregistered_touch_and_mkdir_after_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-08-touch-mkdir"):
            self._assert_exit_3(
                "F09AR5-PIPE-08-touch",
                "    echo x |& touch /unregistered/path",
                expected_substr="/unregistered/path",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-08-mkdir",
                "    echo x |& mkdir /unregistered/path",
                expected_substr="/unregistered/path",
            )

    def test_f09ar5_pipe_09_unregistered_tee_redirect_and_cp_after_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-09-tee-cat-cp"):
            self._assert_exit_3(
                "F09AR5-PIPE-09-tee",
                "    echo x |& tee /unregistered/path",
                expected_substr="/unregistered/path",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-09-cat-redir",
                "    echo x |& cat > /unregistered/path",
                expected_substr="/unregistered/path",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-09-cp",
                '    echo x |& cp "${CONTIGS}" /unregistered/path',
                expected_substr="/unregistered/path",
            )

    def test_f09ar5_pipe_10_attached_redirects_with_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-10-attached-redirects"):
            self._assert_exit_3(
                "F09AR5-PIPE-10-attached-gt-unreg",
                "    echo x|&cat>/unregistered/path",
                expected_substr="/unregistered/path",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-10-attached-append-unreg",
                "    echo x |& cat >>/unregistered/path",
                expected_substr="/unregistered/path",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-10-attached-clobber-unreg",
                "    echo x |& cat >|/unregistered/path",
                expected_substr="/unregistered/path",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-10-attached-amp-gt-unreg",
                "    echo x |& cat &>/unregistered/path",
                expected_substr="/unregistered/path",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-10-subshell-attached-unreg",
                '    echo x |& ( cat ) >"/unregistered/path"',
                expected_substr="/unregistered/path",
            )
            self._assert_exit_0(
                "F09AR5-PIPE-10-attached-gt-registered",
                '    printf ">c1\\nACGT\\n"|&cat>"${ASSEMBLY_DIR}/final.contigs.fa"',
            )
            self._assert_exit_0(
                "F09AR5-PIPE-10-subshell-attached-registered",
                '    printf ">c1\\nACGT\\n" |& ( cat ) >"${ASSEMBLY_DIR}/final.contigs.fa"',
            )

    def test_f09ar5_pipe_11_valid_read_only_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-11-valid-read-only"):
            self._assert_exit_0(
                "F09AR5-PIPE-11-grep",
                "    printf 'a\\nb\\n' |& grep pattern",
            )
            self._assert_exit_0(
                "F09AR5-PIPE-11-multi-readonly",
                "    printf 'a\\nb\\n' |& grep -v '^$' |& wc -l > /dev/null",
            )

    def test_f09ar5_pipe_12_valid_registered_output_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-12-valid-registered-outputs"):
            self._assert_exit_0(
                "F09AR5-PIPE-12-cat-registered",
                '    printf ">c1\\nACGT\\n" |& cat > "${ASSEMBLY_DIR}/final.contigs.fa"',
            )
            self._assert_exit_0(
                "F09AR5-PIPE-12-tee-registered",
                '    printf ">c1\\nACGT\\n" |& tee "${ASSEMBLY_DIR}/final.contigs.fa" > /dev/null',
            )

    def test_f09ar5_pipe_13_mixed_pipe_and_pipe_multiple_segments(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-13-mixed-pipelines"):
            self._assert_exit_0(
                "F09AR5-PIPE-13-valid-mixed-4-seg",
                '    printf ">c1\\nACGT\\n" |& grep -v "^$" | cat |& tee "${ASSEMBLY_DIR}/final.contigs.fa" > /dev/null',
            )
            self._assert_exit_0(
                "F09AR5-PIPE-13-valid-pipe-then-pipe-and",
                '    printf ">c1\\nACGT\\n" | grep -v "^$" |& cat > "${ASSEMBLY_DIR}/final.contigs.fa"',
            )
            self._assert_exit_3(
                "F09AR5-PIPE-13-pipe-then-pipe-and-assign",
                '    echo x | grep x |& target="${ASSEMBLY_DIR}/final.contigs.fa"',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-13-pipe-and-then-pipe-assign",
                '    echo x |& grep x | target="${ASSEMBLY_DIR}/final.contigs.fa"',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-13-mid-segment-unregistered-tee",
                "    echo x |& tee /unregistered/mid.txt | grep x",
                expected_substr="/unregistered/mid.txt",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-13-mid-segment-read",
                "    echo x | grep x |& read target | cat",
                expected_substr="pipeline",
            )

    def test_f09ar5_pipe_14_subshells_and_branches_with_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-14-subshells-and-branches"):
            self._assert_exit_0(
                "F09AR5-PIPE-14-subshell-valid-then-outer-assign",
                '    ( printf "a\\n" |& grep a )\n'
                '    target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    echo x > "${target}"',
            )
            self._assert_exit_3(
                "F09AR5-PIPE-14-subshell-pipe-and-assign",
                '    echo x |& ( target="${ASSEMBLY_DIR}/final.contigs.fa" )',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-14-subshell-pipe-and-unreg-write",
                "    ( echo x |& touch /unregistered/in_subshell.txt )",
                expected_substr="/unregistered/in_subshell.txt",
            )
            self._assert_exit_0(
                "F09AR5-PIPE-14-if-condition-and-branch-valid",
                '    if printf "a\\n" |& grep -q a; then\n'
                '        printf ">c1\\nACGT\\n" |& cat > "${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    fi',
            )
            self._assert_exit_3(
                "F09AR5-PIPE-14-if-branch-pipe-and-assign",
                '    if true; then\n'
                '        echo x |& target="${ASSEMBLY_DIR}/final.contigs.fa"\n'
                '    fi',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-14-pipe-and-into-if-assign",
                '    echo x |& if true; then target="${ASSEMBLY_DIR}/final.contigs.fa"; fi',
                expected_substr="pipeline",
            )
            self._assert_exit_0(
                "F09AR5-PIPE-14-case-arm-valid-pipe-and",
                '    case "${sample}" in\n'
                '        a|b) printf "a\\n" |& grep a ;;\n'
                '    esac',
            )
            self._assert_exit_3(
                "F09AR5-PIPE-14-case-arm-unsafe-pipe-and",
                '    case "${sample}" in\n'
                '        a|b) echo x |& target="${ASSEMBLY_DIR}/final.contigs.fa" ;;\n'
                '    esac',
                expected_substr="pipeline",
            )

    def test_f09ar5_pipe_15_loops_with_pipe_and(self) -> None:
        with self.subTest(scenario="F09AR5-PIPE-15-loops"):
            self._assert_exit_0(
                "F09AR5-PIPE-15-for-loop-valid-pipe-and",
                '    for s in a b; do printf "%s\\n" "${s}" |& grep -v "^$"; done',
            )
            self._assert_exit_0(
                "F09AR5-PIPE-15-while-loop-valid-pipe-and",
                '    while false; do printf ">c1\\nACGT\\n" |& cat > "${ASSEMBLY_DIR}/final.contigs.fa"; done',
            )
            self._assert_exit_3(
                "F09AR5-PIPE-15-for-loop-unsafe-pipe-and-assign",
                '    for s in a b; do echo "${s}" |& target="${ASSEMBLY_DIR}/final.contigs.fa"; done',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-15-while-loop-unsafe-pipe-and-write",
                "    while false; do echo x |& touch /unregistered/in_loop.txt; done",
                expected_substr="/unregistered/in_loop.txt",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-15-pipe-and-into-while-read",
                '    echo x |& while read -r line; do echo "${line}"; done',
                expected_substr="pipeline",
            )
            self._assert_exit_3(
                "F09AR5-PIPE-15-pipe-and-into-for-loop",
                '    echo x |& for item in a b; do echo "${item}"; done',
                expected_substr="pipeline",
            )


class TestF09AR5BytecodeSubprocessCoverage(unittest.TestCase):
    """F09AR5-PYC-01..06: Category-A Python subprocess -B flag, explicit PYTHONDONTWRITEBYTECODE=1 env, and bytecode invariance."""

    @staticmethod
    def _repo_bytecode_snapshot() -> Dict[str, Any]:
        snap: Dict[str, Any] = {}
        for p in sorted(REPO_ROOT.rglob("*")):
            if ".git" in p.parts:
                continue
            if p.name == "__pycache__" or p.suffix in {".pyc", ".pyo"}:
                st = p.lstat()
                digest = hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None
                snap[str(p.relative_to(REPO_ROOT))] = {
                    "is_dir": p.is_dir(),
                    "size": st.st_size,
                    "mtime_ns": st.st_mtime_ns,
                    "sha256": digest,
                }
        return snap

    @staticmethod
    def _is_sys_executable_expr(node: ast.AST) -> bool:
        return (
            isinstance(node, ast.Attribute)
            and node.attr == "executable"
            and isinstance(node.value, ast.Name)
            and node.value.id == "sys"
        )

    def _copy_test_file_to_tmp(self, td_path: Path, rel_path: str) -> Path:
        src = REPO_ROOT / rel_path
        dst = td_path / rel_path
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        return dst

    def test_f09ar5_pyc_01_inspect_versions_integration_uses_dash_b(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09ar5_pyc01_") as td:
            copied = self._copy_test_file_to_tmp(Path(td), "tests/integration/test_inspect_versions_cli.py")
            tree = ast.parse(copied.read_text(encoding="utf-8"), filename=str(copied))
            sys_exec_lists = 0
            for node in ast.walk(tree):
                if isinstance(node, ast.List) and node.elts and self._is_sys_executable_expr(node.elts[0]):
                    sys_exec_lists += 1
                    self.assertGreaterEqual(len(node.elts), 3, f"Malformed cmd list at line {node.lineno}")
                    second = node.elts[1]
                    self.assertTrue(
                        isinstance(second, ast.Constant) and second.value == "-B",
                        f"Expected '-B' after sys.executable at line {node.lineno} of {copied.name}",
                    )
            self.assertEqual(sys_exec_lists, 4)

    def test_f09ar5_pyc_02_inspect_versions_unit_uses_dash_b(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09ar5_pyc02_") as td:
            copied = self._copy_test_file_to_tmp(Path(td), "tests/test_inspect_versions.py")
            tree = ast.parse(copied.read_text(encoding="utf-8"), filename=str(copied))
            sys_exec_lists = 0
            for node in ast.walk(tree):
                if isinstance(node, ast.List) and node.elts and self._is_sys_executable_expr(node.elts[0]):
                    sys_exec_lists += 1
                    self.assertGreaterEqual(len(node.elts), 3, f"Malformed cmd list at line {node.lineno}")
                    second = node.elts[1]
                    self.assertTrue(
                        isinstance(second, ast.Constant) and second.value == "-B",
                        f"Expected '-B' after sys.executable at line {node.lineno} of {copied.name}",
                    )
            self.assertEqual(sys_exec_lists, 7)

    def test_f09ar5_pyc_03_explicit_child_env_passed_to_subprocesses(self) -> None:
        with tempfile.TemporaryDirectory(prefix="f09ar5_pyc03_") as td:
            td_path = Path(td)
            for rel, expected_runs in (
                ("tests/integration/test_inspect_versions_cli.py", 12),
                ("tests/test_inspect_versions.py", 13),
                ("tests/test_resolve_config.py", 1),
            ):
                with self.subTest(file=rel):
                    copied = self._copy_test_file_to_tmp(td_path, rel)
                    src_text = copied.read_text(encoding="utf-8")
                    tree = ast.parse(src_text, filename=str(copied))
                    run_calls = 0
                    for node in ast.walk(tree):
                        if (
                            isinstance(node, ast.Call)
                            and isinstance(node.func, ast.Attribute)
                            and isinstance(node.func.value, ast.Name)
                            and node.func.value.id == "subprocess"
                            and node.func.attr in {"run", "Popen", "check_call", "check_output"}
                        ):
                            run_calls += 1
                            kw_names = {kw.arg for kw in node.keywords if kw.arg is not None}
                            self.assertIn(
                                "env",
                                kw_names,
                                f"{rel}:{node.lineno} subprocess.{node.func.attr} must pass explicit env=",
                            )
                    self.assertEqual(run_calls, expected_runs)
                    self.assertIn('["PYTHONDONTWRITEBYTECODE"] = "1"', src_text)

    def test_f09ar5_pyc_04_suites_pass_without_ambient_pythondontwritebytecode(self) -> None:
        env = os.environ.copy()
        env.pop("PYTHONDONTWRITEBYTECODE", None)
        self.assertNotIn("PYTHONDONTWRITEBYTECODE", env)

        for suite_mod in (
            "tests.integration.test_inspect_versions_cli",
            "tests.test_inspect_versions",
        ):
            with self.subTest(suite=suite_mod):
                proc = subprocess.run(
                    [sys.executable, "-B", "-m", "unittest", "-v", suite_mod],
                    cwd=str(REPO_ROOT),
                    capture_output=True,
                    text=True,
                    env=env,
                )
                self.assertEqual(
                    proc.returncode,
                    0,
                    f"{suite_mod} failed without ambient PYTHONDONTWRITEBYTECODE:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
                )

    def test_f09ar5_pyc_05_bytecode_hashes_and_mtimes_unchanged(self) -> None:
        before = self._repo_bytecode_snapshot()
        env = os.environ.copy()
        env.pop("PYTHONDONTWRITEBYTECODE", None)
        self.assertNotIn("PYTHONDONTWRITEBYTECODE", env)

        for suite_mod in (
            "tests.integration.test_inspect_versions_cli",
            "tests.test_inspect_versions",
        ):
            proc = subprocess.run(
                [sys.executable, "-B", "-m", "unittest", "-v", suite_mod],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                env=env,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)

        after = self._repo_bytecode_snapshot()
        self.assertEqual(set(before.keys()), set(after.keys()), "Zero bytecode files may be added or removed")
        for rel_path, meta_before in before.items():
            meta_after = after[rel_path]
            self.assertEqual(
                meta_before["sha256"],
                meta_after["sha256"],
                f"Bytecode SHA-256 changed for {rel_path}",
            )
            self.assertEqual(
                meta_before["mtime_ns"],
                meta_after["mtime_ns"],
                f"Bytecode mtime_ns changed for {rel_path}",
            )

    def test_f09ar5_pyc_06_no_unexplained_category_a_python_launch_remains(self) -> None:
        # Documented Category-C exceptions (testing interpreter --version flag or inline stdlib timeout/truncation limits)
        documented_category_c_files = {
            "tests/unit/test_inspect_versions_unit.py",
        }
        with tempfile.TemporaryDirectory(prefix="f09ar5_pyc06_") as td:
            td_path = Path(td)
            test_files = sorted(p.relative_to(REPO_ROOT) for p in (REPO_ROOT / "tests").rglob("*.py"))
            self.assertGreaterEqual(len(test_files), 15)
            for rel_p in test_files:
                rel_str = str(rel_p)
                copied = self._copy_test_file_to_tmp(td_path, rel_str)
                tree = ast.parse(copied.read_text(encoding="utf-8"), filename=str(copied))
                for node in ast.walk(tree):
                    if isinstance(node, ast.List) and node.elts and self._is_sys_executable_expr(node.elts[0]):
                        if rel_str in documented_category_c_files:
                            # Category C in test_inspect_versions_unit.py must only be inline `-c` stdlib limit tests
                            self.assertGreaterEqual(len(node.elts), 2)
                            flag_node = node.elts[1]
                            self.assertTrue(
                                isinstance(flag_node, ast.Constant) and flag_node.value == "-c",
                                f"Unexpected sys.executable invocation in {rel_str}:{node.lineno}",
                            )
                        else:
                            self.assertGreaterEqual(
                                len(node.elts),
                                2,
                                f"Bare [sys.executable] list in {rel_str}:{node.lineno}",
                            )
                            second = node.elts[1]
                            self.assertTrue(
                                isinstance(second, ast.Constant) and second.value == "-B",
                                f"Category-A sys.executable launch missing '-B' in {rel_str}:{node.lineno}",
                            )


if __name__ == "__main__":
    unittest.main()
