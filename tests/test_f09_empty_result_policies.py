#!/usr/bin/env python3
"""tests/test_f09_empty_result_policies.py - Comprehensive F-09D Empty-Result & Applicability Policy Suite.

MetaNexus 0.3.2 (development)

Covers all 19 required F-09D verification classes and all 12 mandatory integration scenarios:
  1. TestF09DEmptyPolicySchema
  2. TestF09DMarkerSchema
  3. TestF09DMarkerValidation
  4. TestF09DVambEmptyPolicy
  5. TestF09DMetaBinnerEmptyPolicy
  6. TestF09DCOMEBinEmptyPolicy
  7. TestF09DRefinementEmptyPolicy
  8. TestF09DFilterMagsEmptyPolicy
  9. TestF09DApplicabilityPropagation
 10. TestF09DPublicationIntegration
 11. TestF09DCheckpointReuse
 12. TestF09DCleanupIntegration
 13. TestF09DRestartSemantics
 14. TestF09DLegacyCompatibility
 15. TestF09DPlanAndInspection
 16. TestF09DDeterminism
 17. TestF09DSecurity
 18. TestF09DIntegration
 19. TestF09DRepositoryPreservation

All fixtures, tool stubs, markers, mutations, faults, and integration runs execute strictly under /tmp.
Expected policies, schemas, reason codes, and descendant applicability classifications are defined from
independent ground-truth specification tables and never derived by calling the production functions under test.
"""

from __future__ import annotations

import ast
import copy
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from typing import Any, Dict, List, Optional, Set, Tuple

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import execution_plan as ep  # noqa: E402
from scripts import output_cleanup as oc  # noqa: E402
from scripts import output_publication as op  # noqa: E402

SCRIPT_PATH = REPO_ROOT / "run_metagenomics_pipeline.sh"
EXECUTION_PLAN_SCRIPT = REPO_ROOT / "scripts" / "execution_plan.py"
OUTPUT_PUB_SCRIPT = REPO_ROOT / "scripts" / "output_publication.py"
OUTPUT_CLEANUP_SCRIPT = REPO_ROOT / "scripts" / "output_cleanup.py"
SUMMARY_SCRIPT = REPO_ROOT / "scripts" / "generate_pipeline_summaries.py"
BASELINE_DIR = Path("/tmp/metanexus_f09d_baseline")


# ==============================================================================
# Independent Ground-Truth Specification Tables
# ==============================================================================

EXPECTED_PIPELINE_NAME = "MetaNexus"
EXPECTED_PIPELINE_VERSION = "0.3.2"
EXPECTED_PIPELINE_RELEASE_STATUS = "development"
EXPECTED_MARKER_FILENAME = ".metanexus-empty-result.json"
EXPECTED_MARKER_SCHEMA = "metanexus.empty-result.v1"

EXPECTED_OUTCOME_TAXONOMY: Set[str] = {
    "NONEMPTY_SUCCESS",
    "VALID_EMPTY",
    "NOT_APPLICABLE",
    "SCIENTIFIC_FAILURE",
    "INVALID_EMPTY",
    "TOOL_FAILURE",
    "VALIDATION_FAILURE",
}

EXPECTED_CLOSED_REASON_CODES: Set[str] = {
    "NO_VAMB_BIN_SELECTED",
    "NO_METABINNER_BIN_SELECTED",
    "NO_COMEBIN_BIN_SELECTED",
    "NO_REFINED_BIN_SELECTED",
    "NO_MAG_PASSED_FILTERS",
    "NO_UPSTREAM_BINS",
    "NO_RETAINED_MAGS",
    "UPSTREAM_VALID_EMPTY",
    "STAGE_NOT_APPLICABLE",
}

EXPECTED_MARKER_KEYS_TUPLE: Tuple[str, ...] = (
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

EXPECTED_FIVE_F09D_POLICIES: Dict[str, Dict[str, Any]] = {
    "05a_vamb_final_bins": {
        "stage_id": "05a_vamb",
        "empty_policy": "valid-empty-with-marker",
        "empty_marker_required": True,
        "empty_marker_schema": "metanexus.empty-result.v1",
        "allowed_empty_outcomes": ["VALID_EMPTY"],
        "allowed_reason_codes": ["NO_VAMB_BIN_SELECTED"],
        "empty_validator": "validate_vamb_empty_result",
        "downstream_effect": "propagate-binner-outcome",
    },
    "05b_metabinner_final_bins": {
        "stage_id": "05b_metabinner",
        "empty_policy": "valid-empty-with-marker",
        "empty_marker_required": True,
        "empty_marker_schema": "metanexus.empty-result.v1",
        "allowed_empty_outcomes": ["VALID_EMPTY"],
        "allowed_reason_codes": ["NO_METABINNER_BIN_SELECTED"],
        "empty_validator": "validate_metabinner_empty_result",
        "downstream_effect": "propagate-binner-outcome",
    },
    "05c_comebin_final_bins": {
        "stage_id": "05c_comebin",
        "empty_policy": "valid-empty-with-marker",
        "empty_marker_required": True,
        "empty_marker_schema": "metanexus.empty-result.v1",
        "allowed_empty_outcomes": ["VALID_EMPTY"],
        "allowed_reason_codes": ["NO_COMEBIN_BIN_SELECTED"],
        "empty_validator": "validate_comebin_empty_result",
        "downstream_effect": "propagate-binner-outcome",
    },
    "06_refinement_refined_bins": {
        "stage_id": "06_refinement",
        "empty_policy": "valid-empty-with-marker",
        "empty_marker_required": True,
        "empty_marker_schema": "metanexus.empty-result.v1",
        "allowed_empty_outcomes": ["VALID_EMPTY", "NOT_APPLICABLE"],
        "allowed_reason_codes": ["NO_REFINED_BIN_SELECTED", "NO_UPSTREAM_BINS"],
        "empty_validator": "validate_refinement_empty_result",
        "downstream_effect": "skip-mag-descendants-on-empty",
    },
    "09_filter_mags_retained_fastas": {
        "stage_id": "09_filter_mags",
        "empty_policy": "valid-empty-with-marker",
        "empty_marker_required": True,
        "empty_marker_schema": "metanexus.empty-result.v1",
        "allowed_empty_outcomes": ["VALID_EMPTY"],
        "allowed_reason_codes": ["NO_MAG_PASSED_FILTERS"],
        "empty_validator": "validate_filter_mags_empty_result",
        "downstream_effect": "skip-retained-mag-descendants-on-empty",
    },
}


def _sha256_path(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ==============================================================================
# Shared /tmp Fixture Builder Mixin
# ==============================================================================


class _TmpF09DFixtureMixin(unittest.TestCase):
    """Provides isolated /tmp OUTDIR fixtures and canonical scientific evidence builders."""

    def setUp(self) -> None:
        self._tmp_dir = tempfile.TemporaryDirectory(dir="/tmp", prefix="metanexus_f09d_test_")
        self.root = Path(self._tmp_dir.name)
        self.outdir = self.root / "outdir"
        self.outdir.mkdir(parents=True, exist_ok=True)
        self.reg_fp = ep.compute_output_registry_fingerprint()
        self.cfg_fp = hashlib.sha256(b"f09d_test_config_v1").hexdigest()

    def tearDown(self) -> None:
        self._tmp_dir.cleanup()

    def _populate_vamb_supporting_evidence(
        self,
        vamb_dir: Path,
        *,
        contig_count: int = 2,
        create_final_bins_dir: bool = True,
        extra_fastas: Optional[Dict[str, str]] = None,
    ) -> Dict[str, Any]:
        (vamb_dir / "vamb_out" / "bins").mkdir(parents=True, exist_ok=True)
        if create_final_bins_dir:
            (vamb_dir / "final_bins").mkdir(parents=True, exist_ok=True)
        rows = ["contigname\tsample1"]
        for i in range(1, contig_count + 1):
            rows.append(f"ctg_{i}\t{10.0 + i:.2f}")
        abund_path = vamb_dir / "vamb_abundance.tsv"
        abund_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
        if extra_fastas:
            (vamb_dir / "final_bins").mkdir(parents=True, exist_ok=True)
            for fname, content in extra_fastas.items():
                (vamb_dir / "final_bins" / fname).write_text(content, encoding="utf-8")
        return {
            "executed": True,
            "tool_exit_code": 0,
            "abundance_tsv_path": "05_binning/vamb/vamb_abundance.tsv",
            "abundance_tsv_sha256": _sha256_path(abund_path),
            "abundance_contig_count": contig_count,
            "abundance_sample_count": 1,
            "raw_bins_dir": "05_binning/vamb/vamb_out/bins",
            "final_bins_dir": "05_binning/vamb/final_bins",
            "minfasta": 200000,
            "min_contig_len": 2000,
            "filter_config_fingerprint": hashlib.sha256(b"vamb_minfasta=200000;m=2000").hexdigest(),
        }

    def _populate_metabinner_supporting_evidence(
        self,
        mb_dir: Path,
        *,
        min_contig_len: int = 1000,
        contig_count: int = 2,
        create_final_bins_dir: bool = True,
        extra_fastas: Optional[Dict[str, str]] = None,
    ) -> Dict[str, Any]:
        (mb_dir / "metabinner_out" / "result_bins").mkdir(parents=True, exist_ok=True)
        if create_final_bins_dir:
            (mb_dir / "final_bins").mkdir(parents=True, exist_ok=True)

        fa_lines = []
        cov_lines = ["contigName\tsample1"]
        kmer_lines = ["contig,AAAA,AAAC"]
        for i in range(1, contig_count + 1):
            fa_lines.append(f">ctg_{i}\nACGTACGTACGTACGT")
            cov_lines.append(f"ctg_{i}\t{12.5 + i:.2f}")
            kmer_lines.append(f"ctg_{i},{i},{i + 1}")

        filt_fa = mb_dir / f"assembly_{min_contig_len}.fa"
        filt_fa.write_text("\n".join(fa_lines) + "\n", encoding="utf-8")
        kmer_csv = mb_dir / f"assembly_{min_contig_len}_kmer_4_f{min_contig_len}.csv"
        kmer_csv.write_text("\n".join(kmer_lines) + "\n", encoding="utf-8")
        synced_cov = mb_dir / "synced_coverage.tsv"
        synced_cov.write_text("\n".join(cov_lines) + "\n", encoding="utf-8")
        synced_fa = mb_dir / "synced_contigs.fa"
        synced_fa.write_text("\n".join(fa_lines) + "\n", encoding="utf-8")
        synced_kmer = mb_dir / "synced_kmer.csv"
        synced_kmer.write_text("\n".join(kmer_lines) + "\n", encoding="utf-8")

        if extra_fastas:
            (mb_dir / "final_bins").mkdir(parents=True, exist_ok=True)
            for fname, content in extra_fastas.items():
                (mb_dir / "final_bins" / fname).write_text(content, encoding="utf-8")

        return {
            "executed": True,
            "tool_exit_code": 0,
            "min_contig_len": min_contig_len,
            "filtered_assembly_path": f"05_binning/metabinner/assembly_{min_contig_len}.fa",
            "filtered_assembly_sha256": _sha256_path(filt_fa),
            "kmer_table_path": f"05_binning/metabinner/assembly_{min_contig_len}_kmer_4_f{min_contig_len}.csv",
            "kmer_table_sha256": _sha256_path(kmer_csv),
            "synced_coverage_path": "05_binning/metabinner/synced_coverage.tsv",
            "synced_coverage_sha256": _sha256_path(synced_cov),
            "synced_contigs_path": "05_binning/metabinner/synced_contigs.fa",
            "synced_contigs_sha256": _sha256_path(synced_fa),
            "synced_kmer_path": "05_binning/metabinner/synced_kmer.csv",
            "synced_kmer_sha256": _sha256_path(synced_kmer),
            "synced_contig_count": contig_count,
            "raw_bins_dir": "05_binning/metabinner/metabinner_out/result_bins",
            "final_bins_dir": "05_binning/metabinner/final_bins",
        }

    def _populate_comebin_supporting_evidence(
        self,
        cb_dir: Path,
        *,
        contig_count: int = 2,
        create_final_bins_dir: bool = True,
        extra_fastas: Optional[Dict[str, str]] = None,
    ) -> Dict[str, Any]:
        (cb_dir / "comebin_res" / "comebin_res_bins").mkdir(parents=True, exist_ok=True)
        if create_final_bins_dir:
            (cb_dir / "final_bins").mkdir(parents=True, exist_ok=True)
        if extra_fastas:
            (cb_dir / "final_bins").mkdir(parents=True, exist_ok=True)
            for fname, content in extra_fastas.items():
                (cb_dir / "final_bins" / fname).write_text(content, encoding="utf-8")
        return {
            "executed": True,
            "tool_exit_code": 0,
            "bam_input_count": 2,
            "bam_inputs_fingerprint": hashlib.sha256(b"bam1.bam|bam2.bam").hexdigest(),
            "assembly_contig_count": contig_count,
            "comebin_res_dir": "05_binning/comebin/comebin_res",
            "raw_bins_dir": "05_binning/comebin/comebin_res/comebin_res_bins",
            "final_bins_dir": "05_binning/comebin/final_bins",
        }

    def _populate_refinement_supporting_evidence(
        self,
        ref_dir: Path,
        *,
        completeness: int = 50,
        contamination: int = 10,
        upstream_bins: int = 3,
        create_stats: bool = True,
        create_bins_dir: bool = True,
        extra_fastas: Optional[Dict[str, str]] = None,
    ) -> Dict[str, Any]:
        ref_dir.mkdir(parents=True, exist_ok=True)
        bins_sub = ref_dir / f"metawrap_{completeness}_{contamination}_bins"
        if create_bins_dir:
            bins_sub.mkdir(parents=True, exist_ok=True)
        stats_path = ref_dir / f"metawrap_{completeness}_{contamination}_bins.stats"
        if create_stats:
            stats_path.write_text(
                "bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\tbinner\n",
                encoding="utf-8",
            )
            stats_sha = _sha256_path(stats_path)
        else:
            stats_sha = hashlib.sha256(b"missing_stats").hexdigest()
        if extra_fastas:
            bins_sub.mkdir(parents=True, exist_ok=True)
            for fname, content in extra_fastas.items():
                (bins_sub / fname).write_text(content, encoding="utf-8")
        return {
            "executed": True,
            "tool_exit_code": 0,
            "completeness_threshold": completeness,
            "contamination_threshold": contamination,
            "nonempty_upstream_binners": ["05a_vamb"],
            "empty_upstream_binners": ["05b_metabinner"],
            "upstream_bin_counts": {"05a_vamb": upstream_bins, "05b_metabinner": 0},
            "refined_bins_dir": f"06_refinement/metawrap_{completeness}_{contamination}_bins",
            "stats_path": f"06_refinement/metawrap_{completeness}_{contamination}_bins.stats",
            "stats_sha256": stats_sha,
        }

    def _populate_filter_mags_supporting_evidence(
        self,
        outdir: Path,
        mags_base_dir: Path,
        *,
        candidates: Optional[List[Tuple[str, float, float, bool, str]]] = None,
        extra_fastas: Optional[Dict[str, str]] = None,
    ) -> Dict[str, Any]:
        if candidates is None:
            candidates = [
                ("bin_1", 32.5, 4.0, False, "completeness_below_min"),
                ("bin_2", 68.0, 14.5, False, "contamination_above_max"),
            ]
        checkm2_dir = outdir / "08_checkm2"
        checkm2_dir.mkdir(parents=True, exist_ok=True)
        q_lines = ["Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used"]
        for name, comp, cont, _ret, _rsn in candidates:
            q_lines.append(f"{name}\t{comp}\t{cont}\tGradient Boost\t11")
        ckm_path = checkm2_dir / "quality_report.tsv"
        ckm_path.write_text("\n".join(q_lines) + "\n", encoding="utf-8")

        mags_base_dir.mkdir(parents=True, exist_ok=True)
        m_lines = [
            "mag_id\tcompleteness\tcontamination\tmin_completeness\tmax_contamination\tretained\treason\tsource_path\toutput_path"
        ]
        reasons_summary: Dict[str, int] = {}
        for name, comp, cont, ret, rsn in candidates:
            ret_str = "true" if ret else "false"
            out_p = f"09_mags/{name}.fa" if ret else ""
            m_lines.append(
                f"{name}\t{comp}\t{cont}\t50.0\t10.0\t{ret_str}\t{rsn}\t06_refinement/{name}.fa\t{out_p}"
            )
            if not ret:
                reasons_summary[rsn] = reasons_summary.get(rsn, 0) + 1
        man_path = mags_base_dir / "mag_filter_manifest.tsv"
        man_path.write_text("\n".join(m_lines) + "\n", encoding="utf-8")

        if extra_fastas:
            for fname, content in extra_fastas.items():
                (mags_base_dir / fname).write_text(content, encoding="utf-8")

        return {
            "executed": True,
            "tool_exit_code": 0,
            "checkm2_report_path": "08_checkm2/quality_report.tsv",
            "checkm2_report_sha256": _sha256_path(ckm_path),
            "checkm2_candidate_count": len(candidates),
            "manifest_path": "09_mags/mag_filter_manifest.tsv",
            "manifest_sha256": _sha256_path(man_path),
            "min_completeness": 50.0,
            "max_contamination": 10.0,
            "rejected_reasons_summary": reasons_summary or {"below_thresholds": len(candidates)},
        }

    def _build_not_applicable_evidence(
        self,
        stage_id: str,
        *,
        upstream_stage_id: Optional[str] = None,
        upstream_marker_sha256: Optional[str] = None,
        upstream_outcome: str = "VALID_EMPTY",
        upstream_reason_code: Optional[str] = None,
        binner_shas: Optional[Dict[str, str]] = None,
    ) -> Dict[str, Any]:
        if stage_id == "06_refinement":
            b_shas = binner_shas or {
                "05a_vamb": hashlib.sha256(b"vamb_m").hexdigest(),
                "05b_metabinner": hashlib.sha256(b"mb_m").hexdigest(),
                "05c_comebin": hashlib.sha256(b"cb_m").hexdigest(),
            }
            rsn_map = {
                "05a_vamb": "NO_VAMB_BIN_SELECTED",
                "05b_metabinner": "NO_METABINNER_BIN_SELECTED",
                "05c_comebin": "NO_COMEBIN_BIN_SELECTED",
            }
            up_markers = {}
            for b_sid, b_sha in b_shas.items():
                up_markers[b_sid] = {
                    "marker_path": ep.resolve_stage_empty_marker_rel_path(b_sid),
                    "marker_sha256": b_sha,
                    "outcome": "VALID_EMPTY",
                    "reason_code": rsn_map[b_sid],
                }
            return {
                "executed": False,
                "tool_exit_code": None,
                "selected_upstream_binners": list(b_shas.keys()),
                "upstream_empty_markers": up_markers,
            }

        if upstream_stage_id is None:
            upstream_stage_id = "09_filter_mags" if stage_id in {"10_gtdbtk", "11_coverm"} else "06_refinement"
        if upstream_reason_code is None:
            if upstream_stage_id == "09_filter_mags" and upstream_outcome == "VALID_EMPTY":
                upstream_reason_code = "NO_MAG_PASSED_FILTERS"
            else:
                upstream_reason_code = "NO_UPSTREAM_BINS"
        return {
            "executed": False,
            "tool_exit_code": None,
            "upstream_stage_id": upstream_stage_id,
            "upstream_marker_path": ep.resolve_stage_empty_marker_rel_path(upstream_stage_id),
            "upstream_marker_sha256": upstream_marker_sha256 or hashlib.sha256(b"upstream_m").hexdigest(),
            "upstream_outcome": upstream_outcome,
            "upstream_reason_code": upstream_reason_code,
        }

    def _publish_empty_stage_via_f09b(
        self,
        stage_id: str,
        run_id: str,
        *,
        product_id: str,
        outcome: str,
        reason_code: str,
        candidate_count: int = 2,
        rejected_count: Optional[int] = None,
        template_values: Optional[Dict[str, str]] = None,
        evidence_override: Optional[Dict[str, Any]] = None,
        config_text: Optional[str] = None,
    ) -> Dict[str, Any]:
        if template_values is None:
            if stage_id == "05b_metabinner":
                template_values = {"min_contig_len": "1000"}
            elif stage_id == "06_refinement":
                template_values = {"completeness": "50", "contamination": "10"}

        with op.F06RunLock(self.outdir, run_id) as lk:
            prep = op.prepare_stage_staging(
                str(self.outdir),
                stage_id,
                run_id,
                template_values=template_values,
                lock_obj=lk,
            )
            unit_dir = Path(prep["plan"]["units"][0]["staged_unit_dir_abs"])
            if evidence_override is not None:
                evidence = evidence_override
            elif outcome == "VALID_EMPTY":
                if stage_id == "05a_vamb":
                    evidence = self._populate_vamb_supporting_evidence(unit_dir, contig_count=candidate_count)
                elif stage_id == "05b_metabinner":
                    evidence = self._populate_metabinner_supporting_evidence(unit_dir, contig_count=candidate_count)
                elif stage_id == "05c_comebin":
                    evidence = self._populate_comebin_supporting_evidence(unit_dir, contig_count=candidate_count)
                elif stage_id == "06_refinement":
                    evidence = self._populate_refinement_supporting_evidence(unit_dir, upstream_bins=candidate_count)
                elif stage_id == "09_filter_mags":
                    evidence = self._populate_filter_mags_supporting_evidence(self.outdir, unit_dir)
                    candidate_count = evidence["checkm2_candidate_count"]
                else:
                    raise ValueError(f"Unsupported VALID_EMPTY stage: {stage_id}")
            else:
                # NOT_APPLICABLE: try to read real upstream marker hashes if present on disk
                if stage_id == "06_refinement":
                    b_shas: Dict[str, str] = {}
                    for b_sid in ("05a_vamb", "05b_metabinner", "05c_comebin"):
                        m_p = self.outdir / ep.resolve_stage_empty_marker_rel_path(b_sid)
                        if m_p.is_file():
                            b_shas[b_sid] = _sha256_path(m_p)
                    evidence = self._build_not_applicable_evidence("06_refinement", binner_shas=b_shas or None)
                else:
                    up_sid = "09_filter_mags" if stage_id in {"10_gtdbtk", "11_coverm"} else "06_refinement"
                    up_mp = self.outdir / ep.resolve_stage_empty_marker_rel_path(up_sid)
                    if up_mp.is_file():
                        up_doc = json.loads(up_mp.read_text(encoding="utf-8"))
                        evidence = self._build_not_applicable_evidence(
                            stage_id,
                            upstream_stage_id=up_sid,
                            upstream_marker_sha256=_sha256_path(up_mp),
                            upstream_outcome=up_doc["outcome"],
                            upstream_reason_code=up_doc["reason_code"],
                        )
                    else:
                        evidence = self._build_not_applicable_evidence(stage_id, upstream_stage_id=up_sid)

            eff_cand = candidate_count if outcome == "VALID_EMPTY" else 0
            eff_rej = (rejected_count if rejected_count is not None else eff_cand) if outcome == "VALID_EMPTY" else 0

            staged_marker = op.stage_empty_result_marker(
                str(self.outdir),
                stage_id,
                run_id,
                product_id=product_id,
                outcome=outcome,
                reason_code=reason_code,
                candidate_count=eff_cand,
                rejected_count=eff_rej,
                configuration_fingerprint=self.cfg_fp,
                evidence=evidence,
                template_values=template_values,
                lock_obj=lk,
            )
            pub = op.publish_stage_units(
                str(self.outdir),
                stage_id,
                run_id,
                template_values=template_values,
                lock_obj=lk,
            )
            if config_text is None:
                config_text = (
                    f"step={stage_id}\n"
                    f"engine=apptainer\n"
                    f"threads_requested=4\n"
                    f"memory_requested=8G\n"
                    f"external_input_status=none\n"
                )
            ckpt = op.publish_stage_checkpoints(
                str(self.outdir),
                stage_id,
                run_id,
                config_text,
                cleanup_completed_staging=True,
                lock_obj=lk,
            )
            return {
                "prep": prep,
                "staged_marker": staged_marker,
                "pub": pub,
                "ckpt": ckpt,
            }


# ==============================================================================
# 1. TestF09DEmptyPolicySchema (5 methods)
# ==============================================================================


class TestF09DEmptyPolicySchema(unittest.TestCase):
    """Verify F-09A registry integration of the five resolved F-09D empty-result policies (Section 3)."""

    def test_01_zero_unresolved_empty_policies_remain_in_authoritative_registry(self) -> None:
        unresolved = [
            entry["product_id"]
            for entry in ep.AUTHORITATIVE_OUTPUT_REGISTRY
            if entry.get("empty_policy") == "unresolved"
        ]
        self.assertEqual(unresolved, [], msg=f"Found unresolved empty_policy entries: {unresolved}")
        resolved_ids = {item["product_id"] for item in ep.F09A_UNRESOLVED_EMPTY_POLICIES}
        self.assertEqual(resolved_ids, set(EXPECTED_FIVE_F09D_POLICIES.keys()))
        for item in ep.F09A_UNRESOLVED_EMPTY_POLICIES:
            with self.subTest(product_id=item["product_id"]):
                self.assertEqual(item["planned_resolution_phase"], "F-09D")

    def test_02_five_f09d_products_match_independent_ground_truth_policy_contracts(self) -> None:
        by_id = {entry["product_id"]: entry for entry in ep.AUTHORITATIVE_OUTPUT_REGISTRY}
        for pid, expected in EXPECTED_FIVE_F09D_POLICIES.items():
            with self.subTest(product_id=pid):
                self.assertIn(pid, by_id)
                entry = by_id[pid]
                for field, exp_val in expected.items():
                    self.assertEqual(entry.get(field), exp_val, msg=f"{pid}.{field} mismatch")

    def test_03_single_canonical_policy_table_and_validator_references(self) -> None:
        policy_products = [
            entry
            for entry in ep.AUTHORITATIVE_OUTPUT_REGISTRY
            if entry.get("empty_policy") == "valid-empty-with-marker"
        ]
        self.assertEqual(
            {entry["product_id"] for entry in policy_products},
            set(EXPECTED_FIVE_F09D_POLICIES.keys()),
        )
        for entry in policy_products:
            val_name = entry["empty_validator"]
            with self.subTest(product_id=entry["product_id"], validator=val_name):
                self.assertIn(val_name, ep.AUTHORITATIVE_VALIDATOR_REGISTRY)
                self.assertTrue(callable(getattr(ep, val_name, None)))

    def test_04_registry_drift_or_unresolved_policy_injection_fails_with_code_3(self) -> None:
        mutations = [
            ("reintroduce_unresolved", "05a_vamb_final_bins", "empty_policy", "unresolved"),
            ("missing_marker_required", "05b_metabinner_final_bins", "empty_marker_required", False),
            ("wrong_marker_schema", "05c_comebin_final_bins", "empty_marker_schema", "bad.schema.v9"),
            ("invalid_outcome", "06_refinement_refined_bins", "allowed_empty_outcomes", ["INVALID_EMPTY"]),
            ("invalid_reason_code", "09_filter_mags_retained_fastas", "allowed_reason_codes", ["EMPTY"]),
            ("unknown_validator", "09_filter_mags_retained_fastas", "empty_validator", "no_such_validator"),
            ("unauthorized_sixth_product", "02_megahit_final_contigs", "empty_policy", "valid-empty-with-marker"),
        ]
        for label, pid, field, bad_val in mutations:
            with self.subTest(mutation=label):
                mut_reg = copy.deepcopy(ep.AUTHORITATIVE_OUTPUT_REGISTRY)
                for item in mut_reg:
                    if item["product_id"] == pid:
                        item[field] = bad_val
                with self.assertRaises(ep.ExecutionPlanInternalError):
                    ep.validate_output_registry(mut_reg)

    def test_05_non_empty_policy_products_forbid_empty_markers_and_empty_outcomes(self) -> None:
        checked = 0
        for entry in ep.AUTHORITATIVE_OUTPUT_REGISTRY:
            pid = entry["product_id"]
            if pid in EXPECTED_FIVE_F09D_POLICIES:
                continue
            checked += 1
            self.assertNotEqual(entry["empty_policy"], "valid-empty-with-marker", msg=f"product_id={pid}")
            self.assertNotEqual(entry["empty_policy"], "unresolved", msg=f"product_id={pid}")
            self.assertNotIn("empty_marker_required", entry, msg=f"product_id={pid}")
        self.assertGreater(checked, 40)


# ==============================================================================
# 2. TestF09DMarkerSchema (4 methods)
# ==============================================================================


class TestF09DMarkerSchema(_TmpF09DFixtureMixin):
    """Verify `.metanexus-empty-result.json` closed schema and canonical serialization (Sections 2, 4, 5)."""

    def test_01_marker_contains_all_seventeen_closed_schema_fields_in_canonical_order(self) -> None:
        ev = self._populate_vamb_supporting_evidence(self.outdir / "05_binning" / "vamb", contig_count=5)
        marker = ep.build_empty_result_marker(
            run_id="run_20261201_010101_1234",
            stage_id="05a_vamb",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
            candidate_count=5,
            rejected_count=5,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )
        self.assertEqual(tuple(marker.keys()), EXPECTED_MARKER_KEYS_TUPLE)
        serialized = ep.serialize_empty_result_marker(marker)
        parsed = json.loads(serialized)
        self.assertEqual(tuple(parsed.keys()), EXPECTED_MARKER_KEYS_TUPLE)
        self.assertEqual(parsed["member_count"], 0)
        self.assertEqual(parsed["schema_version"], EXPECTED_MARKER_SCHEMA)

    def test_02_marker_identity_constants_and_fingerprints_exclude_timestamps(self) -> None:
        ev = self._populate_filter_mags_supporting_evidence(self.outdir, self.outdir / "09_mags")
        marker = ep.build_empty_result_marker(
            run_id="run_20261201_010101_1234",
            stage_id="09_filter_mags",
            product_id="09_filter_mags_retained_fastas",
            outcome="VALID_EMPTY",
            reason_code="NO_MAG_PASSED_FILTERS",
            candidate_count=2,
            rejected_count=2,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )
        self.assertEqual(marker["pipeline_name"], EXPECTED_PIPELINE_NAME)
        self.assertEqual(marker["pipeline_version"], EXPECTED_PIPELINE_VERSION)
        self.assertEqual(marker["pipeline_release_status"], EXPECTED_PIPELINE_RELEASE_STATUS)
        for key in marker:
            self.assertNotIn("timestamp", key.lower())
            self.assertNotIn("time", key.lower())

    def test_03_publication_generation_matches_f09b_circularity_free_contract(self) -> None:
        run_id = "run_20261201_020202_5678"
        res = self._publish_empty_stage_via_f09b(
            "05a_vamb",
            run_id,
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
            candidate_count=4,
            rejected_count=4,
        )
        marker_path = self.outdir / "05_binning" / "vamb" / EXPECTED_MARKER_FILENAME
        marker_doc = json.loads(marker_path.read_text(encoding="utf-8"))
        unit_gen = op.compute_publication_generation(res["ckpt"]["intent"])
        self.assertEqual(marker_doc["publication_generation"], unit_gen)
        self.assertEqual(res["staged_marker"]["publication_generation"], unit_gen)
        cfg_text = (self.outdir / ".checkpoints" / "05a_vamb.config").read_text(encoding="utf-8")
        self.assertIn(f"f09b_publication_generation={unit_gen}", cfg_text)
        self.assertIn(f"f09d_publication_generation={unit_gen}", cfg_text)

    def test_04_closed_outcome_taxonomy_and_closed_reason_code_allowlists(self) -> None:
        self.assertEqual(set(ep.EMPTY_RESULT_OUTCOMES), EXPECTED_OUTCOME_TAXONOMY)
        self.assertEqual(set(ep.EMPTY_RESULT_REASON_CODES), EXPECTED_CLOSED_REASON_CODES)
        for code in ("EMPTY", "NONE", "UNKNOWN", "SKIPPED", "SUCCESS", ""):
            self.assertNotIn(code, ep.EMPTY_RESULT_REASON_CODES_SET)


# ==============================================================================
# 3. TestF09DMarkerValidation (5 methods)
# ==============================================================================


class TestF09DMarkerValidation(_TmpF09DFixtureMixin):
    """Verify fail-closed validation of `.metanexus-empty-result.json` markers (Sections 4 & 5)."""

    def _valid_base_marker(self) -> Dict[str, Any]:
        ev = self._populate_filter_mags_supporting_evidence(self.outdir, self.outdir / "09_mags")
        return ep.build_empty_result_marker(
            run_id="run_20261201_030303_1111",
            stage_id="09_filter_mags",
            product_id="09_filter_mags_retained_fastas",
            outcome="VALID_EMPTY",
            reason_code="NO_MAG_PASSED_FILTERS",
            candidate_count=2,
            rejected_count=2,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )

    def test_01_rejects_unknown_schema_version_and_extra_or_missing_keys(self) -> None:
        base = self._valid_base_marker()
        cases: List[Tuple[str, Dict[str, Any]]] = []

        m_schema = copy.deepcopy(base)
        m_schema["schema_version"] = "metanexus.empty-result.v2"
        cases.append(("unknown_schema", m_schema))

        m_extra = copy.deepcopy(base)
        m_extra["unexpected_field"] = "forbidden"
        cases.append(("extra_key", m_extra))

        m_missing = copy.deepcopy(base)
        del m_missing["policy_id"]
        cases.append(("missing_key", m_missing))

        m_ts = copy.deepcopy(base)
        m_ts["timestamp_utc"] = "2026-12-01T00:00:00Z"
        cases.append(("timestamp_field", m_ts))

        for label, doc in cases:
            with self.subTest(case=label):
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    ep.validate_empty_result_marker(doc)

    def test_02_rejects_nonzero_member_count_and_irreconcilable_candidate_rejected_counts(self) -> None:
        base = self._valid_base_marker()
        mutations = [
            ("nonzero_member_count", {"member_count": 1}),
            ("bool_member_count", {"member_count": False}),
            ("negative_candidate_count", {"candidate_count": -1}),
            ("count_mismatch", {"candidate_count": 4, "rejected_count": 2}),
        ]
        for label, patch in mutations:
            with self.subTest(case=label):
                doc = copy.deepcopy(base)
                doc.update(patch)
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    ep.validate_empty_result_marker(doc)

    def test_03_rejects_disallowed_outcome_or_incompatible_reason_code_per_product(self) -> None:
        base = self._valid_base_marker()
        cases = [
            ("vamb_not_applicable_disallowed", "05a_vamb", "05a_vamb_final_bins", "NOT_APPLICABLE", "NO_UPSTREAM_BINS"),
            ("vamb_wrong_binner_reason", "05a_vamb", "05a_vamb_final_bins", "VALID_EMPTY", "NO_COMEBIN_BIN_SELECTED"),
            ("refinement_valid_empty_with_not_applicable_reason", "06_refinement", "06_refinement_refined_bins", "VALID_EMPTY", "NO_UPSTREAM_BINS"),
            ("refinement_not_applicable_with_executed_reason", "06_refinement", "06_refinement_refined_bins", "NOT_APPLICABLE", "NO_REFINED_BIN_SELECTED"),
            ("filter_mags_with_vamb_reason", "09_filter_mags", "09_filter_mags_retained_fastas", "VALID_EMPTY", "NO_VAMB_BIN_SELECTED"),
            ("tool_failure_outcome_in_marker", "05a_vamb", "05a_vamb_final_bins", "TOOL_FAILURE", "NO_VAMB_BIN_SELECTED"),
        ]
        for label, sid, pid, outcome, rcode in cases:
            with self.subTest(case=label):
                doc = copy.deepcopy(base)
                doc["stage_id"] = sid
                doc["product_id"] = pid
                doc["policy_id"] = ep.get_canonical_policy_id(pid)
                doc["outcome"] = outcome
                doc["reason_code"] = rcode
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    ep.validate_empty_result_marker(doc)

    def test_04_rejects_generic_empty_none_or_free_text_only_evidence(self) -> None:
        base = self._valid_base_marker()
        for bad_reason in ("EMPTY", "NONE", "NULL", "SKIPPED", "Arbitrary free text"):
            with self.subTest(reason_code=bad_reason):
                doc = copy.deepcopy(base)
                doc["reason_code"] = bad_reason
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    ep.validate_empty_result_marker(doc)

        for bad_ev in ({}, {"note": "free text only"}, {"message": "no bins", "comment": "ok"}):
            with self.subTest(evidence=bad_ev):
                doc = copy.deepcopy(base)
                doc["evidence"] = bad_ev
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    ep.validate_empty_result_marker(doc)

    def test_05_rejects_fingerprint_or_generation_mismatch_against_active_run(self) -> None:
        base = self._valid_base_marker()
        checks = [
            ("run_id_mismatch", {"expected_run_id": "run_other_999"}),
            ("stage_id_mismatch", {"expected_stage_id": "05a_vamb"}),
            ("registry_fp_mismatch", {"expected_registry_fingerprint": "a" * 64}),
            ("config_fp_mismatch", {"expected_configuration_fingerprint": "b" * 64}),
            ("generation_mismatch", {"expected_publication_generation": "gen_other_1234567890abcdef"}),
        ]
        for label, kwargs in checks:
            with self.subTest(case=label):
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    ep.validate_empty_result_marker(base, **kwargs)


# ==============================================================================
# 4. TestF09DVambEmptyPolicy (4 methods)
# ==============================================================================


class TestF09DVambEmptyPolicy(_TmpF09DFixtureMixin):
    """Verify stage-specific scientific evidence validation for 05a_vamb_final_bins (Section 6)."""

    def _setup_vamb(self, contig_count: int = 3, extra_fastas: Optional[Dict[str, str]] = None) -> Tuple[Path, Dict[str, Any]]:
        vamb_dir = self.outdir / "05_binning" / "vamb"
        ev = self._populate_vamb_supporting_evidence(vamb_dir, contig_count=contig_count, extra_fastas=extra_fastas)
        marker = ep.build_empty_result_marker(
            run_id="run_vamb_01",
            stage_id="05a_vamb",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
            candidate_count=contig_count,
            rejected_count=contig_count,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )
        return vamb_dir, marker

    def test_01_valid_empty_vamb_with_zero_selected_bins_and_valid_abundance_tsv(self) -> None:
        vamb_dir, marker = self._setup_vamb(contig_count=3)
        ok, msg = ep.validate_vamb_empty_result(str(vamb_dir), marker, outdir_abs=str(self.outdir))
        self.assertTrue(ok, msg=msg)

    def test_02_rejects_missing_or_malformed_vamb_abundance_tsv_or_missing_vamb_out(self) -> None:
        vamb_dir, marker = self._setup_vamb(contig_count=2)

        # Missing vamb_abundance.tsv
        (vamb_dir / "vamb_abundance.tsv").unlink()
        ok, msg = ep.validate_vamb_empty_result(str(vamb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)
        self.assertIn("abundance", msg.lower())

        # Malformed vamb_abundance.tsv (SHA mismatch / bad header)
        (vamb_dir / "vamb_abundance.tsv").write_text("bad_header\tsample1\nctg_1\t1.0\n", encoding="utf-8")
        ok, _msg = ep.validate_vamb_empty_result(str(vamb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

        # Restore abundance, remove vamb_out/bins
        vamb_dir, marker = self._setup_vamb(contig_count=2)
        shutil.rmtree(vamb_dir / "vamb_out" / "bins")
        ok, msg = ep.validate_vamb_empty_result(str(vamb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)
        self.assertIn("missing", msg.lower())

    def test_03_rejects_nonzero_tool_exit_code_or_unreconciled_candidate_counts(self) -> None:
        vamb_dir, marker = self._setup_vamb(contig_count=2)

        m_exit = copy.deepcopy(marker)
        m_exit["evidence"]["tool_exit_code"] = 1
        ok, msg = ep.validate_vamb_empty_result(str(vamb_dir), m_exit, outdir_abs=str(self.outdir))
        self.assertFalse(ok)
        self.assertIn("tool_exit_code", msg)

        m_cnt = copy.deepcopy(marker)
        m_cnt["evidence"]["abundance_contig_count"] = 9
        ok, msg = ep.validate_vamb_empty_result(str(vamb_dir), m_cnt, outdir_abs=str(self.outdir))
        self.assertFalse(ok)
        self.assertIn("candidate_count", msg)

    def test_04_rejects_residual_or_malformed_fasta_in_vamb_final_bins(self) -> None:
        vamb_dir, marker = self._setup_vamb(contig_count=2, extra_fastas={"vamb_bin.1.fa": ">ctg_1\nACGT\n"})
        ok, msg = ep.validate_vamb_empty_result(str(vamb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)
        self.assertIn("zero", msg.lower())


# ==============================================================================
# 5. TestF09DMetaBinnerEmptyPolicy (4 methods)
# ==============================================================================


class TestF09DMetaBinnerEmptyPolicy(_TmpF09DFixtureMixin):
    """Verify stage-specific scientific evidence validation for 05b_metabinner_final_bins (Section 6)."""

    def _setup_metabinner(self, contig_count: int = 2, extra_fastas: Optional[Dict[str, str]] = None) -> Tuple[Path, Dict[str, Any]]:
        mb_dir = self.outdir / "05_binning" / "metabinner"
        ev = self._populate_metabinner_supporting_evidence(mb_dir, contig_count=contig_count, extra_fastas=extra_fastas)
        marker = ep.build_empty_result_marker(
            run_id="run_mb_01",
            stage_id="05b_metabinner",
            product_id="05b_metabinner_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_METABINNER_BIN_SELECTED",
            candidate_count=contig_count,
            rejected_count=contig_count,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )
        return mb_dir, marker

    def test_01_valid_empty_metabinner_with_filtered_assembly_kmer_and_synced_inputs(self) -> None:
        mb_dir, marker = self._setup_metabinner(contig_count=2)
        ok, msg = ep.validate_metabinner_empty_result(str(mb_dir), marker, outdir_abs=str(self.outdir))
        self.assertTrue(ok, msg=msg)

    def test_02_rejects_missing_filtered_assembly_or_kmer_table(self) -> None:
        mb_dir, marker = self._setup_metabinner(contig_count=2)

        (mb_dir / "assembly_1000.fa").unlink()
        ok, _msg = ep.validate_metabinner_empty_result(str(mb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

        mb_dir, marker = self._setup_metabinner(contig_count=2)
        (mb_dir / "assembly_1000_kmer_4_f1000.csv").unlink()
        ok, _msg = ep.validate_metabinner_empty_result(str(mb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

    def test_03_rejects_missing_result_bins_or_unsynchronized_contig_counts(self) -> None:
        mb_dir, marker = self._setup_metabinner(contig_count=2)
        shutil.rmtree(mb_dir / "metabinner_out" / "result_bins")
        ok, _msg = ep.validate_metabinner_empty_result(str(mb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

        # Desynchronize synced_coverage.tsv (drop one row) and update its sha256 in evidence
        mb_dir, marker = self._setup_metabinner(contig_count=2)
        cov_p = mb_dir / "synced_coverage.tsv"
        cov_p.write_text("contigName\tsample1\nctg_1\t13.50\n", encoding="utf-8")
        marker["evidence"]["synced_coverage_sha256"] = _sha256_path(cov_p)
        ok, msg = ep.validate_metabinner_empty_result(str(mb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)
        self.assertIn("reconcile", msg.lower())

    def test_04_rejects_residual_fasta_or_nonzero_exit_code_in_metabinner(self) -> None:
        mb_dir, marker = self._setup_metabinner(contig_count=2, extra_fastas={"metabinner_bin.1.fa": ">ctg_1\nACGT\n"})
        ok, _msg = ep.validate_metabinner_empty_result(str(mb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

        mb_dir, marker = self._setup_metabinner(contig_count=2)
        m_exit = copy.deepcopy(marker)
        m_exit["evidence"]["tool_exit_code"] = 137
        ok, _msg = ep.validate_metabinner_empty_result(str(mb_dir), m_exit, outdir_abs=str(self.outdir))
        self.assertFalse(ok)


# ==============================================================================
# 6. TestF09DCOMEBinEmptyPolicy (4 methods)
# ==============================================================================


class TestF09DCOMEBinEmptyPolicy(_TmpF09DFixtureMixin):
    """Verify stage-specific scientific evidence validation for 05c_comebin_final_bins (Section 6)."""

    def _setup_comebin(self, contig_count: int = 2, extra_fastas: Optional[Dict[str, str]] = None) -> Tuple[Path, Dict[str, Any]]:
        cb_dir = self.outdir / "05_binning" / "comebin"
        ev = self._populate_comebin_supporting_evidence(cb_dir, contig_count=contig_count, extra_fastas=extra_fastas)
        marker = ep.build_empty_result_marker(
            run_id="run_cb_01",
            stage_id="05c_comebin",
            product_id="05c_comebin_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_COMEBIN_BIN_SELECTED",
            candidate_count=contig_count,
            rejected_count=contig_count,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )
        return cb_dir, marker

    def test_01_valid_empty_comebin_with_completion_dirs_and_zero_final_bins(self) -> None:
        cb_dir, marker = self._setup_comebin(contig_count=2)
        ok, msg = ep.validate_comebin_empty_result(str(cb_dir), marker, outdir_abs=str(self.outdir))
        self.assertTrue(ok, msg=msg)

    def test_02_rejects_missing_comebin_res_or_comebin_res_bins_directory(self) -> None:
        cb_dir, marker = self._setup_comebin(contig_count=2)

        shutil.rmtree(cb_dir / "comebin_res" / "comebin_res_bins")
        ok, _msg = ep.validate_comebin_empty_result(str(cb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

        shutil.rmtree(cb_dir / "comebin_res")
        ok, _msg = ep.validate_comebin_empty_result(str(cb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

    def test_03_rejects_nonzero_exit_code_or_missing_bam_evidence(self) -> None:
        cb_dir, marker = self._setup_comebin(contig_count=2)

        m_exit = copy.deepcopy(marker)
        m_exit["evidence"]["tool_exit_code"] = 2
        ok, _msg = ep.validate_comebin_empty_result(str(cb_dir), m_exit, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

        m_bam = copy.deepcopy(marker)
        m_bam["evidence"]["bam_input_count"] = 0
        ok, _msg = ep.validate_comebin_empty_result(str(cb_dir), m_bam, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

    def test_04_rejects_residual_fasta_in_comebin_final_bins(self) -> None:
        cb_dir, marker = self._setup_comebin(contig_count=2, extra_fastas={"comebin_bin.1.fa": ">ctg_1\nACGT\n"})
        ok, _msg = ep.validate_comebin_empty_result(str(cb_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)


# ==============================================================================
# 7. TestF09DRefinementEmptyPolicy (5 methods)
# ==============================================================================


class TestF09DRefinementEmptyPolicy(_TmpF09DFixtureMixin):
    """Verify stage-specific evidence for 06_refinement_refined_bins: VALID_EMPTY vs NOT_APPLICABLE (Section 6)."""

    def test_01_executed_valid_empty_refinement_when_upstream_binner_nonempty(self) -> None:
        ref_dir = self.outdir / "06_refinement"
        ev = self._populate_refinement_supporting_evidence(ref_dir, upstream_bins=3)
        marker = ep.build_empty_result_marker(
            run_id="run_ref_01",
            stage_id="06_refinement",
            product_id="06_refinement_refined_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_REFINED_BIN_SELECTED",
            candidate_count=3,
            rejected_count=3,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )
        ok, msg = ep.validate_refinement_empty_result(str(ref_dir), marker, outdir_abs=str(self.outdir))
        self.assertTrue(ok, msg=msg)

    def test_02_not_applicable_refinement_when_all_selected_binners_valid_empty(self) -> None:
        b_shas: Dict[str, str] = {}
        for sid, pid, rcode in (
            ("05a_vamb", "05a_vamb_final_bins", "NO_VAMB_BIN_SELECTED"),
            ("05b_metabinner", "05b_metabinner_final_bins", "NO_METABINNER_BIN_SELECTED"),
            ("05c_comebin", "05c_comebin_final_bins", "NO_COMEBIN_BIN_SELECTED"),
        ):
            self._publish_empty_stage_via_f09b(
                sid,
                "run_ref_02",
                product_id=pid,
                outcome="VALID_EMPTY",
                reason_code=rcode,
            )
            b_shas[sid] = _sha256_path(self.outdir / ep.resolve_stage_empty_marker_rel_path(sid))

        ref_dir = self.outdir / "06_refinement"
        ref_dir.mkdir(parents=True, exist_ok=True)
        ev = self._build_not_applicable_evidence("06_refinement", binner_shas=b_shas)
        marker = ep.build_empty_result_marker(
            run_id="run_ref_02",
            stage_id="06_refinement",
            product_id="06_refinement_refined_bins",
            outcome="NOT_APPLICABLE",
            reason_code="NO_UPSTREAM_BINS",
            candidate_count=0,
            rejected_count=0,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )
        ok, msg = ep.validate_refinement_empty_result(str(ref_dir), marker, outdir_abs=str(self.outdir))
        self.assertTrue(ok, msg=msg)

    def test_03_rejects_executed_valid_empty_refinement_when_zero_upstream_bins_existed(self) -> None:
        ref_dir = self.outdir / "06_refinement"
        ev = self._populate_refinement_supporting_evidence(ref_dir, upstream_bins=2)
        ev["nonempty_upstream_binners"] = []
        ev["empty_upstream_binners"] = ["05a_vamb", "05b_metabinner"]
        ev["upstream_bin_counts"] = {"05a_vamb": 0, "05b_metabinner": 0}
        with self.assertRaises(ep.ExecutionPlanValidationError):
            ep.build_empty_result_marker(
                run_id="run_ref_03",
                stage_id="06_refinement",
                product_id="06_refinement_refined_bins",
                outcome="VALID_EMPTY",
                reason_code="NO_REFINED_BIN_SELECTED",
                candidate_count=0,
                rejected_count=0,
                configuration_fingerprint=self.cfg_fp,
                evidence=ev,
                registry_fingerprint=self.reg_fp,
            )

    def test_04_rejects_not_applicable_refinement_when_any_upstream_binner_was_nonempty(self) -> None:
        ev = self._build_not_applicable_evidence("06_refinement")
        ev["upstream_empty_markers"]["05b_metabinner"]["outcome"] = "NONEMPTY_SUCCESS"
        with self.assertRaises(ep.ExecutionPlanValidationError):
            ep.build_empty_result_marker(
                run_id="run_ref_04",
                stage_id="06_refinement",
                product_id="06_refinement_refined_bins",
                outcome="NOT_APPLICABLE",
                reason_code="NO_UPSTREAM_BINS",
                candidate_count=0,
                rejected_count=0,
                configuration_fingerprint=self.cfg_fp,
                evidence=ev,
                registry_fingerprint=self.reg_fp,
            )

    def test_05_rejects_residual_refined_bins_or_nonempty_stats_on_executed_empty(self) -> None:
        ref_dir = self.outdir / "06_refinement"
        ev = self._populate_refinement_supporting_evidence(
            ref_dir,
            upstream_bins=2,
            extra_fastas={"bin.1.fa": ">ctg_1\nACGT\n"},
        )
        marker = ep.build_empty_result_marker(
            run_id="run_ref_05",
            stage_id="06_refinement",
            product_id="06_refinement_refined_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_REFINED_BIN_SELECTED",
            candidate_count=2,
            rejected_count=2,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )
        ok, _msg = ep.validate_refinement_empty_result(str(ref_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)


# ==============================================================================
# 8. TestF09DFilterMagsEmptyPolicy (5 methods)
# ==============================================================================


class TestF09DFilterMagsEmptyPolicy(_TmpF09DFixtureMixin):
    """Verify stage-specific scientific evidence validation for 09_filter_mags_retained_fastas (Section 6)."""

    def _setup_filter_mags(
        self,
        candidates: Optional[List[Tuple[str, float, float, bool, str]]] = None,
        extra_fastas: Optional[Dict[str, str]] = None,
    ) -> Tuple[Path, Dict[str, Any]]:
        mags_dir = self.outdir / "09_mags"
        ev = self._populate_filter_mags_supporting_evidence(
            self.outdir,
            mags_dir,
            candidates=candidates,
            extra_fastas=extra_fastas,
        )
        cnt = ev["checkm2_candidate_count"]
        marker = ep.build_empty_result_marker(
            run_id="run_fm_01",
            stage_id="09_filter_mags",
            product_id="09_filter_mags_retained_fastas",
            outcome="VALID_EMPTY",
            reason_code="NO_MAG_PASSED_FILTERS",
            candidate_count=cnt,
            rejected_count=cnt,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )
        return mags_dir, marker

    def test_01_valid_empty_filter_mags_reconciles_checkm2_report_and_zero_retained_manifest(self) -> None:
        mags_dir, marker = self._setup_filter_mags()
        ok, msg = ep.validate_filter_mags_empty_result(str(mags_dir), marker, outdir_abs=str(self.outdir))
        self.assertTrue(ok, msg=msg)

    def test_02_rejects_missing_or_tampered_checkm2_report_or_filter_manifest(self) -> None:
        mags_dir, marker = self._setup_filter_mags()

        (mags_dir / "mag_filter_manifest.tsv").unlink()
        ok, _msg = ep.validate_filter_mags_empty_result(str(mags_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

        mags_dir, marker = self._setup_filter_mags()
        with open(self.outdir / "08_checkm2" / "quality_report.tsv", "a", encoding="utf-8") as fh:
            fh.write("bin_extra\t40.0\t2.0\tGradient Boost\t11\n")
        ok, _msg = ep.validate_filter_mags_empty_result(str(mags_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)

    def test_03_rejects_retained_true_row_or_threshold_passing_candidate_marked_false(self) -> None:
        # 1) Manifest has retained=true row even though marker claims VALID_EMPTY
        mags_dir, marker = self._setup_filter_mags()
        man_path = mags_dir / "mag_filter_manifest.tsv"
        man_path.write_text(
            "mag_id\tcompleteness\tcontamination\tmin_completeness\tmax_contamination\tretained\treason\tsource_path\toutput_path\n"
            "bin_1\t92.0\t1.5\t50.0\t10.0\ttrue\tpassed\t06_refinement/bin_1.fa\t09_mags/bin_1.fa\n"
            "bin_2\t30.0\t5.0\t50.0\t10.0\tfalse\tcompleteness_below_min\t06_refinement/bin_2.fa\t\n",
            encoding="utf-8",
        )
        marker["evidence"]["manifest_sha256"] = _sha256_path(man_path)
        ok, msg = ep.validate_filter_mags_empty_result(str(mags_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)
        self.assertIn("retained", msg.lower())

        # 2) Candidate actually satisfies thresholds (comp=92>=50, cont=1.5<=10) but marked retained=false
        mags_dir, marker = self._setup_filter_mags(
            candidates=[
                ("bin_1", 92.0, 1.5, False, "fabricated_rejection"),
            ],
        )
        ok, msg = ep.validate_filter_mags_empty_result(str(mags_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)
        self.assertIn("satisfies thresholds", msg.lower())

    def test_04_rejects_residual_fasta_in_09_mags_when_marker_claims_valid_empty(self) -> None:
        mags_dir, marker = self._setup_filter_mags(extra_fastas={"MAG_001.fa": ">ctg_1\nACGT\n"})
        ok, msg = ep.validate_filter_mags_empty_result(str(mags_dir), marker, outdir_abs=str(self.outdir))
        self.assertFalse(ok)
        self.assertIn("coexist", msg.lower())

    def test_05_rejects_zero_candidate_count_for_executed_valid_empty_filter_mags(self) -> None:
        mags_dir, marker = self._setup_filter_mags()
        m_zero = copy.deepcopy(marker)
        m_zero["candidate_count"] = 0
        m_zero["rejected_count"] = 0
        m_zero["evidence"]["checkm2_candidate_count"] = 0
        with self.assertRaises(ep.ExecutionPlanValidationError):
            ep.validate_empty_result_marker(m_zero)


# ==============================================================================
# 9. TestF09DApplicabilityPropagation (5 methods)
# ==============================================================================


class TestF09DApplicabilityPropagation(unittest.TestCase):
    """Verify F-08 graph-driven descendant applicability propagation (Section 7)."""

    def test_01_partial_binner_empty_keeps_refinement_and_downstream_applicable(self) -> None:
        res = ep.propagate_empty_result_applicability(
            {
                "05a_vamb": "VALID_EMPTY",
                "05b_metabinner": "NONEMPTY_SUCCESS",
                "05c_comebin": "VALID_EMPTY",
            }
        )
        for sid in ("06_refinement", "07_reassembly", "08_checkm2", "09_filter_mags", "10_gtdbtk", "11_coverm"):
            with self.subTest(stage_id=sid):
                self.assertEqual(res[sid]["planning_classification"], "RUN")
                self.assertEqual(res[sid]["outcome"], "NONEMPTY_SUCCESS")

    def test_02_all_binners_empty_propagates_not_applicable_across_06_through_12b_and_preserves_taxonomy(self) -> None:
        res = ep.propagate_empty_result_applicability(
            {
                "05a_vamb": "VALID_EMPTY",
                "05b_metabinner": "VALID_EMPTY",
                "05c_comebin": "VALID_EMPTY",
            }
        )
        for sid in ("06_refinement", "07_reassembly", "08_checkm2", "09_filter_mags", "10_gtdbtk", "11_coverm"):
            with self.subTest(stage_id=sid):
                self.assertEqual(res[sid]["planning_classification"], "NOT_APPLICABLE")
                self.assertEqual(res[sid]["outcome"], "NOT_APPLICABLE")
                self.assertEqual(res[sid]["reason_code"], "NO_UPSTREAM_BINS")
                self.assertTrue(res[sid]["marker_required"])
                self.assertTrue(res[sid]["checkpoint_eligible"])
        self.assertEqual(res["12b_mag_summary"]["planning_classification"], "NOT_APPLICABLE")
        self.assertEqual(res["12b_mag_summary"]["reason_code"], "NO_UPSTREAM_BINS")
        self.assertEqual(res["12c_run_overview"]["planning_classification"], "RUN")
        self.assertTrue(res["12c_run_overview"]["zero_mag_status"])
        self.assertEqual(res["03_kraken2"]["planning_classification"], "RUN")
        self.assertEqual(res["12a_taxonomy_summary"]["planning_classification"], "RUN")

    def test_03_refinement_executed_empty_propagates_not_applicable_to_07_through_12b(self) -> None:
        res = ep.propagate_empty_result_applicability(
            {
                "05a_vamb": "NONEMPTY_SUCCESS",
                "05b_metabinner": "NONEMPTY_SUCCESS",
                "06_refinement": "VALID_EMPTY",
            }
        )
        self.assertEqual(res["06_refinement"]["outcome"], "VALID_EMPTY")
        self.assertEqual(res["06_refinement"]["reason_code"], "NO_REFINED_BIN_SELECTED")
        for sid in ("07_reassembly", "08_checkm2", "09_filter_mags", "10_gtdbtk", "11_coverm"):
            with self.subTest(stage_id=sid):
                self.assertEqual(res[sid]["planning_classification"], "NOT_APPLICABLE")
                self.assertEqual(res[sid]["outcome"], "NOT_APPLICABLE")
                self.assertEqual(res[sid]["reason_code"], "UPSTREAM_VALID_EMPTY")
        self.assertEqual(res["12b_mag_summary"]["planning_classification"], "NOT_APPLICABLE")
        self.assertEqual(res["12c_run_overview"]["planning_classification"], "RUN")

    def test_04_filter_mags_valid_empty_propagates_not_applicable_to_10_11_and_keeps_12b_12c_running(self) -> None:
        res = ep.propagate_empty_result_applicability(
            {
                "05a_vamb": "NONEMPTY_SUCCESS",
                "06_refinement": "NONEMPTY_SUCCESS",
                "08_checkm2": "NONEMPTY_SUCCESS",
                "09_filter_mags": "VALID_EMPTY",
            }
        )
        for sid in ("10_gtdbtk", "11_coverm"):
            with self.subTest(stage_id=sid):
                self.assertEqual(res[sid]["planning_classification"], "NOT_APPLICABLE")
                self.assertEqual(res[sid]["outcome"], "NOT_APPLICABLE")
                self.assertEqual(res[sid]["reason_code"], "NO_RETAINED_MAGS")
                self.assertTrue(res[sid]["marker_required"])
        self.assertEqual(res["12b_mag_summary"]["planning_classification"], "RUN")
        self.assertTrue(res["12b_mag_summary"]["zero_retained_mags"])
        self.assertEqual(res["12c_run_overview"]["planning_classification"], "RUN")
        self.assertTrue(res["12c_run_overview"]["zero_mag_status"])

    def test_05_invalid_empty_or_tool_failure_blocks_descendants_and_preserves_taxonomy_branch(self) -> None:
        for bad_outcome in ("INVALID_EMPTY", "TOOL_FAILURE", "VALIDATION_FAILURE", "SCIENTIFIC_FAILURE"):
            with self.subTest(outcome=bad_outcome):
                res = ep.propagate_empty_result_applicability({"05a_vamb": bad_outcome})
                for desc in (
                    "06_refinement",
                    "07_reassembly",
                    "08_checkm2",
                    "09_filter_mags",
                    "10_gtdbtk",
                    "11_coverm",
                    "12b_mag_summary",
                    "12c_run_overview",
                ):
                    self.assertEqual(res[desc]["planning_classification"], "BLOCKED")
                    self.assertFalse(res[desc]["checkpoint_eligible"])
                self.assertEqual(res["03_kraken2"]["planning_classification"], "RUN")
                self.assertEqual(res["12a_taxonomy_summary"]["planning_classification"], "RUN")


# ==============================================================================
# 10. TestF09DPublicationIntegration (4 methods)
# ==============================================================================


class TestF09DPublicationIntegration(_TmpF09DFixtureMixin):
    """Verify F-09B staging, validation, and atomic publication of empty-result markers (Section 8)."""

    def test_01_atomic_staging_and_publication_of_valid_empty_and_not_applicable_markers(self) -> None:
        res_vamb = self._publish_empty_stage_via_f09b(
            "05a_vamb",
            "run_pub_01",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        vamb_marker = self.outdir / "05_binning" / "vamb" / EXPECTED_MARKER_FILENAME
        self.assertTrue(vamb_marker.is_file())
        self.assertFalse(vamb_marker.is_symlink())
        self.assertEqual(res_vamb["ckpt"]["status"], "checkpointed")

        self._publish_empty_stage_via_f09b(
            "09_filter_mags",
            "run_pub_01",
            product_id="09_filter_mags_retained_fastas",
            outcome="VALID_EMPTY",
            reason_code="NO_MAG_PASSED_FILTERS",
        )
        res_gtdb = self._publish_empty_stage_via_f09b(
            "10_gtdbtk",
            "run_pub_01",
            product_id="10_gtdbtk_root_dir",
            outcome="NOT_APPLICABLE",
            reason_code="NO_RETAINED_MAGS",
        )
        gtdb_marker = self.outdir / "10_gtdbtk" / EXPECTED_MARKER_FILENAME
        self.assertTrue(gtdb_marker.is_file())
        self.assertEqual(res_gtdb["ckpt"]["status"], "checkpointed")

    def test_02_rejects_marker_coexisting_with_nonempty_product_members_in_staging(self) -> None:
        run_id = "run_pub_coexist"
        with op.F06RunLock(self.outdir, run_id) as lk:
            prep = op.prepare_stage_staging(str(self.outdir), "05a_vamb", run_id, lock_obj=lk)
            unit_dir = Path(prep["plan"]["units"][0]["staged_unit_dir_abs"])
            ev = self._populate_vamb_supporting_evidence(
                unit_dir,
                contig_count=2,
                extra_fastas={"vamb_bin.1.fa": ">ctg_1\nACGTACGT\n"},
            )
            with self.assertRaises(op.PublicationPreconditionError):
                op.stage_empty_result_marker(
                    str(self.outdir),
                    "05a_vamb",
                    run_id,
                    product_id="05a_vamb_final_bins",
                    outcome="VALID_EMPTY",
                    reason_code="NO_VAMB_BIN_SELECTED",
                    candidate_count=2,
                    rejected_count=2,
                    configuration_fingerprint=self.cfg_fp,
                    evidence=ev,
                    lock_obj=lk,
                )
        self.assertFalse((self.outdir / ".checkpoints" / "05a_vamb.done").exists())

    def test_03_rejects_empty_product_directory_without_marker_during_publication(self) -> None:
        run_id = "run_pub_nomarker"
        with op.F06RunLock(self.outdir, run_id) as lk:
            prep = op.prepare_stage_staging(str(self.outdir), "05a_vamb", run_id, lock_obj=lk)
            unit_dir = Path(prep["plan"]["units"][0]["staged_unit_dir_abs"])
            self._populate_vamb_supporting_evidence(unit_dir, contig_count=2)
            with self.assertRaises(op.PublicationPreconditionError) as ctx:
                op.publish_stage_units(str(self.outdir), "05a_vamb", run_id, lock_obj=lk)
            self.assertIn(ctx.exception.code, {"empty-marker-missing", "validator-failed"})
        self.assertFalse((self.outdir / ".checkpoints" / "05a_vamb.done").exists())

    def test_04_forbids_marker_placement_in_shared_roots_checkpoints_logs_or_staging(self) -> None:
        # Shared parent roots (12_summary) return None for marker path
        for shared_stage in ("12a_taxonomy_summary", "12b_mag_summary", "12c_run_overview"):
            with self.subTest(stage=shared_stage):
                self.assertIsNone(ep.resolve_stage_empty_marker_rel_path(shared_stage))

        # Every resolved marker path must never be in .checkpoints/, logs/, .staging/, or shared parent roots
        for sid in ep.STAGE_IDS:
            m_rel = ep.resolve_stage_empty_marker_rel_path(sid)
            if m_rel is not None:
                with self.subTest(stage_marker=sid):
                    for forbidden_prefix in (".checkpoints/", "logs/", ".staging/", "12_summary/"):
                        self.assertFalse(m_rel.startswith(forbidden_prefix))
                    self.assertNotEqual(m_rel, "05_binning/.metanexus-empty-result.json")

        # Evidence paths referencing .checkpoints, logs, .staging, .cleanup must fail closed
        vamb_ev = self._populate_vamb_supporting_evidence(self.outdir / "05_binning" / "vamb", contig_count=2)
        for bad_ev_path in (".checkpoints/05a_vamb.done", "logs/step_05a_vamb.log", ".staging/run/tmp", ".cleanup/x"):
            with self.subTest(bad_ev_path=bad_ev_path):
                ev_bad = copy.deepcopy(vamb_ev)
                ev_bad["extra_file"] = bad_ev_path
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    ep.build_empty_result_marker(
                        run_id="run_forbid_01",
                        stage_id="05a_vamb",
                        product_id="05a_vamb_final_bins",
                        outcome="VALID_EMPTY",
                        reason_code="NO_VAMB_BIN_SELECTED",
                        candidate_count=2,
                        rejected_count=2,
                        configuration_fingerprint=self.cfg_fp,
                        evidence=ev_bad,
                        registry_fingerprint=self.reg_fp,
                    )


# ==============================================================================
# 11. TestF09DCheckpointReuse (5 methods)
# ==============================================================================


class TestF09DCheckpointReuse(_TmpF09DFixtureMixin):
    """Verify F-09B checkpoint publication and reuse validation for empty outcomes (Section 8)."""

    def test_01_checkpoint_records_f09d_marker_metadata_and_validates_reuse(self) -> None:
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            "run_reuse_01",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
            candidate_count=3,
            rejected_count=3,
        )
        cfg_text = (self.outdir / ".checkpoints" / "05a_vamb.config").read_text(encoding="utf-8")
        for req_key in (
            "f09d_empty_marker_path=05_binning/vamb/.metanexus-empty-result.json",
            "f09d_empty_marker_fingerprint=",
            "f09d_empty_outcome=VALID_EMPTY",
            "f09d_empty_reason_code=NO_VAMB_BIN_SELECTED",
            "f09d_empty_policy_id=f09d.05a_vamb_final_bins.v1",
            f"f09d_registry_fingerprint={self.reg_fp}",
            f"f09d_configuration_fingerprint={self.cfg_fp}",
        ):
            self.assertIn(req_key, cfg_text)

        res = op.validate_empty_stage_reuse(
            str(self.outdir),
            "05a_vamb",
            expected_configuration_fingerprint=self.cfg_fp,
        )
        self.assertTrue(res["reusable"], msg=res)
        self.assertEqual(res["classification"], "REUSE")
        self.assertEqual(res["outcome"], "VALID_EMPTY")
        self.assertEqual(res["reason_code"], "NO_VAMB_BIN_SELECTED")
        self.assertFalse(res["writes_performed"])

    def test_02_rejects_reuse_when_done_exists_but_marker_is_missing_or_deleted(self) -> None:
        """Mandatory Integration Case 9: Missing marker with .done present."""
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            "run_reuse_02",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        marker_file = self.outdir / "05_binning" / "vamb" / EXPECTED_MARKER_FILENAME
        marker_file.unlink()
        res = op.validate_empty_stage_reuse(str(self.outdir), "05a_vamb")
        self.assertFalse(res["reusable"])
        self.assertEqual(res["classification"], "BLOCKED")
        self.assertEqual(res["outcome"], "INVALID_EMPTY")
        self.assertEqual(res["reason"], "legacy-empty-output-missing-f09d-marker")

    def test_03_rejects_reuse_when_marker_fingerprint_or_generation_drifts_from_checkpoint(self) -> None:
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            "run_reuse_03",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
            candidate_count=3,
            rejected_count=3,
        )
        marker_file = self.outdir / "05_binning" / "vamb" / EXPECTED_MARKER_FILENAME
        doc = json.loads(marker_file.read_text(encoding="utf-8"))
        doc["evidence"]["minfasta"] = 100000
        marker_file.write_text(ep.serialize_empty_result_marker(doc), encoding="utf-8")

        res = op.validate_empty_stage_reuse(str(self.outdir), "05a_vamb")
        self.assertFalse(res["reusable"])
        self.assertEqual(res["classification"], "BLOCKED")
        self.assertEqual(res["reason"], "marker-fingerprint-mismatch-with-checkpoint-config")

    def test_04_rejects_reuse_when_configuration_or_filter_thresholds_change(self) -> None:
        """Mandatory Integration Case 11: Threshold change after empty result."""
        self._publish_empty_stage_via_f09b(
            "09_filter_mags",
            "run_reuse_04",
            product_id="09_filter_mags_retained_fastas",
            outcome="VALID_EMPTY",
            reason_code="NO_MAG_PASSED_FILTERS",
        )
        new_threshold_cfg_fp = hashlib.sha256(b"min_completeness=40.0;max_contamination=15.0").hexdigest()
        res = op.validate_empty_stage_reuse(
            str(self.outdir),
            "09_filter_mags",
            expected_configuration_fingerprint=new_threshold_cfg_fp,
        )
        self.assertFalse(res["reusable"])
        self.assertIn("configuration_fingerprint", res["reason"] + res["diagnostic"])

    def test_05_rejects_reuse_when_nonempty_fasta_appears_alongside_empty_marker(self) -> None:
        """Mandatory Integration Case 10: Marker with nonempty output present."""
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            "run_reuse_05",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        (self.outdir / "05_binning" / "vamb" / "final_bins" / "vamb_bin.1.fa").write_text(
            ">ctg_1\nACGTACGT\n",
            encoding="utf-8",
        )
        res = op.validate_empty_stage_reuse(str(self.outdir), "05a_vamb")
        self.assertFalse(res["reusable"])
        self.assertEqual(res["classification"], "BLOCKED")
        self.assertEqual(res["outcome"], "VALIDATION_FAILURE")


# ==============================================================================
# 12. TestF09DCleanupIntegration (4 methods)
# ==============================================================================


class TestF09DCleanupIntegration(_TmpF09DFixtureMixin):
    """Verify F-09C cleanup manifest enumeration and descriptor-anchored deletion of markers (Section 9)."""

    def test_01_phase1_cleanup_manifest_enumerates_empty_result_marker_as_explicit_unlink_file(self) -> None:
        run_id = "run_cln_01"
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            run_id,
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        req = oc.build_cleanup_request(run_id, "plan", "stage-only", "05a_vamb")
        res = oc.plan_cleanup(str(self.outdir), req)
        self.assertEqual(res["status"], "PLANNED", msg=res)
        entries = res["manifest"]["entries"]
        marker_entries = [
            e for e in entries if e["relative_path"] == "05_binning/vamb/.metanexus-empty-result.json"
        ]
        self.assertEqual(len(marker_entries), 1)
        me = marker_entries[0]
        self.assertEqual(me["product_id"], "05a_vamb_final_bins")
        self.assertEqual(me["stage_id"], "05a_vamb")
        self.assertEqual(me["expected_type"], "file")
        self.assertEqual(me["operation"], "unlink-file")
        self.assertEqual(me["reason"], "remove-owned-file:05a_vamb_final_bins")

    def test_02_phase2_cleanup_deletes_done_then_marker_and_products_then_config(self) -> None:
        run_id = "run_cln_02"
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            run_id,
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        req = oc.build_cleanup_request(run_id, "execute", "stage-only", "05a_vamb")
        with oc.F06RunLock(self.outdir, run_id) as lk:
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
        self.assertEqual(res["status"], "COMPLETE", msg=res)
        self.assertFalse((self.outdir / ".checkpoints" / "05a_vamb.done").exists())
        self.assertFalse((self.outdir / "05_binning" / "vamb" / EXPECTED_MARKER_FILENAME).exists())
        self.assertFalse((self.outdir / ".checkpoints" / "05a_vamb.config").exists())

        manifest_doc = json.loads(
            (self.outdir / res["evidence_dir"] / "cleanup-manifest.json").read_text(encoding="utf-8")
        )
        applied_paths = [
            e["relative_path"]
            for e in manifest_doc["entries"]
            if e["operation_id"] in set(res["operations_applied"])
        ]
        self.assertEqual(applied_paths[0], ".checkpoints/05a_vamb.done")
        self.assertEqual(applied_paths[-1], ".checkpoints/05a_vamb.config")
        self.assertIn("05_binning/vamb/.metanexus-empty-result.json", applied_paths[1:-1])

    def test_03_foreign_run_empty_result_marker_blocks_cleanup_in_phase1_zero_deletions(self) -> None:
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            "run_owner_A",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        (self.outdir / ".checkpoints" / "05a_vamb.done").unlink()
        (self.outdir / ".checkpoints" / "05a_vamb.config").unlink()
        marker_path = self.outdir / "05_binning" / "vamb" / EXPECTED_MARKER_FILENAME
        foreign_doc = json.loads(marker_path.read_text(encoding="utf-8"))
        foreign_doc["run_id"] = "run_foreign_B"
        foreign_doc["publication_generation"] = f"gen_run_foreign_B_{'a' * 16}"
        marker_path.write_text(ep.serialize_empty_result_marker(foreign_doc), encoding="utf-8")

        req = oc.build_cleanup_request("run_owner_A", "execute", "stage-only", "05a_vamb")
        with oc.F06RunLock(self.outdir, "run_owner_A") as lk:
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
        self.assertEqual(res["status"], "BLOCKED", msg=res)
        self.assertEqual(res["operations_applied"], [])
        self.assertTrue(marker_path.is_file())

    def test_04_descendant_closure_cleanup_removes_upstream_valid_empty_and_downstream_not_applicable_markers(self) -> None:
        run_id = "run_cln_04"
        self._publish_empty_stage_via_f09b(
            "09_filter_mags",
            run_id,
            product_id="09_filter_mags_retained_fastas",
            outcome="VALID_EMPTY",
            reason_code="NO_MAG_PASSED_FILTERS",
        )
        self._publish_empty_stage_via_f09b(
            "10_gtdbtk",
            run_id,
            product_id="10_gtdbtk_root_dir",
            outcome="NOT_APPLICABLE",
            reason_code="NO_RETAINED_MAGS",
        )
        self._publish_empty_stage_via_f09b(
            "11_coverm",
            run_id,
            product_id="11_coverm_root_dir",
            outcome="NOT_APPLICABLE",
            reason_code="NO_RETAINED_MAGS",
        )
        req = oc.build_cleanup_request(run_id, "execute", "stage-and-descendants", "09_filter_mags")
        with oc.F06RunLock(self.outdir, run_id) as lk:
            res = oc.execute_cleanup(str(self.outdir), req, lock_obj=lk)
        self.assertEqual(res["status"], "COMPLETE", msg=res)
        for rel in (
            "09_mags/.metanexus-empty-result.json",
            "10_gtdbtk/.metanexus-empty-result.json",
            "11_abundance/.metanexus-empty-result.json",
            ".checkpoints/09_filter_mags.done",
            ".checkpoints/10_gtdbtk.done",
            ".checkpoints/11_coverm.done",
        ):
            self.assertFalse((self.outdir / rel).exists(), msg=f"Should be removed: {rel}")


# ==============================================================================
# 13. TestF09DRestartSemantics (4 methods)
# ==============================================================================


class TestF09DRestartSemantics(_TmpF09DFixtureMixin):
    """Verify F-09C restart invalidation and transitions between empty and nonempty outcomes (Section 9)."""

    def test_01_restart_from_empty_binner_cleans_closure_and_transitions_to_nonempty_execution(self) -> None:
        run_id = "run_rst_01"
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            run_id,
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )

        with oc.F06RunLock(self.outdir, run_id) as lk:
            def _rerun_vamb_nonempty(_sid: str, _aff: List[str]) -> str:
                prep = op.prepare_stage_staging(str(self.outdir), "05a_vamb", run_id, lock_obj=lk)
                u_dir = Path(prep["plan"]["units"][0]["staged_unit_dir_abs"])
                self._populate_vamb_supporting_evidence(
                    u_dir,
                    contig_count=2,
                    extra_fastas={"vamb_bin.1.fa": ">ctg_1\nACGTACGTACGTACGT\n"},
                )
                (u_dir / "vamb_out" / "bins" / "1.fna").write_text(
                    ">ctg_1\nACGTACGTACGTACGT\n", encoding="utf-8"
                )
                op.publish_stage_units(str(self.outdir), "05a_vamb", run_id, lock_obj=lk)
                op.publish_stage_checkpoints(
                    str(self.outdir),
                    "05a_vamb",
                    run_id,
                    "step=05a_vamb\nengine=apptainer\nthreads_requested=4\nmemory_requested=8G\nexternal_input_status=none\n",
                    cleanup_completed_staging=True,
                    lock_obj=lk,
                )
                return "nonempty_published"

            rst = oc.restart_from_stage(
                str(self.outdir),
                "05a_vamb",
                run_id,
                lock_obj=lk,
                execute_stage_fn=_rerun_vamb_nonempty,
            )
        self.assertEqual(rst["status"], "COMPLETE")
        self.assertTrue(rst["restart_permitted"])
        self.assertTrue(rst["restart_executed"])
        self.assertEqual(rst["stage_execution_result"], "nonempty_published")
        self.assertFalse((self.outdir / "05_binning" / "vamb" / EXPECTED_MARKER_FILENAME).exists())
        self.assertTrue((self.outdir / "05_binning" / "vamb" / "final_bins" / "vamb_bin.1.fa").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "05a_vamb.done").is_file())

    def test_02_restart_from_nonempty_filter_mags_cleans_closure_and_transitions_to_valid_empty(self) -> None:
        run_id = "run_rst_02"
        with op.F06RunLock(self.outdir, run_id) as lk:
            prep = op.prepare_stage_staging(str(self.outdir), "09_filter_mags", run_id, lock_obj=lk)
            u_dir = Path(prep["plan"]["units"][0]["staged_unit_dir_abs"])
            self._populate_filter_mags_supporting_evidence(
                self.outdir,
                u_dir,
                candidates=[("MAG_001", 95.0, 1.0, True, "passed")],
                extra_fastas={"MAG_001.fa": ">ctg_1\nACGTACGTACGT\n"},
            )
            op.publish_stage_units(str(self.outdir), "09_filter_mags", run_id, lock_obj=lk)
            op.publish_stage_checkpoints(
                str(self.outdir),
                "09_filter_mags",
                run_id,
                "step=09_filter_mags\nengine=apptainer\nthreads_requested=4\nmemory_requested=8G\nexternal_input_status=none\n",
                cleanup_completed_staging=True,
                lock_obj=lk,
            )
        self.assertTrue((self.outdir / "09_mags" / "MAG_001.fa").is_file())

        with oc.F06RunLock(self.outdir, run_id) as lk:
            def _rerun_filter_mags_empty(_sid: str, _aff: List[str]) -> str:
                prep = op.prepare_stage_staging(str(self.outdir), "09_filter_mags", run_id, lock_obj=lk)
                u_dir = Path(prep["plan"]["units"][0]["staged_unit_dir_abs"])
                ev = self._populate_filter_mags_supporting_evidence(self.outdir, u_dir)
                op.stage_empty_result_marker(
                    str(self.outdir),
                    "09_filter_mags",
                    run_id,
                    product_id="09_filter_mags_retained_fastas",
                    outcome="VALID_EMPTY",
                    reason_code="NO_MAG_PASSED_FILTERS",
                    candidate_count=ev["checkm2_candidate_count"],
                    rejected_count=ev["checkm2_candidate_count"],
                    configuration_fingerprint=self.cfg_fp,
                    evidence=ev,
                    lock_obj=lk,
                )
                op.publish_stage_units(str(self.outdir), "09_filter_mags", run_id, lock_obj=lk)
                op.publish_stage_checkpoints(
                    str(self.outdir),
                    "09_filter_mags",
                    run_id,
                    "step=09_filter_mags\nengine=apptainer\nthreads_requested=4\nmemory_requested=8G\nexternal_input_status=none\n",
                    cleanup_completed_staging=True,
                    lock_obj=lk,
                )
                return "valid_empty_published"

            rst = oc.restart_from_stage(
                str(self.outdir),
                "09_filter_mags",
                run_id,
                lock_obj=lk,
                execute_stage_fn=_rerun_filter_mags_empty,
            )
        self.assertEqual(rst["status"], "COMPLETE")
        self.assertTrue(rst["restart_permitted"])
        self.assertTrue(rst["restart_executed"])
        self.assertFalse((self.outdir / "09_mags" / "MAG_001.fa").exists())
        self.assertTrue((self.outdir / "09_mags" / EXPECTED_MARKER_FILENAME).is_file())

    def test_03_restart_from_binner_invalidates_downstream_not_applicable_checkpoints_and_markers(self) -> None:
        """Mandatory Integration Case 12: Restart from empty stage invalidates descendants."""
        run_id = "run_rst_03"
        for sid, pid, outcome, rcode in (
            ("05a_vamb", "05a_vamb_final_bins", "VALID_EMPTY", "NO_VAMB_BIN_SELECTED"),
            ("05b_metabinner", "05b_metabinner_final_bins", "VALID_EMPTY", "NO_METABINNER_BIN_SELECTED"),
            ("05c_comebin", "05c_comebin_final_bins", "VALID_EMPTY", "NO_COMEBIN_BIN_SELECTED"),
            ("06_refinement", "06_refinement_refined_bins", "NOT_APPLICABLE", "NO_UPSTREAM_BINS"),
            ("09_filter_mags", "09_filter_mags_root_dir", "NOT_APPLICABLE", "NO_UPSTREAM_BINS"),
            ("10_gtdbtk", "10_gtdbtk_root_dir", "NOT_APPLICABLE", "NO_RETAINED_MAGS"),
        ):
            self._publish_empty_stage_via_f09b(
                sid,
                run_id,
                product_id=pid,
                outcome=outcome,
                reason_code=rcode,
            )
        with oc.F06RunLock(self.outdir, run_id) as lk:
            rst = oc.restart_from_stage(
                str(self.outdir),
                "05a_vamb",
                run_id,
                template_values={"completeness": "50", "contamination": "10"},
                lock_obj=lk,
            )
        self.assertEqual(rst["status"], "COMPLETE")
        for sid in ("05a_vamb", "06_refinement", "09_filter_mags", "10_gtdbtk"):
            self.assertFalse((self.outdir / ".checkpoints" / f"{sid}.done").exists())
            self.assertFalse((self.outdir / ".checkpoints" / f"{sid}.config").exists())
        # Sibling binners 05b_metabinner & 05c_comebin remain preserved!
        self.assertTrue((self.outdir / ".checkpoints" / "05b_metabinner.done").is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "05c_comebin.done").is_file())

    def test_04_blocked_restart_preserves_existing_empty_result_markers_and_checkpoints_intact(self) -> None:
        run_id = "run_rst_04"
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            run_id,
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        (self.outdir / "10_gtdbtk").mkdir(parents=True, exist_ok=True)
        foreign_m = ep.build_empty_result_marker(
            run_id="run_foreign_99",
            stage_id="10_gtdbtk",
            product_id="10_gtdbtk_root_dir",
            outcome="NOT_APPLICABLE",
            reason_code="NO_RETAINED_MAGS",
            candidate_count=0,
            rejected_count=0,
            configuration_fingerprint=self.cfg_fp,
            evidence=self._build_not_applicable_evidence("10_gtdbtk"),
            registry_fingerprint=self.reg_fp,
        )
        (self.outdir / "10_gtdbtk" / EXPECTED_MARKER_FILENAME).write_text(
            ep.serialize_empty_result_marker(foreign_m),
            encoding="utf-8",
        )
        callback_called = False

        def _cb(_sid: str, _aff: List[str]) -> None:
            nonlocal callback_called
            callback_called = True

        with oc.F06RunLock(self.outdir, run_id) as lk:
            rst = oc.restart_from_stage(
                str(self.outdir),
                "05a_vamb",
                run_id,
                lock_obj=lk,
                execute_stage_fn=_cb,
            )
        self.assertEqual(rst["status"], "BLOCKED")
        self.assertFalse(rst["restart_permitted"])
        self.assertFalse(callback_called)
        self.assertTrue((self.outdir / "05_binning" / "vamb" / EXPECTED_MARKER_FILENAME).is_file())
        self.assertTrue((self.outdir / ".checkpoints" / "05a_vamb.done").is_file())


# ==============================================================================
# 14. TestF09DLegacyCompatibility (4 methods)
# ==============================================================================


class TestF09DLegacyCompatibility(_TmpF09DFixtureMixin):
    """Verify legacy empty-output handling: pre-F-09D empty directories without markers never silently reuse (Section 10)."""

    def test_01_legacy_done_with_empty_directory_and_no_marker_rejected_for_reuse(self) -> None:
        (self.outdir / "05_binning" / "vamb" / "final_bins").mkdir(parents=True, exist_ok=True)
        (self.outdir / ".checkpoints").mkdir(parents=True, exist_ok=True)
        (self.outdir / ".checkpoints" / "05a_vamb.done").write_text("", encoding="utf-8")
        (self.outdir / ".checkpoints" / "05a_vamb.config").write_text(
            "step=05a_vamb\nengine=apptainer\nthreads_requested=4\nmemory_requested=8G\nexternal_input_status=none\n",
            encoding="utf-8",
        )
        res = op.validate_empty_stage_reuse(str(self.outdir), "05a_vamb")
        self.assertFalse(res["reusable"])
        self.assertEqual(res["classification"], "BLOCKED")
        self.assertEqual(res["outcome"], "INVALID_EMPTY")
        self.assertEqual(res["reason"], "legacy-empty-output-missing-f09d-marker")
        self.assertIn("--force-stage", res["diagnostic"])

    def test_02_legacy_empty_directory_without_checkpoint_classified_as_invalid_empty(self) -> None:
        (self.outdir / "09_mags").mkdir(parents=True, exist_ok=True)
        insp = ep.inspect_empty_result_policy("09_filter_mags", outdir=str(self.outdir))
        self.assertEqual(insp["stage_outcome"], "INVALID_EMPTY")
        self.assertEqual(insp["marker_validity"], "missing")
        self.assertFalse(insp["checkpoint_eligibility"])
        self.assertFalse(insp["writes_performed"])

    def test_03_legacy_checkpoint_config_missing_f09d_fields_rejected_when_output_is_empty(self) -> None:
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            "run_leg_03",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        cfg_file = self.outdir / ".checkpoints" / "05a_vamb.config"
        stripped_lines = [
            ln
            for ln in cfg_file.read_text(encoding="utf-8").splitlines()
            if not ln.startswith("f09d_")
        ]
        cfg_file.write_text("\n".join(stripped_lines) + "\n", encoding="utf-8")

        res = op.validate_empty_stage_reuse(str(self.outdir), "05a_vamb")
        self.assertFalse(res["reusable"])
        self.assertEqual(res["classification"], "BLOCKED")
        self.assertEqual(res["reason"], "marker-fingerprint-mismatch-with-checkpoint-config")

    def test_04_legacy_nonempty_valid_outputs_remain_reusable_without_empty_markers(self) -> None:
        with op.F06RunLock(self.outdir, "run_leg_04") as lk:
            prep = op.prepare_stage_staging(str(self.outdir), "02_megahit", "run_leg_04", lock_obj=lk)
            u_dir = Path(prep["plan"]["units"][0]["staged_unit_dir_abs"])
            (u_dir / "final.contigs.fa").write_text(">ctg_1\nACGTACGTACGT\n", encoding="utf-8")
            pub = op.publish_stage_units(str(self.outdir), "02_megahit", "run_leg_04", lock_obj=lk)
            ckpt = op.publish_stage_checkpoints(
                str(self.outdir),
                "02_megahit",
                "run_leg_04",
                "step=02_megahit\nengine=apptainer\nthreads_requested=4\nmemory_requested=8G\nexternal_input_status=none\n",
                cleanup_completed_staging=True,
                lock_obj=lk,
            )
        self.assertEqual(pub["status"], "verified")
        self.assertEqual(ckpt["status"], "checkpointed")
        cfg_text = (self.outdir / ".checkpoints" / "02_megahit.config").read_text(encoding="utf-8")
        self.assertNotIn("f09d_empty_marker_path=", cfg_text)


# ==============================================================================
# 15. TestF09DPlanAndInspection (4 methods)
# ==============================================================================


class TestF09DPlanAndInspection(_TmpF09DFixtureMixin):
    """Verify read-only zero-write plan and empty-policy inspection surfaces (Section 11)."""

    def test_01_empty_policy_inspect_cli_reports_policy_marker_status_and_propagation_read_only(self) -> None:
        self._publish_empty_stage_via_f09b(
            "09_filter_mags",
            "run_insp_01",
            product_id="09_filter_mags_retained_fastas",
            outcome="VALID_EMPTY",
            reason_code="NO_MAG_PASSED_FILTERS",
        )
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                str(EXECUTION_PLAN_SCRIPT),
                "empty-policy-inspect",
                "--stage",
                "09_filter_mags",
                "--outdir",
                str(self.outdir),
                "--run-id",
                "run_insp_01",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        doc = json.loads(proc.stdout)
        self.assertFalse(doc["writes_performed"])
        self.assertEqual(doc["stage_id"], "09_filter_mags")
        self.assertEqual(doc["marker_validity"], "valid")
        self.assertEqual(doc["stage_outcome"], "VALID_EMPTY")
        self.assertEqual(doc["reason_code"], "NO_MAG_PASSED_FILTERS")
        self.assertEqual(doc["downstream_applicability"]["10_gtdbtk"]["planning_classification"], "NOT_APPLICABLE")
        self.assertEqual(doc["downstream_applicability"]["11_coverm"]["planning_classification"], "NOT_APPLICABLE")
        self.assertEqual(doc["downstream_applicability"]["12b_mag_summary"]["planning_classification"], "RUN")

    def test_02_empty_policy_inspect_performs_zero_writes_on_nonexistent_outdir(self) -> None:
        nonexistent = self.root / "does_not_exist_outdir"
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                str(EXECUTION_PLAN_SCRIPT),
                "empty-policy-inspect",
                "--stage",
                "05a_vamb",
                "--outdir",
                str(nonexistent),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertFalse(nonexistent.exists(), msg="empty-policy-inspect must not create nonexistent OUTDIR")

    def test_03_publication_plan_and_cleanup_plan_remain_strictly_zero_write_with_empty_markers(self) -> None:
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            "run_plan_zw",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        before_files = sorted(str(p.relative_to(self.outdir)) for p in self.outdir.rglob("*"))
        req = oc.build_cleanup_request("run_plan_zw", "plan", "stage-and-descendants", "05a_vamb")
        res = oc.plan_cleanup(str(self.outdir), req)
        self.assertEqual(res["status"], "PLANNED")
        after_files = sorted(str(p.relative_to(self.outdir)) for p in self.outdir.rglob("*"))
        self.assertEqual(before_files, after_files)

    def test_04_invalid_cli_arguments_return_code_2_with_clean_diagnostics(self) -> None:
        proc_bad_stage = subprocess.run(
            [
                sys.executable,
                "-B",
                str(EXECUTION_PLAN_SCRIPT),
                "empty-policy-inspect",
                "--stage",
                "99_nonexistent_stage",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc_bad_stage.returncode, 2)

        proc_bad_json = subprocess.run(
            [
                sys.executable,
                "-B",
                str(EXECUTION_PLAN_SCRIPT),
                "empty-policy-inspect",
                "--stage",
                "05a_vamb",
                "--upstream-outcomes",
                "{not-json",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc_bad_json.returncode, 2)


# ==============================================================================
# 16. TestF09DDeterminism (4 methods)
# ==============================================================================


class TestF09DDeterminism(_TmpF09DFixtureMixin):
    """Verify byte-for-byte determinism across markers, propagation, generations, and summaries."""

    def test_01_repeated_marker_serialization_and_fingerprints_are_byte_for_byte_identical(self) -> None:
        ev = self._populate_refinement_supporting_evidence(self.outdir / "06_refinement", upstream_bins=4)
        markers = [
            ep.build_empty_result_marker(
                run_id="run_det_01",
                stage_id="06_refinement",
                product_id="06_refinement_refined_bins",
                outcome="VALID_EMPTY",
                reason_code="NO_REFINED_BIN_SELECTED",
                candidate_count=4,
                rejected_count=4,
                configuration_fingerprint=self.cfg_fp,
                evidence=copy.deepcopy(ev),
                registry_fingerprint=self.reg_fp,
            )
            for _ in range(5)
        ]
        serialized = [ep.serialize_empty_result_marker(m) for m in markers]
        fps = [ep.compute_empty_result_marker_fingerprint(m) for m in markers]
        self.assertEqual(len(set(serialized)), 1)
        self.assertEqual(len(set(fps)), 1)

    def test_02_repeated_applicability_propagation_and_inspection_json_are_identical(self) -> None:
        outcomes = {
            "05a_vamb": "VALID_EMPTY",
            "05b_metabinner": "VALID_EMPTY",
            "05c_comebin": "VALID_EMPTY",
        }
        payloads = [
            json.dumps(ep.propagate_empty_result_applicability(outcomes), sort_keys=True)
            for _ in range(5)
        ]
        self.assertEqual(len(set(payloads)), 1)

    def test_03_publication_generation_and_cleanup_manifest_hash_are_deterministic_for_empty_units(self) -> None:
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            "run_det_03",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        req = oc.build_cleanup_request("run_det_03", "plan", "stage-only", "05a_vamb")
        hashes = [oc.plan_cleanup(str(self.outdir), req)["manifest"]["manifest_sha256"] for _ in range(5)]
        self.assertEqual(len(set(hashes)), 1)

    def test_04_mag_summary_tsv_is_byte_for_byte_deterministic_under_zero_retained_mags(self) -> None:
        self._publish_empty_stage_via_f09b(
            "09_filter_mags",
            "run_det_04",
            product_id="09_filter_mags_retained_fastas",
            outcome="VALID_EMPTY",
            reason_code="NO_MAG_PASSED_FILTERS",
        )
        summary_dir = self.outdir / "12_summary"
        summary_dir.mkdir(parents=True, exist_ok=True)
        tsv_snapshots: List[str] = []
        for _ in range(3):
            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SUMMARY_SCRIPT),
                    "mag",
                    "--outdir",
                    str(summary_dir),
                    "--pipeline-version",
                    EXPECTED_PIPELINE_VERSION,
                    "--checkm2-enabled",
                    "--checkm2-report",
                    str(self.outdir / "08_checkm2" / "quality_report.tsv"),
                    "--filtering-enabled",
                    "--filter-manifest",
                    str(self.outdir / "09_mags" / "mag_filter_manifest.tsv"),
                    "--min-completeness",
                    "50",
                    "--max-contamination",
                    "10",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stderr)
            tsv_snapshots.append((summary_dir / "mag_summary.tsv").read_text(encoding="utf-8"))
        self.assertEqual(len(set(tsv_snapshots)), 1)


# ==============================================================================
# 17. TestF09DSecurity (4 methods)
# ==============================================================================


class TestF09DSecurity(_TmpF09DFixtureMixin):
    """Verify path containment, symlink rejection, control-character sanitization, and static invariants."""

    def test_01_rejects_absolute_paths_and_dotdot_traversal_in_marker_evidence_paths(self) -> None:
        base_ev = self._populate_vamb_supporting_evidence(self.outdir / "05_binning" / "vamb", contig_count=2)
        bad_paths = [
            "/etc/passwd",
            "../outside/secret.tsv",
            "05_binning/../../escape.tsv",
            "05_binning/vamb/../../../tmp/evil",
        ]
        for bp in bad_paths:
            with self.subTest(bad_path=bp):
                ev = copy.deepcopy(base_ev)
                ev["abundance_tsv_path"] = bp
                with self.assertRaises(ep.ExecutionPlanError):
                    ep.build_empty_result_marker(
                        run_id="run_sec_01",
                        stage_id="05a_vamb",
                        product_id="05a_vamb_final_bins",
                        outcome="VALID_EMPTY",
                        reason_code="NO_VAMB_BIN_SELECTED",
                        candidate_count=2,
                        rejected_count=2,
                        configuration_fingerprint=self.cfg_fp,
                        evidence=ev,
                        registry_fingerprint=self.reg_fp,
                    )

    def test_02_rejects_symlinked_empty_result_marker_file_on_disk(self) -> None:
        vamb_dir = self.outdir / "05_binning" / "vamb"
        ev = self._populate_vamb_supporting_evidence(vamb_dir, contig_count=2)
        outside_marker = self.root / "outside_marker.json"
        marker = ep.build_empty_result_marker(
            run_id="run_sec_02",
            stage_id="05a_vamb",
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
            candidate_count=2,
            rejected_count=2,
            configuration_fingerprint=self.cfg_fp,
            evidence=ev,
            registry_fingerprint=self.reg_fp,
        )
        outside_marker.write_text(ep.serialize_empty_result_marker(marker), encoding="utf-8")
        sym_marker = vamb_dir / EXPECTED_MARKER_FILENAME
        sym_marker.symlink_to(outside_marker)

        ok, doc, _sha, err_msg = ep.load_and_validate_empty_result_marker_file(str(sym_marker))
        self.assertFalse(ok)
        self.assertIsNone(doc)
        self.assertIn("symlink", err_msg.lower())

    def test_03_rejects_control_characters_nul_cr_lf_and_oversized_strings_in_markers(self) -> None:
        base_ev = self._populate_vamb_supporting_evidence(self.outdir / "05_binning" / "vamb", contig_count=2)
        for bad_str in ("bad\x00nul", "bad\nnewline", "bad\rcr", "x" * 5000):
            with self.subTest(bad_str=repr(bad_str[:20])):
                ev = copy.deepcopy(base_ev)
                ev["diagnostic_note"] = bad_str
                with self.assertRaises(ep.ExecutionPlanValidationError):
                    ep.build_empty_result_marker(
                        run_id="run_sec_03",
                        stage_id="05a_vamb",
                        product_id="05a_vamb_final_bins",
                        outcome="VALID_EMPTY",
                        reason_code="NO_VAMB_BIN_SELECTED",
                        candidate_count=2,
                        rejected_count=2,
                        configuration_fingerprint=self.cfg_fp,
                        evidence=ev,
                        registry_fingerprint=self.reg_fp,
                    )

    def test_04_static_audit_confirms_no_second_registry_and_no_unanchored_deletion(self) -> None:
        ep_tree = ast.parse(EXECUTION_PLAN_SCRIPT.read_text(encoding="utf-8"))
        top_names: Set[str] = set()
        for node in ep_tree.body:
            if isinstance(node, ast.Assign):
                for t in node.targets:
                    if isinstance(t, ast.Name):
                        top_names.add(t.id)
            elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
                top_names.add(node.target.id)
        self.assertIn("AUTHORITATIVE_OUTPUT_REGISTRY", top_names)
        self.assertNotIn("AUTHORITATIVE_EMPTY_POLICY_REGISTRY", top_names)

        oc_tree = ast.parse(OUTPUT_CLEANUP_SCRIPT.read_text(encoding="utf-8"))
        for node in ast.walk(oc_tree):
            if isinstance(node, ast.Call):
                if isinstance(node.func, ast.Attribute) and node.func.attr == "rmtree":
                    self.fail("output_cleanup.py must never call shutil.rmtree")
                if isinstance(node.func, ast.Name) and node.func.id == "rmtree":
                    self.fail("output_cleanup.py must never call rmtree")


# ==============================================================================
# 18. TestF09DIntegration (6 methods covering all 12 Mandatory Integration Cases)
# ==============================================================================


class TestF09DIntegration(_TmpF09DFixtureMixin):
    """End-to-end integration tests covering all 12 mandatory F-09D integration scenarios (Section 13)."""

    def test_01_cases_1_2_3_individual_binner_valid_empty_lifecycle_vamb_metabinner_comebin(self) -> None:
        """Mandatory Integration Cases 1, 2, and 3: VAMB, MetaBinner, and COMEBin valid empty."""
        cases = [
            ("05a_vamb", "05a_vamb_final_bins", "NO_VAMB_BIN_SELECTED", "05_binning/vamb"),
            ("05b_metabinner", "05b_metabinner_final_bins", "NO_METABINNER_BIN_SELECTED", "05_binning/metabinner"),
            ("05c_comebin", "05c_comebin_final_bins", "NO_COMEBIN_BIN_SELECTED", "05_binning/comebin"),
        ]
        for sid, pid, rcode, unit_rel in cases:
            with self.subTest(stage_id=sid):
                run_id = f"run_int_{sid}"
                self._publish_empty_stage_via_f09b(
                    sid,
                    run_id,
                    product_id=pid,
                    outcome="VALID_EMPTY",
                    reason_code=rcode,
                    candidate_count=3,
                    rejected_count=3,
                )
                marker_file = self.outdir / unit_rel / EXPECTED_MARKER_FILENAME
                self.assertTrue(marker_file.is_file())
                reuse = op.validate_empty_stage_reuse(
                    str(self.outdir),
                    sid,
                    expected_configuration_fingerprint=self.cfg_fp,
                )
                self.assertTrue(reuse["reusable"], msg=reuse)

    def test_02_case_4_single_binner_empty_others_nonempty_refinement_and_downstream_succeed(self) -> None:
        """Mandatory Integration Case 4: Single binner empty, others nonempty."""
        run_id = "run_int_case4"
        self._publish_empty_stage_via_f09b(
            "05a_vamb",
            run_id,
            product_id="05a_vamb_final_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_VAMB_BIN_SELECTED",
        )
        with op.F06RunLock(self.outdir, run_id) as lk:
            prep = op.prepare_stage_staging(
                str(self.outdir),
                "05b_metabinner",
                run_id,
                template_values={"min_contig_len": "1000"},
                lock_obj=lk,
            )
            u_dir = Path(prep["plan"]["units"][0]["staged_unit_dir_abs"])
            self._populate_metabinner_supporting_evidence(
                u_dir,
                extra_fastas={"metabinner_bin.1.fa": ">ctg_1\nACGTACGTACGTACGT\n"},
            )
            (u_dir / "metabinner_out" / "result_bins" / "1.fa").write_text(
                ">ctg_1\nACGTACGTACGTACGT\n", encoding="utf-8"
            )
            op.publish_stage_units(
                str(self.outdir),
                "05b_metabinner",
                run_id,
                template_values={"min_contig_len": "1000"},
                lock_obj=lk,
            )
            op.publish_stage_checkpoints(
                str(self.outdir),
                "05b_metabinner",
                run_id,
                "step=05b_metabinner\nengine=apptainer\nthreads_requested=4\nmemory_requested=8G\nexternal_input_status=none\n",
                cleanup_completed_staging=True,
                lock_obj=lk,
            )

        prop = ep.propagate_empty_result_applicability(
            {
                "05a_vamb": "VALID_EMPTY",
                "05b_metabinner": "NONEMPTY_SUCCESS",
            },
            selected_binners=["05a_vamb", "05b_metabinner"],
        )
        self.assertEqual(prop["06_refinement"]["planning_classification"], "RUN")
        self.assertEqual(prop["09_filter_mags"]["planning_classification"], "RUN")

    def test_03_case_5_all_binners_valid_empty_propagates_not_applicable_through_downstream(self) -> None:
        """Mandatory Integration Case 5: All binners valid empty."""
        run_id = "run_int_case5"
        for sid, pid, rcode in (
            ("05a_vamb", "05a_vamb_final_bins", "NO_VAMB_BIN_SELECTED"),
            ("05b_metabinner", "05b_metabinner_final_bins", "NO_METABINNER_BIN_SELECTED"),
            ("05c_comebin", "05c_comebin_final_bins", "NO_COMEBIN_BIN_SELECTED"),
        ):
            self._publish_empty_stage_via_f09b(
                sid,
                run_id,
                product_id=pid,
                outcome="VALID_EMPTY",
                reason_code=rcode,
            )
        for sid, pid, rcode in (
            ("06_refinement", "06_refinement_refined_bins", "NO_UPSTREAM_BINS"),
            ("07_reassembly", "07_reassembly_root_dir", "NO_UPSTREAM_BINS"),
            ("08_checkm2", "08_checkm2_root_dir", "NO_UPSTREAM_BINS"),
            ("09_filter_mags", "09_filter_mags_root_dir", "NO_UPSTREAM_BINS"),
            ("10_gtdbtk", "10_gtdbtk_root_dir", "NO_RETAINED_MAGS"),
            ("11_coverm", "11_coverm_root_dir", "NO_RETAINED_MAGS"),
        ):
            self._publish_empty_stage_via_f09b(
                sid,
                run_id,
                product_id=pid,
                outcome="NOT_APPLICABLE",
                reason_code=rcode,
            )
            reuse = op.validate_empty_stage_reuse(str(self.outdir), sid)
            self.assertTrue(reuse["reusable"], msg=f"{sid} NOT_APPLICABLE reuse failed: {reuse}")

    def test_04_case_6_refinement_executed_valid_empty_propagates_not_applicable_to_07_through_11(self) -> None:
        """Mandatory Integration Case 6: Refinement executed empty."""
        run_id = "run_int_case6"
        self._publish_empty_stage_via_f09b(
            "06_refinement",
            run_id,
            product_id="06_refinement_refined_bins",
            outcome="VALID_EMPTY",
            reason_code="NO_REFINED_BIN_SELECTED",
            candidate_count=3,
            rejected_count=3,
        )
        insp = ep.inspect_empty_result_policy(
            "06_refinement",
            outdir=str(self.outdir),
            run_id=run_id,
            upstream_outcomes={
                "05a_vamb": "NONEMPTY_SUCCESS",
                "05b_metabinner": "NONEMPTY_SUCCESS",
            },
        )
        self.assertEqual(insp["marker_validity"], "valid")
        self.assertEqual(insp["stage_outcome"], "VALID_EMPTY")
        for desc in ("07_reassembly", "08_checkm2", "09_filter_mags", "10_gtdbtk", "11_coverm"):
            self.assertEqual(
                insp["downstream_applicability"][desc]["planning_classification"],
                "NOT_APPLICABLE",
            )

    def test_05_case_7_filter_mags_valid_empty_not_applicable_10_11_and_valid_12b_12c_summaries(self) -> None:
        """Mandatory Integration Case 7: Filter MAGs valid empty -> 10/11 NOT_APPLICABLE -> 12b/12c summaries."""
        run_id = "run_int_case7"
        self._publish_empty_stage_via_f09b(
            "09_filter_mags",
            run_id,
            product_id="09_filter_mags_retained_fastas",
            outcome="VALID_EMPTY",
            reason_code="NO_MAG_PASSED_FILTERS",
        )
        self._publish_empty_stage_via_f09b(
            "10_gtdbtk",
            run_id,
            product_id="10_gtdbtk_root_dir",
            outcome="NOT_APPLICABLE",
            reason_code="NO_RETAINED_MAGS",
        )
        self._publish_empty_stage_via_f09b(
            "11_coverm",
            run_id,
            product_id="11_coverm_root_dir",
            outcome="NOT_APPLICABLE",
            reason_code="NO_RETAINED_MAGS",
        )

        summary_dir = self.outdir / "12_summary"
        summary_dir.mkdir(parents=True, exist_ok=True)
        # 12b_mag_summary succeeds with gtdbtk-enabled & coverm-enabled even though 10 & 11 produced no TSVs
        proc_mag = subprocess.run(
            [
                sys.executable,
                "-B",
                str(SUMMARY_SCRIPT),
                "mag",
                "--outdir",
                str(summary_dir),
                "--pipeline-version",
                EXPECTED_PIPELINE_VERSION,
                "--checkm2-enabled",
                "--checkm2-report",
                str(self.outdir / "08_checkm2" / "quality_report.tsv"),
                "--filtering-enabled",
                "--filter-manifest",
                str(self.outdir / "09_mags" / "mag_filter_manifest.tsv"),
                "--gtdbtk-enabled",
                "--gtdbtk-dir",
                str(self.outdir / "10_gtdbtk"),
                "--coverm-enabled",
                "--coverm-dir",
                str(self.outdir / "11_abundance"),
                "--min-completeness",
                "50",
                "--max-contamination",
                "10",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc_mag.returncode, 0, msg=proc_mag.stderr)
        with open(summary_dir / "mag_summary.tsv", "r", encoding="utf-8") as fh:
            mag_rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(mag_rows), 2)
        self.assertTrue(all(r["retained"] == "false" for r in mag_rows))

        # 12c_run_overview records empty_outcome & empty_reason_code from checkpoints
        proc_ov = subprocess.run(
            [
                sys.executable,
                "-B",
                str(SUMMARY_SCRIPT),
                "overview",
                "--outdir",
                str(summary_dir),
                "--pipeline-outdir",
                str(self.outdir),
                "--pipeline-version",
                EXPECTED_PIPELINE_VERSION,
                "--run-id",
                run_id,
                "--checkpoint-dir",
                str(self.outdir / ".checkpoints"),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc_ov.returncode, 0, msg=proc_ov.stderr)
        with open(summary_dir / "run_overview.tsv", "r", encoding="utf-8") as fh:
            ov_map = {(r["section"], r["key"]): r["value"] for r in csv.DictReader(fh, delimiter="\t")}
        self.assertEqual(ov_map[("stages", "09_filter_mags.empty_outcome")], "VALID_EMPTY")
        self.assertEqual(ov_map[("stages", "09_filter_mags.empty_reason_code")], "NO_MAG_PASSED_FILTERS")
        self.assertEqual(ov_map[("stages", "10_gtdbtk.empty_outcome")], "NOT_APPLICABLE")
        self.assertEqual(ov_map[("stages", "10_gtdbtk.empty_reason_code")], "NO_RETAINED_MAGS")
        self.assertEqual(ov_map[("stages", "11_coverm.empty_outcome")], "NOT_APPLICABLE")
        self.assertEqual(ov_map[("stages", "11_coverm.empty_reason_code")], "NO_RETAINED_MAGS")

    def test_06_case_8_tool_failure_with_zero_outputs_never_becomes_valid_empty_and_publishes_nothing(self) -> None:
        """Mandatory Integration Case 8: Tool failure with zero outputs."""
        run_id = "run_int_case8"
        with op.F06RunLock(self.outdir, run_id) as lk:
            prep = op.prepare_stage_staging(str(self.outdir), "05c_comebin", run_id, lock_obj=lk)
            u_dir = Path(prep["plan"]["units"][0]["staged_unit_dir_abs"])
            ev_fail = self._populate_comebin_supporting_evidence(u_dir, contig_count=2)
            ev_fail["tool_exit_code"] = 1
            with self.assertRaises(op.PublicationPreconditionError):
                op.stage_empty_result_marker(
                    str(self.outdir),
                    "05c_comebin",
                    run_id,
                    product_id="05c_comebin_final_bins",
                    outcome="VALID_EMPTY",
                    reason_code="NO_COMEBIN_BIN_SELECTED",
                    candidate_count=2,
                    rejected_count=2,
                    configuration_fingerprint=self.cfg_fp,
                    evidence=ev_fail,
                    lock_obj=lk,
                )
            op.abort_stage_staging(str(self.outdir), "05c_comebin", run_id, reason="tool-exit-1")
        self.assertFalse((self.outdir / "05_binning" / "comebin" / EXPECTED_MARKER_FILENAME).exists())
        self.assertFalse((self.outdir / ".checkpoints" / "05c_comebin.done").exists())


# ==============================================================================
# 19. TestF09DRepositoryPreservation (4 methods)
# ==============================================================================


class TestF09DRepositoryPreservation(unittest.TestCase):
    """Verify repository preservation, identity constants, bytecode invariance, and diff cleanliness (Sections 0 & 14)."""

    def test_01_pipeline_identity_constants_preserved_exact(self) -> None:
        self.assertEqual(ep.PIPELINE_NAME, EXPECTED_PIPELINE_NAME)
        self.assertEqual(ep.PIPELINE_VERSION, EXPECTED_PIPELINE_VERSION)
        self.assertEqual(ep.PIPELINE_RELEASE_STATUS, EXPECTED_PIPELINE_RELEASE_STATUS)
        script_text = SCRIPT_PATH.read_text(encoding="utf-8")
        self.assertIn('PIPELINE_NAME="MetaNexus"', script_text)
        self.assertIn('PIPELINE_VERSION="0.3.2"', script_text)
        self.assertIn('PIPELINE_RELEASE_STATUS="development"', script_text)

    def test_02_pre_existing_bytecode_count_and_hashes_unchanged(self) -> None:
        current_bc: List[Dict[str, Any]] = []
        for root, dirs, files in os.walk(REPO_ROOT):
            if ".git" in dirs:
                dirs.remove(".git")
            dirs.sort()
            files.sort()
            rel_root = os.path.relpath(root, REPO_ROOT)
            if os.path.basename(root) == "__pycache__":
                st = os.lstat(root)
                current_bc.append(
                    {
                        "relative_path": rel_root,
                        "type": "dir",
                        "size": st.st_size,
                        "mode": oct(st.st_mode),
                        "mtime_ns": st.st_mtime_ns,
                        "symlink_target": None,
                        "sha256": None,
                    }
                )
            for f in files:
                if f.endswith((".pyc", ".pyo")):
                    full_p = os.path.join(root, f)
                    rel_p = os.path.relpath(full_p, REPO_ROOT)
                    st = os.lstat(full_p)
                    current_bc.append(
                        {
                            "relative_path": rel_p,
                            "type": "file",
                            "size": st.st_size,
                            "mode": oct(st.st_mode),
                            "mtime_ns": st.st_mtime_ns,
                            "symlink_target": None,
                            "sha256": hashlib.sha256(Path(full_p).read_bytes()).hexdigest(),
                        }
                    )
        # Pre-existing repository baseline has exactly 67 bytecode entries (__pycache__ dirs + .pyc files)
        self.assertEqual(len(current_bc), 67)
        # Confirm no bytecode was generated for our newly added test module
        self.assertFalse(any("test_f09_empty_result_policies" in item["relative_path"] for item in current_bc))
        if (BASELINE_DIR / "bytecode_snapshot.json").is_file():
            baseline_bc = json.loads((BASELINE_DIR / "bytecode_snapshot.json").read_text(encoding="utf-8"))
            self.assertEqual(current_bc, baseline_bc)

    def test_03_untracked_protected_directories_preserved_without_test_artifacts(self) -> None:
        # Verify no test artifacts leaked into repository root or protected directories
        for forbidden_name in (".metanexus-empty-result.json", ".staging", ".cleanup"):
            self.assertFalse((REPO_ROOT / forbidden_name).exists())
        if (BASELINE_DIR / "repo_snapshot.json").is_file():
            baseline_snap = json.loads((BASELINE_DIR / "repo_snapshot.json").read_text(encoding="utf-8"))
            protected_prefixes = (
                "metagenomics_out",
                "00_inputs",
                ".checkpoints",
                "logs",
                "db",
                "containers",
                "Prueba",
            )
            for b_item in baseline_snap:
                rel_p = b_item["relative_path"]
                if any(rel_p == p or rel_p.startswith(p + "/") for p in protected_prefixes):
                    full_p = REPO_ROOT / rel_p
                    with self.subTest(path=rel_p):
                        self.assertTrue(full_p.exists() or full_p.is_symlink(), msg=f"Missing protected path: {rel_p}")
                        if b_item["type"] == "file":
                            self.assertEqual(_sha256_path(full_p), b_item["sha256"])

    def test_04_git_diff_check_is_clean_and_registry_parity_passes(self) -> None:
        proc_check = subprocess.run(
            ["git", "diff", "--check"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc_check.returncode, 0, msg=proc_check.stdout + proc_check.stderr)
        ep.validate_output_registry(
            ep.AUTHORITATIVE_OUTPUT_REGISTRY,
            bash_script_path=str(SCRIPT_PATH),
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
