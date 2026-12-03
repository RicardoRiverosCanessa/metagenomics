#!/usr/bin/env python3
"""Tests for CLI stabilization, option rules, profiles, and baseline precedence.

Phase A Mandatory Stabilization Gate Verification Suite.
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

# Ensure repo root is on sys.path
REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.config_schema import (
    CANONICAL_FIELDS,
    SUPPORTED_ENV_FIELDS,
    get_canonical_field,
    get_supported_env_field,
    normalize_env_value,
)

PIPELINE_SCRIPT = REPO_ROOT / "run_metagenomics_pipeline.sh"


def run_pipeline(*args, env=None, check=False) -> subprocess.CompletedProcess:
    """Run pipeline script with PYTHONDONTWRITEBYTECODE=1."""
    full_env = dict(os.environ)
    full_env["PYTHONDONTWRITEBYTECODE"] = "1"
    if env:
        full_env.update(env)
    
    cmd = ["bash", str(PIPELINE_SCRIPT), *args]
    return subprocess.run(
        cmd,
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        env=full_env,
        check=check,
    )


class TestRegistryCompleteness(unittest.TestCase):
    """Verify registry completeness and strict authority split (A3, A4)."""

    def setUp(self):
        res = run_pipeline("--dump-cli-registry")
        self.assertEqual(res.returncode, 0, f"Failed to dump CLI registry: {res.stderr}")
        self.registry = json.loads(res.stdout)
        self.registry_by_opt = {item["cli_option"]: item for item in self.registry}
        self.registry_by_field = {}
        for item in self.registry:
            self.registry_by_field.setdefault(item["canonical_field"], []).append(item)

    def test_registry_fields_complete_and_valid(self):
        """Every entry in Bash CLI registry has valid metadata and maps to config_schema.py."""
        self.assertGreater(len(self.registry), 30, "Registry should contain all options.")
        for item in self.registry:
            opt = item["cli_option"]
            self.assertTrue(opt.startswith("-"), f"Option '{opt}' must start with '-'")
            field = item["canonical_field"]
            self.assertTrue(field, f"Option '{opt}' must have a canonical_field")
            
            # Check presence in config_schema.py
            schema_entry = get_canonical_field(field)
            self.assertIsNotNone(
                schema_entry,
                f"Canonical field '{field}' for option '{opt}' missing in config_schema.py",
            )
            
            # Classification consistency
            self.assertEqual(
                item["terminal_or_persistent"],
                schema_entry["terminal_or_persistent"],
                f"terminal_or_persistent mismatch for field '{field}'",
            )
            self.assertEqual(
                item["config_eligible"],
                schema_entry["provisional_config_eligible"],
                f"config_eligible mismatch for field '{field}'",
            )

    def test_help_output_options_inventoried(self):
        """Every option in --help, --versions --help, and --plan --help is inventoried."""
        help_outputs = []
        for help_cmd in [["-h"], ["--versions", "-h"], ["--plan", "-h"]]:
            res = run_pipeline(*help_cmd)
            self.assertEqual(res.returncode, 0)
            help_outputs.append(res.stdout)

        all_registered_opts = set(self.registry_by_opt.keys())
        for item in self.registry:
            all_registered_opts.update(item["aliases"])
            if item.get("boolean_pair"):
                all_registered_opts.add(item["boolean_pair"]["positive"])
                all_registered_opts.add(item["boolean_pair"]["negative"])

        # Collect options mentioned in help text
        import re
        opt_pattern = re.compile(r"^\s+((?:-[a-zA-Z0-9],?\s+)?--[a-zA-Z0-9-]+)")
        all_help_opts = set()
        for text in help_outputs:
            for line in text.splitlines():
                m = opt_pattern.match(line)
                if m:
                    tokens = m.group(1).replace(",", "").split()
                    for t in tokens:
                        if t.startswith("--"):
                            all_help_opts.add(t)

        for help_opt in all_help_opts:
            self.assertIn(
                help_opt,
                all_registered_opts,
                f"Option '{help_opt}' found in help output but missing in Bash CLI registry",
            )

    def test_aliases_map_to_same_canonical_field(self):
        """Aliases map to the exact same canonical field."""
        alias_pairs = [
            ("--taxonomy-only", "--profile", "profile"),
            ("--assembly-only", "--profile", "profile"),
            ("-r", "--reads-dir", "reads_dir"),
            ("-a", "--assembly-in", "assembly_in"),
            ("-o", "--outdir", "outdir"),
            ("-t", "--threads", "threads"),
            ("-m", "--memory", "memory"),
            ("-e", "--engine", "engine"),
            ("-V", "--version", "version"),
            ("-h", "--help", "help"),
            ("--refinement", "--refinement-mode", "refinement_mode"),
            ("--no-refinement", "--refinement-mode", "refinement_mode"),
        ]
        for alias, primary, expected_field in alias_pairs:
            primary_entry = self.registry_by_opt.get(primary)
            self.assertIsNotNone(primary_entry, f"Primary option '{primary}' missing in registry")
            self.assertEqual(primary_entry["canonical_field"], expected_field)
            self.assertIn(alias, primary_entry["aliases"])

    def test_terminal_and_one_shot_not_config_eligible(self):
        """Terminal actions and one-shot controls are strictly not config-eligible."""
        cli_only = [
            "help", "version", "versions", "versions_all", "versions_deep",
            "versions_format", "strict_versions", "timeout", "plan",
            "plan_format", "plan_details", "strict_plan", "dry_run",
            "force", "resume", "force_stage", "restart_from",
        ]
        for field in cli_only:
            schema_entry = get_canonical_field(field)
            self.assertIsNotNone(schema_entry, f"Field '{field}' missing in schema")
            self.assertFalse(schema_entry["provisional_config_eligible"], f"Field '{field}' should not be config-eligible")

    def test_environment_sources_closed(self):
        """Every environment_source in CLI registry belongs to SUPPORTED_ENV_FIELDS."""
        for item in self.registry:
            env_src = item.get("environment_source")
            if env_src:
                self.assertIn(
                    env_src,
                    SUPPORTED_ENV_FIELDS,
                    f"Option '{item['cli_option']}' references unsupported env var '{env_src}'",
                )


class TestDefaultsAndExplicitness(unittest.TestCase):
    """Verify built-in defaults and explicit CLI presence tracking (A5, A9)."""

    def test_default_invocation_has_no_explicit_fields(self):
        """Default invocation has empty explicit_fields list."""
        res = run_pipeline("--internal-dump-state")
        self.assertEqual(res.returncode, 0, res.stderr)
        state = json.loads(res.stdout)
        self.assertEqual(state["explicit_fields"], [])
        self.assertEqual(state["effective_values"]["profile"], "full")
        self.assertEqual(state["effective_values"]["threads"], "auto")
        self.assertEqual(state["effective_values"]["memory"], "auto")
        self.assertEqual(state["effective_values"]["engine"], "apptainer")
        self.assertEqual(state["effective_values"]["run_megahit"], True)
        self.assertEqual(state["effective_values"]["run_kraken2"], True)

    def test_explicit_value_equal_to_default_remains_explicit(self):
        """An option explicitly provided with its default value is tracked as explicit."""
        res = run_pipeline("--engine", "apptainer", "--profile", "full", "--internal-dump-state")
        self.assertEqual(res.returncode, 0, res.stderr)
        state = json.loads(res.stdout)
        self.assertIn("engine", state["explicit_fields"])
        self.assertIn("profile", state["explicit_fields"])
        self.assertNotIn("memory", state["explicit_fields"])

    def test_omitted_options_remain_inherited(self):
        """Options not explicitly provided are not in explicit_fields."""
        res = run_pipeline("--threads", "8", "--internal-dump-state")
        self.assertEqual(res.returncode, 0, res.stderr)
        state = json.loads(res.stdout)
        self.assertEqual(state["explicit_fields"], ["threads"])
        self.assertNotIn("memory", state["explicit_fields"])
        self.assertNotIn("run_gtdbtk", state["explicit_fields"])

    def test_determinism_identical_invocations(self):
        """Identical invocations produce identical state."""
        res1 = run_pipeline("-t", "4", "--profile", "taxonomy", "--internal-dump-state")
        res2 = run_pipeline("--threads", "4", "--taxonomy-only", "--internal-dump-state")
        self.assertEqual(res1.returncode, 0)
        self.assertEqual(res2.returncode, 0)
        state1 = json.loads(res1.stdout)
        state2 = json.loads(res2.stdout)
        self.assertEqual(state1["effective_values"], state2["effective_values"])
        self.assertEqual(state1["explicit_fields"], state2["explicit_fields"])


class TestProfileResolutionAndPrecedence(unittest.TestCase):
    """Verify profile selection and profile defaults application (A6)."""

    def test_profile_taxonomy_defaults(self):
        """Taxonomy profile activates kraken2/bracken and deactivates assembly/binning."""
        res = run_pipeline("--profile", "taxonomy", "--internal-dump-state")
        self.assertEqual(res.returncode, 0, res.stderr)
        state = json.loads(res.stdout)
        values = state["effective_values"]
        self.assertEqual(values["profile"], "taxonomy")
        self.assertTrue(values["run_kraken2"])
        self.assertFalse(values["run_megahit"])
        self.assertFalse(values["run_mapping"])
        self.assertFalse(values["run_binning"])
        self.assertEqual(values["refinement_mode"], "never")
        self.assertFalse(values["run_checkm2"])
        self.assertFalse(values["run_gtdbtk"])

    def test_profile_assembly_defaults(self):
        """Assembly profile activates megahit/binning and deactivates kraken2."""
        res = run_pipeline("--profile", "assembly", "--internal-dump-state")
        self.assertEqual(res.returncode, 0, res.stderr)
        state = json.loads(res.stdout)
        values = state["effective_values"]
        self.assertEqual(values["profile"], "assembly")
        self.assertFalse(values["run_kraken2"])
        self.assertTrue(values["run_megahit"])
        self.assertTrue(values["run_mapping"])
        self.assertTrue(values["run_binning"])

    def test_profile_aliases(self):
        """--taxonomy-only and --assembly-only behave identically to --profile."""
        res_tax = run_pipeline("--taxonomy-only", "--internal-dump-state")
        res_prof = run_pipeline("--profile", "taxonomy", "--internal-dump-state")
        self.assertEqual(json.loads(res_tax.stdout)["effective_values"], json.loads(res_prof.stdout)["effective_values"])

        res_asm = run_pipeline("--assembly-only", "--internal-dump-state")
        res_prof_asm = run_pipeline("--profile", "assembly", "--internal-dump-state")
        self.assertEqual(json.loads(res_asm.stdout)["effective_values"], json.loads(res_prof_asm.stdout)["effective_values"])

    def test_unknown_profile_fails_with_exit_2(self):
        """Invalid profile name exits with code 2."""
        res = run_pipeline("--profile", "nonexistent_profile")
        self.assertEqual(res.returncode, 2)
        self.assertIn("Invalid profile", res.stderr)

    def test_explicit_cli_overrides_profile_defaults(self):
        """Explicit CLI option overrides profile defaults."""
        res = run_pipeline("--profile", "taxonomy", "--megahit", "--internal-dump-state")
        self.assertEqual(res.returncode, 0, res.stderr)
        state = json.loads(res.stdout)
        self.assertTrue(state["effective_values"]["run_megahit"])
        self.assertIn("run_megahit", state["explicit_fields"])
        self.assertTrue(state["effective_values"]["run_kraken2"])


class TestBooleansScalarsAndLists(unittest.TestCase):
    """Verify paired booleans, repeated scalars, and list replacement semantics (A5)."""

    def test_paired_booleans_last_occurrence_wins(self):
        """Paired opposite booleans use the last explicit occurrence."""
        # --gtdbtk followed by --no-gtdbtk -> false
        res1 = run_pipeline("--gtdbtk", "--no-gtdbtk", "--internal-dump-state")
        self.assertEqual(res1.returncode, 0)
        self.assertFalse(json.loads(res1.stdout)["effective_values"]["run_gtdbtk"])

        # --no-gtdbtk followed by --gtdbtk -> true
        res2 = run_pipeline("--no-gtdbtk", "--gtdbtk", "--internal-dump-state")
        self.assertEqual(res2.returncode, 0)
        self.assertTrue(json.loads(res2.stdout)["effective_values"]["run_gtdbtk"])

        # --fastp followed by --no-fastp -> false
        res3 = run_pipeline("--fastp", "--no-fastp", "--internal-dump-state")
        self.assertEqual(res3.returncode, 0)
        self.assertFalse(json.loads(res3.stdout)["effective_values"]["run_fastp"])

    def test_repeated_scalars_last_occurrence_wins(self):
        """Repeated scalar options apply last occurrence."""
        res = run_pipeline("-t", "2", "-t", "8", "-m", "16", "-m", "32", "--internal-dump-state")
        self.assertEqual(res.returncode, 0)
        values = json.loads(res.stdout)["effective_values"]
        self.assertEqual(values["threads"], "8")
        self.assertEqual(values["memory"], "32")

    def test_binners_list_replacement_semantic(self):
        """--binners replaces previous binners list, preserving ordering and deduplicating."""
        # Single flag
        res1 = run_pipeline("--binners", "vamb", "--internal-dump-state")
        self.assertEqual(res1.returncode, 0)
        self.assertEqual(json.loads(res1.stdout)["effective_values"]["binners"], ["vamb"])

        # Repeated flag replaces earlier one
        res2 = run_pipeline("--binners", "vamb", "--binners", "metabinner,comebin", "--internal-dump-state")
        self.assertEqual(res2.returncode, 0)
        self.assertEqual(json.loads(res2.stdout)["effective_values"]["binners"], ["metabinner", "comebin"])


class TestEnvironmentPrecedenceAndFiltering(unittest.TestCase):
    """Verify supported environment variable handling and unsupported isolation (A7, A9)."""

    def test_supported_env_var_participates(self):
        """Supported environment variables override profile/built-in defaults when CLI is omitted."""
        res = run_pipeline("--internal-dump-state", env={"THREADS": "16", "MEMORY": "64"})
        self.assertEqual(res.returncode, 0)
        values = json.loads(res.stdout)["effective_values"]
        self.assertEqual(values["threads"], "16")
        self.assertEqual(values["memory"], "64")

    def test_explicit_cli_overrides_supported_env(self):
        """Explicit CLI value overrides supported environment variable."""
        res = run_pipeline("-t", "4", "--internal-dump-state", env={"THREADS": "16"})
        self.assertEqual(res.returncode, 0)
        values = json.loads(res.stdout)["effective_values"]
        self.assertEqual(values["threads"], "4")

    def test_unsupported_env_var_ignored(self):
        """Unsupported environment variables do not alter pipeline configuration."""
        # RUN_MEGAHIT is not in SUPPORTED_ENV_FIELDS; under profile full it must stay true
        res = run_pipeline("--internal-dump-state", env={"RUN_MEGAHIT": "false", "UNSUPPORTED_TEST_FLAG": "yes"})
        self.assertEqual(res.returncode, 0)
        values = json.loads(res.stdout)["effective_values"]
        self.assertTrue(values["run_megahit"], "RUN_MEGAHIT in env must not override profile full")

    def test_tmpdir_precedence(self):
        """TMPDIR precedence: CLI > TMPDIR env > fallback (OUTDIR/.tmp)."""
        with tempfile.TemporaryDirectory() as td:
            td_cli = Path(td) / "cli_tmp"
            td_env = Path(td) / "env_tmp"
            td_cli.mkdir()
            td_env.mkdir()

            # 1. CLI wins over env
            res1 = run_pipeline("--tmpdir", str(td_cli), "--internal-dump-state", env={"TMPDIR": str(td_env)})
            self.assertEqual(res1.returncode, 0)
            st1 = json.loads(res1.stdout)["effective_values"]
            self.assertEqual(st1["tmpdir"], str(td_cli))

            # 2. Env wins when CLI omitted
            res2 = run_pipeline("--internal-dump-state", env={"TMPDIR": str(td_env)})
            self.assertEqual(res2.returncode, 0)
            st2 = json.loads(res2.stdout)["effective_values"]
            self.assertEqual(st2["tmpdir_env"], str(td_env))


class TestTerminalModesAndPreparse(unittest.TestCase):
    """Verify terminal modes, exact-token preparse, and conflict detection (A8, A10)."""

    def test_version_immediate_exact_token(self):
        """--version prints identity immediately even with incomplete operational options."""
        cases = [
            ["--version"],
            ["-V"],
            ["--profile", "--version"],
            ["--config", "--version"],
            ["--version", "--config"],
            ["--version", "--config", "nonexistent.json"],
        ]
        for c in cases:
            res = run_pipeline(*c)
            self.assertEqual(res.returncode, 0, f"Failed for case {c}: {res.stderr}")
            self.assertIn("MetaNexus 0.3.2 (development)", res.stdout)

    def test_conflicting_terminal_modes_exit_2(self):
        """Incompatible terminal modes exit with code 2."""
        conflicts = [
            ["--version", "--versions"],
            ["--plan", "--version"],
            ["--plan", "--versions"],
            ["--plan", "--dry-run"],
            ["--plan-format", "json"],
            ["--strict-plan"],
        ]
        for c in conflicts:
            res = run_pipeline(*c)
            self.assertEqual(res.returncode, 2, f"Expected code 2 for {c}, got {res.returncode}")


class TestMakefileForwarding(unittest.TestCase):
    """Verify Makefile forwarding behavior (A11)."""

    def test_makefile_empty_vars_do_not_emit_flags(self):
        """Makefile does not emit empty options when variables are empty."""
        makefile_path = REPO_ROOT / "Makefile"
        content = makefile_path.read_text()
        self.assertIn('$(if $(strip $(READS_DIR)),--reads-dir "$(READS_DIR)")', content)
        self.assertIn('$(if $(filter no false 0,$(RUN_MEGAHIT)),--no-megahit)', content)


if __name__ == "__main__":
    unittest.main()
