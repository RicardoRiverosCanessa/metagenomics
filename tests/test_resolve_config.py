#!/usr/bin/env python3
"""Comprehensive test suite for MetaNexus configuration resolution, precedence, and validation."""

import copy
import json
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
RESOLVE_SCRIPT = REPO_ROOT / "scripts" / "resolve_config.py"
SCHEMA_SCRIPT = REPO_ROOT / "scripts" / "config_schema.py"


def run_resolver(args, stdin_data=None, env=None):
    """Run resolve_config.py as a CLI process and return (exit_code, stdout, stderr)."""
    cmd_env = os.environ.copy()
    if env:
        cmd_env.update(env)
    cmd_env["PYTHONDONTWRITEBYTECODE"] = "1"

    proc = subprocess.run(
        [sys.executable, "-B", str(RESOLVE_SCRIPT)] + list(args),
        input=stdin_data,
        capture_output=True,
        text=True,
        env=cmd_env,
        cwd=str(REPO_ROOT),
    )
    return proc.returncode, proc.stdout, proc.stderr


import sys
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from config_schema import BUILTIN_DEFAULTS, PROFILE_DEFAULTS
from resolve_config import resolve_configuration, compute_canonical_serialization


class TestC2ResolverParsing(unittest.TestCase):
    """C2: Parsing and rejection of malformed or invalid JSON configs."""

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_minimal_config(self):
        cfg = self.tmp / "min.json"
        cfg.write_text(json.dumps({"schema_version": "1", "settings": {}}))
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 0, f"Stderr: {err}")
        data = json.loads(out)
        self.assertEqual(data["schema_version"], "1")
        self.assertEqual(data["selected_profile"], "full")

    def test_full_config(self):
        cfg = self.tmp / "full.json"
        cfg.write_text(
            json.dumps(
                {
                    "schema_version": "1",
                    "profile": "taxonomy",
                    "description": "Full valid configuration",
                    "settings": {
                        "reads_dir": "./reads",
                        "outdir": "./out",
                        "threads": 8,
                        "memory": 32,
                        "engine": "apptainer",
                        "run_fastp": True,
                        "binners": ["vamb", "metabinner"],
                    },
                }
            )
        )
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 0, f"Stderr: {err}")
        data = json.loads(out)
        self.assertEqual(data["selected_profile"], "taxonomy")
        self.assertEqual(data["values"]["threads"], 8)
        self.assertEqual(data["values"]["binners"], ["vamb", "metabinner"])

    def test_missing_file_exits_2(self):
        missing = self.tmp / "nonexistent.json"
        rc, out, err = run_resolver(["--config", str(missing)])
        self.assertEqual(rc, 2)
        self.assertIn("not found", err.lower())

    def test_directory_passed_as_file_exits_2(self):
        d = self.tmp / "somedir"
        d.mkdir()
        rc, out, err = run_resolver(["--config", str(d)])
        self.assertEqual(rc, 2)
        self.assertIn("directory", err.lower())

    def test_unreadable_file_exits_2(self):
        cfg = self.tmp / "unreadable.json"
        cfg.write_text('{"schema_version": "1", "settings": {}}')
        cfg.chmod(0o000)
        try:
            rc, out, err = run_resolver(["--config", str(cfg)])
            # If root running, chmod 0 might still be readable, so only assert if permission denied
            if rc != 0:
                self.assertEqual(rc, 2)
        finally:
            cfg.chmod(0o644)

    def test_malformed_json_exits_2(self):
        cfg = self.tmp / "bad.json"
        cfg.write_text('{schema_version: "1", settings: {')
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 2)
        self.assertIn("malformed json", err.lower())

    def test_trailing_comma_exits_2(self):
        cfg = self.tmp / "comma.json"
        cfg.write_text('{"schema_version": "1", "settings": {},}')
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 2)
        self.assertIn("malformed json", err.lower())

    def test_duplicate_key_in_root_exits_2(self):
        cfg = self.tmp / "dup_root.json"
        cfg.write_text('{"schema_version": "1", "schema_version": "1", "settings": {}}')
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 2)
        self.assertIn("duplicate key", err.lower())

    def test_duplicate_key_in_settings_exits_2(self):
        cfg = self.tmp / "dup_settings.json"
        cfg.write_text('{"schema_version": "1", "settings": {"threads": 4, "threads": 8}}')
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 2)
        self.assertIn("duplicate key", err.lower())

    def test_unsupported_schema_version_exits_2(self):
        cfg = self.tmp / "v2.json"
        cfg.write_text('{"schema_version": "2", "settings": {}}')
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 2)
        self.assertIn("unsupported", err.lower())

        cfg_num = self.tmp / "v_num.json"
        cfg_num.write_text('{"schema_version": 1, "settings": {}}')
        rc, out, err = run_resolver(["--config", str(cfg_num)])
        self.assertEqual(rc, 2)

    def test_unknown_top_level_key_exits_2(self):
        cfg = self.tmp / "unknown_top.json"
        cfg.write_text('{"schema_version": "1", "settings": {}, "extra_key": 123}')
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 2)
        self.assertIn("unknown top-level", err.lower())

    def test_unknown_setting_exits_2(self):
        cfg = self.tmp / "unknown_setting.json"
        cfg.write_text('{"schema_version": "1", "settings": {"fictional_tool_option": true}}')
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 2)
        self.assertIn("unknown configuration key", err.lower())

    def test_prohibited_key_exits_2(self):
        for prohibited in ["plan", "dry_run", "versions", "version", "help", "force_stage", "restart_from"]:
            cfg = self.tmp / f"prohibited_{prohibited}.json"
            cfg.write_text(f'{{"schema_version": "1", "settings": {{"{prohibited}": true}}}}')
            rc, out, err = run_resolver(["--config", str(cfg)])
            self.assertEqual(rc, 2, f"Expected exit 2 for prohibited key '{prohibited}', got {rc}")
            self.assertIn("prohibited", err.lower())

    def test_wrong_types_exits_2(self):
        # threads cannot be a numeric string
        cfg1 = self.tmp / "threads_str.json"
        cfg1.write_text('{"schema_version": "1", "settings": {"threads": "16"}}')
        rc, out, err = run_resolver(["--config", str(cfg1)])
        self.assertEqual(rc, 2)

        # run_gtdbtk cannot be a string
        cfg2 = self.tmp / "bool_str.json"
        cfg2.write_text('{"schema_version": "1", "settings": {"run_gtdbtk": "false"}}')
        rc, out, err = run_resolver(["--config", str(cfg2)])
        self.assertEqual(rc, 2)

        # binners cannot be a string
        cfg3 = self.tmp / "binners_str.json"
        cfg3.write_text('{"schema_version": "1", "settings": {"binners": "vamb,comebin"}}')
        rc, out, err = run_resolver(["--config", str(cfg3)])
        self.assertEqual(rc, 2)

    def test_invalid_enums_exits_2(self):
        cfg = self.tmp / "engine_bad.json"
        cfg.write_text('{"schema_version": "1", "settings": {"engine": "docker"}}')
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 2)
        self.assertIn("invalid value", err.lower())

    def test_invalid_ranges_exits_2(self):
        cfg = self.tmp / "threads_neg.json"
        cfg.write_text('{"schema_version": "1", "settings": {"threads": -5}}')
        rc, out, err = run_resolver(["--config", str(cfg)])
        self.assertEqual(rc, 2)

        cfg2 = self.tmp / "min_comp_high.json"
        cfg2.write_text('{"schema_version": "1", "settings": {"min_completeness": 120.0}}')
        rc, out, err = run_resolver(["--config", str(cfg2)])
        self.assertEqual(rc, 2)

    def test_nan_and_infinity_exits_2(self):
        cfg_nan = self.tmp / "nan.json"
        cfg_nan.write_text('{"schema_version": "1", "settings": {"min_completeness": NaN}}')
        rc, out, err = run_resolver(["--config", str(cfg_nan)])
        self.assertEqual(rc, 2)

        cfg_inf = self.tmp / "inf.json"
        cfg_inf.write_text('{"schema_version": "1", "settings": {"min_completeness": Infinity}}')
        rc, out, err = run_resolver(["--config", str(cfg_inf)])
        self.assertEqual(rc, 2)


class TestC3ValidationStages(unittest.TestCase):
    """C3: Per-field schema validation precedes merge; cross-field validation evaluates final values."""

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_per_field_schema_error_fails_even_if_cli_would_override(self):
        # Config has invalid threads: -5. CLI supplies valid threads: 8.
        cfg = self.tmp / "invalid_threads.json"
        cfg.write_text('{"schema_version": "1", "settings": {"threads": -5}}')

        layers = {
            "cli_values": {"threads": 8},
            "explicit_cli_fields": ["threads"],
        }
        layers_file = self.tmp / "layers.json"
        layers_file.write_text(json.dumps(layers))

        rc, out, err = run_resolver(["--config", str(cfg), "--layers-json", str(layers_file)])
        self.assertEqual(rc, 2, "Per-field schema error in config must fail even if overridden by CLI.")

    def test_overridden_cross_field_inconsistency_does_not_fail(self):
        # Config specifies external bins without bins_dir (inconsistent relationship).
        # But CLI overrides bins_source to refined (or provides bins_dir).
        cfg = self.tmp / "external_bins.json"
        cfg.write_text('{"schema_version": "1", "settings": {"bins_source": "external"}}')

        layers = {
            "cli_values": {"bins_source": "refined"},
            "explicit_cli_fields": ["bins_source"],
        }
        layers_file = self.tmp / "layers.json"
        layers_file.write_text(json.dumps(layers))

        rc, out, err = run_resolver(["--config", str(cfg), "--layers-json", str(layers_file)])
        self.assertEqual(rc, 0, f"Overridden cross-field inconsistency must pass. Stderr: {err}")
        data = json.loads(out)
        self.assertEqual(data["values"]["bins_source"], "refined")


class TestC4PrecedenceAndProvenance(unittest.TestCase):
    """C4: Precedence order: built-in → profile → environment → config → CLI."""

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_full_precedence_ladder(self):
        # 1. Built-in defaults: threads="auto"
        res1 = resolve_configuration()
        self.assertEqual(res1["values"]["threads"], "auto")
        self.assertEqual(res1["sources"]["threads"], "builtin")

        # 2. Environment overrides profile/builtin:
        layers_env = {"env_values": {"threads": 4}}
        res2 = resolve_configuration(layers=layers_env)
        self.assertEqual(res2["values"]["threads"], 4)
        self.assertEqual(res2["sources"]["threads"], "environment")

        # 3. Config overrides environment:
        cfg = self.tmp / "cfg.json"
        cfg.write_text('{"schema_version": "1", "settings": {"threads": 8}}')
        res3 = resolve_configuration(config_file=str(cfg), layers=layers_env)
        self.assertEqual(res3["values"]["threads"], 8)
        self.assertEqual(res3["sources"]["threads"], "config")

        # 4. Explicit CLI overrides config:
        layers_cli = {
            "env_values": {"threads": 4},
            "cli_values": {"threads": 16},
            "explicit_cli_fields": ["threads"],
        }
        res4 = resolve_configuration(config_file=str(cfg), layers=layers_cli)
        self.assertEqual(res4["values"]["threads"], 16)
        self.assertEqual(res4["sources"]["threads"], "cli")

    def test_tmpdir_precedence_special_order(self):
        # Exact order: CLI > config > environment > fallback
        cfg = self.tmp / "tmp_cfg.json"
        cfg.write_text('{"schema_version": "1", "settings": {"tmpdir": "/cfg/tmp"}}')

        # Fallback when nothing set
        r_fb = resolve_configuration(layers={"outdir_default_tmp": "/out/.tmp"})
        self.assertEqual(r_fb["sources"]["tmpdir"], "builtin-fallback")

        # Env overrides fallback
        r_env = resolve_configuration(layers={"env_values": {"tmpdir": "/env/tmp"}})
        self.assertEqual(r_env["values"]["tmpdir"], "/env/tmp")
        self.assertEqual(r_env["sources"]["tmpdir"], "environment")

        # Config overrides env
        r_cfg = resolve_configuration(config_file=str(cfg), layers={"env_values": {"tmpdir": "/env/tmp"}})
        self.assertEqual(r_cfg["values"]["tmpdir"], "/cfg/tmp")
        self.assertEqual(r_cfg["sources"]["tmpdir"], "config")

        # CLI overrides config
        r_cli = resolve_configuration(
            config_file=str(cfg),
            layers={
                "env_values": {"tmpdir": "/env/tmp"},
                "cli_values": {"tmpdir": "/cli/tmp"},
                "explicit_cli_fields": ["tmpdir"],
            },
        )
        self.assertEqual(r_cli["values"]["tmpdir"], "/cli/tmp")
        self.assertEqual(r_cli["sources"]["tmpdir"], "cli")


class TestC5ProfileResolution(unittest.TestCase):
    """C5: Profile selector precedence and default application."""

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_config_profile_selection(self):
        cfg = self.tmp / "prof.json"
        cfg.write_text('{"schema_version": "1", "profile": "taxonomy", "settings": {}}')
        res = resolve_configuration(config_file=str(cfg))
        self.assertEqual(res["selected_profile"], "taxonomy")
        self.assertEqual(res["sources"]["profile"], "config")
        self.assertFalse(res["values"]["run_megahit"])
        self.assertEqual(res["sources"]["run_megahit"], "profile")

    def test_cli_profile_overrides_config(self):
        cfg = self.tmp / "prof.json"
        cfg.write_text('{"schema_version": "1", "profile": "taxonomy", "settings": {}}')
        res = resolve_configuration(
            config_file=str(cfg),
            layers={"explicit_cli_profile": "assembly"},
        )
        self.assertEqual(res["selected_profile"], "assembly")
        self.assertEqual(res["sources"]["profile"], "cli")
        self.assertTrue(res["values"]["run_megahit"])
        self.assertFalse(res["values"]["run_kraken2"])


class TestC6PresenceNullListsAndPaths(unittest.TestCase):
    """C6: Presence, null clearing, list replacement, and path resolution."""

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_nullable_clears_inherited(self):
        cfg = self.tmp / "null_stop.json"
        cfg.write_text('{"schema_version": "1", "settings": {"stop_after": null}}')
        res = resolve_configuration(config_file=str(cfg))
        self.assertIsNone(res["values"]["stop_after"])
        self.assertEqual(res["sources"]["stop_after"], "config")

    def test_config_relative_path_resolved_from_config_dir(self):
        sub = self.tmp / "subdir"
        sub.mkdir()
        cfg = sub / "sub_cfg.json"
        cfg.write_text('{"schema_version": "1", "settings": {"reads_dir": "./my_reads"}}')

        res = resolve_configuration(config_file=str(cfg))
        expected_path = str((sub / "my_reads").resolve())
        self.assertEqual(res["values"]["reads_dir"], expected_path)

    def test_config_array_replaces_lower_precedence(self):
        cfg = self.tmp / "binners.json"
        cfg.write_text('{"schema_version": "1", "settings": {"binners": ["comebin"]}}')
        res = resolve_configuration(config_file=str(cfg))
        self.assertEqual(res["values"]["binners"], ["comebin"])


class TestC8TerminalAndPrintConfig(unittest.TestCase):
    """C8: --print-config formatting and read-only behavior."""

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_print_config_text_format(self):
        cfg = self.tmp / "cfg.json"
        cfg.write_text('{"schema_version": "1", "settings": {"threads": 8}}')
        rc, out, err = run_resolver(["--config", str(cfg), "--print-config", "--print-config-format", "text"])
        self.assertEqual(rc, 0)
        self.assertIn("MetaNexus 0.3.2 effective configuration", out)
        self.assertIn("Digest:", out)
        self.assertIn("FIELD", out)
        self.assertIn("SOURCE", out)
        self.assertIn("threads", out)
        self.assertIn("config", out)

    def test_print_config_json_format_is_clean(self):
        cfg = self.tmp / "cfg.json"
        cfg.write_text('{"schema_version": "1", "settings": {"threads": 8}}')
        rc, out, err = run_resolver(["--config", str(cfg), "--print-config", "--print-config-format", "json"])
        self.assertEqual(rc, 0)
        data = json.loads(out)
        self.assertEqual(data["schema_version"], "1")
        self.assertEqual(data["pipeline"]["name"], "MetaNexus")
        self.assertIn("effective_config_digest", data)
        self.assertEqual(data["effective_config"]["threads"]["value"], 8)
        self.assertEqual(data["effective_config"]["threads"]["source"], "config")


class TestC9DeterministicDigest(unittest.TestCase):
    """C9: Deterministic serialization and SHA-256 digest computation."""

    def test_same_effective_gives_same_digest_regardless_of_provenance(self):
        res1 = resolve_configuration(layers={"cli_values": {"threads": 4}, "explicit_cli_fields": ["threads"]})
        cfg_dict = {"schema_version": "1", "settings": {"threads": 4}}
        res2 = resolve_configuration(layers={"builtin_defaults": {**BUILTIN_DEFAULTS, "threads": 4}})
        self.assertEqual(res1["effective_config_digest"], res2["effective_config_digest"])

    def test_terminal_actions_excluded_from_canonical_digest(self):
        canonical_json, digest, d = compute_canonical_serialization(BUILTIN_DEFAULTS)
        self.assertNotIn("help", d)
        self.assertNotIn("version", d)
        self.assertNotIn("print_config", d)
        self.assertNotIn("plan", d)


if __name__ == "__main__":
    unittest.main()
