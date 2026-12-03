#!/usr/bin/env python3
"""Authoritative configuration resolver and precedence merger for MetaNexus.

Loads versioned JSON configurations, validates schema and constraints,
merges layers deterministically according to normative precedence, computes
canonical serialization and cryptographic digest, and emits clean outputs.
"""

import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

# Ensure scripts dir is in sys.path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from config_schema import (  # noqa: E402
    BUILTIN_DEFAULTS,
    CANONICAL_FIELDS,
    PROFILE_DEFAULTS,
    PROHIBITED_CONFIG_KEYS,
    SUPPORTED_ENV_FIELDS,
    VALID_PROFILES,
)

PIPELINE_NAME = "MetaNexus"
PIPELINE_VERSION = "0.3.2"
PIPELINE_RELEASE_STATUS = "development"
SCHEMA_VERSION = "1"


def detect_duplicate_keys(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    """Object pairs hook for json.loads that raises ValueError on duplicate keys."""
    seen: Set[str] = set()
    result: Dict[str, Any] = {}
    for key, value in pairs:
        if key in seen:
            raise ValueError(f"Duplicate key '{key}' in JSON configuration")
        seen.add(key)
        result[key] = value
    return result


def reject_constants(c: str) -> None:
    """Parse constant hook for json.loads that rejects NaN and Infinity."""
    raise ValueError(f"Invalid non-standard JSON constant: '{c}'")


def load_raw_json_config(config_path: str) -> Dict[str, Any]:
    """Parse JSON configuration file exactly once, rejecting invalid JSON and duplicate keys."""
    if not os.path.exists(config_path):
        sys.stderr.write(f"[ERROR] Configuration file not found: {config_path}\n")
        sys.exit(2)

    if os.path.isdir(config_path):
        sys.stderr.write(f"[ERROR] Configuration path is a directory, not a file: {config_path}\n")
        sys.exit(2)

    try:
        with open(config_path, "r", encoding="utf-8") as f:
            content = f.read()
    except Exception as e:
        sys.stderr.write(f"[ERROR] Failed to read configuration file '{config_path}': {e}\n")
        sys.exit(2)

    try:
        data = json.loads(
            content,
            object_pairs_hook=detect_duplicate_keys,
            parse_constant=reject_constants,
        )
    except json.JSONDecodeError as e:
        sys.stderr.write(f"[ERROR] Malformed JSON in configuration file '{config_path}': {e}\n")
        sys.exit(2)
    except ValueError as e:
        sys.stderr.write(f"[ERROR] Invalid JSON in configuration file '{config_path}': {e}\n")
        sys.exit(2)

    if not isinstance(data, dict):
        sys.stderr.write(f"[ERROR] Configuration root in '{config_path}' must be a JSON object.\n")
        sys.exit(2)

    return data


def validate_config_structure(
    raw_data: Dict[str, Any], config_file_path: str
) -> Tuple[Dict[str, Any], Optional[str], Optional[str]]:
    """Validate top-level keys, prohibited keys, per-field schema, and resolve config-relative paths.

    Returns:
        (validated_settings, config_profile, config_description)
    """
    config_dir = os.path.dirname(os.path.abspath(config_file_path))

    # Top-level required keys
    if "schema_version" not in raw_data:
        sys.stderr.write(
            f"[ERROR] Configuration in '{config_file_path}' missing required 'schema_version'.\n"
        )
        sys.exit(2)

    schema_ver = raw_data["schema_version"]
    if schema_ver != SCHEMA_VERSION:
        sys.stderr.write(
            f"[ERROR] Unsupported schema_version '{schema_ver}' in '{config_file_path}' (expected '{SCHEMA_VERSION}').\n"
        )
        sys.exit(2)

    if "settings" not in raw_data:
        sys.stderr.write(
            f"[ERROR] Configuration in '{config_file_path}' missing required 'settings' object.\n"
        )
        sys.exit(2)

    if not isinstance(raw_data["settings"], dict):
        sys.stderr.write(
            f"[ERROR] Top-level 'settings' in '{config_file_path}' must be a JSON object.\n"
        )
        sys.exit(2)

    # Top-level allowed keys
    allowed_top_keys = {"schema_version", "settings", "profile", "description"}
    for k in raw_data.keys():
        if k not in allowed_top_keys:
            sys.stderr.write(f"[ERROR] Unknown top-level configuration key: '{k}'\n")
            sys.exit(2)

    config_profile = raw_data.get("profile")
    if config_profile is not None:
        if not isinstance(config_profile, str) or not config_profile.strip():
            sys.stderr.write("[ERROR] Top-level 'profile' must be a non-empty string.\n")
            sys.exit(2)
        if config_profile not in VALID_PROFILES:
            sys.stderr.write(
                f"[ERROR] Invalid profile '{config_profile}' in config (expected {', '.join(VALID_PROFILES)}).\n"
            )
            sys.exit(2)

    config_description = raw_data.get("description")
    if config_description is not None and not isinstance(config_description, str):
        sys.stderr.write("[ERROR] Top-level 'description' must be a string.\n")
        sys.exit(2)

    raw_settings = raw_data["settings"]
    validated_settings: Dict[str, Any] = {}

    # Check prohibited keys
    for k in raw_settings.keys():
        if k in PROHIBITED_CONFIG_KEYS:
            sys.stderr.write(f"[ERROR] Prohibited configuration key in settings: '{k}'\n")
            sys.exit(2)
        if k not in CANONICAL_FIELDS:
            sys.stderr.write(f"[ERROR] Unknown configuration key in settings: '{k}'\n")
            sys.exit(2)
        field_def = CANONICAL_FIELDS[k]
        if not field_def.get("config_eligible", False):
            sys.stderr.write(f"[ERROR] Option '{k}' is not eligible for configuration file.\n")
            sys.exit(2)

    # Per-field validation (pre-merge)
    for k, val in raw_settings.items():
        field_def = CANONICAL_FIELDS[k]
        nullable = field_def.get("nullable", False)

        if val is None:
            if not nullable:
                sys.stderr.write(f"[ERROR] Field '{k}' is not nullable and cannot be null.\n")
                sys.exit(2)
            validated_settings[k] = None
            continue

        json_type = field_def.get("json_type")

        if json_type == "boolean":
            if not isinstance(val, bool):
                sys.stderr.write(
                    f"[ERROR] Field '{k}' must be a boolean (got {type(val).__name__}: {val!r}).\n"
                )
                sys.exit(2)
            validated_settings[k] = val

        elif json_type == "integer":
            if not isinstance(val, int) or isinstance(val, bool):
                sys.stderr.write(
                    f"[ERROR] Field '{k}' must be an integer (got {type(val).__name__}: {val!r}).\n"
                )
                sys.exit(2)
            _validate_num_ranges(k, val, field_def)
            validated_settings[k] = val

        elif json_type == "number":
            if (not isinstance(val, (int, float)) or isinstance(val, bool)) or not math.isfinite(val):
                sys.stderr.write(
                    f"[ERROR] Field '{k}' must be a finite number (got {type(val).__name__}: {val!r}).\n"
                )
                sys.exit(2)
            _validate_num_ranges(k, float(val), field_def)
            validated_settings[k] = float(val)

        elif json_type == "string_or_integer":
            if isinstance(val, bool):
                sys.stderr.write(f"[ERROR] Field '{k}' cannot be a boolean.\n")
                sys.exit(2)
            if isinstance(val, int):
                _validate_num_ranges(k, val, field_def)
                validated_settings[k] = val
            elif isinstance(val, str):
                allowed = field_def.get("allowed_values") or ["auto"]
                if val not in allowed:
                    sys.stderr.write(
                        f"[ERROR] Field '{k}' accepts integer or {allowed}, but got '{val}'.\n"
                    )
                    sys.exit(2)
                validated_settings[k] = val
            else:
                sys.stderr.write(
                    f"[ERROR] Field '{k}' must be an integer or allowed string (got {type(val).__name__}).\n"
                )
                sys.exit(2)

        elif json_type == "string":
            if not isinstance(val, str):
                sys.stderr.write(
                    f"[ERROR] Field '{k}' must be a string (got {type(val).__name__}: {val!r}).\n"
                )
                sys.exit(2)
            if not val.strip():
                if field_def.get("path_semantics") or field_def.get("allowed_values"):
                    sys.stderr.write(f"[ERROR] Field '{k}' cannot be an empty string.\n")
                    sys.exit(2)

            allowed = field_def.get("allowed_values")
            if allowed and val not in allowed:
                sys.stderr.write(
                    f"[ERROR] Invalid value for '{k}': '{val}'. Allowed: {', '.join(allowed)}\n"
                )
                sys.exit(2)

            if field_def.get("path_semantics") and val.strip():
                # Resolve config-relative paths relative to the config file's parent dir
                if not os.path.isabs(val):
                    val = os.path.normpath(os.path.join(config_dir, val))
                else:
                    val = os.path.normpath(val)

            validated_settings[k] = val

        elif json_type == "array":
            if not isinstance(val, list):
                sys.stderr.write(
                    f"[ERROR] Field '{k}' must be an array of strings (got {type(val).__name__}).\n"
                )
                sys.exit(2)
            for item in val:
                if not isinstance(item, str) or not item.strip():
                    sys.stderr.write(f"[ERROR] Field '{k}' elements must be non-empty strings.\n")
                    sys.exit(2)
            allowed = field_def.get("allowed_values")
            if allowed:
                for item in val:
                    if item not in allowed:
                        sys.stderr.write(
                            f"[ERROR] Invalid element '{item}' in array '{k}'. Allowed: {', '.join(allowed)}\n"
                        )
                        sys.exit(2)
            if field_def.get("duplicate_policy") == "error":
                if len(set(val)) != len(val):
                    sys.stderr.write(f"[ERROR] Array '{k}' contains duplicate items.\n")
                    sys.exit(2)
            validated_settings[k] = val

        else:
            validated_settings[k] = val

    return validated_settings, config_profile, config_description


def _validate_num_ranges(key: str, val: float, field_def: Dict[str, Any]) -> None:
    """Validate numeric minimum and maximum constraints."""
    minimum = field_def.get("minimum")
    maximum = field_def.get("maximum")
    if minimum is not None and val < minimum:
        sys.stderr.write(f"[ERROR] Field '{key}' must be >= {minimum} (got {val}).\n")
        sys.exit(2)
    if maximum is not None and val > maximum:
        sys.stderr.write(f"[ERROR] Field '{key}' must be <= {maximum} (got {val}).\n")
        sys.exit(2)


def cross_field_validate(
    effective: Dict[str, Any], provenances: Dict[str, str]
) -> None:
    """Validate final effective values after layered merge."""
    outdir = effective.get("outdir")
    if not outdir:
        sys.stderr.write("[ERROR] Effective 'outdir' must not be empty.\n")
        sys.exit(2)

    outdir_abs = os.path.abspath(outdir)
    tmpdir = effective.get("tmpdir")

    # TMPDIR location check
    if tmpdir:
        tmpdir_abs = os.path.abspath(tmpdir)
        tmp_prov = provenances.get("tmpdir", "builtin-fallback")
        if tmp_prov != "builtin-fallback":
            if tmpdir_abs == outdir_abs or tmpdir_abs.startswith(outdir_abs + os.sep):
                sys.stderr.write(
                    f"[ERROR] Temporary directory inside OUTDIR (source={tmp_prov}): {tmpdir}.\n"
                    f"        Use --tmpdir with a path outside {outdir_abs}.\n"
                )
                sys.exit(2)
            if tmpdir_abs == "/":
                sys.stderr.write(f"[ERROR] Refusing filesystem root as tmpdir: {tmpdir}\n")
                sys.exit(2)

    # Reads dir mutual exclusion
    reads_dir = effective.get("reads_dir")
    clean_reads_dir = effective.get("clean_reads_dir")
    if reads_dir and clean_reads_dir:
        sys.stderr.write("[ERROR] --reads-dir and --clean-reads-dir are mutually exclusive.\n")
        sys.exit(2)

    # Start-from / stop-after range ordering
    start_from = effective.get("start_from")
    stop_after = effective.get("stop_after")
    if start_from and stop_after:
        _stage_order_map = {
            "01_fastp": 1, "fastp": 1,
            "03_kraken2": 2, "kraken2": 2,
            "02_megahit": 3, "megahit": 3,
            "04_mapping": 4, "mapping": 4,
            "05a_vamb": 5, "vamb": 5,
            "05b_metabinner": 6, "metabinner": 6,
            "05c_comebin": 7, "comebin": 7,
            "06_refinement": 8, "refinement": 8,
            "07_reassembly": 9, "reassembly": 9,
            "08_checkm2": 10, "checkm2": 10,
            "09_filter_mags": 11, "mag-filtering": 11,
            "10_gtdbtk": 12, "gtdbtk": 12,
            "11_coverm": 13, "coverm": 13,
            "12a_taxonomy_summary": 14, "taxonomy-summary": 14,
            "12b_mag_summary": 15, "mag-summary": 15,
            "12c_run_overview": 16, "run-overview": 16,
        }
        start_ord = _stage_order_map.get(str(start_from))
        stop_ord = _stage_order_map.get(str(stop_after))
        if start_ord is not None and stop_ord is not None and start_ord > stop_ord:
            sys.stderr.write(
                f"[ERROR] Invalid execution range: --start-from '{start_from}' (order {start_ord}) "
                f"is after --stop-after '{stop_after}' (order {stop_ord}).\n"
            )
            sys.exit(2)

    # External bins source
    bins_source = effective.get("bins_source")
    if bins_source == "external":
        if not effective.get("bins_dir") and not effective.get("external_bins_dir"):
            sys.stderr.write(
                "[ERROR] external bins source requires external bins path (--bins-dir / 'bins_dir').\n"
            )
            sys.exit(2)

    # Binners validation
    binners = effective.get("binners", [])
    if isinstance(binners, str):
        binners = [b.strip() for b in binners.split(",") if b.strip()]
    for b in binners:
        if b not in ("vamb", "metabinner", "comebin"):
            sys.stderr.write(f"[ERROR] Unknown binner: '{b}'. Allowed: vamb, metabinner, comebin.\n")
            sys.exit(2)

    # Threshold ranges
    for thr_key in ("min_completeness", "max_contamination"):
        thr_val = effective.get(thr_key)
        if thr_val is not None:
            try:
                thr_f = float(thr_val)
                if not (0.0 <= thr_f <= 100.0):
                    sys.stderr.write(f"[ERROR] {thr_key} must be between 0 and 100: {thr_val}\n")
                    sys.exit(2)
            except ValueError:
                sys.stderr.write(f"[ERROR] {thr_key} must be a number: {thr_val}\n")
                sys.exit(2)


def compute_canonical_serialization(
    effective: Dict[str, Any]
) -> Tuple[str, str, Dict[str, Any]]:
    """Compute canonical serialization dictionary, JSON string, and SHA-256 digest."""
    canonical_dict: Dict[str, Any] = {
        "effective_config_schema_version": SCHEMA_VERSION,
        "pipeline_name": PIPELINE_NAME,
        "pipeline_version": PIPELINE_VERSION,
    }

    for field in sorted(CANONICAL_FIELDS.keys()):
        field_def = CANONICAL_FIELDS[field]
        if field_def.get("terminal_or_persistent") == "terminal_action":
            continue
        if field_def.get("secret", False):
            continue

        val = effective.get(field)
        if val is None:
            canonical_dict[field] = None
        elif isinstance(val, bool):
            canonical_dict[field] = bool(val)
        elif isinstance(val, (int, float)):
            canonical_dict[field] = val
        elif isinstance(val, list):
            canonical_dict[field] = list(val)
        elif isinstance(val, str):
            if field_def.get("path_semantics") and val.strip():
                canonical_dict[field] = os.path.abspath(os.path.normpath(val))
            else:
                canonical_dict[field] = val
        else:
            canonical_dict[field] = val

    canonical_json = json.dumps(
        canonical_dict,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
    )
    digest = hashlib.sha256(canonical_json.encode("utf-8")).hexdigest()
    return canonical_json, digest, canonical_dict


def resolve_configuration(
    config_file: Optional[str] = None,
    layers: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Perform single-parse, typed merge, validation, and digest computation."""
    if layers is None:
        layers = {}

    builtin_defaults = layers.get("builtin_defaults", BUILTIN_DEFAULTS)
    profile_defaults_map = layers.get("profile_defaults", PROFILE_DEFAULTS)
    env_values = layers.get("env_values", {})
    cli_values = layers.get("cli_values", {})
    explicit_cli_fields: Set[str] = set(layers.get("explicit_cli_fields", []))
    explicit_cli_profile = layers.get("explicit_cli_profile")
    outdir_default_tmp = layers.get("outdir_default_tmp")

    validated_config_settings: Dict[str, Any] = {}
    config_profile: Optional[str] = None

    if config_file:
        raw_config = load_raw_json_config(config_file)
        validated_config_settings, config_profile, _ = validate_config_structure(
            raw_config, config_file
        )

    # ── Profile Selector Precedence ───────────────────────────────────────────
    # explicit CLI profile → config profile → built-in default profile
    if explicit_cli_profile:
        effective_profile = explicit_cli_profile
        profile_source = "cli"
    elif config_profile:
        effective_profile = config_profile
        profile_source = "config"
    else:
        effective_profile = builtin_defaults.get("profile", "full")
        profile_source = "builtin"

    if effective_profile not in VALID_PROFILES:
        sys.stderr.write(
            f"[ERROR] Invalid profile '{effective_profile}' (expected {', '.join(VALID_PROFILES)}).\n"
        )
        sys.exit(2)

    selected_profile_defaults = profile_defaults_map.get(effective_profile, {})

    effective_values: Dict[str, Any] = {}
    provenances: Dict[str, str] = {}

    effective_values["profile"] = effective_profile
    provenances["profile"] = profile_source

    # ── Precedence for All Fields (except tmpdir) ──────────────────────────────
    # built-in defaults → selected profile defaults → SUPPORTED_ENV_FIELDS values → config settings → explicit CLI settings
    for field, field_def in CANONICAL_FIELDS.items():
        if field == "profile" or field == "tmpdir":
            continue

        # 1. Built-in default
        val = builtin_defaults.get(field)
        prov = "builtin"

        # 2. Selected profile default
        if field in selected_profile_defaults:
            val = selected_profile_defaults[field]
            prov = "profile"

        # 3. Supported environment value
        if field in env_values and env_values[field] is not None:
            val = env_values[field]
            prov = "environment"

        # 4. Config setting
        if field in validated_config_settings:
            c_val = validated_config_settings[field]
            if c_val is None:
                if field_def.get("nullable", False):
                    val = None
                    prov = "config"
                else:
                    sys.stderr.write(f"[ERROR] Field '{field}' is not nullable.\n")
                    sys.exit(2)
            else:
                val = c_val
                prov = "config"

        # 5. Explicit CLI setting
        if field in explicit_cli_fields and field in cli_values:
            val = cli_values[field]
            prov = "cli"

        effective_values[field] = val
        provenances[field] = prov

    # ── TMPDIR Special Precedence ─────────────────────────────────────────────
    # explicit --tmpdir → config tmpdir → TMPDIR environment → fallback ${OUTDIR}/.tmp
    outdir_val = effective_values.get("outdir") or "./metagenomics_out"
    default_fallback_tmp = outdir_default_tmp or os.path.normpath(
        os.path.join(outdir_val, ".tmp")
    )

    if "tmpdir" in explicit_cli_fields and cli_values.get("tmpdir"):
        tmp_val = cli_values["tmpdir"]
        tmp_prov = "cli"
    elif (
        "tmpdir" in validated_config_settings
        and validated_config_settings["tmpdir"] is not None
    ):
        tmp_val = validated_config_settings["tmpdir"]
        tmp_prov = "config"
    elif env_values.get("tmpdir"):
        tmp_val = env_values["tmpdir"]
        tmp_prov = "environment"
    else:
        tmp_val = default_fallback_tmp
        tmp_prov = "builtin-fallback"

    effective_values["tmpdir"] = tmp_val
    provenances["tmpdir"] = tmp_prov

    # Cross-field validation (operates on final effective values only)
    cross_field_validate(effective_values, provenances)

    # Canonical serialization and digest
    canonical_json, digest, _ = compute_canonical_serialization(effective_values)

    # Construct structured output
    effective_config_dict: Dict[str, Dict[str, Any]] = {}
    for f in sorted(effective_values.keys()):
        effective_config_dict[f] = {
            "value": effective_values[f],
            "source": provenances[f],
        }

    return {
        "schema_version": SCHEMA_VERSION,
        "pipeline": {
            "name": PIPELINE_NAME,
            "version": PIPELINE_VERSION,
            "release_status": PIPELINE_RELEASE_STATUS,
        },
        "selected_profile": effective_profile,
        "effective_config_digest": digest,
        "effective_config": effective_config_dict,
        "values": effective_values,
        "sources": provenances,
        "canonical_serialization": canonical_json,
    }


def format_print_config_text(result: Dict[str, Any]) -> str:
    """Format effective configuration as aligned human-readable text."""
    lines = [
        f"{PIPELINE_NAME} {PIPELINE_VERSION} effective configuration",
        f"Digest: {result['effective_config_digest']}",
        "",
        f"{'FIELD':<32} {'VALUE':<36} {'SOURCE':<16}",
        "-" * 84,
    ]

    effective_config = result["effective_config"]
    for field in sorted(effective_config.keys()):
        item = effective_config[field]
        val = item["value"]
        src = item["source"]

        if val is None:
            val_str = "null"
        elif isinstance(val, bool):
            val_str = "true" if val else "false"
        elif isinstance(val, list):
            val_str = ",".join(str(x) for x in val)
        else:
            val_str = str(val)

        lines.append(f"{field:<32} {val_str:<36} {src:<16}")

    return "\n".join(lines)


def format_print_config_json(result: Dict[str, Any]) -> str:
    """Format effective configuration as canonical JSON matching the specification."""
    payload = {
        "schema_version": result["schema_version"],
        "pipeline": result["pipeline"],
        "effective_config_digest": result["effective_config_digest"],
        "effective_config": result["effective_config"],
    }
    return json.dumps(payload, indent=2, ensure_ascii=False)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="MetaNexus Configuration Resolver and Layer Merger"
    )
    parser.add_argument("--config", "-c", dest="config", help="Path to JSON configuration file")
    parser.add_argument(
        "--layers-json",
        dest="layers_json",
        help="Path to JSON file containing layer definitions (or '-' for stdin)",
    )
    parser.add_argument(
        "--print-config",
        action="store_true",
        dest="print_config",
        help="Print effective configuration and exit",
    )
    parser.add_argument(
        "--print-config-format",
        choices=["text", "json"],
        default="text",
        dest="print_config_format",
        help="Format for --print-config (text or json)",
    )
    parser.add_argument(
        "--out-json",
        dest="out_json",
        help="Optional file to write the full resolver JSON payload",
    )

    args = parser.parse_args()

    layers: Dict[str, Any] = {}
    if args.layers_json:
        try:
            if args.layers_json == "-":
                raw_layers = sys.stdin.read()
            else:
                with open(args.layers_json, "r", encoding="utf-8") as f:
                    raw_layers = f.read()
            layers = json.loads(raw_layers) if raw_layers.strip() else {}
        except Exception as e:
            sys.stderr.write(f"[ERROR] Failed to load layers JSON: {e}\n")
            sys.exit(3)

    # If config file is specified in layers, prefer CLI argument, then layers
    config_file = args.config or layers.get("config_file")

    try:
        result = resolve_configuration(config_file=config_file, layers=layers)
    except SystemExit:
        raise
    except Exception as e:
        sys.stderr.write(f"[ERROR] Internal resolution failure: {e}\n")
        sys.exit(3)

    if args.out_json:
        try:
            with open(args.out_json, "w", encoding="utf-8") as f:
                json.dump(result, f, indent=2)
        except Exception as e:
            sys.stderr.write(f"[ERROR] Failed to write output JSON to '{args.out_json}': {e}\n")
            sys.exit(3)

    if args.print_config:
        if args.print_config_format == "json":
            print(format_print_config_json(result))
        else:
            print(format_print_config_text(result))
        sys.exit(0)

    # Default output when not --print-config and no out_json requested: emit clean JSON
    if not args.out_json:
        print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
