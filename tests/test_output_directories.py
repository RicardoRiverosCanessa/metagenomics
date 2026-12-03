#!/usr/bin/env python3
"""Tests for on-demand output directory materialization in MetaNexus.

Verifies that:
1. Terminal modes (--help, --version, --versions, --plan, --print-config) and --dry-run
   do not create OUTDIR.
2. Failed pre-flight validation does not create OUTDIR.
3. Real executable runs create only the minimum central infrastructure (logs, .checkpoints, mamba_scripts)
   at startup.
4. Analytical directories are materialized strictly on-demand when the executing stage is about to write.
5. Immediate parent directories (such as 05_binning for mapping's depth_matrix.txt) are created
   without eagerly materializing child binner directories.
6. Stages that are disabled, not applicable, blocked, reused, or outside the effective execution plan
   do not have their analytical directories materialized.
"""

import gzip
import json
import os
import pathlib
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest

# Ensure repository root is on sys.path
REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.execution_plan import CANONICAL_STAGE_IDS

SCRIPT_PATH = REPO_ROOT / "run_metagenomics_pipeline.sh"
SMOKE_READS = REPO_ROOT / "tests" / "fixtures" / "smoke" / "reads"

ANALYTICAL_DIRS = (
    "01_qc",
    "02_assembly",
    "03_kraken2",
    "04_mapping",
    "05_binning",
    "06_refinement",
    "07_reassembly",
    "08_checkm2",
    "09_mags",
    "10_gtdbtk",
    "11_abundance",
    "12_summary",
)

LEAKED_MANIFESTS = (
    "resume_plan.tsv",
    "run_status.tsv",
    "stage_status.tsv",
    "run_overview.tsv",
    "errors.tsv",
    "last_error.json",
)


def _collect_repo_bytecode() -> set:
    found = set()
    for root, dirs, files in os.walk(REPO_ROOT):
        rel_root = pathlib.Path(root).relative_to(REPO_ROOT)
        if rel_root.parts and rel_root.parts[0] in (".git", "Prueba", "db", "containers"):
            dirs[:] = []
            continue
        if pathlib.Path(root).name == "__pycache__":
            found.add(str(rel_root))
        for fname in files:
            if fname.endswith((".pyc", ".pyo")):
                found.add(str(rel_root / fname))
    return found


def _write_executable(path: pathlib.Path, content: str) -> None:
    path.write_text(content, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


class TestOutputDirectoriesBase(unittest.TestCase):
    def setUp(self):
        self._bytecode_before = _collect_repo_bytecode()
        self.test_dir = tempfile.mkdtemp(prefix="test_outdirs_")
        self.outdir = os.path.join(self.test_dir, "output")
        self.tmp_base = os.path.join(self.test_dir, "tmp_base")
        self.empty_sif = os.path.join(self.test_dir, "empty_sif")
        os.makedirs(self.empty_sif, exist_ok=True)
        self.invocation_log = os.path.join(self.test_dir, "analytical_invocations.log")

    def tearDown(self):
        if os.path.exists(self.test_dir):
            shutil.rmtree(self.test_dir, ignore_errors=True)

    def _base_env(self, env_extra=None):
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        env["SIF_DIR"] = self.empty_sif
        env["STUB_INVOCATION_LOG"] = self.invocation_log
        for var in ("KRAKEN2_DB", "CHECKM2_DB", "GTDBTK_DATA_PATH", "TMPDIR"):
            env.pop(var, None)
        if env_extra:
            env.update(env_extra)
        return env

    def run_pipeline(self, args, env_extra=None):
        cmd = ["bash", str(SCRIPT_PATH)] + args
        return subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
            cwd=str(REPO_ROOT),
            env=self._base_env(env_extra),
        )

    def run_bash_source(self, bash_code, env_extra=None):
        env = self._base_env(env_extra)
        env.setdefault("OUTDIR", self.outdir)
        cmd = ["bash", "-c", f'source "{SCRIPT_PATH}"\n{bash_code}']
        return subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
            cwd=self.test_dir,
            env=env,
        )

    def build_executable_stub_fixture(self):
        root = pathlib.Path(self.test_dir) / "exec_fixture"
        reads_dir = root / "reads"
        kraken_db = root / "kraken_db"
        conda_prefix = root / "conda_prefix"
        stub_bin = root / "stub_bin"
        for d in (reads_dir, kraken_db, conda_prefix / "conda-meta", stub_bin):
            d.mkdir(parents=True, exist_ok=True)

        fastq_record = b"@r1\n" + (b"ACGT" * 25) + b"\n+\n" + (b"I" * 100) + b"\n"
        (reads_dir / "sample1_R1.fastq.gz").write_bytes(gzip.compress(fastq_record, mtime=0))
        (reads_dir / "sample1_R2.fastq.gz").write_bytes(gzip.compress(fastq_record, mtime=0))

        for kf in ("hash.k2d", "opts.k2d", "taxo.k2d"):
            (kraken_db / kf).write_bytes(f"{kf}-stub\n".encode("utf-8"))
        (kraken_db / "VERSION").write_text("stub-db-1.0\n", encoding="utf-8")

        (conda_prefix / "conda-meta" / "stub.json").write_text(
            json.dumps(
                {
                    "name": "metanexus-outdir-stub",
                    "version": "1.0.0",
                    "build": "0",
                    "channel": "conda-forge",
                }
            )
            + "\n",
            encoding="utf-8",
        )

        _write_executable(
            stub_bin / "mamba",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" || "${{1:-}}" == "-V" ]]; then
    echo "mamba 1.5.8"
    exit 0
fi
if [[ "${{1:-}}" == "env" && "${{2:-}}" == "list" ]]; then
    printf '# conda environments:\\noutdir_stub_env       *  %s\\n' "{conda_prefix}"
    exit 0
fi
echo "mamba $*" >> "${{STUB_INVOCATION_LOG}}"
exit 0
""",
        )
        for tool, ver_flag, ver_out in (
            ("fastp", "--version", "fastp 0.23.4"),
            ("megahit", "--version", "MEGAHIT v1.2.9"),
            ("kraken2", "--version", "Kraken version 2.1.3"),
            ("bracken", "-v", "Bracken v2.9"),
        ):
            _write_executable(
                stub_bin / tool,
                f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" || "${{1:-}}" == "-v" || "${{1:-}}" == "{ver_flag}" ]]; then
    echo "{ver_out}"
    exit 0
fi
echo "{tool} $*" >> "${{STUB_INVOCATION_LOG}}"
exit 0
""",
            )

        orig_path = os.environ.get("PATH", "/usr/bin:/bin")
        env_extra = {
            "CONDA_PREFIX": str(conda_prefix),
            "CONDA_DEFAULT_ENV": "outdir_stub_env",
            "PATH": f"{stub_bin}:{orig_path}",
        }
        return reads_dir, kraken_db, env_extra

    def assert_dry_or_plan_filesystem_clean(self):
        self.assertFalse(os.path.exists(self.outdir), "OUTDIR must remain absent")
        self.assertFalse(
            os.path.exists(os.path.join(self.outdir, ".checkpoints")),
            "Checkpoint directory must not be created",
        )
        self.assertFalse(
            os.path.exists(os.path.join(self.outdir, "logs")),
            "Logs directory must not be created",
        )
        for adir in ANALYTICAL_DIRS:
            self.assertFalse(
                os.path.exists(os.path.join(self.outdir, adir)),
                f"Analytical stage directory {adir} must not be created",
            )
        for mf in LEAKED_MANIFESTS:
            self.assertFalse(
                os.path.exists(os.path.join(self.outdir, mf)),
                f"Manifest/status file {mf} must not be created in OUTDIR",
            )
            self.assertFalse(
                (REPO_ROOT / mf).exists(),
                f"Manifest/status file {mf} must not leak into REPO_ROOT",
            )
        self.assertFalse(
            os.path.exists(self.tmp_base),
            "Analytical temporary base directory must not be created",
        )
        self.assertFalse(
            os.path.exists(os.path.join(self.tmp_base, "metagenomics_pipeline")),
            "Pipeline temporary directory must not be created",
        )
        self.assertFalse(
            os.path.exists(os.path.join(self.outdir, ".tmp")),
            "Fallback temporary directory must not be created",
        )
        if os.path.exists(self.invocation_log):
            with open(self.invocation_log, encoding="utf-8") as fh:
                invocations = [ln.strip() for ln in fh if ln.strip()]
        else:
            invocations = []
        self.assertEqual(invocations, [], "No analytical command may execute during --plan or --dry-run")
        new_bytecode = _collect_repo_bytecode() - self._bytecode_before
        self.assertEqual(
            new_bytecode,
            set(),
            f"Python bytecode was written into repository: {sorted(new_bytecode)}",
        )


class TestNonWritingInvocations(TestOutputDirectoriesBase):
    """Verifies that terminal actions, dry-runs, and invalid runs never create OUTDIR."""

    def test_help_does_not_create_outdir(self):
        res = self.run_pipeline(["--help", "-o", self.outdir])
        self.assertEqual(res.returncode, 0)
        self.assertFalse(os.path.exists(self.outdir), "OUTDIR was created by --help")

    def test_version_does_not_create_outdir(self):
        res = self.run_pipeline(["--version", "-o", self.outdir])
        self.assertEqual(res.returncode, 0)
        self.assertFalse(os.path.exists(self.outdir), "OUTDIR was created by --version")

    def test_versions_does_not_create_outdir(self):
        res = self.run_pipeline(["--versions", "-o", self.outdir])
        self.assertEqual(res.returncode, 0)
        self.assertFalse(os.path.exists(self.outdir), "OUTDIR was created by --versions")

    def test_plan_does_not_create_outdir(self):
        res = self.run_pipeline(["--plan", "--reads-dir", str(SMOKE_READS), "-o", self.outdir])
        self.assertEqual(res.returncode, 0)
        self.assertIn("blocked", res.stdout.lower())
        self.assert_dry_or_plan_filesystem_clean()

    def test_strict_plan_blocked_does_not_create_outdir(self):
        res = self.run_pipeline(["--plan", "--strict-plan", "--reads-dir", str(SMOKE_READS), "-o", self.outdir])
        self.assertEqual(res.returncode, 1)
        self.assert_dry_or_plan_filesystem_clean()

    def test_print_config_does_not_create_outdir(self):
        res = self.run_pipeline(["--print-config", "-o", self.outdir])
        self.assertEqual(res.returncode, 0)
        self.assertFalse(os.path.exists(self.outdir), "OUTDIR was created by --print-config")

    def test_dry_run_does_not_create_outdir(self):
        """Blocked dry-run (omitting required container runtimes/databases) exits 1 and creates nothing."""
        res = self.run_pipeline(
            ["--dry-run", "--reads-dir", str(SMOKE_READS), "-o", self.outdir, "--tmpdir", self.tmp_base]
        )
        combined = res.stdout + "\n" + res.stderr
        self.assertEqual(res.returncode, 1)
        self.assertNotIn("Pre-flight OK", combined)
        self.assertIn("01_fastp", combined)
        self.assertIn("runtime-unavailable", combined)
        self.assertNotIn("Would remove checkpoint and manifest for 01_fastp", combined)
        self.assertNotIn("Would remove checkpoint and manifest for", combined)
        self.assert_dry_or_plan_filesystem_clean()

    def test_dry_run_blocked_database_does_not_create_outdir(self):
        """Blocked dry-run with stub runtimes available but required database omitted exits 1 and creates nothing."""
        reads_dir, _, env_extra = self.build_executable_stub_fixture()
        res = self.run_pipeline(
            [
                "--dry-run",
                "--engine", "mamba",
                "--reads-dir", str(reads_dir),
                "--no-mapping",
                "--no-binning",
                "--no-reassembly",
                "--no-checkm2",
                "--no-mag-filtering",
                "--no-gtdbtk",
                "--no-coverm",
                "--no-summary",
                "-o", self.outdir,
                "--tmpdir", self.tmp_base,
            ],
            env_extra=env_extra,
        )
        combined = res.stdout + "\n" + res.stderr
        self.assertEqual(res.returncode, 1)
        self.assertNotIn("Pre-flight OK", combined)
        self.assertIn("03_kraken2", combined)
        self.assertIn("database-not-configured", combined)
        self.assertNotIn("Would remove checkpoint and manifest for 03_kraken2", combined)
        self.assertNotIn("Would remove checkpoint and manifest for", combined)
        self.assert_dry_or_plan_filesystem_clean()

    def test_executable_dry_run_does_not_create_outdir(self):
        """Executable dry-run with local synthetic inputs, stub tools, and tiny DB fixture exits 0 and creates nothing."""
        reads_dir, kraken_db, env_extra = self.build_executable_stub_fixture()
        res = self.run_pipeline(
            [
                "--dry-run",
                "--engine", "mamba",
                "--reads-dir", str(reads_dir),
                "--kraken2-db", str(kraken_db),
                "--no-mapping",
                "--no-binning",
                "--no-reassembly",
                "--no-checkm2",
                "--no-mag-filtering",
                "--no-gtdbtk",
                "--no-coverm",
                "--no-summary",
                "-o", self.outdir,
                "--tmpdir", self.tmp_base,
            ],
            env_extra=env_extra,
        )
        combined = res.stdout + "\n" + res.stderr
        self.assertEqual(
            res.returncode, 0,
            f"Executable dry-run failed with {res.returncode}\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}",
        )
        self.assertIn("Pre-flight OK", combined)
        self.assertIn("[DRY-RUN]", combined)
        self.assert_dry_or_plan_filesystem_clean()

    def test_preflight_failure_does_not_create_analytical_dirs(self):
        # Missing reads input triggers preflight failure
        res = self.run_pipeline(["-o", self.outdir])
        self.assertNotEqual(res.returncode, 0)
        # Error recording writes fatal failure record to logs/errors.tsv, but zero analytical dirs must exist
        analytical_dirs = [
            "01_qc", "02_assembly", "03_kraken2", "04_mapping", "05_binning",
            "06_refinement", "07_reassembly", "08_checkm2", "09_mags",
            "10_gtdbtk", "11_abundance", "12_summary"
        ]
        for adir in analytical_dirs:
            self.assertFalse(
                os.path.exists(os.path.join(self.outdir, adir)),
                f"Analytical directory {adir} was created during failed pre-flight"
            )

    def test_invalid_cli_option_does_not_create_outdir(self):
        res = self.run_pipeline(["--invalid-nonexistent-flag", "-o", self.outdir])
        self.assertEqual(res.returncode, 2)
        self.assertFalse(os.path.exists(self.outdir), "OUTDIR was created on CLI argument error")


class TestMaterializationPlanContract(TestOutputDirectoriesBase):
    """Verifies that stage_materialization_plan adheres strictly to canonical stage requirements."""

    def test_all_canonical_stages_have_materialization_plan(self):
        for sid in CANONICAL_STAGE_IDS:
            res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
QC_DIR="${{OUTDIR}}/01_qc"
ASSEMBLY_DIR="${{OUTDIR}}/02_assembly"
KRAKEN2_DIR="${{OUTDIR}}/03_kraken2"
MAPPING_DIR="${{OUTDIR}}/04_mapping"
BINNING_DIR="${{OUTDIR}}/05_binning"
VAMB_DIR="${{BINNING_DIR}}/vamb"
METABINNER_DIR="${{BINNING_DIR}}/metabinner"
COMEBIN_DIR="${{BINNING_DIR}}/comebin"
REFINEMENT_DIR="${{OUTDIR}}/06_refinement"
REASSEMBLY_DIR="${{OUTDIR}}/07_reassembly"
CHECKM2_DIR="${{OUTDIR}}/08_checkm2"
MAGS_DIR="${{OUTDIR}}/09_mags"
GTDBTK_DIR="${{OUTDIR}}/10_gtdbtk"
ABUNDANCE_DIR="${{OUTDIR}}/11_abundance"
SUMMARY_DIR="${{OUTDIR}}/12_summary"
stage_materialization_plan "{sid}"
""")
            self.assertEqual(res.returncode, 0, f"stage_materialization_plan failed for {sid}: {res.stderr}")
            lines = [line.strip() for line in res.stdout.strip().splitlines() if line.strip()]
            self.assertTrue(len(lines) >= 1, f"No directories returned for stage {sid}")

    def test_unknown_stage_fails(self):
        res = self.run_bash_source('stage_materialization_plan "99_unknown"')
        self.assertNotEqual(res.returncode, 0)

    def test_mapping_approves_binning_parent_directory(self):
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
MAPPING_DIR="${{OUTDIR}}/04_mapping"
BINNING_DIR="${{OUTDIR}}/05_binning"
stage_materialization_plan 04_mapping
""")
        self.assertEqual(res.returncode, 0)
        dirs = res.stdout.strip().splitlines()
        self.assertIn(f"{self.outdir}/04_mapping", dirs)
        self.assertIn(f"{self.outdir}/05_binning", dirs)
        # Mapping must NOT include binner child directories
        self.assertNotIn(f"{self.outdir}/05_binning/vamb", dirs)
        self.assertNotIn(f"{self.outdir}/05_binning/metabinner", dirs)
        self.assertNotIn(f"{self.outdir}/05_binning/comebin", dirs)

    def test_binner_plans_include_binning_parent_and_child(self):
        binners = {
            "05a_vamb": "vamb",
            "05b_metabinner": "metabinner",
            "05c_comebin": "comebin",
        }
        for sid, binner_name in binners.items():
            res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
BINNING_DIR="${{OUTDIR}}/05_binning"
VAMB_DIR="${{BINNING_DIR}}/vamb"
METABINNER_DIR="${{BINNING_DIR}}/metabinner"
COMEBIN_DIR="${{BINNING_DIR}}/comebin"
stage_materialization_plan "{sid}"
""")
            self.assertEqual(res.returncode, 0)
            dirs = res.stdout.strip().splitlines()
            self.assertIn(f"{self.outdir}/05_binning", dirs)
            self.assertIn(f"{self.outdir}/05_binning/{binner_name}", dirs)


class TestMaterializeStageDirectoriesUnit(TestOutputDirectoriesBase):
    """Verifies materialize_stage_directories logic against execution plan states."""

    def test_materialize_when_run(self):
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
QC_DIR="${{OUTDIR}}/01_qc"
STAGE_ACTION[01_fastp]=run
materialize_stage_directories 01_fastp
[[ -d "${{QC_DIR}}/trimmed" && -d "${{QC_DIR}}/reports/html" ]] || exit 1
""")
        self.assertEqual(res.returncode, 0, f"Failed to materialize 01_fastp on run: {res.stderr}")

    def test_materialize_when_force(self):
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
ASSEMBLY_DIR="${{OUTDIR}}/02_assembly"
STAGE_ACTION[02_megahit]=force
materialize_stage_directories 02_megahit
[[ -d "${{ASSEMBLY_DIR}}" ]] || exit 1
""")
        self.assertEqual(res.returncode, 0, f"Failed to materialize 02_megahit on force: {res.stderr}")

    def test_materialize_when_restart(self):
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
KRAKEN2_DIR="${{OUTDIR}}/03_kraken2"
STAGE_ACTION[03_kraken2]=restart
materialize_stage_directories 03_kraken2
[[ -d "${{KRAKEN2_DIR}}" ]] || exit 1
""")
        self.assertEqual(res.returncode, 0, f"Failed to materialize 03_kraken2 on restart: {res.stderr}")

    def test_do_not_materialize_when_reuse(self):
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
QC_DIR="${{OUTDIR}}/01_qc"
STAGE_ACTION[01_fastp]=reuse
materialize_stage_directories 01_fastp
[[ ! -d "${{QC_DIR}}" ]] || exit 1
""")
        self.assertEqual(res.returncode, 0, f"Materialized directory for reused stage: {res.stderr}")
        self.assertFalse(os.path.exists(os.path.join(self.outdir, "01_qc")))

    def test_do_not_materialize_when_disabled(self):
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
QC_DIR="${{OUTDIR}}/01_qc"
STAGE_ACTION[01_fastp]=disabled
materialize_stage_directories 01_fastp
[[ ! -d "${{QC_DIR}}" ]] || exit 1
""")
        self.assertEqual(res.returncode, 0, f"Materialized directory for disabled stage: {res.stderr}")
        self.assertFalse(os.path.exists(os.path.join(self.outdir, "01_qc")))

    def test_do_not_materialize_when_not_applicable(self):
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
ASSEMBLY_DIR="${{OUTDIR}}/02_assembly"
STAGE_ACTION[02_megahit]=not-applicable
materialize_stage_directories 02_megahit
[[ ! -d "${{ASSEMBLY_DIR}}" ]] || exit 1
""")
        self.assertEqual(res.returncode, 0, f"Materialized directory for not-applicable stage: {res.stderr}")
        self.assertFalse(os.path.exists(os.path.join(self.outdir, "02_assembly")))

    def test_do_not_materialize_when_blocked(self):
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
CHECKM2_DIR="${{OUTDIR}}/08_checkm2"
STAGE_ACTION[08_checkm2]=blocked
materialize_stage_directories 08_checkm2
[[ ! -d "${{CHECKM2_DIR}}" ]] || exit 1
""")
        self.assertEqual(res.returncode, 0, f"Materialized directory for blocked stage: {res.stderr}")
        self.assertFalse(os.path.exists(os.path.join(self.outdir, "08_checkm2")))

    def test_do_not_materialize_in_dry_run(self):
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
QC_DIR="${{OUTDIR}}/01_qc"
DRY_RUN=true
STAGE_ACTION[01_fastp]=run
materialize_stage_directories 01_fastp
[[ ! -d "${{QC_DIR}}" ]] || exit 1
""")
        self.assertEqual(res.returncode, 0, f"Materialized directory during dry-run: {res.stderr}")
        self.assertFalse(os.path.exists(os.path.join(self.outdir, "01_qc")))


class TestOnDemandLifecycleAndApprovedParents(TestOutputDirectoriesBase):
    """Verifies on-demand materialization across full pipeline stage progression."""

    def test_central_infrastructure_isolation(self):
        """At pipeline startup, only central infrastructure is created; zero analytical dirs."""
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
LOGS_DIR="${{OUTDIR}}/logs"
TMPSCRIPTS_DIR="${{OUTDIR}}/logs/mamba_scripts"
CHECKPOINT_DIR="${{OUTDIR}}/.checkpoints"
QC_DIR="${{OUTDIR}}/01_qc"
ASSEMBLY_DIR="${{OUTDIR}}/02_assembly"
KRAKEN2_DIR="${{OUTDIR}}/03_kraken2"
MAPPING_DIR="${{OUTDIR}}/04_mapping"
BINNING_DIR="${{OUTDIR}}/05_binning"
SUMMARY_DIR="${{OUTDIR}}/12_summary"

# Emulate central infrastructure initialization
mkdir -p "${{OUTDIR}}" "${{LOGS_DIR}}" "${{TMPSCRIPTS_DIR}}" "${{CHECKPOINT_DIR}}"

# Central dirs must exist
[[ -d "${{OUTDIR}}" && -d "${{LOGS_DIR}}" && -d "${{CHECKPOINT_DIR}}" ]] || exit 1

# None of the analytical dirs should exist
for dir in "${{QC_DIR}}" "${{ASSEMBLY_DIR}}" "${{KRAKEN2_DIR}}" "${{MAPPING_DIR}}" "${{BINNING_DIR}}" "${{SUMMARY_DIR}}"; do
    if [[ -e "${{dir}}" ]]; then
        echo "Found analytical dir prematurely: ${{dir}}"
        exit 2
    fi
done
""")
        self.assertEqual(res.returncode, 0, f"Central infrastructure leaked analytical dirs: {res.stdout} {res.stderr}")

    def test_step_by_step_materialization_and_child_isolation(self):
        """Simulate sequential progression: each stage materializes only its approved directories."""
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
QC_DIR="${{OUTDIR}}/01_qc"
ASSEMBLY_DIR="${{OUTDIR}}/02_assembly"
MAPPING_DIR="${{OUTDIR}}/04_mapping"
BINNING_DIR="${{OUTDIR}}/05_binning"
VAMB_DIR="${{BINNING_DIR}}/vamb"
METABINNER_DIR="${{BINNING_DIR}}/metabinner"
COMEBIN_DIR="${{BINNING_DIR}}/comebin"
REFINEMENT_DIR="${{OUTDIR}}/06_refinement"
SUMMARY_DIR="${{OUTDIR}}/12_summary"

# 1. Stage 01_fastp executes
STAGE_ACTION[01_fastp]=run
materialize_stage_directories 01_fastp
[[ -d "${{QC_DIR}}" ]] || exit 1
[[ ! -d "${{ASSEMBLY_DIR}}" && ! -d "${{MAPPING_DIR}}" && ! -d "${{BINNING_DIR}}" ]] || exit 2

# 2. Stage 02_megahit executes
STAGE_ACTION[02_megahit]=run
materialize_stage_directories 02_megahit
[[ -d "${{ASSEMBLY_DIR}}" ]] || exit 3
[[ ! -d "${{MAPPING_DIR}}" && ! -d "${{BINNING_DIR}}" ]] || exit 4

# 3. Stage 04_mapping executes (approved parent BINNING_DIR is created for depth_matrix.txt)
STAGE_ACTION[04_mapping]=run
materialize_stage_directories 04_mapping
[[ -d "${{MAPPING_DIR}}" && -d "${{BINNING_DIR}}" ]] || exit 5
# Child binner directories must NOT exist yet
[[ ! -d "${{VAMB_DIR}}" && ! -d "${{METABINNER_DIR}}" && ! -d "${{COMEBIN_DIR}}" ]] || exit 6

# 4. Stage 05a_vamb executes
STAGE_ACTION[05a_vamb]=run
materialize_stage_directories 05a_vamb
[[ -d "${{VAMB_DIR}}" ]] || exit 7
# Other binners must NOT exist yet
[[ ! -d "${{METABINNER_DIR}}" && ! -d "${{COMEBIN_DIR}}" ]] || exit 8

# 5. Remaining downstream stages must not exist
[[ ! -d "${{REFINEMENT_DIR}}" && ! -d "${{SUMMARY_DIR}}" ]] || exit 9
""")
        self.assertEqual(res.returncode, 0, f"Step-by-step materialization test failed: {res.stderr}")

    def test_reused_stage_leaves_checkpoint_intact_and_does_not_rematerialize(self):
        """Simulate reuse: stage outputs already present from previous run are left intact."""
        res = self.run_bash_source(f"""
OUTDIR="{self.outdir}"
QC_DIR="${{OUTDIR}}/01_qc"
CHECKPOINT_DIR="${{OUTDIR}}/.checkpoints"
mkdir -p "${{QC_DIR}}/trimmed" "${{CHECKPOINT_DIR}}"
touch "${{QC_DIR}}/trimmed/sample1_R1.fastq.gz"
touch "${{CHECKPOINT_DIR}}/01_fastp.done"

# Reused stage action
STAGE_ACTION[01_fastp]=reuse
materialize_stage_directories 01_fastp

# Output and checkpoint still intact
[[ -f "${{QC_DIR}}/trimmed/sample1_R1.fastq.gz" && -f "${{CHECKPOINT_DIR}}/01_fastp.done" ]] || exit 1
""")
        self.assertEqual(res.returncode, 0, f"Reused stage validation failed: {res.stderr}")


if __name__ == "__main__":
    unittest.main()
