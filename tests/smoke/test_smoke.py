#!/usr/bin/env python3
"""Smoke test for MetaNexus execution plan and dry-run orchestration.

Sets up a minimal environment with stub executables and smoke reads fixtures
to verify pipeline orchestration without heavy computation or side effects.
"""

import gzip
import json
import os
import pathlib
import shutil
import stat
import subprocess
import tempfile
import unittest

try:
    import pytest
    pytestmark = pytest.mark.smoke
except ImportError:
    pass

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
FIXTURES_DIR = pathlib.Path(__file__).resolve().parents[1] / "fixtures" / "smoke"
STUB_BIN_DIR = FIXTURES_DIR / "bin"
READS_DIR = FIXTURES_DIR / "reads"

ANALYTICAL_STAGE_DIRS = (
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

LEAKED_ROOT_ARTIFACTS = (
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


class TestSmokePipeline(unittest.TestCase):
    def setUp(self):
        self._bytecode_before = _collect_repo_bytecode()
        self.workspace = pathlib.Path(tempfile.mkdtemp(prefix="smoke_ws_"))
        # Must remain absent across --plan and --dry-run invocations
        self.outdir = self.workspace / "outdir"
        self.tmp_base = self.workspace / "tmp_base"

        self.empty_sif = self.workspace / "empty_sif"
        self.stub_bin = self.workspace / "stub_bin"
        self.conda_prefix = self.workspace / "conda_prefix"
        self.kraken_db = self.workspace / "kraken_db"
        self.local_reads = self.workspace / "local_reads"
        self.invocation_log = self.workspace / "analytical_invocations.log"

        for d in (
            self.empty_sif,
            self.stub_bin,
            self.conda_prefix / "conda-meta",
            self.kraken_db,
            self.local_reads,
        ):
            d.mkdir(parents=True, exist_ok=True)

        self._install_local_fixtures()

        self.orig_path = os.environ.get("PATH", "")
        self.env = dict(os.environ)
        self.env["PYTHONDONTWRITEBYTECODE"] = "1"
        self.env["SIF_DIR"] = str(self.empty_sif)
        self.env["CONDA_PREFIX"] = str(self.conda_prefix)
        self.env["CONDA_DEFAULT_ENV"] = "smoke_stub_env"
        self.env["STUB_INVOCATION_LOG"] = str(self.invocation_log)
        self.env["PATH"] = f"{self.stub_bin}:{STUB_BIN_DIR}:{self.orig_path}"
        for var in ("KRAKEN2_DB", "CHECKM2_DB", "GTDBTK_DATA_PATH", "TMPDIR"):
            self.env.pop(var, None)

    def tearDown(self):
        if self.workspace.exists():
            shutil.rmtree(self.workspace, ignore_errors=True)

    def _install_local_fixtures(self) -> None:
        # Local synthetic paired-end FASTQ fixture
        fastq_record = b"@read1\n" + (b"ACGT" * 25) + b"\n+\n" + (b"I" * 100) + b"\n"
        (self.local_reads / "sample1_R1.fastq.gz").write_bytes(gzip.compress(fastq_record, mtime=0))
        (self.local_reads / "sample1_R2.fastq.gz").write_bytes(gzip.compress(fastq_record, mtime=0))

        # Tiny local Kraken2/Bracken database keyfile fixture
        for keyfile in ("hash.k2d", "opts.k2d", "taxo.k2d"):
            (self.kraken_db / keyfile).write_bytes(f"{keyfile}-smoke\n".encode("utf-8"))
        (self.kraken_db / "VERSION").write_text("smoke-db-1.0\n", encoding="utf-8")

        # Synthetic conda-meta package manifest for mamba identity resolution
        (self.conda_prefix / "conda-meta" / "smoke_stub.json").write_text(
            json.dumps(
                {
                    "name": "metanexus-smoke-stub",
                    "version": "1.0.0",
                    "build": "0",
                    "channel": "conda-forge",
                }
            )
            + "\n",
            encoding="utf-8",
        )

        # Stub mamba & analytical tools: version queries succeed silently; any analytical
        # execution appends to STUB_INVOCATION_LOG so tests can prove zero analytical runs.
        _write_executable(
            self.stub_bin / "mamba",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" || "${{1:-}}" == "-V" ]]; then
    echo "mamba 1.5.8"
    exit 0
fi
if [[ "${{1:-}}" == "env" && "${{2:-}}" == "list" ]]; then
    printf '# conda environments:\\nsmoke_stub_env        *  %s\\n' "{self.conda_prefix}"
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
                self.stub_bin / tool,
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

    def _analytical_invocations(self) -> list:
        if not self.invocation_log.exists():
            return []
        return [
            line.strip()
            for line in self.invocation_log.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]

    def _assert_no_side_effects(self) -> None:
        self.assertFalse(self.outdir.exists(), f"OUTDIR {self.outdir} must remain absent")
        self.assertFalse((self.outdir / ".checkpoints").exists(), "No checkpoint directory may be created")
        self.assertFalse((self.outdir / "logs").exists(), "No logs directory may be created")
        for sdir in ANALYTICAL_STAGE_DIRS:
            self.assertFalse(
                (self.outdir / sdir).exists(),
                f"Analytical stage directory {sdir} must not be created",
            )
        for leaked in LEAKED_ROOT_ARTIFACTS:
            self.assertFalse(
                (self.outdir / leaked).exists(),
                f"Manifest/status file {leaked} must not be written in OUTDIR",
            )
            self.assertFalse(
                (REPO_ROOT / leaked).exists(),
                f"Manifest/status file {leaked} must not leak into REPO_ROOT",
            )
        self.assertFalse(
            self.tmp_base.exists(),
            f"Analytical temporary base directory {self.tmp_base} must not be created",
        )
        self.assertFalse(
            (self.tmp_base / "metagenomics_pipeline").exists(),
            "Pipeline temporary directory must not be created",
        )
        self.assertFalse(
            (self.outdir / ".tmp").exists(),
            "Fallback temporary directory inside OUTDIR must not be created",
        )
        self.assertEqual(
            self._analytical_invocations(),
            [],
            "No analytical command may be executed during --plan or --dry-run",
        )
        new_bytecode = _collect_repo_bytecode() - self._bytecode_before
        self.assertEqual(
            new_bytecode,
            set(),
            f"Python bytecode was written into repository: {sorted(new_bytecode)}",
        )

    def test_smoke_execution_plan(self):
        self.assertFalse(self.outdir.exists())
        cmd = [
            "bash",
            "./run_metagenomics_pipeline.sh",
            "--plan",
            "--reads-dir", str(READS_DIR),
            "--outdir", str(self.outdir),
        ]
        result = subprocess.run(
            cmd,
            cwd=str(REPO_ROOT),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=self.env,
        )
        self.assertEqual(
            result.returncode, 0,
            f"Smoke plan exited with {result.returncode}\nSTDERR:\n{result.stderr}\nSTDOUT:\n{result.stdout}"
        )
        self.assertIn("execution plan", result.stdout.lower())
        self.assertIn("01_fastp", result.stdout)
        self.assertIn("blocked", result.stdout.lower())
        self._assert_no_side_effects()

    def test_smoke_strict_plan_blocked(self):
        self.assertFalse(self.outdir.exists())
        cmd = [
            "bash",
            "./run_metagenomics_pipeline.sh",
            "--plan",
            "--strict-plan",
            "--reads-dir", str(READS_DIR),
            "--outdir", str(self.outdir),
        ]
        result = subprocess.run(
            cmd,
            cwd=str(REPO_ROOT),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=self.env,
        )
        self.assertEqual(
            result.returncode, 1,
            f"Strict plan with blocked stages must exit 1, got {result.returncode}\nSTDERR:\n{result.stderr}"
        )
        self._assert_no_side_effects()

    def test_smoke_dry_run(self):
        """Blocked dry-run (omitting required container runtimes/databases) must exit 1 without side effects."""
        self.assertFalse(self.outdir.exists())
        cmd = [
            "bash",
            "./run_metagenomics_pipeline.sh",
            "--dry-run",
            "--reads-dir", str(READS_DIR),
            "--outdir", str(self.outdir),
            "--tmpdir", str(self.tmp_base),
        ]
        result = subprocess.run(
            cmd,
            cwd=str(REPO_ROOT),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=self.env,
        )
        combined = result.stdout + "\n" + result.stderr
        self.assertEqual(
            result.returncode, 1,
            f"Blocked smoke dry-run must exit 1, got {result.returncode}\nSTDERR:\n{result.stderr}\nSTDOUT:\n{result.stdout}"
        )
        self.assertIn("dry-run", combined.lower())
        self.assertNotIn("Pre-flight OK", combined)
        self.assertIn("01_fastp", combined)
        self.assertIn("runtime-unavailable", combined)
        self.assertNotIn("Would remove checkpoint and manifest for 01_fastp", combined)
        self.assertNotIn("Would remove checkpoint and manifest for", combined)
        self._assert_no_side_effects()

    def test_smoke_dry_run_blocked_database(self):
        """Blocked dry-run with stub runtimes available but required database omitted must exit 1."""
        self.assertFalse(self.outdir.exists())
        cmd = [
            "bash",
            "./run_metagenomics_pipeline.sh",
            "--dry-run",
            "--engine", "mamba",
            "--reads-dir", str(READS_DIR),
            "--no-mapping",
            "--no-binning",
            "--no-reassembly",
            "--no-checkm2",
            "--no-mag-filtering",
            "--no-gtdbtk",
            "--no-coverm",
            "--no-summary",
            "--outdir", str(self.outdir),
            "--tmpdir", str(self.tmp_base),
        ]
        result = subprocess.run(
            cmd,
            cwd=str(REPO_ROOT),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=self.env,
        )
        combined = result.stdout + "\n" + result.stderr
        self.assertEqual(
            result.returncode, 1,
            f"Blocked-DB dry-run must exit 1, got {result.returncode}\nSTDERR:\n{result.stderr}\nSTDOUT:\n{result.stdout}"
        )
        self.assertNotIn("Pre-flight OK", combined)
        self.assertIn("03_kraken2", combined)
        self.assertIn("database-not-configured", combined)
        self.assertNotIn("Would remove checkpoint and manifest for 03_kraken2", combined)
        self.assertNotIn("Would remove checkpoint and manifest for", combined)
        self._assert_no_side_effects()

    def test_smoke_executable_dry_run(self):
        """Executable dry-run with local synthetic inputs, stub tools, and tiny DB fixture must exit 0."""
        self.assertFalse(self.outdir.exists())
        cmd = [
            "bash",
            "./run_metagenomics_pipeline.sh",
            "--dry-run",
            "--engine", "mamba",
            "--reads-dir", str(self.local_reads),
            "--kraken2-db", str(self.kraken_db),
            "--no-mapping",
            "--no-binning",
            "--no-reassembly",
            "--no-checkm2",
            "--no-mag-filtering",
            "--no-gtdbtk",
            "--no-coverm",
            "--no-summary",
            "--outdir", str(self.outdir),
            "--tmpdir", str(self.tmp_base),
        ]
        result = subprocess.run(
            cmd,
            cwd=str(REPO_ROOT),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=self.env,
        )
        combined = result.stdout + "\n" + result.stderr
        self.assertEqual(
            result.returncode, 0,
            f"Executable smoke dry-run must exit 0, got {result.returncode}\nSTDERR:\n{result.stderr}\nSTDOUT:\n{result.stdout}"
        )
        self.assertIn("Pre-flight OK", combined)
        self.assertIn("[DRY-RUN]", combined)
        self._assert_no_side_effects()


if __name__ == "__main__":
    unittest.main()
