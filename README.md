# MetaNexus — Shotgun Metagenomics Pipeline

A reproducible Bash pipeline for paired-end shotgun metagenomic reads, from quality control and assembly to metagenome-assembled genome (MAG) recovery, quality assessment, taxonomy, abundance estimation, and final summary generation.

The workflow supports two execution modes:

- **Apptainer/Singularity**: the default and recommended mode, using isolated `.sif` images.
- **Mamba**: an alternative mode using existing host binaries and named Conda/Mamba environments.

> **Status:** MetaNexus (v0.3.2) is under active development. Validate it with representative test data before using it in production analyses.

## Workflow branches

```text
                         ┌─ Kraken2 ─ Bracken (taxonomy branch)
reads ── optional fastp ─┤
                         └─ MEGAHIT ─ mapping/depth ─ selected binners
                              ─ optional consensus refinement ─ optional reassembly
                              ─ CheckM2 ─ MAG filtering
                              ─ optional GTDB-Tk ─ CoverM ─ summary
```

The branches can run together, independently, or as a manually selected
combination. Reads are collected once and shared through the active-read arrays.
Visible progress numbering follows execution order: fastp, Kraken2/Bracken,
MEGAHIT, then the assembly stages.

Kraken2/Bracken intentionally runs before MEGAHIT so taxonomic results become
available early. Its internal checkpoint and output directory remain
`03_kraken2` for compatibility; MEGAHIT retains checkpoint `02_megahit` and
directory `02_assembly`.

### Execution profiles

| Profile | Enabled stages |
|---|---|
| `full` (default) | Both branches, all assembly stages, and fastp/reassembly/GTDB-Tk according to their configured values |
| `taxonomy` | fastp according to configuration, then Kraken2/Bracken only |
| `assembly` | Assembly branch only; fastp, reassembly, and GTDB-Tk follow their configured values |
| `custom` | Keeps stage defaults/configuration and applies individual stage options |

`--taxonomy-only` and `--assembly-only` are aliases for the corresponding
profiles. Individual `--stage`/`--no-stage` options override a selected profile,
regardless of argument order. The pipeline reports incompatible final
combinations during preflight rather than silently changing stage settings.

## Repository structure

```text
.
├── run_metagenomics_pipeline.sh
├── Makefile
├── config/
│   ├── database_catalog.json
│   └── metanexus.example.json
├── defs/
│   ├── kraken2_bracken.def
│   ├── mapping_depth.def
│   ├── metabinner.def
│   ├── comebin.def
│   └── vamb.def
├── scripts/
│   ├── check_def_syntax.sh
│   ├── config_schema.py
│   ├── execution_plan.py
│   ├── generate_pipeline_summaries.py
│   ├── inspect_versions.py
│   ├── manage_databases.py
│   ├── resolve_config.py
│   ├── run_container_tests.sh
│   ├── validate_pipeline_outputs.py
│   ├── write_benchmark_manifest.py
│   ├── write_disk_space_report.py
│   └── write_error_record.py
├── tests/
│   ├── test_cli_stabilization.py
│   ├── test_execution_plan.py
│   ├── test_inspect_versions.py
│   ├── test_resolve_config.py
│   └── test_write_disk_space_report.py
└── containers/                 # Created automatically
```

The five local `.def` files are required by the Makefile targets that build the corresponding container images.

## Requirements

### Recommended: Apptainer mode

- Linux
- Bash
- GNU Make
- Python 3, used by the Makefile to query container tags
- Apptainer or Singularity
- Internet access during initial image build/download
- Sufficient disk space for container images, reference databases, intermediate BAM files, bins, and assemblies

Apptainer builds use `--fakeroot` by default. If `--fakeroot` is unavailable on your system, override the Make variable with an appropriate site-specific build option.

### Alternative: Mamba mode

Mamba mode requires:

- `mamba` available in `PATH`
- Host-accessible binaries for fastp, MEGAHIT, Kraken2, Bracken, Bowtie2, SAMtools, JGI depth, and CoverM as applicable
- Named environments configured in the script for Vamb, MetaBinner, COMEBin, MetaWRAP, CheckM2, and GTDB-Tk
- A host path to the MetaBinner scripts supplied with `--metabinner-scripts-dir`

## Read inputs

Both read-directory options use paired, gzip-compressed FASTQ files directly
inside the directory, with these exact suffixes:

```text
sample_01_R1.fastq.gz
sample_01_R2.fastq.gz
sample_02_R1.fastq.gz
sample_02_R2.fastq.gz
```

For every `*_R1.fastq.gz` file, a corresponding `*_R2.fastq.gz` file must exist.
`-r, --reads-dir DIR` supplies **raw reads**. With fastp enabled, fastp reads
from this directory and the remaining stages use `OUTDIR/01_qc/trimmed`; with
`--no-fastp`, they use the raw files directly. `--clean-reads-dir DIR` supplies
reads already cleaned outside the pipeline and renders internal `01_fastp`
`not-applicable` in the effective stage graph (`--no-fastp` is also accepted).
The external files are consumed in place; the pipeline does not copy or rename
them. The two directory options are mutually exclusive.

## Required databases

The pipeline accepts database paths as command-line arguments:

| Argument | Expected path | Required when |
|---|---|---|
| `--kraken2-db` | Kraken2/Bracken database directory | Kraken2 is enabled |
| `--checkm2-db` | CheckM2 DIAMOND database file, such as `uniref100.KO.1.dmnd` | CheckM2 is enabled and reached |
| `--gtdbtk-data-path` | GTDB-Tk reference-data directory | GTDB-Tk is enabled |

The Kraken2 database must contain the files needed by Kraken2 and the Bracken files matching the configured read length and taxonomic level.

## Installation

Clone the repository and enter its directory:

```bash
git clone https://github.com/RicardoRiverosCanessa/metagenomics
cd metagenomics
chmod +x run_metagenomics_pipeline.sh
```

Check that Apptainer or Singularity is available:

```bash
make check-env
```

Build or download all 12 container images:

```bash
make setup
```

Alternatively, manage the two image groups separately:

```bash
make build-containers   # Build the five images defined locally
make pull-containers    # Download the seven remote images
```

Verify the containers and their principal commands:

```bash
make test-containers
```

## Basic usage

```bash
bash run_metagenomics_pipeline.sh \
  --profile full \
  --reads-dir /data/project/reads \
  --kraken2-db /databases/kraken2 \
  --checkm2-db /databases/checkm2/uniref100.KO.1.dmnd \
  --gtdbtk-data-path /databases/gtdbtk \
  --outdir ./metagenomics_out
```

The script uses Apptainer mode by default. Automatic container pulling has been retired; containers must be prepared beforehand with `make pull-containers` (or `make setup`). If a required `.sif` image is missing, unreadable, or invalid, the stage classifies as `runtime-unavailable`: `--plan` reports `executable=false` and `planned_action="blocked"`, while `--strict-plan`, `--dry-run`, and normal execution exit `1` before creating `OUTDIR`. Passing `--auto-pull-sif` or setting `AUTO_PULL_SIF=true` is rejected with exit code 2.

## Command-line options

### Identity and version inspection

| Option | Description |
|---|---|
| `-V, --version` | Display MetaNexus canonical identity and release status, then exit immediately |
| `--versions` | Inspect active pipeline tools, runtimes, and databases in a strictly read-only manner without executing analysis or creating `OUTDIR` |
| `--versions-all` | Inspect all tools, runtimes, and reference databases across all pipeline stages, regardless of profile or disabled stages |
| `--versions-deep` | Perform cryptographic fingerprinting (SHA-256) of runtime container images and databases (except deep GTDB-Tk) |
| `--versions-format <text\|json>` | Output format: human-readable aligned text (default) or machine-readable JSON |
| `--strict-versions` | Exit with code 1 if any inspected tool, runtime, or database is unavailable or unknown |

```bash
# Show canonical identity
./run_metagenomics_pipeline.sh --version
./run_metagenomics_pipeline.sh -V

# Read-only inspection of active tools and runtimes (default: full profile)
./run_metagenomics_pipeline.sh --versions

# Inspect taxonomy profile tools in JSON format
./run_metagenomics_pipeline.sh --versions --profile taxonomy --versions-format json

# Inspect all pipeline stages and compute deep image fingerprints
./run_metagenomics_pipeline.sh --versions --versions-all --versions-deep

# Strict verification: fail if any required tool or database is unavailable
./run_metagenomics_pipeline.sh --versions --strict-versions
```

### Execution plan inspection (--plan)

| Option | Description |
|---|---|
| `--plan` | Inspect and display the canonical execution plan in a strictly read-only manner without executing analysis or creating `OUTDIR` |
| `--plan-format <text\|json>` | Output format: human-readable aligned text (default) or machine-readable JSON (requires `--plan`) |
| `--plan-details <summary\|full>` | Detail level: full with stage details (default) or summary table only (requires `--plan`) |
| `--strict-plan` | Exit with code 1 if any required stage is blocked (requires `--plan`) |

```bash
# Terminal execution plan inspection (human-readable table + stage details)
./run_metagenomics_pipeline.sh --plan

# Structured JSON execution plan
./run_metagenomics_pipeline.sh --plan --plan-format json

# High-level summary table only
./run_metagenomics_pipeline.sh --plan --plan-details summary

# Automated gating: fail if any required stage is blocked
./run_metagenomics_pipeline.sh --plan --strict-plan

# Execution plan inspection with profile and selective rerun flags
./run_metagenomics_pipeline.sh --plan --profile assembly --force-stage 04_mapping
./run_metagenomics_pipeline.sh --plan --restart-from 08_checkm2
```

### Configuration and effective settings (--config, --print-config)

| Option | Description |
|---|---|
| `--config FILE` | Load pipeline options from a versioned JSON configuration file |
| `--print-config` | Inspect and display effective configuration and provenance without executing analysis or creating `OUTDIR` |
| `--print-config-format <text\|json>` | Output format for `--print-config`: human-readable table (`text`, default) or machine-readable JSON (`json`) |

```bash
# Read-only inspection of effective settings with provenance
./run_metagenomics_pipeline.sh --print-config

# Machine-readable JSON output of effective configuration
./run_metagenomics_pipeline.sh --print-config --print-config-format json

# Load a JSON configuration file and view merged effective configuration
./run_metagenomics_pipeline.sh --config config/metanexus.example.json --print-config

# Override configuration file settings with explicit CLI arguments
./run_metagenomics_pipeline.sh --config config/metanexus.example.json --threads 16 --print-config
```

### Paths and resources

| Option | Description |
|---|---|
| `--config FILE` | Versioned JSON configuration file defining pipeline settings |
| `-r, --reads-dir DIR` | Directory containing raw paired-end reads |
| `--clean-reads-dir DIR` | Directory containing externally cleaned paired-end reads (renders `01_fastp` not-applicable) |
| `--profile PROFILE` | `full`, `taxonomy`, `assembly`, or `custom`; default: `full` |
| `--taxonomy-only` | Alias for `--profile taxonomy` |
| `--assembly-only` | Alias for `--profile assembly` |
| `--kraken2-db DIR` | Kraken2/Bracken database directory |
| `--checkm2-db FILE` | CheckM2 database file |
| `--gtdbtk-data-path DIR` | GTDB-Tk reference-data directory |
| `-a, --assembly-in FILE` | External assembly FASTA (renders `02_megahit` not-applicable) |
| `-o, --outdir DIR` | Output directory; default: `./metagenomics_out` |
| `--metabinner-scripts-dir DIR` | MetaBinner scripts path; mainly required in Mamba mode |
| `--binners LIST` | Comma-separated selection: `vamb`, `metabinner`, `comebin`; default: all three |
| `--comebin-device DEVICE` | COMEBin training device: `cpu`, `cuda`, or `cuda:N`; default: `cpu` |
| `--comebin-seed INTEGER` | Non-negative COMEBin random seed; default: `42` |
| `--min-completeness VALUE` | Minimum CheckM2 completeness to retain a MAG; inclusive, default: `70` |
| `--max-contamination VALUE` | Maximum CheckM2 contamination to retain a MAG; inclusive, default: `10` |
| `--vamb-binsplit-separator CHAR` | Advanced Vamb binsplitting separator; disabled unless explicitly supplied |
| `--refinement-mode MODE` | Consensus refinement policy: `auto`, `always`, or `never` |
| `--refinement` / `--no-refinement` | Aliases for `--refinement-mode always` / `never` |
| `--bins-dir DIR` | Directory containing one final external bin collection (renders internal binning/refinement `not-applicable`; `--no-binning` is also accepted) |
| `--bins-source SOURCE` | `auto`, `vamb`, `metabinner`, `comebin`, `refined`, or `external`; default: `auto` |
| `--bam-dir DIR` | External `<sample>.sorted.bam` files and `.bai`/`.csi` indexes |
| `--bam-manifest FILE` | External BAM manifest with `sample_id`, `bam`, and `index` columns |
| `--jgi-depth-file FILE` | External JGI `jgi_summarize_bam_contig_depths` table |
| `--tmpdir DIR` | Base directory for temporary pipeline workspaces (creates an isolated RUN_ID directory below) |
| `--keep-temporary` | Preserve current execution's temporary workspace after success or failure |
| `--no-keep-temporary` | Remove current execution's temporary workspace during controlled cleanup (default) |
| `--start-from STAGE` | Inclusive ordinal start stage (`before-start` stages do not run and satisfy consumers only via valid checkpoints/products or external inputs) |
| `--stop-after STAGE` | Inclusive ordinal stop stage (`after-stop` stages do not validate inputs/runtimes/DBs or execute) |
| `--resume` | Reuse valid checkpoints (default) |
| `--force-stage STAGE` | Force one stage; repeatable, rebuilds its effective descendants |
| `--restart-from STAGE` | Destructively clears one stage and its effective descendants |
| `-t, --threads INT|auto` | Number of CPU threads, or `auto` for canonical detection; default: `auto` |
| `-m, --memory INT|auto` | RAM limit in GiB, or `auto` for canonical detection; default: `auto` |
| `-e, --engine MODE` | Execution mode: `apptainer` or `mamba` |
| `-h, --help` | Display command-line help |

### Resource resolution contract (--threads, --memory)

MetaNexus separates requested resource declarations from effective concrete execution limits and provenance tracking:

- **Requested fields**: `threads_requested`, `memory_requested` record user or configuration intent (e.g. positive integer or `"auto"`).
- **Effective fields**: `threads_effective`, `memory_effective` record concrete, positive integer limits used during execution (memory in binary integer GiB: 1 GiB = 1,073,741,824 bytes).
- **Provenance labels**: `threads_source`, `memory_source` indicate where the effective value originated:
  - `cli`: Explicit command-line flag (`-t`, `--threads`, `-m`, `--memory`).
  - `config`: Explicit setting from a JSON configuration file.
  - `environment`: Explicit setting from environment variables (`THREADS`, `MEMORY`).
  - `profile`: Preset profile configuration.
  - `builtin`: Default baseline values.
  - `scheduler`: Auto-detected from scheduler allocations (`SLURM_CPUS_PER_TASK`, `PBS_NP`, `SLURM_MEM_PER_NODE`). When both Slurm and PBS are present, Slurm is deterministically selected.
  - `cgroup`: Auto-detected from container or cgroup resource limits (cgroup v2 `cpu.max`/`memory.max` or v1 `cpu.cfs_quota_us`/`memory.limit_in_bytes`). When scheduler and cgroup have the same minimum capacity, `cgroup` wins source attribution.
  - `auto-detected`: Auto-detected from host hardware capacity (`nproc`/`getconf`/`/proc/cpuinfo` and `MemTotal` from `/proc/meminfo`).

#### Auto-resolution and multi-candidate hierarchy

When threads or memory are set to `auto`, the pipeline collects all applicable finite candidates:
- **Minimum finite capacity**: Effective capacity is resolved as the minimum finite positive limit among detected scheduler allocations, cgroup limits, and host physical capacity. Raw capacity is never allowed to exceed active cgroup hard limits.
- **Host-only margins**: Host safety margins (`CPU_RESERVE=2` logical cores when host CPU > 4, and `MEM_FRACTION=85%` of capacity when host RAM >= 4 GiB) apply **only** when host fallback is the selected source and no scheduler or finite cgroup constraint exists. They are never applied to scheduler or cgroup allocations.
- **Low-memory handling**: Constrained memory between 1 GiB and 3 GiB is used exactly without inflation or upward rounding (the 4 GiB minimum is never applied to constrained limits). Capacity below 1 GiB fails operationally before execution or OUTDIR creation.
- **Precedence over test hooks**: Test injection hooks (`METANEXUS_TEST_DETECTED_CORES`, `METANEXUS_TEST_DETECTED_MEM_GB`) only mock detected capacity under `auto` and never override explicit numeric CLI, config, or environment requests.

#### Canonical early resolution and mode parity

Resource resolution occurs exactly once during configuration loading, before execution planning, dry-run evaluation, checkpoint compatibility checks, or action assignment:
- **Mode parity**: For the same invocation and resource environment, `--plan`, `--dry-run`, and normal execution produce identical effective resource values and identical checkpoint reuse decisions.
- **Read-only evaluation**: `--plan` and `--dry-run` evaluate resources strictly in memory without creating `OUTDIR`, writing temporary files, or triggering container builds.
- **Checkpoint compatibility**: Checkpoint configuration manifests record concrete effective values (`threads_effective`, `memory_effective`), not unresolved `"auto"`. Checkpoint reuse verification compares effective values and ignores provenance differences so running under different schedulers with identical resource allocations reuses checkpoints without re-execution.
- **Configuration freeze**: Resolved effective resources are frozen into immutable variables alongside workflow configuration. Any post-freeze attempt to mutate resources is detected and aborts execution with invariant failure (exit code 3).

### COMEBin training device

COMEBin defaults to CPU (`COMEBIN_DEVICE=cpu`, seed `COMEBIN_SEED=42`).
`--comebin-device DEVICE` accepts `cpu`, `cuda`, or `cuda:N`, where `N` is a
zero-based non-negative CUDA device index. `cpu` works with CPU-only or
CUDA-enabled PyTorch and does not require a GPU. `cuda` lets COMEBin choose the
default CUDA device; `cuda:N` requests a specific device and is checked against
the selected runtime's visible device count.

The pipeline passes the selection to COMEBin's short-option wrapper as
`run_comebin.sh -d DEVICE`. The wrapper parses options with `getopts`;
`--device` is not valid and must not be used. CUDA requires a CUDA-built
PyTorch, a visible GPU, and `torch.cuda.is_available()` to be true. In
Apptainer mode the pipeline adds `--nv` only to the COMEBin invocation when
`cuda` or `cuda:N` is requested; CPU execution never adds `--nv`. Mamba mode
checks the selected COMEBin environment directly.

The current `defs/comebin.def` builds PyTorch with `pytorch` and `cpuonly`.
That image supports CPU training, but it does not support CUDA requests. To use
CUDA, build and select a separate COMEBin image containing CUDA-enabled
PyTorch and compatible host GPU drivers.

Examples:

### CPU

```bash
bash run_metagenomics_pipeline.sh --binners comebin \
  --comebin-device cpu
```

### CUDA

```bash
bash run_metagenomics_pipeline.sh --binners comebin \
  --comebin-device cuda:0
```

The CUDA example requires a different COMEBin image built with CUDA-enabled
PyTorch. Authoritative COMEBin checkpoint compatibility is governed by the
canonical runtime identity fingerprint (e.g. container image hash or conda-meta package
manifest), while runtime PyTorch/CUDA diagnostic observations (`pytorch_version`,
`pytorch_cuda_build`, `pytorch_cuda_available`, `cuda_device_count`) are recorded
in the checkpoint `.config` for auditability but excluded from compatibility comparison.
Both the device and seed are recorded in the COMEBin checkpoint; a
change invalidates COMEBin and its effective descendants, but not independent
stages such as mapping, Vamb, or MetaBinner.

### Enable or disable optional stages

| Enable | Disable | Default |
|---|---|---:|
| `--fastp` | `--no-fastp` | Enabled |
| `--megahit` | `--no-megahit` | Enabled |
| `--kraken2` | `--no-kraken2` | Enabled |
| `--reassembly` | `--no-reassembly` | Disabled |
| `--gtdbtk` | `--no-gtdbtk` | Enabled |
| `--mapping` | `--no-mapping` | Enabled |
| `--binning` | `--no-binning` | Enabled |
| `--refinement` | `--no-refinement` | `auto` (consensus refinement is resolved from the selected binners and bins source) |
| `--checkm2` | `--no-checkm2` | Enabled |
| `--mag-filtering` | `--no-mag-filtering` | Enabled |
| `--coverm` | `--no-coverm` | Enabled |
| `--summary` | `--no-summary` | Enabled |
| `--taxonomy-summary` | `--no-taxonomy-summary` | Enabled |
| `--mag-summary` | `--no-mag-summary` | Enabled |
| `--run-overview` | `--no-run-overview` | Enabled |
| `--bracken` | `--no-bracken` | Enabled |
| `--keep-temporary` | `--no-keep-temporary` | Disabled (`--no-keep-temporary`) |
| `--dry-run` | `--no-dry-run` | Disabled |
| `--force` | `--no-force` | Disabled |

Priority follows the normative precedence ladder: **built-in defaults < profile defaults < supported environment variables < configuration file settings < explicit command-line options**. The profile selector is resolved first (explicit CLI `--profile` > config `profile` > default `full`), so for example `--profile assembly --no-gtdbtk` and `--no-gtdbtk --profile assembly` have the same result. If an individual option is repeated, its last occurrence wins. See [Configuration File and Effective Settings](#configuration-file-and-effective-settings---config---print-config) for full precedence details.

### Stage dependencies and stopping early

The pipeline checks the requested configuration during preflight and does not
silently enable or disable stages. Binning, consensus refinement, CheckM2, and
MAG filtering are distinct operations: all selected binners run; refinement
combines two or more bin collections; CheckM2 evaluates the chosen bins; MAG
filtering selects bins using CheckM2 quality thresholds. The supported
dependencies are:

- Binning requires only the coverage products consumed by each selected binner;
  these can come from internal mapping or external inputs.
- Consensus refinement requires at least two selected binners.
- Reassembly is optional (`--reassembly` / `--no-reassembly`) and consumes the resolved active bin source (`BINS_SOURCE_RESOLVED`: `vamb`, `metabinner`, `comebin`, `refined`, or `external`), whether refinement ran or was skipped.
- CheckM2 requires a resolved bin collection; it consumes `07_reassembly` when reassembly is enabled or the resolved bin source directly when reassembly is disabled.
- MAG filtering requires CheckM2.
- GTDB-Tk and CoverM each require MAG filtering.
- Mapping requires reads and an assembly. When MEGAHIT is disabled without `--assembly-in`, before-start `02_megahit` requires a valid checkpoint and assembly FASTA (`--assembly-in` supplies an external FASTA without requiring `--no-megahit`); Kraken2 alone does not require an assembly.
- Summary requires selected MAGs and at least one active tabular result source.

`--assembly-in FILE` supplies an external assembly and renders internal
`02_megahit` `not-applicable` in the effective stage graph (`--no-megahit` is
also accepted for clarity, not required).

### Deterministic External-Source Precedence

Supplying an external input option marks its internal producer `not-applicable` in the effective stage graph without requiring the corresponding `--no-*` disable flag (which remains accepted if you explicitly want `disabled` classification):

1. **Reads**: `--clean-reads-dir DIR` takes precedence as `external-clean` and marks `01_fastp` `not-applicable` without requiring `--no-fastp`. Otherwise, `-r, --reads-dir DIR` resolves to `fastp-clean` when fastp is enabled or `raw` when `--no-fastp` is given. Supplying both `--reads-dir` and `--clean-reads-dir` is mutually exclusive (exit code `2`). Read directories are only inspected when at least one enabled, applicable, in-range, reachable consumer requires reads.
2. **Assembly**: `-a, --assembly-in FILE` renders `02_megahit` `not-applicable` (without requiring `--no-megahit`) and supplies `CONTIGS` directly to downstream consumers.
3. **Coverage**: Any external coverage option (`--bam-dir`, `--bam-manifest`, or `--jgi-depth-file`) resolves `COVERAGE_SOURCE=external` and renders `04_mapping` `not-applicable` (without requiring `--no-mapping`). `--bam-dir` and `--bam-manifest` are mutually exclusive; within `--bam-manifest`, omitted index fields resolve deterministically in priority order `${bam}.bai`, `${bam%.*}.bai`, `${bam}.csi`, `${bam%.*}.csi`. Otherwise, `RUN_MAPPING=true` selects `internal` and `RUN_MAPPING=false` selects `none`.
4. **Bins**: `--bins-dir DIR` resolves `BINS_SOURCE_RESOLVED=external` (with `--bins-source auto|external`) and renders `05a_vamb`, `05b_metabinner`, `05c_comebin`, and `06_refinement` `not-applicable` (without requiring `--no-binning`), routing ownership strictly to `07_reassembly` when enabled or `08_checkm2` when reassembly is disabled (only validated if that direct consumer is in-range and reachable). Otherwise, internal `--binners` order (`vamb,metabinner,comebin`), `--refinement-mode`, and `--bins-source` resolve either `06_refinement` (`refined`) or the selected binner (`05a_vamb`, `05b_metabinner`, `05c_comebin`) directly as the upstream dependency of `07_reassembly` or `08_checkm2`.
When no active stage needs an assembly, the file is optional. If provided, it is
validated as a non-empty FASTA. Its path is normalized, the parent directory is
bind-mounted in Apptainer, and the input file is used in place without copying
or modifying it.

### Mapping and coverage inputs

`RUN_MAPPING` controls only whether internal mapping runs. `COVERAGE_SOURCE` is
resolved independently as `internal`, `external`, or `none`:

| Source | Resolution | Mapping stage |
|---|---|---|
| `internal` | `RUN_MAPPING=true`; produces BAMs, indexes, and JGI depth | Active |
| `external` | External coverage options supplied | Not applicable (`04_mapping` omitted from effective graph; `--no-mapping` also accepted) |
| `none` | `RUN_MAPPING=false` and no external coverage options supplied | Disabled |

When external coverage options are supplied, `COVERAGE_SOURCE` resolves to
`external` and internal `04_mapping` becomes `not-applicable` (`--no-mapping` is
also accepted for clarity). External files and databases are
mounted read-only for consumers that need them and are never copied, renamed,
or deleted. Symlinks used by COMEBin are created inside the pipeline output
directory and point to those read-only inputs.

The requirements below are derived from the current commands and drive
preflight, bind mounts, manifests, graph edges, and invalidation:

| Binner | Assembly | BAM and index | JGI depth | Reads / abundance table |
|---|---:|---:|---:|---|
| Vamb | Yes | No | Yes | No |
| MetaBinner | Yes | No | Yes | No |
| COMEBin | Yes | Yes | No | No |

Vamb and MetaBinner can use internal mapping or `--jgi-depth-file`; COMEBin
uses internal mapping or BAM inputs. This implementation has no binner that
can run with `COVERAGE_SOURCE=none`, so disable binning for a no-coverage run.
No abundance-table options are exposed because none of the current binner
commands consumes an additional external abundance table.

Vamb's abundance TSV is generated by the pipeline from the selected JGI depth
table and validated against the assembly before Vamb runs.

`--bam-dir` uses `<sample_id>.sorted.bam` and its `<bam>.bai` or `<bam>.csi`
index. When these names associate unambiguously with active samples, the
pipeline generates an internal manifest. Otherwise, supply a tab-separated
`--bam-manifest` file.

#### BAM Manifest Schema and Identity Contract (`metadata-v1`)

The pipeline supports external BAM manifests via `--bam-manifest FILE` using the
canonical `metadata-v1` composite input fingerprinting method:

* **Single Authority**: `scripts/execution_plan.py` is the single canonical authority
  for BAM manifest parsing, index resolution, duplicate validation, and `metadata-v1`
  fingerprinting. Bash functions serve as thin adapters invoking Python subcommands with
  `--json` and decoding validated NUL-delimited fields via `decode-external-input`
  (reading sample execution targets strictly from `"samples"` without regex parsing,
  `eval`, or `jq`). Malformed JSON, exit-code mismatches, or internal helper failures
  fail closed with exit code `3`. Invalid manifests are classified as
  `input_status="invalid"` with `reason_code="external-input-invalid"` and block execution
  before plan freeze (exit code `0` valid JSON under `--plan`, exit code `1` under
  `--strict-plan`, `--dry-run`, and normal execution).
* **TSV Schema**: Supports either a 3-column format (`sample_id\tbam\tindex`) or
  a 2-column format (`sample_id\tbam`). In 3-column manifests, a dash (`-`) in
  the index column requests automatic derived index resolution.
* **Deterministic Index Resolution**: When an index is not explicitly provided,
  the pipeline searches for index candidates in deterministic priority order:
  `${bam}.bai`, `${bam%.*}.bai`, `${bam}.csi`, and `${bam%.*}.csi`.
* **Explicit and Derived Index Formats**: Indexes are explicitly typed as either
  `role=index index_format=bai` or `role=index index_format=csi`. Replacing a BAI index
  with a CSI index (or vice versa) strictly invalidates the composite fingerprint even
  when file size and modification time match. Unsupported index extensions are rejected.
* **Logical Path Identity**: Canonical serialization strictly uses logical paths (the
  normalized relative manifest token for relative declarations, or the normalized
  absolute declaration). Realpaths, manifest parent directories, working directories
  (CWD), and OUTDIR never enter the digest. Moving a manifest together with its relative
  BAM/index files preserves identical composite fingerprinting across systems when
  metadata (size and `mtime_ns`) is preserved. Absolute declarations remain intentionally
  mount-sensitive.
* **Comments and Formatting**: Blank lines and comment lines beginning with `#`
  are permitted and ignored. Trailing whitespace and tabs are handled safely.
* **Uniqueness & Inode Deduplication**: Sample IDs must be unique across rows.
  Logical BAM paths and physical files (resolved via device and inode) must be
  strictly unique; duplicate physical BAM or index files (e.g. through symlinks
  or hard links) are rejected.
* **Payload-Free Identity**: BAM and index payload bytes are never read or hashed
  for identity. The composite fingerprint uses `metadata-v1` canonical serialization
  consisting of sample ID, logical path, file type (`regular` or `symlink`), target file
  size in bytes, and target `mtime_ns`. For symlinks, target size and mtime are recorded
  without leaking the target's absolute physical path into the digest.
* **Consumer Ownership**: When `--coverage-source external` is active, the external BAM
  manifest identity is owned exclusively by `05c_comebin` (the direct consumer).
  `04_mapping` is bypassed and is not assigned BAM manifest identity.

Manifest paths can be absolute or relative to the manifest. Each BAM must be
non-empty, pass `samtools quickcheck`, and be coordinate sorted. Validation
tries host `samtools` first and uses the mapping image only as an auxiliary
validator if needed; this does not enable mapping or create mapping outputs.
External BAM names cannot prove that they match the active assembly, so
compatibility remains the user's responsibility.

`--jgi-depth-file` accepts the JGI `jgi_summarize_bam_contig_depths` table with
`contigName`, `contigLen`, and `totalAvgDepth` leading columns, followed by
numeric coverage columns. IDs must be unique and rows well formed; depth IDs
are checked against the active assembly. The file is not modified and its
absolute path, size, and mtime are recorded.

With internal mapping, the graph adds `mapping -> binner` only when that binner
consumes a mapping product. With external coverage, mapping is not a graph
node; MEGAHIT connects directly to selected binners that consume the assembly.
External assemblies are fingerprinted by their consumers and do not create a
MEGAHIT edge.

### Selecting binners and bins

`--binners` accepts one or more exact names: `vamb`, `metabinner`, and
`comebin`. Whitespace around commas is ignored, duplicates are removed, and
the normalized list is always ordered Vamb, MetaBinner, COMEBin. Every selected
method runs; `--bins-source` only determines which collection proceeds to
CheckM2 and downstream MAG stages. The pipeline does not rank or compare
binners, choose a "best" method, or run per-binner benchmarks.

### Vamb binsplitting and inputs

Vamb binsplitting is **disabled by default**. In Vamb 5.0.4, `-o` means the
binsplit separator; it is not an alias for `--outdir`. The pipeline therefore
does not pass `-o` during a normal Vamb run. It never guesses a separator from
MEGAHIT IDs and never renames contigs.

The advanced option `--vamb-binsplit-separator CHAR` enables binsplitting only
when the FASTA first-token IDs encode the source sample in this form:

```text
<sample_id><separator><contig_id>
```

For example, `S1C19` and `S2C44` are compatible with separator `C`.
`k141_60693` is **not** compatible with separator `C`: `k141` is a MEGAHIT
contig prefix, not an inferred sample ID. A MEGAHIT coassembly should normally
be run without binsplitting. Use binsplitting only for a multi-split workflow
whose input headers were explicitly prepared to preserve sample origin.
Preflight checks every FASTA header and rejects empty, multi-character,
whitespace, `/`, and `>` separators, as well as IDs where the separator is at
either edge or absent.

Vamb 5.0.4 requires a tab-separated abundance table with a header of the form
`contigname<TAB><sample_name>...` and exactly one row per FASTA record. Vamb
verifies the ordered reference hash for contigs retained by its length filter;
the pipeline additionally enforces an exact full-FASTA ID order as a safeguard.
It fails rather than inventing or silently filling abundances. Preflight also
checks unique sample and contig IDs, row widths, finite non-negative numeric
values, and FASTA/table ID correspondence before running Vamb.

`--minfasta` has a separate meaning from contig filtering: it is Vamb's minimum
bin size to emit as a FASTA file. The pipeline setting `VAMB_MINFASTA` defaults
to 1000 bp. In Vamb 5.0.4, the contig minimum is a different option, `-m`, whose
internal default is 2000 bp; this pipeline does not override it. The pipeline's
`MIN_CONTIG_LEN` (1000 bp by default) is the post-MEGAHIT assembly filter, not
the meaning of `--minfasta`. The Vamb log reports both thresholds and their
difference when MEGAHIT created the assembly. For an external assembly, the
pipeline does not claim that it applied a contig-length filter.

Examples (binsplitting remains off in the first command):

```bash
make test-dry-run PROFILE=assembly BINNERS=vamb \
  CLEAN_READS_DIR=/data/clean_reads \
  RUN_CHECKM2=no RUN_MAG_FILTERING=no RUN_GTDBTK=no RUN_COVERM=no RUN_SUMMARY=no

make test-dry-run PROFILE=assembly BINNERS=vamb \
  VAMB_BINSPLIT_SEPARATOR=C CLEAN_READS_DIR=/data/clean_reads \
  RUN_CHECKM2=no RUN_MAG_FILTERING=no RUN_GTDBTK=no RUN_COVERM=no RUN_SUMMARY=no
```

The second command is valid only when **every** first-token assembly ID follows
the required sample/separator/contig format.

`--refinement-mode auto` refines by default when at least two binners are
selected and the resolved source is `auto` or `refined`. With one selected
binner it skips refinement. `always` requires at least two binners and a
refined source; `never` requires a direct source if multiple binners are
selected. A direct `--bins-source vamb|metabinner|comebin` skips refinement
under `auto`, but all selected binners still execute. Invalid combinations
fail preflight rather than changing the requested options.
Use `--bins-dir DIR` to point at one external final bin collection. The option
renders internal binning (`05a_vamb`, `05b_metabinner`, `05c_comebin`) and
refinement (`06_refinement`) `not-applicable` in the effective stage graph
(`--no-binning` is also accepted for clarity) and resolves the target to `external`
automatically when `--bins-source` is left at `auto`. A direct `--bins-source external`
also works when paired with `--bins-dir DIR`; internal and external collections are not
mixed in one run.

#### External Bins Discovery and Identity Contract (`metadata-v1`)

When `--bins-dir DIR` is supplied, external bins are discovered and fingerprinted
under the `metadata-v1` composite input method:

* **Single Authority**: `scripts/execution_plan.py` is the sole canonical authority for
  bins discovery, bounded FASTA validation (strictly ASCII whitespace), duplicate inode
  detection, normalized `.fa` destination collision detection
  (`bin-cache-name-collision`), and `metadata-v1` fingerprinting. Bash delegates through
  thin adapters requesting `--json` and decoding via `decode-external-input` without
  regex JSON parsing, `eval`, or `jq`. External bin cache materialization in
  normal runs is deferred until after canonical plan executability is enforced.
* **Non-Recursive Discovery**: Only regular files and symlinks located directly
  within `--bins-dir` matching `.fa`, `.fna`, or `.fasta` (case-sensitive) are
  considered. Hidden files (`.*`) and subdirectories are ignored.
* **Bounded IUPAC FASTA Validation**: To prevent high I/O overhead on large bin
  collections, FASTA validation reads at most 65,536 bytes from the beginning of
  each candidate file. Leading blank lines are ignored; the first non-empty line must
  begin with `>`. At least one subsequent non-empty sequence line must be present within
  the bounded prefix. After stripping ASCII whitespace, sequence characters must belong
  strictly to the standard IUPAC nucleotide alphabet (`ACGTURYSWKMBDHVN`, case-insensitive).
  Digits (0-9), punctuation (`-`, `.`, `*`), and empty sequences are strictly rejected.
  Complete FASTA files are never hashed or read into memory.
* **Logical Path Identity & Root Invariance**: Each bin member is serialized using its
  logical path relative to the bins root (i.e. its filename), its entry type
  (`regular` or `symlink`), target size in bytes, and target `mtime_ns`. The bins root path,
  parent directory, realpath, CWD, OUTDIR, device, and inode numbers never enter the digest.
  Moving a bins root directory preserves identical composite fingerprinting across systems
  when filenames, sizes, and timestamps are preserved.
* **Symlink & Inode Invariant**: Symlinks are resolved to target metadata while recording
  the link entry type as `symlink`. Symlink target absolute paths are excluded from the digest.
  Multiple links pointing to the same underlying physical file (device + inode) are rejected
  as invalid duplicates.
* **Consumer Ownership**: External bins identity is assigned to the direct consumer:
  `07_reassembly` when reassembly is enabled, or `08_checkm2` when reassembly is
  disabled.
* **Member Count Invariant**: Checkpoint manifests record `external_input_member_count`.
  On checkpoint reuse, both fingerprint equality and member count equality are
  strictly verified; a matching fingerprint with mismatched member count fails
  immediately with exit code 3.
* **Observational Metadata Limitations**: The `metadata-v1` method operates on
  filesystem metadata (target file size in bytes, nanosecond modification time
  `mtime_ns`, and entry type). If files are modified without updating their
  timestamps or sizes, or on filesystems without sub-second timestamp resolution,
  changes could go undetected. Normal filesystem operations that alter size or
  `mtime` will correctly invalidate the composite fingerprint.
* **Read-Only Mode Parity**: `--plan` and `--dry-run` perform identical discovery
  and fingerprint calculations completely in memory without creating `OUTDIR`,
  temporary files, or external bin caches. Normal execution materializes the
  external bins cache in `00_inputs/external_bins/current/final_bins`.
* **Execution Concurrency & Generation Pinning**: Normal runs acquire a
  non-blocking exclusive `flock` on `OUTDIR/.metanexus-run.lock` before writing
  persistent outputs or checkpoints; a second concurrent run targeting the same
  `OUTDIR` fails fast with exit code `1` while independent `OUTDIR` paths run
  concurrently, and read-only modes (`--plan`, `--dry-run`, `--print-config`,
  `--versions`) never acquire run locks. Direct external-bins consumers
  (`07_reassembly`, or `08_checkm2` when reassembly is disabled) resolve and pin
  the active canonical generation (`00_inputs/external_bins/generations/<id>/final_bins`)
  under a shared `.in-use.lock` lease so concurrent cache rotation/pruning
  never deletes an active generation during validation or stage execution.

Normalized bins are exposed at:

```text
05_binning/vamb/final_bins/
05_binning/metabinner/final_bins/
05_binning/comebin/final_bins/
```

These contain stable `*.fa` links to the binner's real final bins; source
outputs are not renamed or modified. `BINS_FOR_QC` resolves to one of these
directories or to the MetaWRAP refined-bin directory.

Examples:

```bash
# One method: no refinement
bash run_metagenomics_pipeline.sh --profile assembly --binners vamb \
  --refinement-mode auto --bins-source auto --clean-reads-dir /data/clean_reads

# Two methods and consensus refinement
bash run_metagenomics_pipeline.sh --profile assembly --binners vamb,metabinner \
  --refinement-mode auto --bins-source auto --clean-reads-dir /data/clean_reads

# Run both methods but use Vamb bins directly, without refinement
bash run_metagenomics_pipeline.sh --profile assembly --binners vamb,metabinner \
  --refinement-mode auto --bins-source vamb --clean-reads-dir /data/clean_reads

# Three methods, refinement forced
bash run_metagenomics_pipeline.sh --profile assembly \
  --binners vamb,metabinner,comebin --refinement-mode always \
  --bins-source refined --clean-reads-dir /data/clean_reads

# Several methods without refinement: choose the direct collection explicitly
bash run_metagenomics_pipeline.sh --profile assembly \
  --binners vamb,comebin --refinement-mode never --bins-source comebin \
  --clean-reads-dir /data/clean_reads

# No binning: turn off dependent MAG stages explicitly
bash run_metagenomics_pipeline.sh --profile custom --no-fastp --no-kraken2 \
  --no-megahit --no-mapping --no-binning --no-checkm2 --no-mag-filtering \
  --no-gtdbtk --no-coverm --no-summary
```

Use `--start-from <stage>` and `--stop-after <stage>` to bound an inclusive ordinal
execution range across `--plan`, `--plan --strict-plan`, `--dry-run`, and normal
execution. Both options accept canonical stage IDs (`01_fastp`, `03_kraken2`,
`02_megahit`, `04_mapping`, `05a_vamb`, `05b_metabinner`, `05c_comebin`,
`06_refinement`, `07_reassembly`, `08_checkm2`, `09_filter_mags`, `10_gtdbtk`,
`11_coverm`, `12a_taxonomy_summary`, `12b_mag_summary`, `12c_run_overview`) or
their exact public aliases (`fastp`, `kraken2`, `megahit`, `mapping`, `vamb`,
`metabinner`, `comebin`, `refinement`, `reassembly`, `checkm2`, `mag-filtering`,
`gtdbtk`, `coverm`, `taxonomy-summary`, `mag-summary`, `run-overview`). Unknown,
ambiguous prefixes, legacy umbrella names (such as `binning` or `summary`), or
ranges where `order(start) > order(stop)` exit with code `2` before planning or
creating `OUTDIR`. Stages before `--start-from` never run implicitly and satisfy
in-range consumers only through valid prior checkpoints/products or explicit
external inputs (`--clean-reads-dir`, `-a/--assembly-in`, `--bam-dir`/`--bam-manifest`,
`--jgi-depth-file`, `--bins-dir`); stages after `--stop-after` are marked
`out-of-range` and never probe runtimes, databases, checkpoints, or inputs. For example:

```bash
bash run_metagenomics_pipeline.sh --reads-dir /data/reads \
  --kraken2-db /databases/kraken2 --start-from 01_fastp --stop-after 05a_vamb
```

The final summary uses the available MAG FASTA list as its base and adds
CheckM2, GTDB-Tk, and CoverM columns when their result files are available.
Unavailable source fields remain `NA`; a summary is omitted with a warning
when no non-empty MAGs are available.

## Examples

### Full pipeline with raw reads

```bash
bash run_metagenomics_pipeline.sh \
  --profile full \
  --reads-dir /data/raw_reads \
  --kraken2-db /databases/kraken2 \
  --checkm2-db /databases/checkm2/uniref100.KO.1.dmnd \
  --gtdbtk-data-path /databases/gtdbtk \
  --outdir ./metagenomics_out_test \
  --dry-run
```

The dry run still performs pre-flight validation of reads, database paths,
execution mode, and required configuration.

### Taxonomy-only with raw reads (fastp enabled)

```bash
bash run_metagenomics_pipeline.sh --profile taxonomy \
  --reads-dir /data/raw_reads --kraken2-db /db/kraken2
```

### Taxonomy-only with raw reads (fastp disabled)

```bash
bash run_metagenomics_pipeline.sh --profile taxonomy \
  --reads-dir /data/raw_reads --no-fastp --kraken2-db /db/kraken2
```

### Taxonomy-only with externally cleaned reads

```bash
bash run_metagenomics_pipeline.sh --profile taxonomy \
  --clean-reads-dir /data/clean_reads \
  --kraken2-db /db/kraken2
```

> Note: `--clean-reads-dir` renders `01_fastp` `not-applicable`; `--no-fastp` is accepted for clarity but not required.

### Assembly-only with externally cleaned reads

```bash
bash run_metagenomics_pipeline.sh --profile assembly \
  --clean-reads-dir /data/clean_reads \
  --checkm2-db /db/checkm2/uniref100.KO.1.dmnd \
  --gtdbtk-data-path /db/gtdbtk
```

### Assembly-only with an external assembly

```bash
bash run_metagenomics_pipeline.sh --profile assembly \
  --assembly-in /data/assembly/final.contigs.fa \
  --clean-reads-dir /data/clean_reads \
  --checkm2-db /db/checkm2/uniref100.KO.1.dmnd \
  --gtdbtk-data-path /db/gtdbtk
```

> Note: Neither `--no-megahit` nor `--no-fastp` is required here because `--assembly-in` and `--clean-reads-dir` render internal `02_megahit` and `01_fastp` `not-applicable` automatically.

### Custom stage selection

```bash
bash run_metagenomics_pipeline.sh --profile custom \
  --reads-dir /data/raw_reads --fastp \
  --no-kraken2 --megahit --mapping --binning --refinement \
  --checkm2 --mag-filtering --no-gtdbtk --coverm --summary \
  --checkm2-db /db/checkm2/uniref100.KO.1.dmnd
```

### Use the Makefile dry-run target

```bash
make test-dry-run \
  PROFILE=full \
  READS_DIR=/data/raw_reads \
  KRAKEN2_DB=/databases/kraken2 \
  CHECKM2_DB=/databases/checkm2/uniref100.KO.1.dmnd \
  GTDBTK_DATA_PATH=/databases/gtdbtk \
  OUTDIR=./metagenomics_out_test
```

This target first runs `bash -n` and then launches the pipeline with `--dry-run`.
Read directories and database arguments are passed only when their Make
variables are non-empty, so an inactive branch does not require its database.
When `CLEAN_READS_DIR` is set, the target also supplies `--no-fastp`.
`RUN_MAPPING` accepts only `true` or `false`. Its implicit Makefile default
does not override a selected profile; setting `RUN_MAPPING=true|false`
explicitly passes `--mapping` or `--no-mapping`. External coverage values are
passed only when their Make variables are non-empty. Comma-separated
`FORCE_STAGE` values become repeated `--force-stage` options.

The three profile-specific Make examples are:

```bash
make test-dry-run PROFILE=full READS_DIR=/data/raw_reads \
  KRAKEN2_DB=/db/kraken2 \
  CHECKM2_DB=/db/checkm2/uniref100.KO.1.dmnd \
  GTDBTK_DATA_PATH=/db/gtdbtk

make test-dry-run PROFILE=taxonomy CLEAN_READS_DIR=/data/clean_reads \
  KRAKEN2_DB=/db/kraken2

make test-dry-run PROFILE=assembly CLEAN_READS_DIR=/data/clean_reads \
  CHECKM2_DB=/db/checkm2/uniref100.KO.1.dmnd \
  GTDBTK_DATA_PATH=/db/gtdbtk

make test-dry-run PROFILE=assembly CLEAN_READS_DIR=/data/clean_reads \
  RUN_MAPPING=false BAM_DIR=/data/bams BINNERS=comebin

make test-dry-run \
  BINNERS=comebin \
  COMEBIN_DEVICE=cpu

make test-dry-run \
  BINNERS=comebin \
  COMEBIN_DEVICE=cuda:0

make test-dry-run \
  PROFILE=assembly \
  MIN_COMPLETENESS=80 \
  MAX_CONTAMINATION=5

make test-dry-run PROFILE=assembly CLEAN_READS_DIR=/data/clean_reads \
  RUN_MAPPING=false JGI_DEPTH_FILE=/data/coverage/depth.txt BINNERS=vamb

make test-dry-run PROFILE=assembly CLEAN_READS_DIR=/data/clean_reads \
  RUN_MAPPING=false JGI_DEPTH_FILE=/data/coverage/depth.txt \
  BINNERS=vamb FORCE_STAGE=vamb

make test-dry-run PROFILE=assembly CLEAN_READS_DIR=/data/clean_reads \
  RUN_MAPPING=false BAM_MANIFEST=/data/bams.tsv BINNERS=comebin \
  RESTART_FROM=comebin

make test-dry-run PROFILE=assembly RUN_MEGAHIT=no \
  ASSEMBLY_IN=/data/assembly/final.contigs.fa \
  CLEAN_READS_DIR=/data/clean_reads \
  CHECKM2_DB=/db/checkm2/uniref100.KO.1.dmnd \
  GTDBTK_DATA_PATH=/db/gtdbtk
```

Setting `RUN_MEGAHIT=no` passes `--no-megahit`; supplying `ASSEMBLY_IN` also
renders internal `02_megahit` `not-applicable` in the effective stage graph.

Dry-run examples for binner selection:

```bash
make test-dry-run PROFILE=assembly BINNERS=vamb CLEAN_READS_DIR=/data/clean_reads
make test-dry-run PROFILE=assembly BINNERS=metabinner CLEAN_READS_DIR=/data/clean_reads
make test-dry-run PROFILE=assembly BINNERS=comebin CLEAN_READS_DIR=/data/clean_reads
make test-dry-run PROFILE=assembly BINNERS=vamb,metabinner \
  REFINEMENT_MODE=auto BINS_SOURCE=auto CLEAN_READS_DIR=/data/clean_reads
make test-dry-run PROFILE=assembly BINNERS=vamb,metabinner,comebin \
  REFINEMENT_MODE=auto BINS_SOURCE=auto CLEAN_READS_DIR=/data/clean_reads
make test-dry-run PROFILE=assembly BINNERS=vamb,comebin \
  REFINEMENT_MODE=never BINS_SOURCE=comebin CLEAN_READS_DIR=/data/clean_reads
make test-dry-run PROFILE=custom RUN_FASTP=no RUN_KRAKEN2=no RUN_MEGAHIT=no \
  RUN_MAPPING=no RUN_BINNING=no RUN_CHECKM2=no RUN_MAG_FILTERING=no \
  RUN_GTDBTK=no RUN_COVERM=no RUN_SUMMARY=no
```

### Skip Kraken2 and GTDB-Tk

```bash
bash run_metagenomics_pipeline.sh \
  --reads-dir /data/project/reads \
  --checkm2-db /databases/checkm2/uniref100.KO.1.dmnd \
  --outdir ./metagenomics_out \
  --no-kraken2 \
  --no-gtdbtk
```

When these stages are disabled, their database paths are not required.

### Enable bin reassembly

```bash
bash run_metagenomics_pipeline.sh \
  --reads-dir /data/project/reads \
  --kraken2-db /databases/kraken2 \
  --checkm2-db /databases/checkm2/uniref100.KO.1.dmnd \
  --gtdbtk-data-path /databases/gtdbtk \
  --outdir ./metagenomics_out \
  --reassembly
```

Reassembly concatenates the available paired reads into files under its output
directory before running MetaWRAP `reassemble_bins`; it does not modify the
source FASTQ files. Ensure sufficient temporary and output storage.

### Use raw reads without fastp

```bash
bash run_metagenomics_pipeline.sh \
  --reads-dir /data/project/reads \
  --kraken2-db /databases/kraken2 \
  --checkm2-db /databases/checkm2/uniref100.KO.1.dmnd \
  --gtdbtk-data-path /databases/gtdbtk \
  --outdir ./metagenomics_out \
  --no-fastp
```

### Force all stages to run again

```bash
bash run_metagenomics_pipeline.sh \
  --reads-dir /data/project/reads \
  --kraken2-db /databases/kraken2 \
  --checkm2-db /databases/checkm2/uniref100.KO.1.dmnd \
  --gtdbtk-data-path /databases/gtdbtk \
  --outdir ./metagenomics_out \
  --force
```

### Run with Mamba

```bash
bash run_metagenomics_pipeline.sh \
  --engine mamba \
  --reads-dir /data/project/reads \
  --kraken2-db /databases/kraken2 \
  --checkm2-db /databases/checkm2/uniref100.KO.1.dmnd \
  --gtdbtk-data-path /databases/gtdbtk \
  --metabinner-scripts-dir /opt/software/MetaBinner/scripts \
  --outdir ./metagenomics_out
```

## Output structure

```text
metagenomics_out/
├── 01_qc/
├── 02_assembly/
├── 03_kraken2/
├── 04_mapping/
├── 05_binning/
│   ├── vamb/
│   ├── metabinner/
│   └── comebin/
├── 06_refinement/
├── 07_reassembly/
├── 08_checkm2/
├── 09_mags/
├── 10_gtdbtk/
├── 11_abundance/
├── 12_summary/
│   ├── taxonomy_summary.tsv
│   ├── taxonomy_summary.meta.json
│   ├── mag_summary.tsv
│   ├── mag_summary.meta.json
│   ├── run_overview.tsv
│   └── run_overview.meta.json
├── logs/
│   ├── run_manifest.tsv
│   ├── stage_status.tsv
│   ├── disk_space.tsv
│   ├── disk_space.current.tsv
│   ├── errors.tsv
│   └── last_error.json
└── .checkpoints/
```

Important outputs include:

- `02_assembly/final.contigs.fa`: filtered assembly.
- `03_kraken2/`: per-sample Kraken2 and Bracken results.
- `04_mapping/`: sorted and indexed BAM files.
- `05_binning/`: outputs from selected binners.
- `05_binning/<method>/final_bins/`: normalized bins from each selected method.
- `06_refinement/`: MetaWRAP-refined bins.
- `08_checkm2/quality_report.tsv`: MAG quality estimates.
- `09_mags/`: MAGs meeting the configured quality thresholds.
- `10_gtdbtk/`: GTDB-Tk classifications.
- `11_abundance/`: per-sample CoverM abundance tables.
- `12_summary/taxonomy_summary.tsv`: Read-based taxonomic classifications and abundances (Kraken2/Bracken).
- `12_summary/mag_summary.tsv`: MAG-based quality, taxonomy (GTDB-Tk), and sample coverage/abundance (CoverM).
- `12_summary/run_overview.tsv`: Technical execution overview, stage statuses, and environment inventories.
- `logs/disk_space.tsv`: Structured disk space assessment and operational telemetry for the active run.
- `logs/`: step-specific execution logs and generated helper scripts.

### On-Demand Output Directory Materialization

MetaNexus implements strict on-demand directory materialization derived directly from the canonical frozen execution plan. The pipeline does not eagerly create the analytical directory hierarchy upfront. Instead:

1. **Minimum Central Infrastructure**: A real executable execution creates only the central infrastructure required for operational coordination:
   - Root output directory (`OUTDIR`);
   - Operational logs directory (`logs/` and `logs/mamba_scripts/`);
   - Checkpoint state store (`.checkpoints/`).
   Zero analytical stage directories are created at pipeline startup.

2. **On-Demand Materialization**: Persistent and temporary analytical directories are materialized only when the respective stage is about to write (`planned_action` is `run`, `force`, or `restart`).

3. **Immediate Approved Parents**: Intermediate parent directories required by a writing stage (such as `05_binning` for `04_mapping`'s contig depth matrix `05_binning/depth_matrix.txt`) are materialized on-demand without eagerly materializing child method subdirectories (`vamb/`, `metabinner/`, `comebin/`).

4. **Non-Executing and Reused Stages**: Analytical directories are never created for stages that are:
   - **Disabled** (e.g., `--no-fastp` does not create `01_qc/`);
   - **Not applicable** (e.g., `--profile taxonomy` does not create `02_assembly/`, `04_mapping/`, `05_binning/`, etc.);
   - **Blocked** (e.g., missing dependencies or unconfigured databases);
   - **Reused** (valid checkpoints and products from prior runs are reused without directory re-creation);
   - **Outside the effective execution plan** (e.g., stages downstream of `--stop-after <stage>`).

5. **Terminal and Dry-Run Invocations**:
   - Terminal inspection modes (`--help`, `--version`, `--versions`, `--plan`, `--print-config`) never create `OUTDIR` or analytical directories.
   - Dry-run mode (`--dry-run`) performs full validation and plan preview without creating `OUTDIR` or any persistent or temporary directories on disk: dry-run with an executable plan returns `0`, whereas dry-run with required blocked stages reports the blockers and returns `1` (`--plan` mode remains descriptive and may return `0` with blocked stages).
   - Runs that fail pre-flight validation abort without creating analytical directories.

## Configurable MAG filtering

MAG filtering defaults to `MIN_COMPLETENESS=70` and
`MAX_CONTAMINATION=10`. It retains a bin only when both inclusive comparisons
hold:

```text
completeness >= MIN_COMPLETENESS
contamination <= MAX_CONTAMINATION
```

Thresholds accept integers or decimal values between 0 and 100, such as `80`,
`70.0`, `82.5`, or `5.5`; values are not rounded. For example:

```bash
bash run_metagenomics_pipeline.sh --min-completeness 80 \
  --max-contamination 5
```

For the defaults, a bin with completeness `70` and contamination `10` is
retained; completeness `69.99` or contamination `10.01` is excluded.

Only MAG filtering and effective downstream consumers of the quality-filtered
MAG collection use these thresholds. CheckM2 evaluates the selected input bins
independently of the filtering thresholds. The thresholds have no effect on
taxonomy-only runs or upstream stages such as assembly, mapping, binning,
refinement, and reassembly. They are configurable pipeline selection criteria,
not a universal classification of MAG quality. Each filtering run writes
`09_mags/mag_filter_manifest.tsv`, including reported values, thresholds,
retention status, reason, and source/output paths.

Example manifest row:

```text
mag_id	completeness	contamination	min_completeness	max_contamination	retained	reason	source_path	output_path
bin_001	70	10	70	10	true	retained	/data/bins/bin_001.fa	/results/09_mags/bin_001.fa
```

## Summary Products: Taxonomy, MAG, and Run Overview

The pipeline decomposes final reporting into three conceptually and analytically independent products located in `OUTDIR/12_summary/`:

1. **`taxonomy_summary.tsv`**: Read-based taxonomic classifications and abundances from Kraken2 and Bracken.
2. **`mag_summary.tsv`**: MAG-based quality, GTDB-Tk taxonomy, and sample-level coverage/abundance from CoverM.
3. **`run_overview.tsv`**: Technical execution metadata, stage statuses, configuration, outputs, and runtime/database inventory links.

Each product includes an accompanying `.meta.json` document providing JSON-formatted provenance, timestamps, source file paths, SHA-256 fingerprints, and publication status.

### Fundamental Architectural Guarantees

To ensure scientific rigor and avoid cross-contamination of analytical concepts:
- **`taxonomy_summary.tsv` strictly does NOT contain MAGs**: It only reports reads classified directly against reference k-mer databases.
- **`mag_summary.tsv` strictly does NOT contain Kraken2 or Bracken read abundances**: It only evaluates assembled, binned, and filtered genomes.
- **`run_overview.tsv` is NOT a biological summary**: It strictly contains execution parameters, stage plans, runtimes, error counters, and technical inventories.
- **CoverM measures MAG coverage and relative depth**, not read-based taxonomic abundance.
- **Bracken estimates read redistribution**, but does NOT substitute GTDB-Tk genome-based taxonomic placement.
- **GTDB-Tk classifies assembled genomes**, but does NOT provide read-based community profiles.

---

### 1. `taxonomy_summary.tsv`

#### Exact TSV Header
```text
sample_id	source	taxonomic_level	taxon_name	taxonomy_id	assigned_reads	estimated_reads	fraction_total_reads	status
```

#### Granularity & Columns
- **Granularity**: Long format; one row per `(sample_id, source, taxonomic_level, taxon_name)`.
- **`sample_id`**: Canonical sample identifier from `sample_manifest.tsv`. Stray reports not in the active manifest are ignored.
- **`source`**: `kraken2` or `bracken`.
- **`taxonomic_level`**: Standard rank codes (e.g., `U`, `R`, `D`, `P`, `C`, `O`, `F`, `G`, `S`) for Kraken2; configured level (e.g., `S`) for Bracken. Intermediate clades are preserved without artificial flattening.
- **`taxon_name`**: Taxon name reported by the tool with leading hierarchical indentation stripped. Cell values are sanitised against embedded tabs and newlines.
- **`taxonomy_id`**: NCBI taxonomy ID (integer). For unclassified reads in Kraken2, `taxonomy_id=0`.
- **`assigned_reads`**: Direct read count assigned to the taxon. For Kraken2, reports `direct_reads` (clade reads for `unclassified` and `root`). For Bracken, reports `kraken_assigned_reads`.
- **`estimated_reads`**: Re-estimated read count from Bracken (`new_est_reads`). When source is `kraken2`, reports `NA`.
- **`fraction_total_reads`**: Fraction of total reads (0.0 to 1.0).
- **`status`**: `classified`, `unclassified`, `zero-count`, or `estimated`.

#### Applicability
- Applicable only when `RUN_KRAKEN2=true`.
- If Kraken2 is enabled and Bracken is enabled, includes both sources.
- If Kraken2 is enabled and Bracken is disabled, includes only Kraken2 rows (`estimated_reads=NA`).
- If Kraken2 is disabled, `taxonomy_summary` is marked `not-applicable` (exit code 4), produces no output TSV, and does not read residual files from prior runs.

---

### 2. `mag_summary.tsv`

#### Exact TSV Header
```text
mag_id	sample_id	completeness	contamination	retained	filter_reason	gtdb_classification	gtdb_domain	gtdb_class	gtdb_order	gtdb_family	gtdb_genus	gtdb_species	classification_method	closest_reference	ani	af	coverm_metric	coverm_value	status
```

#### Granularity & Columns
- **Granularity**: Long format by MAG, sample, and CoverM metric.
  - When CoverM is **active**: One row per `mag_id + sample_id + coverm_metric`.
  - When CoverM is **disabled**: One row per `mag_id`, with `sample_id=NA`, `coverm_metric=NA`, `coverm_value=NA`.
  - Filtered-out MAGs (`retained=false`): Excluded from downstream GTDB-Tk and CoverM evaluation. They appear as a single row with quality metrics, `sample_id=NA`, `coverm_metric=NA`, `coverm_value=NA`, and status `quality-reported;excluded`.
- **`mag_id`**: Canonical genome identifier without `.fa`/`.fasta` extensions.
- **`sample_id`**: Sample identifier from `sample_manifest.tsv` or `NA` when CoverM is not active.
- **`completeness` / `contamination`**: Estimated percentage (0..100) from CheckM2.
- **`retained`**: `true` or `false` when MAG filtering is active; `NA` when MAG filtering is disabled.
- **`filter_reason`**: Exact retention or exclusion rationale from `mag_filter_manifest.tsv` (e.g. `retained`, `completeness_too_low`, `contamination_too_high`). `NA` when filtering is disabled.
- **`gtdb_*`**: Lineage ranks parsed from GTDB-Tk (`domain`, `class`, `order`, `family`, `genus`, `species`) alongside full `gtdb_classification`. `NA` when GTDB-Tk is disabled.
- **`classification_method` / `closest_reference` / `ani` / `af`**: Placement method, reference accession, ANI (0..100), and alignment fraction (0..1) from GTDB-Tk. `NA` when GTDB-Tk is disabled.
- **`coverm_metric` / `coverm_value`**: Metric name (`relative_abundance`, `mean_coverage`, `covered_fraction`, etc.) and float value. If a sample was not mapped or is missing in CoverM tables, `coverm_value=NA`.
- **`status`**: Composite status flags separated by semicolons: `quality-reported`, `retained`, `excluded`, `checkm2-only`, `classified`, `unclassified`, `coverm-reported`, `coverm-zero`, `coverm-missing`.

#### Applicability
- Applicable when at least one MAG stage is active: CheckM2, MAG filtering, GTDB-Tk, or CoverM.
- If all MAG stages are disabled, `mag_summary` is marked `not-applicable` (exit code 4) and produces no TSV.
- Never reads residual outputs from disabled MAG stages.

---

### 3. `run_overview.tsv`

#### Exact TSV Header
```text
section	key	value	source	status
```

#### Granularity & Columns
- **Granularity**: Key-value table (one row per key).
- **`section`**: Permitted sections: `run`, `inputs`, `configuration`, `stages`, `outputs`, `software`, `databases`, `warnings`, `errors`.
- **`key`**: Stable unique identifier within each section (e.g. `pipeline_version`, `threads`, `01_fastp.action`, `01_fastp.status`, `01_fastp.duration_seconds`, `software_inventory.path`).
- **`value`**: Text serialized value, strictly sanitised against embedded tabs, carriage returns, and newlines.
- **`source`**: Provenance identifier: `configuration`, `resume_plan`, `run_status`, `sample_manifest`, `checkpoint`, `software_inventory`, `database_inventory`, or `summary_stage`.
- **`status`**: `available`, `unknown`, `unavailable`, `pending`, `not-applicable`, `warning`, or `failed`.

#### Applicability & Failure Handling
- Applicable in every execution that passes preflight checks.
- On successful runs, published with `final_status=completed`.
- On pipeline failure, `run_status.tsv` is updated directly and idempotently with `final_status=failed`. The fatal error handler intentionally does NOT call `generate_pipeline_summaries.py` or generate `run_overview.tsv` to avoid secondary failures, recursion, or partial overview corruption. Detailed diagnostics are recorded in `OUTDIR/logs/errors.tsv` and `OUTDIR/logs/last_error.json`.

---

### 4. Metadata JSON Files (`.meta.json`)

Each summary TSV is published atomically with a companion `.meta.json` file:
- `taxonomy_summary.meta.json`
- `mag_summary.meta.json`
- `run_overview.meta.json`

Common metadata fields include:
```json
{
  "schema_version": "1",
  "summary_type": "taxonomy|mag|run-overview",
  "created_at": "2026-10-31T15:30:00Z",
  "pipeline_version": "2.0.0",
  "row_count": 42,
  "source_files": ["..."],
  "source_fingerprints": {"file.tsv": "sha256..."},
  "summary_fingerprint": "sha256...",
  "status": "available|not-applicable|failed"
}
```

---

### 5. Independent Checkpoints and Selective Invalidation

The summary stage is divided into three distinct logical checkpoints under `OUTDIR/.checkpoints/`:
- `12a_taxonomy_summary.done`
- `12b_mag_summary.done`
- `12c_run_overview.done`

#### Dependency Graph and Invalidation Isolation
- **Kraken2 / Bracken changes**: Invalidate `12a_taxonomy_summary` and `12c_run_overview`. They **never** invalidate `12b_mag_summary`.
- **CheckM2 / Filter Thresholds / GTDB-Tk / CoverM changes**: Invalidate `12b_mag_summary` and `12c_run_overview`. They **never** invalidate `12a_taxonomy_summary`.
- **Inventory and Bookkeeping Isolation**: Mutable per-run bookkeeping (`resume_plan.tsv`, `run_status.tsv`) and regenerated inventories (`software_versions.tsv`, `database_versions.tsv`) are excluded from `12c_run_overview` checkpoint compatibility comparison to prevent spurious checkpoint invalidation across identical runs. Only genuine changes to stable summary inputs (e.g. biological tables or pipeline configuration) trigger re-execution.
- **Independent Execution**:
  - `--force-stage taxonomy-summary` reruns `12a_taxonomy_summary` and updates `12c_run_overview`, leaving `12b_mag_summary` intact.
  - `--force-stage mag-summary` reruns `12b_mag_summary` and updates `12c_run_overview`, leaving `12a_taxonomy_summary` intact.
  - `--force-stage run-overview` regenerates `12c_run_overview` without recalculating biological tables.
  - Requesting the legacy name `--force-stage summary` fails immediately with an informative error prompting the user to specify `taxonomy-summary`, `mag-summary`, or `run-overview`.

#### Legacy Migration Policy
When the pipeline detects an older monolithic checkpoint `12_summary.done` or `12_summary.config`:
- The legacy checkpoint is **not** deleted during preflight.
- It is renamed/marked as `12_summary.legacy`.
- It is **never** reused as compatible with `12a`, `12b`, or `12c`.
- The new summaries are constructed cleanly and independently.

---

### 6. Atomic Publishing and Security Contracts

- **No Partial Files**: Summary files are written to temporary staging folders (`.build.<summary>.<pid>/`), validated against expected column counts, and atomically renamed into `OUTDIR/12_summary/`.
- **Failure Safety**: If summary generation fails or aborts, previous valid versions of TSVs and metadata remain intact.
- **TSV Sanitization**: All tab, carriage return, and newline characters within metadata or taxonomic names are converted to single spaces.
- **Dry-Run Protection**: Invoking `--dry-run` performs validation and argument resolution without creating staging directories or writing files.

---

## Execution Tracking & Benchmark Manifests

To support reproducible benchmarking, granular performance tracking, and cross-run comparisons without interfering with analytical checkpoints, graph execution, or output validity, the pipeline creates two centralized, versioned manifest tables under `OUTDIR/logs/`:

1. `OUTDIR/logs/run_manifest.tsv` (1 row per `RUN_ID`)
2. `OUTDIR/logs/stage_status.tsv` (1 row per stage and `RUN_ID`)

### Security and Governance Contracts

- **Central Execution Tracking**: These manifests record the execution lifecycle, environment metadata, and stage metrics.
- **Not Stage Outputs**: They are not products of any analytical step.
- **Not Checkpoints**: They do not participate in checkpoint dependency graphs or compatibility decisions.
- **Immune to Invalidation**: They cannot be targets of `--force-stage` or `--restart-from`.
- **Protected Against Deletion**: `clean_stage_outputs` and selective clean routines are strictly barred from removing `run_manifest.tsv`, `stage_status.tsv`, or `run_status.tsv`.
- **Atomic Publishing**: Updates use atomic temporary writes (`.tmp_tsv_*`) and `os.replace` to prevent corrupted reads during concurrent inspections or abrupt interrupts.

---

### 1. `run_manifest.tsv`

Maintains execution-level identity, configurations, input fingerprints, allocated resources, final status, and references to all other manifests. Consecutive runs in the same `OUTDIR` append distinct rows indexed by their unique `RUN_ID`.

#### Exact TSV Header (43 Columns)
```text
schema_version	run_id	pipeline_version	profile	execution_mode	dry_run	start_time_utc	end_time_utc	wall_time_seconds	final_status	exit_code	outdir	command_line	hostname	cpu_requested	threads_effective	memory_limit_bytes	active_sample_count	active_reads_source	sample_manifest_path	sample_manifest_fingerprint	assembly_source	assembly_path	assembly_fingerprint	bins_source_requested	bins_source_resolved	bins_fingerprint	min_completeness	max_contamination	tmpdir_source	tmpdir_base	keep_temporary	resume_plan_path	stage_status_path	software_inventory_path	database_inventory_path	error_history_path	last_error_path	taxonomy_summary_path	mag_summary_path	run_overview_path	warning_count	error_count
```

#### Field Contracts & Permitted Values
- **`schema_version`**: Initial version `1`.
- **`run_id`**: Canonical `YYYYMMDDTHHMMSSZ_<PID>_<RAND>` execution identifier.
- **`execution_mode`**: `apptainer` or `mamba`.
- **`dry_run`**: `true` or `false`.
- **`final_status`**: `running`, `success`, `failed`, `interrupted`, `terminated`, `dry-run-success`, `dry-run-failed`.
- **`wall_time_seconds`**: Monotonic total execution duration formatted to 3 decimal places (or `NA` while running).
- **`command_line`**: Invocation command sanitized against tokens, passwords, secrets, credentials, and API keys.
- **`cpu_requested`**: Externally allocated CPU count from `SLURM_CPUS_PER_TASK` or `PBS_NP` (or `NA` if undetermined). Total physical host CPU is never substituted.
- **`memory_limit_bytes`**: Memory allocation limit from `SLURM_MEM_PER_NODE` or cgroup quotas (or `NA` if undetermined). Total host RAM is never substituted.
- **`warning_count` / `error_count`**: Derived strictly from structured records (`errors.tsv` row counts, validation checks), never by counting arbitrary regex matches.

---

### 2. `stage_status.tsv`

Canonical stage-level execution manifest. Records applicability, planned actions, observed checkpoint decisions, wall-clock duration (via monotonic clock), CPU and memory metrics (via GNU `/usr/bin/time -v`), exit codes, and output fingerprints.

#### Exact TSV Header (32 Columns)
```text
schema_version	run_id	stage_id	stage_name	applicability	planned_action	checkpoint_action	final_status	start_time_utc	end_time_utc	wall_time_seconds	user_cpu_seconds	system_cpu_seconds	cpu_utilization_percent	max_rss_kib	io_read_bytes	io_write_bytes	exit_code	checkpoint_path	checkpoint_status	checkpoint_reason	input_state	validation_status	primary_log	primary_output	output_fingerprint	runtime	tool_version	runtime_fingerprint	database_fingerprint	error_id	message
```

#### Stage Lifecycle & Metrics Separation Matrix

The pipeline strictly isolates planned decisions from observed runtime actions. Unexecuted stages never spoof zero-duration or zero-memory metrics:

| Field | Executed Stage (`run`, `force`, `restart`) | Reused Checkpoint (`reuse`) | Disabled Stage | Not-Applicable Stage | Unreached (After Upstream Failure) |
|---|---|---|---|---|---|
| **`applicability`** | `applicable` | `applicable` | `disabled` | `not-applicable` | `applicable` |
| **`planned_action`** | `run`, `force`, `restart` | `reuse` | `disabled` | `not-applicable` | `run`, `force`, `restart` |
| **`checkpoint_action`** | `executed`, `forced`, `restarted` | `reused` | `skipped-disabled` | `skipped-not-applicable` | `not-reached` |
| **`final_status`** | `success` / `failed` | `reused` | `disabled` | `not-applicable` | `not-reached` |
| **`start_time_utc`** | ISO-8601 UTC | `NA` | `NA` | `NA` | `NA` |
| **`end_time_utc`** | ISO-8601 UTC | `NA` | `NA` | `NA` | `NA` |
| **`wall_time_seconds`** | Measured monotonic seconds | `NA` | `NA` | `NA` | `NA` |
| **`user_cpu_seconds`** | Measured via GNU time | `NA` | `NA` | `NA` | `NA` |
| **`system_cpu_seconds`**| Measured via GNU time | `NA` | `NA` | `NA` | `NA` |
| **`max_rss_kib`** | Peak memory from GNU time | `NA` | `NA` | `NA` | `NA` |
| **`cpu_utilization_percent`** | Calculated % from GNU time | `NA` | `NA` | `NA` | `NA` |
| **`io_read_bytes`** | `NA` (block count not bytes) | `NA` | `NA` | `NA` | `NA` |
| **`io_write_bytes`** | `NA` (block count not bytes) | `NA` | `NA` | `NA` | `NA` |
| **`exit_code`** | `0` or command error code | `0` | `NA` | `NA` | `NA` |

---

### 3. Relationship with Other Pipeline Manifests

```
                      ┌────────────────────────────┐
                      │    resume_plan.tsv         │ (Pre-execution frozen plan)
                      └─────────────┬──────────────┘
                                    │ initializes
                                    ▼
                      ┌────────────────────────────┐
                      │    stage_status.tsv        │ (Canonical runtime stage state)
                      └─────────────┬──────────────┘
                                    │ generates
                                    ▼
                      ┌────────────────────────────┐
                      │    run_status.tsv          │ (Compatibility view)
                      └────────────────────────────┘
```

- **`resume_plan.tsv` (`OUTDIR/resume_plan.tsv`)**: Frozen pre-execution plan recording planned actions, graph parents, dependencies, and reasons. Remains immutable throughout execution.
- **`stage_status.tsv` (`OUTDIR/logs/stage_status.tsv`)**: The single canonical source of truth for observed stage state, durations, and resource metrics.
- **`run_status.tsv` (`OUTDIR/run_status.tsv`)**: Maintained as an automatic, idempotent compatibility projection generated directly from `stage_status.tsv`.
- **`run_overview.tsv` (`OUTDIR/12_summary/run_overview.tsv`)**: Summary table that references and consumes `run_manifest.tsv` and `stage_status.tsv` without independently recalculating execution parameters or stage metrics.

---

## Structured Disk Space Assessment

To prevent out-of-disk failures during intensive metagenomic operations, provide operational visibility, and maintain auditability without risking analytical reproducibility, the pipeline implements a structured disk space assessment architecture.

### Governance and Architectural Contracts

- **Core Operational Telemetry**: Disk evaluation data is saved to `OUTDIR/logs/disk_space.current.tsv` (incremental live ledger) and published to `OUTDIR/logs/disk_space.tsv` (canonical view for the active `RUN_ID`).
- **Not Stage Outputs**: Disk assessment files are not products of any analytical stage.
- **Not Checkpoints**: Disk assessment records do not participate in checkpoint dependency graphs, checkpoint validation, or cache compatibility.
- **Immune to Invalidation**: They cannot be targeted by `--force-stage` or `--restart-from`.
- **Protected Against Deletion**: `clean_stage_outputs` and selective cleaning routines never delete `disk_space.tsv` or `disk_space.current.tsv`.
- **Single RUN_ID Binding**: Every row in the public report strictly belongs to the active `RUN_ID`.
- **Atomic Operations**: All writes and ledger promotions are executed atomically via the dedicated Python helper `scripts/write_disk_space_report.py` using `os.replace`.

### Schema and Column Contract (22 Columns)

`disk_space.tsv` and `disk_space.current.tsv` share an identical, strict 22-column TSV schema:

```text
run_id	measurement_sequence	check_id	timestamp_utc	stage_id	storage_role	purpose	path	filesystem_id	measurement_type	estimate_confidence	input_bytes_read	estimated_required_bytes	filesystem_available_bytes	filesystem_used_bytes	filesystem_total_bytes	required_free_inodes	available_free_inodes	safety_factor	shared_capacity_group	status	message
```

| Column | Type / Format | Allowed Values / Description |
|---|---|---|
| `run_id` | String | Active run identifier (`YYYYMMDDTHHMMSSZ_<PID>_<RAND>`). All rows in public report share this ID. |
| `measurement_sequence` | Integer | Strictly increasing positive integer starting at `1` within each `RUN_ID`. |
| `check_id` | String | Stable check identifier formatted `<stage_id>.<storage_role>.<purpose>` (e.g., `07_reassembly.tmpdir.read-concatenation`). |
| `timestamp_utc` | String (ISO-8601) | Timestamp with fractional seconds (`YYYY-MM-DDTHH:MM:SS.sssZ`). |
| `stage_id` | String | Evaluated pipeline stage (e.g., `01_fastp`, `02_megahit`, `07_reassembly`) or `pipeline`. |
| `storage_role` | String | `outdir`, `tmpdir`, or `other`. |
| `purpose` | String | Standardized purpose slug (e.g., `pipeline-outputs`, `read-concatenation`, `assembly`, `mapping-bam`). |
| `path` | String (Absolute Path) | Canonical absolute filesystem path evaluated. If not yet created, nearest existing ancestor is resolved. |
| `filesystem_id` | String | Stable identifier formatted `<device_id>|<mount_point>` (e.g., `2049|/data`). `unknown` if undetermined. |
| `measurement_type` | String | `preflight-estimate`, `stage-precheck`, `post-stage-observation`, `final-observation`. |
| `estimate_confidence` | String | `hard-minimum`, `conservative`, `informational`, `unknown`, `not-applicable`. |
| `input_bytes_read` | Integer or `NA` | Aggregate size of input files read by the stage. Does not represent new space required. |
| `estimated_required_bytes` | Integer or `NA` | Incremental new disk space required on the target filesystem. |
| `filesystem_available_bytes` | Integer or `NA` | Free space reported by the filesystem at time of check. |
| `filesystem_used_bytes` | Integer or `NA` | Host/cluster-wide total used space on the filesystem (not attributable solely to pipeline). |
| `filesystem_total_bytes` | Integer or `NA` | Total capacity of the target filesystem. |
| `required_free_inodes` | Integer or `NA` | Minimum free inodes required for the operation (e.g., `16` for reassembly concat, or `NA`). |
| `available_free_inodes` | Integer or `NA` | Free inodes reported by filesystem (`NA` if unsupported or unavailable). |
| `safety_factor` | Decimal or `NA` | Multiplication factor applied to base requirement (e.g., `1.10`, `1.50`, `2.50`, or `NA`). |
| `shared_capacity_group` | String | Identifier for checks competing for the same filesystem capacity during concurrent operations (`none`, `07_reassembly`, `pipeline_storage`). |
| `status` | String | Assessment result: `sufficient`, `warning`, `insufficient`, `unknown`, `not-applicable`. |
| `message` | String | Sanitized diagnostic details formatted as semicolon-separated `key=value` tokens. Tabs, CR, and LF are strictly stripped. |

### Filesystem Identification & Shared Capacity Detection

To accurately evaluate physical disk limits, the pipeline inspects both device IDs and mount points:

1. **Device ID**: Extracted via `stat -c %d <path>`.
2. **Mount Point**: Extracted via POSIX `df -P <path>`.
3. **Filesystem Identity**: Synthesized as `<device_id>|<mount_point>`.

#### Shared Capacity Classification Rules

When assessing coexisting storage demands across `OUTDIR` and `TMPDIR`:

| Condition | Device ID Match | Mount Point Match | Classification | Shared Capacity Behavior |
|---|---|---|---|---|
| Both attributes match | Match | Match | `shared=true` | Demands coexist on the same storage pool; competing demands are checked against shared capacity. |
| Both attributes differ | Different | Different | `shared=false` | Isolated filesystems; capacity evaluated independently per storage role. |
| Discrepancy detected | Match/Different | Different/Match | `shared=unknown` | Ambiguity (e.g., bind-mounts, network mounts); pipeline conservatively logs warning and isolates checks. |

#### Resolution of Uncreated Target Paths

If a stage directory does not yet exist during pre-flight or pre-checks:
- The pipeline ascends path ancestors using `find_existing_parent` until an existing ancestor directory is resolved.
- Disk capacity is queried on this ancestor, and the record includes `filesystem_source=existing-parent` in `message`.
- Once the stage creates the actual directory, post-stage observations re-measure the true path with `filesystem_source=real`.

---

### Estimation Models by Stage

The pipeline maintains a strict distinction between **Input Size** (`input_bytes_read`) and **Incremental Required Space** (`estimated_required_bytes`). Input files are already present on disk; only new outputs and temporary workspace files require additional capacity.

| Stage | Storage Role | Purpose | Model / Formula | Factor | Confidence |
|---|---|---|---|---|---|
| `pipeline` | `outdir` | `pipeline-outputs` | Baseline initial verification of output directory | `NA` | `informational` |
| `pipeline` | `tmpdir` | `workspace` | Baseline initial verification of temporary base directory | `NA` | `informational` |
| `01_fastp` | `outdir` | `cleaned-reads` | `total_raw_reads_bytes * FASTP_OUTPUT_FACTOR` | `1.10` | `informational` |
| `02_megahit` | `outdir` | `assembly` | `active_reads_bytes * MEGAHIT_WORK_FACTOR` | `2.50` | `informational` |
| `03_kraken2` | `outdir` | `taxonomy-output` | `active_reads_bytes * KRAKEN_OUTPUT_FACTOR` | `1.00` | `informational` |
| `04_mapping` | `outdir` | `mapping-bam` | `active_reads_bytes * MAPPING_OUTPUT_FACTOR` | `1.50` | `informational` |
| `05a_vamb` | `outdir` | `binning` | `contig_depth_tsv_bytes + contigs_bytes` | `1.00` | `informational` |
| `05b_metabinner` | `outdir` | `binning` | `contig_depth_tsv_bytes + contigs_bytes` | `1.00` | `informational` |
| `05c_comebin` | `outdir` | `binning` | `contig_depth_tsv_bytes + contigs_bytes` | `1.00` | `informational` |
| `06_refinement` | `outdir` | `refinement` | `input_bins_bytes + contigs_bytes` | `1.00` | `informational` |
| `07_reassembly` | `tmpdir` | `read-concatenation` | `(sum(R1) + sum(R2)) * REASSEMBLY_CONCAT_SPACE_FACTOR` | `1.10` | **`hard-minimum`** (Blocking) |
| `07_reassembly` | `outdir` | `reassembly-output` | `input_bins_bytes * 1.50` | `1.50` | `informational` |
| `08_checkm2` | `outdir` | `quality-assessment` | `input_bins_bytes` | `1.00` | `informational` |
| `10_gtdbtk` | `outdir` | `classification-output`| `mag_bins_bytes` | `1.00` | `informational` |
| `11_abundance` | `outdir` | `coverage-output` | `bam_files_bytes` | `1.00` | `informational` |
| `12a_taxonomy_summary` | `outdir` | `summary-output` | Negligible / structured TSV reports | `NA` | `not-applicable` |
| `12b_mag_summary` | `outdir` | `summary-output` | Negligible / structured TSV reports | `NA` | `not-applicable` |
| `12c_run_overview` | `outdir` | `summary-output` | Negligible / structured TSV reports | `NA` | `not-applicable` |

> [!NOTE]
> Reassembly read concatenation (`07_reassembly.tmpdir.read-concatenation`) uses a single canonical calculation: `(sum(R1) + sum(R2)) * REASSEMBLY_CONCAT_SPACE_FACTOR` (`1.10`). It is verified identically in pre-flight, dry-run, and stage pre-checks.

---

### Confidence Levels and Strict Blocking Policy

To prevent false alarms from aborting valid analyses while guaranteeing protection against deterministic failures, the pipeline enforces an explicit blocking hierarchy:

| Confidence Level | Definition | Failure Behavior (`available < required`) | Headroom Warning Behavior (`available < required * 1.25`) | Can Halt Execution? |
|---|---|---|---|---|
| **`hard-minimum`** | Mathematically calculable and defensively required lower bound (e.g., concatenated FASTQ bytes + 16 inodes). | `status=insufficient`. Emits error diagnostic and **halts execution immediately**. | `status=warning`. Emits diagnostic warning; continues execution. | **YES** |
| **`conservative`** | Empirically grounded upper bound for complex stages. | `status=warning` (or `status=insufficient` only if explicitly validated as blocking). | `status=warning`. Emits diagnostic warning; continues execution. | Only if explicitly validated |
| **`informational`** | Best-effort projection based on typical input ratios. | `status=warning`. Logs warning; **never halts execution**. | `status=warning`. Logs warning; **never halts execution**. | **NO** |
| **`unknown`** | Storage requirement cannot be reliably modeled. | `status=unknown`. Logs telemetry; **never halts execution**. | N/A | **NO** |
| **`not-applicable`** | Negligible space requirement (e.g., TSV summaries). | `status=not-applicable`. Recorded for complete audit trail. | N/A | **NO** |

#### Headroom Safety Warning

Whenever available disk space is sufficient to cover `estimated_required_bytes` but falls below the recommended headroom threshold (`DISK_WARNING_HEADROOM_FACTOR="1.25"`), the pipeline marks the check with `status=warning` and annotates `message` with `headroom_warning=available_below_headroom`. This provides early operational visibility without interrupting execution.

---

### Measurement Lifecycle & Points of Observation

The pipeline collects structured disk telemetry at four distinct lifecycle points:

```
[ Pre-flight Check ] ───────────► preflight-estimate   (OUTDIR & TMPDIR baselines, hard-minimums)
        │
        ▼ (Stage Execution Loop)
[ Immediate Pre-check ] ────────► stage-precheck       (Re-measured immediately before stage starts)
        │
        ▼ [ Stage Runs ]
[ Post-Stage Observation ] ─────► post-stage-observation (Actual output directory size, delta, post-stage fs capacity)
        │
        ▼ (Pipeline Completion)
[ Pipeline Finalization ] ──────► final-observation    (Closing filesystem capacity and total disk warnings)
```

1. **Pre-flight Estimation (`preflight-estimate`)**:
   - Assesses initial capacity and inodes for `OUTDIR` and `TMPDIR`.
   - In dry-run mode (`--dry-run`), pre-flight checks execute fully in read-only mode without creating or modifying TSV files on disk, exiting with status 1 if a `hard-minimum` is violated.
2. **Stage Pre-check (`stage-precheck`)**:
   - Re-measured immediately prior to executing any stage in `DISK_PRECHECK_STAGES` (`01_fastp`, `02_megahit`, `03_kraken2`, `04_mapping`, `05a_vamb`, `05b_metabinner`, `05c_comebin`, `06_refinement`, `07_reassembly`, `08_checkm2`, `10_gtdbtk`, `11_abundance`).
   - Ensures that available space has not been consumed by external processes or preceding stages before committing resources.
3. **Post-Stage Observation (`post-stage-observation`)**:
   - Executed immediately after a stage succeeds.
   - Measures actual stage directory size via `du -sk`, calculates delta change, and records remaining filesystem capacity.
4. **Final Observation (`final-observation`)**:
   - Executed during pipeline shutdown in `main()`.
   - Records closing filesystem state for `OUTDIR` and `TMPDIR`, and summarizes total disk warnings encountered during the run.

---

### Concrete TSV Report Example

Example snippet from `OUTDIR/logs/disk_space.tsv`:

```text
run_id	measurement_sequence	check_id	timestamp_utc	stage_id	storage_role	purpose	path	filesystem_id	measurement_type	estimate_confidence	input_bytes_read	estimated_required_bytes	filesystem_available_bytes	filesystem_used_bytes	filesystem_total_bytes	required_free_inodes	available_free_inodes	safety_factor	shared_capacity_group	status	message
20261103T180000Z_12345_a1b2	1	pipeline.outdir.outputs	2026-11-03T18:00:01.120Z	pipeline	outdir	pipeline-outputs	/data/project/metagenomics_out	2049|/data	preflight-estimate	informational	NA	NA	536870912000	4831838208000	5368709120000	NA	15420000	NA	pipeline_storage	sufficient	filesystem_source=real
20261103T180000Z_12345_a1b2	2	pipeline.tmpdir.workspace	2026-11-03T18:00:01.145Z	pipeline	tmpdir	workspace	/tmp/metagenomics_pipeline/20261103T180000Z_12345_a1b2	2050|/tmp	preflight-estimate	informational	NA	NA	214748364800	107374182400	322122547200	NA	8940000	NA	none	sufficient	filesystem_source=existing-parent
20261103T180000Z_12345_a1b2	3	01_fastp.outdir.cleaned-reads	2026-11-03T18:00:05.210Z	01_fastp	outdir	cleaned-reads	/data/project/metagenomics_out/01_qc	2049|/data	stage-precheck	informational	21474836480	23622320128	536870912000	4831838208000	5368709120000	NA	15420000	1.10	pipeline_storage	sufficient	filesystem_source=real
20261103T180000Z_12345_a1b2	4	01_fastp.outdir.cleaned-reads	2026-11-03T18:15:30.850Z	01_fastp	outdir	cleaned-reads	/data/project/metagenomics_out/01_qc	2049|/data	post-stage-observation	not-applicable	NA	NA	516469850112	4852239269888	5368709120000	NA	15419850	NA	pipeline_storage	sufficient	observed_bytes=20401094656;delta_bytes=20401094656
20261103T180000Z_12345_a1b2	5	07_reassembly.tmpdir.read-concatenation	2026-11-03T19:30:00.100Z	07_reassembly	tmpdir	read-concatenation	/tmp/metagenomics_pipeline/20261103T180000Z_12345_a1b2/reassembly	2050|/tmp	stage-precheck	hard-minimum	20401094656	22441204122	214748364800	107374182400	322122547200	16	8939980	1.10	none	sufficient	filesystem_source=real
20261103T180000Z_12345_a1b2	6	pipeline.outdir.filesystem-observation	2026-11-03T20:45:00.000Z	pipeline	outdir	filesystem-observation	/data/project/metagenomics_out	2049|/data	final-observation	not-applicable	NA	NA	495123456000	4873585664000	5368709120000	NA	15415000	NA	pipeline_storage	sufficient	total_disk_warnings=0
```

---

### Known Operational Limitations

1. **Absence of Kernel Space Reservations**: Standard POSIX filesystems do not support non-allocating capacity reservations across unprivileged processes. If external cluster jobs write aggressively to the same filesystem, available space may decrease during stage execution.
2. **Third-Party Internal Scratch**: Complex wrapped tools (e.g., SPAdes inside MetaWRAP reassembly) allocate unmodeled temporary scratch memory and disk buffers. Only pipeline-managed intermediate artifacts (such as concatenated FASTQ reads) are modeled as `hard-minimum`.
3. **Cluster/Remote Inode Reporting**: Remote distributed filesystems (Lustre, GPFS, Ceph, NFS) often do not track or report free inodes (`df -Pi` returns `-` or `0`). In such environments, the pipeline safely converts missing inode counts to `NA` rather than failing.

---

## Checkpoints and reproducibility

After successful completion, each stage writes a marker under `.checkpoints/`.
Read-consuming stages record the active read source and absolute directory,
suffixes, sample IDs, and each read's absolute path, size, and modification
time. This reproducible fingerprint avoids hashing large FASTQ files on every
run.

Binner checkpoints (`05a_vamb`, `05b_metabinner`, `05c_comebin`) are independent
and are consulted only for selected methods. Refinement (`06_refinement`)
depends on the selected input collections, while CheckM2 (`08_checkm2`) depends
on the effective bins collection. Changing the selected binners does not by
itself invalidate an unchanged binner's checkpoint, but changing refinement
inputs or the effective bin collection invalidates the appropriate downstream
MAG checkpoints. Unselected binner checkpoints and outputs are left untouched
and ignored. `--binners` configures the pipeline; it is not a comparison or
benchmark facility.

The MAG-filtering checkpoint records both thresholds, inclusive comparison
operators, the CheckM2 report fingerprint, input-bin fingerprint, retained-MAG
fingerprint, and filter-manifest fingerprint. Changing either threshold
repeats MAG filtering and its effective consumers (GTDB-Tk, CoverM, and/or
summary) while reusing a valid CheckM2 checkpoint and preserving upstream
stages. In taxonomy-only runs the threshold values are validated and reported
as unused; they do not activate MAG filtering or affect Kraken2/Bracken.

The Vamb checkpoint records its effective version and image URI/fingerprint,
assembly and generated abundance-table fingerprints, ordered abundance header
and sample names, binsplitting state/separator, `VAMB_MINFASTA` meaning and
value, other effective Vamb parameters, and the normalized final-bin path.
Authoritative checkpoint compatibility is governed by the functional contig
threshold `vamb_internal_min_contig_len`; operational details such as
`vamb_default_threads` are recorded as diagnostics and do not invalidate
valid checkpoints.
Changing any functional Vamb input or option rebuilds Vamb and only its effective
descendants (for example refinement and CheckM2 when they consume Vamb bins);
it does not invalidate Kraken2, MEGAHIT, mapping, or independent binners.
Failed or forced Vamb runs clean only Vamb-controlled outputs under `OUTDIR`.
Abundance inputs such as depth tables and assemblies are retained, partial
Vamb bins are not checkpointed, and downstream stages cannot consume them.

Kraken2 and MEGAHIT have independent checkpoints and dependencies: Kraken2
depends on the active reads, Kraken2/Bracken database, parameters, and image,
not on MEGAHIT or an assembly. MEGAHIT depends on the active reads and assembly
parameters, not on Kraken2. Invalidating Kraken2 does not invalidate the
assembly branch, and vice versa. A reads-source change invalidates every
enabled consumer of reads. Disabled stages do not inspect, write, or remove
their checkpoint.

When using `--assembly-in` with MEGAHIT disabled, assembly-dependent stage
manifests record the normalized FASTA path, file size, and modification time.
Changing that fingerprint invalidates the dependent assembly branch, never
Kraken2/Bracken. The disabled MEGAHIT stage does not inspect or write the
`02_megahit` checkpoint.

### Resume, force, and restart

The default is `--resume`: compatible checkpoints and valid products are reused;
missing or incompatible checkpoints, changed inputs, or invalid products cause
the stage to run again. Resume controls are mutually exclusive:

| Option | Effect |
|---|---|
| `--resume` | Explicitly select the default selective reuse behavior |
| `--force` | Force every active stage; each stage cleans its own outputs immediately before running |
| `--force-stage STAGE` | Repeatable; force each requested root and run only its effective descendants |
| `--restart-from STAGE` | Destructively clear the root and all effective descendants before running the chain |

Public stage names are `fastp`, `kraken2`, `megahit`, `mapping`, `vamb`,
`metabinner`, `comebin`, `refinement`, `reassembly`, `checkm2`,
`mag-filtering`, `gtdbtk`, `coverm`, and `summary`. A force-stage root is
cleaned just before execution; descendants clean themselves immediately before
their own execution. `--restart-from` is deliberately different: it
pre-invalidates checkpoints, manifests, and controlled outputs throughout the
descendant chain. Neither operation modifies independent branches.

Examples:

```bash
# Reuse everything still valid (the default)
bash run_metagenomics_pipeline.sh --profile full --reads-dir /data/reads

# Recompute Kraken2 and the stages that consume its outputs; MEGAHIT is independent
bash run_metagenomics_pipeline.sh --profile full --reads-dir /data/reads \
  --force-stage kraken2

# Force multiple roots in one graph traversal
bash run_metagenomics_pipeline.sh --profile full --reads-dir /data/reads \
  --force-stage kraken2 --force-stage checkm2

# Restart vamb and its effective consumers only, using external coverage (`04_mapping` becomes not-applicable without requiring `--no-mapping`)
bash run_metagenomics_pipeline.sh --profile assembly \
  --jgi-depth-file /data/coverage/depth.txt --binners vamb \
  --restart-from vamb
```

`resume_plan.tsv` records the frozen plan; `run_status.tsv` separately records
the real outcome (`completed`, `reused`, `failed`, `interrupted`, `dry-run`,
`not-reached`, `disabled`, or `not-applicable`). External reads, assemblies,
BAMs/indexes, depth tables, and databases use absolute-path/size/mtime
fingerprints rather than full FASTQ hashes. If an external input changes after
the plan is frozen, the run aborts instead of silently changing its plan.

Cleanup is restricted to stage-owned paths inside `OUTDIR`; a path resolving
outside it is rejected. External inputs, databases, containers, and `OUTDIR`
itself are never removed. Dry-run validates and prints the plan and prospective
cleanup paths without writing result, checkpoint, plan, or status files.

The controlled output roots are:

| Stage | Controlled outputs cleaned on rerun |
|---|---|
| fastp | `01_qc/` |
| kraken2 | `03_kraken2/` |
| megahit | `02_assembly/` |
| mapping | `04_mapping/`, `05_binning/depth_matrix.txt` |
| Vamb / MetaBinner / COMEBin | The selected method's `05_binning/<method>/` |
| refinement | `06_refinement/` |
| reassembly | `07_reassembly/` |
| CheckM2 | `08_checkm2/` |
| MAG filtering | `09_mags/` |
| GTDB-Tk | `10_gtdbtk/` |
| CoverM | `11_abundance/` |
| taxonomy-summary | `12_summary/taxonomy_summary.tsv`, `12_summary/taxonomy_summary.meta.json` |
| mag-summary | `12_summary/mag_summary.tsv`, `12_summary/mag_summary.meta.json` |
| run-overview | `12_summary/run_overview.tsv`, `12_summary/run_overview.meta.json` |

### Runtime and database identity inventories

Each planned run builds a coordinated inventory generation under
`logs/inventory/current/`. The public paths remain
`logs/software_versions.tsv` and `logs/database_versions.tsv`; they are
relative symbolic links to the current generation. A generation is validated
before publication, and the previous generation is retained until both new
TSVs and public links are checked. Inventory files are logs/traceability data,
not analytical outputs, checkpoints, or inputs to compatibility decisions.
The stage `.config` manifest remains the primary compatibility record.

The software inventory has this exact header and column order:

```text
stage_id	tool	role	version	version_source	execution_mode	runtime_name	runtime_uri	runtime_path	runtime_size_bytes	runtime_mtime_ns	runtime_fingerprint_method	runtime_fingerprint	command_used	status
```

The database inventory has this exact header and column order:

```text
stage_id	database	role	path	release_or_version	version_source	size_bytes	mtime_ns	fingerprint_method	fingerprint	status
```

Example rows (illustrative values):

```text
stage_id	tool	role	version	version_source	execution_mode	runtime_name	runtime_uri	runtime_path	runtime_size_bytes	runtime_mtime_ns	runtime_fingerprint_method	runtime_fingerprint	command_used	status
03_kraken2	kraken2	current-runtime	2.1.3	runtime-command	apptainer	kraken2	docker://staphb/kraken2:2.1.3	/opt/containers/kraken2.sif	123456789	1793415102948000000	sha256-file	0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef	kraken2 --version	available
```

```text
stage_id	database	role	path	release_or_version	version_source	size_bytes	mtime_ns	fingerprint_method	fingerprint	status
08_checkm2	checkm2	current-runtime	/databases/checkm2/uniref100.KO.1.dmnd	unknown	unknown	987654321	1793415102948000000	sha256-file	abcdef0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef	available
```

Software rows are emitted for selected active stages only. A `producer` row is
read from the historical checkpoint manifest; a `current-runtime` row records
the identity resolved for this invocation. A reused stage can therefore have
both rows. Database rows use the same role distinction. Valid role values are
`producer` and `current-runtime`; status values are `available`, `unknown`,
`unavailable`, and `reused`. `unknown` means the resource was present but some
identity could not be established; it is not the same as `unavailable`, and
`unknown` never compares equal as evidence of compatibility. A producer whose
old checkpoint has no identity metadata is recorded as `unknown`/`reused` and
is eligible for the non-destructive migration policy.

Version sources are `runtime-command`, `checkpoint-manifest`, `image-label`,
`commit`, or `unknown`. A current version query failure is not treated as an
absent tool. A tool/runtime that is missing for a stage that must execute is a
preflight error; reuse can proceed without the current runtime when the
checkpoint products remain valid. New checkpoints record the effective
runtime version, execution mode, runtime name/URI/path/size/mtime/fingerprint,
and database release/path/fingerprint fields where the stage consumes a
database. They do not record database fields in unrelated stages, nor
Apptainer-only values as if they applied to Mamba.

#### Current software queries

The executable is queried in the selected runtime. The command column contains
only the version query, not the analytical command.

| Tool | Query |
|---|---|
| fastp | `fastp --version` |
| MEGAHIT | `megahit --version` |
| Kraken2 | `kraken2 --version` |
| Bracken | `bracken -v` |
| Bowtie2 | `bowtie2 --version` |
| SAMtools | `samtools --version` |
| Vamb | `vamb --version` |
| MetaBinner | `metabinner --version`, then package metadata when available |
| COMEBin | `run_comebin.sh -V`, then package metadata when available |
| MetaWRAP | `metawrap --version` |
| CheckM2 | `checkm2 --version` |
| GTDB-Tk | `gtdbtk --version` |
| CoverM | `coverm --version` |
| Rscript summary runtime | `Rscript --version` |

When an Apptainer command does not report a version, an explicit image version
or revision label is used when present. Otherwise the version is `unknown`.
Mamba identity is calculated from the exact selected environment's
`conda-meta/*.json`: package name, version, build, and channel are sorted in
binary order and hashed as `conda-meta-v1`. Absolute paths, timestamps,
command history, credentials, and full environment exports are excluded.
`runtime_path` is the environment prefix when it can be resolved; size and
mtime are `not-applicable` for Mamba.

Apptainer images are resolved to absolute paths and identified with the
lowercase SHA-256 of the SIF (`sha256-file`). Size and nanosecond mtime are
also recorded for traceability. The SIF hash and version query are cached for
the invocation. Moving an unchanged SIF changes its recorded path but not its
functional identity. Once the plan is frozen, changes to its resolved path,
size, mtime, or filesystem object abort execution without replanning.

#### Database identities

`CHECKM2_DB` is a file and receives a full SHA-256 (`sha256-file`), size, and
nanosecond mtime. The release is taken only from trusted metadata when
available; it is otherwise `unknown`. A known file fingerprint is sufficient
to identify the database even when its release is unknown.

Kraken2/Bracken and GTDB-Tk databases are directories. They are never hashed
recursively. Their `metadata-keyfiles-v1` fingerprint is SHA-256 over sorted
`relative_path<TAB>size_bytes<TAB>mtime_ns` records with a final newline.
Only these known keyfiles are considered:

| Database | Metadata/keyfiles considered |
|---|---|
| Kraken2/Bracken | `hash.k2d`, `opts.k2d`, `taxo.k2d`, `seqid2taxid.map`, `taxonomy/nodes.dmp`, `taxonomy/names.dmp`, `taxonomy/merged.dmp`, `taxonomy/delnodes.dmp`, `database.kraken`, and top-level `*.kmer_distrib` / `*.kraken` files |
| GTDB-Tk | `VERSION`, `release.txt`, `gtdbtk.package_version`, `metadata/metadata.tsv`, `metadata/metadata.txt`, `metadata/genome_metadata.tsv`, `metadata/taxonomy.tsv`, and `taxonomy/gtdb_taxonomy.tsv` |

Missing optional keyfiles are omitted. If none of the known files is present,
the fingerprint and version remain `unknown`; the pipeline does not walk the
rest of a large database as a fallback and does not download metadata. For a
directory, `size_bytes` is the sum of only the included keyfiles and `mtime_ns`
is the maximum keyfile mtime; neither describes the total database size.
Database location is recorded for access and traceability but is not part of
functional identity.

#### Functional identity versus traceability

| Functional compatibility fields | Traceability/access fields |
|---|---|
| Runtime: execution mode, known runtime fingerprint method/hash, and known effective tool version | Runtime: logical name, configured URI, resolved path, size, mtime, and version-query command |
| Database: known fingerprint method/hash and known release/version | Database: absolute path, size, and mtime |

When a known fingerprint is available it is compared first; a known version or
release is also compared. Paths, URIs, size, and mtime do not invalidate
analytically identical resources. External-input fingerprints use explicit
states (`none`, `resolved`, `unknown`, `unavailable`, `not-applicable`) so
stages without external inputs never fail on empty hashes while input-bearing
stages require a resolved digest. Checkpoint writing requires resolved
applicable tool, runtime, and database identities plus valid external-input
state; checkpoint reuse requires compatible configuration, external-input
fingerprints, and tool/runtime/database identities (`unknown == unknown` is
never accepted as compatible).

The canonical runtime lifecycle order is: collect the preliminary execution
plan; resolve current tool, runtime, database, and external-input identities;
validate the identity plan; evaluate checkpoint compatibility and assign final
stage actions; validate and freeze the final execution plan and precondition
snapshots; enforce plan executability; and only then enter `--dry-run` or normal
execution. Software (`logs/software_versions.tsv`) and database
(`logs/database_versions.tsv`) inventories render directly from the frozen
authoritative identity registry without rerunning separate detectors. Inventory
TSVs are not read to make reuse decisions. A changed functional identity
rebuilds only its consuming stage and effective descendants in the active
dependency graph. For example, Kraken2/Bracken changes do not rebuild the MAG
branch, and CoverM changes do not invalidate GTDB-Tk.

Dry-run consumes the same frozen final plan and enforces plan executability: if
any required effective stage is `blocked`, `--dry-run` reports the blocking
stage IDs and reasons, does not print `"Pre-flight OK"` or describe blocked
stages as checkpoint cleanup/executable commands, creates no persistent files or
directories, and exits nonzero (`1`). When the plan is executable, dry-run
performs only read-only resolution and queries, constructs inventory rows in
memory, and reports the paths and entry/unknown/unavailable counts it would
publish without creating the inventory directory, TSVs, checkpoints, or
analytical outputs. The inventories are protected from stage cleanup,
`--force-stage`, `--restart-from`, and selective invalidation.

Limitations: version options and labels vary between tool/image releases, so
some tools can legitimately be recorded as `unknown`; the keyfile sets are
deliberately conservative and do not prove byte-for-byte identity of every
large database file. Mamba host tools run outside a named environment use the
active Conda prefix when available; without a prefix, their version may be
known while their environment fingerprint is `unknown`.

## Pre-flight validation

Before running the workflow, the script checks only resources needed by active
stages, including:

- selected profile, resulting stage flags, active branch, and reads source;
- existence and pairing of reads when an active stage needs them;
- presence of at least one `*_R1.fastq.gz` file;
- availability of the matching R2 file for every R1 file;
- required database paths according to enabled stages;
- the selected Apptainer/Singularity or Mamba runtime;
- required host binaries in Mamba mode;
- MetaBinner script configuration;
- assembly availability only when an active assembly consumer needs one.

## Fatal Error Capture and Fault Recovery Architecture

The pipeline implements a structured, robust, and non-recursive fatal error capture system designed to ensure post-mortem reproducibility, process safety, and clear recovery paths for large-scale metagenomic workflows.

### 1. Dual-Phase Trap Architecture

The error handling system operates in two distinct phases:

```text
┌────────────────────────────────────────────────────────┐
│ Phase 1: Early Error Traps (Bootstrap & Preflight)     │
│ - Installed immediately after shebang (set -Eeuo pipefail)│
│ - Traps ERR, INT (130), TERM (143), HUP (129)          │
│ - Independent of OUTDIR, LOGS_DIR, Python, or disk writes│
│ - Single formatted error message to stderr             │
│ - Preserves original exit code without side effects    │
└───────────────────────────┬────────────────────────────┘
                            │ Argument parsing & directory layout complete
                            ▼
┌────────────────────────────────────────────────────────┐
│ Phase 2: Full Persistent Error System                  │
│ - Installed via install_pipeline_traps                 │
│ - Replaces early traps with canonical handlers:        │
│     * pipeline_error_handler                           │
│     * pipeline_signal_handler                          │
│     * pipeline_exit_handler                            │
│ - Process-safe deduplication via atomic file markers   │
│ - Thread/process-safe locked persistence in errors.tsv │
│ - Atomic materialized view in last_error.json          │
│ - Per-run checkpoint tracking in checkpoint_state/     │
│ - Idempotent run_status.tsv updates                    │
└────────────────────────────────────────────────────────┘
```

#### Early Traps vs Full System
| Property | Early Traps | Full Persistent Traps |
|---|---|---|
| **Activation Point** | Immediately after shebang (`set -Eeuo pipefail`) | After argument parsing and `OUTDIR/logs/` initialization |
| **Handlers** | `early_error_handler`, `early_signal_handler` | `pipeline_error_handler`, `pipeline_signal_handler`, `pipeline_exit_handler` |
| **Disk Writes** | None (read-only / stderr only) | `errors.tsv`, `last_error.json`, `run_status.tsv`, `checkpoint_state/` |
| **ERROR_ID** | Not assigned | Sequential `<RUN_ID>:E0001` assigned under `flock` |
| **Exit Code** | Strictly preserved | Strictly preserved |
| **Log Snippet** | None | Bounded log tail (max 50 lines, max 8 KiB) |
| **Scope** | Command-line errors, path resolution, early preflight | All pipeline stages, tool execution, and child workflows |

#### What Bash Traps Can and Cannot Capture
- **Captured**:
  - Unhandled non-zero exit codes from commands executed in Bash functions (`ERR`).
  - Process interruptions and terminations (`SIGINT` = 130, `SIGTERM` = 143, `SIGHUP` = 129).
  - Wrapper errors in command execution, container execution, and piped commands (`run_cmd_with_tee` preserves `PIPESTATUS[0]`).
  - Unexpected script exits with non-zero exit code (`EXIT` fallback).
- **Not Captured (Explicit Limitations)**:
  - Bash syntax errors occurring during initial script parsing (e.g. mismatched quotes or syntax errors before execution starts). These must be validated prior to execution using `bash -n run_metagenomics_pipeline.sh` or `shellcheck`.
  - Errors occurring before trap installation.
  - Certain fatal bash parameter expansions occurring during shell initialization.
  - Failures inside asynchronous background tasks spawned with `&` unless explicitly waited on.
  - Subprocesses spawned without trap propagation (child processes do not inherit bash error traps unless subshells execute within parent trap scopes).

### 2. Execution Identity and Context Variables

Every pipeline execution receives a unique, collision-resistant identifier:
```text
RUN_ID = YYYYMMDDTHHMMSSZ_<PID>_<RANDOM_SHORT>
Example: 20261031T212500Z_18432_a91f
```

Along with `RUN_ID`, execution provenance is tracked via:
- `PIPELINE_VERSION`: Semantic version string.
- `PIPELINE_START_TIME_UTC`: ISO 8601 UTC execution start timestamp.
- `PIPELINE_PID`: Process identifier of the root pipeline process.
- `PIPELINE_HOSTNAME`: Execution host system name.

During execution, wrappers maintain live stage context:
- `CURRENT_STAGE`: Canonical stage identifier (e.g. `02_megahit`, `05a_vamb`, `08_checkm2`).
- `CURRENT_STAGE_NAME`: Human-readable stage display name.
- `CURRENT_STAGE_ACTION`: Planned action (`run`, `reuse`, `force`).
- `CURRENT_STAGE_LOG`: Primary log file path associated with the stage.
- `CURRENT_STAGE_RUNTIME`: Active runtime environment (`apptainer`, `mamba`, or `host`).
- `CURRENT_STAGE_COMMAND`: Sanitized command string currently executing.
- `CURRENT_COMMAND_SOURCE_FILE`: File from which the execution wrapper was invoked.
- `CURRENT_COMMAND_SOURCE_LINE`: Line number in the calling script where execution was requested.
- `LAST_VALID_CHECKPOINT`: Name of the last successfully validated checkpoint in *this execution*.
- `LAST_VALID_CHECKPOINT_PATH`: Absolute path to the validated `.done` checkpoint marker.
- `LAST_VALID_PRODUCT`: Path to the primary output product validated in the last successful stage.
- `LAST_VALID_PRODUCT_FINGERPRINT`: SHA-256 / size / mtime fingerprint of the validated product.

### 3. Persistent Error Artifacts

All persistent diagnostic records are stored in `OUTDIR/logs/`:

| Artifact Path | Format | Role & Concurrency Semantics |
|---|---|---|
| `OUTDIR/logs/errors.tsv` | TSV (22 columns) | **Primary immutable history**. Append-only across pipeline runs. Writes are serialized using exclusive kernel advisory locks (`fcntl.flock`). |
| `OUTDIR/logs/last_error.json` | JSON | **Materialized view** of the most recent fatal termination. Written atomically using temporary file creation and POSIX rename (`os.replace`). |
| `OUTDIR/logs/checkpoint_state/<RUN_ID>.tsv` | TSV | **Execution-scoped checkpoint audit**. Contains only checkpoints validated during the specific `RUN_ID`, preventing state contamination across runs. |
| `OUTDIR/logs/last_valid_checkpoint.state` | Key-Value State | Atomic pointer recording the overall latest validated checkpoint and product fingerprint. |
| `OUTDIR/logs/.error_recorded.<RUN_ID>` | Marker File | **Deduplication guard**. Tracks `pending` and `committed` states to eliminate redundant writes across subshells, wrappers, and exit traps. |

#### Protection During Cleaning and Retries
None of the error logging artifacts (`errors.tsv`, `last_error.json`, `checkpoint_state/`, `last_valid_checkpoint.state`, `.error_recorded.*`) are analytical outputs or checkpoints. They are explicitly excluded from deletion by `clean_stage_outputs`, `--force-stage`, and `--restart-from`. Rerunning a failed pipeline retains the full historical log of previous errors.

### 4. Deduplication and Concurrency Safety

Metagenomic pipelines frequently run commands across subshells, background wrappers, and complex control structures. Without coordination, an error in a subshell can trigger the subshell's `ERR` trap, return non-zero to the parent wrapper, trigger the parent's `ERR` trap, and subsequently trigger the `EXIT` trap, resulting in four identical error entries and noisy logs.

To prevent duplication:
1. **In-Memory Guards**: The flags `ERROR_HANDLER_ACTIVE`, `ERROR_ALREADY_RECORDED`, and `PIPELINE_TERMINATION_RECORDED` prevent nested error handler recursion within the same shell process.
2. **Atomic File Marker State Machine**:
   - `scripts/write_error_record.py reserve` creates `OUTDIR/logs/.error_recorded.<RUN_ID>` with state `pending` and the active PID using atomic file creation (`O_CREAT | O_EXCL`).
   - If a marker already exists with `pending` or `committed`, subsequent handlers exit immediately with status 0 without writing duplicate records.
   - **Dead PID Detection & Recovery**: If an execution crashed or was killed (`SIGKILL`) while in `pending` state, subsequent invocations check whether the recorded PID is still alive using `os.kill(pid, 0)`. If the PID is dead, the stale pending marker is automatically cleaned and reclaimed.
3. **Single Persistent Record**: Only one record is committed per logical failure.
4. **Single Stderr Message**: Exactly one `[FATAL]` message block is printed to stderr.

### 5. Sanitization, Secret Redaction, and Log Truncation

Error records sanitize all sensitive and control data before writing:
- **Secret Redaction**: Passwords, API tokens, authorization headers, and credentials matching patterns (`password=...`, `token=...`, `api_key=...`, `http://user:pass@...`) are automatically redacted to `[REDACTED]`.
- **TSV Field Sanitization**: Tabs (`\t`), newlines (`\n`), and carriage returns (`\r`) in command strings or technical messages are replaced with single spaces to protect TSV table formatting.
- **Log Snippet Limits**: The fatal error recorder extracts the tail of the failed stage's primary log:
  - Maximum lines: 50 lines.
  - Maximum size: 8 KiB (8,192 bytes).
  - Binary file detection: If a log contains null bytes (`\x00`), log extraction is replaced with `[Binary log file suppressed]`.

### 6. Primary Log Mapping and Recovery Hints

Each stage is associated with a primary log file and a canonical recovery action:

| Stage ID | Stage Display Name | Primary Log Path | Canonical Recovery Action |
|---|---|---|---|
| `01_fastp` | QC / Adapter Trimming (fastp) | `OUTDIR/logs/01_fastp.log` | Check read files, permissions, and disk space; retry with `--force-stage fastp` |
| `02_megahit` | De Novo Assembly (MEGAHIT) | `OUTDIR/logs/02_megahit.log` | Check memory limits and CPU threads; rerun with `--force-stage megahit` |
| `03_kraken2` | Taxonomic Classification (Kraken2/Bracken) | `OUTDIR/logs/03_kraken2.log` | Verify Kraken2 database integrity; retry with `--force-stage kraken2` |
| `04_mapping` | Contig Read Mapping & Coverage (Bowtie2/SAMtools) | `OUTDIR/logs/04_mapping.log` | Check alignment memory and disk space; retry with `--force-stage mapping` |
| `05a_vamb` | Metagenomic Binning (Vamb) | `OUTDIR/logs/05a_vamb.log` | Verify contig depth matrix and Vamb runtime; retry with `--force-stage vamb` |
| `05b_metabinner` | Metagenomic Binning (MetaBinner) | `OUTDIR/logs/05b_metabinner.log` | Check MetaBinner scripts directory and dependencies; retry with `--force-stage metabinner` |
| `05c_comebin` | Metagenomic Binning (COMEBin) | `OUTDIR/logs/05c_comebin.log` | Check CUDA/CPU resources and COMEBin environment; retry with `--force-stage comebin` |
| `06_refinement` | Bin Consensus Refinement (MetaWRAP) | `OUTDIR/logs/06_refinement.log` | Inspect binner outputs and MetaWRAP environment; retry with `--force-stage refinement` |
| `07_reassembly` | MAG Reassembly (MetaWRAP) | `OUTDIR/logs/07_reassembly.log` | Check reassembly memory requirements; retry with `--force-stage reassembly` |
| `08_checkm2` | MAG Quality Assessment (CheckM2) | `OUTDIR/logs/08_checkm2.log` | Verify CheckM2 DIAMOND database path; retry with `--force-stage checkm2` |
| `09_mags` | MAG Filtering & Deduplication | `OUTDIR/logs/09_mags.log` | Verify completeness/contamination thresholds; retry with `--force-stage mag-filtering` |
| `10_gtdbtk` | Taxonomic Classification of MAGs (GTDB-Tk) | `OUTDIR/logs/10_gtdbtk.log` | Verify GTDB-Tk reference database path; retry with `--force-stage gtdbtk` |
| `11_abundance` | MAG Abundance Profiling (CoverM) | `OUTDIR/logs/11_abundance.log` | Check CoverM inputs and BAM alignments; retry with `--force-stage coverm` |
| `12a_taxonomy_summary` | Taxonomy Summary Report | `OUTDIR/logs/12_summary.log` | Check Bracken outputs; retry with `--force-stage taxonomy-summary` |
| `12b_mag_summary` | MAG Summary Report | `OUTDIR/logs/12_summary.log` | Check MAG filtering and CheckM2 outputs; retry with `--force-stage mag-summary` |
| `12c_run_overview` | Run Execution Overview | `OUTDIR/logs/12_summary.log` | Check run status logs; retry with `--force-stage run-overview` |

### 7. Signal Handling and Exit Semantics

- **Signals (`INT`, `TERM`, `HUP`)**:
  - `SIGINT` (Ctrl+C) terminates with exit code **130** and records `signal_name=INT`.
  - `SIGTERM` terminates with exit code **143** and records `signal_name=TERM`.
  - `SIGHUP` terminates with exit code **129** and records `signal_name=HUP`.
- **Exit Trap (`pipeline_exit_handler`)**:
  - Acts solely as a safety fallback. If the script exits with non-zero status and an error record was not yet committed by `ERR` or signal traps, the exit handler writes a fallback termination record.
  - If the script exits normally with status 0, the exit trap performs a clean no-op.
- **Strict Exit Code Preservation**:
  - The fatal error handler captures the exact exit code of the failing tool (e.g. 1, 2, 127, 137).
  - Wrapper utilities and helper scripts never substitute the exit code with handler exit codes.

### 8. Example Artifacts

#### Example `errors.tsv`
```text
run_id	error_id	timestamp_utc	stage_id	stage_display_name	planned_action	exit_code	signal_name	trap_source_file	trap_source_line	caller_source_file	caller_source_line	active_function	sanitized_command	primary_log	runtime_seconds	last_valid_checkpoint	last_valid_product	technical_message	recovery_hint	log_tail_snippet	status_updated
20261031T212500Z_18432_a91f	20261031T212500Z_18432_a91f:E0001	2026-10-31T21:28:45Z	02_megahit	De Novo Assembly (MEGAHIT)	run	137	NONE	run_metagenomics_pipeline.sh	3820	run_metagenomics_pipeline.sh	3815	run_megahit	megahit -1 ... -2 ... -o ...	/data/out/logs/02_megahit.log	225	01_fastp	/data/out/01_qc/trimmed/sample_01_R1.fastq.gz	Command exited with status 137	Check memory limits and CPU threads; rerun with --force-stage megahit	Error: out of memory allocating 34359738368 bytes	true
```

#### Example `last_error.json`
```json
{
  "schema_version": "1.0",
  "run_id": "20261031T212500Z_18432_a91f",
  "error_id": "20261031T212500Z_18432_a91f:E0001",
  "timestamp_utc": "2026-10-31T21:28:45Z",
  "stage_id": "02_megahit",
  "stage_display_name": "De Novo Assembly (MEGAHIT)",
  "planned_action": "run",
  "exit_code": 137,
  "signal_name": "NONE",
  "trap_source_file": "run_metagenomics_pipeline.sh",
  "trap_source_line": 3820,
  "caller_source_file": "run_metagenomics_pipeline.sh",
  "caller_source_line": 3815,
  "active_function": "run_megahit",
  "sanitized_command": "megahit -1 ... -2 ... -o ...",
  "primary_log": "/data/out/logs/02_megahit.log",
  "runtime_seconds": "225",
  "last_valid_checkpoint": "01_fastp",
  "last_valid_product": "/data/out/01_qc/trimmed/sample_01_R1.fastq.gz",
  "technical_message": "Command exited with status 137",
  "recovery_hint": "Check memory limits and CPU threads; rerun with --force-stage megahit",
  "log_tail_snippet": "Error: out of memory allocating 34359738368 bytes",
  "status_updated": true
}
```

#### Example `checkpoint_state/<RUN_ID>.tsv`
```text
run_id	stage_id	checkpoint_path	validated_product	product_fingerprint	timestamp_utc
20261031T212500Z_18432_a91f	01_fastp	/data/out/.checkpoints/01_fastp.done	/data/out/01_qc/trimmed/sample_01_R1.fastq.gz	size:1428570|mtime:1730410125	2026-10-31T21:26:15Z
```

### 9. Recovering and Resuming After a Failure

When a pipeline execution terminates with an error:
1. **Inspect the materialized error view**:
   ```bash
   cat OUTDIR/logs/last_error.json
   ```
2. **Review the technical message and recovery hint**:
   The `recovery_hint` field specifies whether the stage requires resource adjustments, database path corrections, or input verification.
3. **Resume the workflow**:
   - To resume reusing all previously validated checkpoints (the default):
     ```bash
     bash run_metagenomics_pipeline.sh --profile full --reads-dir /data/reads --outdir OUTDIR
     ```
   - To rerun the failed stage specifically without invalidating unrelated branches:
     ```bash
     bash run_metagenomics_pipeline.sh --profile full --reads-dir /data/reads --outdir OUTDIR --force-stage megahit
     ```
   - To clear the failed stage and all downstream consumers:
     ```bash
     bash run_metagenomics_pipeline.sh --profile full --reads-dir /data/reads --outdir OUTDIR --restart-from megahit
     ```

---

## Temporary Workspace Management

The pipeline provides secure, isolated, and reproducible management of temporary working directories for intermediate files—specifically the concatenated paired-end read files required by the MetaWRAP bin reassembly stage (`07_reassembly`).

### Command-Line Options

| Option | Argument | Description | Default |
|---|---|---|---|
| `--tmpdir` | `DIR` | Base directory for temporary pipeline workspaces. The pipeline creates an isolated `RUN_ID` directory beneath this path. | Resolved via precedence |
| `--keep-temporary` | None | Preserves the execution's temporary workspace after success or failure for manual inspection. | Disabled |
| `--no-keep-temporary` | None | Removes the execution's temporary workspace during controlled cleanup upon completion. | Enabled (default) |

### Base Resolution Precedence

The temporary base directory (`PIPELINE_TMPDIR_BASE`) is resolved during pre-flight using strict precedence:

| Priority | Tier | Source | Value Assigned | Location Rules |
|:---:|---|---|---|---|
| **1 (Highest)** | CLI | `--tmpdir DIR` | `PIPELINE_TMPDIR_SOURCE="cli"` | Canonical absolute path. **Must NOT** reside within `OUTDIR`. |
| **2** | Environment | `TMPDIR` | `PIPELINE_TMPDIR_SOURCE="environment"` | Captured from original `TMPDIR`. **Must NOT** reside within `OUTDIR`. |
| **3 (Lowest)** | Fallback | Default | `PIPELINE_TMPDIR_SOURCE="fallback"` | Exactly `${OUTDIR}/.tmp`. Permitted **only** when fallback is activated. |

> [!IMPORTANT]
> The path `${OUTDIR}/.tmp` is permitted **strictly and exclusively** when `PIPELINE_TMPDIR_SOURCE=fallback`. If a user manually supplies `--tmpdir ./metagenomics_out/.tmp` or sets `TMPDIR` to that path, the pipeline explicitly rejects it.

### Location Restrictions

The pipeline canonicalizes all candidate paths (resolving symlinks and eliminating `..`) and rejects:
- The filesystem root (`/`);
- The user's home directory (`$HOME`);
- The output directory (`OUTDIR`) itself;
- Any path situated inside `OUTDIR` (unless resolved via the fallback source);
- The pipeline repository / script root directory;
- Any path whose managed base is an existing symlink.

### Per-Run Isolated Workspace Layout

Temporary directories are never shared statically across executions. The pipeline creates an exclusive, per-execution directory tree using the current `RUN_ID`:

```text
PIPELINE_TMPDIR_BASE/
└── metagenomics_pipeline/
    └── <RUN_ID>/                                # Mode 0700, exclusive (no mkdir -p)
        ├── .pipeline_tmp_owner                  # Mode 0600, atomic ownership marker
        └── reassembly/                          # Mode 0700
            ├── concatenated_R1.fastq.gz.part    # Staging write
            ├── concatenated_R2.fastq.gz.part
            ├── concatenated_R1.fastq.gz         # Final validated concatenated reads
            └── concatenated_R2.fastq.gz
```

Workspaces are created with `umask 077` and `mkdir --mode=700`. If `<RUN_ID>` already exists, the pipeline aborts immediately rather than reusing or deleting existing contents, preventing race conditions between concurrent executions.

### Ownership Marker

Upon workspace initialization, an ownership marker (`.pipeline_tmp_owner`) is written atomically (via temporary file and `mv`) with mode `0600`:

```ini
schema_version=1
run_id=20261102T153000Z_12345_6789a
pipeline_pid=12345
created_at=2026-11-02T15:30:00Z
tmpdir_source=cli
tmpdir_base=/scratch/pipeline_tmp
run_tmpdir=/scratch/pipeline_tmp/metagenomics_pipeline/20261102T153000Z_12345_6789a
```

### Temporary Read Concatenation Strategy

MetaWRAP's `reassemble_bins` module requires all paired-end reads across all samples in the cohort to be provided as a single paired FASTQ set. The pipeline produces these files inside `REASSEMBLY_TMPDIR` using:
- **Strategy**: `gzip-member-concat` (Version `1`)
- **Validation**: `gzip-integrity-and-source-manifest` (Version `1`)

#### Multi-Member Gzip Concatenation Compatibility
The `gzip-member-concat` strategy leverages standard RFC 1952 multi-member gzip streams: concatenating individual `.fastq.gz` files via binary concatenation (`cat file1.fastq.gz file2.fastq.gz > concatenated.fastq.gz`). This stream is fully compliant with POSIX `gzip -dc`, `zcat`, `pigz`, Bowtie2, MEGAHIT, and the MetaWRAP runtime without requiring costly uncompress-recompress cycles.

#### Validation Scope
Concatenation is performed strictly in active manifest order to `.part` files, verified to be non-empty, validated with `gzip -t`, and renamed into place.
> [!NOTE]
> `gzip -t` confirms archive and decompression stream integrity. It does **not** validate mate-pairing synchronization between R1 and R2 reads. Pairing guarantees derive from the active sample manifest, which enforces identical sample order and paired integrity during pre-flight.

### Storage Space and Inode Verification

Prior to concatenation, the pipeline executes a canonical hard-minimum pre-check integrated into the structured disk space assessment framework (`check_id: 07_reassembly.tmpdir.read-concatenation`):

$$\text{concatenated\_input\_bytes} = \text{read1\_total\_size\_bytes} + \text{read2\_total\_size\_bytes}$$
$$\text{required\_concat\_bytes} = \lceil \text{concatenated\_input\_bytes} \times \text{REASSEMBLY\_CONCAT\_SPACE\_FACTOR} \rceil \quad (\text{factor} = 1.10)$$

Using POSIX `df -Pk` and `df -Pi` via the helper functions `get_filesystem_capacity` and `get_available_inodes`, the check verifies:
1. **Available Bytes**: At least $1.10\times$ the combined input read size is available on the target workspace filesystem. If insufficient, execution is halted immediately prior to stage execution.
2. **Available Inodes**: At least 16 free inodes (`REQUIRED_FREE_INODES=16`) are available in the workspace (or `NA` if the filesystem does not support inode metrics).
3. **Headroom Warning**: If available space is between $1.00\times$ and $1.25\times$ (`DISK_WARNING_HEADROOM_FACTOR`), a diagnostic warning is logged without stopping execution.

See [Structured Disk Space Assessment](#structured-disk-space-assessment) for full schema details, models, and blocking policies.

> [!WARNING]
> This estimation covers pipeline-managed temporary read concatenation. It does **not** estimate or guarantee the internal scratch memory or disk requirements of MetaWRAP's internal SPAdes assembler.

### Apptainer and Mamba Runtime Integration

1. **Apptainer Container Bind**:
   - The per-run workspace `PIPELINE_RUN_TMPDIR` is bound into the container in read-write mode (`-B "${PIPELINE_RUN_TMPDIR}:${PIPELINE_RUN_TMPDIR}:rw"`).
   - The mount is strictly isolated to reassembly; the base directory is never bound pipeline-wide.
   - Container visibility and write permissions are tested before running MetaWRAP.
2. **Environment Variable Propagation**:
   - `TMPDIR`, `TMP`, and `TEMP` are passed exclusively to the reassembly process (`--env` and `APPTAINERENV_` for Apptainer; inline command prefix for Mamba).
   - `TMPDIR` is **never globally exported** across the pipeline host environment.

### Safe Ownership-Verified Cleanup

Removal of temporary workspaces is governed by `validate_run_tmpdir_for_cleanup`:
- Path is non-empty, absolute, and matches `${PIPELINE_TMPDIR_BASE}/metagenomics_pipeline/${RUN_ID}`;
- Not `/`, `$HOME`, `OUTDIR`, base, or parent directory;
- Canonical path matches resolved path;
- Neither workspace, reassembly subdirectory, nor concatenated files are symlinks;
- `.pipeline_tmp_owner` exists, is regular, and matches `RUN_ID`, `pipeline_pid`, `tmpdir_base`, and `run_tmpdir`.

#### Cleanup Contexts

| Trigger | Condition | Pipeline Action | Workspace Outcome |
|---|---|---|---|
| **Success** | `KEEP_TEMPORARY=false` | Controlled cleanup after checkpoint verified | Removed (`removed`) |
| **Success** | `KEEP_TEMPORARY=true` | Diagnostic preservation requested | Preserved (`preserved-by-flag`) |
| **Failure** | Child processes running | Safety guard: children may still access files | Preserved (`preserved-active-children`) |
| **Failure** | No child processes, valid owner | Controlled error cleanup | Removed (`removed`) |
| **Signal (INT/TERM/HUP)** | Any | Child processes cannot be guaranteed halted | Preserved (`preserved-after-signal`) |

Any diagnostic workspace preserved upon failure, signal, or via `--keep-temporary` can be safely inspected and manually deleted when no longer needed:
```bash
rm -rf /path/to/metagenomics_pipeline/<RUN_ID>
```

### Checkpoints and Stage Reusability

- The `07_reassembly.config` checkpoint records strategy name, strategy version, validation name, validation version, active manifest fingerprint, active sample IDs, source pair count, and total input read bytes.
- Temporary directory paths, file mtimes, and `--keep-temporary` flags are **not** recorded in checkpoints. Changing `--tmpdir` does not invalidate an existing valid reassembly checkpoint.
- If reassembly action is `reuse`, the stage completes immediately from existing products in `OUTDIR/07_reassembly/` without creating temporary directories or concatenating reads.
- Preserved temporary files are **never reused** as caches by subsequent runs. Every fresh run (`run`, `force`, `restart`) generates its own isolated workspace and re-concatenates active reads.

---

## Execution Plan Contract and Terminal Inspection (--plan)

MetaNexus provides a canonical terminal inspection mode, `--plan`, allowing users, workflow engines, and automated quality gates to inspect the exact set of actions MetaNexus will take before any execution occurs.

### 1. Plan Inspection vs Dry-Run

| Feature | `--plan` | `--dry-run` |
|---|---|---|
| **Primary purpose** | Inspect planned stage actions, reasons, dependencies, and blockages | Print concrete execution commands that would run |
| **Read-only contract** | Strictly enforced: no `OUTDIR` creation, no checkpoint modification, no TSV writes | Execution preview: requires `OUTDIR` path resolution |
| **Action evaluation** | Evaluates and explains decisions for all 16 pipeline stages | Filters and prints commands for runnable stages based on plan |
| **Output formats** | Formatted ASCII table or canonical JSON schema | Shell command blocks printed to stdout |
| **Gating** | `--plan` remains descriptive and may exit 0 with blocked stages; `--strict-plan` exits with code 1 if any required stage is blocked | Exits 0 with an executable plan; exits 1 if any required stage is blocked or preflight validation fails |
| **Side effects** | Pure read-only; no disk writes or container executions | Previews commands without executing analytical tools |

### 2. Canonical Stage Record

The planner produces a 29-field canonical record for each stage:

| Field | Type | Description |
|---|---|---|
| `stage_id` | string | Canonical identifier (e.g., `01_fastp`, `08_checkm2`) |
| `display_order` | integer | Topological display order (`1..16`) in the authoritative registry |
| `stage_name` | string | Display name (e.g., `fastp`, `checkm2`) |
| `enabled` | boolean | Mirror of `configured_enabled` in serialized JSON (range exclusion is represented by `range_status` and `planned_action=out-of-range`) |
| `configured_enabled`| boolean | Whether the stage is enabled by profile and CLI options |
| `required` | boolean | `true` only when enabled, applicable, in the effective workflow, and non-informational |
| `requested_action` | enum | User intent: `normal`, `force`, or `restart` |
| `applicability` | enum | Workflow eligibility: `applicable`, `not-applicable`, or `indeterminate` |
| `range_status` | enum | Range classification: `before-start`, `in-range`, or `after-stop` |
| `planned_action` | enum | Executable decision: `run`, `reuse`, `force`, `restart`, `disabled`, `not-applicable`, `out-of-range`, `blocked` |
| `checkpoint_path` | string | Path to the stage `.done` checkpoint |
| `checkpoint_status`| enum | `missing`, `valid`, `invalid`, `stale`, `legacy`, `not-applicable`, `not-inspected`, `not-checked` |
| `checkpoint_reason`| string/null | Reason checkpoint is stale, invalid, or legacy |
| `input_status` | enum | `available`, `unknown`, `unavailable`, `invalid`, `not-configured`, `not-applicable`, `indeterminate`, `not-checked` |
| `runtime_status` | enum | Availability of container image or local executable (`not-checked` out of range) |
| `database_status` | enum | Configuration and presence of reference database files (`not-checked` out of range) |
| `output_status` | enum | `available`, `missing`, `invalid`, `unknown`, `not-applicable`, `not-inspected`, `not-checked` |
| `validation_status`| enum | `valid`, `valid-with-warnings`, `invalid`, `failed`, `not-performed`, `not-applicable`, `not-inspected`, `not-checked` |
| `invalidated_by` | list | List of upstream stage IDs that invalidated this stage |
| `blocking_stage` | string/null | Primary upstream stage ID causing this stage to be blocked |
| `blocked_by` | string/null | Blocking stage or prior-stage dependency ID (`none` when unblocked) |
| `reason_code` | string | Primary decision reason code determining `planned_action` |
| `reason_detail` | string/null | Human-readable explanation of the primary reason |
| `diagnostic_codes` | list | Ordered, unique secondary observations (e.g., `forced-by-user`, `restart-boundary`) |
| `direct_dependencies`| list | Effective direct upstream stage IDs after substitution and binner selection |
| `dependencies` | list | Direct upstream dependencies in the static graph |
| `downstream` | list | Direct downstream dependencies in the static graph |
| `primary_output` | string | Canonical primary analytical output directory or file |
| `primary_log` | string | Canonical log path for the stage |

### 3. Action Determination and Precedence

The canonical decision engine resolves actions in strict precedence order:

1. **Out of Range**: If `range_status` is `before-start` or `after-stop`, `planned_action=out-of-range`, `reason_code=before-start-stage` or `after-stop-stage`, `required=false`, and `input_status`/`runtime_status`/`database_status`/`checkpoint_status`/`output_status`/`validation_status` remain `not-checked`.
2. **Disabled**: If `configured_enabled=false`, `planned_action=disabled`, `reason_code=stage-disabled`, `required=false`. Precedes all resource checks.
3. **Not Applicable**: If `applicability=not-applicable`, `planned_action=not-applicable`, `reason_code=stage-not-applicable`, `required=false`. Precedes all resource checks.
4. **Indeterminate Applicability**: If `applicability=indeterminate`, `planned_action=blocked`, `reason_code=applicability-indeterminate`.
5. **Functional Dependency & Before-Start Prior-Product Blockage**:
   - Upstream in-range dependency blocked or disabled: `planned_action=blocked`, `reason_code=dependency-blocked`, `blocking_stage=<id>`, `blocked_by=<id>`.
   - Upstream `before-start` dependency lacks a valid `.done`/`.config` checkpoint (`step=<stage_id>`), compatible functional/external-input manifest, or structurally valid product (and has no explicit external substitute): `planned_action=blocked`, `reason_code=missing-prior-stage-output`, `blocking_stage=<id>`, `blocked_by=<id>`.
6. **External Input / Runtime / Database Precondition Blockage**:
   - External inputs missing or unconfigured: `planned_action=blocked`, `reason_code=external-input-missing`.
   - Runtime container or executable missing: `planned_action=blocked`, `reason_code=runtime-unavailable`.
   - Reference database unconfigured or corrupt: `planned_action=blocked`, `reason_code=database-not-configured`.
   - If blocked under `--force-stage`, `diagnostic_codes` records `forced-by-user`.
   - If blocked under `--restart-from`, `diagnostic_codes` records `restart-boundary`.
7. **Forced / Restarted**:
   - Target of `--force-stage`: `planned_action=force`, `reason_code=forced-by-user`.
   - Boundary of `--restart-from`: `planned_action=restart`, `reason_code=restart-boundary`.
   - Downstream of forced stage: `planned_action=run`, `reason_code=upstream-forced`, `invalidated_by=[<target>]`.
   - Downstream of restart boundary: `planned_action=run`, `reason_code=downstream-of-restart`, `invalidated_by=[<target>]`.
   - Downstream invalidated by upstream rebuild: `planned_action=run`, `reason_code=upstream-invalidated`, `invalidated_by=[<producer>]`.
8. **Checkpoint Inspection**:
   - Missing checkpoint: `planned_action=run`, `reason_code=checkpoint-missing`.
   - Legacy checkpoint (`.done` without `.config`): `planned_action=run`, `reason_code=checkpoint-legacy`.
   - Invalid / corrupt checkpoint: `planned_action=run`, `reason_code=checkpoint-invalid`.
   - Stale checkpoint (config or input fingerprint changed): `planned_action=run`, `reason_code=configuration-changed`.
   - Valid checkpoint with failed product validation: `planned_action=run`, `reason_code=product-validation-failed`.
   - Valid checkpoint and verified products: `planned_action=reuse`, `reason_code=checkpoint-valid`.

### 4. Graph Cascade and Branch Isolation

- **Taxonomy Branch (`03_kraken2`)**: Invalidating Kraken2 cascades only to `12a_taxonomy_summary` and `12c_run_overview`. It does not invalidate assembly, mapping, binning, CheckM2, or GTDB-Tk.
- **MAG Recovery Branch (`08_checkm2`)**: Invalidating CheckM2 cascades to `09_filter_mags`, `10_gtdbtk`, `11_coverm`, `12b_mag_summary`, and `12c_run_overview`.

### 5. Executability and Exit Codes

A plan is executable (`executable: true`) if and only if **no required stage is blocked**. Blocked non-required stages (e.g., an unconfigured database for an optional stage) do not prevent execution. In normal execution, a non-executable plan (`executable: false`) stops before initializing persistent `OUTDIR` infrastructure or starting any stage, reports every blocking stage and reason, and exits with operational failure code `1`. In `--dry-run`, an executable plan returns `0` and creates no persistent output, whereas a plan with required blocked stages reports the blocking stage IDs and reasons without printing `"Pre-flight OK"` or checkpoint removal for blocked stages, creates no persistent output, and returns `1`. Descriptive `--plan` mode remains separate and may return `0` with blocked stages (`--plan --strict-plan` returns `1` when `executable: false`).

| Exit Code | Condition | Description |
|---|---|---|
| `0` | Success | Plan successfully resolved and printed. In standard `--plan`, exits 0 even if stages are blocked. |
| `1` | Strict failure | `--strict-plan` invoked and `executable: false` (one or more required stages are blocked). |
| `2` | User error | Command-line usage error (invalid options, unknown profiles or stages, mutually exclusive flags). |
| `3` | Internal error | Implementation invariant failure (static graph cycle, unknown dependency, duplicate stage ID, mutation after freeze). |

### 6. JSON Schema (`--plan-format json`)

When serialized to JSON, missing scalar fields are represented as `null`, empty list fields as `[]`, and list fields are guaranteed ordered and duplicate-free. Top-level fields include:
- `schema_version`: `"1"`
- `pipeline`: `{ "name": "MetaNexus", "version": "0.3.2", "release_status": "development", "profile": "<profile>" }`
- `plan`: Array of 29-field canonical stage records
- `summary`: Counts of stages in each planned action state (`run`, `reuse`, `force`, `restart`, `disabled`, `not_applicable`, `out_of_range`, `blocked`)
- `executable`: Boolean indicating whether all required stages can execute without blockage

### 7. Current Implementation Bounds and Limitations

- **Pure Read-Only Stage-Product & Metadata Bounds**: Before-start and checkpoint stage-product validation is strictly read-only and never invokes `samtools` or external analytical tools. Canonical Python validators in `scripts/execution_plan.py` (`validate-product`) perform complete FASTQ record and gzip stream validation (including per-record sequence/quality length equality), complete BGZF block stream validation (including CRC32, ISIZE, and canonical 28-byte EOF marker) plus binary BAM header validation (without semantic BAM alignment record decoding), bounded BAI and CSI binary index framing validation (without resolving index offsets against BAM payloads), and typed schema/range validation for Kraken output, Kraken report, Bracken, and JGI depth tables; deep database and external directory identity remains bounded to preserved `metadata-v1` sizes, mtimes, and keyfiles without hashing multi-gigabyte GTDB-Tk data directories.
- **Dynamic Binner Outputs**: Direct bin collections and refinement products are generated during stage execution; pre-run plan inspection models static dependencies and declared boundaries.
- **Plan Immutability**: After freeze in `collect_execution_plan`, any mutation of `STAGE_ACTION` triggers exit code 3.

---

## Output-Ownership Registry & Read-Only Cleanup Planning (F-09A)

MetaNexus maintains a strictly declarative, read-only canonical output-ownership registry in [`scripts/execution_plan.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/execution_plan.py) (`OUTPUT_REGISTRY_SCHEMA_VERSION = "1"`).

> **F-09A Scope Boundary**: F-09A is **strictly declarative and read-only**. It does **not** move, delete, rename, stage, atomically publish, replace, migrate outputs, execute cleanup on disk, or write persistent artifact inventories.

### 1. Purpose and Canonical Structure

- **Single Canonical Source**: All declared products live in `AUTHORITATIVE_OUTPUT_REGISTRY` inside [`scripts/execution_plan.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/execution_plan.py). `run_metagenomics_pipeline.sh` validates registry and Bash product/checkpoint parity without duplicating the registry in Bash.
- **16-Stage Coverage Plus Reserved `pipeline` Scope**: All 16 F-08 stages (`01_fastp` through `12c_run_overview`) match `STAGE_IDS` in exact topological order (`03_kraken2` uses `03_kraken2/` as its contractual `primary_output`). The synthetic `pipeline` scope is permitted exclusively in the output registry for global infrastructure (shared parent roots, global logs/status, and F-06 external bins cache); `validate_stage_registry` rejects `pipeline`, it is absent from `GRAPH_CHILDREN`/`GRAPH_PARENTS` and `affected_stages`, and `--cleanup-from pipeline` exits with code `2`.
- **Closed Schema & `path_expression` Classification**: Each product declares `stage_id`, `product_id`, `relative_path`, `path_kind`, `path_expression` (`literal`, `template`, or `glob`), `ownership`, `publication_class`, `required`, `empty_policy`, `member_policy`, `validator`, `cleanup_scope`, and `checkpoint_relevant`, plus optional hierarchy/sharing links (`parent_product_id`, `contains_products`, `shared_group`, `notes`).
- **Closed Template & Glob Contract**: Templates (`path_expression="template"`) allow only closed placeholders (`sample`, `completeness`, `contamination`, `min_contig_len`, `part`, `stage_or_sample`) per declared `ALLOWED_TEMPLATE_PLACEHOLDERS_BY_PRODUCT` and forbid glob syntax; pure read-only helper `substitute_output_template(product, values)` rejects unsafe values (empty, `.`, `..`, `/`, `\`, NUL, CR/LF, traversal components) without accessing the filesystem. Globs (`path_expression="glob"`) require `path_kind="file-set"`, a safe owned literal parent root, forbid `**`, root-level patterns, `..`, and malformed brackets, remain unexpanded in cleanup plans, and never inspect live trees.

### 2. Ownership Compatibility Matrix

F-09A enforces a closed 7-class ownership matrix (with legacy `pipeline-published` removed):

| Ownership Category | Allowed `publication_class` | Allowed `cleanup_scope` | Meaning & Cleanability |
|---|---|---|---|
| `pipeline-owned` | `final`, `auxiliary`, `metadata` | `stage-only`, `stage-and-descendants`, `shared`, `never` | Stage analytical outputs, workdirs, and manifests inside `OUTDIR` (cleanable by stage/F-08 descendant rules unless `shared` or `never`) |
| `pipeline-temporary` | `temporary` | `stage-only`, `never` | Scratch and temporary files (e.g., `.pipeline_tmp`, reassembly concatenated reads); cannot be `checkpoint_relevant` |
| `checkpoint-metadata` | `metadata` | `stage-only`, `stage-and-descendants`, `shared`, `never` | Per-stage `.checkpoints/<stage>.done` and `.checkpoints/<stage>.config` markers |
| `log-status` | `auxiliary`, `metadata` | `never` | Global pipeline telemetry (`logs/*`, `resume_plan.tsv`, `run_status.tsv`, `.metanexus-run.lock`), owned at `pipeline` scope |
| `external-cache` | `auxiliary`, `metadata` | `never` | Materialized F-06 external bin cache under `00_inputs/external_bins*` |
| `user-input` | `auxiliary` | `never` | External user inputs/manifests |
| `database-container` | `auxiliary` | `never` | Reference databases and containers |

### 3. Path Safety and Symlink Isolation

- **Component-Wise Containment**: `path_is_inside_outdir` evaluates normalized path components rather than string prefixes so `/tmp/out/stage` is inside `/tmp/out` while `/tmp/outside` and `/tmp/out-evil` are rejected.
- **Forbidden Paths & Expression Safety**: Declared registry paths reject traversal (`..`), empty/`"."`, absolute paths, `.git`, NUL bytes, and line breaks. `path_expression="literal"` forbids placeholders (`<`/`>`) and glob wildcards (`*`, `?`) while permitting safe spaces, Unicode, brackets, and leading hyphens; `path_expression="template"` forbids glob characters and validates closed per-product placeholders; `path_expression="glob"` enforces `path_kind="file-set"` with an owned literal parent directory.
- **Symlink Object Semantics**: `canonical_output_path` blocks parent-directory symlink escapes out of `OUTDIR`, whereas leaf symlinks (such as MetaBinner `assembly.fa` or normalized binner links in `final_bins`) own only the link object (`path_kind="symlink"`). External targets are never owned or emitted as cleanup candidates.
- **Conflict Prevention**: Exclusive path collisions, unlinked cross-scope containment, mixed shared/exclusive paths, cross-stage checkpoint ownership, contradictory ownership/publication/cleanup combinations, and stage ownership of global logs trigger internal validation error `3`.

### 4. Checkpoint Metadata Separation and Bounded Hybrid Parity

- Every checkpointable stage explicitly declares `.checkpoints/<stage>.done` (`checkpoint-done-marker`) and `.checkpoints/<stage>.config` (`checkpoint-config-manifest`) as `ownership="checkpoint-metadata"`.
- Required and checkpoint-relevant products must bind to a closed validator in `AUTHORITATIVE_VALIDATOR_REGISTRY` compatible with their `path_kind` (`validator="none"` is restricted to auxiliary, non-checkpoint products).
- `validate_bash_output_parity` enforces bounded static parity (joining backslash continuations, multiline quoted strings, and heredocs, stripping comments safely, resolving closed variable mappings, and never sourcing or executing the pipeline) across `step_*`, `mark_done`, `stage_primary_output`, `clean_stage_outputs`, `validate_step_products`, `checkpoint_config_manifest`, `stage_materialization_plan`, binner helpers, and AST analysis of [`scripts/generate_pipeline_summaries.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/generate_pipeline_summaries.py).
- Dynamic tool-internal directory trees and helper writes are governed strictly by the closed `F09A_DYNAMIC_OUTPUT_ALLOWLIST` (`stage_id`, `construct`, `expected_product_ids`, `reason`, `verification_method`); silent expansion fails validation and tests with exit code `3`.

### 5. Empty Policies and Unresolved Allowlist

- Every product with `publication_class="final"` must declare an explicit `empty_policy` (`nonempty-required`, `empty-valid`, `complete-empty-marker-required`, or explicitly allowlisted `unresolved`).
- Any `empty_policy="unresolved"` entry must appear in the sorted `F09A_UNRESOLVED_EMPTY_POLICIES` allowlist (currently covering the three binner `final_bins` collections, `06_refinement_refined_bins`, and `09_filter_mags_retained_fastas` as F-09D follow-ups); silent expansion fails validation and tests with exit code `3`.

### 6. Read-Only Cleanup Candidate Planning

- `plan_cleanup_candidates(stage_id, include_descendants)` traverses the authoritative F-08 dependency graph, product ownership, `cleanup_scope`, and `.done`/`.config` metadata purely in memory without inspecting or modifying the filesystem.
- Invalidating a branch preserves independent branches (for example, invalidating `05a_vamb` preserves `05b_metabinner` and `05c_comebin`; invalidating `10_gtdbtk` preserves upstream and independent branches; invalidating `06_refinement` cascades to `07_reassembly`, `08_checkm2`, `09_filter_mags`, `10_gtdbtk`, `11_coverm`, `12b_mag_summary`, and `12c_run_overview`).
- Protected scopes (`user-input`, `database-container`, `log-status`, `external-cache`) and `cleanup_scope="shared"` or `never` entries are excluded from cleanup candidates. Glob patterns (such as `09_mags/*.fa`) are returned literally without expansion, and symlink candidates name only the link path.

### 7. Inspection CLI Commands and Zero-Write Linting

All inspection commands run without `OUTDIR`, perform zero filesystem writes, produce deterministic JSON without timestamps, exit `2` on invalid CLI arguments, and exit `3` (with empty stdout) on internal registry errors:

```bash
# Inspect full schema, 16 stages, 143 products, and F09A allowlists
python3 scripts/execution_plan.py output-registry --format json

# Preview read-only cleanup candidates if 05a_vamb is invalidated with F-08 descendants
python3 scripts/execution_plan.py output-registry \
  --cleanup-from 05a_vamb \
  --include-descendants \
  --format json

# Run focused F-09A test suite and zero-write lint check (uses PYTHONDONTWRITEBYTECODE=1 + AST compile)
make test-f09a
make lint
```

---

## Isolated Staging, Recoverable Publication, & Checkpoint Ordering (F-09B)

MetaNexus implements isolated staging, membership freezing, pre-publication staged validation, recoverable per-unit publication, post-publication verification, and strict checkpoint ordering across all 16 stages, derived directly from the single canonical F-09A output registry (`AUTHORITATIVE_OUTPUT_REGISTRY` in [`scripts/execution_plan.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/execution_plan.py)) and executed through one auditable filesystem publication module ([`scripts/output_publication.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/output_publication.py)).

> **F-09B Scope Boundary**: F-09B governs isolated staging, staged validation, per-unit atomic publication, post-publication verification, read-only recovery inspection, safe same-run recovery, and checkpoint ordering. It does **not** implement F-09C executable cleanup (`--force-stage` / `--restart-from` cleanup execution) or F-09D persistent run-product inventories and empty-result markers.

### 1. Per-Unit Atomicity & Multi-Unit Boundary

Publication units use a closed four-value model derived directly from F-09A:

- **`single-file`**: one staged regular file becomes visible at one final file path through one same-filesystem `rename` (for example, `02_megahit` publishing `02_assembly/final.contigs.fa`, and individual summary/depth units).
- **`directory-root`**: one exclusive staged directory root becomes visible at one final directory root through one same-filesystem `rename` (`05a_vamb`, `05b_metabinner`, `05c_comebin`, `06_refinement`, `07_reassembly`, `08_checkm2`, `10_gtdbtk`).
- **`rooted-file-set`**: members inside the exclusive staging root are frozen in canonical lexical order, validated, and then published through one same-filesystem `rename` of the exclusive root (`01_fastp`, `03_kraken2`, `04_mapping`'s `04_mapping/` unit, `09_filter_mags`, `11_coverm`). Glob patterns (such as `09_mags/*.fa`) are never published as glob expressions.
- **`multi-unit-stage`**: stages spanning multiple destination roots (`04_mapping`, `12a_taxonomy_summary`, `12b_mag_summary`, `12c_run_overview`) publish each unit locally atomically via one rename, **do not claim global multi-root transaction atomicity** (`globally_atomic=false`, `atomicity_boundary="per-unit"`), write checkpoints only after **all** units verify, and enter `recovery-required` on partial publication.

Shared infrastructure roots (`05_binning/`, `12_summary/`, `.checkpoints/`) are **never** published exclusively for a single stage. Pipeline temporaries (`02_assembly/megahit_raw`, `05_binning/metabinner/synced_kmer_no_header.csv`, `05_binning/comebin/external_bams`, `06_refinement/work_files`, `07_reassembly/work_files`, `10_gtdbtk/tmp`) are staged under `.tmp/` and never published as final outputs.

### 2. Staging and Private Backup Layout

```text
${OUTDIR}/.staging/<run_id>/<stage_id>/<unit_id>/        # Exclusive per-run/stage/unit staging
${OUTDIR}/.staging/<run_id>/<stage_id>/.tmp/             # Staged temporaries (never published)
${OUTDIR}/.staging/<run_id>/<stage_id>/publication-state.json  # Transient publication intent
${OUTDIR}/.staging/<run_id>/<stage_id>/.backup/<unit_id> # Private backup during replacement
```

- `run_id` is strictly validated against `^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$`; traversal, control characters, path separators, unknown stages, the synthetic `pipeline` scope, external symlinks, and paths outside `OUTDIR` are rejected.
- Pre-existing non-empty staging directories are never reused, and another run's staging or backup is never adopted or deleted.

### 3. Publication Intent & Closed State Machine

Before the first rename occurs, MetaNexus atomically persists `publication-state.json` (`write temp -> fsync -> rename -> fsync parent`) recording `schema_version`, MetaNexus `0.3.2` (`development`) identity, `run_id`, `stage_id`, closed `state`, `units` (including `staged_fingerprint`, `previous_fingerprint`, `frozen_membership`, and `publication_status`), and a monotonically ordered `operation_sequence`. `publication-state.json` is transient recovery metadata, not a persistent F-09D inventory.

Closed states: `not-prepared`, `prepared`, `executing`, `staged`, `validated`, `publishing`, `published`, `verified`, `checkpoint-configured`, `checkpointed`, `failed`, `recovery-required`. Unknown states or invalid transitions fail with internal exit code `3`.

### 4. Membership Freeze, Staged Validation, & Unresolved-Empty Fail-Closed

- **Frozen Membership**: After execution into staging, every member records `(relative_path, type, size, fingerprint)` in canonical lexical order using `lstat` and `O_NOFOLLOW` (without following symlink targets). Absolute/escaping paths, unresolved templates, globs, duplicates, external symlinks, and undeclared or temporary members are rejected. Any add/remove/replace/fingerprint drift after freezing prevents publication.
- **Staged Validation**: Before any rename, F-09A contractual validators run read-only against staged paths (validators never write final paths). Failure publishes nothing, preserves previous final outputs and checkpoints untouched, and returns `failed-before-publication`.
- **Unresolved-Empty Fail-Closed**: For the five F-09D unresolved empty-policy products (`05a_vamb_final_bins`, `05b_metabinner_final_bins`, `05c_comebin_final_bins`, `06_refinement_refined_bins`, `09_filter_mags_retained_fastas`), an empty staged result fails closed with zero publication and zero checkpointing.

### 5. Same-Filesystem Requirement, Symlink Safety, & Ownership Revalidation

- **No Cross-Filesystem Copy Fallback**: Device identity (`st_dev`) of staging and final parents is verified prior to publication; cross-device mismatches or `EXDEV` fail closed without copying (`shutil.move`, copy-and-delete, and `rsync` are prohibited).
- **Symlink Isolation**: External symlinks in staging/final/backup/checkpoint parents or within staged trees, backup symlinks, symlinked staging roots, leaf final symlinks, and post-validation symlink drift are rejected without following external targets.
- **Continuous F-06 Ownership Revalidation**: The exclusive F-06 run lock (`${OUTDIR}/.metanexus-run.lock`) is revalidated before staging, before validation, before each rename, before `.config`, before `.done`, and before backup removal.

### 6. Checkpoint Ordering & Recovery States

Strict end-to-end publication and checkpoint order:

```text
validate staged -> publish all units -> fsync final parents -> verify all units
  -> atomically publish .config -> fsync .checkpoints
  -> atomically publish .done   -> fsync .checkpoints
  -> revalidate ownership -> remove private backup
```

- `.done` is always last; `.done` without `.config` and `.config` without valid published outputs are classified as `invalid-state` and prohibited from reuse.
- Read-only recovery inspection (`scripts/output_publication.py inspect` / `scripts/execution_plan.py publication-plan --inspect`) classifies every residual state without writing to disk: `clean`, `staging-residual`, `backup-only`, `published-unverified`, `verified-no-config`, `config-no-done`, `checkpointed-backup-residual`, `recovery-required`, `invalid-state`.
- Automatic recovery is permitted only for the same `run_id`/`stage_id`/`unit_id` when intent, F-06 ownership, fingerprints, destination state, and same-filesystem safety are all proven; ambiguous backups are never automatically deleted.

### 7. Read-Only Publication Planning CLI

All planning and recovery-inspection commands perform zero filesystem writes (`writes_performed=false`), never create staging/backup/checkpoints/locks/logs/outputs/bytecode, exit `2` on public argument errors, and exit `3` (with empty stdout) on internal contract violations:

```bash
# Inspect read-only F-09B publication plan for a single stage or all 16 stages
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/execution_plan.py publication-plan \
  --stage 04_mapping --run-id run_preview_01 --format json

PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/execution_plan.py publication-plan \
  --all-stages --run-id run_preview_01 --format json

# Read-only recovery inspection on an existing OUTDIR
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/output_publication.py inspect \
  --outdir ./metagenomics_out --stage 04_mapping --run-id run_preview_01

# Run focused F-09B test suite
PYTHONDONTWRITEBYTECODE=1 make test-f09b
```

---

## Ownership-Aware Executable Cleanup & Safe Restart (F-09C)

MetaNexus implements ownership-aware executable cleanup and safe restart (`CLEANUP_SCHEMA_VERSION = "f09c-cleanup-v1"`) in [`scripts/output_cleanup.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/output_cleanup.py), keeping [`scripts/execution_plan.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/execution_plan.py) (F-08 stage graph and F-09A output registry), [`scripts/output_publication.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/output_publication.py) (F-06 run ownership and F-09B publication/recovery authority) as the single authoritative sources of truth.

> **F-09C / F-09D Scope Boundary**: F-09C governs ownership-aware executable stage/closure cleanup, audit evidence persistence under `.cleanup/`, checkpoint invalidation ordering, and safe `--restart-from` gating. It does **not** implement F-09D persistent run-product inventories, valid-empty markers, or deferred empty-policy resolution, and it does **not** perform speculative F-09B publication recovery.

### 1. Execution Mode vs Cleanup Mode

F-09C uses two independent closed enums without a separate `include_descendants` flag or arbitrary path arguments:

- **Execution Mode (`execution_mode`)**:
  - `plan`: Strictly read-only (`writes_performed=false`). Inspects existing lock state read-only without creating, truncating, or locking `.metanexus-run.lock`, creates no `.cleanup` or `OUTDIR` directories, and performs zero deletions. Plan zero-write semantics guarantee no file or directory creation/deletion and no content, mode, `mtime`, or `ctime` changes (`atime` may change on underlying filesystems during read-only SHA-256 fingerprint inspection).
  - `execute`: Acquires and revalidates F-06 run ownership, persists cleanup intent and the canonical manifest, executes immutable manifest operations in two phases, and persists the final cleanup result.
- **Cleanup Mode (`cleanup_mode`)**:
  - `stage-only`: Targets only the requested productive stage (never includes descendants).
  - `stage-and-descendants`: Targets the requested stage and its exact F-08 transitive descendant closure.
  - `restart-preparation`: Used by `--restart-from <stage>`; targets the requested stage and its F-08 descendant closure and gates stage execution strictly on `COMPLETE`.

Each cleanup request records `run_id`, `execution_mode`, `cleanup_mode`, `requested_stage`, `reason`, `expected_graph_fingerprint`, `expected_registry_fingerprint`, and `expected_publication_generation`. Unknown user-provided stages or enums exit with code `2`; unknown stages or enums inside accepted manifests, registries, or internal state exit with code `3` and empty stdout.

### 2. Private Run-Owned `.cleanup` Evidence Root

`.cleanup` is registered in `AUTHORITATIVE_OUTPUT_REGISTRY` (`pipeline_cleanup_root_dir`) at `pipeline` scope with `ownership="log-status"` and `cleanup_scope="never"`. In `execute` mode, audit evidence is persisted atomically (`temp -> fsync -> rename -> fsync parent`) under:

```text
${OUTDIR}/.cleanup/<run_id>/<cleanup_id>/
├── cleanup-intent.json
├── cleanup-manifest.json
└── cleanup-result.json
```

Evidence is preserved across `BLOCKED`, `FAILED`, `FAILED_PARTIAL`, `RECOVERY_REQUIRED`, and `COMPLETE`, is excluded from stage cleanup candidates, and rejects foreign-run access.

- **Exclusive `cleanup_id` Creation & Collision Rules**: Each `${OUTDIR}/.cleanup/<run_id>/<cleanup_id>/` directory is created exclusively (`os.mkdir(..., dir_fd=...)`). Reusing an existing explicit user `cleanup_id` fails closed with exit code `2` (`ExecutionPlanValidationError`); a generated `cleanup_id` collision fails closed with exit code `3` (`ExecutionPlanInternalError`), leaving prior evidence byte-identical.
- **Live-Ownership Binding & Same-UID Security Model**: `cleanup-intent.json`, `cleanup-manifest.json`, and `cleanup-result.json` are bound to `run_id`, `cleanup_id`, `manifest_sha256`, `lock_st_dev`, `lock_st_ino`, `owner_pid`, `registry_fingerprint`, `graph_fingerprint`, and `publication_generation` (`PUBLICATION_GENERATION_SCHEMA_VERSION = "1"`, format `gen_<run_id>_<16-lower-hex>`, integrated across `publication-state.json` and `.checkpoints/<stage>.config` with no `_init` placeholders). Every state update verifies identity, manifest hash, live ownership binding, and allowed state transition (`intent-persisted -> executing -> COMPLETE | FAILED | FAILED_PARTIAL`). Rewriting `run_id` and recomputing hashes cannot bypass live F-06 lock ownership (`lock_st_dev`, `lock_st_ino`, `owner_pid`) or F-09B generation authority. Evidence integrity relies on the POSIX same-UID ownership model rather than cryptographic authentication against a compromised same-UID actor.

### 3. Canonical Immutable Manifest, Hash, & Frozen-Membership Authority

- **Canonical Manifest & `manifest_sha256`**: Before any deletion, Phase 1 expands owned directory trees and file sets into explicit entries (`operation_id`, `product_id`, `stage_id`, `relative_path`, `authorized_root`, `ownership`, `cleanup_scope`, `expected_type`, `expected_fingerprint`, `expected_symlink_target`, `expected_link_count`, `publication_generation`, `operation`, `reason`), serializes canonical JSON, computes `manifest_sha256`, atomically persists `cleanup-manifest.json`, and reverifies `manifest_sha256` immediately before Phase 2 and before every operation.
- **Closed Operations**: Executable operations are strictly limited to `unlink-file`, `unlink-symlink`, `remove-empty-directory`, `remove-checkpoint`, `remove-staging-unit`, and `remove-backup-unit` (plus non-executable planning results `preserve` and `block`). `remove-owned-tree`, `rm -rf`, `shutil.rmtree`, `find -delete`, and wildcard deletions are forbidden.
- **F-09B Frozen-Membership Authority**: For registered file sets, destructive membership authority derives from the matching F-09B frozen membership for the publication generation (otherwise `BLOCKED` or `RECOVERY_REQUIRED`). Live `lstat`-based enumeration is used only to compare against frozen membership, detect added/missing/modified/type-changed/unregistered members (which cause `BLOCKED`), and confirm disk state matches the manifest.

### 4. Protected Roots & F-09B Recovery Boundary

- **Protected Paths**: `00_inputs/`, `db/`, `containers/`, `Prueba/`, external caches, global logs (`logs/`, `resume_plan.tsv`, `run_status.tsv`), `.metanexus-run.lock`, `.cleanup/`, foreign-run staging, foreign-run backups, foreign cleanup evidence, external symlink targets, repository source files, and shared roots (`OUTDIR/`, `OUTDIR/.staging/`, `OUTDIR/.checkpoints/`, `05_binning/`, `12_summary/`) are never deleted. Protected paths in `preserve` entries are valid; any protected path in an executable delete candidate blocks the entire request (`BLOCKED`, `operations_applied=[]`) before Phase 2.
- **F-09B Recovery Gate**: F-09B publication state is inspected read-only:
  - `clean`: Ordinary cleanup permitted.
  - `staging-residual`: Matching owner/generation may remove only the explicitly authorized residual staging unit (`remove-staging-unit`).
  - `checkpointed-backup-residual`: Matching owner may remove the private backup (`remove-backup-unit`) only after complete final/checkpoint verification.
  - `backup-only`, `published-unverified`, `verified-no-config`, `config-no-done`, `recovery-required`: Return `RECOVERY_REQUIRED` with zero deletions.
  - `invalid-state`: Exits with internal error `3` and empty stdout.

### 5. Two-Phase Execution, F-06 Ownership, Result Taxonomy, & Checkpoint Ordering

- **F-06 Ownership Revalidation & Single Deletion Authority**: Reuses the exclusive F-06 lock (`${OUTDIR}/.metanexus-run.lock`), requiring both mandatory `run_id` and integer `pid` metadata (failing closed on missing or mismatched values, closed or replaced lock descriptors, symlinked/non-regular lock files, or lost `flock`), and revalidates ownership at six mandatory points: (1) before manifest generation, (2) before preflight, (3) before cleanup intent persistence, (4) immediately before Phase 2, (5) immediately before every destructive operation, and (6) before declaring `COMPLETE`. All deletion of outputs, checkpoints, staging, backups, or restart products in `run_metagenomics_pipeline.sh` (including `invalidate_checkpoint`, `prepare_stage_execution`, and `clean_stage_outputs`) routes exclusively through `output_cleanup.py`.
- **Two-Phase Execution & Result Taxonomy**:
  - `PLANNED`: Read-only plan mode, zero deletions.
  - `BLOCKED`: Phase-1 conflict or Phase-1 ownership failure (`operations_applied=[]`, `is_partial=false`).
  - `FAILED`: Phase-2 failure or drift before any completed operation (`operations_applied=[]`, `is_partial=false`).
  - `FAILED_PARTIAL`: Phase-2 failure after one or more completed operations (`operations_applied=[...]`, `is_partial=true`).
  - `RECOVERY_REQUIRED`: Publication or cleanup state prevents safe execution (`operations_applied=[]`, `is_partial=false`).
  - `COMPLETE`: Every executable operation completed, parent directories fsynced, and post-cleanup absence verified.
- **Checkpoint Invalidation & Final States**:
  - Required execution order: `persist intent & manifest -> remove .done -> fsync .checkpoints -> remove owned products (children before parents) -> fsync parents -> verify product cleanup -> remove .config -> fsync .checkpoints -> persist COMPLETE -> fsync evidence parent`.
  - `.done` removal counts as an applied operation (`operations_applied`); any subsequent failure yields `FAILED_PARTIAL` with `.done` absent (preventing false reuse) and `.config` preserved as diagnostic metadata. `COMPLETE` leaves affected `.done`, owned products, and `.config` absent while preserving `.checkpoints/` and unaffected stage checkpoints.

### 6. Idempotence, Crash Reconciliation, Empty Closures, Safe Restart, & `dir_fd` Containment

- **Evidence-Based Idempotence, Crash Reconciliation, & Empty Closures**:
  - Repeat cleanup with matching `.cleanup/<run_id>/<cleanup_id>/` `COMPLETE` evidence, identical `manifest_sha256`, matching live ownership, and all expected objects still absent returns `COMPLETE` (`idempotent=true`, `reconciled=false`, `operations_applied=[]`).
  - If a prior cleanup attempt crashed after physical completion of all manifest operations (`after-config`, `after-last-operation`, `before-complete-result`, `during-complete-result-fsync`) before `COMPLETE` result persistence, a retry by the live owner reconciles to `COMPLETE` (`reconciled=true`, `idempotent=false`, `operations_applied=[]`) only after proving matching intent and canonical manifest, valid `manifest_sha256`, matching live ownership, valid partial records, expected final absence of all manifest targets and checkpoints, and zero recreated products, foreign evidence, or F-09B ambiguity.
  - An unambiguous clean empty closure (valid closure + no owned products/checkpoints + no incomplete cleanup + no F-09B ambiguity + no foreign staging/backup + valid ownership) returns `COMPLETE` (`idempotent=true`, `reconciled=false`, `operations_applied=[]`). Ambiguous absence without matching `COMPLETE` evidence never infers success and remains `RECOVERY_REQUIRED`.
- **Safe Restart (`--restart-from`)**: Uses `cleanup_mode="restart-preparation"` and starts stage execution strictly after `COMPLETE` (never after `BLOCKED`, `FAILED`, `FAILED_PARTIAL`, or `RECOVERY_REQUIRED`), preserving upstream valid products and independent branches (`05b_metabinner`, `05c_comebin`, `03_kraken2`, `11_coverm` when independent, `12a_taxonomy_summary`, `05_binning/`, `12_summary/`).
- **Descriptor-Anchored (`dir_fd`) Deletion, Literal Member Names, & Special-File Safety**: Every destructive operation opens trusted `OUTDIR` with `os.open(outdir, O_RDONLY | O_DIRECTORY | O_NOFOLLOW)`, walks each parent directory step-by-step via `os.open(component, O_RDONLY | O_DIRECTORY | O_NOFOLLOW, dir_fd=parent_fd)` with `os.fstat` verification and Phase-1 `(st_dev, st_ino)` pinning, revalidates the leaf via `os.stat(leaf, dir_fd=parent_fd, follow_symlinks=False)`, and executes `os.unlink(leaf, dir_fd=parent_fd)` or `os.rmdir(leaf, dir_fd=parent_fd)` without re-resolving absolute paths. Validated frozen member filenames containing literal `[ ] < > { }`, spaces, Unicode, and leading hyphens (e.g., `sample[1].fa`, `sample<1>.fa`, `sample{1}.fa`, `muestra ñ.fa`, `-leading.fa`) are supported while unresolved declarative glob/placeholder syntax, NUL, `/`, `\`, `.`, `..`, control characters, external symlink targets, hard-link anomalies (`st_nlink > 1`), mount points, device changes, and special files (FIFOs, sockets, block/character devices) fail closed.

```bash
# Preview read-only F-09C cleanup plan (zero writes)
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/output_cleanup.py plan \
  --outdir ./metagenomics_out --stage 05a_vamb --run-id run_preview_01 \
  --cleanup-mode stage-and-descendants

# Run focused F-09C test suite
PYTHONDONTWRITEBYTECODE=1 make test-f09c
```

---

## Empty-Result Policies, Markers, & Applicability Propagation (F-09D)

MetaNexus resolves all five empty-result policies previously deferred from F-09A directly inside the single canonical output registry (`AUTHORITATIVE_OUTPUT_REGISTRY` in [`scripts/execution_plan.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/execution_plan.py)), eliminating every `empty_policy="unresolved"` entry without creating a second product, policy, graph, or cleanup registry.

### 1. Resolved Scientific Policies

| Product ID | Stage ID | Zero-Result Outcome(s) | Allowed Reason Code(s) | Canonical Empty Validator | Downstream Effect |
|---|---|---|---|---|---|
| `05a_vamb_final_bins` | `05a_vamb` | `VALID_EMPTY` | `NO_VAMB_BIN_SELECTED` | `validate_vamb_empty_result` | `propagate-binner-outcome` |
| `05b_metabinner_final_bins` | `05b_metabinner` | `VALID_EMPTY` | `NO_METABINNER_BIN_SELECTED` | `validate_metabinner_empty_result` | `propagate-binner-outcome` |
| `05c_comebin_final_bins` | `05c_comebin` | `VALID_EMPTY` | `NO_COMEBIN_BIN_SELECTED` | `validate_comebin_empty_result` | `propagate-binner-outcome` |
| `06_refinement_refined_bins` | `06_refinement` | `VALID_EMPTY`, `NOT_APPLICABLE` | `NO_REFINED_BIN_SELECTED`, `NO_UPSTREAM_BINS` | `validate_refinement_empty_result` | `skip-mag-descendants-on-empty` |
| `09_filter_mags_retained_fastas` | `09_filter_mags` | `VALID_EMPTY` | `NO_MAG_PASSED_FILTERS` | `validate_filter_mags_empty_result` | `skip-retained-mag-descendants-on-empty` |

### 2. Closed Outcome Taxonomy & Reason Codes

- **Closed Outcomes (`EMPTY_RESULT_OUTCOMES`)**: `NONEMPTY_SUCCESS`, `VALID_EMPTY`, `NOT_APPLICABLE`, `SCIENTIFIC_FAILURE`, `INVALID_EMPTY`, `TOOL_FAILURE`, `VALIDATION_FAILURE`.
- **Closed Reason Codes (`EMPTY_RESULT_REASON_CODES`)**:
  - Executed-empty (`VALID_EMPTY`): `NO_VAMB_BIN_SELECTED`, `NO_METABINNER_BIN_SELECTED`, `NO_COMEBIN_BIN_SELECTED`, `NO_REFINED_BIN_SELECTED`, `NO_MAG_PASSED_FILTERS`.
  - Skipped (`NOT_APPLICABLE`): `NO_UPSTREAM_BINS`, `NO_RETAINED_MAGS`, `UPSTREAM_VALID_EMPTY`, `STAGE_NOT_APPLICABLE`.
  - Generic values (`EMPTY`, `NONE`, free text) or incompatible `(stage_id, product_id, outcome, reason_code)` combinations fail closed.
- **No Inference from Absence**: An absent directory or empty glob never implies success; tool failure (`tool_exit_code != 0`) can never become `VALID_EMPTY`.

### 3. Empty-Result Marker Schema (`metanexus.empty-result.v1`)

Each `VALID_EMPTY` or `NOT_APPLICABLE` stage outcome publishes one deterministic JSON marker strictly inside the stage's exclusive publication root: `<stage-root>/.metanexus-empty-result.json` (never inside `.checkpoints/`, `logs/`, `.staging/`, or shared parent roots such as `05_binning/` or `12_summary/`).

- **Required closed fields**: `schema_version`, `pipeline_name`, `pipeline_version`, `pipeline_release_status`, `run_id`, `stage_id`, `product_id`, `outcome`, `reason_code`, `member_count` (`0`), `candidate_count`, `rejected_count` (`member_count + rejected_count == candidate_count`), `policy_id`, `registry_fingerprint`, `configuration_fingerprint`, `publication_generation`, and structured stage-specific `evidence` (with `executed`, `tool_exit_code`, relative contained paths, and SHA-256 digests of supporting scientific artifacts; timestamps are prohibited).
- **Stage-Specific Scientific Evidence**:
  - **VAMB (`05a_vamb`)**: `tool_exit_code == 0`, validated `vamb_abundance.tsv` (SHA-256 + contig/sample counts), `vamb_out/bins` and `final_bins` empty of residual FASTAs, `minfasta`/`min_contig_len` and `filter_config_fingerprint`.
  - **MetaBinner (`05b_metabinner`)**: `tool_exit_code == 0`, validated `assembly_<min_contig_len>.fa`, `assembly_<min_contig_len>_kmer_4_f<min_contig_len>.csv`, synchronized `synced_contigs.fa`/`synced_coverage.tsv`/`synced_kmer.csv` with reconciled contig counts, and empty `metabinner_out/result_bins` & `final_bins`.
  - **COMEBin (`05c_comebin`)**: `tool_exit_code == 0`, BAM input count & fingerprint, assembly contig count, and empty `comebin_res/comebin_res_bins` & `final_bins`.
  - **Refinement (`06_refinement`)**: `VALID_EMPTY` (`NO_REFINED_BIN_SELECTED`) requires at least one nonempty upstream binner, validated header-only `metawrap_<completeness>_<contamination>_bins.stats`, and empty refined bins directory; `NOT_APPLICABLE` (`NO_UPSTREAM_BINS`) requires verified `VALID_EMPTY` markers for every selected upstream binner.
  - **Filter MAGs (`09_filter_mags`)**: `tool_exit_code == 0`, validated `08_checkm2/quality_report.tsv` and 9-column `09_mags/mag_filter_manifest.tsv` where every evaluated candidate fails thresholds (`retained=false`, empty `output_path`), reconciled `rejected_reasons_summary`, and zero `.fa` files in `09_mags/`.

### 4. Applicability Propagation, F-09B/F-09C Integration, & Legacy Handling

- **F-08 Graph Propagation (`propagate_empty_result_applicability`)**:
  - If at least one selected binner succeeds non-emptily, `06_refinement` and downstream MAG stages remain `RUN`/`REUSE`.
  - If all selected binners are `VALID_EMPTY`, `06_refinement` through `11_coverm` and `12b_mag_summary` become `NOT_APPLICABLE` (`NO_UPSTREAM_BINS`), while `03_kraken2`, `12a_taxonomy_summary`, and `12c_run_overview` remain active.
  - If `06_refinement` executes `VALID_EMPTY`, `07_reassembly` through `12b_mag_summary` become `NOT_APPLICABLE` (`UPSTREAM_VALID_EMPTY`).
  - If `09_filter_mags` executes `VALID_EMPTY` (`NO_MAG_PASSED_FILTERS`), `10_gtdbtk` and `11_coverm` become `NOT_APPLICABLE` (`NO_RETAINED_MAGS`), while `12b_mag_summary` and `12c_run_overview` still execute to report zero retained MAGs and empty stage outcomes.
  - Any `INVALID_EMPTY`, `TOOL_FAILURE`, `VALIDATION_FAILURE`, or `SCIENTIFIC_FAILURE` blocks all F-08 descendants without blocking independent branches.
- **F-09B Publication & Checkpoint Reuse**: Markers are staged inside `OUTDIR/.staging/<run_id>/<stage_id>/`, validated against on-disk scientific evidence (forbidding coexistence with nonempty output members), assigned a deterministic circularity-free `publication_generation`, published atomically, and recorded in `.checkpoints/<stage>.config` (`f09d_*` keys). Reuse (`validate_empty_stage_reuse`) requires matching marker, SHA-256 fingerprint, publication generation, registry fingerprint, configuration fingerprint, and F-09B frozen membership.
- **F-09C Cleanup & Safe Restart**: Phase-1 cleanup manifests enumerate `.metanexus-empty-result.json` as an explicit `unlink-file` entry (blocking on foreign-run markers) and Phase-2 deletes `.done` -> marker/products -> `.config` via descriptor-anchored (`dir_fd`) operations. `--restart-from` cleanly invalidates downstream `NOT_APPLICABLE` markers and checkpoints.
- **Legacy Compatibility**: Pre-F-09D empty directories with `.done`/`.config` but no `.metanexus-empty-result.json` fail closed (`INVALID_EMPTY` / `BLOCKED`) and require explicit `--force-stage` or `--restart-from`.
- **Zero-Write Plan & Inspection**: `scripts/execution_plan.py empty-policy-inspect` and `scripts/output_publication.py validate-empty-reuse` operate strictly read-only (`writes_performed=false`).

```bash
# Inspect F-09D empty-result policy, on-disk marker, and descendant applicability (zero writes)
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/execution_plan.py empty-policy-inspect \
  --stage 09_filter_mags --outdir ./metagenomics_out

# Validate empty-stage checkpoint reuse read-only
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/output_publication.py validate-empty-reuse \
  --outdir ./metagenomics_out --stage 09_filter_mags

# Run focused F-09D test suite
PYTHONDONTWRITEBYTECODE=1 make test-f09d
```

---

## Configuration File and Effective Settings (--config, --print-config)

MetaNexus supports versioned JSON configuration files via `--config <file>` to define reproducible pipeline configurations, alongside `--print-config` to inspect effective settings and their provenance without executing analysis or creating `OUTDIR`.

### 1. JSON Configuration Format

Configuration files must adhere to schema version `"1"`. A complete example is provided at [`config/metanexus.example.json`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/config/metanexus.example.json).

```json
{
  "schema_version": "1",
  "description": "Example taxonomy-only configuration",
  "profile": "taxonomy",
  "settings": {
    "engine": "apptainer",
    "threads": "auto",
    "memory": "auto",
    "reads_dir": "data/reads",
    "kraken2_db": "databases/kraken2",
    "outdir": "results/taxonomy_run",
    "run_fastp": true,
    "run_kraken2": true,
    "run_bracken": true
  }
}
```

#### Schema Rules
- **`schema_version`** (required, string): Must equal `"1"`. Unversioned or differing schema versions are rejected immediately (exit code 2).
- **`settings`** (required, object): Key-value map containing valid pipeline options matching canonical option names. Keys must be unique (duplicate keys are rejected with exit code 2).
- **`profile`** (optional, string): Effective pipeline profile: `full`, `taxonomy`, `assembly`, or `custom`.
- **`description`** (optional, string): Informational label documenting configuration intent.
- **No unknown top-level keys**: Unknown top-level attributes are strictly rejected.
- **Strict typing**: Values must match expected types (`boolean`, `integer`, `string`, `list of strings`). Values cannot be NaN, Infinity, null, or out of acceptable bounds.

### 2. Normative Precedence Ladder

MetaNexus enforces a single, authoritative 5-tier precedence ladder for setting values and a 3-tier hierarchy for profile selection:

#### Profile Selector Precedence
1. **Explicit CLI argument**: `--profile <name>`, `--taxonomy-only`, or `--assembly-only`.
2. **Configuration file**: Top-level `"profile"` in the JSON configuration file.
3. **Built-in default**: `"full"`.

#### Settings Precedence (Per Setting)
1. **Explicit CLI arguments**: Individual flags (e.g., `--threads 16`, `--no-fastp`) override all other sources. If repeated, the last occurrence wins.
2. **Configuration file settings**: Options declared in the JSON `"settings"` object.
3. **Supported environment variables**: Whitelisted closed set of 14 pipeline environment variables:
   - `THREADS`, `MEMORY`, `OUTDIR`, `TMPDIR`, `ENGINE`
   - `READS_DIR`, `CLEAN_READS_DIR`, `KRAKEN2_DB`, `CHECKM2_DB`, `GTDBTK_DATA_PATH`
   - `MIN_COMPLETENESS`, `MAX_CONTAMINATION`, `COMEBIN_DEVICE`, `COMEBIN_SEED`
4. **Profile defaults**: Baseline stage toggles and options determined by the effective profile selector.
5. **Built-in script defaults**: Baseline defaults embedded within MetaNexus.

### 3. Special TMPDIR Precedence Rules

Temporary workspace resolution follows an explicit 4-tier precedence:
1. `cli`: Explicit CLI `--tmpdir <dir>`.
2. `config`: JSON configuration `"tmpdir"` in `settings`.
3. `environment`: Host environment variable `TMPDIR`.
4. `builtin-fallback`: Automatic default `${OUTDIR}/.tmp`.

> [!IMPORTANT]
> MetaNexus forbids placing temporary pipeline workspaces inside `OUTDIR` unless the provenance source is `builtin-fallback`. Any explicit configuration (from CLI, config file, or environment) pointing to a location inside `OUTDIR` is rejected during preflight with exit code 1.

### 4. Config-Relative Path Resolution

To ensure configuration portability across different host working directories:
- Any relative path supplied in configuration `settings` (e.g., `reads_dir`, `kraken2_db`, `outdir`, `assembly_in`, `checkm2_db`, `gtdbtk_data_path`, `tmpdir`, `bam_dir`, `bam_manifest`, `jgi_depth_file`, `metabinner_scripts_dir`, `bins_dir`) is automatically resolved relative to the configuration file's parent directory (`os.path.dirname(os.path.abspath(config_path))`).
- Relative paths supplied directly on the CLI resolve relative to the current working directory.

### 5. Authority Split and Architecture

- **Bash Authority**: Bash manages runtime execution, lifecycle, environment setup, and stage orchestration.
- **Python Authority**: [`scripts/resolve_config.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/resolve_config.py) and [`scripts/config_schema.py`](file:///home/ricardoriveroscanessa/Escritorio/UACH/PhD/04-Otros/Scripts/Program/scripts/config_schema.py) handle schema parsing, strict type checking, duplicate detection, precedence merge, path resolution, and canonical serialization.
- **No Eval / Source**: Bash parses configuration exclusively via Python standard library JSON parsing and receives variable assignments via safe null-delimited (`\0`) streams. Shell `eval`, `source`, and unquoted environment mutations are prohibited.

### 6. Prohibited Configuration Keys

Configuration files define persistent workflow parameters. Keys that control terminal inspection modes or pipeline execution boundaries are strictly prohibited within JSON `settings`:
- **Terminal & inspection modes**: `help`, `version`, `versions`, `versions_all`, `versions_deep`, `versions_format`, `strict_versions`, `plan`, `plan_format`, `plan_details`, `strict_plan`, `print_config`, `print_config_format`
- **Selective execution boundaries**: `force_stage`, `restart_from`
- **Meta keys**: `config`, `schema_version`, `settings` (cannot appear inside `settings`)

Attempting to include prohibited keys in configuration files results in preflight failure (exit code 2).

### 7. Canonical Digest and Configuration Freeze

- **Canonical Digest**: The resolver serializes effective settings into a sorted, normalized JSON structure (excluding terminal flags and metadata) and computes a deterministic SHA-256 digest (`effective_config_digest`).
- **Configuration Freeze**: Bash snapshots the effective workflow configuration immediately after resolution. The immutable boundary is verified via `verify_effective_configuration_frozen` prior to planning (`collect_execution_plan`) and execution (`main`). Any post-freeze modification of workflow settings triggers an internal invariant failure (exit code 3).

### 8. Inspection and Privacy Notice

`--print-config` displays resolved configuration in aligned text or JSON format:
```bash
./run_metagenomics_pipeline.sh --config config/metanexus.example.json --print-config
./run_metagenomics_pipeline.sh --config config/metanexus.example.json --print-config --print-config-format json
```

> [!CAUTION]
> `--print-config` displays resolved local filesystem paths, active user directories, and system settings. Do not publish `--print-config` output in bug reports or public repositories without reviewing and redacting sensitive internal paths.

---

## Testing system

MetaNexus provides a tiered automated testing system structured into five distinct test classes:

| Class | Scope | Command | Description |
|---|---|---|---|
| **Lint** | Static analysis & syntax | `make lint` | Validates Bash syntax (`lint-bash`), ShellCheck static analysis (`lint-shellcheck`), Apptainer definition syntax (`lint-defs`), and Python syntax compilation (`lint-python`). |
| **Unit** | Isolated logic & models | `make test-unit` | Executes pure unit tests under `tests/unit/` covering schemas, models, invalidation graph, versions, and disk space without external dependencies. |
| **Integration** | CLI & contracts | `make test-integration` | Executes CLI integration tests under `tests/integration/` verifying flag parsing, terminal modes, options conflict resolution, and exit codes. |
| **Container** | Runtime binaries & images | `make test-containers` | Verifies the presence and execution readiness of all 12 Apptainer (`.sif`) container images and their internal binaries. |
| **Smoke** | End-to-end dry runs | `make test-smoke` | Validates end-to-end pipeline wiring, flag propagation, and plan emission against sample fastq fixtures using `--plan` and `--dry-run`. |

### Running tests

```bash
# Run unit and integration tests (fast, no container execution required)
make test

# Run static analysis and linting
make lint

# Run container verification tests
make test-containers

# Run smoke tests
make test-smoke

# Run the complete test suite across all 5 test classes
make test-all
```

## Makefile targets

| Target | Purpose |
|---|---|
| `make help` | Show available targets |
| `make check-env` | Check Apptainer/Singularity and initialize directories |
| `make setup` | Build/download all containers and clean temporary cache |
| `make build-containers` | Build the five locally defined images |
| `make pull-containers` | Download the seven remote images |
| `make lint` | Run all static analysis and linting checks (bash, shellcheck, defs, python) |
| `make test-unit` | Run unit test suite (isolated schemas, models, functions) |
| `make test-integration` | Run CLI integration test suite (argument parsing, plan/version CLI) |
| `make test-checkpoint-cycle` | Run end-to-end execution, identity, and checkpoint reuse stub tests |
| `make test-p0b` | Run focused P0-B execution, identity, container policy, and checkpoint cycle test suite |
| `make test-f05` | Run focused F-05 and F-05B resource resolution, mode parity, and checkpoint reuse test suite |
| `make test-f05b` | Run focused F-05B hard-limit, multi-candidate detection, and precedence test suite |
| `make test-f09a` | Run focused F-09A declarative output-ownership registry and read-only cleanup planning test suite |
| `make test-f09b` | Run focused F-09B isolated staging, staged validation, recoverable publication, and checkpoint ordering test suite |
| `make test-f09c` | Run focused F-09C ownership-aware executable cleanup and safe restart test suite |
| `make test-f09d` | Run focused F-09D empty-result policies, marker validation, and applicability propagation test suite |
| `make test-containers` | Verify all 12 images and their principal commands |
| `make test-smoke` | Run smoke test suite (end-to-end plan and dry-run with fixtures) |
| `make test` | Run unit and integration test suites |
| `make test-all` | Run all 5 test classes (lint, unit, integration, container, smoke) |
| `make test-dry-run ...` | Check Bash syntax and run pre-flight validation |
| `make test-error-record` | Run Python unit and integration test suite for fatal error capture |
| `make test-disk-space` | Run Python unit test suite for structured disk space reporting |
| `make test-inspect-versions` | Run Python unit and integration test suite for version inspector |
| `make test-execution-plan` | Run Python unit and integration test suite for execution plan |
| `make test-cli-stabilization` | Run CLI stabilization and baseline precedence unit tests |
| `make test-config` | Run JSON configuration resolution, schema, and precedence unit tests |
| `make test-output-directories` | Run on-demand output directory materialization unit and integration tests |
| `make clean-tmp` | Remove local container build/cache files |
| `make clean` | Remove generated `.sif` images and temporary files |

> `make clean` deletes all `.sif` files under `containers/`.

## Troubleshooting

### No reads detected

Confirm that the files are directly inside the supplied reads directory and follow the exact naming convention:

```text
*_R1.fastq.gz
*_R2.fastq.gz
```

### Database path rejected

- `--kraken2-db` expects a directory.
- `--checkm2-db` expects the CheckM2 `.dmnd` file itself when CheckM2 is enabled and reached.
- `--gtdbtk-data-path` expects the GTDB-Tk reference-data directory.

### MetaBinner scripts not found

In Apptainer mode, the default internal path is:

```text
/opt/metabinner/scripts
```

In Mamba mode, supply the host path explicitly:

```bash
--metabinner-scripts-dir /path/to/MetaBinner/scripts
```

### Assembly disabled

MEGAHIT can be disabled with `--no-megahit`; provide a valid assembly with
`--assembly-in /path/to/assembly.fa` only if an active downstream stage needs
one. A taxonomy-only run does not require an assembly.

### Container build consumes `/tmp`

The Makefile redirects Apptainer and Singularity temporary and cache files to:

```text
./.apptainer_tmp/
```

Run the following to remove those temporary files:

```bash
make clean-tmp
```

## Known implementation considerations

- The pipeline is designed for Linux and relies on Bash-specific features.
- The current read suffixes are fixed to `_R1.fastq.gz` and `_R2.fastq.gz`.
- Mapping, binning, refinement, CheckM2, MAG filtering, CoverM, and summary are enabled by default but can be disabled subject to their dependencies.
- The final summary uses a MAG list as its base and can include CheckM2, GTDB-Tk, and CoverM data independently.
- Container tags and tool compatibility should be validated before long production runs.

## Citation

If you use this workflow in a publication, cite the individual tools used in your selected configuration, including fastp, MEGAHIT, Kraken2, Bracken, Bowtie2, SAMtools, Vamb, MetaBinner, COMEBin, MetaWRAP, CheckM2, GTDB-Tk, CoverM, Apptainer, and R as applicable.


## License

No license is currently specified.

## Contributing

Bug reports and pull requests are welcome. When reporting an issue, include:

- the exact command used;
- the selected execution engine;
- the relevant log file from `OUTDIR/logs/`;
- the pipeline commit or release;
- software/container versions;
- a minimal description of the input naming structure, without sharing sensitive sequence data.
