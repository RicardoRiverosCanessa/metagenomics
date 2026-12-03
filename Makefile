# ==============================================================================
# Makefile - Autonomous Apptainer/Singularity (.sif) Container Management
# ==============================================================================

APPTAINER   ?= $(shell command -v apptainer 2>/dev/null || command -v singularity 2>/dev/null)
PYTHON      ?= python3
BUILD_FLAGS ?= --fakeroot
SIF_DIR     := ./containers
DEF_DIR     := ./defs
TMP_DIR     := $(CURDIR)/.apptainer_tmp
PIPELINE    := ./run_metagenomics_pipeline.sh
READS_DIR ?=
CLEAN_READS_DIR ?=
ASSEMBLY_IN ?=
RUN_MEGAHIT ?=
RUN_FASTP ?=
RUN_KRAKEN2 ?=
RUN_MAPPING ?= true
RUN_BINNING ?=
RUN_REASSEMBLY ?=
RUN_CHECKM2 ?=
RUN_MAG_FILTERING ?=
RUN_GTDBTK ?=
RUN_COVERM ?=
RUN_SUMMARY ?=
BINNERS ?= vamb,metabinner,comebin
COMEBIN_DEVICE ?= cpu
COMEBIN_SEED ?= 42
MIN_COMPLETENESS ?= 70
MAX_CONTAMINATION ?= 10
VAMB_BINSPLIT_SEPARATOR ?=
REFINEMENT_MODE ?= auto
BINS_DIR ?=
BINS_SOURCE ?= auto
PROFILE ?= full
KRAKEN2_DB ?=
CHECKM2_DB ?=
GTDBTK_DATA_PATH ?=
OUTDIR ?= ./metagenomics_out_test
BAM_DIR ?=
BAM_MANIFEST ?=
JGI_DEPTH_FILE ?=
FORCE_STAGE ?=
START_FROM ?=
STOP_AFTER ?=
RESTART_FROM ?=
PIPELINE_TMPDIR ?=
KEEP_TEMPORARY ?= false
CONFIG ?=

READ_INPUT_ARGS = $(if $(strip $(READS_DIR)),--reads-dir "$(READS_DIR)") \
                  $(if $(strip $(CLEAN_READS_DIR)),--clean-reads-dir "$(CLEAN_READS_DIR)")
ASSEMBLY_ARGS = $(if $(strip $(ASSEMBLY_IN)),-a "$(ASSEMBLY_IN)")
MEGAHIT_ARGS = $(if $(filter no false 0,$(RUN_MEGAHIT)),--no-megahit) \
               $(if $(filter yes true 1,$(RUN_MEGAHIT)),--megahit)
FASTP_STAGE_ARGS = $(if $(filter no false 0,$(RUN_FASTP)),--no-fastp) \
                   $(if $(filter yes true 1,$(RUN_FASTP)),--fastp)
KRAKEN2_ARGS = $(if $(filter no false 0,$(RUN_KRAKEN2)),--no-kraken2) \
               $(if $(filter yes true 1,$(RUN_KRAKEN2)),--kraken2)
# Do not let the implicit true default override a profile such as taxonomy.
MAPPING_ARGS = $(if $(filter command% environment override,$(origin RUN_MAPPING)),\
                 $(if $(filter false,$(RUN_MAPPING)),--no-mapping,--mapping))
BINNING_ARGS = $(if $(filter no false 0,$(RUN_BINNING)),--no-binning) \
               $(if $(filter yes true 1,$(RUN_BINNING)),--binning)
BINS_DIR_ARGS = $(if $(strip $(BINS_DIR)),--bins-dir "$(BINS_DIR)" --no-binning)
REASSEMBLY_ARGS = $(if $(filter no false 0,$(RUN_REASSEMBLY)),--no-reassembly) \
                  $(if $(filter yes true 1,$(RUN_REASSEMBLY)),--reassembly)
CHECKM2_ARGS = $(if $(filter no false 0,$(RUN_CHECKM2)),--no-checkm2) \
               $(if $(filter yes true 1,$(RUN_CHECKM2)),--checkm2)
MAG_FILTERING_ARGS = $(if $(filter no false 0,$(RUN_MAG_FILTERING)),--no-mag-filtering) \
                     $(if $(filter yes true 1,$(RUN_MAG_FILTERING)),--mag-filtering)
GTDBTK_ARGS = $(if $(filter no false 0,$(RUN_GTDBTK)),--no-gtdbtk) \
              $(if $(filter yes true 1,$(RUN_GTDBTK)),--gtdbtk)
COVERM_ARGS = $(if $(filter no false 0,$(RUN_COVERM)),--no-coverm) \
              $(if $(filter yes true 1,$(RUN_COVERM)),--coverm)
SUMMARY_ARGS = $(if $(filter no false 0,$(RUN_SUMMARY)),--no-summary) \
               $(if $(filter yes true 1,$(RUN_SUMMARY)),--summary)
DATABASE_ARGS = $(if $(strip $(KRAKEN2_DB)),--kraken2-db "$(KRAKEN2_DB)") \
                $(if $(strip $(CHECKM2_DB)),--checkm2-db "$(CHECKM2_DB)") \
                $(if $(strip $(GTDBTK_DATA_PATH)),--gtdbtk-data-path "$(GTDBTK_DATA_PATH)")
FASTP_ARGS = $(if $(strip $(CLEAN_READS_DIR)),--no-fastp)
BAM_ARGS = $(if $(strip $(BAM_DIR)),--bam-dir "$(BAM_DIR)") \
           $(if $(strip $(BAM_MANIFEST)),--bam-manifest "$(BAM_MANIFEST)") \
           $(if $(strip $(JGI_DEPTH_FILE)),--jgi-depth-file "$(JGI_DEPTH_FILE)")
shell_quote = '$(subst ','"'"',$(1))'
VAMB_ARGS = $(if $(VAMB_BINSPLIT_SEPARATOR),\
             --vamb-binsplit-separator $(call shell_quote,$(VAMB_BINSPLIT_SEPARATOR)))
comma := ,
FORCE_STAGE_ARGS = $(foreach stage,$(subst $(comma), ,$(strip $(FORCE_STAGE))),--force-stage "$(stage)")
START_FROM_ARGS = $(if $(strip $(START_FROM)),--start-from "$(START_FROM)")
STOP_AFTER_ARGS = $(if $(strip $(STOP_AFTER)),--stop-after "$(STOP_AFTER)")
RESTART_FROM_ARGS = $(if $(strip $(RESTART_FROM)),--restart-from "$(RESTART_FROM)")
COMEBIN_ARGS = --comebin-device "$(COMEBIN_DEVICE)" \
               --comebin-seed "$(COMEBIN_SEED)"
MAG_FILTER_ARGS = --min-completeness $(call shell_quote,$(MIN_COMPLETENESS)) \
                   --max-contamination $(call shell_quote,$(MAX_CONTAMINATION))
TMPDIR_ARGS = $(if $(strip $(PIPELINE_TMPDIR)),--tmpdir "$(PIPELINE_TMPDIR)")
KEEP_TEMPORARY_ARGS = $(if $(filter yes true 1,$(KEEP_TEMPORARY)),--keep-temporary) \
                      $(if $(filter no false 0,$(KEEP_TEMPORARY)),--no-keep-temporary)
CONFIG_ARGS = $(if $(strip $(CONFIG)),--config "$(CONFIG)")

# Redirect Apptainer/Singularity temp and cache dirs to local disk instead of /tmp RAM
export APPTAINER_TMPDIR     := $(TMP_DIR)/tmp
export APPTAINER_CACHEDIR   := $(TMP_DIR)/cache
export SINGULARITY_TMPDIR   := $(TMP_DIR)/tmp
export SINGULARITY_CACHEDIR := $(TMP_DIR)/cache
export PYTHONDONTWRITEBYTECODE := 1

# Clean Python helper to query the latest active tag from Quay.io JSON API
GET_QUAY_TAG = PYTHONDONTWRITEBYTECODE=1 python3 -B -c "import urllib.request, json, sys; u='https://quay.io/api/v1/repository/biocontainers/'+sys.argv[1]+'/tag/?limit=20&onlyActiveTags=true'; print(json.loads(urllib.request.urlopen(u).read())['tags'][0]['name'])"

LOCAL_SIFS := $(SIF_DIR)/kraken2_bracken.sif $(SIF_DIR)/mapping_depth.sif $(SIF_DIR)/metabinner.sif $(SIF_DIR)/comebin.sif $(SIF_DIR)/vamb.sif
REMOTE_SIFS := $(SIF_DIR)/fastp.sif $(SIF_DIR)/megahit.sif $(SIF_DIR)/metawrap.sif $(SIF_DIR)/checkm2.sif $(SIF_DIR)/gtdbtk.sif $(SIF_DIR)/coverm.sif $(SIF_DIR)/r_base.sif
ALL_SIFS := $(LOCAL_SIFS) $(REMOTE_SIFS)

.PHONY: all setup check-env pull-containers build-containers \
        lint lint-bash lint-shellcheck lint-defs lint-python \
        test test-unit test-integration test-container test-containers \
        test-smoke test-all test-disk-space test-error-record \
        test-benchmark-manifest test-inspect-versions test-execution-plan \
        test-checkpoint-cycle test-p0b test-f05 test-f05b test-f06 test-f06a test-f06b test-f06c test-f08 test-f09a test-f09b test-f09c test-f09d test-cli-stabilization test-config \
        test-output-directories test-dry-run clean-tmp clean help

all: help

## setup: Check Apptainer installation, build/pull ALL .sif containers, and clean temp cache
setup: check-env $(ALL_SIFS) clean-tmp
	@echo ''
	@echo '[OK] All 12 (.sif) containers are ready in $(SIF_DIR)/'
	@echo 'Run make test-containers to verify binaries, or make test-dry-run to validate the pipeline.'

check-env:
	@if [ -z '$(APPTAINER)' ]; then echo '[ERROR] Neither apptainer nor singularity found in PATH.'; exit 1; fi
	@echo 'Container engine detected: $(APPTAINER)'
	@mkdir -p $(SIF_DIR) $(APPTAINER_TMPDIR) $(APPTAINER_CACHEDIR)

$(LOCAL_SIFS): $(SIF_DIR)/%.sif: $(DEF_DIR)/%.def | check-env
	@mkdir -p $(APPTAINER_TMPDIR) $(APPTAINER_CACHEDIR)
	@echo 'Building $@ from $<...'
	$(APPTAINER) build $(BUILD_FLAGS) $@ $<
	@rm -rf $(APPTAINER_TMPDIR)/* $(APPTAINER_CACHEDIR)/*

$(SIF_DIR)/fastp.sif: | check-env
	@mkdir -p $(APPTAINER_TMPDIR) $(APPTAINER_CACHEDIR)
	@TAG=$$($(GET_QUAY_TAG) fastp); echo "Pulling fastp:$$TAG -> $@"; $(APPTAINER) pull $@ docker://quay.io/biocontainers/fastp:$$TAG
	@rm -rf $(APPTAINER_TMPDIR)/* $(APPTAINER_CACHEDIR)/*

$(SIF_DIR)/megahit.sif: | check-env
	@mkdir -p $(APPTAINER_TMPDIR) $(APPTAINER_CACHEDIR)
	@TAG=$$($(GET_QUAY_TAG) megahit); echo "Pulling megahit:$$TAG -> $@"; $(APPTAINER) pull $@ docker://quay.io/biocontainers/megahit:$$TAG
	@rm -rf $(APPTAINER_TMPDIR)/* $(APPTAINER_CACHEDIR)/*

$(SIF_DIR)/metawrap.sif: | check-env
	@mkdir -p $(APPTAINER_TMPDIR) $(APPTAINER_CACHEDIR)
	@TAG=$$($(GET_QUAY_TAG) metawrap-mg); echo "Pulling metawrap-mg:$$TAG -> $@"; $(APPTAINER) pull $@ docker://quay.io/biocontainers/metawrap-mg:$$TAG
	@rm -rf $(APPTAINER_TMPDIR)/* $(APPTAINER_CACHEDIR)/*

$(SIF_DIR)/checkm2.sif: | check-env
	@mkdir -p $(APPTAINER_TMPDIR) $(APPTAINER_CACHEDIR)
	@TAG=$$($(GET_QUAY_TAG) checkm2); echo "Pulling checkm2:$$TAG -> $@"; $(APPTAINER) pull $@ docker://quay.io/biocontainers/checkm2:$$TAG
	@rm -rf $(APPTAINER_TMPDIR)/* $(APPTAINER_CACHEDIR)/*

$(SIF_DIR)/gtdbtk.sif: | check-env
	@mkdir -p $(APPTAINER_TMPDIR) $(APPTAINER_CACHEDIR)
	@TAG=$$($(GET_QUAY_TAG) gtdbtk); echo "Pulling gtdbtk:$$TAG -> $@"; $(APPTAINER) pull $@ docker://quay.io/biocontainers/gtdbtk:$$TAG
	@rm -rf $(APPTAINER_TMPDIR)/* $(APPTAINER_CACHEDIR)/*

$(SIF_DIR)/coverm.sif: | check-env
	@mkdir -p $(APPTAINER_TMPDIR) $(APPTAINER_CACHEDIR)
	@TAG=$$($(GET_QUAY_TAG) coverm); echo "Pulling coverm:$$TAG -> $@"; $(APPTAINER) pull $@ docker://quay.io/biocontainers/coverm:$$TAG
	@rm -rf $(APPTAINER_TMPDIR)/* $(APPTAINER_CACHEDIR)/*

$(SIF_DIR)/r_base.sif: | check-env
	@mkdir -p $(APPTAINER_TMPDIR) $(APPTAINER_CACHEDIR)
	$(APPTAINER) pull $@ docker://rocker/r-base:4.3.2
	@rm -rf $(APPTAINER_TMPDIR)/* $(APPTAINER_CACHEDIR)/*

## build-containers: Build only the 5 local (.def) container images
build-containers: $(LOCAL_SIFS) clean-tmp

## pull-containers: Pull only the 7 remote BioContainers/DockerHub images
pull-containers: $(REMOTE_SIFS) clean-tmp

## test-containers: Verify that all 12 .sif images exist and their internal binaries respond
test-containers: check-env
	@echo '=========================================================='
	@echo 'Verifying all 12 Apptainer (.sif) containers...'
	@echo '=========================================================='
	@FAIL=0; \
	check_sif() { \
		SIF="$(SIF_DIR)/$$1"; CMD="$$2"; \
		if [ ! -f "$$SIF" ]; then \
			echo "[MISSING] $$SIF not found"; FAIL=1; \
		else \
			if $(APPTAINER) exec --cleanenv "$$SIF" bash -c "$$CMD" >/dev/null 2>&1; then \
				echo "[OK]      $$1 ($$CMD)"; \
			else \
				echo "[FAIL]    $$1 failed running: $$CMD"; FAIL=1; \
			fi; \
		fi; \
	}; \
	check_sif fastp.sif            'fastp --version'; \
	check_sif megahit.sif          'megahit --version'; \
	check_sif kraken2_bracken.sif  'kraken2 --version && which bracken'; \
	check_sif mapping_depth.sif    'bowtie2 --version && samtools --version && which jgi_summarize_bam_contig_depths'; \
	check_sif vamb.sif             'vamb --version'; \
	check_sif metabinner.sif       'which run_metabinner.sh && test -f /opt/metabinner/scripts/Filter_tooshort.py'; \
	check_sif comebin.sif          'python -c "import torch" && which run_comebin.sh'; \
	check_sif metawrap.sif         'metawrap --version || which metawrap'; \
	check_sif checkm2.sif          'checkm2 --version'; \
	check_sif gtdbtk.sif           'gtdbtk --version'; \
	check_sif coverm.sif           'coverm --version && samtools --version'; \
	check_sif r_base.sif           'Rscript --version'; \
	rm -rf $(TMP_DIR); \
	if [ "$$FAIL" -ne 0 ]; then \
		echo '----------------------------------------------------------'; \
		echo '[ERROR] One or more containers failed verification.'; \
		exit 1; \
	else \
		echo '----------------------------------------------------------'; \
		echo '[SUCCESS] All 12 containers are valid and ready!'; \
	fi

## clean-tmp: Remove temporary Apptainer build and cache directory (.apptainer_tmp)
clean-tmp:
	@echo 'Cleaning temporary build/cache directory ($(TMP_DIR))...'
	@rm -rf $(TMP_DIR)

## lint: Run all static analysis and linting checks (shellcheck, bash syntax, def syntax, python)
lint: lint-bash lint-shellcheck lint-defs lint-python

## lint-bash: Validate bash syntax of pipeline shell scripts
lint-bash:
	bash -n run_metagenomics_pipeline.sh

## lint-shellcheck: Run ShellCheck static analysis on pipeline shell scripts
lint-shellcheck:
	shellcheck run_metagenomics_pipeline.sh

## lint-defs: Verify Apptainer/Singularity definition file syntax
lint-defs:
	bash scripts/check_def_syntax.sh

## lint-python: Verify Python compilation of scripts and tests
lint-python:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -B -c 'import ast, pathlib, sys; [compile(ast.parse(pathlib.Path(p).read_bytes(), filename=p), p, "exec", dont_inherit=True) for p in sys.argv[1:]]' scripts/*.py tests/*.py tests/*/*.py

## test-unit: Run pure unit test suite (isolated models, schema, functions)
test-unit:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest discover -s tests/unit -v

## test-integration: Run CLI integration test suite (argument parsing, plan/version CLI, checkpoint cycle)
test-integration:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest discover -s tests/integration -v
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.test_execution_checkpoint_cycle

## test-container: Alias for test-containers
test-container: test-containers

## test-disk-space: Run unit tests for disk space report manager
test-disk-space:
	@if [ -f tests/test_write_disk_space_report.py ]; then PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.test_write_disk_space_report; else PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.unit.test_write_disk_space_report; fi

## test-error-record: Run unit tests for structured fatal error recording
test-error-record:
	@if [ -f tests/test_write_error_record.py ]; then PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.test_write_error_record; else echo "Skipping: tests/test_write_error_record.py not present"; fi

## test-benchmark-manifest: Run unit tests for benchmark manifest recording
test-benchmark-manifest:
	@if [ -f tests/test_write_benchmark_manifest.py ]; then PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.test_write_benchmark_manifest; else echo "Skipping: tests/test_write_benchmark_manifest.py not present"; fi

## test-inspect-versions: Run unit tests for version and runtime inspector
test-inspect-versions:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.test_inspect_versions

## test-execution-plan: Run unit tests for execution plan
test-execution-plan:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.test_execution_plan

## test-checkpoint-cycle: Run end-to-end execution, identity, and checkpoint reuse stub tests
test-checkpoint-cycle:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.test_execution_checkpoint_cycle

## test-p0b: Run focused P0-B execution, identity, container policy, and checkpoint cycle test suite
test-p0b:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -B -m unittest -v tests.test_execution_checkpoint_cycle

## test-f05: Run focused F-05 and F-05B resource resolution, mode parity, and cgroup tests
test-f05:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -B -m unittest -v tests.test_execution_checkpoint_cycle.TestF05UnitTests tests.test_execution_checkpoint_cycle.TestF05ModeParity tests.test_execution_checkpoint_cycle.TestF05CheckpointCycle tests.test_execution_checkpoint_cycle.TestF05ReadOnly tests.test_execution_checkpoint_cycle.TestF05CgroupAndScheduler tests.test_execution_checkpoint_cycle.TestF05BExactOutcomes tests.test_execution_checkpoint_cycle.TestF05BCornerCases tests.test_execution_checkpoint_cycle.TestF05CFinalMinimumSub1GiB

## test-f05b: Run focused F-05B hard-limit, multi-candidate detection, and precedence tests
test-f05b:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -B -m unittest -v tests.test_execution_checkpoint_cycle.TestF05BExactOutcomes tests.test_execution_checkpoint_cycle.TestF05BCornerCases tests.test_execution_checkpoint_cycle.TestF05ModeParity tests.test_execution_checkpoint_cycle.TestF05CgroupAndScheduler tests.test_execution_checkpoint_cycle.TestF05CFinalMinimumSub1GiB

## test-f06a: Run focused F-06A BAM manifest parsing, fingerprint, Bash adapter, transport, mode-parity, and checkpoint tests
test-f06a:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -B -m unittest -v \
		tests.test_external_input_fingerprints.TestBamManifestParsing \
		tests.test_external_input_fingerprints.TestBamManifestFingerprint \
		tests.test_external_input_fingerprints.TestBamManifestBashAdapter \
		tests.test_external_input_fingerprints.TestBamManifestModeParity \
		tests.test_external_input_fingerprints.TestBamManifestCheckpointCycle \
		tests.test_external_input_fingerprints.TestF06SBamAdapterAndTransport

## test-f06b: Run focused F-06B external bins discovery, FASTA validator, Bash adapter, cache materialization, invalid-lifecycle, mode-parity, checkpoint, and concurrency tests
test-f06b:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -B -m unittest -v \
		tests.test_external_input_fingerprints.TestExternalBinsDiscovery \
		tests.test_external_input_fingerprints.TestExternalBinsFastaContract \
		tests.test_external_input_fingerprints.TestExternalBinsFingerprint \
		tests.test_external_input_fingerprints.TestExternalBinsBashAdapter \
		tests.test_external_input_fingerprints.TestExternalBinsModeParity \
		tests.test_external_input_fingerprints.TestExternalBinsCheckpointCycle \
		tests.test_external_input_fingerprints.TestF06SBinsCacheAndMaterialization \
		tests.test_external_input_fingerprints.TestF06SInvalidExternalInputLifecycle \
		tests.test_external_input_fingerprints.TestF06SHardeningAndGraph.test_fasta_rejects_nbsp_and_unicode_whitespace_allows_ascii \
		tests.test_external_input_fingerprints.TestF06TCacheTransactions \
		tests.test_external_input_fingerprints.TestF06UConcurrencyAndValidation \
		tests.test_external_input_fingerprints.TestF06VRunLockAndGenerationLeases \
		tests.test_external_input_fingerprints.TestF06WCheckpointLeaseAndSignals

## test-f06c: Run focused F-06C ownership, invalid-lifecycle, deferred-materialization, 04_mapping, read-only, hardening, concurrency, and performance tests
test-f06c:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -B -m unittest -v \
		tests.test_external_input_fingerprints.TestExternalInputGraphOwnership \
		tests.test_external_input_fingerprints.TestExternalInputReadOnly \
		tests.test_external_input_fingerprints.TestExternalInputPerformanceContract \
		tests.test_external_input_fingerprints.TestF06SInvalidExternalInputLifecycle \
		tests.test_external_input_fingerprints.TestF06SBinsCacheAndMaterialization.test_no_premature_materialization_when_blocked_downstream \
		tests.test_external_input_fingerprints.TestF06SBinsCacheAndMaterialization.test_normalized_destination_collision_rejected_before_materialization \
		tests.test_external_input_fingerprints.TestF06SHardeningAndGraph \
		tests.test_external_input_fingerprints.TestF06TCacheTransactions \
		tests.test_external_input_fingerprints.TestF06UConcurrencyAndValidation \
		tests.test_external_input_fingerprints.TestF06VRunLockAndGenerationLeases \
		tests.test_external_input_fingerprints.TestF06WCheckpointLeaseAndSignals

## test-f06: Run complete F-06 external composite input fingerprinting suite
test-f06:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -B -m unittest -v tests.test_external_input_fingerprints

## test-f08: Run focused F-08 stage-graph, applicability, and execution-range contract suite
test-f08:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -B -m unittest -v tests.test_f08_stage_graph

## test-f09a: Run focused F-09A declarative output-ownership registry and read-only cleanup planning tests
test-f09a:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -B -m unittest -v tests.test_f09_output_registry

## test-f09b: Run focused F-09B isolated staging, staged validation, recoverable publication, and checkpoint ordering tests
test-f09b:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v \
		tests.test_f09_staging_publication

.PHONY: test-f09c

## test-f09c: Run focused F-09C ownership-aware executable cleanup and safe restart tests
test-f09c:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v \
		tests.test_f09_cleanup_restart

.PHONY: test-f09d

## test-f09d: Run focused F-09D empty-result policies, marker validation, and applicability tests
test-f09d:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v \
		tests.test_f09_empty_result_policies

## test-cli-stabilization: Run CLI stabilization and baseline precedence tests
test-cli-stabilization:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.test_cli_stabilization

## test-config: Run configuration resolver and schema test suite
test-config:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.test_resolve_config

## test-output-directories: Run on-demand output directory materialization tests
test-output-directories:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.test_output_directories

## test: Run unit, integration, plan, output-directory, and smoke test suites
test: test-unit test-integration test-execution-plan test-output-directories test-smoke

## test-dry-run: Check Bash syntax and execute a pipeline dry-run (--dry-run)
test-dry-run:
	@case "$(RUN_MAPPING)" in true|false) ;; *) echo '[ERROR] RUN_MAPPING must be true or false.'; exit 1 ;; esac
	@case $(call shell_quote,$(COMEBIN_DEVICE)) in \
	  cpu|cuda) ;; \
	  cuda:*) device_index=$(call shell_quote,$(patsubst cuda:%,%,$(COMEBIN_DEVICE))); \
	    case "$$device_index" in ''|*[!0-9]*) echo '[ERROR] COMEBIN_DEVICE must be cpu, cuda, or cuda:N with N a non-negative integer.'; exit 1 ;; esac ;; \
	  *) echo '[ERROR] COMEBIN_DEVICE must be cpu, cuda, or cuda:N with N a non-negative integer.'; exit 1 ;; \
	esac
	@case $(call shell_quote,$(COMEBIN_SEED)) in ''|*[!0-9]*) echo '[ERROR] COMEBIN_SEED must be a non-negative integer.'; exit 1 ;; esac
	@LC_ALL=C awk -v value=$(call shell_quote,$(MIN_COMPLETENESS)) 'BEGIN { if (value !~ /^[0-9]+([.][0-9]+)?$$/ || value < 0 || value > 100) exit 1 }' || { echo '[ERROR] MIN_COMPLETENESS must be a number between 0 and 100.'; exit 1; }
	@LC_ALL=C awk -v value=$(call shell_quote,$(MAX_CONTAMINATION)) 'BEGIN { if (value !~ /^[0-9]+([.][0-9]+)?$$/ || value < 0 || value > 100) exit 1 }' || { echo '[ERROR] MAX_CONTAMINATION must be a number between 0 and 100.'; exit 1; }
	bash -n $(PIPELINE)
	bash $(PIPELINE) \
	  $(READ_INPUT_ARGS) \
	  --profile "$(PROFILE)" \
	  $(ASSEMBLY_ARGS) \
	  $(MEGAHIT_ARGS) \
	  $(FASTP_STAGE_ARGS) \
	  $(KRAKEN2_ARGS) \
	  $(MAPPING_ARGS) \
	  --binners "$(BINNERS)" \
	  $(COMEBIN_ARGS) \
	  $(MAG_FILTER_ARGS) \
	  $(VAMB_ARGS) \
	  --refinement-mode "$(REFINEMENT_MODE)" \
	  --bins-source "$(BINS_SOURCE)" \
	  $(BINNING_ARGS) \
	  $(BINS_DIR_ARGS) \
	  $(REASSEMBLY_ARGS) \
	  $(CHECKM2_ARGS) \
	  $(MAG_FILTERING_ARGS) \
	  $(GTDBTK_ARGS) \
	  $(COVERM_ARGS) \
	  $(SUMMARY_ARGS) \
	  $(FASTP_ARGS) \
	  $(BAM_ARGS) \
	  $(FORCE_STAGE_ARGS) \
	  $(START_FROM_ARGS) \
	  $(STOP_AFTER_ARGS) \
	  $(RESTART_FROM_ARGS) \
	  $(TMPDIR_ARGS) \
	  $(KEEP_TEMPORARY_ARGS) \
	  $(CONFIG_ARGS) \
	  $(DATABASE_ARGS) \
	  --outdir "$(OUTDIR)" \
	  --dry-run

## clean: Remove all generated .sif containers and temp files
clean: clean-tmp
	rm -rf $(SIF_DIR)/*.sif

## help: Show available Makefile commands
help:
	@echo 'Usage: make <target>'
	@echo ''
	@echo 'Available targets:'
	@grep -E '^## ' $(MAKEFILE_LIST) | sed 's/## /  /'
	@echo ''
	@echo 'Example:'
	@echo '  make test-dry-run \'
	@echo '    PROFILE=full READS_DIR=/data/raw_reads \'
	@echo '    KRAKEN2_DB=/databases/kraken2 \'
	@echo '    CHECKM2_DB=/databases/checkm2/uniref100.KO.1.dmnd \'
	@echo '    GTDBTK_DATA_PATH=/databases/gtdbtk'
	@echo ''
	@echo 'External assembly (explicitly disable MEGAHIT):'
	@echo '  make test-dry-run PROFILE=assembly RUN_MEGAHIT=no \'
	@echo '    ASSEMBLY_IN=/data/assembly/final.contigs.fa CLEAN_READS_DIR=/data/clean_reads'
	@echo ''
	@echo 'Binner selection dry-runs:'
	@echo '  make test-dry-run PROFILE=assembly BINNERS=vamb CLEAN_READS_DIR=/data/clean_reads'
	@echo '  make test-dry-run PROFILE=assembly BINNERS=vamb CLEAN_READS_DIR=/data/clean_reads  # binsplitting disabled by default'
	@echo '  make test-dry-run PROFILE=assembly BINNERS=vamb VAMB_BINSPLIT_SEPARATOR=C CLEAN_READS_DIR=/data/clean_reads'
	@echo '  make test-dry-run PROFILE=assembly BINNERS=metabinner CLEAN_READS_DIR=/data/clean_reads'
	@echo '  make test-dry-run PROFILE=assembly BINNERS=comebin CLEAN_READS_DIR=/data/clean_reads'
	@echo '  CPU:'
	@echo '  make test-dry-run \'
	@echo '    BINNERS=comebin \'
	@echo '    COMEBIN_DEVICE=cpu'
	@echo '  CUDA:'
	@echo '  make test-dry-run \'
	@echo '    BINNERS=comebin \'
	@echo '    COMEBIN_DEVICE=cuda:0'
	@echo '  make test-dry-run PROFILE=assembly BINNERS=vamb,metabinner REFINEMENT_MODE=auto BINS_SOURCE=auto CLEAN_READS_DIR=/data/clean_reads'
	@echo '  make test-dry-run PROFILE=assembly BINNERS=vamb,metabinner,comebin REFINEMENT_MODE=auto BINS_SOURCE=auto CLEAN_READS_DIR=/data/clean_reads'
	@echo '  make test-dry-run PROFILE=assembly BINNERS=vamb,comebin REFINEMENT_MODE=never BINS_SOURCE=comebin CLEAN_READS_DIR=/data/clean_reads'
	@echo '  make test-dry-run PROFILE=custom RUN_FASTP=no RUN_KRAKEN2=no RUN_MEGAHIT=no RUN_MAPPING=no RUN_BINNING=no RUN_CHECKM2=no RUN_MAG_FILTERING=no RUN_GTDBTK=no RUN_COVERM=no RUN_SUMMARY=no'
	@echo ''
	@echo 'External coverage and selective resume:'
	@echo '  make test-dry-run PROFILE=assembly CLEAN_READS_DIR=/data/clean_reads'
	@echo '  make test-dry-run PROFILE=assembly RUN_MAPPING=false BAM_DIR=/data/bams BINNERS=comebin'
	@echo '  make test-dry-run PROFILE=assembly RUN_MAPPING=false JGI_DEPTH_FILE=/data/depth.txt BINNERS=vamb'
	@echo '  make test-dry-run PROFILE=assembly RUN_MAPPING=false JGI_DEPTH_FILE=/data/depth.txt BINNERS=vamb FORCE_STAGE=vamb'
	@echo '  make test-dry-run PROFILE=assembly RUN_MAPPING=false BAM_MANIFEST=/data/bams.tsv BINNERS=comebin RESTART_FROM=comebin'

## test-smoke: Run smoke test suite (end-to-end plan and dry-run with smoke fixtures)
test-smoke:
	PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v tests.smoke.test_smoke

## test-all: Run all 5 test layers (lint, unit, integration, container, smoke)
test-all: lint test-unit test-integration test-containers test-smoke
