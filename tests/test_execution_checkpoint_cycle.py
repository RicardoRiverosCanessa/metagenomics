#!/usr/bin/env python3
"""End-to-end execution, identity resolution, precondition, and checkpoint reuse tests using stub tools."""

import gzip
import hashlib
import json
import os
import stat
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from typing import Dict, List, Optional

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

SCRIPT_PATH = REPO_ROOT / "run_metagenomics_pipeline.sh"

# Focused stage disable flags so only 01_fastp, 03_kraken2, and 02_megahit are active by default.
DISABLE_MAG_BRANCH_FLAGS: List[str] = [
    "--no-mapping",
    "--no-binning",
    "--no-reassembly",
    "--no-checkm2",
    "--no-mag-filtering",
    "--no-gtdbtk",
    "--no-coverm",
    "--no-summary",
]


def _write_executable(path: Path, content: str) -> None:
    path.write_text(content, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def _write_gzip_fastq(path: Path, sample_tag: str, extra_records: int = 0) -> None:
    lines: List[str] = []
    seq = "ACGT" * 25  # 100 bp
    qual = "I" * 100
    for idx in range(2 + extra_records):
        lines.append(f"@{sample_tag}_read_{idx + 1}")
        lines.append(seq)
        lines.append("+")
        lines.append(qual)
    payload = ("\n".join(lines) + "\n").encode("utf-8")
    path.write_bytes(gzip.compress(payload, mtime=0))


def _parse_kv_manifest(path: Path) -> Dict[str, str]:
    result: Dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            key, val = line.split("=", 1)
            result[key] = val
    return result


def _parse_tsv_rows(path: Path) -> List[Dict[str, str]]:
    lines = [ln for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if not lines:
        return []
    headers = lines[0].split("\t")
    rows: List[Dict[str, str]] = []
    for line in lines[1:]:
        cols = line.split("\t")
        rows.append(dict(zip(headers, cols)))
    return rows


class StubPipelineFixture:
    """Isolated temporary workspace with synthetic reads, fake Kraken2 DB, fake conda prefix, and stub tools."""

    def __init__(self, root: Path) -> None:
        self.root = root
        self.reads_dir = root / "raw_reads"
        self.kraken_db = root / "fake_kraken2_db"
        self.conda_prefix = root / "fake_conda_prefix"
        self.vamb_prefix = root / "fake_vamb_prefix"
        self.comebin_prefix = root / "fake_comebin_prefix"
        self.checkm2_prefix = root / "fake_checkm2_prefix"
        self.comebin_site_packages = root / "comebin_site_packages"
        self.checkm2_db_dir = root / "fake_checkm2_db"
        self.checkm2_db = self.checkm2_db_dir / "uniref100.KO.1.dmnd"
        self.vamb_config_json = root / "vamb_stub.json"
        self.stub_bin = root / "stub_bin"
        self.empty_sif_dir = root / "empty_sif_dir"
        self.sif_dir = root / "sif_images"
        self.tmpdir = root / "pipeline_tmp"
        self.outdir = root / "outdir"
        self.stub_log = root / "stub_invocations.log"
        self.apptainer_exec_log = root / "apptainer_exec.log"
        self.apptainer_pull_log = root / "apptainer_pull.log"

        for d in (
            self.reads_dir,
            self.kraken_db,
            self.conda_prefix / "conda-meta",
            self.vamb_prefix / "conda-meta",
            self.comebin_prefix / "conda-meta",
            self.checkm2_prefix / "conda-meta",
            self.comebin_site_packages,
            self.checkm2_db_dir,
            self.stub_bin,
            self.empty_sif_dir,
            self.sif_dir,
            self.tmpdir,
        ):
            d.mkdir(parents=True, exist_ok=True)

        self.write_reads(extra_records=0)
        self.write_kraken_db(version="stub-kraken-db-1.0", hash_payload=b"KRAKEN2_HASH_V1\n")
        self.write_checkm2_db(payload=b"CHECKM2_DMND_V1\n")
        self.write_vamb_config(min_contig="2000", threads="8", ver="4.1.3")
        self.write_conda_meta(pkg_version="1.0.0", build="stub_0", prefix=self.conda_prefix)
        self.write_conda_meta(pkg_version="4.1.3", build="vamb_0", prefix=self.vamb_prefix, pkg_name="vamb")
        self.write_conda_meta(pkg_version="1.0.4", build="comebin_0", prefix=self.comebin_prefix, pkg_name="comebin")
        self.write_conda_meta(pkg_version="1.0.2", build="checkm2_0", prefix=self.checkm2_prefix, pkg_name="checkm2")
        self.setup_comebin_environment()
        self.install_stubs(fastp_ver="0.23.4", megahit_ver="1.2.9", kraken2_ver="2.1.3", bracken_ver="2.9")
        self.install_apptainer_stub()
        self.write_sif_images(("fastp.sif", "megahit.sif", "kraken2_bracken.sif"))
        self.clear_stub_log()

    def write_reads(self, extra_records: int = 0) -> None:
        r1 = self.reads_dir / "sample1_R1.fastq.gz"
        r2 = self.reads_dir / "sample1_R2.fastq.gz"
        _write_gzip_fastq(r1, "sample1_R1", extra_records=extra_records)
        _write_gzip_fastq(r2, "sample1_R2", extra_records=extra_records)
        if extra_records > 0:
            # Ensure deterministic mtime shift even on coarse filesystems
            now_ns = time.time_ns() + 5_000_000_000
            os.utime(r1, ns=(now_ns, now_ns))
            os.utime(r2, ns=(now_ns, now_ns))

    def write_kraken_db(self, version: str, hash_payload: bytes) -> None:
        (self.kraken_db / "hash.k2d").write_bytes(hash_payload)
        (self.kraken_db / "opts.k2d").write_bytes(b"OPTS_V1\n")
        (self.kraken_db / "taxo.k2d").write_bytes(b"TAXO_V1\n")
        (self.kraken_db / "VERSION").write_text(f"{version}\n", encoding="utf-8")

    def expected_kraken_db_fingerprint(self) -> str:
        rows = []
        for rel in ("hash.k2d", "opts.k2d", "taxo.k2d"):
            st = (self.kraken_db / rel).stat()
            rows.append(f"{rel}\t{st.st_size}\t{st.st_mtime_ns}")
        rows.sort(key=lambda s: s.encode("utf-8"))
        return hashlib.sha256(("\n".join(rows) + "\n").encode("utf-8")).hexdigest()

    def write_conda_meta(
        self,
        pkg_version: str = "1.0.0",
        build: str = "stub_0",
        prefix: Optional[Path] = None,
        pkg_name: str = "metanexus-stub-tools",
    ) -> None:
        target_prefix = prefix or self.conda_prefix
        meta = {
            "name": pkg_name,
            "version": pkg_version,
            "build": build,
            "channel": "conda-forge",
        }
        meta_dir = target_prefix / "conda-meta"
        meta_dir.mkdir(parents=True, exist_ok=True)
        meta_path = meta_dir / f"{pkg_name.replace('-', '_')}.json"
        meta_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
        now_ns = time.time_ns() + 2_000_000_000
        os.utime(meta_path, ns=(now_ns, now_ns))

    def write_checkm2_db(self, payload: bytes = b"CHECKM2_DMND_V1\n") -> None:
        self.checkm2_db.parent.mkdir(parents=True, exist_ok=True)
        self.checkm2_db.write_bytes(payload)

    def write_vamb_config(self, min_contig: str = "2000", threads: str = "8", ver: str = "4.1.3") -> None:
        data = {"min_contig": min_contig, "threads": threads, "version": ver}
        self.vamb_config_json.write_text(json.dumps(data) + "\n", encoding="utf-8")

    def setup_comebin_environment(self) -> None:
        torch_dir = self.comebin_site_packages / "torch"
        torch_dir.mkdir(parents=True, exist_ok=True)
        (torch_dir / "__init__.py").write_text("""import os
__version__ = os.environ.get("COMEBIN_STUB_TORCH_VERSION", "2.1.2")
class _version:
    cuda = os.environ.get("COMEBIN_STUB_CUDA_BUILD", "none")
version = _version()
class _cuda:
    @staticmethod
    def is_available():
        return os.environ.get("COMEBIN_STUB_CUDA_AVAILABLE", "false") == "true"
    @staticmethod
    def device_count():
        return int(os.environ.get("COMEBIN_STUB_CUDA_DEVICE_COUNT", "0"))
cuda = _cuda()
def tensor(*args, **kwargs):
    return None
""", encoding="utf-8")
        tb_dir = torch_dir / "utils" / "tensorboard"
        tb_dir.mkdir(parents=True, exist_ok=True)
        (torch_dir / "utils" / "__init__.py").write_text("", encoding="utf-8")
        (tb_dir / "__init__.py").write_text("class SummaryWriter: pass\n", encoding="utf-8")

        for mod in ("Bio", "click", "hnswlib", "igraph", "leidenalg", "numpy", "pandas", "sklearn", "tensorboard", "yaml"):
            d = self.comebin_site_packages / mod
            d.mkdir(parents=True, exist_ok=True)
            (d / "__init__.py").write_text("", encoding="utf-8")

        for sibling in ("cluster.py", "simclr.py", "train_CLmodel.py", "utils.py"):
            (self.stub_bin / sibling).write_text("", encoding="utf-8")

    def install_stubs(
        self,
        fastp_ver: str = "0.23.4",
        megahit_ver: str = "1.2.9",
        kraken2_ver: str = "2.1.3",
        bracken_ver: str = "2.9",
    ) -> None:
        _write_executable(
            self.stub_bin / "mamba",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" ]]; then
    echo "mamba 1.5.8"
    exit 0
fi
if [[ "${{1:-}}" == "env" && "${{2:-}}" == "list" ]]; then
    printf '# conda environments:\\n'
    printf 'base                  *  %s\\n' "{self.conda_prefix}"
    printf 'vamb                     %s\\n' "{self.vamb_prefix}"
    printf 'comebin_env              %s\\n' "{self.comebin_prefix}"
    printf 'checkm2_env              %s\\n' "{self.checkm2_prefix}"
    exit 0
fi
if [[ "${{1:-}}" == "run" && "${{2:-}}" == "-n" ]]; then
    env_name="$3"
    shift 3
    case "${{env_name}}" in
        vamb)
            export CONDA_PREFIX="{self.vamb_prefix}"
            ;;
        comebin_env)
            export CONDA_PREFIX="{self.comebin_prefix}"
            export PYTHONPATH="{self.comebin_site_packages}:${{PYTHONPATH:-}}"
            ;;
        checkm2_env)
            export CONDA_PREFIX="{self.checkm2_prefix}"
            ;;
        *)
            export CONDA_PREFIX="{self.conda_prefix}"
            ;;
    esac
    exec "$@"
fi
exit 0
""",
        )

        _write_executable(
            self.stub_bin / "python",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "-c" && "${{2:-}}" == *"import sys; print(sys.prefix)"* ]]; then
    echo "${{CONDA_PREFIX:-{self.conda_prefix}}}"
    exit 0
fi
exec python3 "$@"
""",
        )

        _write_executable(
            self.stub_bin / "fastp",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" || "${{1:-}}" == "-v" ]]; then
    echo "fastp {fastp_ver}"
    exit 0
fi
echo "fastp" >> "${{STUB_INVOCATION_LOG}}"
in_r1=""
in_r2=""
out_r1=""
out_r2=""
html=""
json=""
while (( $# > 0 )); do
    case "$1" in
        -i) in_r1="$2"; shift 2 ;;
        -I) in_r2="$2"; shift 2 ;;
        -o) out_r1="$2"; shift 2 ;;
        -O) out_r2="$2"; shift 2 ;;
        -h) html="$2"; shift 2 ;;
        -j) json="$2"; shift 2 ;;
        *) shift ;;
    esac
done
mkdir -p "$(dirname "${{out_r1}}")" "$(dirname "${{html}}")" "$(dirname "${{json}}")"
cp "${{in_r1}}" "${{out_r1}}"
cp "${{in_r2}}" "${{out_r2}}"
printf '<html><body>stub fastp</body></html>\\n' > "${{html}}"
printf '{{"summary": {{"after_filtering": {{"total_reads": 4}}}}}}\\n' > "${{json}}"
""",
        )

        _write_executable(
            self.stub_bin / "megahit",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" || "${{1:-}}" == "-v" ]]; then
    echo "MEGAHIT v{megahit_ver}"
    exit 0
fi
echo "megahit" >> "${{STUB_INVOCATION_LOG}}"
out_dir=""
while (( $# > 0 )); do
    case "$1" in
        -o|--out-dir) out_dir="$2"; shift 2 ;;
        *) shift ;;
    esac
done
mkdir -p "${{out_dir}}"
python3 - "${{out_dir}}/final.contigs.fa" <<'PY'
import sys
with open(sys.argv[1], "w", encoding="utf-8") as fh:
    fh.write(">sample1Ck141_1 flag=1 multi=2.0000 len=2400\\n")
    fh.write(("ACGT" * 600) + "\\n")
PY
""",
        )

        _write_executable(
            self.stub_bin / "kraken2",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "--version" || "${{1:-}}" == "-v" ]]; then
    echo "Kraken version {kraken2_ver}"
    exit 0
fi
echo "kraken2" >> "${{STUB_INVOCATION_LOG}}"
out_file=""
rep_file=""
while (( $# > 0 )); do
    case "$1" in
        --output) out_file="$2"; shift 2 ;;
        --report) rep_file="$2"; shift 2 ;;
        --paired) shift 3 ;;
        --db|--threads) shift 2 ;;
        *) shift ;;
    esac
done
mkdir -p "$(dirname "${{out_file}}")" "$(dirname "${{rep_file}}")"
printf 'C\\tread_1\\t562\\t100\\t562:66\\n' > "${{out_file}}"
printf '100.00\\t2\\t2\\tS\\t562\\tEscherichia coli\\n' > "${{rep_file}}"
""",
        )

        _write_executable(
            self.stub_bin / "bracken",
            f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "-v" || "${{1:-}}" == "--version" ]]; then
    echo "Bracken v{bracken_ver}"
    exit 0
fi
echo "bracken" >> "${{STUB_INVOCATION_LOG}}"
out_file=""
while (( $# > 0 )); do
    case "$1" in
        -o) out_file="$2"; shift 2 ;;
        -d|-i|-r|-l|-t) shift 2 ;;
        *) shift ;;
    esac
done
mkdir -p "$(dirname "${{out_file}}")"
printf 'name\\ttaxonomy_id\\ttaxonomy_lvl\\tkraken_assigned_reads\\tadded_reads\\tnew_est_reads\\tfraction_total_reads\\nEscherichia coli\\t562\\tS\\t2\\t0\\t2\\t1.00000\\n' > "${{out_file}}"
""",
        )

        _write_executable(
            self.stub_bin / "bowtie2-build",
            """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then
    echo "bowtie2-build version 2.5.4"
    exit 0
fi
echo "bowtie2-build" >> "${STUB_INVOCATION_LOG}"
idx="${@: -1}"
mkdir -p "$(dirname "${idx}")"
touch "${idx}.1.bt2"
exit 0
""",
        )

        _write_executable(
            self.stub_bin / "bowtie2",
            """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then
    echo "bowtie2-align-s version 2.5.4"
    exit 0
fi
echo "bowtie2" >> "${STUB_INVOCATION_LOG}"
read_seq="$(python3 -c 'print("ACGT" * 25)')"
read_qual="$(python3 -c 'print("I" * 100)')"
printf '@HD\\tVN:1.6\\tSO:coordinate\\n@SQ\\tSN:sample1Ck141_1\\tLN:2400\\nsample1_read_1\\t0\\tsample1Ck141_1\\t1\\t60\\t100M\\t*\\t0\\t0\\t%s\\t%s\\n' "${read_seq}" "${read_qual}"
exit 0
""",
        )

        _write_executable(
            self.stub_bin / "samtools",
            """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then
    echo "samtools 1.20"
    exit 0
fi
echo "samtools" >> "${STUB_INVOCATION_LOG}"
case "${1:-}" in
    view)
        cat >/dev/null || true
        exit 0
        ;;
    sort)
        out_bam=""
        while (( $# > 0 )); do
            case "$1" in
                -o) out_bam="$2"; shift 2 ;;
                *) shift ;;
            esac
        done
        mkdir -p "$(dirname "${out_bam}")"
        cat >/dev/null || true
        python3 - "${out_bam}" <<'PY_STUB_BAM'
import struct, sys, zlib
hdr_text = b"@HD\\tVN:1.6\\tSO:coordinate\\n@SQ\\tSN:sample1Ck141_1\\tLN:2400\\n"
ref_name = b"sample1Ck141_1\\x00"
payload = (
    b"BAM\\x01"
    + struct.pack("<i", len(hdr_text))
    + hdr_text
    + struct.pack("<ii", 1, len(ref_name))
    + ref_name
    + struct.pack("<i", 2400)
)
comp = zlib.compressobj(level=6, wbits=-zlib.MAX_WBITS)
cdata = comp.compress(payload) + comp.flush()
xlen = 6
bsize = 12 + xlen + len(cdata) + 8 - 1
block = (
    struct.pack("<BBBBIBBHBBHH", 0x1F, 0x8B, 8, 4, 0, 0, 255, xlen, 66, 67, 2, bsize)
    + cdata
    + struct.pack("<II", zlib.crc32(payload) & 0xFFFFFFFF, len(payload))
)
eof_marker = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
with open(sys.argv[1], "wb") as fh:
    fh.write(block + eof_marker)
PY_STUB_BAM
        exit 0
        ;;
    index)
        target="${@: -1}"
        python3 - "${target}.bai" <<'PY_STUB_BAI'
import struct, sys
with open(sys.argv[1], "wb") as fh:
    fh.write(b"BAI\\x01" + struct.pack("<iiiQ", 1, 0, 0, 0))
PY_STUB_BAI
        exit 0
        ;;
    quickcheck)
        exit 0
        ;;
    *)
        exit 0
        ;;
esac
""",
        )

        _write_executable(
            self.stub_bin / "jgi_summarize_bam_contig_depths",
            """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then
    echo "jgi_summarize_bam_contig_depths 2.15"
    exit 0
fi
echo "jgi_summarize_bam_contig_depths" >> "${STUB_INVOCATION_LOG}"
out_depth=""
while (( $# > 0 )); do
    case "$1" in
        --outputDepth) out_depth="$2"; shift 2 ;;
        *) shift ;;
    esac
done
mkdir -p "$(dirname "${out_depth}")"
printf 'contigName\\tcontigLen\\ttotalAvgDepth\\tsample1_sorted.bam\\tsample1_sorted.bam-var\\nsample1Ck141_1\\t2400\\t12.5\\t12.5\\t1.1\\n' > "${out_depth}"
exit 0
""",
        )

        _write_executable(
            self.stub_bin / "vamb",
            f"""#!/usr/bin/env bash
set -euo pipefail
vamb_cfg="{self.vamb_config_json}"
min_c="2000"
th="8"
ver="4.1.3"
if [[ -f "${{vamb_cfg}}" ]]; then
    cfg_vals="$(python3 - "${{vamb_cfg}}" <<'PYCFG'
import json, sys
with open(sys.argv[1], encoding="utf-8") as fh:
    data = json.load(fh)
print("\\t".join((str(data.get("min_contig", "2000")), str(data.get("threads", "8")), str(data.get("version", "4.1.3")))))
PYCFG
)"
    IFS=$'\\t' read -r min_c th ver <<< "${{cfg_vals}}"
fi

if [[ "${{1:-}}" == "--version" ]]; then
    echo "Vamb ${{ver}}"
    exit 0
fi
if [[ "${{1:-}}" == "bin" && "${{2:-}}" == "default" && "${{3:-}}" == "--help" ]]; then
    cat <<EOF
Vamb ${{ver}} - Variational Autoencoders for Metagenomic Binning
Usage: vamb bin default [options]
  -m [${{min_c}}] Minimum contig length
  -p [${{th}}] Number of threads
  --minfasta Minimum bin size to output as fasta
EOF
    exit 0
fi
echo "vamb" >> "${{STUB_INVOCATION_LOG}}"
outdir=""
while (( $# > 0 )); do
    case "$1" in
        --outdir) outdir="$2"; shift 2 ;;
        *) shift ;;
    esac
done
mkdir -p "${{outdir}}/bins"
python3 - "${{outdir}}/bins/bin_1.fna" <<'PY'
import sys
with open(sys.argv[1], "w", encoding="utf-8") as fh:
    fh.write(">sample1Ck141_1\\n")
    fh.write(("ACGT" * 600) + "\\n")
PY
exit 0
""",
        )

        _write_executable(
            self.stub_bin / "run_comebin.sh",
            """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    cat <<EOF
COMEBin: Contig-level Metagenomic Binning
Usage: run_comebin.sh [options]
  -a contigs.fa
  -o outdir
  -p bams_dir
  -s seed
  -t threads
  -d device (cpu/cuda)
EOF
    exit 0
fi
if [[ "${1:-}" == "-V" || "${1:-}" == "--version" ]]; then
    echo "COMEBin version: 1.0.4"
    exit 0
fi
echo "comebin" >> "${STUB_INVOCATION_LOG}"
outdir=""
while (( $# > 0 )); do
    case "$1" in
        -o) outdir="$2"; shift 2 ;;
        *) shift ;;
    esac
done
mkdir -p "${outdir}/comebin_res/comebin_res_bins"
python3 - "${outdir}/comebin_res/comebin_res_bins/bin_1.fa" <<'PY'
import sys
with open(sys.argv[1], "w", encoding="utf-8") as fh:
    fh.write(">sample1Ck141_1\\n")
    fh.write(("ACGT" * 600) + "\\n")
PY
exit 0
""",
        )

        _write_executable(
            self.stub_bin / "checkm2",
            """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then
    echo "checkm2: version 1.0.2"
    exit 0
fi
echo "checkm2" >> "${STUB_INVOCATION_LOG}"
outdir=""
while (( $# > 0 )); do
    case "$1" in
        --output-directory) outdir="$2"; shift 2 ;;
        *) shift ;;
    esac
done
mkdir -p "${outdir}"
printf "Name\\tCompleteness\\tContamination\\nbin_1\\t95.5\\t1.2\\n" > "${outdir}/quality_report.tsv"
exit 0
""",
        )

    def install_apptainer_stub(self) -> None:
        _write_executable(
            self.stub_bin / "apptainer",
            f"""#!/usr/bin/env bash
set -euo pipefail
case "${{1:-}}" in
    --version|version)
        echo "apptainer version 1.3.0-stub"
        exit 0
        ;;
    pull)
        echo "PULL_ATTEMPTED:$*" >> "{self.apptainer_pull_log}"
        echo "[STUB-ERROR] apptainer pull must never be invoked by MetaNexus" >&2
        exit 99
        ;;
    inspect)
        echo "{{}}"
        exit 0
        ;;
    exec)
        shift
        while (( $# > 0 )); do
            case "$1" in
                --cleanenv|--nv|-e|--contain|--containall)
                    shift
                    ;;
                -B|--bind|--pwd|--home|-W|--workdir)
                    shift 2
                    ;;
                --bind=*|--pwd=*|--home=*|--workdir=*)
                    shift
                    ;;
                -*)
                    shift
                    ;;
                *)
                    break
                    ;;
            esac
        done
        sif_path="${{1:-}}"
        if [[ -z "${{sif_path}}" || ! -f "${{sif_path}}" || ! -r "${{sif_path}}" || ! -s "${{sif_path}}" ]]; then
            echo "[STUB-ERROR] Invalid or unreadable SIF image passed to apptainer exec: ${{sif_path}}" >&2
            exit 66
        fi
        shift
        export PATH="{self.stub_bin}:${{PATH}}"
        export STUB_INVOCATION_LOG="{self.stub_log}"
        echo "${{sif_path}}|$*" >> "{self.apptainer_exec_log}"
        exec "$@"
        ;;
    *)
        echo "[STUB-ERROR] Unsupported apptainer subcommand: ${{1:-}}" >&2
        exit 64
        ;;
esac
""",
        )

    def write_sif_image(self, sif_name: str, version_tag: str = "v1") -> Path:
        sif_path = self.sif_dir / sif_name
        payload = f"SIF_STUB_IMAGE|{sif_name}|{version_tag}\n".encode("utf-8")
        sif_path.write_bytes(payload)
        if version_tag != "v1":
            now_ns = time.time_ns() + 3_000_000_000
            os.utime(sif_path, ns=(now_ns, now_ns))
        return sif_path

    def write_sif_images(self, sif_names: tuple, version_tag: str = "v1") -> None:
        for name in sif_names:
            self.write_sif_image(name, version_tag=version_tag)

    def clear_stub_log(self) -> None:
        self.stub_log.write_text("", encoding="utf-8")
        self.apptainer_exec_log.write_text("", encoding="utf-8")
        self.apptainer_pull_log.write_text("", encoding="utf-8")

    def apptainer_exec_entries(self) -> List[str]:
        if not self.apptainer_exec_log.exists():
            return []
        return [ln.strip() for ln in self.apptainer_exec_log.read_text(encoding="utf-8").splitlines() if ln.strip()]

    def apptainer_pull_entries(self) -> List[str]:
        if not self.apptainer_pull_log.exists():
            return []
        return [ln.strip() for ln in self.apptainer_pull_log.read_text(encoding="utf-8").splitlines() if ln.strip()]

    def stub_invocations(self) -> List[str]:
        if not self.stub_log.exists():
            return []
        return [ln.strip() for ln in self.stub_log.read_text(encoding="utf-8").splitlines() if ln.strip()]

    def build_env(self, extra_env: Optional[Dict[str, str]] = None, path_override: Optional[str] = None) -> Dict[str, str]:
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        env["SIF_DIR"] = str(self.empty_sif_dir)
        env["CONDA_PREFIX"] = str(self.conda_prefix)
        env["CONDA_DEFAULT_ENV"] = "stub_env"
        env["STUB_INVOCATION_LOG"] = str(self.stub_log)
        env["TMPDIR"] = str(self.tmpdir)
        for db_var in ("KRAKEN2_DB", "CHECKM2_DB", "GTDBTK_DATA_PATH"):
            env.pop(db_var, None)
        if path_override is not None:
            env["PATH"] = path_override
        else:
            env["PATH"] = f"{self.stub_bin}:{env.get('PATH', '/usr/bin:/bin')}"
        if extra_env:
            env.update(extra_env)
        return env

    def run_cli(
        self,
        args: List[str],
        extra_env: Optional[Dict[str, str]] = None,
        path_override: Optional[str] = None,
    ) -> subprocess.CompletedProcess:
        return subprocess.run(
            ["bash", str(SCRIPT_PATH)] + args,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.root),
            env=self.build_env(extra_env=extra_env, path_override=path_override),
        )

    def base_exec_args(self, include_db: bool = True, outdir: Optional[Path] = None) -> List[str]:
        target_out = outdir or self.outdir
        args = [
            "--engine",
            "mamba",
            "--reads-dir",
            str(self.reads_dir),
            "--outdir",
            str(target_out),
            "--threads",
            "2",
            "--memory",
            "4",
            "--tmpdir",
            str(self.tmpdir),
        ]
        if include_db:
            args.extend(["--kraken2-db", str(self.kraken_db)])
        args.extend(DISABLE_MAG_BRANCH_FLAGS)
        return args

    def base_apptainer_args(
        self,
        include_db: bool = True,
        outdir: Optional[Path] = None,
        sif_dir: Optional[Path] = None,
    ) -> List[str]:
        target_out = outdir or self.outdir
        target_sif = sif_dir or self.sif_dir
        args = [
            "--engine",
            "apptainer",
            "--sif-dir",
            str(target_sif),
            "--reads-dir",
            str(self.reads_dir),
            "--outdir",
            str(target_out),
            "--threads",
            "2",
            "--memory",
            "4",
            "--tmpdir",
            str(self.tmpdir),
        ]
        if include_db:
            args.extend(["--kraken2-db", str(self.kraken_db)])
        args.extend(DISABLE_MAG_BRANCH_FLAGS)
        return args

    def base_vamb_args(
        self,
        outdir: Optional[Path] = None,
        checkm2_db: Optional[Path] = None,
    ) -> List[str]:
        target_out = outdir or self.outdir
        target_db = checkm2_db or self.checkm2_db
        return [
            "--engine",
            "mamba",
            "--reads-dir",
            str(self.reads_dir),
            "--outdir",
            str(target_out),
            "--threads",
            "2",
            "--memory",
            "4",
            "--tmpdir",
            str(self.tmpdir),
            "--binners",
            "vamb",
            "--checkm2-db",
            str(target_db),
            "--no-fastp",
            "--no-kraken2",
            "--no-reassembly",
            "--no-gtdbtk",
            "--no-coverm",
        ]

    def base_comebin_args(
        self,
        outdir: Optional[Path] = None,
        checkm2_db: Optional[Path] = None,
    ) -> List[str]:
        target_out = outdir or self.outdir
        target_db = checkm2_db or self.checkm2_db
        return [
            "--engine",
            "mamba",
            "--reads-dir",
            str(self.reads_dir),
            "--outdir",
            str(target_out),
            "--threads",
            "2",
            "--memory",
            "4",
            "--tmpdir",
            str(self.tmpdir),
            "--binners",
            "comebin",
            "--comebin-device",
            "cpu",
            "--checkm2-db",
            str(target_db),
            "--no-fastp",
            "--no-kraken2",
            "--no-reassembly",
            "--no-gtdbtk",
            "--no-coverm",
        ]


class TestExecutionCheckpointCycle(unittest.TestCase):
    """End-to-end verification of the repaired MetaNexus P0 runtime circuit."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_ckpt_cycle_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _plan_json(self, extra_args: Optional[List[str]] = None, include_db: bool = True, **run_kwargs) -> Dict:
        args = ["--plan", "--plan-format", "json"] + self.fx.base_exec_args(include_db=include_db)
        if extra_args:
            args.extend(extra_args)
        res = self.fx.run_cli(args, **run_kwargs)
        self.assertEqual(res.returncode, 0, f"--plan failed ({res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")
        return json.loads(res.stdout)

    @staticmethod
    def _stage_map(plan_doc: Dict) -> Dict[str, Dict]:
        return {s["stage_id"]: s for s in plan_doc["plan"]}

    def test_01_first_invocation_writes_checkpoints_products_and_inventories(self) -> None:
        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertTrue(plan_doc["executable"])
        for sid in ("01_fastp", "03_kraken2", "02_megahit"):
            self.assertEqual(stages[sid]["planned_action"], "run")
            self.assertEqual(stages[sid]["reason_code"], "checkpoint-missing")

        res = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res.returncode, 0, f"First run failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")

        # Each stub executes once on first run
        self.assertEqual(self.fx.stub_invocations(), ["fastp", "kraken2", "bracken", "megahit"])

        # Products exist
        self.assertTrue((self.fx.outdir / "01_qc" / "trimmed" / "sample1_R1.fastq.gz").is_file())
        self.assertTrue((self.fx.outdir / "03_kraken2" / "bracken_sample1.txt").is_file())
        self.assertTrue((self.fx.outdir / "02_assembly" / "final.contigs.fa").is_file())

        # Checkpoints exist and contain explicit external-input status + resolved identities
        for sid in ("01_fastp", "03_kraken2", "02_megahit"):
            self.assertTrue((self.fx.outdir / ".checkpoints" / f"{sid}.done").is_file())
            self.assertTrue((self.fx.outdir / ".checkpoints" / f"{sid}.config").is_file())

        fastp_cfg = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "01_fastp.config")
        self.assertEqual(fastp_cfg.get("external_input_status"), "resolved")
        self.assertRegex(fastp_cfg.get("external_input_fingerprint", ""), r"^[0-9a-f]{64}$")
        self.assertEqual(fastp_cfg.get("resource_fastp_version"), "0.23.4")
        self.assertEqual(fastp_cfg.get("runtime_fingerprint_method"), "conda-meta-v1")

        kraken_cfg = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "03_kraken2.config")
        expected_db_fp = self.fx.expected_kraken_db_fingerprint()
        self.assertEqual(kraken_cfg.get("external_input_status"), "none")
        self.assertEqual(kraken_cfg.get("external_input_fingerprint"), "")
        self.assertEqual(kraken_cfg.get("database_fingerprint"), expected_db_fp)
        self.assertEqual(kraken_cfg.get("database_release_or_version"), "stub-kraken-db-1.0")

        # Software and database inventories are non-empty and match resolved registries
        sw_rows = _parse_tsv_rows(self.fx.outdir / "logs" / "software_versions.tsv")
        db_rows = _parse_tsv_rows(self.fx.outdir / "logs" / "database_versions.tsv")
        self.assertGreaterEqual(len(sw_rows), 4)
        self.assertEqual(len(db_rows), 1)
        self.assertEqual(db_rows[0]["stage_id"], "03_kraken2")
        self.assertEqual(db_rows[0]["fingerprint"], expected_db_fp)
        self.assertEqual(db_rows[0]["status"], "available")

        # Benchmark stage_status.tsv receives authoritative ID_DATABASE_FINGERPRINT (P0-D)
        st_rows = {r["stage_id"]: r for r in _parse_tsv_rows(self.fx.outdir / "logs" / "stage_status.tsv")}
        self.assertEqual(st_rows["03_kraken2"]["database_fingerprint"], expected_db_fp)

    def test_02_second_identical_invocation_reuses_checkpoints(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)
        contigs_path = self.fx.outdir / "02_assembly" / "final.contigs.fa"
        bracken_path = self.fx.outdir / "03_kraken2" / "bracken_sample1.txt"
        contigs_before = (contigs_path.read_bytes(), contigs_path.stat().st_mtime_ns)
        bracken_before = (bracken_path.read_bytes(), bracken_path.stat().st_mtime_ns)

        self.fx.clear_stub_log()
        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertTrue(plan_doc["executable"])
        for sid in ("01_fastp", "03_kraken2", "02_megahit"):
            self.assertEqual(stages[sid]["planned_action"], "reuse")
            self.assertEqual(stages[sid]["reason_code"], "checkpoint-valid")

        res2 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res2.returncode, 0, f"Second run failed:\nSTDOUT:\n{res2.stdout}\nSTDERR:\n{res2.stderr}")
        self.assertEqual(self.fx.stub_invocations(), [])
        self.assertEqual((contigs_path.read_bytes(), contigs_path.stat().st_mtime_ns), contigs_before)
        self.assertEqual((bracken_path.read_bytes(), bracken_path.stat().st_mtime_ns), bracken_before)

        # Inventories on reuse record both current-runtime and producer rows
        sw_roles = {r["role"] for r in _parse_tsv_rows(self.fx.outdir / "logs" / "software_versions.tsv")}
        db_roles = {r["role"] for r in _parse_tsv_rows(self.fx.outdir / "logs" / "database_versions.tsv")}
        self.assertEqual(sw_roles, {"current-runtime", "producer"})
        self.assertEqual(db_roles, {"current-runtime", "producer"})

    def test_03_input_change_rejects_reuse_and_reruns(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)
        old_fp = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "01_fastp.config")["external_input_fingerprint"]

        self.fx.clear_stub_log()
        self.fx.write_reads(extra_records=2)

        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertEqual(stages["01_fastp"]["planned_action"], "run")
        self.assertEqual(stages["01_fastp"]["reason_code"], "input-fingerprint-changed")
        self.assertEqual(stages["03_kraken2"]["planned_action"], "run")
        self.assertEqual(stages["02_megahit"]["planned_action"], "run")

        res2 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(self.fx.stub_invocations(), ["fastp", "kraken2", "bracken", "megahit"])
        new_fp = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "01_fastp.config")["external_input_fingerprint"]
        self.assertNotEqual(old_fp, new_fp)

    def test_04_runtime_change_rejects_reuse_and_reruns(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)
        old_rt_fp = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "01_fastp.config")["runtime_fingerprint"]

        self.fx.clear_stub_log()
        self.fx.write_conda_meta(pkg_version="2.0.0", build="stub_1")

        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        for sid in ("01_fastp", "03_kraken2", "02_megahit"):
            self.assertEqual(stages[sid]["planned_action"], "run")
            self.assertEqual(stages[sid]["reason_code"], "runtime-fingerprint-changed")

        res2 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(self.fx.stub_invocations(), ["fastp", "kraken2", "bracken", "megahit"])
        new_rt_fp = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "01_fastp.config")["runtime_fingerprint"]
        self.assertNotEqual(old_rt_fp, new_rt_fp)

    def test_05_database_change_rejects_reuse_and_propagates_fingerprint(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)
        fp1 = self.fx.expected_kraken_db_fingerprint()

        self.fx.clear_stub_log()
        self.fx.write_kraken_db(version="stub-kraken-db-2.0", hash_payload=b"KRAKEN2_HASH_V2_MODIFIED_PAYLOAD\n")
        fp2 = self.fx.expected_kraken_db_fingerprint()
        self.assertNotEqual(fp1, fp2)

        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertEqual(stages["03_kraken2"]["planned_action"], "run")
        self.assertEqual(stages["03_kraken2"]["reason_code"], "database-fingerprint-changed")
        # Branch isolation: 01_fastp and 02_megahit remain reusable
        self.assertEqual(stages["01_fastp"]["planned_action"], "reuse")
        self.assertEqual(stages["02_megahit"]["planned_action"], "reuse")

        res2 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(self.fx.stub_invocations(), ["kraken2", "bracken"])

        kraken_cfg = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "03_kraken2.config")
        self.assertEqual(kraken_cfg.get("database_fingerprint"), fp2)
        self.assertEqual(kraken_cfg.get("database_release_or_version"), "stub-kraken-db-2.0")

        db_rows = [
            r for r in _parse_tsv_rows(self.fx.outdir / "logs" / "database_versions.tsv") if r["role"] == "current-runtime"
        ]
        self.assertEqual(len(db_rows), 1)
        self.assertEqual(db_rows[0]["fingerprint"], fp2)

        st_rows = {r["stage_id"]: r for r in _parse_tsv_rows(self.fx.outdir / "logs" / "stage_status.tsv")}
        self.assertEqual(st_rows["03_kraken2"]["database_fingerprint"], fp2)

    def test_06_force_stage_reruns_target_and_writes_new_checkpoint(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)
        done_file = self.fx.outdir / ".checkpoints" / "03_kraken2.done"
        old_mtime = done_file.stat().st_mtime_ns
        time.sleep(0.02)

        self.fx.clear_stub_log()
        plan_doc = self._plan_json(extra_args=["--force-stage", "kraken2"])
        stages = self._stage_map(plan_doc)
        self.assertEqual(stages["03_kraken2"]["requested_action"], "force")
        self.assertEqual(stages["03_kraken2"]["planned_action"], "force")
        self.assertEqual(stages["01_fastp"]["planned_action"], "reuse")
        self.assertEqual(stages["02_megahit"]["planned_action"], "reuse")

        res2 = self.fx.run_cli(self.fx.base_exec_args() + ["--force-stage", "kraken2"])
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(self.fx.stub_invocations(), ["kraken2", "bracken"])
        self.assertGreater(done_file.stat().st_mtime_ns, old_mtime)

    def test_07_restart_from_boundary_reruns_boundary_and_descendants(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)

        self.fx.clear_stub_log()
        plan_doc = self._plan_json(extra_args=["--restart-from", "fastp"])
        stages = self._stage_map(plan_doc)
        self.assertEqual(stages["01_fastp"]["requested_action"], "restart")
        self.assertEqual(stages["01_fastp"]["planned_action"], "restart")
        self.assertEqual(stages["01_fastp"]["reason_code"], "restart-boundary")
        self.assertEqual(stages["03_kraken2"]["planned_action"], "run")
        self.assertEqual(stages["03_kraken2"]["reason_code"], "downstream-of-restart")
        self.assertEqual(stages["02_megahit"]["planned_action"], "run")
        self.assertEqual(stages["02_megahit"]["reason_code"], "downstream-of-restart")

        res2 = self.fx.run_cli(self.fx.base_exec_args() + ["--restart-from", "fastp"])
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(self.fx.stub_invocations(), ["fastp", "kraken2", "bracken", "megahit"])

    def test_08_blocked_runtime_prevents_execution_and_writes_nothing(self) -> None:
        blocked_out = self.fx.root / "blocked_runtime_out"
        # Remove megahit stub so 02_megahit runtime is unavailable in mamba mode
        (self.fx.stub_bin / "megahit").unlink()

        plan_res = self.fx.run_cli(
            ["--plan", "--plan-format", "json"] + self.fx.base_exec_args(outdir=blocked_out)
        )
        self.assertEqual(plan_res.returncode, 0)
        plan_doc = json.loads(plan_res.stdout)
        stages = self._stage_map(plan_doc)
        self.assertFalse(plan_doc["executable"])
        self.assertEqual(stages["02_megahit"]["planned_action"], "blocked")
        self.assertEqual(stages["02_megahit"]["reason_code"], "runtime-unavailable")

        exec_res = self.fx.run_cli(self.fx.base_exec_args(outdir=blocked_out))
        self.assertEqual(exec_res.returncode, 1)
        self.assertIn("02_megahit", exec_res.stdout + exec_res.stderr)
        self.assertIn("runtime-unavailable", exec_res.stdout + exec_res.stderr)
        self.assertEqual(self.fx.stub_invocations(), [])
        self.assertFalse(blocked_out.exists(), "Blocked runtime run must not initialize OUTDIR or checkpoints")

    def test_09_blocked_database_prevents_execution_and_dry_run_false_ready(self) -> None:
        blocked_out = self.fx.root / "blocked_db_out"

        plan_doc = self._plan_json(include_db=False)
        stages = self._stage_map(plan_doc)
        self.assertFalse(plan_doc["executable"])
        self.assertEqual(stages["03_kraken2"]["planned_action"], "blocked")
        self.assertEqual(stages["03_kraken2"]["reason_code"], "database-not-configured")

        dry_res = self.fx.run_cli(["--dry-run"] + self.fx.base_exec_args(include_db=False, outdir=blocked_out))
        combined_dry = dry_res.stdout + dry_res.stderr
        self.assertNotEqual(dry_res.returncode, 0)
        self.assertIn("03_kraken2", combined_dry)
        self.assertIn("database-not-configured", combined_dry)
        self.assertNotIn("Pre-flight OK", combined_dry)
        self.assertNotIn("Would remove checkpoint and manifest for 03_kraken2", combined_dry)
        self.assertFalse(blocked_out.exists(), "Blocked dry-run must create no persistent files or directories")

        exec_res = self.fx.run_cli(self.fx.base_exec_args(include_db=False, outdir=blocked_out))
        self.assertEqual(exec_res.returncode, 1)
        self.assertEqual(self.fx.stub_invocations(), [])
        self.assertFalse(blocked_out.exists(), "Blocked normal execution must not create OUTDIR")

    def test_10_no_external_input_and_independent_precondition_verification(self) -> None:
        # 1. Verify 02_megahit (no external input when RUN_FASTP=true) writes and reuses checkpoint cleanly
        res1 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)
        megahit_cfg = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "02_megahit.config")
        self.assertEqual(megahit_cfg.get("external_input_status"), "none")
        self.assertEqual(megahit_cfg.get("external_input_fingerprint"), "")

        self.fx.clear_stub_log()
        res2 = self.fx.run_cli(self.fx.base_exec_args())
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(self.fx.stub_invocations(), [])

        # 2. Prove verify_stage_preconditions independently re-observes external filesystem state after freeze
        probe_script = r"""
set -euo pipefail
script_path="$1"
shift
source "${script_path}" "$@"
resolve_binning_configuration
calculate_stage_needs
collect_execution_plan

# Confirm initial frozen preconditions pass for all active stages
verify_stage_preconditions 01_fastp
verify_stage_preconditions 02_megahit
verify_stage_preconditions 03_kraken2

# Mutate external input on disk AFTER freeze without touching Bash arrays -> must return 1
rm -f "${RAW_READS_DIR}/sample1_R1.fastq.gz"
if verify_stage_preconditions 01_fastp; then
    echo "FAIL: expected verify_stage_preconditions 01_fastp to fail when input disappears" >&2
    exit 10
fi

# Mutate database keyfile on disk AFTER freeze without touching Bash arrays -> must return 1
rm -f "${KRAKEN2_DB}/hash.k2d"
if verify_stage_preconditions 03_kraken2; then
    echo "FAIL: expected verify_stage_preconditions 03_kraken2 to fail when database keyfile disappears" >&2
    exit 11
fi
echo "PRECONDITION_REOBSERVATION_OK"
"""
        probe_res = subprocess.run(
            ["bash", "-c", probe_script, "probe", str(SCRIPT_PATH)] + self.fx.base_exec_args(),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=self.fx.build_env(),
        )
        self.assertEqual(
            probe_res.returncode,
            0,
            f"Precondition probe failed ({probe_res.returncode}):\nSTDOUT:\n{probe_res.stdout}\nSTDERR:\n{probe_res.stderr}",
        )
        self.assertIn("PRECONDITION_REOBSERVATION_OK", probe_res.stdout)
        self.assertIn("[Precondition:external-input-missing]", probe_res.stderr)
        self.assertIn("[Precondition:database-changed]", probe_res.stderr)


class TestApptainerCheckpointCycle(unittest.TestCase):
    """P0-B Phase 1 (F-01): Apptainer stat parsing, 15-col TSV integrity, and checkpoint cycle."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_p0b_apptainer_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _plan_json(self, extra_args: Optional[List[str]] = None, **kwargs) -> Dict:
        args = ["--plan", "--plan-format", "json"] + self.fx.base_apptainer_args(**kwargs)
        if extra_args:
            args.extend(extra_args)
        res = self.fx.run_cli(args)
        self.assertEqual(
            res.returncode,
            0,
            f"Apptainer --plan failed ({res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}",
        )
        return json.loads(res.stdout)

    @staticmethod
    def _stage_map(plan_doc: Dict) -> Dict[str, Dict]:
        return {s["stage_id"]: s for s in plan_doc["plan"]}

    def _assert_inventory_schema_and_stat_fields(self, sw_tsv: Path, db_tsv: Path) -> None:
        raw_sw_lines = [ln for ln in sw_tsv.read_text(encoding="utf-8").splitlines() if ln.strip()]
        self.assertGreaterEqual(len(raw_sw_lines), 5)
        for idx, line in enumerate(raw_sw_lines, start=1):
            cols = line.split("\t")
            self.assertEqual(
                len(cols),
                15,
                f"software_versions.tsv line {idx} has {len(cols)} columns instead of 15: {line!r}",
            )
        sw_rows = _parse_tsv_rows(sw_tsv)
        expected_sifs = {
            "fastp": self.fx.sif_dir / "fastp.sif",
            "megahit": self.fx.sif_dir / "megahit.sif",
            "kraken2": self.fx.sif_dir / "kraken2_bracken.sif",
            "bracken": self.fx.sif_dir / "kraken2_bracken.sif",
        }
        matched_tools = set()
        for row in sw_rows:
            tool = row["tool"]
            if tool in expected_sifs:
                matched_tools.add(tool)
                self.assertEqual(row["execution_mode"], "apptainer")
                self.assertRegex(row["runtime_size_bytes"], r"^[0-9]+$")
                self.assertGreater(int(row["runtime_size_bytes"]), 0)
                self.assertRegex(row["runtime_mtime_ns"], r"^[0-9]+$")
                self.assertNotIn("\t", row["runtime_mtime_ns"])
                self.assertEqual(row["runtime_fingerprint_method"], "sha256-file")
                self.assertRegex(row["runtime_fingerprint"], r"^[0-9a-f]{64}$")
                if row["role"] == "current-runtime":
                    expected_sha = hashlib.sha256(expected_sifs[tool].read_bytes()).hexdigest()
                    self.assertEqual(row["runtime_fingerprint"], expected_sha)
        self.assertEqual(matched_tools, set(expected_sifs.keys()))

        raw_db_lines = [ln for ln in db_tsv.read_text(encoding="utf-8").splitlines() if ln.strip()]
        self.assertGreaterEqual(len(raw_db_lines), 2)
        for idx, line in enumerate(raw_db_lines, start=1):
            cols = line.split("\t")
            self.assertEqual(
                len(cols),
                11,
                f"database_versions.tsv line {idx} has {len(cols)} columns instead of 11: {line!r}",
            )

    def test_01_apptainer_run1_executes_validates_stat_fields_and_15_col_inventory(self) -> None:
        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertTrue(plan_doc["executable"])
        for sid in ("01_fastp", "03_kraken2", "02_megahit"):
            self.assertEqual(stages[sid]["planned_action"], "run")
            self.assertEqual(stages[sid]["reason_code"], "checkpoint-missing")
        self.assertEqual(self.fx.apptainer_pull_entries(), [])

        self.fx.clear_stub_log()
        res = self.fx.run_cli(self.fx.base_apptainer_args())
        self.assertEqual(
            res.returncode,
            0,
            f"Apptainer Run 1 failed ({res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}",
        )
        self.assertEqual(self.fx.apptainer_pull_entries(), [])
        self.assertEqual(self.fx.stub_invocations(), ["fastp", "kraken2", "bracken", "megahit"])

        exec_entries = self.fx.apptainer_exec_entries()
        invoked_sifs = {entry.split("|", 1)[0] for entry in exec_entries}
        for sif_name in ("fastp.sif", "megahit.sif", "kraken2_bracken.sif"):
            expected_sif = str((self.fx.sif_dir / sif_name).resolve())
            self.assertTrue(
                any(expected_sif == p or str(self.fx.sif_dir / sif_name) == p for p in invoked_sifs),
                f"Expected {sif_name} in apptainer exec invocations, got: {invoked_sifs}",
            )

        self._assert_inventory_schema_and_stat_fields(
            self.fx.outdir / "logs" / "software_versions.tsv",
            self.fx.outdir / "logs" / "database_versions.tsv",
        )

        scalar_identity_keys = (
            "effective_tool_version",
            "tool_version_source",
            "execution_mode",
            "runtime_name",
            "runtime_uri",
            "runtime_path",
            "runtime_size_bytes",
            "runtime_mtime_ns",
            "runtime_fingerprint_method",
            "runtime_fingerprint",
        )
        for sid in ("01_fastp", "03_kraken2", "02_megahit"):
            cfg_path = self.fx.outdir / ".checkpoints" / f"{sid}.config"
            self.assertTrue((self.fx.outdir / ".checkpoints" / f"{sid}.done").is_file())
            self.assertTrue(cfg_path.is_file())
            raw_lines = cfg_path.read_text(encoding="utf-8").splitlines()
            kv = _parse_kv_manifest(cfg_path)
            for k in scalar_identity_keys:
                self.assertIn(k, kv, f"Missing {k} in {cfg_path}")
                self.assertNotIn("\t", kv[k], f"Embedded tab found in {k} of {cfg_path}: {kv[k]!r}")
            self.assertRegex(kv["runtime_size_bytes"], r"^[0-9]+$")
            self.assertRegex(kv["runtime_mtime_ns"], r"^[0-9]+$")
            for line in raw_lines:
                if line.startswith("resource_"):
                    self.assertNotIn("\t", line, f"Embedded tab in resource line of {cfg_path}: {line!r}")

    def test_02_apptainer_run2_plan_and_dry_run_reuse_without_reexecuting_stubs(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_apptainer_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)
        contigs_path = self.fx.outdir / "02_assembly" / "final.contigs.fa"
        bracken_path = self.fx.outdir / "03_kraken2" / "bracken_sample1.txt"
        contigs_before = (contigs_path.read_bytes(), contigs_path.stat().st_mtime_ns)
        bracken_before = (bracken_path.read_bytes(), bracken_path.stat().st_mtime_ns)

        self.fx.clear_stub_log()
        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertTrue(plan_doc["executable"])
        for sid in ("01_fastp", "03_kraken2", "02_megahit"):
            self.assertEqual(stages[sid]["planned_action"], "reuse")
            self.assertEqual(stages[sid]["reason_code"], "checkpoint-valid")
        self.assertEqual(self.fx.stub_invocations(), [])

        dry_res = self.fx.run_cli(["--dry-run"] + self.fx.base_apptainer_args())
        self.assertEqual(dry_res.returncode, 0, f"Apptainer --dry-run failed:\n{dry_res.stdout}\n{dry_res.stderr}")
        self.assertEqual(self.fx.stub_invocations(), [])

        res2 = self.fx.run_cli(self.fx.base_apptainer_args())
        self.assertEqual(res2.returncode, 0, f"Apptainer Run 2 failed:\n{res2.stdout}\n{res2.stderr}")
        self.assertEqual(self.fx.stub_invocations(), [])
        self.assertEqual(self.fx.apptainer_pull_entries(), [])
        self.assertEqual((contigs_path.read_bytes(), contigs_path.stat().st_mtime_ns), contigs_before)
        self.assertEqual((bracken_path.read_bytes(), bracken_path.stat().st_mtime_ns), bracken_before)

        sw_tsv = self.fx.outdir / "logs" / "software_versions.tsv"
        db_tsv = self.fx.outdir / "logs" / "database_versions.tsv"
        self._assert_inventory_schema_and_stat_fields(sw_tsv, db_tsv)
        sw_roles = {r["role"] for r in _parse_tsv_rows(sw_tsv)}
        db_roles = {r["role"] for r in _parse_tsv_rows(db_tsv)}
        self.assertEqual(sw_roles, {"current-runtime", "producer"})
        self.assertEqual(db_roles, {"current-runtime", "producer"})

    def test_03_apptainer_sif_fingerprint_change_invalidates_target_and_reruns(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_apptainer_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)
        old_fp = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "02_megahit.config")["runtime_fingerprint"]

        self.fx.write_sif_image("megahit.sif", version_tag="v2_updated_container")
        self.fx.clear_stub_log()

        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertEqual(stages["01_fastp"]["planned_action"], "reuse")
        self.assertEqual(stages["03_kraken2"]["planned_action"], "reuse")
        self.assertEqual(stages["02_megahit"]["planned_action"], "run")
        self.assertEqual(stages["02_megahit"]["reason_code"], "runtime-fingerprint-changed")

        res2 = self.fx.run_cli(self.fx.base_apptainer_args())
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(self.fx.stub_invocations(), ["megahit"])
        new_fp = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "02_megahit.config")["runtime_fingerprint"]
        self.assertNotEqual(old_fp, new_fp)

    def test_04_malformed_stat_output_fails_closed_with_exit_code_3(self) -> None:
        bad_bin = self.fx.root / "bad_stat_bin"
        bad_bin.mkdir(parents=True, exist_ok=True)
        real_py3 = subprocess.check_output(["bash", "-c", "command -v python3"], text=True).strip()
        _write_executable(
            bad_bin / "python3",
            f"""#!/usr/bin/env bash
if [[ "${{1:-}}" == "-c" && "${{2:-}}" == *"os.stat(sys.argv[1])"* ]]; then
    printf '1024\\tnot_an_integer\\t3\\t4\\n'
    exit 0
fi
exec "{real_py3}" "$@"
""",
        )
        probe_script = r"""
set -euo pipefail
script_path="$1"
shift
source "${script_path}" "$@"
resolve_binning_configuration
calculate_stage_needs
collect_execution_plan
"""
        env = self.fx.build_env()
        env["PATH"] = f"{bad_bin}:{env['PATH']}"
        res = subprocess.run(
            ["bash", "-c", probe_script, "probe", str(SCRIPT_PATH)] + self.fx.base_apptainer_args(),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            cwd=str(self.fx.root),
            env=env,
        )
        self.assertEqual(res.returncode, 3, f"Expected exit 3 on malformed stat fields, got {res.returncode}: {res.stderr}")
        self.assertIn("Internal identity-resolution error", res.stderr)


class TestExplicitSifPolicy(unittest.TestCase):
    """P0-B Phase 1 (F-04): Explicit SIF preparation policy and retirement of automatic SIF pulling."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_p0b_sif_policy_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

    def tearDown(self) -> None:
        # Restore permissions on any chmod 000 test files before cleanup
        for p in self.fx.sif_dir.glob("*"):
            try:
                if not p.is_symlink():
                    p.chmod(0o644)
            except OSError:
                pass
        self._tmp.cleanup()

    def _verify_invalid_sif_contract(self, label: str, expected_sif_path: Path, sif_dir: Optional[Path] = None) -> None:
        case_out = self.fx.root / f"out_{label}"
        base_args = self.fx.base_apptainer_args(outdir=case_out, sif_dir=sif_dir)

        # 1. Descriptive --plan exits 0, executable=false, blocked with runtime-unavailable, read-only
        plan_res = self.fx.run_cli(["--plan", "--plan-format", "json"] + base_args)
        self.assertEqual(plan_res.returncode, 0, f"[{label}] --plan failed: {plan_res.stderr}")
        plan_doc = json.loads(plan_res.stdout)
        self.assertFalse(plan_doc["executable"], f"[{label}] plan must not be executable")
        stages = {s["stage_id"]: s for s in plan_doc["plan"]}
        self.assertEqual(stages["01_fastp"]["planned_action"], "blocked")
        self.assertEqual(stages["01_fastp"]["reason_code"], "runtime-unavailable")
        self.assertFalse(case_out.exists(), f"[{label}] --plan created OUTDIR")
        self.assertEqual(self.fx.apptainer_pull_entries(), [], f"[{label}] --plan attempted apptainer pull")

        # 2. --plan --strict-plan exits 1, read-only
        strict_res = self.fx.run_cli(["--plan", "--strict-plan"] + base_args)
        self.assertEqual(strict_res.returncode, 1, f"[{label}] --strict-plan expected exit 1, got {strict_res.returncode}")
        self.assertFalse(case_out.exists(), f"[{label}] --strict-plan created OUTDIR")
        self.assertEqual(self.fx.apptainer_pull_entries(), [])

        # 3. --dry-run exits 1, no network/pull, no writes
        dry_res = self.fx.run_cli(["--dry-run"] + base_args)
        dry_combined = dry_res.stdout + dry_res.stderr
        self.assertEqual(dry_res.returncode, 1, f"[{label}] --dry-run expected exit 1, got {dry_res.returncode}")
        self.assertIn("01_fastp", dry_combined)
        self.assertIn(str(expected_sif_path), dry_combined)
        self.assertIn("runtime-unavailable", dry_combined)
        self.assertIn("make pull-containers", dry_combined)
        self.assertFalse(case_out.exists(), f"[{label}] --dry-run created OUTDIR")
        self.assertEqual(self.fx.apptainer_pull_entries(), [])

        # 4. Normal execution exits 1 before creating OUTDIR, no partial SIF, no pull, clear guidance
        exec_res = self.fx.run_cli(base_args)
        exec_combined = exec_res.stdout + exec_res.stderr
        self.assertEqual(exec_res.returncode, 1, f"[{label}] normal run expected exit 1, got {exec_res.returncode}")
        self.assertIn("01_fastp", exec_combined)
        self.assertIn(str(expected_sif_path), exec_combined)
        self.assertIn("runtime-unavailable", exec_combined)
        self.assertIn("make pull-containers", exec_combined)
        self.assertFalse(case_out.exists(), f"[{label}] normal run created OUTDIR on blocked SIF")
        self.assertEqual(self.fx.apptainer_pull_entries(), [], f"[{label}] normal run attempted apptainer pull")
        self.assertEqual(self.fx.stub_invocations(), [], f"[{label}] analytical stub executed despite blocked SIF")

    def test_01_missing_sif_and_nonexistent_sif_dir_fail_without_pull_or_mkdir(self) -> None:
        missing_sif = self.fx.sif_dir / "fastp.sif"
        missing_sif.unlink()
        self._verify_invalid_sif_contract("missing_sif", missing_sif)
        self.assertFalse(missing_sif.exists(), "Missing SIF must not be created or partially written")

        absent_sif_dir = self.fx.root / "nonexistent_containers_dir"
        self.assertFalse(absent_sif_dir.exists())
        self._verify_invalid_sif_contract("missing_sif_dir", absent_sif_dir / "fastp.sif", sif_dir=absent_sif_dir)
        self.assertFalse(absent_sif_dir.exists(), "Nonexistent SIF_DIR must not be created by MetaNexus")

    def test_02_empty_zero_byte_sif_is_rejected_as_runtime_unavailable(self) -> None:
        empty_sif = self.fx.sif_dir / "fastp.sif"
        empty_sif.write_bytes(b"")
        self.assertEqual(empty_sif.stat().st_size, 0)
        self._verify_invalid_sif_contract("empty_sif", empty_sif)

    def test_03_broken_symlink_sif_is_rejected_as_runtime_unavailable(self) -> None:
        broken_sif = self.fx.sif_dir / "fastp.sif"
        broken_sif.unlink()
        broken_sif.symlink_to(self.fx.sif_dir / "nonexistent_target.sif")
        self.assertTrue(broken_sif.is_symlink())
        self._verify_invalid_sif_contract("broken_symlink_sif", broken_sif)

    def test_04_unreadable_sif_is_rejected_as_runtime_unavailable(self) -> None:
        if os.geteuid() == 0:
            self.skipTest("chmod 000 readability check is not enforced when running as root")
        unreadable_sif = self.fx.sif_dir / "fastp.sif"
        unreadable_sif.chmod(0)
        try:
            self._verify_invalid_sif_contract("unreadable_sif", unreadable_sif)
        finally:
            unreadable_sif.chmod(0o644)

    def test_05_retired_auto_pull_cli_and_env_fail_with_exit_2_and_make_pull_containers(self) -> None:
        retired_out = self.fx.root / "retired_autopull_out"
        base_args = self.fx.base_apptainer_args(outdir=retired_out)

        for flag in ("--auto-pull-sif", "--auto-pull-sif=true", "--no-auto-pull-sif"):
            res = self.fx.run_cli([flag] + base_args)
            self.assertEqual(res.returncode, 2, f"Expected exit 2 for {flag}, got {res.returncode}: {res.stderr}")
            self.assertIn("retired", res.stderr.lower())
            self.assertIn("make pull-containers", res.stderr)
            self.assertFalse(retired_out.exists())
            self.assertEqual(self.fx.apptainer_pull_entries(), [])

        env_res = self.fx.run_cli(base_args, extra_env={"AUTO_PULL_SIF": "true"})
        self.assertEqual(env_res.returncode, 2, f"Expected exit 2 for AUTO_PULL_SIF=true, got {env_res.returncode}: {env_res.stderr}")
        self.assertIn("retired", env_res.stderr.lower())
        self.assertIn("make pull-containers", env_res.stderr)
        self.assertFalse(retired_out.exists())
        self.assertEqual(self.fx.apptainer_pull_entries(), [])


class TestVambCheckm2SummaryCycle(unittest.TestCase):
    """P0-B Phase 2 (F-02, F-03): Vamb, CheckM2, filtering, and summary checkpoint cycles."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_p0b_vamb_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _plan_json(self, extra_args: Optional[List[str]] = None, **kwargs) -> Dict:
        args = ["--plan", "--plan-format", "json"] + self.fx.base_vamb_args(**kwargs)
        if extra_args:
            args.extend(extra_args)
        res = self.fx.run_cli(args)
        self.assertEqual(
            res.returncode,
            0,
            f"Vamb --plan failed ({res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}",
        )
        return json.loads(res.stdout)

    @staticmethod
    def _stage_map(plan_doc: Dict) -> Dict[str, Dict]:
        return {s["stage_id"]: s for s in plan_doc["plan"]}

    def test_01_vamb_checkm2_filter_summary_overview_run1_and_run2_reuse(self) -> None:
        active_stages = (
            "02_megahit",
            "04_mapping",
            "05a_vamb",
            "08_checkm2",
            "09_filter_mags",
            "12b_mag_summary",
            "12c_run_overview",
        )
        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertTrue(plan_doc["executable"])
        for sid in active_stages:
            self.assertEqual(stages[sid]["planned_action"], "run")

        self.fx.clear_stub_log()
        res1 = self.fx.run_cli(self.fx.base_vamb_args())
        self.assertEqual(
            res1.returncode,
            0,
            f"Run 1 failed ({res1.returncode}):\nSTDOUT:\n{res1.stdout}\nSTDERR:\n{res1.stderr}",
        )
        self.assertIn("megahit", self.fx.stub_invocations())
        self.assertIn("vamb", self.fx.stub_invocations())
        self.assertIn("checkm2", self.fx.stub_invocations())

        # Validate products
        self.assertTrue((self.fx.outdir / "02_assembly" / "final.contigs.fa").is_file())
        self.assertTrue((self.fx.outdir / "04_mapping" / "sample1_sorted.bam").is_file())
        self.assertTrue((self.fx.outdir / "04_mapping" / "sample1_sorted.bam.bai").is_file())
        self.assertTrue((self.fx.outdir / "05_binning" / "vamb" / "final_bins" / "bin_1.fa").exists())
        self.assertTrue((self.fx.outdir / "08_checkm2" / "quality_report.tsv").is_file())
        self.assertTrue((self.fx.outdir / "09_mags" / "bin_1.fa").exists())
        self.assertTrue((self.fx.outdir / "09_mags" / "mag_filter_manifest.tsv").is_file())
        self.assertTrue((self.fx.outdir / "12_summary" / "mag_summary.tsv").is_file())
        self.assertTrue((self.fx.outdir / "12_summary" / "run_overview.tsv").is_file())

        # Validate checkpoint configs
        vamb_cfg = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "05a_vamb.config")
        self.assertEqual(vamb_cfg.get("vamb_internal_min_contig_len"), "2000")
        self.assertEqual(vamb_cfg.get("vamb_default_threads"), "8")

        checkm2_cfg = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "08_checkm2.config")
        self.assertEqual(checkm2_cfg.get("database_path"), str(self.fx.checkm2_db))
        expected_db_fp = hashlib.sha256(self.fx.checkm2_db.read_bytes()).hexdigest()
        self.assertEqual(checkm2_cfg.get("database_fingerprint"), expected_db_fp)

        # Validate 12c_run_overview excludes mutable bookkeeping
        ov_cfg = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "12c_run_overview.config")
        for banned in ("resume_plan", "run_status", "software_versions", "database_versions"):
            self.assertNotIn(banned, ov_cfg)
            for k in ov_cfg:
                self.assertNotIn(banned, k)

        # Plan / Dry-run / Run 2 reuse
        self.fx.clear_stub_log()
        plan_doc2 = self._plan_json()
        stages2 = self._stage_map(plan_doc2)
        self.assertTrue(plan_doc2["executable"])
        for sid in active_stages:
            self.assertEqual(
                stages2[sid]["planned_action"],
                "reuse",
                f"Expected reuse for {sid}, got {stages2[sid]['planned_action']} (reason: {stages2[sid].get('reason_code')})",
            )
            self.assertEqual(stages2[sid]["reason_code"], "checkpoint-valid")

        dry_res = self.fx.run_cli(["--dry-run"] + self.fx.base_vamb_args())
        self.assertEqual(dry_res.returncode, 0, f"--dry-run failed:\n{dry_res.stdout}\n{dry_res.stderr}")
        self.assertEqual(self.fx.stub_invocations(), [])

        res2 = self.fx.run_cli(self.fx.base_vamb_args())
        self.assertEqual(res2.returncode, 0, f"Run 2 failed:\n{res2.stdout}\n{res2.stderr}")
        self.assertEqual(self.fx.stub_invocations(), [])

    def test_02_vamb_functional_vs_operational_field_sensitivity(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_vamb_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)

        # Operational change: modify only vamb_default_threads (8 -> 16)
        self.fx.write_vamb_config(min_contig="2000", threads="16")
        self.fx.clear_stub_log()
        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertEqual(stages["05a_vamb"]["planned_action"], "reuse")
        self.assertEqual(stages["08_checkm2"]["planned_action"], "reuse")
        self.assertEqual(stages["12c_run_overview"]["planned_action"], "reuse")

        res_op = self.fx.run_cli(self.fx.base_vamb_args())
        self.assertEqual(res_op.returncode, 0, res_op.stderr)
        self.assertEqual(self.fx.stub_invocations(), [])

        # Functional change: modify vamb_internal_min_contig_len (2000 -> 2500)
        self.fx.write_vamb_config(min_contig="2500", threads="16")
        self.fx.clear_stub_log()
        plan_doc2 = self._plan_json()
        stages2 = self._stage_map(plan_doc2)
        self.assertEqual(stages2["02_megahit"]["planned_action"], "reuse")
        self.assertEqual(stages2["04_mapping"]["planned_action"], "reuse")
        self.assertEqual(stages2["05a_vamb"]["planned_action"], "run")
        self.assertEqual(stages2["05a_vamb"]["reason_code"], "configuration-changed")
        self.assertEqual(stages2["08_checkm2"]["planned_action"], "run")
        self.assertEqual(stages2["09_filter_mags"]["planned_action"], "run")
        self.assertEqual(stages2["12b_mag_summary"]["planned_action"], "run")
        self.assertEqual(stages2["12c_run_overview"]["planned_action"], "run")

        res_fn = self.fx.run_cli(self.fx.base_vamb_args())
        self.assertEqual(res_fn.returncode, 0, res_fn.stderr)
        invocations = self.fx.stub_invocations()
        self.assertIn("vamb", invocations)
        self.assertIn("checkm2", invocations)
        self.assertNotIn("megahit", invocations)
        self.assertNotIn("bowtie2", invocations)

    def test_03_checkm2_database_change_invalidates_checkm2_and_downstream_only(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_vamb_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)

        # Mutate CheckM2 database payload
        self.fx.write_checkm2_db(payload=b"CHECKM2_DMND_V2_MUTATED\n")
        self.fx.clear_stub_log()

        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertEqual(stages["02_megahit"]["planned_action"], "reuse")
        self.assertEqual(stages["04_mapping"]["planned_action"], "reuse")
        self.assertEqual(stages["05a_vamb"]["planned_action"], "reuse")
        self.assertEqual(stages["08_checkm2"]["planned_action"], "run")
        self.assertEqual(stages["08_checkm2"]["reason_code"], "database-fingerprint-changed")
        self.assertEqual(stages["09_filter_mags"]["planned_action"], "run")
        self.assertEqual(stages["12b_mag_summary"]["planned_action"], "run")
        self.assertEqual(stages["12c_run_overview"]["planned_action"], "run")

        res2 = self.fx.run_cli(self.fx.base_vamb_args())
        self.assertEqual(res2.returncode, 0, res2.stderr)
        invocations = self.fx.stub_invocations()
        self.assertIn("checkm2", invocations)
        self.assertNotIn("megahit", invocations)
        self.assertNotIn("bowtie2", invocations)
        self.assertNotIn("vamb", invocations)

    def test_04_run_overview_ignores_mutable_bookkeeping_and_detects_stable_input_change(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_vamb_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)

        # Mutate mutable bookkeeping and regenerated inventories in outdir
        (self.fx.outdir / "resume_plan.tsv").write_text("MUTATED_RESUME_PLAN\n", encoding="utf-8")
        (self.fx.outdir / "run_status.tsv").write_text("MUTATED_RUN_STATUS\n", encoding="utf-8")
        (self.fx.outdir / "logs" / "software_versions.tsv").write_text("MUTATED_SW_VERSIONS\n", encoding="utf-8")
        (self.fx.outdir / "logs" / "database_versions.tsv").write_text("MUTATED_DB_VERSIONS\n", encoding="utf-8")

        self.fx.clear_stub_log()
        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertEqual(stages["12c_run_overview"]["planned_action"], "reuse")

        res2 = self.fx.run_cli(self.fx.base_vamb_args())
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(self.fx.stub_invocations(), [])

        # Mutate genuine stable upstream summary input (12_summary/mag_summary.tsv)
        mag_summary_path = self.fx.outdir / "12_summary" / "mag_summary.tsv"
        mag_summary_path.write_text("MUTATED_MAG_SUMMARY_CONTENT\n", encoding="utf-8")

        plan_doc3 = self._plan_json()
        stages3 = self._stage_map(plan_doc3)
        self.assertEqual(stages3["12c_run_overview"]["planned_action"], "run")
        self.assertEqual(stages3["12c_run_overview"]["reason_code"], "configuration-changed")

        res3 = self.fx.run_cli(self.fx.base_vamb_args())
        self.assertEqual(res3.returncode, 0, res3.stderr)


class TestComebinCheckpointCycle(unittest.TestCase):
    """P0-B Phase 2 (F-02): COMEBin canonical runtime vs diagnostic CUDA compatibility."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_p0b_comebin_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _plan_json(self, extra_args: Optional[List[str]] = None, extra_env: Optional[Dict[str, str]] = None, **kwargs) -> Dict:
        args = ["--plan", "--plan-format", "json"] + self.fx.base_comebin_args(**kwargs)
        if extra_args:
            args.extend(extra_args)
        res = self.fx.run_cli(args, extra_env=extra_env)
        self.assertEqual(
            res.returncode,
            0,
            f"COMEBin --plan failed ({res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}",
        )
        return json.loads(res.stdout)

    @staticmethod
    def _stage_map(plan_doc: Dict) -> Dict[str, Dict]:
        return {s["stage_id"]: s for s in plan_doc["plan"]}

    def test_01_comebin_and_downstream_run1_and_run2_reuse(self) -> None:
        active_stages = (
            "02_megahit",
            "04_mapping",
            "05c_comebin",
            "08_checkm2",
            "09_filter_mags",
            "12b_mag_summary",
            "12c_run_overview",
        )
        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertTrue(plan_doc["executable"])
        for sid in active_stages:
            self.assertEqual(stages[sid]["planned_action"], "run")

        self.fx.clear_stub_log()
        res1 = self.fx.run_cli(self.fx.base_comebin_args())
        self.assertEqual(res1.returncode, 0, f"COMEBin Run 1 failed:\n{res1.stdout}\n{res1.stderr}")
        self.assertIn("megahit", self.fx.stub_invocations())
        self.assertIn("comebin", self.fx.stub_invocations())
        self.assertIn("checkm2", self.fx.stub_invocations())

        # Validate products
        self.assertTrue((self.fx.outdir / "05_binning" / "comebin" / "comebin_res" / "comebin_res_bins" / "bin_1.fa").is_file())
        self.assertTrue((self.fx.outdir / "05_binning" / "comebin" / "final_bins" / "bin_1.fa").exists())
        self.assertTrue((self.fx.outdir / "08_checkm2" / "quality_report.tsv").is_file())
        self.assertTrue((self.fx.outdir / "09_mags" / "bin_1.fa").exists())
        self.assertTrue((self.fx.outdir / "12_summary" / "run_overview.tsv").is_file())

        # Checkpoint config contains diagnostic pytorch fields
        cb_cfg = _parse_kv_manifest(self.fx.outdir / ".checkpoints" / "05c_comebin.config")
        self.assertEqual(cb_cfg.get("pytorch_version"), "2.1.2")
        self.assertEqual(cb_cfg.get("pytorch_cuda_build"), "none")
        self.assertEqual(cb_cfg.get("pytorch_cuda_available"), "false")
        self.assertEqual(cb_cfg.get("cuda_device_count"), "0")

        # Plan / Dry-run / Run 2 reuse
        self.fx.clear_stub_log()
        plan_doc2 = self._plan_json()
        stages2 = self._stage_map(plan_doc2)
        for sid in active_stages:
            self.assertEqual(stages2[sid]["planned_action"], "reuse")
            self.assertEqual(stages2[sid]["reason_code"], "checkpoint-valid")

        dry_res = self.fx.run_cli(["--dry-run"] + self.fx.base_comebin_args())
        self.assertEqual(dry_res.returncode, 0, dry_res.stderr)
        self.assertEqual(self.fx.stub_invocations(), [])

        res2 = self.fx.run_cli(self.fx.base_comebin_args())
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(self.fx.stub_invocations(), [])

    def test_02_comebin_cuda_diagnostic_changes_do_not_invalidate_checkpoint(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_comebin_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)

        # Alter only CUDA diagnostic observations while conda-meta runtime fingerprint is unchanged
        extra_env = {
            "COMEBIN_STUB_CUDA_AVAILABLE": "true",
            "COMEBIN_STUB_CUDA_DEVICE_COUNT": "2",
            "COMEBIN_STUB_CUDA_BUILD": "12.1",
        }
        self.fx.clear_stub_log()
        plan_doc = self._plan_json(extra_env=extra_env)
        stages = self._stage_map(plan_doc)
        self.assertEqual(stages["05c_comebin"]["planned_action"], "reuse")
        self.assertEqual(stages["08_checkm2"]["planned_action"], "reuse")
        self.assertEqual(stages["12c_run_overview"]["planned_action"], "reuse")

        res2 = self.fx.run_cli(self.fx.base_comebin_args(), extra_env=extra_env)
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(self.fx.stub_invocations(), [])

    def test_03_comebin_authoritative_runtime_change_invalidates_comebin_and_descendants(self) -> None:
        res1 = self.fx.run_cli(self.fx.base_comebin_args())
        self.assertEqual(res1.returncode, 0, res1.stderr)

        # Mutate comebin_env conda-meta package metadata
        self.fx.write_conda_meta(
            pkg_version="1.0.5",
            build="comebin_updated_1",
            prefix=self.fx.comebin_prefix,
            pkg_name="comebin",
        )
        self.fx.clear_stub_log()

        plan_doc = self._plan_json()
        stages = self._stage_map(plan_doc)
        self.assertEqual(stages["02_megahit"]["planned_action"], "reuse")
        self.assertEqual(stages["04_mapping"]["planned_action"], "reuse")
        self.assertEqual(stages["05c_comebin"]["planned_action"], "run")
        self.assertEqual(stages["05c_comebin"]["reason_code"], "runtime-fingerprint-changed")
        self.assertEqual(stages["08_checkm2"]["planned_action"], "run")
        self.assertEqual(stages["09_filter_mags"]["planned_action"], "run")
        self.assertEqual(stages["12b_mag_summary"]["planned_action"], "run")
        self.assertEqual(stages["12c_run_overview"]["planned_action"], "run")

        res2 = self.fx.run_cli(self.fx.base_comebin_args())
        self.assertEqual(res2.returncode, 0, res2.stderr)
        invocations = self.fx.stub_invocations()
        self.assertIn("comebin", invocations)
        self.assertIn("checkm2", invocations)
        self.assertNotIn("megahit", invocations)
        self.assertNotIn("bowtie2", invocations)



def _run_f05_bash(
    code: str,
    env: Optional[Dict[str, str]] = None,
    cwd: Optional[Path] = None,
) -> subprocess.CompletedProcess:
    with tempfile.TemporaryDirectory(prefix="metanexus_f05_bash_") as tmp_root:
        tmp_path = Path(tmp_root)
        tmp_outdir = tmp_path / "metagenomics_out"
        tmp_outdir.mkdir(parents=True, exist_ok=True)
        full_env = dict(os.environ)
        full_env["PYTHONDONTWRITEBYTECODE"] = "1"
        full_env["OUTDIR"] = str(tmp_outdir)
        full_env["LOGS_DIR"] = str(tmp_outdir / "logs")
        if env:
            full_env.update(env)
        return subprocess.run(
            ["bash", "-c", f'source "{SCRIPT_PATH}"\n{code}'],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=full_env,
            cwd=str(cwd or tmp_path),
        )


def _run_f05_cli(
    args: List[str],
    env: Optional[Dict[str, str]] = None,
    cwd: Optional[Path] = None,
) -> subprocess.CompletedProcess:
    full_env = dict(os.environ)
    full_env["PYTHONDONTWRITEBYTECODE"] = "1"
    if env:
        full_env.update(env)
    return subprocess.run(
        ["bash", str(SCRIPT_PATH)] + args,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=full_env,
        cwd=str(cwd or REPO_ROOT),
    )


class TestF05UnitTests(unittest.TestCase):
    """Unit tests for requested, effective, and provenance fields, defaults, and freeze (Section J)."""

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory(prefix="metanexus_f05_unit_")
        self.tmp_path = Path(self.tmp.name)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_01_cli_explicit_threads_and_memory(self) -> None:
        """CLI explicit --threads and --memory assign requested, effective, and source 'cli'."""
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="8"
THREADS_RAW_SOURCE="cli"
MEMORY_REQUESTED="16"
MEMORY_RAW_SOURCE="cli"
resolve_effective_resources || exit $?
echo "t_req=${THREADS_REQUESTED}|t_eff=${THREADS_EFFECTIVE}|t_src=${THREADS_SOURCE}"
echo "m_req=${MEMORY_REQUESTED}|m_eff=${MEMORY_EFFECTIVE}|m_src=${MEMORY_SOURCE}"
echo "t=${THREADS}|m=${MEMORY}"
"""
        res = _run_f05_bash(code)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("t_req=8|t_eff=8|t_src=cli", res.stdout)
        self.assertIn("m_req=16|m_eff=16|m_src=cli", res.stdout)
        self.assertIn("t=8|m=16", res.stdout)

    def test_02_config_explicit_threads_and_memory(self) -> None:
        """Configuration file explicit values assign source 'config'."""
        cfg_file = self.tmp_path / "custom_res.json"
        cfg_file.write_text(json.dumps({"schema_version": "1", "settings": {"threads": 6, "memory": 12}}), encoding="utf-8")
        res = _run_f05_cli(["--config", str(cfg_file), "--print-config", "--print-config-format", "text"])
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertRegex(res.stdout, r"threads\s+6\s+config")
        self.assertRegex(res.stdout, r"memory\s+12\s+config")

    def test_03_auto_threads_and_memory_resolution(self) -> None:
        """Auto resolution assigns requested 'auto', concrete positive integers, and auto-detected source."""
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "t_req=${THREADS_REQUESTED}|t_src=${THREADS_SOURCE}"
echo "m_req=${MEMORY_REQUESTED}|m_src=${MEMORY_SOURCE}"
echo "t_eff=${THREADS_EFFECTIVE}|m_eff=${MEMORY_EFFECTIVE}"
"""
        res = _run_f05_bash(code)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("t_req=auto|t_src=auto-detected", res.stdout)
        self.assertIn("m_req=auto|m_src=auto-detected", res.stdout)
        lines = res.stdout.strip().splitlines()
        eff_line = [l for l in lines if l.startswith("t_eff=")][0]
        parts = dict(p.split("=") for p in eff_line.split("|"))
        self.assertTrue(int(parts["t_eff"]) >= 1)
        self.assertTrue(int(parts["m_eff"]) >= 4)

    def test_04_auto_threads_with_explicit_memory(self) -> None:
        """--threads auto with explicit -m resolves threads to auto-detected and memory to cli."""
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="cli"
MEMORY_REQUESTED="32"
MEMORY_RAW_SOURCE="cli"
resolve_effective_resources || exit $?
echo "t_req=${THREADS_REQUESTED}|t_src=${THREADS_SOURCE}"
echo "m_req=${MEMORY_REQUESTED}|m_eff=${MEMORY_EFFECTIVE}|m_src=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("t_req=auto|t_src=auto-detected", res.stdout)
        self.assertIn("m_req=32|m_eff=32|m_src=cli", res.stdout)

    def test_05_explicit_threads_with_auto_memory(self) -> None:
        """-t with --memory auto resolves threads to cli and memory to auto-detected."""
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="4"
THREADS_RAW_SOURCE="cli"
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="cli"
resolve_effective_resources || exit $?
echo "t_req=${THREADS_REQUESTED}|t_eff=${THREADS_EFFECTIVE}|t_src=${THREADS_SOURCE}"
echo "m_req=${MEMORY_REQUESTED}|m_src=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("t_req=4|t_eff=4|t_src=cli", res.stdout)
        self.assertIn("m_req=auto|m_src=auto-detected", res.stdout)

    def test_06_invalid_threads_zero_fails(self) -> None:
        """--threads 0 is rejected with exit code 2."""
        res = _run_f05_cli(["--threads", "0"])
        self.assertEqual(res.returncode, 2)
        self.assertIn("--threads requires a positive integer or 'auto'", res.stderr)

    def test_07_invalid_threads_negative_fails(self) -> None:
        """--threads -1 is rejected with exit code 2."""
        res = _run_f05_cli(["--threads", "-1"])
        self.assertEqual(res.returncode, 2)
        self.assertIn("--threads requires a positive integer or 'auto'", res.stderr)

    def test_08_invalid_threads_malformed_fails(self) -> None:
        """--threads non-number is rejected with exit code 2."""
        res = _run_f05_cli(["--threads", "invalid_cores"])
        self.assertEqual(res.returncode, 2)
        self.assertIn("--threads requires a positive integer or 'auto'", res.stderr)

    def test_09_invalid_memory_zero_fails(self) -> None:
        """--memory 0 is rejected with exit code 2."""
        res = _run_f05_cli(["--memory", "0"])
        self.assertEqual(res.returncode, 2)
        self.assertIn("--memory requires a positive integer (GB) or 'auto'", res.stderr)

    def test_10_invalid_memory_negative_fails(self) -> None:
        """--memory -4 is rejected with exit code 2."""
        res = _run_f05_cli(["--memory", "-4"])
        self.assertEqual(res.returncode, 2)
        self.assertIn("--memory requires a positive integer (GB) or 'auto'", res.stderr)

    def test_11_invalid_memory_malformed_fails(self) -> None:
        """--memory non-number is rejected with exit code 2."""
        res = _run_f05_cli(["--memory", "eight_gb"])
        self.assertEqual(res.returncode, 2)
        self.assertIn("--memory requires a positive integer (GB) or 'auto'", res.stderr)

    def test_12_explicit_equal_to_default_remains_explicit(self) -> None:
        """Explicitly passing default value ('auto') is tracked as explicit in CLI."""
        res = _run_f05_cli(["--threads", "auto", "--memory", "auto", "--internal-dump-state"])
        self.assertEqual(res.returncode, 0, res.stderr)
        data = json.loads(res.stdout)
        self.assertIn("threads", data["explicit_fields"])
        self.assertIn("memory", data["explicit_fields"])

    def test_13_parser_default_does_not_override_config(self) -> None:
        """Omitted CLI options do not overwrite config values with parser defaults."""
        cfg_file = self.tmp_path / "custom_res.json"
        cfg_file.write_text(json.dumps({"schema_version": "1", "settings": {"threads": 16, "memory": 64}}), encoding="utf-8")
        res = _run_f05_cli(["--config", str(cfg_file), "--print-config", "--print-config-format", "json"])
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["threads"]["value"], 16)
        self.assertEqual(cfg["threads"]["source"], "config")
        self.assertEqual(cfg["memory"]["value"], 64)
        self.assertEqual(cfg["memory"]["source"], "config")

    def test_14_explicit_cli_overrides_config(self) -> None:
        """Explicit CLI option overrides config setting."""
        cfg_file = self.tmp_path / "custom_res.json"
        cfg_file.write_text(json.dumps({"schema_version": "1", "settings": {"threads": 16, "memory": 64}}), encoding="utf-8")
        res = _run_f05_cli(["--config", str(cfg_file), "-t", "4", "--print-config", "--print-config-format", "json"])
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["threads"]["value"], 4)
        self.assertEqual(cfg["threads"]["source"], "cli")
        self.assertEqual(cfg["memory"]["value"], 64)
        self.assertEqual(cfg["memory"]["source"], "config")

    def test_15_environment_source_tracking(self) -> None:
        """Environment variable THREADS is recognized with source 'environment' when CLI omitted."""
        res = _run_f05_cli(["--print-config", "--print-config-format", "json"], env={"THREADS": "12"})
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["threads"]["value"], 12)
        self.assertEqual(cfg["threads"]["source"], "environment")

    def test_16_resolution_idempotent_before_freeze(self) -> None:
        """Multiple calls to resolve_effective_resources before freeze yield identical results."""
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="8"
THREADS_RAW_SOURCE="cli"
MEMORY_REQUESTED="16"
MEMORY_RAW_SOURCE="cli"
resolve_effective_resources || exit 1
t1="${THREADS_EFFECTIVE}|${THREADS_SOURCE}"
m1="${MEMORY_EFFECTIVE}|${MEMORY_SOURCE}"
resolve_effective_resources || exit 2
t2="${THREADS_EFFECTIVE}|${THREADS_SOURCE}"
m2="${MEMORY_EFFECTIVE}|${MEMORY_SOURCE}"
[[ "${t1}" == "${t2}" && "${m1}" == "${m2}" ]] || exit 3
echo "idempotent_ok"
"""
        res = _run_f05_bash(code)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("idempotent_ok", res.stdout)

    def test_17_post_freeze_threads_mutation_rejected_exit_3(self) -> None:
        """Modifying THREADS after freeze is detected and rejected with exit code 3."""
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="8"
THREADS_RAW_SOURCE="cli"
MEMORY_REQUESTED="16"
MEMORY_RAW_SOURCE="cli"
resolve_effective_resources || exit 1
freeze_effective_configuration "dummy_digest"
verify_effective_resources_frozen || exit 2
THREADS=4
verify_effective_resources_frozen || exit $?
"""
        res = _run_f05_bash(code)
        self.assertEqual(res.returncode, 3)
        self.assertIn("Mutation after resource freeze detected", res.stderr)

    def test_18_post_freeze_memory_mutation_rejected_exit_3(self) -> None:
        """Modifying MEMORY after freeze is detected and rejected with exit code 3."""
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="8"
THREADS_RAW_SOURCE="cli"
MEMORY_REQUESTED="16"
MEMORY_RAW_SOURCE="cli"
resolve_effective_resources || exit 1
freeze_effective_configuration "dummy_digest"
verify_effective_resources_frozen || exit 2
MEMORY=32
verify_effective_resources_frozen || exit $?
"""
        res = _run_f05_bash(code)
        self.assertEqual(res.returncode, 3)
        self.assertIn("Mutation after resource freeze detected", res.stderr)

    def test_19_mutation_tests_never_write_repo_metagenomics_out(self) -> None:
        """F-05 bash exit-3 mutation tests write fallback logs strictly to isolated temp OUTDIR, never repo metagenomics_out."""
        repo_out = REPO_ROOT / "metagenomics_out"

        def _snapshot(root: Path) -> Optional[list]:
            if not root.exists():
                return None
            items = []
            for p in sorted(root.rglob("*")):
                st = p.lstat()
                items.append((str(p.relative_to(root)), st.st_mode, st.st_size, st.st_mtime_ns))
            return items

        before = _snapshot(repo_out)
        self.test_17_post_freeze_threads_mutation_rejected_exit_3()
        self.test_18_post_freeze_memory_mutation_rejected_exit_3()
        after = _snapshot(repo_out)
        self.assertEqual(before, after)


class TestF05ModeParity(unittest.TestCase):
    """Parity across --plan, --dry-run, and normal execution modes (Section K)."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f05_parity_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_01_mode_parity_under_controlled_injection(self) -> None:
        """--plan, --dry-run, and execution resolve identical effective resources (8 threads, 12 GB, cgroup)."""
        cg_dir = self.fx.root / "parity_cgroup"
        cg_dir.mkdir(parents=True, exist_ok=True)
        (cg_dir / "cpu.max").write_text("800000 100000\n", encoding="utf-8")
        (cg_dir / "memory.max").write_text("12884901888\n", encoding="utf-8")

        extra_env = {
            "SLURM_CPUS_PER_TASK": "16",
            "SLURM_MEM_PER_NODE": "32768",
            "METANEXUS_CGROUP_DIR": str(cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
            "METANEXUS_TEST_DETECTED_MEM_GB": "64",
        }
        base_args = [
            "--engine", "mamba",
            "--reads-dir", str(self.fx.reads_dir),
            "--outdir", str(self.fx.outdir),
            "--threads", "auto",
            "--memory", "auto",
            "--tmpdir", str(self.fx.tmpdir),
            "--kraken2-db", str(self.fx.kraken_db),
            "--no-mapping",
            "--no-binning",
            "--no-reassembly",
            "--no-checkm2",
            "--no-mag-filtering",
            "--no-gtdbtk",
            "--no-coverm",
            "--no-summary",
        ]

        # 1. Mode: --plan
        plan_outdir = self.fx.root / "plan_outdir"
        plan_args = ["--plan", "--plan-format", "json"] + list(base_args)
        plan_args[plan_args.index(str(self.fx.outdir))] = str(plan_outdir)
        res_plan = self.fx.run_cli(plan_args, extra_env=extra_env)
        self.assertEqual(res_plan.returncode, 0, res_plan.stderr)
        self.assertFalse(plan_outdir.exists(), "--plan must not create OUTDIR")
        plan_json = json.loads(res_plan.stdout)
        self.assertTrue(plan_json["executable"])

        # 2. Mode: --dry-run
        dry_outdir = self.fx.root / "dry_outdir"
        dry_args = ["--dry-run"] + list(base_args)
        dry_args[dry_args.index(str(self.fx.outdir))] = str(dry_outdir)
        res_dry = self.fx.run_cli(dry_args, extra_env=extra_env)
        self.assertEqual(res_dry.returncode, 0, res_dry.stderr)
        self.assertFalse(dry_outdir.exists(), "--dry-run must not create OUTDIR")

        # 3. Mode: Normal execution
        res_exec = self.fx.run_cli(base_args, extra_env=extra_env)
        self.assertEqual(res_exec.returncode, 0, res_exec.stderr)
        self.assertTrue(self.fx.outdir.exists())

        # Verify megahit checkpoint manifest in outdir contains concrete values 8 and 12
        megahit_cfg = self.fx.outdir / ".checkpoints" / "02_megahit.config"
        self.assertTrue(megahit_cfg.exists())
        manifest = _parse_kv_manifest(megahit_cfg)
        self.assertEqual(manifest.get("threads"), "8")
        self.assertEqual(manifest.get("memory"), "12")
        self.assertEqual(manifest.get("threads_requested"), "auto")
        self.assertEqual(manifest.get("threads_effective"), "8")
        self.assertEqual(manifest.get("threads_source"), "cgroup")
        self.assertEqual(manifest.get("memory_requested"), "auto")
        self.assertEqual(manifest.get("memory_effective"), "12")
        self.assertEqual(manifest.get("memory_source"), "cgroup")

        # 4. Mode: Post-Run 1 Plan reports reuse
        res_plan_post = self.fx.run_cli(["--plan", "--plan-format", "json"] + base_args, extra_env=extra_env)
        self.assertEqual(res_plan_post.returncode, 0, res_plan_post.stderr)
        plan_post_data = json.loads(res_plan_post.stdout)
        stages_post = {s["stage_id"]: s for s in plan_post_data["plan"]}
        self.assertEqual(stages_post["01_fastp"]["planned_action"], "reuse")
        self.assertEqual(stages_post["02_megahit"]["planned_action"], "reuse")
        self.assertEqual(stages_post["03_kraken2"]["planned_action"], "reuse")

        # 5. Mode: Post-Run 1 Dry-run reuses
        stubs_after_run1 = len(self.fx.stub_invocations())
        res_dry_post = self.fx.run_cli(["--dry-run"] + base_args, extra_env=extra_env)
        self.assertEqual(res_dry_post.returncode, 0, res_dry_post.stderr)
        self.assertEqual(len(self.fx.stub_invocations()), stubs_after_run1)

        # 6. Mode: Run 2 live reuses
        res_exec2 = self.fx.run_cli(base_args, extra_env=extra_env)
        self.assertEqual(res_exec2.returncode, 0, res_exec2.stderr)
        self.assertEqual(len(self.fx.stub_invocations()), stubs_after_run1)


class TestF05CheckpointCycle(unittest.TestCase):
    """Checkpoint writing, reuse, and sensitivity to effective resource changes (Section L)."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="metanexus_f05_cycle_")
        self.fx = StubPipelineFixture(Path(self._tmp.name))

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_01_cycle_reuse_and_sensitivity(self) -> None:
        """Run 1 auto writes effective values; Plan/Dry-run/Run 2 reuse; resource change reruns sensitive stages."""
        cg_dir = self.fx.root / "cycle_cgroup"
        cg_dir.mkdir(parents=True, exist_ok=True)
        (cg_dir / "cpu.max").write_text("800000 100000\n", encoding="utf-8")
        (cg_dir / "memory.max").write_text("17179869184\n", encoding="utf-8")

        env_run1 = {
            "METANEXUS_CGROUP_DIR": str(cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
            "METANEXUS_TEST_DETECTED_MEM_GB": "64",
        }
        args = [
            "--engine", "mamba",
            "--reads-dir", str(self.fx.reads_dir),
            "--outdir", str(self.fx.outdir),
            "--threads", "auto",
            "--memory", "auto",
            "--tmpdir", str(self.fx.tmpdir),
            "--kraken2-db", str(self.fx.kraken_db),
            "--no-mapping",
            "--no-binning",
            "--no-reassembly",
            "--no-checkm2",
            "--no-mag-filtering",
            "--no-gtdbtk",
            "--no-coverm",
            "--no-summary",
        ]

        # Invoc 1: Live execution
        res1 = self.fx.run_cli(args, extra_env=env_run1)
        self.assertEqual(res1.returncode, 0, res1.stderr)
        stubs_after_run1 = len(self.fx.stub_invocations())
        self.assertTrue(stubs_after_run1 > 0)

        # Invoc 2: Plan mode evaluates checkpoints and plans reuse
        res_plan = self.fx.run_cli(["--plan", "--plan-format", "json"] + args, extra_env=env_run1)
        self.assertEqual(res_plan.returncode, 0, res_plan.stderr)
        plan_data = json.loads(res_plan.stdout)
        stages = {s["stage_id"]: s for s in plan_data["plan"]}
        self.assertEqual(stages["01_fastp"]["planned_action"], "reuse")
        self.assertEqual(stages["02_megahit"]["planned_action"], "reuse")
        self.assertEqual(stages["03_kraken2"]["planned_action"], "reuse")

        # Invoc 3: Dry-run mode evaluates and reuses without running stubs
        res_dry = self.fx.run_cli(["--dry-run"] + args, extra_env=env_run1)
        self.assertEqual(res_dry.returncode, 0, res_dry.stderr)
        self.assertEqual(len(self.fx.stub_invocations()), stubs_after_run1)

        # Invoc 4: Second live run reuses all checkpoints
        res2 = self.fx.run_cli(args, extra_env=env_run1)
        self.assertEqual(res2.returncode, 0, res2.stderr)
        self.assertEqual(len(self.fx.stub_invocations()), stubs_after_run1)

        # Invoc 5: Effective resource change (e.g. cgroup cpu 8 -> 4 cores)
        (cg_dir / "cpu.max").write_text("400000 100000\n", encoding="utf-8")
        res_plan_changed = self.fx.run_cli(["--plan", "--plan-format", "json"] + args, extra_env=env_run1)
        self.assertEqual(res_plan_changed.returncode, 0, res_plan_changed.stderr)
        plan_changed = json.loads(res_plan_changed.stdout)
        stages_changed = {s["stage_id"]: s for s in plan_changed["plan"]}
        # Megahit specifies threads in its manifest, so changing threads invalidates it
        self.assertEqual(stages_changed["02_megahit"]["planned_action"], "run")

    def test_02_provenance_change_does_not_invalidate_checkpoints(self) -> None:
        """Changing resource provenance while keeping effective value does not invalidate checkpoints."""
        args_cli = [
            "--engine", "mamba",
            "--reads-dir", str(self.fx.reads_dir),
            "--outdir", str(self.fx.outdir),
            "--threads", "8",
            "--memory", "16",
            "--tmpdir", str(self.fx.tmpdir),
            "--kraken2-db", str(self.fx.kraken_db),
            "--no-mapping",
            "--no-binning",
            "--no-reassembly",
            "--no-checkm2",
            "--no-mag-filtering",
            "--no-gtdbtk",
            "--no-coverm",
            "--no-summary",
        ]

        # Run 1: with CLI explicit (source=cli)
        res1 = self.fx.run_cli(args_cli)
        self.assertEqual(res1.returncode, 0, res1.stderr)
        stubs_after_run1 = len(self.fx.stub_invocations())

        # Run 2: with config file (source=config), omitting CLI -t and -m
        cfg_file = self.fx.root / "equiv_res.json"
        cfg_file.write_text(json.dumps({"schema_version": "1", "settings": {"threads": 8, "memory": 16}}), encoding="utf-8")
        args_cfg = [
            "--config", str(cfg_file),
            "--engine", "mamba",
            "--reads-dir", str(self.fx.reads_dir),
            "--outdir", str(self.fx.outdir),
            "--tmpdir", str(self.fx.tmpdir),
            "--kraken2-db", str(self.fx.kraken_db),
            "--no-mapping",
            "--no-binning",
            "--no-reassembly",
            "--no-checkm2",
            "--no-mag-filtering",
            "--no-gtdbtk",
            "--no-coverm",
            "--no-summary",
        ]
        res_plan = self.fx.run_cli(["--plan", "--plan-format", "json"] + args_cfg)
        self.assertEqual(res_plan.returncode, 0, res_plan.stderr)
        plan_data = json.loads(res_plan.stdout)
        stages = {s["stage_id"]: s for s in plan_data["plan"]}
        self.assertEqual(stages["02_megahit"]["planned_action"], "reuse")


class TestF05ReadOnly(unittest.TestCase):
    """Read-only guarantees for --plan and --dry-run (Section M)."""

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory(prefix="metanexus_f05_readonly_")
        self.tmp_path = Path(self.tmp.name)
        self.fx = StubPipelineFixture(self.tmp_path)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_01_missing_outdir_remains_absent_under_plan_with_auto(self) -> None:
        """Missing OUTDIR is not created when --plan is invoked with --threads auto --memory auto."""
        nonexistent_out = self.tmp_path / "never_created_plan_out"
        args = [
            "--plan",
            "--reads-dir", str(self.fx.reads_dir),
            "--outdir", str(nonexistent_out),
            "--threads", "auto",
            "--memory", "auto",
            "--tmpdir", str(self.fx.tmpdir),
        ]
        res = self.fx.run_cli(args)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertFalse(nonexistent_out.exists(), f"OUTDIR {nonexistent_out} was created by --plan")

    def test_02_missing_outdir_remains_absent_under_dry_run_with_auto(self) -> None:
        """Missing OUTDIR is not created when --dry-run is invoked with --threads auto --memory auto."""
        nonexistent_out = self.tmp_path / "never_created_dry_out"
        args = [
            "--dry-run",
            "--reads-dir", str(self.fx.reads_dir),
            "--outdir", str(nonexistent_out),
            "--threads", "auto",
            "--memory", "auto",
            "--tmpdir", str(self.fx.tmpdir),
        ]
        res = self.fx.run_cli(args)
        self.assertFalse(nonexistent_out.exists(), f"OUTDIR {nonexistent_out} was created by --dry-run")


class TestF05CgroupAndScheduler(unittest.TestCase):
    """Cgroup v1/v2 and Scheduler resource resolution detection (Section N)."""

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory(prefix="metanexus_f05_cgroup_")
        self.tmp_path = Path(self.tmp.name)
        self.cg_dir = self.tmp_path / "fake_cgroup"
        self.cg_dir.mkdir(parents=True, exist_ok=True)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_01_slurm_cpus_per_task_scheduler_detection(self) -> None:
        """SLURM_CPUS_PER_TASK detected as scheduler CPU source."""
        code = """
detect_cpu_resources
echo "cores=${DETECTED_CORES}|src=${DETECTED_CORES_SOURCE}"
"""
        res = _run_f05_bash(code, env={"SLURM_CPUS_PER_TASK": "16", "METANEXUS_TEST_DETECTED_CORES": "32"})
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("cores=16|src=scheduler", res.stdout)

    def test_02_pbs_np_scheduler_detection(self) -> None:
        """PBS_NP detected as scheduler CPU source."""
        code = """
detect_cpu_resources
echo "cores=${DETECTED_CORES}|src=${DETECTED_CORES_SOURCE}"
"""
        res = _run_f05_bash(code, env={"PBS_NP": "12", "METANEXUS_TEST_DETECTED_CORES": "32"})
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("cores=12|src=scheduler", res.stdout)

    def test_03_slurm_mem_per_node_scheduler_detection(self) -> None:
        """SLURM_MEM_PER_NODE in MB converted to GiB and detected as scheduler source."""
        code = """
detect_memory_resources
echo "mem=${DETECTED_MEM_GB}|src=${DETECTED_MEM_SOURCE}"
"""
        # 32768 MB / 1024 = 32 GiB
        res = _run_f05_bash(code, env={"SLURM_MEM_PER_NODE": "32768", "METANEXUS_TEST_DETECTED_MEM_GB": "64"})
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("mem=32|src=scheduler", res.stdout)

    def test_04_cgroup_v2_cpu_max_detection(self) -> None:
        """Cgroup v2 cpu.max quota/period calculates cores with source cgroup."""
        # 400000 quota / 100000 period = 4 cores
        (self.cg_dir / "cpu.max").write_text("400000 100000\n", encoding="utf-8")
        code = """
detect_cpu_resources
echo "cores=${DETECTED_CORES}|src=${DETECTED_CORES_SOURCE}"
"""
        res = _run_f05_bash(code, env={"METANEXUS_CGROUP_DIR": str(self.cg_dir), "METANEXUS_TEST_DETECTED_CORES": "32"})
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("cores=4|src=cgroup", res.stdout)

    def test_05_cgroup_v2_cpu_max_unlimited_fallback(self) -> None:
        """Cgroup v2 cpu.max 'max' falls through to host fallback."""
        (self.cg_dir / "cpu.max").write_text("max 100000\n", encoding="utf-8")
        code = """
detect_cpu_resources
echo "src=${DETECTED_CORES_SOURCE}"
"""
        res = _run_f05_bash(code, env={"METANEXUS_CGROUP_DIR": str(self.cg_dir), "METANEXUS_TEST_DETECTED_CORES": "32"})
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("src=auto-detected", res.stdout)

    def test_06_cgroup_v2_memory_max_detection(self) -> None:
        """Cgroup v2 memory.max converts bytes to integer GiB with source cgroup."""
        # 16 GiB = 17179869184 bytes
        (self.cg_dir / "memory.max").write_text("17179869184\n", encoding="utf-8")
        code = """
detect_memory_resources
echo "mem=${DETECTED_MEM_GB}|src=${DETECTED_MEM_SOURCE}"
"""
        res = _run_f05_bash(code, env={"METANEXUS_CGROUP_DIR": str(self.cg_dir), "METANEXUS_TEST_DETECTED_MEM_GB": "64"})
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("mem=16|src=cgroup", res.stdout)

    def test_07_cgroup_v2_memory_max_unlimited_fallback(self) -> None:
        """Cgroup v2 memory.max 'max' falls through to host fallback."""
        (self.cg_dir / "memory.max").write_text("max\n", encoding="utf-8")
        code = """
detect_memory_resources
echo "src=${DETECTED_MEM_SOURCE}"
"""
        res = _run_f05_bash(code, env={"METANEXUS_CGROUP_DIR": str(self.cg_dir), "METANEXUS_TEST_DETECTED_MEM_GB": "32"})
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("src=auto-detected", res.stdout)

    def test_08_cgroup_v1_cpu_cfs_detection(self) -> None:
        """Cgroup v1 cpu.cfs_quota_us and cpu.cfs_period_us calculate cores with source cgroup."""
        (self.cg_dir / "cpu.cfs_quota_us").write_text("200000\n", encoding="utf-8")
        (self.cg_dir / "cpu.cfs_period_us").write_text("100000\n", encoding="utf-8")
        code = """
detect_cpu_resources
echo "cores=${DETECTED_CORES}|src=${DETECTED_CORES_SOURCE}"
"""
        res = _run_f05_bash(code, env={"METANEXUS_CGROUP_DIR": str(self.cg_dir), "METANEXUS_TEST_DETECTED_CORES": "32"})
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("cores=2|src=cgroup", res.stdout)

    def test_09_cgroup_v1_memory_limit_detection(self) -> None:
        """Cgroup v1 memory.limit_in_bytes converts bytes to GiB with source cgroup."""
        # 8 GiB = 8589934592 bytes
        (self.cg_dir / "memory.limit_in_bytes").write_text("8589934592\n", encoding="utf-8")
        code = """
detect_memory_resources
echo "mem=${DETECTED_MEM_GB}|src=${DETECTED_MEM_SOURCE}"
"""
        res = _run_f05_bash(code, env={"METANEXUS_CGROUP_DIR": str(self.cg_dir), "METANEXUS_TEST_DETECTED_MEM_GB": "64"})
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("mem=8|src=cgroup", res.stdout)

    def test_10_cgroup_v1_memory_limit_unlimited_fallback(self) -> None:
        """Cgroup v1 huge unlimited limit falls through to host fallback."""
        (self.cg_dir / "memory.limit_in_bytes").write_text("9223372036854771712\n", encoding="utf-8")
        code = """
detect_memory_resources
echo "src=${DETECTED_MEM_SOURCE}"
"""
        res = _run_f05_bash(code, env={"METANEXUS_CGROUP_DIR": str(self.cg_dir), "METANEXUS_TEST_DETECTED_MEM_GB": "32"})
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("src=auto-detected", res.stdout)


class TestF05BExactOutcomes(unittest.TestCase):
    """Mandatory exact outcome scenarios from F-05B Sections 3, 4, and 5."""

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory(prefix="metanexus_f05b_exact_")
        self.tmp_path = Path(self.tmp.name)
        self.cg_dir = self.tmp_path / "cgroup"
        self.cg_dir.mkdir(parents=True, exist_ok=True)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    # Section 3: CPU cases
    def test_s3_01_sched16_cg8_host32_threads8_cgroup(self) -> None:
        (self.cg_dir / "cpu.max").write_text("800000 100000\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_CPUS_PER_TASK": "16",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=8|source=cgroup", res.stdout)

    def test_s3_02_sched8_cg16_host32_threads8_scheduler(self) -> None:
        (self.cg_dir / "cpu.max").write_text("1600000 100000\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_CPUS_PER_TASK": "8",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=8|source=scheduler", res.stdout)

    def test_s3_03_sched16_nocg_host32_threads16_scheduler(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_CPUS_PER_TASK": "16",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=16|source=scheduler", res.stdout)

    def test_s3_04_nosched_cg8_host32_threads8_cgroup(self) -> None:
        (self.cg_dir / "cpu.max").write_text("800000 100000\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=8|source=cgroup", res.stdout)

    def test_s3_05_nosched_nocg_host16_threads14_autodetected(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "16",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=14|source=auto-detected", res.stdout)

    def test_s3_11_sched8_cg8_host32_threads8_cgroup(self) -> None:
        (self.cg_dir / "cpu.max").write_text("800000 100000\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_CPUS_PER_TASK": "8",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=8|source=cgroup", res.stdout)

    # Section 3: Memory cases
    def test_s3_06_sched32_cg12_host64_mem12_cgroup(self) -> None:
        (self.cg_dir / "memory.max").write_text("12884901888\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_MEM_PER_NODE": "32768",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "64",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=12|source=cgroup", res.stdout)

    def test_s3_07_sched12_cg32_host64_mem12_scheduler(self) -> None:
        (self.cg_dir / "memory.max").write_text("34359738368\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_MEM_PER_NODE": "12288",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "64",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=12|source=scheduler", res.stdout)

    def test_s3_08_sched32_nocg_host64_mem32_scheduler(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_MEM_PER_NODE": "32768",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "64",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=32|source=scheduler", res.stdout)

    def test_s3_09_nosched_cg12_host64_mem12_cgroup(self) -> None:
        (self.cg_dir / "memory.max").write_text("12884901888\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "64",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=12|source=cgroup", res.stdout)

    def test_s3_10_nosched_nocg_host32_mem27_autodetected(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=27|source=auto-detected", res.stdout)

    def test_s3_12_sched12_cg12_host64_mem12_cgroup(self) -> None:
        (self.cg_dir / "memory.max").write_text("12884901888\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_MEM_PER_NODE": "12288",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "64",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=12|source=cgroup", res.stdout)

    # Section 4: Low-memory exact outcomes
    def test_s4_01_cg2_host2plus_mem2_cgroup(self) -> None:
        (self.cg_dir / "memory.max").write_text("2147483648\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=2|source=cgroup", res.stdout)

    def test_s4_02_sched3_host3plus_mem3_scheduler(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_MEM_PER_NODE": "3072",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=3|source=scheduler", res.stdout)

    def test_s4_03_sched32_cg2_host64_mem2_cgroup(self) -> None:
        (self.cg_dir / "memory.max").write_text("2147483648\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_MEM_PER_NODE": "32768",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "64",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=2|source=cgroup", res.stdout)

    def test_s4_04_hostonly3_mem3_autodetected(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "3",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=3|source=auto-detected", res.stdout)

    def test_s4_05_sub_1_gib_operational_failure_before_outdir(self) -> None:
        (self.cg_dir / "memory.max").write_text("500000000\n", encoding="utf-8")
        nonexistent_out = self.tmp_path / "never_created_out"
        res = _run_f05_cli([
            "--outdir", str(nonexistent_out),
            "--reads-dir", "tests/fixtures/smoke/reads",
            "--threads", "auto",
            "--memory", "auto",
        ], env={"METANEXUS_CGROUP_DIR": str(self.cg_dir)})
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("below the minimum operational requirement of 1 GiB", res.stderr)
        self.assertIn("500000000 bytes", res.stderr)
        self.assertFalse(nonexistent_out.exists(), "OUTDIR must not be created on sub-1-GiB operational failure")

    # Section 5: Explicit request outcomes
    def test_s5_01_detected_test_cores_4_threads16_cli(self) -> None:
        res = _run_f05_cli(["--threads", "16", "--print-config", "--print-config-format", "json"],
                           env={"METANEXUS_TEST_DETECTED_CORES": "4"})
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["threads"]["value"], 16)
        self.assertEqual(cfg["threads"]["source"], "cli")

    def test_s5_02_detected_test_mem_4_memory16_cli(self) -> None:
        res = _run_f05_cli(["--memory", "16", "--print-config", "--print-config-format", "json"],
                           env={"METANEXUS_TEST_DETECTED_MEM_GB": "4"})
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["memory"]["value"], 16)
        self.assertEqual(cfg["memory"]["source"], "cli")

    def test_s5_03_deprecated_test_threads_4_threads16_cli(self) -> None:
        res = _run_f05_cli(["--threads", "16", "--print-config", "--print-config-format", "json"],
                           env={"METANEXUS_TEST_THREADS_EFFECTIVE": "4"})
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["threads"]["value"], 16)
        self.assertEqual(cfg["threads"]["source"], "cli")

    def test_s5_04_deprecated_test_memory_4_memory16_cli(self) -> None:
        res = _run_f05_cli(["--memory", "16", "--print-config", "--print-config-format", "json"],
                           env={"METANEXUS_TEST_MEMORY_EFFECTIVE": "4"})
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["memory"]["value"], 16)
        self.assertEqual(cfg["memory"]["source"], "cli")

    def test_s5_05_config_threads12_detected_test_cores4_config(self) -> None:
        cfg_file = self.tmp_path / "threads12.json"
        cfg_file.write_text(json.dumps({"schema_version": "1", "settings": {"threads": 12}}), encoding="utf-8")
        res = _run_f05_cli(["--config", str(cfg_file), "--print-config", "--print-config-format", "json"],
                           env={"METANEXUS_TEST_DETECTED_CORES": "4"})
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["threads"]["value"], 12)
        self.assertEqual(cfg["threads"]["source"], "config")

    def test_s5_06_config_memory24_detected_test_mem4_config(self) -> None:
        cfg_file = self.tmp_path / "mem24.json"
        cfg_file.write_text(json.dumps({"schema_version": "1", "settings": {"memory": 24}}), encoding="utf-8")
        res = _run_f05_cli(["--config", str(cfg_file), "--print-config", "--print-config-format", "json"],
                           env={"METANEXUS_TEST_DETECTED_MEM_GB": "4"})
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["memory"]["value"], 24)
        self.assertEqual(cfg["memory"]["source"], "config")

    def test_s5_07_requested_auto_detected_test_cores4_threads4(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "4",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=4|source=auto-detected", res.stdout)

    def test_s5_08_requested_auto_detected_test_mem6_memory5(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "6",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=5|source=auto-detected", res.stdout)


class TestF05BCornerCases(unittest.TestCase):
    """Corner cases: malformed inputs, unlimited markers, coexisting schedulers, sub-1-GiB."""

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory(prefix="metanexus_f05b_corners_")
        self.tmp_path = Path(self.tmp.name)
        self.cg_dir = self.tmp_path / "cgroup"
        self.cg_dir.mkdir(parents=True, exist_ok=True)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_corner_01_malformed_slurm_cpu_falls_back(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_CPUS_PER_TASK": "invalid",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=30|source=auto-detected", res.stdout)

    def test_corner_02_malformed_slurm_mem_falls_back(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_MEM_PER_NODE": "bad_mem",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=27|source=auto-detected", res.stdout)

    def test_corner_03_malformed_cgroup_cpu_falls_back(self) -> None:
        (self.cg_dir / "cpu.max").write_text("abc def\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=30|source=auto-detected", res.stdout)

    def test_corner_04_unlimited_cgroup_cpu_max(self) -> None:
        (self.cg_dir / "cpu.max").write_text("max 100000\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=30|source=auto-detected", res.stdout)

    def test_corner_05_unlimited_cgroup_memory_max(self) -> None:
        (self.cg_dir / "memory.max").write_text("max\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=27|source=auto-detected", res.stdout)

    def test_corner_06_cgroup_v1_huge_unlimited_bytes(self) -> None:
        (self.cg_dir / "memory.limit_in_bytes").write_text("9223372036854771712\n", encoding="utf-8")
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("memory=27|source=auto-detected", res.stdout)

    def test_corner_07_slurm_and_pbs_simultaneous_slurm_selected(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
THREADS_REQUESTED="auto"
THREADS_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "threads=${THREADS_EFFECTIVE}|source=${THREADS_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_CPUS_PER_TASK": "16",
            "PBS_NP": "12",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_CORES": "32",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("threads=16|source=scheduler", res.stdout)
        self.assertIn("Both SLURM_CPUS_PER_TASK and PBS_NP detected; selecting Slurm", res.stderr)

    def test_corner_08_sub_1_gib_slurm_fails_operationally(self) -> None:
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "SLURM_MEM_PER_NODE": "512",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "32",
        })
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("below the minimum operational requirement of 1 GiB", res.stderr)
        self.assertIn("512 MiB", res.stderr)


class TestF05CFinalMinimumSub1GiB(unittest.TestCase):
    """F-05C Final minimum sub-1-GiB validation and candidate preservation tests (A through H)."""

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory(prefix="metanexus_f05c_sub1gib_")
        self.tmp_path = Path(self.tmp.name)
        self.cg_dir = self.tmp_path / "fake_cgroup"
        self.cg_dir.mkdir(parents=True, exist_ok=True)
        self._seq = 0

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _assert_sub1gib_operational_failure(
        self,
        env: Dict[str, str],
        expected_raw: str,
        expected_source: str,
    ) -> None:
        self._seq += 1
        nonexistent_out = self.tmp_path / f"never_created_{self._seq}"
        res_cli = _run_f05_cli([
            "--outdir", str(nonexistent_out),
            "--reads-dir", "tests/fixtures/smoke/reads",
            "--threads", "auto",
            "--memory", "auto",
        ], env=env)
        self.assertNotEqual(res_cli.returncode, 0, f"Expected nonzero exit, got 0. stdout:\n{res_cli.stdout}\nstderr:\n{res_cli.stderr}")
        self.assertIn("below the minimum operational requirement of 1 GiB", res_cli.stderr)
        self.assertIn(expected_raw, res_cli.stderr)
        self.assertIn(expected_source, res_cli.stderr)
        self.assertNotIn("MEMORY_EFFECTIVE=0", res_cli.stdout)
        self.assertNotIn("memory=0", res_cli.stdout)
        self.assertFalse(nonexistent_out.exists(), f"OUTDIR must not be created on sub-1-GiB failure: {nonexistent_out}")
        self.assertNotIn("Starting stage", res_cli.stdout)
        self.assertNotIn("Completed stage", res_cli.stdout)

        # Also verify in isolated bash resolution
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res_bash = _run_f05_bash(code, env=env)
        self.assertNotEqual(res_bash.returncode, 0)
        self.assertIn("below the minimum operational requirement of 1 GiB", res_bash.stderr)
        self.assertNotIn("memory=0", res_bash.stdout)

    def test_case_a_sched32_nocg_host512m_fails(self) -> None:
        """Case A: scheduler 32 GiB, no cgroup, host 512 MiB -> operational failure."""
        self._assert_sub1gib_operational_failure(
            env={
                "SLURM_MEM_PER_NODE": "32768",
                "METANEXUS_CGROUP_DIR": str(self.cg_dir),
                "METANEXUS_TEST_DETECTED_MEM_KB": "524288",
            },
            expected_raw="512 MiB",
            expected_source="auto-detected",
        )

    def test_case_b_sched32_cg12_host512m_fails(self) -> None:
        """Case B: scheduler 32 GiB, cgroup 12 GiB, host 512 MiB -> operational failure."""
        (self.cg_dir / "memory.max").write_text("12884901888\n", encoding="utf-8")
        self._assert_sub1gib_operational_failure(
            env={
                "SLURM_MEM_PER_NODE": "32768",
                "METANEXUS_CGROUP_DIR": str(self.cg_dir),
                "METANEXUS_TEST_DETECTED_MEM_KB": "524288",
            },
            expected_raw="512 MiB",
            expected_source="auto-detected",
        )

    def test_case_c_nosched_cg12_host512m_fails(self) -> None:
        """Case C: no scheduler, cgroup 12 GiB, host 512 MiB -> operational failure."""
        (self.cg_dir / "memory.max").write_text("12884901888\n", encoding="utf-8")
        self._assert_sub1gib_operational_failure(
            env={
                "METANEXUS_CGROUP_DIR": str(self.cg_dir),
                "METANEXUS_TEST_DETECTED_MEM_KB": "524288",
            },
            expected_raw="512 MiB",
            expected_source="auto-detected",
        )

    def test_case_d_sched32_nocg_host1gib_succeeds(self) -> None:
        """Case D: scheduler 32 GiB, no cgroup, host 1 GiB -> MEMORY_EFFECTIVE=1, source auto-detected."""
        env = {
            "SLURM_MEM_PER_NODE": "32768",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_KB": "1048576",
        }
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res_bash = _run_f05_bash(code, env=env)
        self.assertEqual(res_bash.returncode, 0, res_bash.stderr)
        self.assertIn("memory=1|source=auto-detected", res_bash.stdout)

    def test_case_e_sched32_nocg_host2gib_succeeds(self) -> None:
        """Case E: scheduler 32 GiB, no cgroup, host 2 GiB -> MEMORY_EFFECTIVE=2, source auto-detected."""
        env = {
            "SLURM_MEM_PER_NODE": "32768",
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_KB": "2097152",
        }
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res_bash = _run_f05_bash(code, env=env)
        self.assertEqual(res_bash.returncode, 0, res_bash.stderr)
        self.assertIn("memory=2|source=auto-detected", res_bash.stdout)

    def test_case_f_host_only_512m_fails(self) -> None:
        """Case F: host-only 512 MiB -> operational failure."""
        self._assert_sub1gib_operational_failure(
            env={
                "METANEXUS_CGROUP_DIR": str(self.cg_dir),
                "METANEXUS_TEST_DETECTED_MEM_KB": "524288",
            },
            expected_raw="512 MiB",
            expected_source="auto-detected",
        )

    def test_case_g_sched512m_host32gib_fails(self) -> None:
        """Case G: scheduler 512 MiB, host 32 GiB -> operational failure."""
        self._assert_sub1gib_operational_failure(
            env={
                "SLURM_MEM_PER_NODE": "512",
                "METANEXUS_CGROUP_DIR": str(self.cg_dir),
                "METANEXUS_TEST_DETECTED_MEM_GB": "32",
            },
            expected_raw="512 MiB",
            expected_source="scheduler",
        )

    def test_case_h_sched32gib_cg512m_host64gib_fails(self) -> None:
        """Case H: scheduler 32 GiB, cgroup 512 MiB, host 64 GiB -> operational failure."""
        (self.cg_dir / "memory.max").write_text("536870912\n", encoding="utf-8")
        self._assert_sub1gib_operational_failure(
            env={
                "SLURM_MEM_PER_NODE": "32768",
                "METANEXUS_CGROUP_DIR": str(self.cg_dir),
                "METANEXUS_TEST_DETECTED_MEM_GB": "64",
            },
            expected_raw="512 MiB",
            expected_source="cgroup",
        )

    def test_hook_does_not_override_explicit_cli(self) -> None:
        """Explicit CLI --memory 16 takes precedence over METANEXUS_TEST_DETECTED_MEM_KB."""
        res = _run_f05_cli(
            ["--memory", "16", "--print-config", "--print-config-format", "json"],
            env={"METANEXUS_TEST_DETECTED_MEM_KB": "524288"},
        )
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["memory"]["value"], 16)
        self.assertEqual(cfg["memory"]["source"], "cli")

    def test_hook_does_not_override_explicit_config(self) -> None:
        """Config file memory takes precedence over METANEXUS_TEST_DETECTED_MEM_KB."""
        cfg_file = self.tmp_path / "mem24_hook.json"
        cfg_file.write_text(json.dumps({"schema_version": "1", "settings": {"memory": 24}}), encoding="utf-8")
        res = _run_f05_cli(
            ["--config", str(cfg_file), "--print-config", "--print-config-format", "json"],
            env={"METANEXUS_TEST_DETECTED_MEM_KB": "524288"},
        )
        self.assertEqual(res.returncode, 0, res.stderr)
        cfg = json.loads(res.stdout)["effective_config"]
        self.assertEqual(cfg["memory"]["value"], 24)
        self.assertEqual(cfg["memory"]["source"], "config")

    def test_resource_source_rejects_bogus_value(self) -> None:
        """METANEXUS_TEST_RESOURCE_SOURCE ignores values outside auto-detected|scheduler|cgroup."""
        code = """
RESOURCES_ARE_FROZEN=false
MEMORY_REQUESTED="auto"
MEMORY_RAW_SOURCE="builtin"
resolve_effective_resources || exit $?
echo "memory=${MEMORY_EFFECTIVE}|source=${MEMORY_SOURCE}"
"""
        res = _run_f05_bash(code, env={
            "METANEXUS_CGROUP_DIR": str(self.cg_dir),
            "METANEXUS_TEST_DETECTED_MEM_GB": "32",
            "METANEXUS_TEST_RESOURCE_SOURCE": "bogus_label",
        })
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("source=auto-detected", res.stdout)
        self.assertNotIn("source=bogus_label", res.stdout)


if __name__ == "__main__":
    unittest.main()
