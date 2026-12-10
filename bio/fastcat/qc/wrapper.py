# coding: utf-8

"""Snakemake wrapper for running quality control with fastcat qc."""

__author__ = "Thibault Dayris"
__copyright__ = "Copyright 2026, Thibault Dayris"
__license__ = "MIT"

from os.path import isdir
from pathlib import Path
from shlex import quote
from snakemake.shell import shell
from snakemake_wrapper_utils.snakemake import get_format, is_arg, move_files
from tempfile import TemporaryDirectory

extra = snakemake.params.get("extra", "")
crabz_extra = snakemake.params.get("crabz_extra", "")
log = snakemake.log_fmt_shell(stdout=True, stderr=True, append=True)
expected_output_files = {}

# Input can be either a single/multiple fastq, or a directory of fastq files,
# or a single/multiple BAM, or a directory of BAM files,
# or a single/multiple file listing input files, or a directory of files listing inputs
input_formats = []
reads = snakemake.input.get("reads")
if reads:
    if not isinstance(reads, list):
        reads = [reads]
else:
    reads = []

for file_path in reads:
    # Avoid typing issues
    file_path = str(file_path)
    input_formats.append(get_format(file_path))
    if isdir(file_path) and not is_arg("--recurse", extra):
        extra += " --recurse"

# Detecting input format if possible
input_formats = list(set(input_formats))
if len(input_formats) > 1:
    raise ValueError("Provide either fastqs, bams, OR txt. Not a mix of them.")
elif input_formats[0] == "fastq":
    extra += f" --input-fmt='fastq'"
elif input_formats[0] == "bam":
    extra += f" --input-fmt='bam'"

# Optional IO file(s)
bed = snakemake.input.get("bed")
if bed:
    extra += f" --bed {quote(bed)}"

coverage_bed = snakemake.input.get("coverage_bed")
if coverage_bed:
    extra += f" --coverage-beds {coverage_bed} "
    if not is_arg("--coverage-names", extra):
        if not isinstance(coverage_bed, list):
            coverage_bed = [coverage_bed]

        names = [cov.replace(".gz", "").replace(".bed", "") for cov in coverage_bed]
        extra += f" --coverage-names {' '.join(names)}"


reads = snakemake.output.get("reads")
out_cmd = ""
# Fastq files are concatenated and sent to standard output
if reads:
    if input_formats[0] == "bam":
        raise ValueError("No reads output produced with bam input files.")
    out_cmd = f" > {quote(str(reads))}"
    if str(reads).endswith(".gz"):
        out_cmd = f" | crabz > {quote(str(reads))}"


with TemporaryDirectory() as tempdir:
    demux = snakemake.output.get("demux")
    if demux:
        # Demultiplexing creates unknown number of directories
        # Results are handled after fastcat command run.
        extra += f" --demultiplex"

    coverage = snakemake.output.get("coverage")
    if coverage:
        expected_output_files["coverage"] = f"{tempdir}/fastcat_qc/coverage"
        extra += f" --coverage"

    json_progress = snakemake.output.get("json_progress")
    if json_progress:
        extra += f" --jsonl-progress {quote(json_progress)}"
        expected_output_files["json_progress"] = f"{tempdir}/fastcat_qc/progress.jsonl"

    per_read = snakemake.output.get("per_read")
    if per_read:
        extra += f" --per-read"
        expected_output_files["per_read"] = f"{tempdir}/fastcat_qc/per_read.tsv"

    html = snakemake.output.get("html")
    if html:
        extra += f" --html-report"
        if not demux:
            expected_output_files["html"] = f"{tempdir}/fastcat_qc/fastcat_report.html"

    move_cmds: str = ""
    if len(list(expected_output_files.values())) > 0:
        move_cmds = " && "
        move_cmds += " && ".join(move_files(snakemake, expected_output_files))

    shell(
        "( fastcat qc --threads {snakemake.threads} {extra} {snakemake.input.reads} "
        "  --output '{tempdir}/fastcat_qc' {out_cmd} && tree {tempdir} {move_cmds} ) {log}"
    )

    if demux:
        if html:
            # Search and move html reports
            move_reports = ["mkdir --parent --verbose {html} {log}"]
            move_reports += [
                f"mv --verbose '{html_report}' '{html}/{demultiplexing_dir.name}_fastcat_report.html' {log}"
                for demultiplexing_dir in Path(f"{tempdir}/fastcat_qc").iterdir()
                if demultiplexing_dir.is_dir()
                and demultiplexing_dir.name.startswith("barcode")
                for html_report in demultiplexing_dir.iterdir()
                if html_report.name == "fastcat_report.html"
            ]
            if len(move_reports) == 1:
                shell("tree {tempdir} {log}")
                raise ValueError(f"Cloud not find any HTML report in {tempdir=}")
            shell(" && ".join(move_reports))

        # Search and move demultiplexing results
        move_demux = ["mkdir --parent --verbose {demux} {log}"]
        move_demux += [
            f"mv --verbose {demultiplexing_dir} {demux} {log}"
            for demultiplexing_dir in Path(f"{tempdir}/fastcat_qc").iterdir()
            if demultiplexing_dir.is_dir()
            and demultiplexing_dir.name.startswith("barcode")
        ]
        if len(move_demux) == 1:
            shell("tree {tempdir} {log}")
            raise ValueError(f"Could not find any barcode repository in {tempdir=}")
        shell(" && ".join(move_demux))
