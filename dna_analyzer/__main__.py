"""Command-line entry point for DNA Analyzer."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import sys
from zlib import error as ZlibError

from . import __version__, parse_sequences, summarize
from .quality import cycle_quality, dataset_summary, fastq_reports
from .report import render_html, sort_records


def read_source(path: Path) -> str:
    if path == Path("-"):
        return sys.stdin.buffer.read().decode("utf-8-sig")
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
            return stream.read()
    return path.read_text(encoding="utf-8-sig")


def write_csv(rows: list[dict], delimiter: str = ",") -> None:
    flattened = []
    for row in rows:
        cells = row.copy()
        name = cells.get("name", "")
        if name.lstrip().startswith(("=", "+", "-", "@")):
            cells["name"] = "'" + name
        bases = cells.pop("bases", {})
        cells.update(bases)
        flattened.append(cells)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(flattened[0]),
                            delimiter=delimiter, lineterminator="\n")
    writer.writeheader()
    writer.writerows(flattened)


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze DNA sequence composition and read quality.")
    parser.add_argument("--version", action="version", version=f"dna-analyzer {__version__}")
    parser.add_argument("file", type=Path, help="plain text, FASTA or FASTQ, optionally gzip-compressed, or - for stdin")
    views = parser.add_mutually_exclusive_group()
    views.add_argument("--summary", action="store_true", help="report dataset totals and length statistics")
    views.add_argument("--cycles", action="store_true", help="report FASTQ quality by read position")
    formatting = parser.add_mutually_exclusive_group()
    formatting.add_argument("--json", dest="format", action="store_const", const="json", help="emit JSON")
    formatting.add_argument("--csv", dest="format", action="store_const", const="csv", help="emit CSV")
    formatting.add_argument("--html", type=Path, metavar="FILE", help="create a standalone HTML report")
    formatting.add_argument("--validate-only", dest="format", action="store_const",
                            const="validate", help="check input and print the number of valid records")
    parser.add_argument("--sort", choices=("name", "length", "gc"), help="sort records by name or descending metric")
    parser.add_argument("--fastq", action="store_true", help="require four-line Phred+33 FASTQ input")
    args = parser.parse_args()
    if args.summary and args.html:
        parser.error("--html already includes both the summary and the record table")
    if args.summary and args.format == "validate":
        parser.error("--summary cannot be combined with --validate-only")
    if args.cycles and (args.html or args.format == "validate" or args.sort):
        parser.error("--cycles supports text, JSON, or CSV in cycle order")
    try:
        source = read_source(args.file)
        if args.cycles:
            reports = cycle_quality(source.replace("\r\n", "\n"))
        elif args.fastq or source.startswith("@"):
            reports = list(fastq_reports(source.replace("\r\n", "\n")))
        else:
            reports = [summarize(name, sequence) for name, sequence in parse_sequences(source)]
    except (OSError, ValueError, EOFError, ZlibError) as error:
        parser.error(str(error))

    if args.format == "validate":
        print(f"Valid records: {len(reports)}")
        return

    if args.sort:
        sort_records(reports, args.sort)
    if args.html:
        try:
            report = render_html(reports)
            with args.html.open("x", encoding="utf-8") as output:
                output.write(report)
        except OSError as error:
            parser.error(str(error))
        return

    summary = dataset_summary(reports) if args.summary else None
    if args.format == "json":
        print(json.dumps(summary if args.summary else reports, indent=2))
        return
    if args.format == "csv":
        write_csv([summary] if summary is not None else reports)
        return
    if args.cycles:
        write_csv(reports, delimiter="\t")
        return
    if summary is not None:
        for label, value in summary.items():
            if label == "bases":
                value = "  ".join(f"{base}={count}" for base, count in value.items())
            elif isinstance(value, float):
                value = f"{value:.2f}" + ("%" if label.endswith("_percent") else "")
            print(f"{label}\t{'n/a' if value is None else value}")
        return

    for report in reports:
        counts = "  ".join(f"{base}={count}" for base, count in report["bases"].items())
        gc = report["gc_percent"]
        formatted_gc = "n/a" if gc is None else f"{gc:.2f}%"
        quality = ""
        if "mean_phred" in report:
            quality = f"  mean Phred={report['mean_phred']:.2f}  Q30={report['q30_percent']:.2f}%"
        print(f"{report['name']}  length={report['length']}  {counts}  GC={formatted_gc}{quality}")


if __name__ == "__main__":
    main()
