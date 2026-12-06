"""Ordering and offline visualization for sequence quality metrics."""

from collections import Counter
from html import escape
from pathlib import Path
from string import Template

from .quality import dataset_summary


def sort_records(records: list[dict], by: str) -> None:
    if by == "name":
        records.sort(key=lambda row: row["name"].casefold())
    elif by == "length":
        records.sort(key=lambda row: row["length"], reverse=True)
    else:
        records.sort(key=lambda row: (row["gc_percent"] is not None, row["gc_percent"] or 0),
                     reverse=True)


def bars(items, maximum, suffix="") -> str:
    rows = []
    for label, value in items:
        width = 100 * value / maximum if value is not None else 0
        display = "n/a"
        if value is not None:
            display = f"{value:,.2f}{suffix}" if isinstance(value, float) else f"{value:,}"
        rows.append(
            f'<li><span>{escape(label)}</span><span class="track">'
            f'<span style="width:{width:.3f}%"></span></span>'
            f'<strong>{display}</strong></li>'
        )
    return "<ul class=\"chart\">" + "".join(rows) + "</ul>"


def length_histogram(records: list[dict], minimum: int, maximum: int) -> str:
    width = (maximum - minimum + 10) // 10
    counts = Counter((row["length"] - minimum) // width for row in records)
    bins = []
    for index, start in enumerate(range(minimum, maximum + 1, width)):
        end = min(start + width - 1, maximum)
        label = str(start) if start == end else f"{start}–{end}"
        bins.append((label, counts[index]))
    return bars(bins, max(counts.values()))


def render_html(records: list[dict]) -> str:
    summary = dataset_summary(records)
    metrics = [
        ("Records", f'{summary["records"]:,}'),
        ("Total bases", f'{summary["total_bases"]:,}'),
        ("N50", f'{summary["n50"]:,}'),
        ("Unknown bases", f'{summary["unknown_percent"]:.2f}%'),
    ]
    if "q30_percent" in summary:
        metrics.append(("Q30", f'{summary["q30_percent"]:.2f}%'))
    sample = records[:20]
    headers = ["Record", "Length", "A", "C", "G", "T", "N", "GC %"]
    quality = "q30_percent" in summary
    if quality:
        headers.extend(["Mean Phred", "Q30 %"])
    rows = []
    for row in records:
        values = [row["name"], row["length"], *(row["bases"][base] for base in "ACGTN"),
                  row["gc_percent"]]
        if quality:
            values.extend([row["mean_phred"], row["q30_percent"]])
        cells = ["n/a" if value is None else f"{value:.2f}" if isinstance(value, float)
                 else escape(str(value)) for value in values]
        rows.append("<tr>" + "".join(f"<td>{cell}</td>" for cell in cells) + "</tr>")

    template = Template(Path(__file__).with_name("report.html").read_text(encoding="utf-8"))
    return template.substitute(
        metrics="".join(f"<div><dt>{name}</dt><dd>{value}</dd></div>" for name, value in metrics),
        base_bars=bars(summary["bases"].items(), max(summary["bases"].values())),
        length_bars=bars(((row["name"], row["length"]) for row in sample), summary["max_length"]),
        length_histogram=length_histogram(records, summary["min_length"], summary["max_length"]),
        gc_bars=bars(((row["name"], row["gc_percent"]) for row in sample), 100, "%"),
        q30_chart=(
            "<section><h2>Q30 percentage</h2>"
            + bars(((row["name"], row["q30_percent"]) for row in sample), 100, "%")
            + "</section>"
            if quality else ""
        ),
        chart_note=f"Showing the first {len(sample):,} of {len(records):,} records.",
        headers="".join(f'<th scope="col">{heading}</th>' for heading in headers),
        rows="".join(rows),
    )
