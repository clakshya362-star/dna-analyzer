import csv
import gzip
import io
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from dna_analyzer import parse_sequences, summarize


class SequenceTests(unittest.TestCase):
    def test_plain_text_ignores_case_and_whitespace(self):
        self.assertEqual(list(parse_sequences("\na c\n gT n \n")), [("sequence", "ACGTN")])

    def test_fasta_preserves_names_and_order(self):
        self.assertEqual(
            list(parse_sequences(">first sample\nAC\nTG\n\n>second\nnn")),
            [("first sample", "ACTG"), ("second", "NN")],
        )

    def test_rejects_invalid_input(self):
        cases = [
            ("", "No DNA"),
            (">\nAC", "needs a name"),
            (">empty\n>next\nAC", "empty"),
            (">empty", "empty"),
            ("AC\n>next\nGT", "follows plain-text"),
            (">bad\nACU", "Line 2"),
        ]
        for source, message in cases:
            with self.subTest(source=source), self.assertRaisesRegex(ValueError, message):
                list(parse_sequences(source))

    def test_gc_uses_only_called_bases(self):
        result = summarize("example", "ACGGNN")
        self.assertEqual(result["length"], 6)
        self.assertEqual(result["bases"], {"A": 1, "C": 1, "G": 2, "T": 0, "N": 2})
        self.assertEqual(result["gc_percent"], 75.0)

    def test_all_unknown_gc_is_undefined(self):
        self.assertIsNone(summarize("unknown", "NN")["gc_percent"])


class CliTests(unittest.TestCase):
    def run_cli(self, path, *args, source=None):
        return subprocess.run(
            [sys.executable, "-X", "utf8", "-B", "-m", "dna_analyzer", str(path), *args],
            cwd=Path(__file__).resolve().parents[1],
            capture_output=True,
            encoding="utf-8",
            input=source,
        )

    def test_json_and_bom(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "input.fasta"
            path.write_text(">one\nGCN\n>two\nNN", encoding="utf-8-sig")
            result = self.run_cli(path, "--json")
        self.assertEqual(result.returncode, 0, result.stderr)
        reports = json.loads(result.stdout)
        self.assertEqual([(record["name"], record["gc_percent"]) for record in reports],
                         [("one", 100.0), ("two", None)])

    def test_text_output(self):
        result = self.run_cli("examples/sample.fasta")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("example-one  length=9  A=1  C=3  G=3  T=1  N=1  GC=75.00%", result.stdout)
        self.assertIn("GC=n/a", result.stdout)

    def test_missing_file(self):
        with TemporaryDirectory() as directory:
            result = self.run_cli(Path(directory) / "missing.fasta")
        self.assertEqual(result.returncode, 2)
        self.assertIn("missing.fasta", result.stderr)

    def test_invalid_later_record_produces_no_partial_output(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "bad.fasta"
            path.write_text(">valid\nAC\n>invalid\nAX", encoding="utf-8")
            result = self.run_cli(path)
        self.assertEqual(result.returncode, 2)
        self.assertEqual(result.stdout, "")
        self.assertIn("Line 4", result.stderr)

    def test_fastq_record_and_weighted_dataset_metrics(self):
        result = self.run_cli("examples/sample.fastq", "--json")
        self.assertEqual(result.returncode, 0, result.stderr)
        high, mixed = json.loads(result.stdout)
        self.assertEqual(high["mean_phred"], 40)
        self.assertEqual(mixed["mean_phred"], 20)
        self.assertEqual(mixed["q30_percent"], 50)

        result = self.run_cli("examples/sample.fastq", "--summary", "--json")
        self.assertEqual(result.returncode, 0, result.stderr)
        summary = json.loads(result.stdout)
        self.assertEqual(summary["total_bases"], 6)
        self.assertEqual(summary["n50"], 4)
        self.assertEqual(summary["median_length"], 3)
        self.assertEqual(summary["q30_bases"], 5)
        self.assertAlmostEqual(summary["q30_percent"], 100 * 5 / 6)
        self.assertEqual(summary["gc_percent"], 60)

    def test_n50_uses_cumulative_length(self):
        result = self.run_cli("-", "--summary", "--json", source=">a\nAAAA\n>b\nCCC\n>c\nGGG")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["n50"], 3)

    def test_gzip_stdin_and_csv(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "compressed.fasta.gz"
            with gzip.open(path, "wt", encoding="utf-8") as stream:
                stream.write(">sample, one\nACGC\n")
            result = self.run_cli(path, "--csv")
        self.assertEqual(result.returncode, 0, result.stderr)
        row, = csv.DictReader(io.StringIO(result.stdout))
        self.assertEqual(row["name"], "sample, one")
        self.assertEqual(row["C"], "2")
        self.assertEqual(row["gc_percent"], "75.0")

        result = self.run_cli("-", "--csv", source=">=1+1\nNN\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        row, = csv.DictReader(io.StringIO(result.stdout))
        self.assertEqual(row["name"], "'=1+1")
        self.assertEqual(row["gc_percent"], "")

    def test_malformed_fastq(self):
        cases = [
            ("@read\nAC\n+", "Line 1"),
            ("@read\nAX\n+\nII", "Line 2"),
            ("@read\nAC\n+other\nII", "Line 3"),
            ("@read\nAC\n+\nI", "Line 4"),
            ("@read\nAC\n+\nI ", "Line 4"),
        ]
        for source, message in cases:
            with self.subTest(source=source):
                result = self.run_cli("-", "--fastq", source=source)
                self.assertEqual(result.returncode, 2)
                self.assertEqual(result.stdout, "")
                self.assertIn(message, result.stderr)

    def test_sort_gc_places_unknown_last(self):
        source = ">unknown\nNN\n>zero\nAT\n>high\nGC\n"
        result = self.run_cli("-", "--sort", "gc", "--json", source=source)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual([row["name"] for row in json.loads(result.stdout)],
                         ["high", "zero", "unknown"])

    def test_html_escapes_headers_and_refuses_overwrite(self):
        with TemporaryDirectory() as directory:
            target = Path(directory) / "report.html"
            source = "><script>alert(1)</script>\nNN\n>long\nACGT\n"
            result = self.run_cli("-", "--html", str(target), "--sort", "length", source=source)
            self.assertEqual(result.returncode, 0, result.stderr)
            content = target.read_text(encoding="utf-8")
            self.assertIn("DNA double helix", content)
            self.assertIn("Record metrics", content)
            self.assertIn("&lt;script&gt;alert(1)&lt;/script&gt;", content)
            self.assertNotIn("<script>alert(1)</script>", content)
            self.assertLess(content.index("<td>long</td>"), content.index("<td>&lt;script&gt;"))
            retry = self.run_cli("-", "--html", str(target), source="ACGT")
            self.assertEqual(retry.returncode, 2)
            self.assertEqual(target.read_text(encoding="utf-8"), content)
