"""Composition statistics for plain-text and FASTA DNA sequences."""

from collections import Counter
from typing import Iterator

__version__ = "0.2.0"


def parse_sequences(text: str) -> Iterator[tuple[str, str]]:
    """Yield named sequences, reporting malformed records with context."""
    name = "sequence"
    fragments: list[str] = []
    fasta = False
    for number, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if fragments and not fasta:
                raise ValueError(f"Line {number}: FASTA header follows plain-text DNA")
            if fasta:
                if not fragments:
                    raise ValueError(f"Record {name!r} is empty")
                yield name, "".join(fragments)
            name = line[1:].strip()
            if not name:
                raise ValueError(f"Line {number}: FASTA header needs a name")
            fragments = []
            fasta = True
            continue

        sequence = "".join(line.split())
        invalid = next((base for base in sequence if base not in "ACGTNacgtn"), None)
        if invalid is not None:
            raise ValueError(f"Line {number}: invalid DNA base {invalid!r}")
        fragments.append(sequence.upper())

    if not fragments:
        raise ValueError(f"Record {name!r} is empty" if fasta else "No DNA sequence found")
    yield name, "".join(fragments)


def summarize(name: str, sequence: str) -> dict:
    """Summarize a normalized sequence produced by parse_sequences."""
    counts = Counter(sequence)
    bases = {base: counts[base] for base in "ACGTN"}
    called = len(sequence) - bases["N"]
    gc = 100 * (bases["G"] + bases["C"]) / called if called else None
    return {"name": name, "length": len(sequence), "bases": bases, "gc_percent": gc}
