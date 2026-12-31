#!/usr/bin/env python3
"""Parse a FASTA file and report sequence length, GC content, and base composition."""

import argparse
import csv
from pathlib import Path

DNA_BASES = "ATGC"
RNA_BASES = "AUGC"

def read_fasta(path):
    """Return (header, sequence) records from a FASTA file."""
    records = []
    header = None
    chunks = []

    with open(path, "r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = line[1:].strip() or f"sequence_{len(records) + 1}"
                chunks = []
            else:
                if header is None:
                    raise ValueError(
                        f"Invalid FASTA: sequence data before first header (line {line_number})."
                    )
                chunks.append("".join(line.split()))

    if header is not None:
        records.append((header, "".join(chunks).upper()))
    if not records:
        raise ValueError("No FASTA records found.")
    return records

def summarize(header, sequence):
    allowed = set("ATGCUNRYKMSWBDHV-")
    invalid = sorted(set(sequence) - allowed)
    if invalid:
        raise ValueError(f"Unsupported characters in {header}: {''.join(invalid)}")

    counts = {base: sequence.count(base) for base in "ATGCU"}
    canonical = sum(counts.values())
    gc = counts["G"] + counts["C"]
    gc_percent = (gc / canonical * 100) if canonical else 0.0
    composition = {
        base: (counts[base] / canonical * 100 if canonical else 0.0)
        for base in "ATGCU"
    }
    return {
        "header": header,
        "length": len(sequence),
        "A": counts["A"], "T": counts["T"], "G": counts["G"],
        "C": counts["C"], "U": counts["U"],
        "GC_count": gc,
        "GC_percent": gc_percent,
        "A_percent": composition["A"],
        "T_percent": composition["T"],
        "G_percent": composition["G"],
        "C_percent": composition["C"],
        "U_percent": composition["U"],
        "other_or_ambiguous": len(sequence) - canonical,
    }

def main():
    parser = argparse.ArgumentParser(
        description="Report length, GC content, and nucleotide composition for FASTA sequences."
    )
    parser.add_argument("fasta_file", help="Input FASTA file (.fa, .fasta, or .fna)")
    parser.add_argument("-o", "--output", default="sequence_report.csv",
                        help="Output CSV file (default: sequence_report.csv)")
    args = parser.parse_args()

    records = read_fasta(args.fasta_file)
    rows = [summarize(header, sequence) for header, sequence in records]

    fields = list(rows[0].keys())
    with open(args.output, "w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    print(f"FASTA file: {args.fasta_file}")
    print(f"Sequences analysed: {len(rows)}")
    print("-" * 72)
    for row in rows:
        print(f"Sequence: {row['header']}")
        print(f"Length: {row['length']} nt")
        print(f"GC content: {row['GC_percent']:.2f}%")
        print("Base counts: " + ", ".join(
            f"{b}={row[b]}" for b in "ATGCU"
        ))
        print("Base composition (%): " + ", ".join(
            f"{b}={row[b + '_percent']:.2f}" for b in "ATGCU"
        ))
        print(f"Other/ambiguous symbols: {row['other_or_ambiguous']}")
        print("-" * 72)
    print(f"CSV report saved to: {args.output}")

if __name__ == "__main__":
    main()
