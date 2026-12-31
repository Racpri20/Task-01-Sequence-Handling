#!/usr/bin/env python3
"""Download the complete SARS-CoV-2 Wuhan-Hu-1 reference FASTA from NCBI."""

from urllib.request import Request, urlopen

ACCESSION = "NC_045512.2"
URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id=NC_045512.2&rettype=fasta&retmode=text"
)
OUTPUT = "NC_045512.2.fasta"
EXPECTED_LENGTH = 29903

def main():
    request = Request(URL, headers={"User-Agent": "SequenceHandlingTask/1.0"})
    with urlopen(request, timeout=30) as response:
        data = response.read().decode("utf-8")

    lines = [line.strip() for line in data.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise RuntimeError("NCBI did not return a FASTA record. Please retry later.")

    sequence = "".join(line for line in lines if not line.startswith(">")).upper()
    if len(sequence) != EXPECTED_LENGTH:
        raise RuntimeError(
            f"Downloaded sequence length is {len(sequence)}, expected {EXPECTED_LENGTH}. "
            "The file was not saved; please retry."
        )

    with open(OUTPUT, "w", encoding="utf-8") as fasta_file:
        fasta_file.write("\n".join(lines) + "\n")

    print(f"Downloaded {ACCESSION}")
    print(f"Complete reference length: {len(sequence)} nucleotides")
    print(f"Saved as: {OUTPUT}")
    print("Next run: python sequence_stats.py NC_045512.2.fasta")

if __name__ == "__main__":
    main()
