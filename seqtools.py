"""seqtools: basic DNA sequence tools (EdVyro Bioinformatics Task 1).

Run the tests:      pytest -q
Run the report:     python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv

You may use Biopython to READ the FASTA file (Bio.SeqIO). Write gc_content, reverse_complement,
translate and the ORF search yourself, so you understand them. Replace every NotImplementedError.
"""
import csv
import sys

STOPS = {"TAA", "TAG", "TGA"}

# Standard genetic code. Fill the dictionary or build it from the compact table below.
# Bases in order T, C, A, G for the 1st, 2nd and 3rd positions:
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"


def read_fasta(path):
    """Return a list of (id, sequence) with sequences in upper case."""
    # TODO: use Bio.SeqIO.parse(path, "fasta") or read the file line by line
    raise NotImplementedError


def gc_content(seq):
    """Percentage of G and C (0 to 100). Ignore case. Empty sequence -> 0.0."""
    raise NotImplementedError


def reverse_complement(seq):
    """ATGC -> GCAT."""
    raise NotImplementedError


def translate(seq, to_stop=False):
    """Translate from the first base, codon by codon. '*' marks a stop.
    Ignore an incomplete codon at the end. If to_stop is True, stop before the first stop codon."""
    raise NotImplementedError


def longest_orf(seq):
    """Longest ORF on either strand: ATG ... first in-frame stop (stop included in the length).
    Return a dict: strand ('+' or '-'), start and end (1-based, on the FORWARD strand, start < end),
    length_nt, protein (without the stop). Return None if there is no ORF."""
    raise NotImplementedError


def main(fasta_path, out_csv):
    rows = []
    for seq_id, seq in read_fasta(fasta_path):
        orf = longest_orf(seq)
        rows.append({
            "id": seq_id, "length": len(seq), "gc_percent": round(gc_content(seq), 2),
            "orf_strand": orf["strand"] if orf else "", "orf_start": orf["start"] if orf else "",
            "orf_end": orf["end"] if orf else "", "orf_length_nt": orf["length_nt"] if orf else 0,
            "protein_length_aa": len(orf["protein"]) if orf else 0,
        })
    with open(out_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
