"""Basic DNA sequence analysis tools."""

import csv
import sys
from Bio import SeqIO

STOPS = {"TAA", "TAG", "TGA"}

AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"


def read_fasta(path):
    records = []
    for record in SeqIO.parse(path, "fasta"):
        records.append((record.id, str(record.seq).upper()))
    return records


def gc_content(seq):
    seq = seq.upper()
    if len(seq) == 0:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq) * 100


def reverse_complement(seq):
    return seq.upper().translate(str.maketrans("ATGC", "TACG"))[::-1]


def translate(seq, to_stop=False):
    seq = seq.upper()
    protein = []

    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        index = (
            "TCAG".index(codon[0]) * 16
            + "TCAG".index(codon[1]) * 4
            + "TCAG".index(codon[2])
        )
        amino_acid = AMINO[index]

        if amino_acid == "*" and to_stop:
            break

        protein.append(amino_acid)

    return "".join(protein)


def longest_orf(seq):
    seq = seq.upper()
    n = len(seq)
    best = None

    for strand, dna in [("+", seq), ("-", reverse_complement(seq))]:
        for frame in range(3):
            start = None

            for i in range(frame, len(dna) - 2, 3):
                codon = dna[i:i + 3]

                if start is None and codon == "ATG":
                    start = i

                elif start is not None and codon in STOPS:
                    end = i + 3

                    if strand == "+":
                        forward_start = start + 1
                        forward_end = end
                    else:
                        forward_start = n - end + 1
                        forward_end = n - start

                    length = end - start

                    if best is None or length > best["length_nt"]:
                        best = {
                            "strand": strand,
                            "start": forward_start,
                            "end": forward_end,
                            "length_nt": length,
                            "protein": translate(dna[start:i])
                        }

                    start = None

    return best


def main(fasta_path, out_csv):
    rows = []

    for seq_id, seq in read_fasta(fasta_path):
        orf = longest_orf(seq)

        rows.append({
            "id": seq_id,
            "length": len(seq),
            "gc_percent": round(gc_content(seq), 2),
            "orf_strand": orf["strand"] if orf else "",
            "orf_start": orf["start"] if orf else "",
            "orf_end": orf["end"] if orf else "",
            "orf_length_nt": orf["length_nt"] if orf else 0,
            "protein_length_aa": len(orf["protein"]) if orf else 0,
        })

    with open(out_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    for row in rows:
        print(row)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
