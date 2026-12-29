"""DNA sequence analysis using Biopython."""

import argparse
import csv
from Bio import SeqIO
from Bio.Seq import Seq

STOP_CODONS = {"TAA", "TAG", "TGA"}

SUMMARY_FIELDS = [
    "id",
    "length",
    "gc_percent",
    "orf_strand",
    "orf_start",
    "orf_end",
    "orf_length_nt",
    "protein_length_aa",
]

ORF_FIELDS = [
    "Sequence_ID",
    "Strand",
    "ORF_Found",
    "Frame",
    "Start_1based_in_scanned_sequence",
    "End_1based_in_scanned_sequence",
    "ORF_Length_nt",
    "Protein_Sequence",
    "Protein_Length_aa",
]


def read_fasta(path):
    """Read DNA sequences from a FASTA file."""
    records = []

    for record in SeqIO.parse(path, "fasta"):
        records.append((record.id, str(record.seq).upper()))

    return records


def gc_content(seq):
    """Calculate GC percentage."""
    seq = seq.upper()

    if not seq:
        return 0.0

    gc = seq.count("G") + seq.count("C")
    return (gc / len(seq)) * 100


def reverse_complement(seq):
    """Return the reverse complement of a DNA sequence."""
    return str(Seq(seq.upper()).reverse_complement())


def translate(seq, to_stop=False):
    """Translate DNA into a protein sequence."""
    return str(Seq(seq.upper()).translate(to_stop=to_stop))


def longest_orf_on_strand(seq, strand):
    """Find the longest ORF in one strand across three reading frames."""

    dna = seq.upper() if strand == "+" else reverse_complement(seq)
    best = None

    for frame in range(3):
        for start in range(frame, len(dna) - 2, 3):

            if dna[start:start + 3] != "ATG":
                continue

            for stop_start in range(start + 3, len(dna) - 2, 3):
                codon = dna[stop_start:stop_start + 3]

                if codon in STOP_CODONS:
                    end = stop_start + 3
                    protein = translate(dna[start:stop_start])

                    candidate = {
                        "Frame": frame + 1,
                        "Start": start + 1,
                        "End": end,
                        "Length": end - start,
                        "Protein": protein,
                    }

                    if best is None or candidate["Length"] > best["Length"]:
                        best = candidate

                    break

    return best


def write_csv(path, fields, rows):
    """Write results into a CSV file."""

    with open(path, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main(fasta_path, summary_path, orfs_path):

    records = read_fasta(fasta_path)

    summary_rows = []
    orf_rows = []

    for seq_id, seq in records:

        n = len(seq)
        candidates = []

        for strand in ["+", "-"]:

            result = longest_orf_on_strand(seq, strand)

            if result:

                orf_rows.append({
                    "Sequence_ID": seq_id,
                    "Strand": strand,
                    "ORF_Found": "Yes",
                    "Frame": result["Frame"],
                    "Start_1based_in_scanned_sequence": result["Start"],
                    "End_1based_in_scanned_sequence": result["End"],
                    "ORF_Length_nt": result["Length"],
                    "Protein_Sequence": result["Protein"],
                    "Protein_Length_aa": len(result["Protein"]),
                })

                if strand == "+":
                    forward_start = result["Start"]
                    forward_end = result["End"]
                else:
                    forward_start = n - result["End"] + 1
                    forward_end = n - result["Start"] + 1

                candidates.append({
                    "strand": strand,
                    "start": forward_start,
                    "end": forward_end,
                    "length_nt": result["Length"],
                    "protein": result["Protein"],
                })

            else:

                orf_rows.append({
                    "Sequence_ID": seq_id,
                    "Strand": strand,
                    "ORF_Found": "No",
                    "Frame": "",
                    "Start_1based_in_scanned_sequence": "",
                    "End_1based_in_scanned_sequence": "",
                    "ORF_Length_nt": 0,
                    "Protein_Sequence": "",
                    "Protein_Length_aa": 0,
                })

        best_orf = (
            max(candidates, key=lambda item: item["length_nt"])
            if candidates else None
        )

        summary_rows.append({
            "id": seq_id,
            "length": n,
            "gc_percent": round(gc_content(seq), 2),
            "orf_strand": best_orf["strand"] if best_orf else "",
            "orf_start": best_orf["start"] if best_orf else "",
            "orf_end": best_orf["end"] if best_orf else "",
            "orf_length_nt": best_orf["length_nt"] if best_orf else 0,
            "protein_length_aa": (
                len(best_orf["protein"]) if best_orf else 0
            ),
        })

    write_csv(summary_path, SUMMARY_FIELDS, summary_rows)
    write_csv(orfs_path, ORF_FIELDS, orf_rows)

    print("DNA sequence analysis completed.")
    print("Sequences analysed:", len(records))
    print("Summary file saved:", summary_path)
    print("Detailed ORF file saved:", orfs_path)


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="DNA sequence analysis using Biopython"
    )

    parser.add_argument(
        "fasta",
        nargs="?",
        default="bio-sequences-sample.fasta"
    )

    parser.add_argument(
        "summary",
        nargs="?",
        default="sequence_summary.csv"
    )

    parser.add_argument(
        "orfs",
        nargs="?",
        default="longest_orfs.csv"
    )

    args = parser.parse_args()

    main(args.fasta, args.summary, args.orfs)
