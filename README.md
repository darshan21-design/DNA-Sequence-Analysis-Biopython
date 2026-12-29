# seqtools: DNA sequence summary

## What it does
Reads a FASTA file and reports each sequence's length, GC content and longest open reading frame on both strands.

## How to run
```
pip install -r requirements.txt
pytest -q
python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv
```

## Results
The analysis generated 12 DNA sequence records.

Output files:

- [Sequence Summary](results/sequence_summary.csv)
- [Longest ORFs](results/longest_orfs.csv)

## How the ORF search works
The program searches for ORFs in six reading frames:
three on the forward strand and three on the reverse strand.

ATG is used as the start codon.
TAA, TAG and TGA are used as stop codons.

The program identifies the longest ORF on each strand
and translates the ORF into a protein sequence.

## Checks
Two short DNA sequences were tested manually.

1. ATGAAATAG → Protein: MK*
2. ATGCCCTAA → Protein: MP*

Reverse complement results were also checked manually.

## Data
Synthetic training data from EdVyro. Training only: the sequences and counts are synthetic and fictional. Do not use real patient data or make medical claims.
