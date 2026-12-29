# DNA Sequence Analysis Using Biopython

## What it does

This project analyses DNA sequences from a FASTA file using Biopython.

It performs the following tasks:

- Reads DNA sequences from a FASTA file.
- Calculates sequence length and GC content.
- Finds the longest Open Reading Frame (ORF) on both DNA strands.
- Searches three reading frames on each strand.
- Performs reverse complement and DNA-to-protein translation.
- Saves the analysis results into CSV files.

## Requirements

Install the required packages:

```bash
pip install -r requirements.txt
```

## How to run

Run the following command from the repository folder:

```bash
python seqtools.py bio-sequences-sample.fasta
```

## Results

The analysis was performed on 12 synthetic DNA sequences.

Two output files are generated:

- [Sequence Summary](sequence_summary.csv)
- [Longest ORFs](longest_orfs.csv)

### Sequence Summary

Contains sequence ID, sequence length, GC percentage and the overall longest ORF information.

### Longest ORFs

Contains the longest ORF details for both forward (+) and reverse (-) strands, including reading frame, start position, end position and protein sequence.

## How the ORF search works

The program searches six reading frames:

- Three reading frames on the forward strand.
- Three reading frames on the reverse strand.

ATG is used as the start codon.

TAA, TAG and TGA are used as stop codons.

The longest ORF on each strand is identified and translated into a protein sequence.

## Basic Checks

The following DNA sequences were used to check translation:

1. ATGAAATAG → MK*
2. ATGCCCTAA → MP*

Reverse complement functionality was also checked.

## Data

The dataset contains synthetic training sequences from EdVyro. The sequences are fictional and intended for educational purposes only. No real patient data is used.
