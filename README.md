# Protein Alignment using the Needleman–Wunsch Algorithm and BLOSUM Matrix
## Overview

This project implements a global sequence alignment tool for proteins using the Needleman-Wunsch algorithm and a BLOSUM substitution matrix.
I used dynamic programming techniques to demonstrate its applications to biological data and how scoring systems are used to measure evolutionary similarity between proteins.

#### Features

- Implements Needleman–Wunsch global alignment from scratch
- Reads and parses BLOSUM substitution matrices (BLOSUM62)
- Accepts FASTA protein sequences as input
- Allows command-line arguments for flexible use:
    - Gap penalty (-g or --gap)
    - Custom substitution matrix (-m or --matrix)

Outputs the optimal alignment and overall score.

## Background
**Protein Sequences**

Proteins are chains of 20 amino acids, represented as letters (A, R, N, etc). Comparing two proteins helps biologists understand evolutionary relationships and functional similarities.

**Sequence Alignment**

Sequence alignment arranges two sequences to identify regions of similarity.
The Needleman–Wunsch algorithm performs global alignment, aligning entire sequences by optimizing a scoring function using dynamic programming.

**Scoring System**

Alignment quality is determined by:
- Match rewards and mismatch penalties (from a substitution matrix)
- Gap penalties for insertions or deletions
- The BLOSUM (BLOcks SUbstitution Matrix) series, derived from real protein families, provides scores for amino acid substitutions. For example, common substitutions (like L <-> I) get higher scores, and rare substitutions get negative scores

## Usage
1. Prepare your data

You’ll need:

- A substitution matrix file (blosum.txt)
- Two protein FASTA files (proteinA.faa, proteinB.faa)

Example FASTA format:

>HBB_Human
MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPKVKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH

2. Run the alignment:

`python3 align.py proteinA.faa proteinB.faa -m blosum.txt -g -5`

Example output:
Alignment score: 482
MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDL...
MVHLTP**V**EKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDL...

Example Test: 
normal vs sickle HBB should have a high score, as it has a single E to V substitution

#### Sources: 

Author: Alex Woelkers

https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins
https://www.ncbi.nlm.nih.gov/datasets/gene/3043/
https://en.wikipedia.org/wiki/BLOSUM
https://www.ncbi.nlm.nih.gov/IEB/ToolBox/C_DOC/lxr/source/data/BLOSUM62