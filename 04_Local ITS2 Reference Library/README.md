04. Evaluation of the Local ITS2 Reference Library

The genetic diversity and taxonomic resolution of the local Sanger-based ITS2 reference library were evaluated using 101 consensus sequences.

## 1. Input preparation

Individual consensus FASTA files and their corresponding taxonomic information were combined using the following Python script:

`python 01_build_inputs.py`

Input:

- haplotip_analizi/*.fasta
- sanger.taxonomy.txt

Output:

- all_sequences.fasta
- metadata.tsv

## 2. Multiple sequence alignment

Multiple sequence alignment was performed using MAFFT v7.526.

Input: all_sequences.fasta

Output: aligned.fasta

## 3. Genetic distance and taxonomic resolution

`python 02_resolution_test.py`

Input:

- aligned.fasta
- metadata.tsv

Pairwise genetic distances were calculated using uncorrected p-distance. Only positions containing A, C, G or T in both sequences were included.

Distance categories:

- within_species
- within_genus_between_species
- between_genus

The number of comparisons and minimum, median and maximum genetic distances were calculated for each category.

Taxonomic resolution was evaluated using nearest-neighbour leave-one-out cross-validation (LOOCV). In the case of tied minimum distances, the first matching reference sequence was selected.

Output:

- distance_pairs.tsv
- distance_summary.tsv
- loocv_predictions.tsv
- resolution_report.txt

## 4. Reference coverage and LOOCV evaluation

LOOCV results were further evaluated in R according to reference representation:

- Named species b
