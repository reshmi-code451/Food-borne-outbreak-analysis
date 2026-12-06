# Food-borne-outbreak-analysis
## Overview

This project investigates a simulated food poisoning outbreak involving bacterial isolates collected from eight fictional food outlets.
The objective is to identify distinct bacterial sequence groups, characterise an unknown protein-coding region, investigate bacterial taxonomic identities and determine the most likely pathogen and potential sources of contamination.

## Research Objectives

- Identify distinct bacterial sequence groups among 100 isolates.
- Investigate the distribution of sequence groups across eight food outlets.
- Predict open reading frames and identify the encoded protein.
- Determine the closest bacterial taxa using BLASTP.
- Investigate evolutionary relationships through molecular phylogenetics.
- Evaluate the potential source of the simulated outbreak.

## Bioinformatics Workflow

1. Data preparation and FASTA processing using Bash.
2. Multiple sequence alignment and genetic distance calculation.
3. Principal Coordinates Analysis (PCoA) and k-means clustering.
4. Representative sequence selection.
5. Six-frame ORF prediction and protein translation using Python.
6. Protein identification using NCBI BLASTP.
7. Reference protein retrieval using Biopython.
8. Protein multiple sequence alignment using MUSCLE in MEGA 12.
9. Alignment quality assessment and filtering using R.
10. Evolutionary model selection and maximum-likelihood phylogenetic analysis.
11. Biological and epidemiological interpretation.

## Preliminary Results

- Total bacterial sequences: 100
- Food outlets investigated: 8
- Distinct sequence groups: 5
- Identified protein: DNA-directed RNA polymerase subunit beta (RpoB)
- Predicted protein lengths: 1,162–1,204 amino acids
- Protein sequences selected for phylogeny: 21
- Original protein alignment length: 1,546 positions
- Filtered alignment length: 1,106 positions
- Best-fit evolutionary model: LG+G+I+F

### Preliminary Taxonomic Identification

| Group | Closest BLASTP match | Protein identity |
|---|---|---:|
| G1 | Staphylococcus aureus | 99.915% |
| G2 | Lactiplantibacillus plantarum | 99.751% |
| G3 | Citricoccus zhacaiensis | 90.452% |
| G4 | Unclassified Brachybacterium | 95.611% |
| G5 | Bifidobacterium longum | 99.242% |


## Tools and Technologies

- Bash
- R and RStudio
- Python
- Biopython
- Biostrings
- ggplot2
- NCBI BLASTP
- MUSCLE
- MEGA 12

## Author

Reshmi Das

MSc Bioinformatics  
University of Bristol
