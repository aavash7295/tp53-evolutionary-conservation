# TP53 Evolutionary Conservation Analysis Across Species

## Overview

This project investigates the evolutionary conservation of the tumor suppressor protein TP53 across multiple mammalian species using bioinformatics tools and Python.

The workflow combines sequence retrieval, multiple sequence alignment, phylogenetic analysis, and data visualization to explore how TP53 has been conserved throughout evolution.

## Biological Background

TP53 is one of the most important tumor suppressor genes in vertebrates. It plays a critical role in:

* DNA damage response
* Cell cycle regulation
* Apoptosis
* Genome stability
* Cancer prevention

Because of its essential biological function, TP53 is expected to be highly conserved among species.

## Species Included

* Homo sapiens (Human)
* Macaca mulatta (Rhesus macaque)
* Pongo pygmaeus (Orangutan)
* Canis lupus familiaris (Dog)
* Ailuropoda melanoleuca (Giant Panda)
* Mustela putorius furo (Ferret)
* Mus musculus (Mouse)

## Methods

### Sequence Collection

TP53 protein sequences were obtained from public databases in FASTA format.

### Sequence Cleaning

Duplicate sequences were removed using Biopython.

### Multiple Sequence Alignment

Sequences were aligned using Clustal Omega.

### Phylogenetic Analysis

Neighbor-Joining phylogenetic trees were generated using Biopython and MEGA.

### Visualization

Phylogenetic trees were visualized using Matplotlib and MEGA.

## Tools

* Python
* Biopython
* Clustal Omega
* MEGA 12
* Matplotlib

## Results

The TP53 protein showed strong conservation across all analyzed species. Primates clustered closely together, while mouse TP53 displayed greater evolutionary divergence. Highly conserved regions likely correspond to critical functional domains involved in tumor suppression.

## Repository Structure

```text
data/
results/
scripts/
README.md
requirements.txt
```

## Author

Aavash Pant

MS Bioinformatics and Computational Biology
George Mason University
