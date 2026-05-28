# open the fasta file 
import pandas as pd

with open("TP53 protein sequence.fasta", "r") as f:
    fasta_data = f.read()

# run blast 
from Bio.Blast import NCBIWWW
result_handle = NCBIWWW.qblast("blastp", "nr", fasta_data)

from Bio.Blast import NCBIXML
blast_record = NCBIXML.parse(result_handle)

blast_record = list(blast_record)


# open all fasta file 
with open("chimpanze.fasta.txt", "r") as f:
    chimpanze_fasta = f.read()
with open("dogs.fasta.txt", "r") as f:
    dog_fasta = f.read()
with open("carnivore.fasta.txt", "r") as f:
    carnivore_fasta = f.read()
with open("ducks.fasta.txt", "r") as f:
    duck_fasta = f.read()


#combine all fasta files into one

import glob
import os

# Combine all downloaded FASTA/TXT FASTA files
fasta_files = glob.glob("*.fasta") + glob.glob("*.fasta.txt")

output_file = "tp53_homologs.fasta"

with open(output_file, "w") as outfile:
    for fasta_file in fasta_files:
        if fasta_file == output_file:
            continue

        with open(fasta_file, "r") as infile:
            data = infile.read().strip()

            if data:
                outfile.write(data + "\n\n")

print("Combined FASTA file created:", output_file)
print("Files combined:")

for file in fasta_files:
    if file != output_file:
        print(file)
    


# clean up tp53_homologs.fasta file 
from Bio import SeqIO

input_file = "tp53_homologs_cleaned.fasta"
output_file = "tp53_unique.fasta"

seen = set()
unique_records = []

for record in SeqIO.parse(input_file, "fasta"):

    identifier = record.id

    if identifier not in seen:
        seen.add(identifier)
        unique_records.append(record)

SeqIO.write(unique_records, output_file, "fasta")

print("Unique FASTA file created:", output_file)
print("Number of unique sequences:", len(unique_records))

for record in unique_records:
    print(record.id)



#Multiple sequence alignment was performed using the EMBL-EBI Clustal Omega web server.

# built mega tree
from Bio import SeqIO, AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
import matplotlib.pyplot as plt

# -----------------------------
# 1. File names
# -----------------------------
input_fasta = "tp53_homologs_cleaned.fasta"
unique_fasta = "tp53_unique.fasta"
alignment_file = "fatsa_alignment.fa"
tree_file = "tp53_tree.nwk"
tree_image = "tp53_tree.png"

# -----------------------------
# 2. Remove duplicate sequences
# -----------------------------
seen = set()
unique_records = []

for record in SeqIO.parse(input_fasta, "fasta"):
    identifier = record.id

    if identifier not in seen:
        seen.add(identifier)
        unique_records.append(record)

SeqIO.write(unique_records, unique_fasta, "fasta")

print("Unique FASTA file created:", unique_fasta)
print("Number of unique sequences:", len(unique_records))

for record in unique_records:
    print(record.id, len(record.seq))

# -----------------------------
# 3. Read Clustal Omega FASTA alignment
# -----------------------------
alignment = AlignIO.read(alignment_file, "fasta")

print("\nAlignment loaded successfully.")
print("Number of aligned sequences:", len(alignment))
print("Alignment length:", alignment.get_alignment_length())

# -----------------------------
# 4. Calculate distance matrix
# -----------------------------
calculator = DistanceCalculator("identity")
distance_matrix = calculator.get_distance(alignment)

print("\nDistance matrix:")
print(distance_matrix)

# -----------------------------
# 5. Build Neighbor-Joining tree
# -----------------------------
constructor = DistanceTreeConstructor()
tree = constructor.nj(distance_matrix)

# -----------------------------
# 6. Save tree in Newick format
# -----------------------------
Phylo.write(tree, tree_file, "newick")
print("\nTree saved as:", tree_file)

# -----------------------------
# 7. Draw and save tree image
# -----------------------------
plt.figure(figsize=(10, 6))
Phylo.draw(tree, do_show=False)
plt.title("TP53 Phylogenetic Tree Across Species")
plt.savefig(tree_image, dpi=300, bbox_inches="tight")
plt.show()

print("Tree image saved as:", tree_image)