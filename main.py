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
input_file = "tp53_homologs.fasta"
output_file = "tp53_homologs_cleaned.fasta"

keep_accessions = {
    "P04637",        # Human
    "Q29537.2",      # Dog
    "NP_035770.2",   # Mouse
    "NP_001040616.1",# Macaque
    "XP_054313311.2",# Orangutan
    "XP_002924483.1",# Panda
    "XP_004760313.2" # Ferret
}

clean_records = []
for record in SeqIO.parse(input_file, "fasta"):
    header = record.description

    # get accession from header
    accession = record.id.split("|")[1] if "|" in record.id else record.id

    if accession in keep_accessions:
        clean_records.append(record)

SeqIO.write(clean_records, output_file, "fasta")












