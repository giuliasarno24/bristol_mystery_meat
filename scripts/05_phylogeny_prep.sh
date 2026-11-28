#!/bin/bash

#Combines the 5 representative proteins, 20 BLASTP reference proteins and the outgroup into one FASTA file for multiple sequence alignment and phylogenetic analysis

#Run from the main mmeat directory using 'bash scripts/05_phylogeny_prep.sh'


###--------Define files and directories--------
reps="results/fasta_files/representatives_protein.fasta" #translated representatives (04_translator.py)
ref_dir="results/fasta_files/references" #BLASTP reference proteins (4 per group)
outgroup="results/fasta_files/outgroup.fasta" #outgroup protein
combined="results/fasta_files/phylogeny_sequences.fasta"


###--------Start the combined file with the representative proteins--------
#Overwrites any old version of the combined file
cat "$reps" > "$combined"


###--------Add references and outgroup, renaming headers to the bacterium name--------
#NCBI FASTA files do not end in a newline, so echo adds one after each file
#e.g. ">WP_250237484.1 DNA-directed RNA polymerase subunit beta [Bifidobacterium longum]"
#becomes ">Bifidobacterium_longum"
#1st sed: delete empty lines left by echo
#2nd sed: remove everything from ">" up to and including "[" (keeps the ">")
#3rd sed: remove the "]" at the end of the header line
#4th sed: replace spaces with underscores (only headers contain spaces)
for i in "$ref_dir"/group*_reference_*.fasta "$outgroup"; do
    cat "$i"
    echo
done | sed '/^$/d' | sed 's/^>.*\[/>/' | sed 's/\]$//' | sed 's/ /_/g' >> "$combined"
#\[ matches a literal [ instead of starting a character set (Free Software Foundation, 2022)


###--------Check the combined file--------
#Count FASTA headers (expect 5 representatives + 20 references + 1 outgroup = 26)
count=$(grep -c '^>' "$combined")
echo "$count sequences in $combined"

#Show all headers to check names are correct and none are repeated
grep '^>' "$combined"
