#!/bin/bash

#run from main mmeat directory using 'bash scripts/03_representatives.sh'


mkdir -p results/fasta_files/representatives

#Select all 5 cluster representatives:
group=1

for i in outlet_02_seq053 outlet_08_seq092 outlet_05_seq033 outlet_02_seq077 outlet_05_seq074; do
	sed "s/^>/>group${group}_/" "sequences/$i.fasta" > "results/fasta_files/representatives/group${group}_$i.fasta" #adds group number to name
	group=$((group+1)) #moves onto next group number
done 
#adapted: double quotes so $group is expanded inside sed (Free Software Foundation, 2025)

#Combine representatives into one FASTA file for 04_translator.py
cat results/fasta_files/representatives/*.fasta > results/fasta_files/representatives.fasta

#check all 5 were copied:
count=$(ls results/fasta_files/representatives | wc -l)
echo "$count representatives copied"
