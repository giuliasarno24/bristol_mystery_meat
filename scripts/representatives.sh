#!/bin/bash

#run from main mmeat directory using 'bash scripts/representatives.sh'


mkdir -p results/fasta_files/representatives

#Select all 5 cluster representatives:
for i in outlet_02_seq053 outlet_08_seq092 outlet_05_seq033 outlet_02_seq077 outlet_05_seq074; do
	cp "sequences/$i.fasta" results/fasta_files/representatives/
done 

#check all 5 were copied:
count=$(ls results/fasta_files/representatives | wc -l)
echo "$count representatives copied"
