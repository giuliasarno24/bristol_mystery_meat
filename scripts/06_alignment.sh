#!/bin/bash

#SBATCH --job-name=mmeat_tree_align
#SBATCH --partition=teach_cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=1:00:00
#SBATCH --mem=1000M
#SBATCH --account=BISC040764


#Run on the HPC: transfer phylogeny_sequences.fasta (made by 06_phylogeny_prep.sh)
#and this script to Blue Pebble, then submit with 'sbatch tree_alignment.sh'
#Aligns the 5 representative proteins, 20 BLASTP references and the outgroup with Clustal Omega


###--------Define files--------
combined="phylogeny_sequences.fasta"
aligned="phylogeny_aligned.fasta"


###--------Verify input--------
#Count FASTA headers in the combined file
count=$(grep -c '^>' "$combined")

echo "$count protein sequences are ready for alignment"


###--------Align sequences--------
#Only align if all 26 sequences are present (5 representatives + 20 references + 1 outgroup)
if [ "$count" -eq 26 ]; then

    #Load clustal omega inside the job so it is self-contained
    module load clustal-omega/1.2.4-skoy

    #Align all protein sequences
    clustalo -i "$combined" -o "$aligned"

    #Count records in the alignment
    aligned_count=$(grep -c '^>' "$aligned")
    echo "$aligned_count sequences aligned"

else
    echo "Expected 26 sequences but found $count, alignment not run"
fi


###--------Record job details--------
echo "Running on host $(hostname)"
echo "Directory is $(pwd)"
echo "Slurm job ID is ${SLURM_JOBID}"
echo "Ended on: $(date)"
