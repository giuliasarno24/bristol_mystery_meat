#!/bin/bash

#SBATCH --job-name=mmeat_prep_align
#SBATCH --partition=teach_cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=1:00:00
#SBATCH --mem=1000M
#SBATCH --account=BISC040764


#Run code in HPC (transfer sequences_by_outlet.zip and current shell file to a directory in HPC system)
#To allow clustal omega use


###--------Define directories--------

input_dir="sequences_by_outlet"
output_dir="sequences"
combined="all_sequences.fasta"
aligned="all_sequences_aligned.fasta"

mkdir -p "$output_dir"


###--------Prepare FASTA sequences--------

#Loop through all FASTA files in every outlet directory
for file in "$input_dir"/outlet_*/*.fasta
do

    #Extract outlet name from file path (field 2 when split at /)
    outlet=$(echo "$file" | cut -d'/' -f2)

    #Extract sequence name from file name (field 3, then text before the .)
    seq_name=$(echo "$file" | cut -d'/' -f3 | cut -d'.' -f1)

    #Define filename and output file
    filename="${outlet}_${seq_name}"
    output="$output_dir/$filename.fasta"

    #Define new FASTA header
    header=">$filename"

    #Extract sequence (remove header, then delete all whitespace incl. line breaks)
    sequence=$(grep -v '^>' "$file" | tr -d '[:space:]')

    #Write header and sequence to output
    echo "$header" > "$output"
    echo "$sequence" >> "$output"

done


###--------Combine sequences and verify--------

#Concatenate all prepped FASTA files into one file for alignment
cat "$output_dir"/*.fasta > "$combined"

#Count FASTA headers in the combined file
count=$(grep -c '^>' "$combined")
    
echo "$count sequences are ready for alignment"


###--------Align sequences--------

#Only align if all 100 sequences are present
if [ "$count" -eq 100 ]; then

    #Load clustal omega inside the job so it is self-contained
    module load clustal-omega/1.2.4-skoy

    #Align all DNA sequences
    clustalo -i "$combined" -o "$aligned"

    #Count records in the alignment
    aligned_count=$(grep -c '^>' "$aligned")
    echo "$aligned_count sequences aligned"

else
    echo "Expected 100 sequences but found $count, alignment not run"
fi


###--------Record job details--------

echo "Running on host $(hostname)"
echo "Directory is $(pwd)"
echo "Slurm job ID is ${SLURM_JOBID}"
echo "Ended on: $(date)"


