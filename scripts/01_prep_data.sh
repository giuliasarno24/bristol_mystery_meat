#!/bin/bash


###--------Define directories--------

input_dir="sequences_by_outlet"
output_dir="sequences"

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
