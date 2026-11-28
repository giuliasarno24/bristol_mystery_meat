#Task 4. finding longest ORF in each representative sequence

#Ensure to run from mmeat directory directly, not from scripts directory
#Ensure biopython is installed (python -m pip install biopython) in terminal


###--------Importing biopython--------
to_stop=False

from Bio import SeqIO #reads and writes sequence files
from Bio.Seq import Seq #biopython sequence object
from Bio.SeqRecord import SeqRecord #container which holds a sequence plus ID and description


###--------Loading the sequences--------
sequences = list(SeqIO.parse("results/fasta_files/representatives.fasta", "fasta"))
print("Number of sequences:", len(sequences)) #should be 5

aa_sequences = [] #list to hold the translated sequences


###--------Looping over sequences--------
for record in sequences:
    dna_seq = record.seq
    best_orf = "" #stores the longest ORF found so far across all frames
    best_frame = None #stores which frame the best ORF was found in
    best_strand = None #adapted: stores which strand the best ORF was found in
    
    ###Adapted: translate all 3 possible reading frames on both strands of the DNA sequence:
    for strand in ["forward", "reverse"]:
        if strand == "forward":
             strand_seq = dna_seq
        else:
             strand_seq = dna_seq.reverse_complement()
    #code source: biopython tutorial and cookbook, ‘Nucleotide sequences and (reverse) complements’
    
        ### Translating each reading frame:
        for frame in range(3):
             protein = strand_seq[frame:].translate(to_stop=False)
        #cuts off the first 0, 1, or 2 bases
        #converts the codons into amino acids using the standard genetic code.
        #keeps going past stop codons and marks each one as an (*)

            ### Splitting at stop codons:
             fragments = str(protein).split("*") #splits the protein sequence at each stop codon

            ### Finding the longest fragment:
             longest_fragment = max(fragments, key=len)

            ### Updating best ORF so far if longer
             if len(longest_fragment) > len(best_orf):
                best_orf = longest_fragment
                best_frame = frame
                best_strand = strand

    ###Selecting the best ORF across all frames and strands for this sequence 
    print(record.id, best_strand, best_frame, len(best_orf))

    ### Convert longest ORF string back to Seq object:
    best_protein = Seq(best_orf)

    ### Create a new SeqRecord for longest ORF for this sequence
    aa_record = SeqRecord(
        best_protein,
        id=record.id, #keeps the same FASTA
        description=record.description,
        annotations={
            "type": "longest ORF",
            "frame": best_frame,
            "strand": best_strand
        }
    )

    ### Add to output list of translated sequences
    aa_sequences.append(aa_record)


###--------Write all translated longest-ORF sequences to FASTA file--------
SeqIO.write(aa_sequences, "results/fasta_files/representatives_protein.fasta", "fasta")





