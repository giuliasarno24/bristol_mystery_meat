# Bristol Bacteria Meat Mystery

*Introduction to Bioinformatics, University of Bristol, 2026*

*README structure adapted from [Make a README](https://www.makeareadme.com/) and [GitHub Docs: About READMEs](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/about-readmes).*

## Overview

This repository contains the code and analysis for the Bristol Bacteria Meat Mystery coursework. The dataset consists of 100 quality-trimmed, unannotated DNA sequences from bacterial isolates associated with eight fictional Bristol food outlets.

The analysis aims to identify groups of related sequences, compare their distribution across outlets, predict the encoded protein and investigate their taxonomic identity using BLASTP and phylogenetic analysis. The work follows the Bash, HPC and R phylogenetics practicals from the module. Adaptations to the worksheet methods are identified in the relevant scripts and R Markdown files.

The main finding is that Group 4, associated with *Staphylococcus aureus*, contains 17 sequences found only at outlets 01 and 02. This makes the group relevant to the simulated food poisoning investigation, but does not establish which outlet was the source or whether the isolates produced enterotoxins.

## Repository structure

The paths below show the layout needed for the current scripts. In particular, the two R Markdown files use `../results/` paths and should be located in `scripts/` when run.

```text
mmeat/
├── README.md
├── sequences_by_outlet/               # Original FASTA files in eight outlet folders
│   ├── outlet_01/
│   ├── outlet_02/
│   └── ... outlet_08/
├── sequences/                         # Prepared FASTA files with outlet-prefixed headers
├── scripts/
│   ├── 01_prep_data.sh                # FASTA preparation and DNA alignment on Blue Pebble
│   ├── 02_clustering.Rmd              # DNA distances, PCoA, clustering and medoid selection
│   ├── 03_representatives.sh          # Copy five representative DNA sequences
│   ├── 04_translator.py              # Translate the longest stop-free reading-frame fragment
│   ├── 05_phylogeny_prep.sh           # Combine representatives, BLASTP references and outgroup
│   ├── 06_alignment.sh               # Align 26 RpoB proteins on Blue Pebble
│   └── 07_tree.Rmd                    # NJ and ML phylogenetic analysis in R
└── results/
    ├── fasta_files/
    │   ├── all_sequences_aligned.fasta
    │   ├── representatives/
    │   ├── representatives.fasta
    │   ├── representatives_protein.fasta
    │   ├── references/                # 20 manually selected BLASTP reference FASTAs
    │   ├── outgroup.fasta
    │   ├── phylogeny_sequences.fasta
    │   └── phylogeny_aligned.fasta
    ├── figures/
    └── ml_tree_rooted_bootstrap.nwk
```

Generated files are shown to document where the scripts expect them. Some are produced on Blue Pebble and must be copied back into the local `results/` directory. Alternatively, the required packages may be downloaded to run the analyses locally.


## Software and requirements

The following software and packages were used for the analysis:

- Bash for FASTA preparation and file handling
- Python 3 with Biopython for reading, translating and writing FASTA records
- R with R Markdown, `treesurgeon`, `ggplot2` and `cluster` for sequence analysis and figures
- `ape`, `phangorn` and `phytools`, loaded through `treesurgeon` in the R scripts
- Clustal Omega on the University of Bristol Blue Pebble HPC, using SLURM and the `clustal-omega/1.2.4-skoy` module
- NCBI BLASTP for protein identification and selection of reference sequences

### Software versions

The analysis was performed using the following software:

| Software | Version |
|---|---|
| R | 4.5.1 (13 June 2025) |
| Python | 3.13.9 |
| Biopython | 1.88 |
| Clustal Omega | 1.2.4 (`clustal-omega/1.2.4-skoy` on Blue Pebble) |

The following R packages were used:

| R package | Version |
|---|---|
| `treesurgeon` | 0.1.0 |
| `ape` | 5.8.1 |
| `phangorn` | 2.12.1 |
| `phytools` | 2.5.2 |
| `ggplot2` | 4.0.3 |
| `cluster` | 2.1.8.3 |

### Installation and computing environment

Biopython can be installed using:

`python -m pip install biopython`

The R packages listed above must also be installed before knitting the R Markdown files in RStudio. The analysis was run using the versions recorded in the tables, although no automatic package installation script or environment lockfile was created.

The multiple sequence alignments were performed on the University of Bristol Blue Pebble HPC using Clustal Omega. The SLURM scripts specify the teaching allocation `BISC040764`, which must be valid for the account submitting the jobs. Access to Blue Pebble is required to reproduce the HPC steps as documented.

## Analysis workflow

Run the local Bash and Python commands from the main `mmeat/` directory unless stated otherwise. The HPC jobs use relative file paths and must be submitted from the directory containing their input files.


### 1. Prepare and align the DNA sequences

The original data are stored as individual FASTA files, for example `sequences_by_outlet/outlet_01/seq013.fasta`.

[`01_prep_data.sh`](scripts/01_prep_data.sh) copies the nucleotide sequences into `sequences/` and changes the identifiers to retain outlet information. For example, `outlet_01/seq013.fasta` becomes `sequences/outlet_01_seq013.fasta` with the header `>outlet_01_seq013`.

The script combines the 100 prepared FASTAs into `all_sequences.fasta`, checks the sequence count and uses Clustal Omega to produce `all_sequences_aligned.fasta`.

This script is a SLURM job for Blue Pebble. Transfer `sequences_by_outlet/` and `01_prep_data.sh` to the same HPC working directory, then submit from that directory:

For example, using `~/mmeat/` as the working directory on Blue Pebble, create that folder on the HPC first with `mkdir -p ~/mmeat`. From the Mac Terminal in the local repository root, transfer the inputs:

```bash
scp -r sequences_by_outlet scripts/01_prep_data.sh YOUR_USERNAME@bp1-login.acrc.bris.ac.uk:~/mmeat/
```

Replace `YOUR_USERNAME` with the Bristol HPC username. Log in to Blue Pebble and run the submission command from `~/mmeat/`.


```bash
cd ~/mmeat
sbatch 01_prep_data.sh
```

When the job completes, copy the generated `sequences/` directory back to the local repository and place `all_sequences_aligned.fasta` in `results/fasta_files/`. The next script expects the alignment at that exact path.

The following commands run from the local `mmeat/` directory on the Mac and use the same HPC directory as above:

```bash
mkdir -p results/fasta_files
scp -r YOUR_USERNAME@bp1-login.acrc.bris.ac.uk:~/mmeat/sequences .
scp YOUR_USERNAME@bp1-login.acrc.bris.ac.uk:~/mmeat/all_sequences_aligned.fasta results/fasta_files/
```

The original `sequences_by_outlet/` directory is left unchanged. The 100 prepared sequences and the completed alignment can then be used by the next stages.



### 2. Calculate DNA distances and identify sequence groups

Open [`02_clustering.Rmd`](scripts/02_clustering.Rmd) in RStudio and knit it with the file located in `scripts/`.

The analysis reads the DNA alignment and calculates raw pairwise distances followed by Jukes-Cantor corrected distances (JC69). Principal coordinates analysis (PCoA) is used to display the distance structure. K-means clustering is performed on the first ten PCoA axes, with `k = 2` to `10`, `nstart = 25` and `set.seed(123)`.

The number of groups is selected using mean silhouette width. The script then compares the group assignments with the outlet identifiers and selects one medoid per group using mean within-group JC69 distance.


### 3. Extract the representative DNA sequences

The five medoids identified in Task 3 are:

| Group | Representative |
| --- | --- |
| 1 | `outlet_02_seq053` |
| 2 | `outlet_08_seq092` |
| 3 | `outlet_05_seq033` |
| 4 | `outlet_02_seq077` |
| 5 | `outlet_05_seq074` |

[`03_representatives.sh`](scripts/03_representatives.sh) copies these five FASTA records from `sequences/`, adds the group number to each header and combines them into `results/fasta_files/representatives.fasta`.

From the repository root, run:

```bash
bash scripts/03_representatives.sh
```

The five names are written explicitly in this script. If the clustering results change, the selected medoids and this script need to be checked together.


### 4. Predict and translate the coding regions

[`04_translator.py`](scripts/04_translator.py) uses Biopython to translate each representative DNA sequence in all six reading frames. It splits the translated sequence at stop codons and retains the longest stop-free amino-acid fragment.

```bash
python scripts/04_translator.py
```

The output is `results/fasta_files/representatives_protein.fasta`. This procedure identifies the longest stop-free fragment and does not independently confirm the biological start codon or full gene boundaries.


### 5. Identify the proteins and select references

The five translated representatives were searched against NCBI ClusteredNR using BLASTP (Altschul et al., 1997). Protein identification was assessed using the hit description, query coverage, percentage identity and E-value.

Four RpoB reference sequences were selected per group to include the closest hit and a range of taxonomic relationships. This part of the workflow was performed manually through NCBI and is not automated by the Bash or Python scripts.

For each group, the reference set includes the top BLASTP hit, another species in the same genus where available, a related genus, and a more distant comparison. The choices were checked against NCBI taxonomy rather than selected by BLASTP rank alone. Not every group had a suitable named species at each taxonomic level.

BLASTP searches were carried out on 10 November 2026. The table records the 20 reference proteins selected for the phylogeny. 

| Group | Reference | Organism | Protein accession | Query cover (%) | Identity (%) | E-value |
|---|---|---|---|---:|---:|---:|
| 1 | Top hit | *Bifidobacterium longum* | `WP_250237484.1` | 100 | 99.16 | 0.0 |
| 1 | Ref 2 | *Bifidobacterium tsurumiense* | `WP_026642872.1` | 100 | 91.81 | 0.0 |
| 1 | Ref 3 | *Galliscardovia ingluviei* | `WP_188354922.1` | 100 | 84.99 | 0.0 |
| 1 | Ref 4 | *Timonella senegalensis* | `WP_333811428.1` | 97 | 72.70 | 0.0 |
| 2 | Top hit | *Lactiplantibacillus plantarum* | `WP_280948793.1` | 100 | 99.67 | 0.0 |
| 2 | Ref 2 | *Lactiplantibacillus carotarum* | `WP_318766831.1` | 100 | 96.93 | 0.0 |
| 2 | Ref 3 | *Paucilactobacillus vaccinostercus* | `WP_057778666.1` | 99 | 87.39 | 0.0 |
| 2 | Ref 4 | *Vagococcus acidifermentans* | `WP_170175109.1` | 99 | 79.55 | 0.0 |
| 3 | Top hit | *Citricoccus zhacaiensis* | `WP_188806039.1` | 100 | 90.37 | 0.0 |
| 3 | Ref 2 | *Kocuria palustris* | `WP_278856784.1` | 100 | 86.66 | 0.0 |
| 3 | Ref 3 | *Micrococcoides hystricis* | `MFC0581812.1` | 98 | 86.41 | 0.0 |
| 3 | Ref 4 | Dermatophilaceae bacterium | `HET7276852.1` | 100 | 77.81 | 0.0 |
| 4 | Top hit | *Staphylococcus aureus* | `WP_349740336.1` | 100 | 99.83 | 0.0 |
| 4 | Ref 2 | *Staphylococcus pasteuri* | `WP_041613831.1` | 100 | 96.96 | 0.0 |
| 4 | Ref 3 | *Macrococcus* sp. DPC7161 | `WP_129065494.1` | 100 | 88.27 | 0.0 |
| 4 | Ref 4 | *Abyssicoccus albus* | `WP_077140926.1` | 99 | 84.89 | 0.0 |
| 5 | Top hit | Unclassified *Brachybacterium* | `WP_444578047.1` | 100 | 95.52 | 0.0 |
| 5 | Ref 2 | *Brachybacterium huguangmaarense* | `WP_263594217.1` | 100 | 90.62 | 0.0 |
| 5 | Ref 3 | *Devriesea agamarum* | `WP_058235310.1` | 100 | 87.95 | 0.0 |
| 5 | Ref 4 | *Pseudactinotalea terrae* | `WP_156252105.1` | 100 | 77.89 | 0.0 |

Oscillatoriaceae cyanobacterium `HEY9720465.1` was selected as the outgroup during BLASTP comparison restricted to cyanobacteria, because it is annotated as RpoB and aligned across 86–97% of the five queries, with E-values reported as 0.0. The candidate also provides a taxonomically external lineage for rooting the tree (Hug et al., 2016).

To repeat this step, search each predicted protein using NCBI Protein BLAST against ClusteredNR with the default search settings. Download the selected reference proteins as FASTA files and retain the original NCBI headers containing organism names in square brackets. The reference accessions and search date above provide a record of the manual sequence selection.

Place the 20 reference protein FASTAs in `results/fasta_files/references/`, using filenames that match `group*_reference_*.fasta`. Save the cyanobacterial RpoB outgroup as `results/fasta_files/outgroup.fasta`. 

[`05_phylogeny_prep.sh`](scripts/05_phylogeny_prep.sh) combines the five translated representatives, 20 reference proteins and the outgroup into one 26-sequence FASTA. It also changes the downloaded NCBI headers to taxon names.

```bash
bash scripts/05_phylogeny_prep.sh
```

Check that `results/fasta_files/phylogeny_sequences.fasta` contains 26 FASTA headers and that every label is unique. The header replacement in this script expects organism names inside square brackets in the downloaded reference headers.


### 6. Align the RpoB proteins

Transfer `results/fasta_files/phylogeny_sequences.fasta` and [`06_alignment.sh`](scripts/06_alignment.sh) to the same Blue Pebble working directory. The HPC script expects the FASTA to be named `phylogeny_sequences.fasta` in the directory from which the job is submitted.

```bash
cd ~/mmeat
sbatch 06_alignment.sh
```

The script checks for 26 sequences before running Clustal Omega. Copy the resulting `phylogeny_aligned.fasta` back to `results/fasta_files/` in the local repository.

For example, from the local `mmeat/` directory, copy the input FASTA and SLURM script to the same Blue Pebble folder:

```bash
scp results/fasta_files/phylogeny_sequences.fasta scripts/06_alignment.sh YOUR_USERNAME@bp1-login.acrc.bris.ac.uk:~/mmeat/
```

Submit `06_alignment.sh` from `~/mmeat/` on Blue Pebble, as shown above. After the job has completed, copy the alignment back from the Mac Terminal:

```bash
scp YOUR_USERNAME@bp1-login.acrc.bris.ac.uk:~/mmeat/phylogeny_aligned.fasta results/fasta_files/
```



### 7. Estimate and assess the phylogenetic tree

Open [`07_tree.Rmd`](scripts/07_tree.Rmd) in RStudio and knit it with the file located in `scripts/`.

The analysis reads the 26-protein alignment as amino acids, then:

1. Calculates protein distances with the LG model and estimates a neighbour-joining tree.
2. Roots the tree using the Oscillatoriaceae cyanobacterium sequence.
3. Optimises maximum-likelihood trees under WAG and LG using nearest-neighbour interchange.
4. Compares the models by Akaike Information Criterion (AIC).
5. Compares the NJ and ML topologies and estimates bootstrap support with 100 replicates.
6. Saves the rooted ML tree and figures in `results/`.

The current R script uses the **untrimmed** Clustal Omega protein alignment. It does not run Gblocks. The tree and figure files are generated locally in R.


## Methodological decisions

**DNA distances and ordination.** The DNA sequences were aligned before calculating pairwise distances because the comparisons need corresponding nucleotide positions. Raw distances show the proportion of differences between pairs. JC69 was used to account for multiple substitutions at the same site, following the R practical (Keating, 2026). This is a simple model, and its assumption of equal base frequencies is not fully met by the dataset. The corrected distances are therefore less certain for the most divergent pairs. Principal coordinates analysis (PCoA) was used to visualise the resulting distance structure (Gower, 1966).

**Clustering.** PCoA was used to inspect the distance structure before assigning sequence groups. K-means was run on ten PCoA axes rather than only the first two shown in the main plot, retaining the separation visible on axes 3 and 4 (Hartigan and Wong, 1979). The five-group solution was selected because it had the highest mean silhouette width across the tested values of `k`, rather than choosing the number of groups from the figure alone (Rousseeuw, 1987). The random seed and number of starting points were fixed in `02_clustering.Rmd` to make the clustering reproducible.

**Representative selection and translation.** A medoid was chosen from each group because it is an observed DNA sequence with the lowest mean distance to other group members (Kaufman and Rousseeuw, 1990). This avoids using an artificial sequence derived from the k-means cluster centre. The predicted proteins were obtained using Biopython to translate both strands in all three reading frames and select the longest stop-free fragment (Cock et al., 2009). This was a practical way to analyse unannotated DNA fragments, but a long stop-free fragment does not establish the true start or end of a gene.

**Reference sequences and outgroup.** BLASTP provided the initial protein identification by comparing the translated sequences with known proteins (Altschul et al., 1997). All five representatives matched RNA polymerase β-subunit (RpoB), which is used for bacterial identification and phylogenetic analysis (Adékambi et al., 2009). References were selected to include comparisons within a genus and across more distant taxa, so each representative could be assessed in a broader phylogenetic context. The outgroup was a cyanobacterial RpoB homologue from outside the two ingroup phyla, Bacillota and Actinomycetota (Hug et al., 2016). Outgroup choice was based on taxonomy and sequence homology, not BLASTP rank against any one group.

**Tree estimation and support.** Neighbour joining provided a starting tree from LG protein distances (Le and Gascuel, 2008). Maximum-likelihood optimisation was then performed using WAG and LG protein substitution models (Whelan and Goldman, 2001, Le and Gascuel, 2008). AIC was used to compare the fitted models, with WAG giving the lower value (Akaike, 1974). The selected tree was rooted using the cyanobacterial outgroup. Bootstrap resampling was used to assess how consistently the alignment supported the inferred branches (Felsenstein, 1985). Only 100 replicates were used, and the alignment was not trimmed, so the less well-supported placements should be interpreted cautiously.


## Main results

The DNA alignment contained 100 sequences and 3,897 aligned positions. The analysis supported five sequence groups, with the highest mean silhouette width at `k = 5` (0.806).

| Group | Sequences | RpoB-based taxonomic association |
| --- | ---: | --- |
| 1 | 17 | *Bifidobacterium longum* |
| 2 | 22 | *Lactiplantibacillus plantarum* |
| 3 | 22 | Micrococcaceae, near *Citricoccus* and *Kocuria* |
| 4 | 17 | *Staphylococcus aureus* |
| 5 | 22 | *Brachybacterium* sp. |

Group 4 was found only at outlets 01 and 02, with nine and eight sequences respectively. The remaining groups were distributed more widely. BLASTP identified all five representatives as RNA polymerase beta subunit (RpoB).

For the phylogenetic analysis, WAG had the lower AIC of the two protein models compared. The rooted ML tree placed Group 4 with *S. aureus*. Group 3 had less certain resolution within Micrococcaceae, including limited bootstrap support for its relationship with *Citricoccus zhacaiensis*.

![Rooted maximum-likelihood RpoB tree](results/figures/fig3_ml_tree.png)

*Rooted maximum-likelihood phylogeny of the five representative RpoB proteins, 20 reference proteins and a cyanobacterial outgroup. Group representatives are marked in red. Generated by `07_tree.Rmd`.*


## Limitations

The analysis is based on a single protein-coding locus. An RpoB gene tree can help identify taxonomic affinities, but cannot establish strain-level transmission or the source of contamination. Detecting a sequence associated with *S. aureus* does not demonstrate enterotoxin production or confirm food poisoning.

The protein alignment was not trimmed, which may retain uncertain alignment positions. Bootstrap support was calculated from 100 replicates and some relationships within Micrococcaceae remained poorly supported. The reference sampling was also limited to four proteins per group.

A more complete outbreak investigation would require epidemiological exposure information, food traceability and appropriate microbiological testing. Whole-genome sequencing and enterotoxin evidence would be needed to assess relationships among suspected *S. aureus* isolates and their pathogenic potential.


## Outputs and reproducibility

The main outputs are the prepared nucleotide FASTA files, DNA and protein alignments, five representative sequences, the rooted Newick tree and figures in `results/figures/`. The R Markdown files provide the analysis code, intermediate calculations and explanations of method choices.

The workflow depends on two manual steps that are not contained in the scripts: transfer of files to and from Blue Pebble, and BLASTP-based selection and download of the 20 reference proteins and outgroup. Reproducing the phylogeny therefore requires those exact FASTA inputs, not just the five representative sequences. The reference accession numbers and BLASTP search date are recorded in Section 5.

Reproducibility was supported by recording the parameters used for each analysis. K-means clustering used `set.seed(123)` and `nstart = 25`, with the number of groups selected by mean silhouette width. The phylogenetic analysis compared WAG and LG protein substitution models using AIC and estimated branch support with 100 bootstrap replicates. These settings are documented in the relevant R Markdown files.

The R, Python, Biopython, Clustal Omega and R package versions used for the analysis are recorded under **Software and requirements**. Although the software versions are documented, the environment is not managed by a lockfile, so dependencies must be installed separately when reproducing the analysis.

The repository structure documents the seven analysis files, their input requirements and the expected locations of the generated outputs. The original FASTA inputs, where sharing is permitted, and the reference and outgroup sequences are required to reproduce the full pipeline. The tree figure is linked under **Main results**, with the rooted Newick file saved as `results/ml_tree_rooted_bootstrap.nwk`.

The analysis was developed for a simulated foodborne outbreak investigation. The available sequence data support taxonomic identification and comparison of the five bacterial groups, but cannot independently establish strain-level transmission, enterotoxin production or the source of contamination.


## Sources and acknowledgements

The data and assessment scenario were supplied for the University of Bristol *Introduction to Bioinformatics* module. The scripts were developed using the module's Bash, HPC and R phylogenetics worksheets, including Keating's *Exploring Sequence Evolution and Phylogenetic Trees in R* practical (2026).

Methodological and software references are provided below, with additional explanations and citations in the R Markdown files and report. These include the sources for JC69 distances, PCoA, silhouette analysis, medoid selection, Biopython, Clustal Omega and phylogenetic inference in R.


## References

Adékambi, T., Drancourt, M. and Raoult, D. (2009) 'The *rpoB* gene as a tool for clinical microbiologists', *Trends in Microbiology*, 17(1), pp. 37–45. https://doi.org/10.1016/j.tim.2008.09.008.

Akaike, H. (1974) 'A new look at the statistical model identification', *IEEE Transactions on Automatic Control*, 19(6), pp. 716–723. https://doi.org/10.1109/TAC.1974.1100705.

Altschul, S.F., Madden, T.L., Schäffer, A.A., Zhang, J., Zhang, Z., Miller, W. and Lipman, D.J. (1997) 'Gapped BLAST and PSI-BLAST: a new generation of protein database search programs', *Nucleic Acids Research*, 25(17), pp. 3389–3402. https://doi.org/10.1093/nar/25.17.3389.

Cock, P.J.A. et al. (2009) 'Biopython: freely available Python tools for computational molecular biology and bioinformatics', *Bioinformatics*, 25(11), pp. 1422–1423. https://doi.org/10.1093/bioinformatics/btp163.

Felsenstein, J. (1985) 'Confidence limits on phylogenies: an approach using the bootstrap', *Evolution*, 39(4), pp. 783–791. https://doi.org/10.1111/j.1558-5646.1985.tb00420.x.

Gower, J.C. (1966) 'Some distance properties of latent root and vector methods used in multivariate analysis', *Biometrika*, 53(3–4), pp. 325–338. https://doi.org/10.1093/biomet/53.3-4.325.

Hartigan, J.A. and Wong, M.A. (1979) 'A k-means clustering algorithm', *Journal of the Royal Statistical Society: Series C (Applied Statistics)*, 28(1), pp. 100–108. https://doi.org/10.2307/2346830.

Hug, L.A. et al. (2016) 'A new view of the tree of life', *Nature Microbiology*, 1, article 16048. https://doi.org/10.1038/nmicrobiol.2016.48.

Kaufman, L. and Rousseeuw, P.J. (1990) *Finding Groups in Data: An Introduction to Cluster Analysis*. New York: John Wiley & Sons. https://doi.org/10.1002/9780470316801.

Keating, J.N. (2026) *Exploring Sequence Evolution and Phylogenetic Trees in R*. Introduction to Bioinformatics practical worksheet. University of Bristol. Unpublished teaching material.

Le, S.Q. and Gascuel, O. (2008) 'An improved general amino acid replacement matrix', *Molecular Biology and Evolution*, 25(7), pp. 1307–1320. https://doi.org/10.1093/molbev/msn067.

Rousseeuw, P.J. (1987) 'Silhouettes: a graphical aid to the interpretation and validation of cluster analysis', *Journal of Computational and Applied Mathematics*, 20, pp. 53–65. https://doi.org/10.1016/0377-0427(87)90125-7.

Schliep, K.P. (2011) 'phangorn: phylogenetic analysis in R', *Bioinformatics*, 27(4), pp. 592–593. https://doi.org/10.1093/bioinformatics/btq706.

Whelan, S. and Goldman, N. (2001) 'A general empirical model of protein evolution derived from multiple protein families using a maximum-likelihood approach', *Molecular Biology and Evolution*, 18(5), pp. 691–699. https://doi.org/10.1093/oxfordjournals.molbev.a003851.

## ChatGPT (free version) prompts used

ChatGPT (OpenAI) was used as a learning resource to better understand best practices for documenting and organising reproducible bioinformatics workflows (All within University of Bristol's Category 3 AI use limitations).

1. Imagine you are a master's student doing bioinformatics, could you please give me a template for what an adequate README.md document should look like for a genomics pipeline. Use the internet and include where you got this information from.
2. Imagine you are a master's student doing bioinformatics, could you please give me a template for what an adequate R markdown document should look like for a genomics pipeline, including where analysis should be positioned and what important things I should include in the comments. Use the internet and include where you got this information from.
3. What is an exhaustive list of everything I should include in comments / descriptions in order to make this analysis fully reproducible?
4. How should I document manual steps in a computational workflow, eg. selecting reference sequences or downloading data from online databases, so that these decisions are documented and reproducible?
5. Imagine you are a master's student doing bioinformatics, how would you organise your GitHub repository so that someone else could easily understand and reproduce the analysis? What folders and files should I include, and why?
6. What is the best way to document the software versions, R packages and Python libraries used in a bioinformatics pipeline? How much detail should I include to make sure someone else could run the same analysis on their computer?
7. Imagine you are reviewing a bioinformatics pipeline written by a master's student. What information would you expect to find in the README and code comments to understand why certain methods and parameters were chosen?
8. How detailed should my comments be in R Markdown? I want someone who has not seen my analysis before to understand what each section is doing and why, without having unnecessary comments explaining obvious lines of code.
9. What is the best way to document the input files and any changes made to them during a computational analysis? For example, if files have been renamed, combined or reformatted, how should I explain this so that the original data can still be traced?
10. How should I explain the reasoning behind choosing particular analysis parameters in my code comments? Should I include why I chose certain values, or is it enough to explain what the parameters do?
11. If someone wanted to reproduce my entire bioinformatics analysis from the beginning, what instructions would they need? Could you provide a checklist of what should be included in the README, using published guidance on reproducible computational research?
12. What is the best way to document where the figures and output files come from in an R Markdown analysis? How can I make it clear which parts of the code produce each result?
13. How can I make sure my computational pipeline is reproducible if someone is using a different operating system or does not have access to the same computing environment?
14. What are common mistakes master's students make when documenting bioinformatics analyses, particularly in their README files and R Markdown scripts? How can I avoid these without overcomplicating the documentation?

Any repeating questions were asked in an attempt for clarity and to rephrase wording or structure which did not make sense to me the first time.





