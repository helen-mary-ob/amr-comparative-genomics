# AMR comparative genomics

Comparison of antibiotic resistance gene profiles in nine complete bacterial
genomes: E. coli, Klebsiella pneumoniae and Pseudomonas aeruginosa.

## Question
How do predicted resistance gene profiles differ between these three species,
and between strains of the same species?

## Data
Nine complete RefSeq genomes from NCBI, three per species (accessions in
`data/genome_list.csv`).

## Methods
1. Resistance genes were predicted with CARD RGI (web portal), keeping Perfect
   and Strict hits.
2. The nine result tables were combined and summarised in Python (pandas,
   seaborn) with `analyze_rgi.py`.
3. Counts were checked against the CARD result tables.

## Results
- Genomes carried 28 to 64 different resistance-related genes. P. aeruginosa
  was consistent (55 to 58); K. pneumoniae varied most (28 to 57).
- Efflux pump families dominated all genomes. P. aeruginosa had the most RND
  pump hits (32 to 34), while E. coli had more MFS pump hits (11 to 14).
- One K. pneumoniae genome (GCF_011045595.1) carried acquired-type genes that
  were rare in the others, including sul1, sul2, arr-3, AAC(6')-Ib10, mphA,
  catB3, dfrA12, tet(C), TEM-1, OXA-1, CTX-M-65 and NDM-3 (predicted from
  sequence, not tested in the lab).
- Only 2 genes were found in all nine genomes.

![Genes per genome](results/figures/genes_per_genome.png)
![Gene families](results/figures/heatmap_gene_families.png)
![Drug classes](results/figures/drug_classes.png)

## Limitations
- CARD predicts resistance genes from sequence. Nothing was tested in the lab.
- CARD also counts built-in genes such as efflux pumps, so hit counts do not
  prove a strain is resistant.
- One gene can be linked to several drug classes, so class counts add up to
  more than the number of genes.
- Six hits per P. aeruginosa genome (Mex and Nal genes) have no family or drug
  class in CARD and are missing from the family and class figures.
- Only three genomes per species, so patterns may not hold for other strains.

## Files
- `data/genome_list.csv`: genome accessions
- `results/rgi/`: CARD result tables
- `results/figures/`: figures and summary tables
- `analyze_rgi.py`: analysis script

## What I learned
- I learned the steps of a genomics analysis: getting genomes from NCBI,
  finding resistance genes with CARD, and combining the results in Python.
- I learned that predicted resistance genes are not the same as proven
  resistance. CARD counts built-in genes such as efflux pumps, so a high count
  alone does not mean a resistant strain.
- I found that my first drug class chart was misleading, because one gene can
  be linked to several classes. I replaced it with a heatmap that says so.
- I checked the script's numbers against the original CARD tables, and I
  learned to use GitHub to keep the data, results and README together.
- The analysis script was written with help from an AI assistant (Claude).
  I ran it, checked its output, and I am now learning Python so I can
  write and change scripts like this myself.
