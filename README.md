# pangenome_blast_smk

A Snakemake pipeline that checks a [Panaroo](https://github.com/gtonkinhill/panaroo) pangenome against BLAST.

This pipeline is meant to help identify a high-confidence set of accessory gene families from an initial Panaroo pangenome. For each gene family you'd like to test, this pipeline will extract a single query sequence and perform a BLAST search against all isolate assemblies. For each individual isolate, the pipeline will determine:

- whether there is a good BLAST hit,
- whether the hit falls on the annotated gene that Panaroo assigned to that family, and
- whether the hit sits next to the genes that neighbor the family in the pangenome graph.

The answers are compared with Panaroo's call, and each isolate–gene family pair is labelled **concordant** or **discordant**.

The pipeline was originally written for the publication "Pangenome and genome-scale essentiality in the emerging fungal pathogen Candidozyma auris", and the workflow below describes the analysis and dataset used in that paper.

## Workflow

```
accessory gene list ─► extract_accessory_gene_sequences ─► caurisblast (blastn)
                                                               │
                                                     add_annotations_to_blast
                                                               │
Panaroo graph ─► find_pangenome_neighbors ─► summarize_neighbor_db
                              │                                │
                              └──────────► summarize_blast_results
                                                     │
                                               output_matrix
                                                     │
                                            compare_panaroo_blast
```
Below is a brief summary of each major step.

### 1. Extract one query sequence per gene family
`scripts/extract_gene_from_isolate.py`

A specific query sequence is chosen for each gene family. When possible, this sequence is drawn from within the specified clade and from a hybrid assembly (which are prefixed with `UM_` or `Chi_` in this dataset). Refound genes are not considered for this query sequence.

### 2. BLAST
Rule `caurisblast`

The pipeline clones [caurisblast](https://github.com/Snitkin-Lab-Umich/caurisblast) and runs a nucleotide `blastn` search of the queries against every assembly. The default evalue cutoff of 1e-5 can be adjusted as needed. Either a directory of assemblies (preferably the assemblies used to run Panaroo) or a BLAST database must be provided on this step.

### 3. Annotate each BLAST hit
`scripts/add_annotations_to_blast.py`

For every hit, the script checks the subject isolate's GFF for CDS features that overlap the hit, and keeps the one with the largest overlap. It then looks up which Panaroo gene family that CDS belongs to. It also looks up the family's category, such as core or accessory, from the categories file (see Inputs). This shows whether a hit lands on the expected gene family, on a different one, or on no annotated gene.

### 4. Find each gene family's neighbors
`scripts/find_pangenome_neighbors.py`, `scripts/summarize_neighbor_db.py`

This step provides additional information for troubleshooting in the form of synteny information for the accessory gene families. For each isolate and each accessory gene family, the script reads the family's neighbors from the Panaroo graph (`final_graph.gml`). It then finds where those neighbors are in that isolate's GFF. This creates a summary describing the nearest two genes for each query gene family in every isolate. 

### 5. Pick the best hit in each isolate
`scripts/read_blast_neighbors_v4.py`

Hits are first filtered by identity (`minimum_identity`), e-value (1e-5) and query coverage (`minimum_coverage`). If any hits pass in an isolate, the best one is chosen in this order:

1. The most expected neighbors on the same scaffold as the hit
2. A perfect match (100% identity over the full query)
3. Within `max_distance` bp of its neighbors (otherwise flagged as long-distance)
4. No overlap with an annotation

An overlap that covers less than `overlap_threshold` of the alignment is ignored. Gene families with no BLAST hits at all are still reported for every isolate. The result is one row per gene family × isolate.

### 6. Compare with Panaroo
`scripts/make_blast_summary_matrix.py`, `scripts/compare_panaroo_blast_v3.py`

The results of the BLAST searches are compared with Panaroo. Every isolate is assigned either concordance or discordance based on whether BLAST and Panaroo agreed or not. The output is provided in the same format as Panaroo, with detailed information in each cell about the outcome of the BLAST hit, including if it overlapped an annotation and if the expected synteny information was found. 

## Inputs

All inputs are set in `config/config.yaml`. See the `config_clade*.yaml` files for examples and a detailed explanation of each input.


## Running

Requirements: Snakemake, BLAST+ (tested with 2.16.0), and a conda environment named `biopython` that has Biopython, pandas, gffutils and networkx.

```bash
module load Bioinformatics snakemake blast-plus/2.16.0
snakemake -s workflow/pangenome_blast.smk -p --configfile config/config.yaml --profile ./profile/
```

`profile/config.yaml` and `run_panblast.job` are set up for SLURM on the University of Michigan Great Lakes cluster. Change the account and partition before using them.

## Other Notes

- `scripts/gene_family_order_v2.py` (run with `run_gene_order.job`): This script estimates the order of accessory gene families along a reference genome's scaffolds from the neighbor tables. Absent families are placed using their neighbors' positions. It is run separately from the pipeline.
- In this dataset, all isolates had a set of known prefixes (i.e. 'SRR', 'UM_', etc.) These will need to be changed to run this analysis with a separate dataset. 
