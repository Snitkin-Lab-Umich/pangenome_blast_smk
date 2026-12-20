# pangenome_blast_smk

A Snakemake pipeline that checks a [Panaroo](https://github.com/gtonkinhill/panaroo) pangenome against BLAST.

Panaroo decides whether each gene family is present or absent in each isolate. It does this from the genome annotations and its pangenome graph. This pipeline tests those calls on a list of accessory gene families. It takes one sequence for each gene family and searches for it with BLAST in every isolate's assembly. For each isolate, it then asks:

- whether there is a good BLAST hit,
- whether the hit falls on the annotated gene that Panaroo assigned to that family, and
- whether the hit sits next to the genes that neighbor the family in the pangenome graph.

The answers are compared with Panaroo's call, and each isolate–gene family pair is labelled **concordant** or **discordant**.

The pipeline was written for *Candida auris* and can be run on one clade at a time.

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

### 1. Extract one query sequence per gene family
`scripts/extract_gene_from_isolate.py`

For each gene family in the accessory list, the script finds the isolates that carry it in the Panaroo presence/absence matrix. It then picks one gene to use as the BLAST query. Hybrid assemblies (isolate names starting `UM_` or `Chi_`) are preferred, and otherwise the last isolate listed is used. The script looks up that gene's coordinates in the isolate's GFF file and cuts the sequence out of the assembly. Gene names must end in `.cds` or `.1`, which means refound genes are not used as queries.

- If the family is not found in any isolate in the filter file, the query is taken from any isolate in the full matrix.
- If the isolate has several paralogs of the family, only the first is used.
- With `spliced_gff: "True"`, the CDS coordinates are used. Otherwise, the parent mRNA coordinates are used, so that introns don't split the gene.

All queries are written to one FASTA file, with each sequence named after its gene family.

### 2. BLAST
Rule `caurisblast`

The pipeline clones [caurisblast](https://github.com/Snitkin-Lab-Umich/caurisblast) and runs a nucleotide `blastn` search of the queries against every assembly. The e-value cutoff and word size come from the config. `blast_subject` can be one of two things:

- an existing BLAST database FASTA (ending in `.fasta` or `.fa`), or
- a folder of assemblies, from which a database is built (limited to isolates in the filter file).

### 3. Annotate each BLAST hit
`scripts/add_annotations_to_blast.py`

For every hit, the script checks the subject isolate's GFF for CDS features that overlap the hit, and keeps the one with the largest overlap. It then looks up which Panaroo gene family that CDS belongs to. It also looks up the family's category, such as core or accessory, from the categories file (see Inputs). This shows whether a hit lands on the expected gene family, on a different one, or on no annotated gene.

### 4. Find each gene family's neighbors
`scripts/find_pangenome_neighbors.py`, `scripts/summarize_neighbor_db.py`

For each isolate and each accessory gene family, the script reads the family's neighbors from the Panaroo graph (`final_graph.gml`). It then finds where those neighbors are in that isolate's GFF.

- A neighbor may be absent from an isolate. In that case, the script steps outward through the graph to the nearest family that is present, checking up to 20 families. Families with paralogs in that isolate are skipped.
- At most two neighbors are kept. A pair on the same scaffold is preferred.

The output is one table per isolate, `neighbor_db/<clade>/<isolate>_accessory_neighborfile.tsv`. It lists the position of the gene family, if present, and of its two neighbors. `neighborDB_summary_*.tsv` counts how often 2, 1 or 0 neighbors were found, for present and absent genes separately.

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

**Summary matrix** (`panaroo_blast_summary_matrix_*.tsv`): this has the same layout as the Panaroo matrix, with one code in each cell. For example:

```
CON_Perfect_OVexpected_e2f2
 │     │        │        └─ e = neighbors expected, f = neighbors found next to the hit, trailing "l" = long distance
 │     │        └─ overlap: OVexpected (same family), OVg<N> (another family), OVgene (an annotated gene with no family), OVnone
 │     └─ BLAST: Perfect, Present or Missing
 └─ CON (agrees with Panaroo) or DIS (disagrees)
```

A pair is concordant (`CON`) in three cases:
- Panaroo calls the gene **present**, and there is a good hit that overlaps the expected gene family.
- Panaroo calls the gene **refound**, and there is a good hit with no annotation overlap. Refound genes are not in the original GFF, so no overlap is expected.
- Panaroo calls the gene **absent**, and there is no good hit.

Everything else is `DIS`. Isolates that were not searched are marked `NOT_SEARCHED`.

**Comparison table** (`panaroo_blast_comparison_*.tsv`): this is the main output, with one row per gene family. Isolates that Panaroo calls present or absent are each split into five BLAST outcomes:

| Outcome | Meaning |
|---|---|
| `NoHit` | No hit passed the thresholds |
| `OffTarget` | A hit was found, but not on the same scaffold as any expected neighbor |
| `HitMissing` | A hit was found, but it overlaps no annotated gene |
| `HitConcordant` | The hit overlaps a gene from the same gene family |
| `HitDiscordant` | The hit overlaps a gene from a different gene family |

The table also gives:
- the mean number of expected and found neighbors,
- the other gene families that hits landed on, and which of those never appear in the same isolate as the query family (possible split families),
- the number of perfect matches among Panaroo absences.

**Neighbor table** (`panaroo_blast_neighbor_comparison_*.tsv`): this counts isolates by expected versus found neighbors (for example `2e1n`), separately for Panaroo presences and absences. It is mainly useful for troubleshooting.

## Inputs

All inputs are set in `config/config.yaml`. The `config_clade*.yaml` files are examples for single clades.

| Key | Description |
|---|---|
| `prefix` | Run name; results go to `results/<prefix>/` |
| `clade` | `clade_I`, `clade_III` or `clade_IV` selects that clade's category column in the categories file. Any other value uses the species-wide `category` column |
| `accessory_gene_list` | One-column CSV of Panaroo gene family names, with the header `gene_family` |
| `filterfile` | Isolate names, one per line with no header. Only these isolates are used, in every step |
| `assemblies_dir` | Assemblies used for Panaroo, named `<isolate>.scaffolds.fa` |
| `gff_dir` | GFF files used for Panaroo, named `<isolate>.gff` or `<isolate>.gff3` |
| `spliced_gff` | `"True"` if introns have been spliced out of the GFF and assembly files |
| `pangenome_matrix` | Panaroo presence/absence CSV with gene names in each cell (`gene_presence_absence.csv`) |
| `pangenome_categories` | The same matrix, with a `category` column for each clade (`category_cI`, `category_cIII`, `category_cIV`) or species-wide (`category`) |
| `pangenome_graph` | Panaroo `final_graph.gml` |
| `blast_subject` | A BLAST database FASTA or a folder of assemblies (see step 2) |
| `caurisblast_repo` | URL of the caurisblast repository |
| `eval_threshold`, `wordsize` | blastn settings |
| `minimum_identity`, `minimum_coverage` | Hit filters, as fractions (default 0.9) |
| `max_distance` | Distance from a neighbor, in bp, beyond which a hit is flagged long-distance (default 50,000) |
| `overlap_threshold` | Smallest overlap, as a fraction of the alignment, that counts as hitting an annotation (default 0.1) |

**Isolate names:** the scripts only treat matrix columns as isolates when their names start with `SRR`, `ARR`, `DRR`, `ERR`, `UM_`, `Chi_` or `b8441`. Other names are dropped without a warning. To use other names, edit the prefix tuple in the scripts.

## Running

Requirements: Snakemake, BLAST+ (tested with 2.16.0), and a conda environment named `biopython` that has Biopython, pandas, gffutils and networkx.

```bash
module load Bioinformatics snakemake blast-plus/2.16.0
snakemake -s workflow/pangenome_blast.smk -p --configfile config/config.yaml --profile ./profile/
```

`profile/config.yaml` and `run_panblast.job` are set up for SLURM on the University of Michigan Great Lakes cluster. Change the account and partition before using them.

## Other scripts

- `scripts/gene_family_order_v2.py` (run with `run_gene_order.job`): estimates the order of accessory gene families along a reference genome's scaffolds from the neighbor tables. Absent families are placed using their neighbors' positions. It is run separately from the pipeline.
- Scripts without `_v3`/`_v4` suffixes, and `sort_by_network_graph.py` and `make_clade_file.py`, are earlier versions or helpers that the workflow does not use.
