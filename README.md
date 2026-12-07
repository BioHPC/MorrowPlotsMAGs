# Morrow Plots Metagenomics Pipeline

Scripts accompanying the manuscript:

> **Metagenome-Assembled Genomes from the Historic Morrow Plots Reveal Management-Associated Dominance of Archaeal Ammonia Oxidizers**
>
> Viet D. Nguyen, Chushu Gao, Cory Gardner, Zhine Wang, Andrew J. Margenot, Laibin Huang\*, and Tae-Hyuk Ahn\*

## Repository Structure

```
├── Trimming_QC_scripts/  # Read quality control and trimming
│   ├── 01_fastqc.sh
│   └── 02_trim.sh
├── CoAssembly_Binning_Scripts/  # Co-assembly, binning, mapping, and annotation
│   ├── 01_make_groups.sh
│   ├── 02_coassemble.sh
│   ├── 03_map_and_depth.sh
│   ├── 04_metabat2.sh
│   ├── 05_prepare_maxbin2_inputs.py
│   ├── 06_maxbin2.sh
│   ├── 07_concoct.sh
│   ├── 08_prepare_dastool_inputs.py
│   ├── 09_dastool.sh
│   ├── 10_prepare_checkm_inputs.py
│   ├── 11_checkm.sh
│   ├── 12_prepare_drep_inputs.py
│   ├── 13_drep.py
│   ├── 14_export_drep.py
│   ├── 15_prepare_mapping_inputs.py
│   ├── 16_build_mapping_reference.py
│   ├── 17_mapping_index.sh
│   ├── 18_map_sample_to_catalogue.sh
│   ├── 19_map_remaining_samples.sh
│   ├── 20_aggregate_mag_abundance.py
│   ├── 21_export_mag_sample_coverage.py
│   ├── 22_kraken2_group.sh
│   ├── 23_bbmap_group_coverage.sh
│   ├── 24_download_eggnog_database.sh
│   ├── 25_download_kofam_database.sh
│   ├── 26_predict_genes.py
│   ├── 27_eggnog.sh
│   ├── 28_kofamscan.sh
│   └── 29_summarize_kofam.py
├── Tree_Script/  # Phylogenetic tree construction and gene validation
│   ├── 01_gtdbtk.sh
│   ├── 02_build_domain_trees.py
│   ├── 03_join_domain_trees.py
│   ├── 04_shorten_tree_labels.py
│   ├── 05_prepare_amo_candidates.py
│   ├── 06_attach_candidate_taxonomy.py
│   ├── 07_extract_nitrification_panel.py
│   ├── 08_reference_amo_search.py
│   ├── 09_prepare_aoa_validation.py
│   ├── 10_align_amoA.py
│   ├── 11_amoA_iqtree.py
│   ├── 12_prepare_aoa_heatmap_tree.py
│   ├── 13_extract_aoa_heatmap_evidence.py
│   ├── 14_check_aoa_BC_references.py
│   ├── 15_download_aoa_reference_genomes.py
│   ├── 16_predict_aoa_reference_genes.py
│   ├── 17_search_aoa_reference_panel.py
│   ├── 18_prepare_marker_alignment.py
│   ├── 19_marker_bootstrap.sh
│   ├── 20_prepare_aoa_lineage_references.py
│   ├── 21_align_aoa_lineage_queries.py
│   └── 22_place_aoa_lineage_queries.py
├── Figure_Scripts/  # Figure and table generation
│   ├── 01_catalogue_quality_figures.py
│   ├── 02_drep_cluster_figures.py
│   ├── 03_table1.py
│   ├── 04_figure2b.py
│   ├── 05_figure2c.py
│   ├── 06_figure2_itol_annotations.py
│   ├── 07_mag_catalogue_tables.py
│   ├── 08_rna_and_catalogue_tables.py
│   ├── 09_run_rna_and_tables.sh
│   ├── 10_functional_overview.py
│   ├── 11_amoA_itol.py
│   ├── 12_aoa_genome_itol.py
│   ├── 13_aoa_reference_heatmap.py
│   ├── 14_prune_figure3.py
│   ├── 15_export_aoa_lineage_strip.py
│   ├── 16_figure3_lineage_strip.py
│   ├── 17_figure3_group_rpkm.py
│   └── 18_supplementary_kraken_mag_comparison.R
├── config/                    # Shared paths, MAG sources, and Figure 3 taxa
├── environments/              # Conda specifications
├── docs/                      # Coverage and abundance definitions
└── tests/                     # Small workflow checks
```

## Prerequisites


The pipeline requires the following tools. Version numbers reflect those used in the manuscript; other compatible versions may also work.

| Tool | Version | Purpose |
|------|---------|---------|
| [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) | 0.11.5 | Read quality assessment |
| [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) | 0.36 | Adapter and quality trimming |
| [MultiQC](https://multiqc.info/) | — | QC report aggregation |
| [MEGAHIT](https://github.com/voutcn/megahit) | 1.2.9 | Metagenomic co-assembly |
| [BBMap](https://sourceforge.net/projects/bbmap/) | 39.33 | Read mapping |
| [samtools](http://www.htslib.org/) | — | BAM sorting and indexing |
| [MetaBAT2](https://bitbucket.org/berkeleylab/metabat) | 2.12.1 | Genome binning |
| [MaxBin2](https://sourceforge.net/projects/maxbin2/) | 2.2.7 | Genome binning |
| [CONCOCT](https://github.com/BinPro/CONCOCT) | 1.1.0 | Genome binning |
| [DAS Tool](https://github.com/cmks/DAS_Tool) | 1.1.7 | Bin refinement |
| [CheckM](https://github.com/Ecogenomics/CheckM) | 1.2.5 | Genome quality assessment |
| [Barrnap](https://github.com/tseemann/barrnap) | 0.9 | rRNA gene prediction |
| [tRNAscan-SE](http://lowelab.ucsc.edu/tRNAscan-SE/) | 2.0.12 | tRNA gene prediction |
| [Kraken2](https://github.com/DerrickWood/kraken2) | — | Taxonomic classification |
| [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk) | 2.5.2 | MAG taxonomy (GTDB r226) |
| [FastTree](http://www.microbesonline.org/fasttree/) | — | Phylogenetic tree construction |
| [IQ-TREE](http://www.iqtree.org/) | 2.4.0 (revision) | Maximum-likelihood phylogenetics |
| [QUAST](https://github.com/ablab/quast) | — | Assembly quality statistics |
| [seqtk](https://github.com/lh3/seqtk) | — | FASTA/FASTQ manipulation |
| [seqkit](https://bioinf.shenwei.me/seqkit/) | — | Sequence toolkit |
| [GNU Parallel](https://www.gnu.org/software/parallel/) | — | Parallel job execution |
| [R](https://www.r-project.org/) | 4.5.2 | Statistical analysis and visualization |
| [dRep](https://github.com/MrOlm/drep) | 3.5.0 | Genome dereplication |
| [fastANI](https://github.com/ParBLiSS/FastANI) | — | Pairwise average nucleotide identity |
| [Mash](https://github.com/marbl/Mash) | — | Initial genome distance screening |
| [Bowtie2](https://github.com/BenLangmead/bowtie2) | — | Competitive sample-to-catalogue read mapping |
| [Prodigal](https://github.com/hyattpd/Prodigal) | 2.6.3 | Protein-coding gene prediction |
| [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper) | 2.1.13 | General functional annotation (database 5.0.2) |
| [KofamScan](https://github.com/takaram/kofam_scan) | 1.3.0 | KO profile searches (study snapshot: October 2026) |
| [HMMER](http://hmmer.org/) | — | Profile hidden Markov model searches |
| [DIAMOND](https://github.com/bbuchfink/diamond) | 2.2.8 | Protein similarity searches |
| [BLAST+](https://blast.ncbi.nlm.nih.gov/) | — | Targeted reference protein searches |
| [MAFFT](https://mafft.cbrc.jp/alignment/software/) | 7.526 | Sequence alignment |
| [RAxML-NG](https://github.com/amkozlov/raxml-ng) | 1.2.2 | Reference-tree model fitting |
| [EPA-ng](https://github.com/Pbdas/epa-ng) | — | Phylogenetic placement of amoA sequences |
| [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/) | 18.40.0 | Reference genome download |

R packages: `data.table`, `dplyr`, `stringr`, `ggplot2`, `patchwork`, `scales`, `tibble`

Python packages: `biopython`, `pandas`, `numpy`, `matplotlib`, `openpyxl`, and `requests`. Conda specifications are in `environments/`; a dash indicates that an exact version has not been established here.

## Pipeline Overview

Scripts within each folder are numbered in execution order. The folders have shared dependencies: complete catalogue construction before taxonomy and annotation, and complete the relevant analyses before generating figures. Optional comparison and export steps do not need to be run for every analysis.

Set the working paths before running scripts:

```bash
export CODE=/path/to/MorrowPlotsMAGs
export MORROW_WORKDIR=/path/to/new_data_work/Revision
export PROJECT_ROOT="$(dirname "$MORROW_WORKDIR")"
export REVISION_ROOT="$MORROW_WORKDIR"
export THREADS=8
cd "$MORROW_WORKDIR"
```

Edit input locations in `config/path_aliases.json` and `config/refined_bin_sources.tsv` to select your analysis outputs. Dated directory names are retained for compatibility with the study files; update their aliases after new runs. Run shell scripts with `bash` and Python scripts in the corresponding environment from `environments/`. The read-QC scripts retain their original `RAW` and `WORK` settings, which should be edited for your installation.

The revised study contains 252 refined bins, 152 quality-eligible MAGs, 126 representatives at 99% ANI and 87 representatives at 95% ANI. Both ANI thresholds are applied independently to the same 152 MAGs. Figure 3 retains 25 study representatives and six reference genomes. A source-group prefix identifies the co-assembly of origin, not exclusive occurrence in that treatment.

---

### 1. Trimming and Quality Control (`Trimming_QC_scripts/`)

**`01_fastqc.sh`** — Assesses raw paired-end reads with FastQC.

**`02_trim.sh`** — Trims adapters and low-quality sequence with Trimmomatic, using a four-base sliding window with minimum average Phred score 30 and a minimum length of 70 bp. Runs post-trimming FastQC and MultiQC.

---

### 2. Co-assembly and Genome Binning (`CoAssembly_Binning_Scripts/`)

**`01_make_groups.sh`** — Groups trimmed reads by co-assembly group and writes the sample/read manifest. Set `TRIMMED_READ_DIR` and `SAMPLE_METADATA` to the original read and metadata locations.

**`02_coassemble.sh`** — Co-assembles each group with MEGAHIT using `meta-large` and a 2,000-bp minimum contig length.

**`03_map_and_depth.sh`** — Maps each sample to its group assembly using BBMap, sorts and indexes BAMs with SAMtools, and calculates per-sample contig depths for binning. FASTA headers are reduced to their first token.

**`04_metabat2.sh`** — Runs MetaBAT2 with a 2,000-bp minimum contig length. Arguments: `GROUP DEPTH_TSV [NEW_OUTPUT_DIRECTORY]`.

**`05_prepare_maxbin2_inputs.py`** — Creates one MaxBin2 abundance input per sample from tab-separated JGI depth columns, matching contig identifiers. Argument: `--group GROUP`.

**`06_maxbin2.sh`** — Runs MaxBin2 using the prepared abundance list, minimum contig length 2,000 bp and probability threshold 0.8. Argument: `GROUP`.

**`07_concoct.sh`** — Splits contigs into 10-kb chunks, calculates chunk coverage, runs CONCOCT, merges chunk assignments and exports bins. Arguments: `GROUP [BAM_DIRECTORY]`.

**`08_prepare_dastool_inputs.py`** — Builds scaffold-to-bin maps from MetaBAT2, MaxBin2 and CONCOCT outputs. Argument: `GROUP`.

**`09_dastool.sh`** — Refines the three bin sets with DAS Tool, BLASTP and score threshold 0.6. Arguments: `GROUP [OUTPUT_DIRECTORY]`.

**`10_prepare_checkm_inputs.py`** — Collects the 252 refined bins using `config/refined_bin_sources.tsv`. Specify `--sources` and a fresh `--out` directory.

**`11_checkm.sh`** — Runs CheckM lineage assessment and exports genome quality statistics. Argument: the prepared CheckM run directory.

**`12_prepare_drep_inputs.py`** — Selects bins with completeness strictly >70% and contamination strictly <10%, giving 152 eligible MAGs in the study. Argument: `--checkm-run PATH`.

**`13_drep.py`** — Runs dRep independently at 99% or 95% ANI with fastANI, primary ANI 0.90, minimum alignment coverage 0.30 and average linkage. Arguments: `99` or `95`, plus `--input-dir PATH`.

**`14_export_drep.py`** — Exports representatives, cluster membership, selection scores and all-bin-to-representative mappings for both thresholds. The study has 126 representatives at 99% ANI and 87 at 95% ANI.

**`15_prepare_mapping_inputs.py`** — Prepares the 33-sample read manifest for competitive catalogue mapping.

**`16_build_mapping_reference.py`** — Combines the 126 ANI99 representatives with unique contig identifiers and records contig-to-MAG mappings. Argument: `--expected 126`.

**`17_mapping_index.sh`** — Builds the Bowtie2 index for the combined ANI99 catalogue.

**`18_map_sample_to_catalogue.sh`** — Maps one sample using Bowtie2 very-sensitive end-to-end alignment, filters alignments at MAPQ ≥10 and flag mask `0xF04`, and calculates SAMtools coverage. Argument: a sample ID such as `MS1`.

**`19_map_remaining_samples.sh`** — Runs the preceding mapping script for samples without completed outputs.

**`20_aggregate_mag_abundance.py`** — Aggregates contig coverage into MAG-level depth, breadth and abundance. Supply `--expected-mags 126`, `--expected-contigs` and `--expected-bp` from the generated reference manifest.

**`21_export_mag_sample_coverage.py`** — Exports the supplementary MAG × sample table, including mean depth, breadth, RPKM and relative depth within the catalogue. RPKM uses mapped read alignments × 10^9 / (MAG length × input read mates); it is not a percentage.

**`22_kraken2_group.sh`** — Classifies pooled group reads using Kraken2, confidence 0.05 and minimum hit groups 2. Set `KRAKEN2_DB` to the study database.

**`23_bbmap_group_coverage.sh`** — Optional BBMap group-reference coverage command, distinct from the competitive ANI99 catalogue mapping. Arguments: `reference.fa R1.fq.gz R2.fq.gz output_prefix`.

**`24_download_eggnog_database.sh`** — Downloads the eggNOG-mapper database used for functional annotation (5.0.2).

**`25_download_kofam_database.sh`** — Downloads KOfam profiles and the KO list into the requested directory. Reuse the study snapshot when reproducing the reported results.

**`26_predict_genes.py`** — Predicts genes in all 152 eligible MAGs using Prodigal single-genome mode and each MAG’s CheckM translation table. Exports protein FASTA, CDS, GFF and gene-to-MAG mapping.

**`27_eggnog.sh`** — Runs eggNOG-mapper on the predicted proteins.

**`28_kofamscan.sh`** — Runs KofamScan against the selected profile database.

**`29_summarize_kofam.py`** — Separates threshold-passing KO assignments from other reported hits and summarizes annotation coverage.

---

### 3. Phylogenetic Tree Construction (`Tree_Script/`)

**`01_gtdbtk.sh`** — Classifies all 252 bins with GTDB-Tk and GTDB release 226. Set `GTDBTK_DATA_PATH`.

**`02_build_domain_trees.py`** — Exports bacterial and archaeal trees and their MAG membership from the selected GTDB-Tk results.

**`03_join_domain_trees.py`** — Joins the bacterial and archaeal trees for Figure 2 display. The joining node is a display convention, not an inferred cross-domain evolutionary relationship.

**`04_shorten_tree_labels.py`** — Creates concise display labels and retains a mapping to the original MAG IDs.

**`05_prepare_amo_candidates.py`** — Extracts candidate AmoA/PmoA genes and sequence-length information from annotation results.

**`06_attach_candidate_taxonomy.py`** — Links candidate genes and the annotated MAG set to GTDB taxonomy.

**`07_extract_nitrification_panel.py`** — Collects gene-level evidence for the nitrification panel, keeping accepted and below-threshold KOfam hits distinct.

**`08_reference_amo_search.py`** — Searches reference AmoA/PmoA proteins against all predicted study proteins.

**`09_prepare_aoa_validation.py`** — Summarizes archaeal AmoA candidates and separates long predictions, partial predictions and short fragments.

**`10_align_amoA.py`** — Aligns the long AmoA candidates and eight reference proteins with MAFFT.

**`11_amoA_iqtree.py`** — Infers the AmoA protein tree with IQ-TREE model selection and branch support.

**`12_prepare_aoa_heatmap_tree.py`** — Selects the 36 study archaeal MAGs used before ANI99 pruning and collects the tree and gene-evidence inputs.

**`13_extract_aoa_heatmap_evidence.py`** — Extracts evidence for amoA, amoB, amoC, amt, glnA and PII.

**`14_check_aoa_BC_references.py`** — Compares AmoB and AmoC candidates with archaeal reference proteins.

**`15_download_aoa_reference_genomes.py`** — Downloads the six reference genome assemblies selected from the GTDB tree.

**`16_predict_aoa_reference_genes.py`** — Predicts protein-coding genes for the six reference genomes.

**`17_search_aoa_reference_panel.py`** — Assesses the same gene panel in the reference genomes.

**`18_prepare_marker_alignment.py`** — Extracts the selected study MAGs and references from the existing GTDB ar53 alignment.

**`19_marker_bootstrap.sh`** — Builds the ar53 genome tree with IQ-TREE ModelFinder and 1,000 ultrafast bootstrap replicates. Arguments: `AR53_MSA TAXA_TSV OUTPUT_DIRECTORY`. Calls the preceding alignment script.

**`20_prepare_aoa_lineage_references.py`** — Prepares the published amoA lineage reference framework and sequence metadata.

**`21_align_aoa_lineage_queries.py`** — Adds study and reference-genome amoA queries to the fixed reference alignment using MAFFT.

**`22_place_aoa_lineage_queries.py`** — Fits the reference model with RAxML-NG and places queries with EPA-ng while preserving the reference topology.

---

### 4. Figure and Table Generation (`Figure_Scripts/`)

**`01_catalogue_quality_figures.py`** — Plots catalogue recovery and genome-quality summaries.

**`02_drep_cluster_figures.py`** — Plots dereplication cluster sizes and representative relationships.

**`03_table1.py`** — Compiles read, assembly and bin recovery statistics for Table 1 using the sample manifest, assembly FASTAs, QUAST and quality results.

**`04_figure2b.py`** — Plots MAG taxonomy for Figure 2B. Specify the selected GTDB-Tk output using `--gtdb-run PATH`.

**`05_figure2c.py`** — Plots genome GC content and length for Figure 2C.

**`06_figure2_itol_annotations.py`** — Creates phylum strips and colored ranges with black labels, the domain strip, and completeness/contamination gradients for the combined 252-bin tree.

**`07_mag_catalogue_tables.py`** — Builds the all-bin and ANI99 representative metadata tables.

**`08_rna_and_catalogue_tables.py`** — Runs domain-aware Barrnap and tRNAscan-SE assessments and updates the catalogue tables with RNA results. Run the preceding catalogue-table script first.

**`09_run_rna_and_tables.sh`** — Launches the preceding RNA/table script in the configured RNA conda environment.

**`10_functional_overview.py`** — Plots annotation coverage and COG-category summaries. Use `--ani 99` for 126 representatives or `--ani 95` for 87 representatives; default is 99.

**`11_amoA_itol.py`** — Exports the AmoA protein tree and associated iTOL labels.

**`12_aoa_genome_itol.py`** — Exports the archaeal genome tree and the study MAG gene-evidence annotations.

**`13_aoa_reference_heatmap.py`** — Adds the assessed reference genomes to the gene-evidence heatmap.

**`14_prune_figure3.py`** — Retains ANI99 representatives and reference tips, subsets matching iTOL datasets and preserves retained pairwise branch distances. Supports `--tree`, `--mapping`, `--out` and repeated `--dataset` arguments.

**`15_export_aoa_lineage_strip.py`** — Summarizes placement evidence and exports lineage annotations.

**`16_figure3_lineage_strip.py`** — Exports the supplied Figure 3 lineage display strip.

**`17_figure3_group_rpkm.py`** — Creates the 12-group RPKM heatmap using arithmetic means across samples, including zeros, displayed as log10(1 + mean RPKM). Reference genomes remain unassessed. Argument: `--coverage PATH`.

**`18_supplementary_kraken_mag_comparison.R`** — Retains the original supplementary phylum-level comparison of Kraken2 read profiles and MAG taxonomy. Set its input paths to the intended result set.

## Citation

If you use these scripts or data, please cite:

> Nguyen, V. D., Gao, C., Gardner, C., Wang, Z., Margenot, A. J., Huang, L.* & Ahn, T.-H.* Metagenome-Assembled Genomes from the Historic Morrow Plots Reveal Management-Associated Dominance of Archaeal Ammonia Oxidizers.
