# Morrow Plots MAG analysis

Analysis scripts for the revised Morrow Plots metagenome-assembled genome (MAG) dataset. The revised workflow is in [`scripts/`](scripts/). It covers corrected binning, quality filtering, dereplication, sample-level mapping, taxonomy, functional annotation, and manuscript tables and figures.

## MAG sets used in the revision

| Stage | Genomes | Use |
|---|---:|---|
| Refined bins across 12 co-assemblies | 252 | Bin inventory, quality assessment, taxonomy and RNA assessment |
| CheckM completeness **>70%** and contamination **<10%** | 152 | Input to dRep and functional annotation |
| Representatives at **99% ANI** | 126 | Main nonredundant catalogue and mapping of all 33 samples |
| Representatives at **95% ANI** | 87 | Additional dereplication comparison and optional functional overview |
| Figure 3 study MAGs | 25 | ANI99 representatives among the archaeal genomes selected for the figure; shown with six reference genomes |

The 99% and 95% ANI analyses are **independent clustering runs on the same 152 inputs**. They are similarity thresholds, not percentile ranks or disjoint 95–99% and 99–100% bins. A MAG's source-group name describes its co-assembly of origin; it does not imply that the MAG occurs only in that group.

## Working directory and dependencies

Keep the repository separate from the existing study data. Run commands from the study's `Revision` directory and point `CODE` to this checkout:

```bash
export CODE=/path/to/MorrowPlotsMAGs
export MORROW_WORKDIR=/path/to/new_data_work/Revision
export PROJECT_ROOT="$(dirname "$MORROW_WORKDIR")"
export REVISION_ROOT="$MORROW_WORKDIR"
cd "$MORROW_WORKDIR"
export THREADS=8
export TMPDIR="$MORROW_WORKDIR/tmp"
export TMP="$TMPDIR" TEMP="$TMPDIR"
mkdir -p "$TMPDIR"
```

Use a compute allocation appropriate to each tool and database. Shell scripts must be run with `bash`, not sourced into the interactive login shell.

The scripts retain the study's input/output filenames and MAG identifiers. Dated input-directory names can be changed centrally in [`config/path_aliases.json`](config/path_aliases.json). After a new run, update the corresponding directory-name value before starting scripts that consume it. Values are **directory names**, not full paths. An alternative file can be selected with `MORROW_PATH_ALIASES=/absolute/path/to/aliases.json`. Command-line input options take precedence where available. Existing completed output folders are generally protected against overwriting.

Conda specifications are provided in [`environments/`](environments/). They pin versions recorded in the supplied setup scripts where available; they are **not exact environment lock files**. For example:

```bash
conda env create -p "$MORROW_WORKDIR/envs/morrow_functional" -f "$CODE/environments/functional.yml"
conda env create -p "$MORROW_WORKDIR/envs/morrow_eggnog" -f "$CODE/environments/eggnog.yml"
conda env create -p "$MORROW_WORKDIR/envs/morrow_drep" -f "$CODE/environments/drep.yml"
conda env create -p "$MORROW_WORKDIR/envs/morrow_mapping" -f "$CODE/environments/mapping.yml"
conda env create -p "$MORROW_WORKDIR/envs/morrow_rna" -f "$CODE/environments/rna.yml"
conda env create -p "$MORROW_WORKDIR/envs/morrow_placement" -f "$CODE/environments/placement.yml"
```

Reuse existing environments when installed. MetaBAT2, MaxBin2, CONCOCT, DAS Tool, MEGAHIT, read-QC tools and GTDB-Tk require their respective environments. CheckM needs its reference data; GTDB-Tk uses **GTDB release 226** for the reported analysis. Set `CHECKM_ENV`, `MAXBIN_ENV`, `DASTOOL_ENV` or `MAPPING_ENV` if their installed prefixes differ from the script defaults. `GTDBTK_DATA_PATH` must point to the GTDB database. Activate the functional environment for Python scripts importing Biopython, NumPy or Matplotlib.

## Workflow

### 1. Read processing, co-assembly and corrected binning

The original read-QC, co-assembly and CONCOCT commands remain in `Trimming_QC_scripts/` and `CoAssembly_Binning_Scripts/`. The revised binning steps below replace the original MaxBin2 abundance preparation and downstream bin refinement.

- `07_prepare_maxbin2_fixed_inputs.py`: creates per-sample MaxBin2 abundance inputs from the MetaBAT depth table, matching contig IDs and parsing **tab-separated depth columns**. Contig-header descriptions are not interpreted as abundance fields.
- `08_run_maxbin2_fixed.sh GROUP`: runs MaxBin2 with a 2,000-bp minimum contig length and probability threshold 0.8.
- `13_run_metabat2.sh GROUP DEPTH_TSV [NEW_OUTPUT_DIRECTORY]`: runs MetaBAT2 into a fresh directory, avoiding mixtures of old and new bins.
- `12_prepare_dastool_fixed_inputs.py GROUP`: builds the three scaffold-to-bin maps and rejects duplicate or missing contig assignments.
- `15_run_dastool_fixed.sh GROUP [OUTPUT_DIRECTORY]`: runs DAS Tool using the three maps, BLASTP, and score threshold 0.6.

For each group, prepare MaxBin2 inputs before running it. Prepare the DAS Tool maps after all three binners have finished. The historical paths of the final refined bins are recorded in [`config/refined_bin_sources.tsv`](config/refined_bin_sources.tsv); update them when using new refinement outputs.

`bbmap_coverage.sh` contains the original BBMap coverage command as a separate optional step. BBMap is a read-mapping/coverage tool, **not** the CheckM completeness/contamination assessment. The revised catalogue abundance analysis below uses Bowtie2 and SAMtools.

### 2. CheckM, strict quality filtering and dRep

```bash
# Choose a new directory for a fresh CheckM run.
CHECKM_RUN="$MORROW_WORKDIR/results/checkm_fixed252_new"
python "$CODE/scripts/21_prepare_checkm_inputs.py" \
  --sources "$CODE/config/refined_bin_sources.tsv" --out "$CHECKM_RUN"
bash "$CODE/scripts/22_checkm_fixed252.sh" "$CHECKM_RUN"
python "$CODE/scripts/23_prepare_drep_fixed252.py" --checkm-run "$CHECKM_RUN"

DREP_INPUT="$MORROW_WORKDIR/inputs/drep_$(basename "$CHECKM_RUN")_cgt70_conlt10"
python "$CODE/scripts/24_run_drep_fixed252.py" 99 --input-dir "$DREP_INPUT"
python "$CODE/scripts/24_run_drep_fixed252.py" 95 --input-dir "$DREP_INPUT"
python "$CODE/scripts/25_export_drep_fixed252.py" --input-dir "$DREP_INPUT"
```

When several dRep runs exist, pass the chosen `--ani99-summary` and `--ani95-summary` files to script 25. The runs use fastANI, primary ANI 0.90, minimum alignment coverage 0.30, average-linkage clustering and the supplied CheckM genome information. Strict quality filtering occurs **before** dRep.

Outputs under `deliverables/fixed252_cgt70_conlt10/ani99/` and `ani95/` include:

- `representatives.tsv` and representative FASTAs;
- `cluster_membership.tsv` and `cluster_summary.tsv`;
- `representative_selection_scores.tsv`;
- `original_mag_to_ani99_representative.tsv` or the ANI95 equivalent, including excluded bins.

`threshold_comparison.tsv` summarizes both thresholds. Scripts 41 and 48 generate catalogue/quality and cluster-summary figures.

### 3. Map the 33 individual samples to the ANI99 catalogue

```bash
python "$CODE/scripts/26_audit_mapping_inputs.py"
python "$CODE/scripts/27_build_mapping_reference.py" --expected 126
bash "$CODE/scripts/28_setup_mapping_index.sh"
bash "$CODE/scripts/29_map_sample_to_catalogue.sh" MS1
bash "$CODE/scripts/30_map_remaining_samples.sh"
```

The sample manifest is `inputs/fixed252_c50/sample_read_pairs.tsv`. Its directory name is retained for compatibility: it describes the same 33 read pairs/libraries and **does not select the old ≥50% catalogue**. All revised reference, mapping and abundance outputs are under `results/fixed252_cgt70_conlt10/`.

Mapping is competitive against the combined 126-MAG reference, using Bowtie2 `--very-sensitive --end-to-end --seed 17`. Retained alignments have MAPQ ≥10; SAMtools flag filter `0xF04` excludes unmapped, secondary, QC-failed, duplicate and supplementary alignments. SAMtools coverage provides the per-contig measurements.

Aggregate using the contig and base totals of the newly built reference:

```bash
read -r EXPECTED_CONTIGS EXPECTED_BP < <(python - <<'PY'
import csv, os
from pathlib import Path
p = Path(os.environ['MORROW_WORKDIR']) / 'results/fixed252_cgt70_conlt10/mapping_reference_ani99/representative_genomes.tsv'
with p.open() as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
print(sum(int(r['contig_count']) for r in rows), sum(int(r['fasta_bp']) for r in rows))
PY
)
python "$CODE/scripts/31_aggregate_mag_abundance_ani99.py" \
  --expected-mags 126 --expected-contigs "$EXPECTED_CONTIGS" --expected-bp "$EXPECTED_BP"
python "$CODE/scripts/export_mag_sample_coverage.py"
```

The long-form table contains **126 × 33 = 4,158 MAG–sample records**. Depth and breadth are length-weighted over the assembled MAG sequence. RPKM is `mapped read alignments × 10^9 / (MAG length in bp × input read mates)`. It is not a percentage. Relative depth within the catalogue uses a different denominator: the sum of MAG mean depths in that sample. See [measurement definitions](docs/measurements.md).

### 4. Taxonomy, RNA genes and manuscript tables/figures

| Scripts | Output/purpose |
|---|---|
| `43_run_gtdbtk_all252.sh` | GTDB-Tk classification and placement of all 252 bins |
| `44_build_itol_all252.py`–`47_make_itol_annotations.py` | Tree export, domain-tree joining, display labels and annotation datasets |
| `51_itol_phylum_label_colors.py`–`53_fix_itol_domain_colors.py` | Figure 2 iTOL label/range and quality/domain styling |
| `49_build_mag_catalogue_tables.py` | All-bin and ANI99 catalogue metadata tables |
| `50_rna_and_catalogue_tables.py` | Domain-aware barrnap and tRNAscan-SE analysis, then catalogue tables with RNA results |
| `42a_table1.py` | Table 1 from read, assembly and bin metadata |
| `42b_figure2b.py --gtdb-run PATH` | Figure 2B from the selected GTDB-Tk run |
| `42c_figure2c.py` | Figure 2C |

Run 49 before 50. Script 50 can be launched with `bash "$CODE/scripts/50_run_rna_and_tables.sh"` in the configured RNA environment. Table 1 requires the original assembly FASTAs and QUAST reports, including the SG group aliases handled in the script. Joined bacterial/archaeal trees are display composites; their joining node is not an inferred cross-domain evolutionary relationship.

### 5. General functional annotation

The annotation input is **all 152 quality-eligible MAGs**, with summaries available for either dereplicated representative set.

```bash
bash "$CODE/scripts/55_download_eggnog_database.sh"
# For exact reproduction, reuse the archived KOfam snapshot from the study.
# This command downloads the currently available snapshot into a new directory:
bash "$CODE/scripts/56_download_kofam_database.sh" "$MORROW_WORKDIR/databases/kofam_new"

conda run --no-capture-output -p "$MORROW_WORKDIR/envs/morrow_functional" \
  python "$CODE/scripts/57_predict_genes.py"
# Update path_aliases.json to select the new gene-prediction and KOfam directories.
bash "$CODE/scripts/58_run_eggnog.sh"
bash "$CODE/scripts/59_run_kofamscan.sh"
# Select the new KOfam result directory in path_aliases.json before summarizing.
python "$CODE/scripts/60_summarize_kofam.py"
```

Prodigal uses single-genome mode and each MAG's CheckM-reported translation table. Gene IDs remain linked to their source MAG and contig. Protein FASTA, nucleotide CDS, GFF and `gene_to_mag.tsv` are retained. The reported run predicted 588,414 genes.

The eggNOG-mapper analysis uses database 5.0.2. KOfam accepted assignments are kept separate from reported hits below the KO-specific threshold; unthresholded hits are not promoted to accepted calls. The study KOfam snapshot includes `K28504` for AmoA. A new database download is not guaranteed to reproduce the October 2026 database contents.

`69_functional_overview_ani99.py` creates the primary ANI99 functional overview; `69_functional_overview.py` retains the ANI95 comparison.

### 6. AOA validation and Figure 3

Scripts 61–68 prepare candidate evidence, attach GTDB taxonomy, search reference proteins, and infer the **AmoA protein tree**. KOfam screening and the reference-supported candidate evidence remain separate. Detection supports a gene prediction, not an experimental demonstration of activity. No comammox conclusion is implied by the screening outputs.

The Figure 3 genome tree and its annotations use these scripts:

| Stage | Scripts |
|---|---|
| Select archaeal genomes and build gene-evidence datasets | `prepare_aoa_heatmap_tree.py`, `extract_aoa_heatmap_evidence.py`, `check_aoa_BC_references.py`, `export_aoa_itol.py` |
| Assess the six reference genomes consistently | `download_aoa_reference_genomes.py`, `predict_aoa_reference_genes.py`, `search_aoa_reference_panel.py`, `export_aoa_reference_heatmap.py` |
| Infer the ar53 marker tree with support | `prepare_marker_alignment.py`, `run_marker_bootstrap.sh` |
| Retain ANI99 representatives and matching annotation rows | `prune_figure3.py` |
| Prepare amoA lineage evidence and strip | `prepare_aoa_lineage_references.py`, `align_aoa_lineage_queries.py`, `place_aoa_lineage_queries.py`, `export_aoa_lineage_strip.py`, `make_figure3_lineage_strip.py` |
| Group-mean RPKM heatmap | `make_figure3_group_rpkm.py` |

The **ar53 genome tree is distinct from the AmoA gene tree**. The marker-tree script selects the 36 study genomes and six references from the existing GTDB ar53 alignment, removes columns uninformative across the selection, and runs IQ-TREE ModelFinder with 1,000 ultrafast bootstrap replicates. The supplied [`config/figure3_taxa_and_quality.tsv`](config/figure3_taxa_and_quality.tsv) identifies those 42 starting tips. The published representative subset has 25 study MAGs plus six references. Pruning preserves retained pairwise branch distances and clears support on collapsed internal edges.

Example:

```bash
# Set AR53_MSA to the existing GTDB ar53 alignment containing the selected references.
bash "$CODE/scripts/run_marker_bootstrap.sh" "$AR53_MSA" \
  "$CODE/config/figure3_taxa_and_quality.tsv" "$MORROW_WORKDIR/results/figure3_marker_tree_new"
python "$CODE/scripts/prune_figure3.py" \
  --tree "$MORROW_WORKDIR/results/figure3_marker_tree_new/figure3_ar53.treefile" \
  --mapping "$MORROW_WORKDIR/deliverables/fixed252_cgt70_conlt10/ani99/original_mag_to_ani99_representative.tsv" \
  --out "$MORROW_WORKDIR/results/figure3_pruned_new"
# Add --dataset FILE for each tab-separated iTOL annotation to prune with the tree.
python "$CODE/scripts/make_figure3_group_rpkm.py" --coverage "$COVERAGE_TSV"
```

The RPKM heatmap uses the arithmetic mean across the individual samples in each of 12 groups, including zeros, displayed as `log10(1 + mean RPKM)`. Reference genomes were not included in the sample-mapping catalogue; their abundance cells remain unassessed, not zero. Gene-evidence annotations distinguish supported long/non-partial predictions, partial predictions, not detected and not assessed.

## Reproduction and validation

The revised scripts omit repetitive run-status, timing and host logging, installation checks and resource reports. Biological input checks and small manifests used by downstream scripts remain. External programs may produce their own logs, and file-identity tables remain where they connect pipeline stages.

The scripts are study-specific. Data, reference databases and the historical analysis outputs are not bundled here. Configure their locations before running; numerical results are not hardcoded substitutes for analyses. Known study counts are used to catch incorrect input sets.

```bash
python -m unittest discover -s "$CODE/tests" -v
python -m compileall -q "$CODE/scripts"
for script in "$CODE"/scripts/*.sh; do bash -n "$script"; done
```

The tests exercise strict QC boundaries, dRep/export/reference file compatibility using a mock dRep process, length-weighted coverage, duplicate rejection and group averaging with zeros. They do not replace rerunning the scientific tools on the HPC inputs. The cleaned RPKM and tree-pruning scripts were also checked against the supplied study coverage table and ar53 tree.

The existing `Trimming_QC_scripts/`, `CoAssembly_Binning_Scripts/`, `Tree_Script/` and `Figure_Scripts/` folders preserve the initial-submission code for reference. Use the revised scripts above for the new catalogue, mapping, functional analysis and figures; do not mix the initial and revised MAG sets.
