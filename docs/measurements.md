# MAG abundance and coverage definitions

Measurements describe reads mapped to a fixed assembled MAG reference, separately for each sample. MAG length is constant across its 33 sample rows.

| Output | Calculation | Interpretation |
|---|---|---|
| Mean depth, × | Sum of contig mean depth × contig length, divided by total MAG length | Average depth across the assembled MAG, including uncovered sequence |
| Breadth, % | 100 × covered reference bases / total MAG length | Fraction of the assembled MAG with at least one retained aligned base |
| RPKM per million input read mates | Mapped read alignments × 10⁹ / (MAG length in bp × input read mates) | Length- and library-size-normalized alignment abundance; not a percentage |
| Relative depth within catalogue, % | 100 × MAG mean depth / sum of mean depths across the catalogue | Relative signal within the selected catalogue; not total-community abundance |
| Figure 3 group mean | Arithmetic mean of sample RPKM values within the group, including zeros | One value per MAG per group; displayed as log10(1 + mean) |

Input read mates equal twice the number of paired reads reported by Bowtie2. Counts refer to retained alignment records, not independently counted paired-end fragments. Mapping quality and flag filters are defined in script 29. Coverage is derived from SAMtools' contig-level measurements; precision is limited by those reported values.

The denominator is the assembled MAG length, not a completeness-corrected estimate of a full genome. Not-detected genes or low breadth in an incomplete MAG do not by themselves demonstrate biological absence. A source-group label identifies where the MAG was assembled, not the only group in which related sequence may recruit reads.
