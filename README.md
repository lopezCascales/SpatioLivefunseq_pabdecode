###################################################################

<img width="564" height="461" alt="image" src="https://github.com/user-attachments/assets/665a0e37-50e2-4dee-983d-6d570c8f589b" />


####################################################################

**PIPseq Sequencing Analysis Single cell**

Analysis of sequencing data was performed using a custom pipeline to generate gene expression matrices starting from processed FASTQ sequences. 
The pipeline is composed of four steps: 
(1) barcode identification, 
(2) mapping to a combined reference genome, 
(3) cell calling and classification


The PIPseq platform uses a tiered barcode system, where every one of four tiers includes one of a 
specified list of possible barcodes. Barcode matching can therefore be done highly efficiently by 
matching each tier in isolation. The pipeline allows a Hamming distance of 1 per tier, i.e., 
the bases in the R1 FASTQ corresponding to each tier’s position can differ from a barcode 
by one base and still be matched to that barcode. The pipeline identifies the barcode 
combination and the binning index for each read. The barcode positions, BI position and 
the expected barcode list are set automatically with the --scrna-enable-pipseq-mode argument, 
so they do not need to be specified by the user.

Custom barcode positions, BI positions and expected barcode list can be set with the following arguments:

| Input | Command Line Argument| Default Value in PIPseq Mode |
| :--- | :---: | ---: |
| Barcode positions | --scrna-barcode-position | 0_7+11_16+20_25+31_38|
| BI position | --scrna-umi-position | 39_41 |
| Expected barcode list | --scrna-barcode-sequence-list | <PIPSEQ_BARCODE_SEQ_LIST_PATH>|

PABs barcodes  were identified from read 1 using the PIPseq four-tier barcode structure (positions 0–7, 11–16, 20-25 and 31-38),
with a 3-bp UMI at positions 39-41, using STARsolo's CB_UMI_Complex solo type. 
Barcode matching required an exact match to the four-tier whitelist (--soloCBmatchWLtype Exact); 
reads not matching any whitelist barcode in every tier were discarded from further analysis. 

Reads passing barcode matching were mapped to a combined human (GRCh38) and mouse (mm10) barnyard reference genome and its 
corresponding GENCODE annotation using STAR (v2.7.10a), with gene-level quantification performed internally by STARsolo 
(--soloFeatures Gene). This constitutes full genomic alignment rather than transcriptome pseudo-alignment.

Cell-containing barcodes (UMI-mRNA) were identified independently for each sample using STARsolo's CellRanger2.2-type simple cell filtering 
(--soloCellFilterType CellRanger2.2; parameters: 3,000, 0.99, 10). For each sample, the 99th percentile of UMI counts among the 
top 3,000 barcodes (nUMImax) was computed, and all barcodes exceeding nUMImax/10 (nUMImin) were called as cells: 
TA1 (nUMImax = 7,936; nUMImin = 794; 525 cells) and TA2 (nUMImax = 7,330; nUMImin = 733; 501 cells). 
This threshold-based approach differs from an ambient-profile-based statistical method used for this platform. 
Filtered barcode × gene sparse matrices were output directly by STARsolo and used as input for all downstream analysis.


**Genomic species classification and PAB dual-barcode analysis**

Genomic species identity was assigned to each called cell by comparing total UMI counts mapping to human- versus mouse-annotated genes 
in the barnyard reference. Cells were classified as human or mouse if >85% of transcripts mapped to a single species consistent with 
the single-species purity threshold used for barnyard experiments or as a genomic multiplet otherwise. This genomic classification 
served exclusively as an independent reference for calibrating and validating photoactivatable barcode (PAB)-based identity below, 
and was never itself used to assign final PAB identity.
Reads from the PAB library were matched to cell barcodes and their associated 3-bp UMI, and to one of two PAB sequences 
(PAB4, corresponding to HeLa; PAB5, corresponding to MYCAP). 

For each cell, raw read counts and UMI-deduplicated molecule counts were computed separately for PAB4 and PAB5 
by collapsing reads sharing an identical (cell barcode, UMI, PAB sequence) combination. Cells with total PAB depth (PAB4 + PAB5 combined) 
below the 5th percentile per sample (301 and 351 reads for TA1 and TA2, respectively) were excluded from PAB-based classification due 
to insufficient depth.
For the remaining cells, raw PAB4 and PAB5 read counts were independently log1p-transformed. No cross-tag normalization was applied, 
as such approaches introduced a mathematical constraint forcing near-complete anticorrelation between the two tags. Positivity thresholds for 
PAB4 and PAB5 were calibrated independently per sample by maximizing the Youden J statistic (sensitivity + specificity − 1) against genomic 
species identity as an external reference, yielding thresholds equivalent to 508-539 raw reads for PAB4 (sensitivity 70-77%, specificity 79-80%) 
and 119-128 raw reads for PAB5 (sensitivity 88-95%, specificity 88-92%).

Cells were classified as single-positive (HeLa or MYCAP), double-positive, or PAB-negative based on whether PAB4 and/or PAB5 exceeded their respective thresholds.
Double-positive cells were further stratified by genomic purity: cells with intermediate genomic composition (15–85% human) were retained as confirmed doublets; 
cells with a clear single-species genomic identity despite dual PAB positivity were reassigned to that species, reflecting ambient contamination of the 
lower-signal tag rather than a true multiplet. For PAB-negative cells, residual directional signal was assessed by comparing each tag's log1p value to its 
own species-specific background distribution (median ± median absolute deviation), avoiding bias from PAB4's higher overall library abundance; cells with a 
directional difference exceeding one median absolute deviation were recovered as low-confidence single-positive assignments.
PAB-based classification was validated against metrics not used in threshold calibration, including total cellular RNA content 
(nCount_RNA, two-sided Wilcoxon rank-sum test) and mouse-specific transcript contribution for suspected doublets. 

Directional consistency of low-confidence assignments with genomic identity was tested against chance (50%) using a two-sided binomial test. 
All analyses were performed in R using the Seurat package (v5) and base statistical functions.


**README_pabdecode**
# pabdecode

Tool for assigning cellular identity based on photoactivatable barcodes (PABs) in a two-species barnyard experiment (PIPseq).
pabdecode is an R package that assigns identity to photoactivatable barcodes (PABs) cell by cell in "barnyard" two-species scRNA-seq assays that use PIPseq chemistry 
(Fluent Biosciences; non-microfluidic emulsion-based particles; Clark et al., 2023, Nature Biotechnology). 
In the design of the validation experiment, two different cell lines from two different species (human HeLa and murine MYCAP) are combined in the same well, 
with genomic species of the cells (independent of the PABs) being considered ground truth and therefore preventing circular reasoning in the thresholding process. 
The procedure is composed of seven stages, namely, 
(1) assignment of genomic species; 
(2) extraction of barcodes, UMIs, and PABs from the FASTQ file; 
(3) counting of UMIs and deduplication with saturation analysis; 
(4) normalization; 
(5) thresholding per tag; 
(6) classification of identity with conservative handling of multiplets; and 
(7) directional rescuing of low-confidence cells.

## Genomic identity assignment (the “barnyard” method)
STARsolo gene expression matrix includes both human and mouse genes (mouse genes are preceded with “mm10-”). 
The following values ​​are computed for each cell: `nUMI_species1` and `nUMI_species2` (the number of UMIs assigned to genes of each species),
as well as `pct_species1 = nUMI_species1 / (nUMI_species1 + nUMI_species2)`. 
A cell is considered `species1_pure` if `pct_species1 > 0.85`, `species2_pure` if `pct_species1 < 0.15`, and `genomic_multiplet` 
if the percentage is within the middle range (the threshold of 85/15% purity is applied and is configurable). 
This assignment is independent of the PAB signal and used only as an external benchmark for calibration (see “Calibration”) 
without introducing a circular dependency of the PAB-positive threshold calibration on the PAB signal.

## Genomic identity assignment - 'barnyard' approach
The `extract_pab_reads_from_fastq()` procedure implements the original bash/awk pipeline that performs the extraction based on fixed position into R. 
It extracts 4 barcode sequences from R1 (positions 1–8, 12–6, 21–6, and 32–8, corresponding to split-pool barcoding strategy), 
as well as 3bp UMI (positions 40–42, following the `--soloUMIposition 0_39_0_41` option in STARsolo). 
Additionally, it extracts 12 bp PAB sequence from R2 (positions 45–56). All the positions are provided as 
parameters rather than being hard-coded. Byte-to-byte equality of the output files from the R and bash/awk 
implementations is confirmed via synthetic data generation by the same schema (no differences observed).

## Identity Assignment Using Genomics
The total number of reads and the number of unique, deduplicated UMIs are calculated for each tag and each cell. 
With 3 bp-long UMIs (64 distinct codes in total; PIPseq v3/v4 chemistry—not PIPseq V/IMI), 
the number of UMI counts reaches saturation at a relatively low number of reads per cell. 
Beyond this point, the number of reads and the number of UMIs begin to diverge: 
while the read count continues to increase, the number of UMIs plateaus at approximately 64. 
The `check_umi_saturation()` function calculates the proportion of cells that exceed a specified threshold 
(default is 80%) for UMI saturation; it then uses this information to automatically select either 
the read count or the UMI count as the basis for normalization for that tag (`normalization_source`).

## Normalization
Each PAB tag’s signal is normalized via log1p (log(x + 1)), but without the use of CLR/center-log-ratio. 
Given that each panel contains just 2 tags, CLR is degenerate, since the shared denominator in the two terms forces 
a negative correlation; the `check_no_forced_anticorrelation()` function checks that this normalization 
strategy avoids such an artificial negative correlation. Also, there is a filter for minimum depth (`filter_min_depth()`, 
by default at the 5th percentile) to filter out cells without sufficient PAB coverage before calibration/classification.

## Positivity threshold calibration
For the two tags which have a genomic anchor (pab1: species1, pab2: species2), the positivity threshold 
is set based on maximizing Youden’s J index (sensitivity + specificity – 1) to an independent genomic identity 
that serves as a ground truth (Youden, 1950, Cancer). 

## PAB identity assignment and multiplets treatment
Each cell is identified as either positive or negative for a particular tag according to a calibrated threshold value. 
The strategy regarding multiplets is conservative and similar to the default one implemented in Seurat’s HTODemux hashing 
(Stoeckius et al. 2018, Genome Biology, IF ~12.3): all cells that show a positive signal for two or more tags will be 
excluded from further analysis as `confirmed_doublet` without trying to resurrect them on the basis of their strength of signal. 
It is better to exclude an ambiguous genuine cell than to misclassify its identity/condition. The only situation where 
this strategy can be circumvented is the case where independent genomic information (species purity) can help to distinguish 
between two positive tags corresponding to different species.

## Classification of doublet into subcategories and plausibility validation
`check_double_positive_plausibility()` assesses if the detected doublet positivity is plausible based 
on the genomic purity of the cell; `subclassify_doublets()` re-classifies `confirmed_doublet` 
into a single-cell class only if: (1) there are exactly two co-positive markers that are genomically 
mapped to the different species, and (2) `pct_species1` definitively lies on one side 
(is not between 15% and 85%, the same purity cutoff that was used in the genomic classification step). 
Otherwise, it is considered as `confirmed_multiplet`.

## Directional Rescue of Cells With Low Confidence
Those cells that do not surpass the positivity threshold for any particular tag ("no_barcode_ambiguous") 
are examined through the "directional elevation score" that is calculated on the basis of median absolute deviation (MAD) 
and is robust against outliers contrary to standard deviation (Rousseeuw & Croux, 1993, 
*Journal of the American Statistical Association*; Leys et al., 2013, *Journal of Experimental Social Psychology*). 
The `compute_directional_elevation()` method computes distance between signal values in units of MAD and background 
signal of the corresponding tag. Further, in order to classify cells as "low-confidence" (`*_low_confidence`),
`refine_low_confidence()` examines whether the calculated value of elevation exceeds certain directionality threshold (default: 
1.0 MAD) and whether its direction corresponds to just one tag. The output of this pipeline includes two different classifications: 
before applying this procedure (`result$final_status_prerefine`) and after it (`result$final_status`).

## Generalization to 2–5 PAB barcodes simultaneously
The `*_multi()` functions (in `R/pab-multi.R`) generalize the whole pipeline described above to the case of 2–N tags (2–5 specifically), 
using an adaptive calibration approach for each of these tags individually, where either the Youden J statistic 
(against the genomic species) is used for tags with an "anchor" or unsupervised k-means clustering is applied for tags 
without an anchor (the "Calibration" subsection). The function `classify_pab_status_multi()` keeps the same conservative 
approach toward the multiplets: in this case, a "double positive" is changed to "negative" only in the case of exactly two 
anchors coming from opposite species—as long as there is enough evidence from the genomic purity measurements to make it 
clear—that is consistent with the previous approach used for the 2-tag case. Status: implemented and passed `devtools::check()`, 
but not yet tested on actual or simulated multi-tag data sets (end-to-end). It needs some "smoke testing" first.

## Instalation

```r
# Requiere R >= 4.1.0, y devtools o remotes
install.packages("devtools")
devtools::document()   # regenera NAMESPACE/man desde los comentarios roxygen
devtools::install()
```
If you're working directly from the source code without installing the package:

```r
devtools::load_all("path/to/pabdecode")


devtools::document("pabdecode")
devtools::check("pabdecode")
devtools::test("pabdecode")
devtools::install("pabdecode")

```


## pabdecode 
is an R package (by María Teresa López Cascales) with 70 exported functions. It is documented with roxygen2 and checked with devtools::check(). 
It depends on dplyr, tidyr, tibble, ggplot2, SeuratObject, Matrix and rlang and suggests Seurat, patchwork, knitr, rmarkdown and testthat. 
No species names, cell lines or tag sequences are hard-coded in. 
All the biological parameters (species prefixes, purity thresholds, labels, PAB sequences, barcode/UMI positions etc) are passed in as arguments. 
The new_pabdecode_project() function also creates a parameterised template so the pipeline can be used again for other 'barnyard' experiments. 
Validation: the classification of two tags was compared against the legacy pipeline (PAB_dual_barcode_analysis*.R) using real TA1/TA2 data. 
The results were an exact match in the HeLa, MYCAP, insufficient_depth and confirmed_doublet categories. 
The only divergence is in the reclassification of the 'no_barcode' category into 'low_confidence' or 'ambiguous' 
(this is due to the directional rescue step which was not present in the legacy script).

**Importante:** diseñado para química PIPseq v3/v4 (UMI corto convencional).
No es apropiado para química PIPseq V (Intrinsic Molecular Identifiers) sin
adaptación.

# Why This Package Exists

This package formalizes the pipeline documented in the `vignette("pabdecode")` vignette. 
It was developed through several iterations that led to the rejection of seemingly reasonable methods—such as CLR with 2 tags, 
normalization by shared fraction, and normalization by `nCount_RNA`—because they introduced empirically verified biases. 
The documentation for each function explains the reasoning behind the methodological decision, rather than simply describing what the function does.

**Important:** Designed for PIPseq v3/v4 chemistry (conventional short UMIs).
It is not suitable for PIPseq V chemistry (Intrinsic Molecular Identifiers) without
adaptation.

## Typical workflow
This package formalizes the pipeline documented in the `vignette(“pabdecode”)` vignette,
developed after several iterations that ruled out seemingly
reasonable methods (CLR with 2 tags, shared-fraction normalization,
normalization by `nCount_RNA`) because they introduced empirically verified
biases. Each function’s documentation includes the reasoning
behind the methodological decision, not just what it does.

**Important:** Designed for PIPseq v3/v4 chemistry (conventional short UMI).
It is not suitable for PIPseq V chemistry (Intrinsic Molecular Identifiers) without
adaptation.

## Typical Workflow

```r
library(pabdecode)
library(Seurat)

# 1. Cargar matrices y construir objeto Seurat
# 1. Load matrices and create a Seurat object
mat <- read_starsolo_matrix("path/Solo.out/Gene/filtered/")
seu <- CreateSeuratObject(mat, min.cells = 3, min.features = 100)

# 2. Asignar especie genómica (referencia no circular)
# 2. Assign genomic species (non-circular reference)

seu <- assign_genomic_species(seu)
seu <- add_mitochondrial_pct(seu)

# 3. Correr el pipeline completo de clasificación PAB
# 3. Run the entire PAB classification pipeline

result <- run_pab_pipeline(
  seu, pab_file = "path/CB_UMI_PAB.tsv.gz",
  pab1_tag = "TGGTGAACCTGG", pab2_tag = "GATCGTAATACC",
  pab1_positive_species = "species1", pab2_positive_species = "species2",
  pab1_label = "HeLa", pab2_label = "MYCAP"
)

seu$final_identity <- result$final_status
table(seu$final_identity)
```

For detailed control over each stage (instead of the `run_pab_pipeline()` wrapper),
use the individual functions—see `vignette(“pabdecode”)`.

## Structure

| File | Content |
|---|---|
| `R/data-loading.R` | STARsolo loading, genomic species assignment |
| `R/pab-counting.R` | Raw counting, UMI-based deduplication, saturation diagnosis |
| `R/pab-normalization.R` | log1p normalization, depth filtering |
| `R/pab-calibration.R` | Threshold calibration using Youden’s J |
| `R/pab-classification.R` | Classification, subclassification of duplicates, reclassification of low-confidence results |
| `R/pipeline.R` | High-level wrapper `run_pab_pipeline()` |
| `R/utils-plotting.R` | Saving figures as PDF/SVG/TIFF |


## Development Status

This package was written and documented in an environment with R installed. 
The syntax was verified manually
(parentheses balanced, logic of each function checked line by line),
but **it is recommended to run `devtools::check()` before using it in
production or publishing it**, and to report any syntax errors or
unexpected behavior.

## Implementation 
pabdecode is an R package authored by María Teresa López Cascales with 70 exported functions. 
The documentation for the package uses roxygen2 and it passes devtools::check() validation. 
It has dependencies on dplyr, tidyr, tibble, ggplot2, SeuratObject, Matrix, and rlang, and suggestions on 
Seurat, patchwork, knitr, rmarkdown, and testthat. No specific species names, cell lines, or tag sequences are hard-coded. 
All the biological parameters like the prefix of the species, the purity threshold, the label, the PAB sequence, 
and the barcode/UMI location are passed as parameters. In addition, new_pabdecode_project() produces a parameterized template, 
which allows the pipeline to be applied to other "barnyard" experiments. Validation: the classification of two tags is compared 
with the legacy pipeline (PAB_dual_barcode_analysis*.R) on real data for the samples TA1/TA2. The comparison showed an exact 
match between categories HeLa, MYCAP, insufficient_depth, and confirmed_doublet. The expected mismatch is limited to the 
reclassification of the no_barcode category to low_confidence or ambiguous due to the directional rescue step missing in the legacy script.

