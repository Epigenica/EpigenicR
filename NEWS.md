# EpigenicR 1.1.1

Maintenance release; no changes to function behaviour or signatures.

* `R CMD check` now passes without errors (was 1 error, 6 warnings).
* Example EPK object moved from `data/` to `inst/extdata/`; load it with
  `readRDS(system.file("extdata", "project.epk.rds", package = "EpigenicR"))`.
* Documented `create_epk(label_by)` and `interactive_heatmap_chromhmm(show_pooled)`;
  fixed broken and mis-attached examples; removed template `hello.Rd`.
* `DESCRIPTION`: declare `IRanges`, `GenomeInfoDb`, `rtracklayer`, `methods`
  (Imports) and `circlize` (Suggests), which were already used.
* Non-ASCII characters in code replaced with Unicode escapes (output unchanged).
* Maintainer email updated.

# EpigenicR 1.1.0

## New functions

* `build_genomic_feature_sets()`: build genomic feature sets (e.g. promoters, UTRs, gene bodies) from a GTF, with `gene_id`/`gene_name` per region (Zoe Dellosso).
* `plot_features_stacked_bar()`: stacked bar plot of signal across genomic features (Zoe Dellosso).
* `plot_features_barplot()` and `plot_fragment_distribution()`: feature and library-complexity QC plots.
* `remove_samples_from_epk()`: drop samples from every slot of an EPK object.
* `resolve_bw_profile_files()`: shared BigWig filter (marker + INPUT, replicate type, scaling) used by `run_chromhmm_histone()` / `run_chromhmm_methylation()`, also usable before `run_bw_profile()`.
* `known_markers()`, `add_known_marker()`, `remove_known_marker()`, `reset_known_markers()`: user-editable list of known marker names, kept across reinstalls.

## Changes

* `plot_enrichment_interactive()` gains a `second_marker` overlay.
* `create_epk()` uses the known-markers list and now warns when a marker can only be guessed from its position in the filename.
* `dispatch_jobs()` is documented as a general worker pool; log messages use the `[dispatch]` prefix instead of `[chromHMM]`.
* `R/chromhmm_helpers.R` split into `bw_profile.R`, `chromhmm_helpers.R` and `dispatch_jobs.R`. No function signatures changed.

## Authors

* Zoe Dellosso, Alexander Renlund and Violeta de Anca Prado added as package authors.

# EpigenicR 0.1.0

## Initial Release (2026-03-06)

This is the first official release of EpigenicR, a comprehensive R package for epigenomic data analysis and visualization developed for the EpiFinder platform.

### Core Features

* **Metadata Management**: Extract and organize sample information from BigWig filenames with `create_metadata_df()`
* **Quality Control**: Visualize QC statistics across markers, conditions, and replicates with `plot_qc_stats()`
* **Annotation Retrieval**: Download and process GTF/BED files for genomic features with `ensure_gtf_and_beds()`
* **ChromHMM Integration**: Retrieve chromatin state annotations from Epigenome Roadmap with `download_chromhmm_annotations()`
* **EPK Objects**: Create EPK (EpiPeaK) objects containing MultiAssayExperiment data structures
* **Correlation Analysis**: Compute sample-sample correlations across markers with `compute_sample_cor()` and `compute_all_cor()`

### Example Datasets

Complete toy dataset included for testing and examples:

* **6 BigWig files**: Real chromatin (H3K4me3, H3K27ac, INPUT) and methylation (5mC) profiles from two samples (SAMPLE-0008, SAMPLE-0054)
* **toy_metadata**: Pre-extracted metadata from filenames (6 files)
* **toy_stats_summary**: QC statistics with read counts, duplication rates, and library sizes (8 samples)
* **toy_genes**: Example gene coordinates on chr22 for testing (5 genes); to show the genomic ranges format only  
* **enrichment_results**: Chromatin state enrichment data for 3 markers (H3K4me3, H3K27ac, 5mC)
* **profile_results**: Signal enrichment profiles around TSS and CpG islands
* **project.epk.rds**: Example EPK object demonstrating the final data structure

All toy data loadable with standard `data()` function.

### Documentation

* Comprehensive README with quick start guide and workflow examples
* Complete function documentation with examples
* Vignette: "Getting Started with EpigenicR"
* Example scripts in `inst/scripts/` for:
  - Creating EPK objects
  - Generating enrichment plots
  - Running wigglescout workflows

### Data Generation Scripts

Scripts for reproducible toy data creation in `data-raw/`:

* `create_toy_data.R`: Generate toy metadata, stats, and gene objects
* `create_toy_enrichment_data.R`: Generate enrichment and profile results

### Dependencies

* Core dependencies: dplyr, tidyr, ggplot2, wigglescout
* Genomic data structures: GenomicRanges, SummarizedExperiment, MultiAssayExperiment
* Requires R >= 4.1.0
* Special note: Requires future v1.34.0 for wigglescout compatibility

### Installation

```r
# Install future version 1.34.0
packageurl <- "http://cran.r-project.org/src/contrib/Archive/future/future_1.34.0.tar.gz"
install.packages(packageurl, repos=NULL, type="source")

# Install wigglescout from GitHub
remotes::install_github('cnluzon/wigglescout', build_vignettes = TRUE, force = TRUE)

# Install EpigenicR
remotes::install_github("epigenica/EpigenicR")
```

### Notes

* This package is maintained in Epigenica's private GitHub space for internal use
* Designed for data generated by the EpiFinder platform
* Genome build: hg38
