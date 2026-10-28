#' Compute ChromHMM state distribution for a histone modification marker
#'
#' Filters BigWig metadata for a histone marker (plus INPUT controls), computes
#' per-chromatin-state mean RPGC via
#' \code{wigglescout::plot_bw_loci_summary_heatmap}, and saves the summary
#' table as a CSV. Profile generation is intentionally excluded — call
#' \code{\link{run_bw_profile}} separately if a profile is also needed.
#'
#' @param bw_df Data frame of BigWig metadata with columns \code{marker},
#'   \code{sample_id}, \code{replicate}, \code{batch}, and \code{bw_file}.
#' @param bigwig_dir Character; directory containing the BigWig files listed
#'   in \code{bw_df$bw_file}.
#' @param mk Character; marker name to process (e.g. \code{"H3K4me3"},
#'   \code{"H3K27ac"}).
#' @param output_dir Character; directory for output files (created if absent).
#' @param chromHmm_path Character; path to the ChromHMM annotation directory.
#' @param chromHMM_annotation Character; ChromHMM annotation filename within
#'   \code{chromHmm_path} (e.g.
#'   \code{"E107_15_coreMarks_hg38lift_mnemonics.bed"}).
#' @param product Character; \code{"cNUC"} selects unscaled BigWigs; all other
#'   values select scaled BigWigs. INPUT controls are always included.
#' @param replicate_type Character; \code{"replicate"} (default, non-pooled)
#'   or \code{"pooled"}.
#'
#' @return Invisibly returns \code{NULL}. Writes to \code{output_dir}:
#'   \itemize{
#'     \item CSV: \code{<mk>_chromatin_state_dist.csv} with columns
#'       \code{Chromatin_State}, \code{sample_id_rep}, \code{mean_rpgc_val},
#'       \code{mean_rpgc_text}
#'     \item Sentinel: \code{.done} on successful completion
#'   }
#'
#' @details
#' Chromatin state enrichment is genome-wide against the ChromHMM reference
#' BED — no user-supplied loci are involved.
#'
#' \strong{Output directory convention:} use
#' \code{output/chromhmm/<chromhmm_ref>/<marker>} where \code{chromhmm_ref}
#' is the ChromHMM annotation filename without \code{.bed}
#' (e.g. \code{gsub(".bed$", "", chromHMM_annotation)}). This ensures
#' \code{add_results_to_epk()} keys results by ChromHMM reference rather than
#' by loci name, allowing multiple references to coexist in one EPK.
#'
#' Designed for parallel execution via \code{\link{dispatch_jobs}}.
#' The \code{.done} sentinel allows downstream cache-checking to skip completed
#' markers on re-runs.
#'
#' For methylation markers (5mC / CXXC), use
#' \code{\link{run_chromhmm_methylation}} instead, which includes CXXC in the
#' file selection.
#'
#' @seealso \code{\link{run_bw_profile}}, \code{\link{run_chromhmm_methylation}},
#'   \code{\link{dispatch_jobs}}
#'
#' @examples
#' \dontrun{
#' chromhmm_ref <- gsub(".bed$", "", "E107_15_coreMarks_hg38lift_mnemonics.bed")
#' run_chromhmm_histone(
#'   bw_df               = bw_df,
#'   bigwig_dir          = "/path/to/bigwigs",
#'   mk                  = "H3K4me3",
#'   output_dir          = file.path("output/chromhmm", chromhmm_ref, "H3K4me3"),
#'   chromHmm_path       = "data/chromHmm_annotations",
#'   chromHMM_annotation = "E107_15_coreMarks_hg38lift_mnemonics.bed",
#'   product             = "chromatin"
#' )
#' }
#'
#' @export
run_chromhmm_histone <- function(bw_df, bigwig_dir, mk, output_dir,
                                 chromHmm_path, chromHMM_annotation,
                                 product,
                                 replicate_type = c("replicate", "pooled")) {
  replicate_type <- match.arg(replicate_type)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  files <- resolve_bw_profile_files(
    bw_df          = bw_df,
    bigwig_dir     = bigwig_dir,
    mk             = mk,
    product        = product,
    replicate_type = replicate_type
  )
  allfiles      <- files$allfiles
  allfiles_name <- files$allfiles_name

  if (length(allfiles) == 0) {
    message(sprintf("[chromHMM:%s] no BigWig files found in bw_df - skipping.", mk))
    file.create(file.path(output_dir, ".done"))
    return(invisible(NULL))
  }

  p_heatmap <- wigglescout::plot_bw_loci_summary_heatmap(
    allfiles,
    file.path(chromHmm_path, chromHMM_annotation),
    labels     = allfiles_name,
    remove_top = 0.01
  )

  tmp_df <- p_heatmap@data
  colnames(tmp_df) <- c("Chromatin_State", "sample_id_rep", "mean_rpgc_val", "mean_rpgc_text")

  write.table(
    tmp_df,
    file.path(output_dir, paste0(mk, "_chromatin_state_dist.csv")),
    sep       = ",",
    quote     = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )

  file.create(file.path(output_dir, ".done"))
  invisible(NULL)
}


#' Compute ChromHMM state distribution for methylation markers
#'
#' Filters BigWig metadata for methylation markers — including the paired CXXC
#' control — computes per-chromatin-state mean RPGC via
#' \code{wigglescout::plot_bw_loci_summary_heatmap}, and saves the summary
#' table as a CSV. Profile generation is intentionally excluded — call
#' \code{\link{run_bw_profile}} separately if a profile is also needed.
#'
#' Only call this function when the project contains methylation markers (5mC).
#' For projects with histone marks only, use \code{\link{run_chromhmm_histone}}.
#'
#' @param bw_df Data frame of BigWig metadata with columns \code{marker},
#'   \code{sample_id}, \code{replicate}, \code{batch}, and \code{bw_file}.
#' @param bigwig_dir Character; directory containing the BigWig files listed
#'   in \code{bw_df$bw_file}.
#' @param mk Character; primary methylation marker (typically \code{"5mC"}).
#'   CXXC files are included automatically.
#' @param output_dir Character; directory for output files (created if absent).
#' @param chromHmm_path Character; path to the ChromHMM annotation directory.
#' @param chromHMM_annotation Character; ChromHMM annotation filename within
#'   \code{chromHmm_path}.
#' @param product Character; \code{"cNUC"} selects unscaled BigWigs; all other
#'   values select scaled BigWigs. INPUT controls are always included.
#' @param replicate_type Character; \code{"replicate"} (default, non-pooled)
#'   or \code{"pooled"}.
#'
#' @return Invisibly returns \code{NULL}. Writes to \code{output_dir}:
#'   \itemize{
#'     \item CSV: \code{<mk>_chromatin_state_dist.csv} with columns
#'       \code{Chromatin_State}, \code{sample_id_rep}, \code{mean_rpgc_val},
#'       \code{mean_rpgc_text}
#'     \item Sentinel: \code{.done} on successful completion
#'   }
#'
#' @details
#' CXXC files are pulled from \code{bw_df} alongside \code{mk} so that the
#' ChromHMM enrichment reflects both 5mC and its unmodified counterpart in the
#' same run. Chromatin state enrichment is genome-wide against the ChromHMM
#' reference BED — no user-supplied loci are involved.
#'
#' \strong{Output directory convention:} use
#' \code{output/chromhmm/<chromhmm_ref>/<marker>} — see
#' \code{\link{run_chromhmm_histone}} for details.
#'
#' Designed for parallel execution via \code{\link{dispatch_jobs}}.
#'
#' @seealso \code{\link{run_bw_profile}}, \code{\link{run_chromhmm_histone}},
#'   \code{\link{dispatch_jobs}}
#'
#' @examples
#' \dontrun{
#' # Only call when 5mC is present in the project
#' chromhmm_ref <- gsub(".bed$", "", "E107_15_coreMarks_hg38lift_mnemonics.bed")
#' run_chromhmm_methylation(
#'   bw_df               = bw_df,
#'   bigwig_dir          = "/path/to/bigwigs",
#'   mk                  = "5mC",
#'   output_dir          = file.path("output/chromhmm", chromhmm_ref, "5mC"),
#'   chromHmm_path       = "data/chromHmm_annotations",
#'   chromHMM_annotation = "E107_15_coreMarks_hg38lift_mnemonics.bed",
#'   product             = "chromatin"
#' )
#' }
#'
#' @export
run_chromhmm_methylation <- function(bw_df, bigwig_dir, mk, output_dir,
                                     chromHmm_path, chromHMM_annotation,
                                     product,
                                     replicate_type = c("replicate", "pooled")) {
  replicate_type <- match.arg(replicate_type)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  files <- resolve_bw_profile_files(
    bw_df          = bw_df,
    bigwig_dir     = bigwig_dir,
    mk             = mk,
    product        = product,
    replicate_type = replicate_type,
    extra_markers  = "CXXC"
  )
  allfiles      <- files$allfiles
  allfiles_name <- files$allfiles_name

  if (length(allfiles) == 0) {
    message(sprintf("[chromHMM:%s] no BigWig files found in bw_df - skipping.", mk))
    file.create(file.path(output_dir, ".done"))
    return(invisible(NULL))
  }

  p_heatmap <- wigglescout::plot_bw_loci_summary_heatmap(
    allfiles,
    file.path(chromHmm_path, chromHMM_annotation),
    labels     = allfiles_name,
    remove_top = 0.01
  )

  tmp_df <- p_heatmap@data
  colnames(tmp_df) <- c("Chromatin_State", "sample_id_rep", "mean_rpgc_val", "mean_rpgc_text")

  write.table(
    tmp_df,
    file.path(output_dir, paste0(mk, "_chromatin_state_dist.csv")),
    sep       = ",",
    quote     = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )

  file.create(file.path(output_dir, ".done"))
  invisible(NULL)
}
