#' Plot BigWig enrichment profile at genomic loci
#'
#' Runs \code{wigglescout::plot_bw_profile} for a set of pre-resolved BigWig
#' files, saves the resulting plot and underlying data to \code{output_dir},
#' and returns \code{invisible(NULL)}.
#'
#' This function is intentionally agnostic to marker type — the caller chooses
#' \code{mode} and \code{loci_label} appropriate for their context (e.g.
#' \code{mode = "start"} for histone TSS profiles, \code{mode = "center"} for
#' methylation at CpG islands).
#'
#' @param allfiles Character vector of BigWig file paths.
#' @param allfiles_name Character vector of sample labels corresponding to
#'   \code{allfiles}.
#' @param loci A \code{GRanges} object specifying the genomic features.
#' @param mk Character; marker name used in output filenames and the x-axis
#'   label (e.g. \code{"H3K4me3"}, \code{"5mC"}).
#' @param output_dir Character; directory where PNG and CSV files are written.
#'   Created recursively if absent.
#' @param mode Character; anchoring mode passed to
#'   \code{wigglescout::plot_bw_profile}. One of \code{"start"} (default),
#'   \code{"stretch"}, \code{"end"}, or \code{"center"}.
#' @param loci_label Character; short description of the loci type shown in
#'   the x-axis label, e.g. \code{"Protein coding"} or \code{"CpG islands"}.
#'   Default: \code{"genomic features"}.
#'
#' @return Invisibly returns \code{NULL}. Writes to \code{output_dir}:
#'   \itemize{
#'     \item PNG: \code{<mk>_profile_<mode>.png}
#'     \item CSV: \code{<mk>_profile_<mode>_data.csv}
#'   }
#'
#' @seealso \code{\link{resolve_bw_profile_files}} to build \code{allfiles}/
#'   \code{allfiles_name} from a \code{bw_df} with \code{replicate_type}
#'   filtering, \code{\link{run_chromhmm_histone}},
#'   \code{\link{run_chromhmm_methylation}}, \code{\link{dispatch_jobs}}
#'
#' @examples
#' \dontrun{
#' # Histone — TSS anchored at start
#' run_bw_profile(
#'   allfiles      = c("/bw/H3K4me3_S1.bw", "/bw/INPUT_S1.bw"),
#'   allfiles_name = c("H3K4me3_S1_rep1",   "INPUT_S1_rep1"),
#'   loci          = tss_granges,
#'   mk            = "H3K4me3",
#'   output_dir    = "results/protein_coding/H3K4me3",
#'   mode          = "start",
#'   loci_label    = "Protein coding"
#' )
#'
#' # Methylation — centered on CpG islands
#' run_bw_profile(
#'   allfiles      = c("/bw/5mC_S1.bw", "/bw/CXXC_S1.bw"),
#'   allfiles_name = c("5mC_S1_rep1",   "CXXC_S1_rep1"),
#'   loci          = cpg_granges,
#'   mk            = "5mC",
#'   output_dir    = "results/CpG_islands/5mC",
#'   mode          = "center",
#'   loci_label    = "CpG islands"
#' )
#' }
#'
#' @export
run_bw_profile <- function(allfiles, allfiles_name, loci, mk, output_dir,
                           mode = c("start", "stretch", "end", "center"),
                           loci_label = "genomic features") {
  mode <- match.arg(mode)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  p_enrich <- wigglescout::plot_bw_profile(
    allfiles,
    loci   = loci,
    mode   = mode,
    labels = allfiles_name
  )

  p_enrich <- p_enrich +
    ggplot2::theme_bw(base_size = 16) +
    ggplot2::labs(
      x = paste0(mk, " ", loci_label, " (", length(loci), ") loci")
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(ncol = 1, byrow = TRUE)) +
    ggplot2::theme(
      legend.position = "right",
      legend.title    = ggplot2::element_blank()
    )

  profile_png <- file.path(output_dir, paste0(mk, "_profile_", mode, ".png"))
  ggplot2::ggsave(profile_png, plot = p_enrich, width = 12, height = 8)

  profile_csv <- file.path(
    output_dir,
    paste0(mk, "_profile_", mode, "_data.csv")
  )
  write.table(
    p_enrich$data,
    profile_csv,
    row.names = FALSE,
    quote     = FALSE,
    col.names = TRUE,
    sep       = ","
  )

  invisible(NULL)
}


#' Resolve a replicate/scaling-filtered BigWig file list for run_bw_profile()
#'
#' Filters \code{bw_df} metadata down to the rows matching \code{mk} (plus
#' INPUT controls, and any \code{extra_markers} such as \code{"CXXC"} for
#' methylation), applies \code{replicate_type} and \code{product}-based
#' scaling selection, and builds the \code{allfiles}/\code{allfiles_name}
#' pair expected by \code{\link{run_bw_profile}}. This is the shared filter
#' used internally by \code{\link{run_chromhmm_histone}} and
#' \code{\link{run_chromhmm_methylation}}; call it directly when you want the
#' same \code{replicate_type} convenience for a profile via
#' \code{\link{run_bw_profile}}, which otherwise takes an already-resolved
#' file list.
#'
#' @param bw_df Data frame of BigWig metadata with columns \code{marker},
#'   \code{sample_id}, \code{replicate}, \code{batch}, and \code{bw_file}.
#' @param bigwig_dir Character; directory containing the BigWig files listed
#'   in \code{bw_df$bw_file}.
#' @param mk Character; marker name to select (e.g. \code{"H3K4me3"},
#'   \code{"5mC"}).
#' @param product Character; \code{"cNUC"} selects unscaled BigWigs; all other
#'   values select scaled BigWigs. INPUT controls are always included.
#' @param replicate_type Character; \code{"replicate"} (default, non-pooled)
#'   or \code{"pooled"}.
#' @param extra_markers Character vector of additional markers to always
#'   include alongside \code{mk} (e.g. \code{"CXXC"} for methylation).
#'   Default \code{NULL}.
#'
#' @return A list with \code{allfiles} (full paths) and \code{allfiles_name}
#'   (sample labels, batch-suffixed only when \code{bw_df} spans more than
#'   one batch), ready to pass into
#'   \code{run_bw_profile(allfiles =, allfiles_name =, ...)}.
#'
#' @seealso \code{\link{run_bw_profile}}, \code{\link{run_chromhmm_histone}},
#'   \code{\link{run_chromhmm_methylation}}
#'
#' @examples
#' \dontrun{
#' files <- resolve_bw_profile_files(
#'   bw_df, bigwig_dir, mk = "H3K4me3",
#'   product = "GenomePro", replicate_type = "pooled"
#' )
#' run_bw_profile(
#'   allfiles      = files$allfiles,
#'   allfiles_name = files$allfiles_name,
#'   loci          = tss_granges,
#'   mk            = "H3K4me3",
#'   output_dir    = "results/protein_coding/H3K4me3",
#'   mode          = "start",
#'   loci_label    = "Protein coding"
#' )
#' }
#'
#' @export
resolve_bw_profile_files <- function(bw_df, bigwig_dir, mk, product,
                                     replicate_type = c("replicate", "pooled"),
                                     extra_markers = NULL) {
  replicate_type <- match.arg(replicate_type)
  markers_wanted <- c(mk, extra_markers)

  if (replicate_type == "pooled") {
    bw_df_subset <- dplyr::filter(
      bw_df,
      replicate == "pooled",
      marker %in% markers_wanted | tolower(marker) == "input"
    )
  } else {
    bw_df_subset <- dplyr::filter(
      bw_df,
      replicate != "pooled",
      marker %in% markers_wanted | tolower(marker) == "input"
    )
  }

  if (product != "cNUC") {
    bw_df_subset <- dplyr::filter(
      bw_df_subset,
      grepl("\\.scaled\\.", bw_file, perl = TRUE) | tolower(marker) == "input"
    )
  } else {
    bw_df_subset <- dplyr::filter(
      bw_df_subset,
      grepl("\\.unscaled", bw_file) | tolower(marker) == "input"
    )
  }

  allfiles <- file.path(bigwig_dir, bw_df_subset$bw_file)

  if (nrow(bw_df_subset) == 0) {
    allfiles_name <- character(0)
  } else if (length(unique(bw_df_subset$batch)) > 1) {
    allfiles_name <- paste0(
      bw_df_subset$marker, "_", bw_df_subset$sample_id,
      "_", bw_df_subset$replicate, "_", bw_df_subset$batch
    )
  } else {
    allfiles_name <- paste0(
      bw_df_subset$marker, "_", bw_df_subset$sample_id,
      "_", bw_df_subset$replicate
    )
  }

  list(allfiles = allfiles, allfiles_name = allfiles_name)
}
