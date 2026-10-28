
#' Dispatch and orchestrate parallel background jobs
#'
#' Generic worker pool that runs arbitrary functions in background R processes
#' via \code{callr}. Maintains a pool of workers, dispatches pending jobs, and
#' monitors completion. Typical uses include ChromHMM state distributions
#' (\code{\link{run_chromhmm_histone}}, \code{\link{run_chromhmm_methylation}})
#' and enrichment profiles (\code{\link{run_bw_profile}}).
#'
#' @param jobs List of job specifications, each a named list with:
#'   \itemize{
#'     \item \code{fn}: Function to execute (any function, e.g.
#'       \code{\link{run_chromhmm_histone}} or \code{\link{run_bw_profile}}).
#'     \item \code{args}: Named list of arguments to pass to \code{fn}.
#'     \item \code{mk}: Character; job identifier used in log messages
#'       (typically the marker name).
#'   }
#' @param n_workers Integer; maximum number of parallel workers.
#'
#' @return Invisibly returns \code{NULL} after all jobs complete.
#'
#' @details
#' \enumerate{
#'   \item Maintains a pool of up to \code{n_workers} background processes.
#'   \item Polls running processes; upon completion checks exit status and logs.
#'   \item Dispatches pending jobs to idle workers.
#'   \item Warns on non-zero exit; messages on success.
#'   \item Loops until all jobs are complete.
#' }
#'
#' Log messages are prefixed with \code{[dispatch]} and identify each job by
#' its \code{mk} field. Each worker preloads GenomeInfoDb, GenomicRanges,
#' wigglescout, ggplot2, dplyr and stringr before calling \code{fn}.
#'
#' @seealso \code{\link{run_bw_profile}}, \code{\link{run_chromhmm_histone}}, \code{\link{run_chromhmm_methylation}}
#'
#' @examples
#' \dontrun{
#' histone_markers <- c("H3K4me3", "H3K27ac", "H3K9me3")
#' chromhmm_annotation <- "E107_15_coreMarks_hg38lift_mnemonics.bed"
#' chromhmm_ref        <- gsub(".bed$", "", chromhmm_annotation)
#'
#' jobs <- lapply(histone_markers, function(mk) {
#'   list(
#'     fn   = run_chromhmm_histone,
#'     mk   = mk,
#'     args = list(
#'       bw_df               = bw_df,
#'       bigwig_dir          = "/path/to/bw",
#'       mk                  = mk,
#'       output_dir          = file.path("output/chromhmm", chromhmm_ref, mk),
#'       chromHmm_path       = "data/chromHmm_annotations",
#'       chromHMM_annotation = chromhmm_annotation,
#'       product             = "chromatin"
#'     )
#'   )
#' })
#'
#' dispatch_jobs(jobs, n_workers = 4)
#'
#' # Methylation separately, only if 5mC is in the project
#' if ("5mC" %in% unique(bw_df$marker)) {
#'   run_chromhmm_methylation(bw_df = bw_df, mk = "5mC", ...)
#' }
#' }
#'
#' @export
dispatch_jobs <- function(jobs, n_workers) {
  running <- list()
  pending <- jobs

  repeat {
    done <- vapply(running, function(j) !j$proc$is_alive(), logical(1))

    for (i in which(done)) {
      j   <- running[[i]]
      err <- j$proc$read_all_error()

      if (j$proc$get_exit_status() != 0) {
        warning(sprintf(
          "[dispatch] worker '%s' FAILED (exit %d):\n%s",
          j$mk, j$proc$get_exit_status(), err
        ))
      } else {
        if (nzchar(trimws(err))) {
          message(sprintf("[dispatch] worker '%s' stderr:\n%s", j$mk, err))
        }
        message(sprintf("[dispatch] completed: %s", j$mk))
      }
    }

    running <- running[!done]

    while (length(running) < n_workers && length(pending) > 0) {
      job          <- pending[[1]]
      pending[[1]] <- NULL

      proc <- callr::r_bg(
        func = function(fn, fn_args) {
          library(GenomeInfoDb,  quietly = TRUE)  # nolint: undesirable_function_linter
          library(GenomicRanges, quietly = TRUE)  # nolint: undesirable_function_linter
          library(wigglescout,   quietly = TRUE)  # nolint: undesirable_function_linter
          library(ggplot2,       quietly = TRUE)  # nolint: undesirable_function_linter
          library(dplyr,         quietly = TRUE)  # nolint: undesirable_function_linter
          library(stringr,       quietly = TRUE)  # nolint: undesirable_function_linter
          do.call(fn, fn_args)
        },
        args = list(fn = job$fn, fn_args = job$args)
      )
      running <- c(running, list(list(proc = proc, mk = job$mk)))

      message(sprintf(
        "[dispatch] dispatched: %s (%d/%d running)",
        job$mk, length(running), n_workers
      ))
    }

    if (length(running) == 0 && length(pending) == 0) break

    Sys.sleep(1)
  }

  invisible(NULL)
}
