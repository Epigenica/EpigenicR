#' Known markers used by EpigenicR's fallback filename parser
#'
#' @description
#' \code{create_epk()}, \code{add_marker_to_epk()}, and
#' \code{add_features_to_epk()} all parse marker names from BigWig filenames
#' via an internal helper. For filenames that follow the standard
#' \code{<project>_<batch>_<marker>_<rerun>_<sample_id>_<replicate>.<genome>.<scaled|unscaled>.bw}
#' convention, the marker is read directly from its position — no whitelist
#' involved. For non-standard filenames, a fallback step substring-matches
#' against a list of "known markers" before falling back further to a
#' positional guess.
#'
#' That known-markers list is user-editable and persists across package
#' reinstalls/updates — it is *not* hardcoded in the package source. These
#' four functions are how to inspect and change it:
#' \itemize{
#'   \item \code{\link{known_markers}()} — see the active list and where it
#'     came from.
#'   \item \code{\link{add_known_marker}()} / \code{\link{remove_known_marker}()}
#'     — edit it.
#'   \item \code{\link{reset_known_markers}()} — restore the package default.
#' }
#'
#' @details
#' \strong{Where the list lives:} three tiers are checked, in order:
#' \enumerate{
#'   \item \code{getOption("EpigenicR.known_markers_file")}, if set — an
#'     explicit path, e.g. one shared file on a team drive.
#'   \item A per-user config file at
#'     \code{tools::R_user_dir("EpigenicR", "config")}, created automatically
#'     (seeded from the package default) the first time it's needed. It
#'     survives package reinstalls.
#'   \item The package's built-in default
#'     (\code{system.file("extdata", "known_markers.txt", package = "EpigenicR")}),
#'     used only if the above are unavailable or empty.
#' }
#'
#' \code{add_known_marker()}, \code{remove_known_marker()}, and
#' \code{reset_known_markers()} all edit whichever file is currently active
#' per that same lookup — the option-pointed file if one is set, otherwise
#' the per-user config file. This keeps them consistent with what
#' \code{known_markers()} reports as the active list.
#'
#' The file format is plain text, one marker per line; blank lines and lines
#' starting with \code{#} are ignored. This is deliberate — it's meant to be
#' editable by hand in any text editor, not just from R.
#'
#' @name known_markers_config
#' @seealso \code{\link{create_epk}}, \code{\link{add_marker_to_epk}},
#'   \code{\link{add_features_to_epk}}
NULL

#' @keywords internal
.known_markers_default_file <- function() {
  system.file("extdata", "known_markers.txt", package = "EpigenicR")
}

#' @keywords internal
.known_markers_user_file <- function() {
  file.path(tools::R_user_dir("EpigenicR", "config"), "known_markers.txt")
}

#' @keywords internal
.read_known_markers_file <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    return(character(0))
  }
  lines <- trimws(readLines(path, warn = FALSE))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  unique(lines)
}

#' @keywords internal
.write_known_markers_file <- function(path, markers) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(markers, path)
  invisible(path)
}

#' @keywords internal
.ensure_known_markers_user_file <- function() {
  user_file <- .known_markers_user_file()
  if (!file.exists(user_file)) {
    seeded <- .read_known_markers_file(.known_markers_default_file())
    .write_known_markers_file(user_file, seeded)
    message(
      "Created editable known-markers list at: ", user_file,
      "\nSeeded from the package default (", length(seeded), " markers). ",
      "Edit it directly, or use add_known_marker()/remove_known_marker()."
    )
  }
  user_file
}

#' @keywords internal
.resolve_known_markers_source <- function() {
  opt_file <- getOption("EpigenicR.known_markers_file")
  if (!is.null(opt_file) && nzchar(opt_file)) {
    if (file.exists(opt_file)) {
      return(list(path = opt_file, source = "option (EpigenicR.known_markers_file)"))
    }
    warning(
      "options(EpigenicR.known_markers_file = ...) points to a file that ",
      "does not exist: ", opt_file, ". Falling back to the user config list."
    )
  }
  list(path = .ensure_known_markers_user_file(), source = "user config")
}

#' @keywords internal
.resolve_known_markers <- function() {
  src <- .resolve_known_markers_source()
  markers <- .read_known_markers_file(src$path)
  if (length(markers) == 0) {
    markers <- .read_known_markers_file(.known_markers_default_file())
  }
  markers
}

#' See the markers EpigenicR currently recognizes
#'
#' Returns the active known-markers list used by the fallback BigWig
#' filename parser (see \code{\link{known_markers_config}} for how this list
#' is resolved and edited).
#'
#' @return A character vector of marker names. Carries a \code{"source"}
#'   attribute naming which tier the list came from (\code{"option"},
#'   \code{"user config"}, or \code{"package default"}), and a \code{"path"}
#'   attribute naming the file it was read from.
#'
#' @examples
#' \dontrun{
#' known_markers()
#' attr(known_markers(), "source")
#' }
#'
#' @export
known_markers <- function() {
  src <- .resolve_known_markers_source()
  markers <- .read_known_markers_file(src$path)
  if (length(markers) == 0) {
    src <- list(
      path = .known_markers_default_file(),
      source = "package default (user config was empty)"
    )
    markers <- .read_known_markers_file(src$path)
  }
  structure(markers, source = src$source, path = src$path)
}

#' Add one or more markers to the known-markers list
#'
#' Adds marker name(s) to the per-user known-markers config file (creating
#' and seeding it first if it doesn't exist yet). See
#' \code{\link{known_markers_config}} for details.
#'
#' @param marker Character vector of marker name(s) to add.
#'
#' @return Invisibly, the updated marker list.
#'
#' @examples
#' \dontrun{
#' add_known_marker("H4K20me3")
#' add_known_marker(c("H2AK119ub", "H2BK120ub"))
#' }
#'
#' @export
add_known_marker <- function(marker) {
  stopifnot(is.character(marker), length(marker) >= 1)
  active_file <- .resolve_known_markers_source()$path
  current <- .read_known_markers_file(active_file)
  new_markers <- setdiff(marker, current)

  if (length(new_markers) == 0) {
    message("Already present, nothing to add: ", paste(marker, collapse = ", "))
    return(invisible(current))
  }

  updated <- c(current, new_markers)
  .write_known_markers_file(active_file, updated)
  message("Added to ", active_file, ": ", paste(new_markers, collapse = ", "))
  invisible(updated)
}

#' Remove one or more markers from the known-markers list
#'
#' Removes marker name(s) from the per-user known-markers config file. See
#' \code{\link{known_markers_config}} for details.
#'
#' @param marker Character vector of marker name(s) to remove.
#'
#' @return Invisibly, the updated marker list.
#'
#' @examples
#' \dontrun{
#' remove_known_marker("CXXC")
#' }
#'
#' @export
remove_known_marker <- function(marker) {
  stopifnot(is.character(marker), length(marker) >= 1)
  active_file <- .resolve_known_markers_source()$path
  current <- .read_known_markers_file(active_file)
  missing_markers <- setdiff(marker, current)

  if (length(missing_markers) > 0) {
    warning("Not found, nothing to remove: ", paste(missing_markers, collapse = ", "))
  }

  updated <- setdiff(current, marker)
  .write_known_markers_file(active_file, updated)
  removed <- intersect(marker, current)
  if (length(removed) > 0) {
    message("Removed from ", active_file, ": ", paste(removed, collapse = ", "))
  }
  invisible(updated)
}

#' Reset the known-markers list to the package default
#'
#' Overwrites the currently active known-markers file (the same one
#' \code{\link{known_markers}()} reads from — the
#' \code{EpigenicR.known_markers_file} option target if set, otherwise the
#' per-user config file) with the package's built-in default list. See
#' \code{\link{known_markers_config}} for details.
#'
#' @return Invisibly, the restored marker list.
#'
#' @examples
#' \dontrun{
#' reset_known_markers()
#' }
#'
#' @export
reset_known_markers <- function() {
  active_file <- .resolve_known_markers_source()$path
  default_markers <- .read_known_markers_file(.known_markers_default_file())
  .write_known_markers_file(active_file, default_markers)
  message(
    "Reset ", active_file, " to the package default (",
    length(default_markers), " markers)."
  )
  invisible(default_markers)
}
