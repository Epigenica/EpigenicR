## Shared fixtures for bw_profile / chromhmm tests

make_bw_df <- function() {
  data.frame(
    marker    = c("H3K4me3", "H3K4me3", "INPUT",   "5mC",   "5mC",   "CXXC"),
    sample_id = c("S1",      "S2",      "S1",      "S1",    "S2",    "S1"),
    replicate = c("rep1",    "rep1",    "rep1",    "rep1",  "rep1",  "rep1"),
    batch     = c("B1",      "B1",      "B1",      "B1",    "B1",    "B1"),
    bw_file   = c(
      "H3K4me3.scaled.bw", "H3K4me3_S2.scaled.bw", "INPUT.scaled.bw",
      "5mC.scaled.bw",     "5mC_S2.scaled.bw",     "CXXC.scaled.bw"
    ),
    stringsAsFactors = FALSE
  )
}
