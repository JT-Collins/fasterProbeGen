# probegen.R
# Optimized probe generator (sequential-only; no parallel code).
# - Uses Biostrings for FASTA (stable DNAString/DNAStringSet handling)
# - Vectorized tiling via get_probe_pos()
# - Batch sequence extraction via get_probe_sequences() and a single write

# If you are running these as scripts (not as a package), keep these:
#library(rtracklayer)   # for readGFF()
#library(Biostrings)    # for readDNAStringSet()

#' Generate hybrid-capture probes (PatH-Cap), sequential execution
#'
#' @param fasta_file  path to FASTA (genome)
#' @param gff_file    path to GFF (annotation)
#' @param probes_file output text file (FASTA-like; headers start with '>')
#' @param add_adapt   logical; add adapters?
#' @param pre_str     adapter prefix (used iff add_adapt)
#' @param suf_str     adapter suffix (used iff add_adapt)
#' @return invisibly returns probes_file path
#'
#' @importFrom rtracklayer readGFF
#' @importFrom Biostrings readDNAStringSet
#' @export

probeGen <- function(fasta_file, gff_file, probes_file,
                     add_adapt = FALSE, pre_str = "", suf_str = "") {

  # --- FASTA via Biostrings: take the first sequence (mirrors prior behavior) ---

  fasta_set <- readDNAStringSet(fasta_file)
  if (length(fasta_set) < 1L) stop("No sequences found in FASTA: ", fasta_file)
  fasta_seq <- fasta_set[[1L]]                               # DNAString (1st entry)
  max_len   <- nchar(as.character(fasta_seq))                # integer sequence length


  # --- GFF via rtracklayer (field names preserved for downstream) ---
  gff_tab1 <- readGFF(
    gff_file,
    tags = c("ID", "Parent", "Name", "locus_tag", "old_locus_tag")
  )
  gff_tab2 <- gff_tab1[gff_tab1$type == "CDS", ]
  gff_tab3 <- gff_tab2[, c("type", "start", "end", "strand", "Name", "locus_tag")]

  # --- Generate probe position strings (sequential; vectorized inside helper) ---
  indices <- seq_len(nrow(gff_tab3))
  lval1   <- lapply(indices, get_probe_pos, ltab = gff_tab3, max_len = max_len)
  probe_lst <- unlist(lval1, recursive = FALSE, use.names = TRUE)

  # --- Accumulate headers + sequences in memory; write once (fast I/O) ---
  all_probes <- character(0L)
  for (cds_name in names(probe_lst)) {
    probe_str_set <- probe_lst[[cds_name]]
    # Pass the DNAString directly; get_probe_sequences returns char vector
    seqs <- get_probe_sequences(
      cds_name       = cds_name,
      probe_str_set  = probe_str_set,
      lfasta_obj1    = fasta_seq,
      add_adapt      = add_adapt,
      pre_str        = pre_str,
      suf_str        = suf_str
    )
    all_probes <- c(all_probes, seqs)
  }

  # Ensure output directory exists and write the entire block
  dir.create(dirname(probes_file), recursive = TRUE, showWarnings = FALSE)
  writeLines(all_probes, probes_file)

  invisible(probes_file)
}
