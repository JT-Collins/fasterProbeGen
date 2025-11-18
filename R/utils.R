# utils.R
# Utilities for probe generation: position tiling and sequence extraction.
# - get_probe_pos(): build per-CDS 120-nt tiled probe descriptors (vectorized; paste0)
# - get_probe_sequences(): batch-extract sequences (sense + optional antisense) and
#   return FASTA-formatted lines (headers + sequences interleaved)
#
# We avoid library() calls here; we use fully-qualified names so this file
# works inside a package namespace or as a sourced script.

# --- tiny helpers to coerce single values safely (robust vs S4/DataFrame/factors) ----
.scalar_chr <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NA_character_)
  if (is.list(x)) x <- x[[1L]]
  as.character(x)[1L]
}
.scalar_int <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NA_integer_)
  if (is.list(x)) x <- x[[1L]]
  suppressWarnings(as.integer(x))[1L]
}

#' Compute tiled probe positions for a CDS feature (5'->3' tiling by 120 nt).
#'
#' Returns a single-element named list, where the name is
#' "locus_tag_type_start_end_strand" and the value is a character vector of
#' probe descriptor strings in the canonical header schema:
#'   <locus_tag>_<type>_<start>:<end>[<lstart>:<lend>]___<ab_start>:<ab_end>
#'
#' @param lindex  integer row index into `ltab`
#' @param ltab    data.frame-like with columns: type,start,end,strand,Name,locus_tag
#' @param max_len integer length of the reference sequence (safety bound)
#' @return named list: list("<cds_str>" = <character vector of probe headers>)
get_probe_pos <- function(lindex, ltab, max_len) {
  # Subset one row robustly; coerce to plain data.frame (avoids S4 dispatch pitfalls)
  row_df <- as.data.frame(ltab[lindex, , drop = FALSE], stringsAsFactors = FALSE)
  
  # Force each field to a scalar of the correct type
  ltype      <- .scalar_chr(row_df$type)
  start      <- .scalar_int(row_df$start)
  end        <- .scalar_int(row_df$end)
  lstrand    <- .scalar_chr(row_df$strand)
  llocus_tag <- .scalar_chr(row_df$locus_tag)
  
  # Quick sanity: missing/invalid fields => empty output for this CDS
  if (!is.finite(start) || !is.finite(end) || is.na(ltype) || is.na(lstrand) || is.na(llocus_tag)) {
    cds_str <- paste(llocus_tag, ltype, start, end, lstrand, sep = "_")
    out <- list(); out[[cds_str]] <- character(0L); return(out)
  }
  
  # Ensure start <= end (some GFFs can have reversed coordinates)
  if (end < start) { tmp <- start; start <- end; end <- tmp }
  
  # Parameters
  probe_len    <- 120L
  feature_size <- as.integer(end - start + 1L)
  if (!is.finite(feature_size) || feature_size < 1L) {
    cds_str <- paste(llocus_tag, ltype, start, end, lstrand, sep = "_")
    out <- list(); out[[cds_str]] <- character(0L); return(out)
  }
  
  # Vectorized local starts and absolute coordinates
  lstart_vec <- seq.int(1L, feature_size, by = probe_len)
  lend_vec   <- lstart_vec + probe_len - 1L
  ab_start   <- start + lstart_vec - 1L
  ab_end     <- start + lend_vec   - 1L
  
  # Safety: keep only probes whose absolute end is within the reference
  keep <- ab_end <= as.integer(max_len)
  if (!any(keep)) {
    cds_str <- paste(llocus_tag, ltype, start, end, lstrand, sep = "_")
    out <- list(); out[[cds_str]] <- character(0L); return(out)
  }
  lstart_vec <- lstart_vec[keep]; lend_vec <- lend_vec[keep]
  ab_start   <- ab_start[keep];   ab_end   <- ab_end[keep]
  
  # Header assembly (type-safe; avoids sprintf %d/%s pitfalls)
  # <locus>_<type>_start:end[lstart:lend]___ab_start:ab_end
  probe_str_set <- paste0(
    llocus_tag, "_", ltype, "_",
    "[", start, ":", end, "]",
    "(", lstrand, ")",
    "[", lstart_vec, ":", lend_vec, "]",
    "___", ab_start, ":", ab_end
  )
  
  # Name for the list element (unchanged from your previous utilities)
  cds_str <- paste(llocus_tag, ltype, start, end, lstrand, sep = "_")
  
  out <- list()
  out[[cds_str]] <- probe_str_set
  return(out)
}

#' Extract probe sequences (sense and optional antisense) and return FASTA lines.
#'
#' Given a CDS name and its probe descriptor strings, slice a DNAString with
#' Biostrings::Views, compute orientation, optionally add adapters, and return
#' a character vector of alternating header/sequence lines ready for writeLines().
#'
#' @param cds_name        character "locus_tag_type_start_end_strand"
#' @param probe_str_set   character vector of descriptors from get_probe_pos()
#' @param lfasta_obj1     Biostrings::DNAString (the reference sequence)
#' @param add_adapt       logical add adapters to both sense and antisense
#' @param pre_str,suf_str character adapter sequences (used when add_adapt is TRUE)
#' @return character vector: c(">hdr1","SEQ1",">hdr2","SEQ2", ...) (antisense appended when applicable)
get_probe_sequences <- function(cds_name, probe_str_set, lfasta_obj1,
                                add_adapt, pre_str, suf_str) {
  # Parse strand from "locus_tag_type_start_end_strand"
  parts   <- strsplit(cds_name, "_", fixed = TRUE)[[1L]]
  lstrand <- as.character(parts[5L])
  
  # Short-circuit if no probes
  if (length(probe_str_set) == 0L) return(character(0L))
  
  # Decide which probes also emit antisense (original policy preserved)
  n_probes <- length(probe_str_set)
  if (lstrand == "+") {
    as_idx <- seq.int(1L, n_probes, by = 2L)      # 1,3,5,...
  } else if (lstrand == "-") {
    as_idx <- seq.int(n_probes, 1L, by = -2L)     # n, n-2,...
  } else {
    as_idx <- integer(0L)                         # unknown strand: no antisense
  }
  
  # Parse positions from "___<start>:<end>" for all probes (vectorized)
  split1    <- strsplit(probe_str_set, "___", fixed = TRUE)
  prob_head <- vapply(split1, `[`, "", 1L)
  pos_part  <- vapply(split1, `[`, "", 2L)
  
  pos_splt  <- strsplit(pos_part, ":", fixed = TRUE)
  starts    <- as.integer(vapply(pos_splt, `[`, "", 1L))
  ends      <- as.integer(vapply(pos_splt, `[`, "", 2L))
  
  # Safety: ensure indices are finite and valid
  if (any(!is.finite(starts)) || any(!is.finite(ends))) {
    return(character(0L))
  }
  
  # Batch slice with Views; then coerce to DNAStringSet
  views     <- Biostrings::Views(lfasta_obj1, start = starts, end = ends)
  dss       <- Biostrings::DNAStringSet(views)
  
  # Sense orientation (depends on CDS strand)
  sense_set <- if (identical(lstrand, "+")) dss else Biostrings::reverseComplement(dss)
  
  # FASTA headers and sequences (sense)
  sense_ids <- paste0(">", prob_head)
  sense_val <- as.character(sense_set)
  if (isTRUE(add_adapt)) sense_val <- paste0(pre_str, sense_val, suf_str)
  
  out_lines <- as.vector(rbind(sense_ids, sense_val))
  
  # Optional antisense for selected indices
  if (length(as_idx)) {
    anti_set <- Biostrings::reverseComplement(sense_set[as_idx])
    anti_ids <- paste0(">", prob_head[as_idx], "RC")
    anti_val <- as.character(anti_set)
    if (isTRUE(add_adapt)) anti_val <- paste0(pre_str, anti_val, suf_str)
    out_lines <- c(out_lines, as.vector(rbind(anti_ids, anti_val)))
  }
  
  out_lines
}