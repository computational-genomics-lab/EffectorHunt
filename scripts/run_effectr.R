#!/usr/bin/env Rscript
# Run effectR (Tabima & Grunwald 2019) and emit ID lists for compare_tools.py.
#
# effectR is the ONLY comparator that assigns an effector CLASS. EffectorP and
# EffectorO answer "is this an effector?" and are class-agnostic, so effectR is
# the tool that competes with EffectorHunt on its actual claim. It was archived
# from CRAN on 2025-06-13; install from the archive tarball or GitHub.
#
# Two rows are produced per class, deliberately:
#
#   <CLASS>_regex   regex.search() only - the motif stage alone
#   <CLASS>_hmm     regex.search() -> hmm.search() -> effector.summary()
#
# The split matters. effectR's hmm.search() builds an HMM *from the regex hits
# in the input you give it*, then searches with that. Its model is therefore
# derived from the query set rather than from curated training data, and its
# behaviour depends on how many regex hits the input happens to contain.
# Comparing EffectorHunt's curated Pfam/in-house models against a profile built
# on the fly from the test set is not like-for-like; the regex row is the
# cleaner comparison and the hmm row is reported alongside it, not instead.
#
# WY IS DELIBERATELY NOT RUN. The WY training labels used in this project came
# from the Wood et al. (2020) motif table, whose WY_HMM calls were generated
# with effectR. Benchmarking the WY model against effectR would compare a model
# to its own training labels.
#
# WHAT effectR'S PATTERNS ACTUALLY REQUIRE (read from regex.search source,
# v1.0.2) - this matters for choosing which EffectorHunt class to compare to:
#
#   RxLR   ^\w{10,40}\w{1,96}R\wLR\w{1,40}eer
#          RxLR AND a dEER within 40 residues, both mandatory.
#          -> compare against EffectorHunt's RXLR class, NOT RXLR_NOEER.
#             RXLR_NOEER exists precisely for the RxLRs effectR cannot see.
#
#   CRN    ^\w{1,90}LFLAK\w+
#          Literal LFLAK in the first 90 residues, no degeneracy.
#          EffectorHunt's LFLAK motif is L.L[FYW]LA[KRW]|L[FYW]LA[KRW],
#          which was widened from observed sequences; expect effectR to be
#          the stricter of the two.
#
# Neither pattern requires a signal peptide, so effectR is directly comparable
# to EffectorHunt's parallel (non-nested) topology.
#
# Usage:
#   Rscript scripts/run_effectr.R INPUT.faa OUTDIR [mafft_path] [hmmsearch_dir]
#
# Note on hmm.path: effectR wants the DIRECTORY containing hmmsearch/hmmbuild,
# not the executable itself.

suppressPackageStartupMessages({
  .libPaths(c("~/R/library", .libPaths()))
  library(effectR)
  library(seqinr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  cat("usage: Rscript run_effectr.R INPUT.faa OUTDIR [mafft] [hmmer_dir]\n")
  quit(status = 1)
}
infile  <- normalizePath(args[1], mustWork = TRUE)
outdir  <- args[2]
mafft   <- if (length(args) >= 3) args[3] else "/usr/bin/mafft"
hmmdir  <- if (length(args) >= 4) args[4] else dirname(Sys.which("hmmsearch")[[1]])

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

cat("input      :", infile, "\n")
cat("mafft      :", mafft, "\n")
cat("hmmer dir  :", hmmdir, "\n")

# MUST use seqinr's DEFAULT seqtype ("DNA"), not "AA".
#
# regex.search() validates with:
#     if (unique(unlist(lapply(sequence, class))) != "SeqFastadna") stop(...)
#
# so it requires class SeqFastadna. Reading a protein FASTA with seqtype="AA"
# yields SeqFastaAA and is rejected with "The object is not a list of sequences
# read by seqinr." The patterns it applies are unambiguously amino-acid
# patterns (R\wLR ... eer, LFLAK), so the DNA labelling is cosmetic - the
# search is plain string matching - but the class check is strict.
fas <- seqinr::read.fasta(infile)
cat("sequences  :", length(fas), "\n")
cat("class check:", unique(unlist(lapply(fas[1], class))), "\n\n")

write_ids <- function(x, path) {
  ids <- unique(names(x))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  writeLines(ids, path)
  length(ids)
}

for (motif in c("RxLR", "CRN")) {
  cat("=== motif:", motif, "===\n")

  t0 <- Sys.time()
  reg <- tryCatch(regex.search(fas, motif = motif),
                  error = function(e) { cat("  regex.search failed:",
                                            conditionMessage(e), "\n"); NULL })
  if (is.null(reg) || length(reg) == 0) {
    cat("  no regex hits; skipping HMM stage\n\n")
    writeLines(character(0), file.path(outdir, paste0(motif, "_regex.ids")))
    writeLines(character(0), file.path(outdir, paste0(motif, "_hmm.ids")))
    next
  }
  t_reg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  n_reg <- write_ids(reg, file.path(outdir, paste0(motif, "_regex.ids")))
  cat("  regex hits :", n_reg, sprintf("(%.2f s)\n", t_reg))

  # hmm.search needs >=2 sequences to build an alignment.
  if (length(reg) < 2) {
    cat("  <2 regex hits, cannot build an HMM; hmm row = regex row\n\n")
    file.copy(file.path(outdir, paste0(motif, "_regex.ids")),
              file.path(outdir, paste0(motif, "_hmm.ids")), overwrite = TRUE)
    next
  }

  t1 <- Sys.time()
  hmm <- tryCatch(
    hmm.search(original.seq = infile, regex.seq = reg,
               mafft.path = mafft, hmm.path = hmmdir,
               num.threads = 8, save.alignment = FALSE),
    error = function(e) { cat("  hmm.search failed:",
                              conditionMessage(e), "\n"); NULL })
  if (is.null(hmm)) {
    writeLines(character(0), file.path(outdir, paste0(motif, "_hmm.ids")))
    cat("\n"); next
  }
  t_hmm <- as.numeric(difftime(Sys.time(), t1, units = "secs"))

  summ <- tryCatch(effector.summary(hmm, motif = motif),
                   error = function(e) { cat("  effector.summary failed:",
                                             conditionMessage(e), "\n"); NULL })
  # effector.summary returns a list; the consensus sequences carry the IDs.
  cand <- NULL
  if (!is.null(summ) && !is.null(summ$consensus.sequences)) {
    cand <- summ$consensus.sequences
  } else if (!is.null(hmm$hmm.subset)) {
    cand <- hmm$hmm.subset
  }
  if (is.null(cand)) {
    cat("  could not locate candidate sequences in the result object;\n")
    cat("  str() of result follows so the accessor can be corrected:\n")
    str(hmm, max.level = 2)
    writeLines(character(0), file.path(outdir, paste0(motif, "_hmm.ids")))
    cat("\n"); next
  }
  n_hmm <- write_ids(cand, file.path(outdir, paste0(motif, "_hmm.ids")))
  cat("  regex+hmm  :", n_hmm, sprintf("(%.2f s)\n\n", t_reg + t_hmm))
}

cat("ID lists written to", outdir, "\n")
cat("Score with compare_tools.py using format 'idlist'.\n")
