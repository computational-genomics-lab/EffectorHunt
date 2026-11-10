#!/usr/bin/env Rscript
# Re-run effectR (RxLR) on the 212 benchmark and KEEP what it normally throws away:
#   - every table in hmm.search()'s result (the HMM hit table with scores) -> effectr_out/<name>.tsv
#   - the HMM effectR builds from its regex candidates                     -> effectr_out/effectR_RxLR.hmm
# The HMM lets us score every protein with hmmsearch (reporting thresholds off), so effectR's curve
# is not cut off at its own score >= 0 cutoff.
#
# Usage (in ~/eh_final/bench212):
#   Rscript ~/EffectorHunt/scripts/effectr_scores.R benchmark212.faa effectr_out <mafft path> <hmmer bin dir>
# Find the two paths with:  dirname $(which mafft) ; dirname $(which hmmsearch)
# (effectR wants the DIRECTORY that holds mafft / hmmsearch, with a trailing slash.)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("usage: effectr_scores.R <fasta> <outdir> <mafft dir> <hmmer bin dir>")
fasta <- normalizePath(args[1]); outdir <- normalizePath(args[2], mustWork = FALSE)
mafft <- paste0(sub("/+$", "", args[3]), "/"); hmmer <- paste0(sub("/+$", "", args[4]), "/")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({ library(effectR); library(seqinr) })
seqs <- seqinr::read.fasta(fasta)
cat("sequences read:", length(seqs), "\n")

before <- list.files(tempdir(), recursive = TRUE, full.names = TRUE)
rx <- effectR::regex.search(sequence = seqs, motif = "RxLR")
cat("regex candidates:", length(rx), "\n")
res <- effectR::hmm.search(original.seq = fasta, regex.seq = rx, mafft.path = mafft, hmm.path = hmmer,
                           num.threads = 4)

cat("hmm.search returned:", paste(names(res), collapse = ", "), "\n")
for (n in names(res)) {
  x <- res[[n]]
  if (is.data.frame(x) || is.matrix(x)) {
    f <- file.path(outdir, paste0(n, ".tsv"))
    write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE)
    cat("  table", n, ":", nrow(x), "rows, columns:", paste(colnames(x), collapse = " | "), "->", f, "\n")
  } else if (is.list(x)) {
    f <- file.path(outdir, paste0(n, ".ids"))
    writeLines(names(x), f)
    cat("  sequences", n, ":", length(x), "->", f, "\n")
  }
}
writeLines(names(rx), file.path(outdir, "regex.ids"))

# the HMM effectR built (it writes it under tempdir())
new <- setdiff(list.files(tempdir(), recursive = TRUE, full.names = TRUE), before)
hmm <- new[grepl("\\.hmm$", new)]
if (length(hmm)) {
  file.copy(hmm[1], file.path(outdir, "effectR_RxLR.hmm"), overwrite = TRUE)
  cat("HMM saved ->", file.path(outdir, "effectR_RxLR.hmm"), "\n")
} else {
  cat("no .hmm found under tempdir(); files effectR wrote:\n"); print(new)
}
