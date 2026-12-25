# simulate TAD-like continuous data for the limma cases
args <- commandArgs(TRUE); outdir <- args[1]
mk <- function(name, ngenes, groups, batch=NULL, na=0, ties=FALSE, seed=1) {
  set.seed(seed)
  ns <- length(groups)
  base <- rnorm(ngenes, 2, 1)
  eff <- matrix(0, ngenes, ns)
  lev <- sort(unique(groups))
  for (l in lev[-1]) { de <- runif(ngenes) < 0.1; eff[de, groups==l] <- rnorm(sum(de), 0, 1.5) }
  if (!is.null(batch)) for (b in sort(unique(batch))[-1]) eff[, batch==b] <- eff[, batch==b] + rnorm(ngenes,0,0.3)
  sdv <- sqrt(rchisq(ngenes, 4)/4) * 0.4
  m <- base + eff + matrix(rnorm(ngenes*ns), ngenes) * sdv
  if (ties) { m <- round(m, 1); m[sample(ngenes, ngenes/10), ] <- m[1, ] }
  if (na > 0) m[sample(length(m), na*length(m))] <- NA
  m <- signif(m, 8)
  ids <- paste0("chr", sample(1:22, ngenes, TRUE), ":", seq_len(ngenes)*100000, "-", seq_len(ngenes)*100000+50000)
  ids <- make.unique(ids)
  cn <- paste0("Sample", LETTERS[seq_len(ns)])
  d <- data.frame(ID=ids, m); colnames(d) <- c("TAD", cn)
  dir.create(file.path(outdir, name), showWarnings=FALSE)
  write.table(d, file.path(outdir, name, "data.txt"), sep="\t", quote=FALSE, row.names=FALSE, na="NA")
  g <- if (is.null(batch)) data.frame(Sample=cn, Treatment=groups) else data.frame(Sample=cn, Batch=batch, Treatment=groups)
  write.table(g, file.path(outdir, name, "groups.txt"), sep="\t", quote=FALSE, row.names=FALSE)
}
mk("L1_2x2", 5000, c("A","A","B","B"), seed=1)
mk("L2_3x3", 3000, rep(c("A","B","C"), each=3), seed=2)
mk("L3_batch2x2", 2000, c("A","A","B","B"), batch=c("A","B","A","B"), seed=3)
mk("L4_na", 1500, rep(c("A","B"), each=3), na=0.03, seed=4)
mk("L5_ties", 2000, rep(c("A","B"), each=3), ties=TRUE, seed=5)
mk("L6_2x4_20k", 20000, rep(c("A","B"), each=4), seed=6)
mk("L7_3grp_batch", 3000, c("A","B","C","A","B","C"), batch=c("A","A","A","B","B","B"), seed=7)
mk("L8_unbal", 4000, c("A","B","B","B","C"), seed=8)
mk("L9_2x1rep_plus", 1000, c("A","B","B"), seed=9)
