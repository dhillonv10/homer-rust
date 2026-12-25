# simulate NB count matrices for the edgeR cases
args <- commandArgs(TRUE); outdir <- args[1]
mk <- function(name, ngenes, groups, batch=NULL, seed=1, depth=1, lowfrac=0.1, zerofrac=0.05,
               ties=FALSE, big=FALSE, norm=FALSE, disp=NULL) {
  set.seed(seed)
  ns <- length(groups)
  base <- exp(rnorm(ngenes, 3, 2)) * depth
  if (big) base <- base * 50
  low <- runif(ngenes) < lowfrac; base[low] <- runif(sum(low), 0, 2)
  phi <- 0.02 + rexp(ngenes, 1/0.15) * exp(-log(base+1)/4)
  libf <- runif(ns, 0.5, 1.5)
  fc <- matrix(1, ngenes, ns)
  lev <- sort(unique(groups))
  for (l in lev[-1]) { de <- runif(ngenes) < 0.1; fc[de, groups==l] <- 2^rnorm(sum(de), 0, 1.5) }
  if (!is.null(batch)) for (b in sort(unique(batch))[-1]) fc[, batch==b] <- fc[, batch==b] * 2^rnorm(ngenes,0,0.3)
  mu <- t(t(base * fc) * libf)
  m <- matrix(rnbinom(ngenes*ns, mu=mu, size=1/phi), ngenes)
  z <- runif(ngenes) < zerofrac; m[z, ] <- 0
  if (ties) { k <- sample(ngenes, ngenes/10); m[k, ] <- matrix(m[1, ], length(k), ns, byrow=TRUE) }
  ids <- paste0("NM_", sample(100000:999999, ngenes))
  ids <- make.unique(ids)
  cn <- paste0("Sample", LETTERS[seq_len(ns)])
  d <- data.frame(ID=ids, m); colnames(d) <- c("Gene", cn)
  dir.create(file.path(outdir, name), showWarnings=FALSE)
  write.table(d, file.path(outdir, name, "counts.txt"), sep="\t", quote=FALSE, row.names=FALSE)
  g <- if (is.null(batch)) data.frame(Sample=cn, Treatment=groups) else data.frame(Sample=cn, Batch=batch, Treatment=groups)
  write.table(g, file.path(outdir, name, "groups.txt"), sep="\t", quote=FALSE, row.names=FALSE)
  if (norm) {
    tot <- round(colSums(m) * runif(ns, 1.1, 1.6))
    nf <- tot/mean(tot)
    writeLines(c("Sample\tNormFactor\tLibSize", paste0(cn, "\t", format(nf, digits=15), "\t", tot)),
      file.path(outdir, name, "norm.txt"))
  }
  if (!is.null(disp)) writeLines(disp, file.path(outdir, name, "disp.txt"))
}
mk("E1_2x2", 5000, c("A","A","B","B"), seed=1)
mk("E2_3x3", 3000, rep(c("A","B","C"), each=3), seed=2)
mk("E3_norep", 4000, c("A","B"), seed=3, disp="0.05")
mk("E4_norep_d0.1", 2000, c("A","B","C"), seed=4, disp="0.1")
mk("E5_batch2x2", 3000, c("A","A","B","B"), batch=c("A","B","A","B"), seed=5)
mk("E6_low", 3000, rep(c("A","B"), each=3), seed=6, depth=0.05, lowfrac=0.4, zerofrac=0.2)
mk("E7_2x4_20k", 20000, rep(c("A","B"), each=4), seed=7)
mk("E8_norm", 3000, rep(c("A","B"), each=3), seed=8, norm=TRUE)
mk("E9_unbal", 3000, c("A","B","B","B"), seed=9)
mk("E10_batch3x2", 3000, c("A","A","A","B","B","B"), batch=c("A","B","C","A","B","C"), seed=10)
mk("E11_big", 2000, rep(c("A","B"), each=2), seed=11, big=TRUE)
mk("E12_disp0", 2000, c("A","B"), seed=12, disp="0")
mk("E13_ties", 2000, rep(c("A","B"), each=3), seed=13, ties=TRUE)
mk("E14_batch_norm", 2500, c("A","A","B","B","A","B"), batch=c("A","B","A","B","C","C"), seed=14, norm=TRUE)
mk("E15_norep_norm", 2000, c("A","B"), seed=15, norm=TRUE, disp="0.05")
mk("E16_small", 40, rep(c("A","B"), each=2), seed=16)
