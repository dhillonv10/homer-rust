# Simulated NB count tables for the DESeq2 test/transform comparison
set.seed(17)
write_case <- function(name, counts, treat, batch=NULL, sf=NULL) {
  colnames(counts) <- paste0("S", seq_len(ncol(counts)))
  df <- data.frame(Gene=paste0("g", seq_len(nrow(counts))), counts, check.names=FALSE)
  write.table(df, paste0(name, ".counts.txt"), sep="\t", quote=FALSE, row.names=FALSE)
  g <- data.frame(Sample=colnames(counts))
  if (!is.null(batch)) g$Batch <- batch
  g$Treatment <- treat
  write.table(g, paste0(name, ".groups.txt"), sep="\t", quote=FALSE, row.names=FALSE)
  if (!is.null(sf)) {
    write.table(data.frame(Sample=colnames(counts), NormFactor=sf, LibSize=round(colSums(counts))),
                paste0(name, ".norm.txt"), sep="\t", quote=FALSE, row.names=FALSE)
  }
}
sim <- function(n, groups, lfcsd=1, de=0.1, sfs=NULL, dispfun=function(mu) 0.05 + 2/mu,
                meanlog=4, meansd=2, batcheff=NULL) {
  m <- length(groups)
  if (is.null(sfs)) sfs <- exp(rnorm(m, 0, 0.3))
  mu0 <- exp(rnorm(n, meanlog, meansd))
  lv <- unique(groups)
  eff <- matrix(0, n, length(lv))
  isde <- runif(n) < de
  for (k in seq_along(lv)[-1]) eff[isde, k] <- rnorm(sum(isde), 0, lfcsd)
  cnt <- matrix(0L, n, m)
  for (j in 1:m) {
    k <- match(groups[j], lv)
    mu <- mu0 * 2^eff[, k] * sfs[j]
    if (!is.null(batcheff)) mu <- mu * batcheff[j]
    cnt[, j] <- rnbinom(n, mu=mu, size=1/dispfun(mu0))
  }
  cnt
}
# a: 2 vs 2 (m-p = 2: Monte-Carlo prior variance)
write_case("a", sim(5000, rep(c("A","B"), each=2)), rep(c("A","B"), each=2))
# b: 3 vs 3, low counts and all-zero rows
x <- sim(10000, rep(c("A","B"), each=3), meanlog=1, meansd=1.5)
x[sample(10000, 300), ] <- 0L
write_case("b", x, rep(c("A","B"), each=3))
# c: 4 vs 4 with a batch (~Batch+Treatment)
bt <- rep(c("A","B"), 4)
write_case("c", sim(8000, rep(c("A","B"), each=4), batcheff=ifelse(bt=="A", 1, 1.8)),
           rep(c("A","B"), each=4), batch=bt)
# d: three groups of 3 (C vs A)
write_case("d", sim(6000, rep(c("A","B","C"), each=3)), rep(c("A","B","C"), each=3))
# e: 7 vs 7 with injected outliers (replacement and refit)
x <- sim(5000, rep(c("A","B"), each=7))
for (i in sample(5000, 150)) { j <- sample(14, 1); x[i, j] <- x[i, j] * 30L + 100L }
write_case("e", x, rep(c("A","B"), each=7))
# f: a dispersion trend the parametric fit cannot follow (local fit)
write_case("f", sim(3000, rep(c("A","B"), each=3), dispfun=function(mu) 0.01 + 0.3*(log(mu+1) > 4)),
           rep(c("A","B"), each=3))
# g: 20000 rows, 4 vs 4 (timing)
write_case("g", sim(20000, rep(c("A","B"), each=4)), rep(c("A","B"), each=4))
# h: given size factors (tagDirNorm), 3 vs 3
x <- sim(4000, rep(c("A","B"), each=3))
write_case("h", x, rep(c("A","B"), each=3), sf=round(exp(rnorm(6, 0, 0.3)), 4))
# i: three groups of 2 with injected outliers (m-p = 3)
x <- sim(3000, rep(c("A","B","C"), each=2))
for (i in sample(3000, 60)) { j <- sample(6, 1); x[i, j] <- x[i, j] * 20L + 50L }
write_case("i", x, rep(c("A","B","C"), each=2))
# j: 500 rows, 2 vs 2 (vst refuses: fewer than 1000 rows)
write_case("j", sim(500, rep(c("A","B"), each=2)), rep(c("A","B"), each=2))
# k: 8 vs 8 with batch and outliers, low counts
bt <- rep(c("A","B"), 8)
x <- sim(4000, rep(c("A","B"), each=8), meanlog=2, batcheff=ifelse(bt=="A", 1, 0.6))
for (i in sample(4000, 120)) { j <- sample(16, 1); x[i, j] <- x[i, j] * 25L + 80L }
x[sample(4000, 100), ] <- 0L
write_case("k", x, rep(c("A","B"), each=8), batch=bt)
# l: three groups of 4 with a batch (4 coefficients: LAPACK inverses in
# armadillo), with outliers
set.seed(18)
bt <- rep(c("A","B"), 6)
x <- sim(4000, rep(c("A","B","C"), each=4), batcheff=ifelse(bt=="A", 1, 1.5))
for (i in sample(4000, 80)) { j <- sample(12, 1); x[i, j] <- x[i, j] * 25L + 60L }
write_case("l", x, rep(c("A","B","C"), each=4), batch=bt)
