# simulated RNA-seq count tables for the DESeq2 vst/rlog comparisons
args <- commandArgs(TRUE)
sim <- function(file, n, m, seed, zero=0.05, disp=0.1) {
  set.seed(seed)
  mu <- exp(rnorm(n, 4, 2))
  sf <- exp(rnorm(m, 0, 0.4))
  d <- disp * exp(rnorm(n, 0, 0.7)) + 2 / mu
  x <- sapply(1:m, function(j) rnbinom(n, mu=mu*sf[j], size=1/d))
  x[sample(length(x), round(zero*length(x)))] <- 0
  x[sample(n, round(n*0.02)),] <- 0
  df <- data.frame(GeneIDs=paste0("g", 1:n), x)
  colnames(df) <- c("GeneIDs", paste0("S", 0:(m-1)))
  write.table(df, file, sep="\t", quote=FALSE, row.names=FALSE)
}
sim("c1.txt", 3000, 4, 1)
sim("c2.txt", 5000, 2, 2)
sim("c3.txt", 4000, 6, 3, disp=0.02)
sim("c4.txt", 2500, 3, 4, zero=0.2, disp=0.5)
sim("c5.txt", 800, 4, 5)
sim("c6.txt", 20000, 8, 6)
sim("c7.txt", 1500, 12, 7, disp=0.3)
sim("c8.txt", 1200, 3, 8, zero=0)
