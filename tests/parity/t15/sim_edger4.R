args <- commandArgs(TRUE); outdir <- args[1]
set.seed(25); n <- 2000; ns <- 6
m <- matrix(0L, n, ns); m[cbind(1:n, sample(ns, n, TRUE))] <- rpois(n, 8)+1L
m[1:100,] <- matrix(rnbinom(100*ns, mu=80, size=5), 100)
ids <- paste0("NM_", 1:n); cn <- paste0("Sample", LETTERS[1:ns])
dir.create(file.path(outdir,"E25_quantile0"), showWarnings=FALSE)
d <- data.frame(ID=ids, m); colnames(d) <- c("Gene", cn)
write.table(d, file.path(outdir,"E25_quantile0","counts.txt"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(data.frame(Sample=cn, Treatment=rep(c("A","B"),each=3)), file.path(outdir,"E25_quantile0","groups.txt"), sep="\t", quote=FALSE, row.names=FALSE)
