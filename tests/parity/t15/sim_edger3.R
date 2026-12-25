args <- commandArgs(TRUE); outdir <- args[1]
set.seed(23); n <- 3000; ns <- 6
m <- matrix(rpois(n*ns, 0.15), n); m[1:300,] <- matrix(rnbinom(300*ns, mu=50, size=5), 300)
ids <- paste0("NM_", 1:n); cn <- paste0("Sample", LETTERS[1:ns])
dir.create(file.path(outdir,"E23_ultrasparse"), showWarnings=FALSE)
d <- data.frame(ID=ids, m); colnames(d) <- c("Gene", cn)
write.table(d, file.path(outdir,"E23_ultrasparse","counts.txt"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(data.frame(Sample=cn, Treatment=rep(c("A","B"),each=3)), file.path(outdir,"E23_ultrasparse","groups.txt"), sep="\t", quote=FALSE, row.names=FALSE)
set.seed(24); m <- matrix(round(rnbinom(n*4, mu=exp(rnorm(n,3,2)), size=8) * runif(n*4, 0.8, 1.2), 2), n)
dir.create(file.path(outdir,"E24_decimal"), showWarnings=FALSE)
cn <- cn[1:4]; d <- data.frame(ID=ids, m); colnames(d) <- c("Gene", cn)
write.table(d, file.path(outdir,"E24_decimal","counts.txt"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(data.frame(Sample=cn, Treatment=c("A","A","B","B")), file.path(outdir,"E24_decimal","groups.txt"), sep="\t", quote=FALSE, row.names=FALSE)
