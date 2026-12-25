set.seed(2); out <- c()
for (i in 1:2000) { n <- sample(2:40,1); x <- rnorm(n)*10^sample(-3:6,n,TRUE)
 out <- c(out, paste("sum", paste(sprintf("%.17g",x),collapse=","), sprintf("%.17g", sum(x)), sep="\t"))
 out <- c(out, paste("mean", paste(sprintf("%.17g",x),collapse=","), sprintf("%.17g", mean(x)), sep="\t"))
 out <- c(out, paste("rowMeans", paste(sprintf("%.17g",x),collapse=","), sprintf("%.17g", rowMeans(matrix(x,1))), sep="\t"))}
cat(out, file="rmath_cases.tsv", sep="\n", append=TRUE)
