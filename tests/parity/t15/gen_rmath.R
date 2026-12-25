set.seed(1)
out <- c()
add <- function(name, args, v) out <<- c(out, paste(name, paste(sprintf("%.17g", args), collapse=","), sprintf("%.17g", v), sep="\t"))
for (i in 1:300) {
  x <- rexp(1, 0.3) * sample(c(-1,1),1); df <- sample(c(0.5,1,2,3.7,10,50,1e3,1e7),1)
  add("pt", c(x, df, 1, 0), pt(x, df)); add("pt", c(x, df, 0, 1), pt(x, df, lower=FALSE, log=TRUE))
  p <- runif(1)^3; add("qt", c(p, df, 0, 0), qt(p, df, lower=FALSE))
  lp <- -rexp(1, 0.05); add("qt", c(lp, df, 0, 1), qt(lp, df, lower=FALSE, log=TRUE))
  f <- rexp(1,0.2); d1 <- sample(1:5,1); d2 <- sample(c(1.5,4,20,300),1)
  add("pf", c(f,d1,d2,0,0), pf(f,d1,d2,lower=FALSE))
  add("pchisq", c(f,d1,0,0), pchisq(f,d1,lower=FALSE))
  y <- rexp(1, 0.01); a <- rexp(1,0.05)+0.01
  add("pgamma", c(y,a,1,1), pgamma(y,a,log=TRUE)); add("pgamma", c(y,a,0,1), pgamma(y,a,lower=FALSE,log=TRUE))
  lq <- -rexp(1,0.1); add("qgamma", c(lq,a,1,1), qgamma(lq,a,log=TRUE))
  z <- rnorm(1)*10; add("pnorm", c(z,1,1), pnorm(z,log=TRUE)); add("pnorm", c(z,0,1), pnorm(z,lower=FALSE,log=TRUE))
  ln <- -rexp(1,0.01); add("qnorm", c(ln,1,1), qnorm(ln,log=TRUE)); add("qnorm", c(exp(ln*1e-2),1,0), qnorm(exp(ln*1e-2)))
  k <- rpois(1, 30); mu <- rexp(1,0.03); sz <- rexp(1, 0.2)+0.01
  add("dnbinom", c(k, sz, mu), dnbinom(k, size=sz, mu=mu))
  add("dbinom", c(k, k+rpois(1,20), runif(1)), 0)
  w <- rexp(1, 0.1)+1e-3
  add("digamma", w, digamma(w)); add("trigamma", w, trigamma(w)); add("psigamma2", w, psigamma(w,2))
  add("lgamma", w, lgamma(w))
  bb <- rexp(2, 0.05)+0.1; xx <- runif(1)
  add("pbeta", c(xx, bb), pbeta(xx, bb[1], bb[2]))
}
# fix dbinom lines
writeLines(out, "rmath_cases.tsv")
