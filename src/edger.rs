//! edgeR 4.0.16 as getDiffExpression.pl runs it, without R:
//!
//! ```r
//! countData <- read.delim(counts, row.names=1); colData <- read.delim(groups)
//! y <- DGEList(countData, samples=colData, group=colData$Treatment)
//! y <- calcNormFactors(y)                    # or lib.size/norm.factors from -norm
//! # replicates:     design <- model.matrix(~Treatment); y <- estimateDisp(y, design)
//! # no replicates:  y$common.dispersion <- 0.05
//! et <- exactTest(y); res <- topTags(et, Inf)
//! # batch:  design <- model.matrix(~Batch+Treatment); y <- estimateDisp(y, design)
//! #         fit <- glmQLFit(y, design); res <- topTags(glmQLFTest(fit, ncol(design)), Inf)
//! write.table(data.frame(Gene=rownames(res$table), res$table), sep="\t", row.names=FALSE)
//! write("Dispersion = ", stderr()); write(y$common.dispersion, stderr())
//! ```
//!
//! Ported from edgeR's R and C++ sources with their order of floating-point
//! operations: TMM (calcNormFactors), mglmOneGroup / mglmOneWay /
//! mglmLevenberg (with the reference LAPACK routines they call: dgeqr2,
//! dorm2r, dtrtrs, dpotrf2, dpotrs, dgetrf2, dgetrs, dsytf2), the
//! Cox-Reid adjusted profile likelihood, maximizeInterpolant (fmm spline),
//! locfit degree 0 (the trend in WLEB), squeezeVar with an abundance
//! covariate (limma.rs), estimateDisp, q2qnbinom + exactTestDoubleTail /
//! exactTestBetaApprox / binomTest, glmQLFit (legacy) + glmQLFTest with the
//! Poisson bound, and topTags. R's long-double sums and means are emulated
//! exactly (rmath::LSum).

#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use crate::limma::{self, dnrm2, dqrdc2, factor_levels, model_matrix, r_quantile7, squeeze_var};
use crate::rfmt::{p_adjust_bh, r_num, r_num_digits};
use crate::rmath::{self, LSum, Ld, c_lgamma, rmean, rsum};
use rayon::prelude::*;

// ------------------------------------------------------------ constants

struct K {
    low_value: f64,
    log_low_value: f64,
    one_millionth: f64,
    supremely_low: f64,
    ridiculously_low: f64,
    ln2: f64,
    ln_million: f64,
}

fn k() -> &'static K {
    static C: std::sync::OnceLock<K> = std::sync::OnceLock::new();
    C.get_or_init(|| {
        let low_value = c_pow(10.0, -10.0);
        K {
            low_value,
            log_low_value: low_value.ln(),
            one_millionth: c_pow(10.0, -6.0),
            supremely_low: c_pow(10.0, -13.0),
            ridiculously_low: c_pow(10.0, -100.0),
            ln2: 2f64.ln(),
            ln_million: 1000000f64.ln(),
        }
    })
}

/// R's x^y for doubles (R_POW)
fn r_pow(x: f64, y: f64) -> f64 {
    if y == 2.0 {
        return x * x;
    }
    if x == 1.0 || y == 0.0 {
        return 1.0;
    }
    c_pow(x, y)
}

/// the C library's pow; black_box keeps LLVM from rewriting pow(2, y) as
/// exp2(y) or pow(x, 0.5) as sqrt(x), which can differ in the last bit
fn c_pow(x: f64, y: f64) -> f64 {
    std::hint::black_box(x).powf(std::hint::black_box(y))
}

// ------------------------------------------------------------ BLAS/LAPACK

/// dpotrf2 (upper) on the n x n matrix at a[off..] with leading dimension lda
fn dpotrf2(a: &mut [f64], off: usize, lda: usize, n: usize) -> bool {
    if n == 0 {
        return true;
    }
    if n == 1 {
        let v = a[off];
        if v <= 0.0 || v.is_nan() {
            return false;
        }
        a[off] = v.sqrt();
        return true;
    }
    let n1 = n / 2;
    let n2 = n - n1;
    if !dpotrf2(a, off, lda, n1) {
        return false;
    }
    // dtrsm('L','U','T','N', n1, n2, one, A11, A12)
    let b = off + n1 * lda;
    for j in 0..n2 {
        for i in 0..n1 {
            let mut temp = a[b + i + j * lda];
            for kk in 0..i {
                temp -= a[off + kk + i * lda] * a[b + kk + j * lda];
            }
            temp /= a[off + i + i * lda];
            a[b + i + j * lda] = temp;
        }
    }
    // dsyrk('U','T', n2, n1, -one, A12, one, A22)
    let c = off + n1 + n1 * lda;
    for j in 0..n2 {
        for i in 0..=j {
            let mut temp = 0.0;
            for l in 0..n1 {
                temp += a[b + l + i * lda] * a[b + l + j * lda];
            }
            a[c + i + j * lda] = -temp + a[c + i + j * lda];
        }
    }
    dpotrf2(a, c, lda, n2)
}

/// dpotrs (upper, one right-hand side)
fn dpotrs(a: &[f64], n: usize, b: &mut [f64]) {
    // dtrsm('L','U','T','N')
    for i in 0..n {
        let mut temp = b[i];
        for kk in 0..i {
            temp -= a[kk + i * n] * b[kk];
        }
        temp /= a[i + i * n];
        b[i] = temp;
    }
    // dtrsm('L','U','N','N')
    for kk in (0..n).rev() {
        if b[kk] != 0.0 {
            b[kk] /= a[kk + kk * n];
            let bk = b[kk];
            for i in 0..kk {
                b[i] -= bk * a[i + kk * n];
            }
        }
    }
}

fn idamax(n: usize, x: impl Fn(usize) -> f64) -> usize {
    let mut best = 0;
    let mut m = x(0).abs();
    for i in 1..n {
        let v = x(i).abs();
        if v > m {
            m = v;
            best = i;
        }
    }
    best
}

/// dsytf2 (upper) on the n x n column-major a; returns false on info < 0
/// (never), leaves the block-diagonal D on the diagonal
fn dsytf2_upper(a: &mut [f64], n: usize) {
    let alpha = (1.0 + 17f64.sqrt()) / 8.0;
    let at = |i: usize, j: usize| i + j * n;
    let mut kk = n as isize; // 1-based k
    while kk >= 1 {
        let k1 = kk as usize; // 1-based
        let kc = k1 - 1;
        let mut kstep = 1;
        let absakk = a[at(kc, kc)].abs();
        let (imax, colmax) = if k1 > 1 {
            let im = idamax(k1 - 1, |i| a[at(i, kc)]);
            (im, a[at(im, kc)].abs())
        } else {
            (0, 0.0)
        };
        if !(absakk.max(colmax) == 0.0 || absakk.is_nan()) {
            let kp; // 0-based
            if absakk >= alpha * colmax {
                kp = kc;
            } else {
                // jmax = imax + idamax(k-imax, A(imax, imax+1), lda)
                let cnt = kc - imax; // k - imax (1-based) = kc+1-(imax+1)
                let jm = imax + 1 + idamax(cnt, |t| a[at(imax, imax + 1 + t)]);
                let mut rowmax = a[at(imax, jm)].abs();
                if imax > 0 {
                    let jm2 = idamax(imax, |i| a[at(i, imax)]);
                    rowmax = rowmax.max(a[at(jm2, imax)].abs());
                }
                if absakk >= alpha * colmax * (colmax / rowmax) {
                    kp = kc;
                } else if a[at(imax, imax)].abs() >= alpha * rowmax {
                    kp = imax;
                } else {
                    kp = imax;
                    kstep = 2;
                }
            }
            let kkc = kc + 1 - kstep; // kk (0-based)
            if kp != kkc {
                for i in 0..kp {
                    a.swap(at(i, kkc), at(i, kp));
                }
                // dswap(kk-kp-1, A(kp+1,kk), 1, A(kp,kp+1), lda)
                for t in 0..(kkc - kp).saturating_sub(1) {
                    a.swap(at(kp + 1 + t, kkc), at(kp, kp + 1 + t));
                }
                a.swap(at(kkc, kkc), at(kp, kp));
                if kstep == 2 {
                    a.swap(at(kc - 1, kc), at(kp, kc));
                }
            }
            if kstep == 1 {
                let r1 = 1.0 / a[at(kc, kc)];
                // dsyr(U, k-1, -r1, A(1,k), 1, A)
                let al = -r1;
                for j in 0..kc {
                    let xj = a[at(j, kc)];
                    if xj != 0.0 {
                        let temp = al * xj;
                        for i in 0..=j {
                            a[at(i, j)] += a[at(i, kc)] * temp;
                        }
                    }
                }
                for i in 0..kc {
                    a[at(i, kc)] *= r1;
                }
            } else if k1 > 2 {
                let mut d12 = a[at(kc - 1, kc)];
                let d22 = a[at(kc - 1, kc - 1)] / d12;
                let d11 = a[at(kc, kc)] / d12;
                let t = 1.0 / (d11 * d22 - 1.0);
                d12 = t / d12;
                for j in (0..kc - 1).rev() {
                    let wkm1 = d12 * (d11 * a[at(j, kc - 1)] - a[at(j, kc)]);
                    let wk = d12 * (d22 * a[at(j, kc)] - a[at(j, kc - 1)]);
                    for i in (0..=j).rev() {
                        a[at(i, j)] = a[at(i, j)] - a[at(i, kc)] * wk - a[at(i, kc - 1)] * wkm1;
                    }
                    a[at(j, kc)] = wk;
                    a[at(j, kc - 1)] = wkm1;
                }
            }
        }
        kk -= kstep as isize;
    }
}

/// dlapy2
fn dlapy2(x: f64, y: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if y.is_nan() {
        return y;
    }
    let xa = x.abs();
    let ya = y.abs();
    let w = xa.max(ya);
    let z = xa.min(ya);
    if z == 0.0 || w > f64::MAX {
        w
    } else {
        let q = z / w;
        w * (1.0 + q * q).sqrt()
    }
}

/// dlarf('Left', m, ncol, v, tau, C) on the column-major block of c starting
/// at c0 with leading dimension ldc; v holds m values
fn dlarf_left(m: usize, ncol: usize, v: &[f64], tau: f64, c: &mut [f64], c0: usize, ldc: usize) {
    if tau == 0.0 {
        return;
    }
    let mut lastv = m;
    while lastv > 0 && v[lastv - 1] == 0.0 {
        lastv -= 1;
    }
    if lastv == 0 {
        return;
    }
    // iladlc(lastv, ncol, C)
    let cz = |i: usize, j: usize| c[c0 + i + j * ldc];
    let lastc = if ncol == 0 {
        0
    } else if cz(0, ncol - 1) != 0.0 || cz(lastv - 1, ncol - 1) != 0.0 {
        ncol
    } else {
        let mut lc = 0;
        'o: for j in (0..ncol).rev() {
            for i in 0..lastv {
                if cz(i, j) != 0.0 {
                    lc = j + 1;
                    break 'o;
                }
            }
        }
        lc
    };
    if lastc == 0 {
        return;
    }
    // work = C^T v (dgemv T, beta = 0)
    let mut work = vec![0.0; lastc];
    for j in 0..lastc {
        let mut temp = 0.0;
        for i in 0..lastv {
            temp += c[c0 + i + j * ldc] * v[i];
        }
        work[j] += temp;
    }
    // dger(lastv, lastc, -tau, v, work, C)
    for j in 0..lastc {
        if work[j] != 0.0 {
            let temp = -tau * work[j];
            for i in 0..lastv {
                c[c0 + i + j * ldc] += v[i] * temp;
            }
        }
    }
}

/// Householder QR (dgeqrf for small matrices = dgeqr2): a is m x n
/// column-major, returns tau
fn dgeqr2(a: &mut [f64], m: usize, n: usize) -> Vec<f64> {
    let kmax = m.min(n);
    let mut tau = vec![0.0; kmax];
    for i in 0..kmax {
        // dlarfg(m-i, A(i,i), A(i+1,i))
        let len = m - i;
        let ii = i + i * m;
        let t = if len <= 1 {
            0.0
        } else {
            let xnorm = dnrm2(&a[ii + 1..ii + len]);
            if xnorm == 0.0 {
                0.0
            } else {
                let alpha = a[ii];
                let beta = -dlapy2(alpha, xnorm).copysign(alpha);
                let t = (beta - alpha) / beta;
                let sc = 1.0 / (alpha - beta);
                for v in &mut a[ii + 1..ii + len] {
                    *v *= sc;
                }
                a[ii] = beta;
                t
            }
        };
        tau[i] = t;
        if i + 1 < n {
            let aii = a[ii];
            a[ii] = 1.0;
            let v: Vec<f64> = a[ii..ii + len].to_vec();
            dlarf_left(len, n - i - 1, &v, t, a, i + (i + 1) * m, m);
            a[ii] = aii;
        }
    }
    tau
}

/// dorm2r('L','T') applying Q^T from dgeqr2 to the vector c (length m)
fn dorm2r_lt(a: &[f64], m: usize, kk: usize, tau: &[f64], c: &mut [f64]) {
    for i in 0..kk {
        let len = m - i;
        let ii = i + i * m;
        let mut v: Vec<f64> = a[ii..ii + len].to_vec();
        v[0] = 1.0;
        dlarf_left(len, 1, &v, tau[i], c, i, m);
    }
}

/// LU with partial pivoting (dgetrf2, recursive) of the n x n a; ipiv 0-based
fn dgetrf2(
    a: &mut [f64],
    lda: usize,
    r0: usize,
    c0: usize,
    m: usize,
    n: usize,
    ipiv: &mut [usize],
) {
    let at = |i: usize, j: usize| (r0 + i) + (c0 + j) * lda;
    if m == 0 || n == 0 {
        return;
    }
    if m == 1 {
        ipiv[0] = 0;
        return;
    }
    if n == 1 {
        let i = idamax(m, |t| a[at(t, 0)]);
        ipiv[0] = i;
        if a[at(i, 0)] != 0.0 {
            if i != 0 {
                a.swap(at(0, 0), at(i, 0));
            }
            let piv = a[at(0, 0)];
            if piv.abs() >= f64::MIN_POSITIVE {
                let r = 1.0 / piv;
                for t in 1..m {
                    a[at(t, 0)] *= r;
                }
            } else {
                for t in 1..m {
                    a[at(t, 0)] /= piv;
                }
            }
        }
        return;
    }
    let n1 = m.min(n) / 2;
    let n2 = n - n1;
    dgetrf2(a, lda, r0, c0, m, n1, &mut ipiv[..n1]);
    // dlaswp(n2, A(1,n1+1), 1..n1)
    for i in 0..n1 {
        let ip = ipiv[i];
        if ip != i {
            for j in 0..n2 {
                a.swap(at(i, n1 + j), at(ip, n1 + j));
            }
        }
    }
    // dtrsm('L','L','N','U', n1, n2, A, A12)
    for j in 0..n2 {
        for kk in 0..n1 {
            let bk = a[at(kk, n1 + j)];
            if bk != 0.0 {
                for i in kk + 1..n1 {
                    a[at(i, n1 + j)] -= bk * a[at(i, kk)];
                }
            }
        }
    }
    // dgemm: A22 -= A21 * A12
    for j in 0..n2 {
        for l in 0..n1 {
            let temp = -a[at(l, n1 + j)];
            for i in 0..m - n1 {
                a[at(n1 + i, n1 + j)] += temp * a[at(n1 + i, l)];
            }
        }
    }
    dgetrf2(a, lda, r0 + n1, c0 + n1, m - n1, n2, &mut ipiv[n1..]);
    for i in n1..m.min(n) {
        ipiv[i] += n1;
    }
    // dlaswp(n1, A(1,1), n1+1..min(m,n))
    for i in n1..m.min(n) {
        let ip = ipiv[i];
        if ip != i {
            for j in 0..n1 {
                a.swap(at(i, j), at(ip, j));
            }
        }
    }
}

/// dgetrs('N') for one right-hand side
fn dgetrs(lu: &[f64], n: usize, ipiv: &[usize], b: &mut [f64]) {
    for i in 0..n {
        let ip = ipiv[i];
        if ip != i {
            b.swap(i, ip);
        }
    }
    for kk in 0..n {
        if b[kk] != 0.0 {
            let bk = b[kk];
            for i in kk + 1..n {
                b[i] -= bk * lu[i + kk * n];
            }
        }
    }
    for kk in (0..n).rev() {
        if b[kk] != 0.0 {
            b[kk] /= lu[kk + kk * n];
            let bk = b[kk];
            for i in 0..kk {
                b[i] -= bk * lu[i + kk * n];
            }
        }
    }
}

// ------------------------------------------------------------ deviance

fn unit_nb_dev(y: f64, mu: f64, phi: f64) -> f64 {
    let y = y + 1e-8;
    let mu = mu + 1e-8;
    if phi < 1e-4 {
        let resid = y - mu;
        // 2/3 is integer division in the C source
        2.0 * (y * (y / mu).ln()
            - resid
            - 0.5 * resid * resid * phi * (1.0 + phi * (0.0 * resid - y)))
    } else {
        let product = mu * phi;
        if product > 1e6 {
            2.0 * ((y - mu) / mu - (y / mu).ln()) * mu / (1.0 + product)
        } else {
            let invphi = 1.0 / phi;
            2.0 * (y * (y / mu).ln() + (y + invphi) * ((mu + invphi) / (y + invphi)).ln())
        }
    }
}

fn nb_deviance(y: &[f64], mu: &[f64], phi: f64) -> f64 {
    let mut d = 0.0;
    for i in 0..y.len() {
        d += unit_nb_dev(y[i], mu[i], phi);
    }
    d
}

// ------------------------------------------------------------ one group

/// glm_one_group (weights 1); start NaN = NA
fn glm_one_group(y: &[f64], off: &[f64], disp: f64, maxit: usize, tol: f64, start: f64) -> f64 {
    let lv = k().low_value;
    let mut nonzero = false;
    let mut beta = start;
    if start.is_nan() {
        beta = 0.0;
        let mut tot = 0.0;
        for j in 0..y.len() {
            if y[j] > lv {
                beta += y[j] / off[j].exp() * 1.0;
                nonzero = true;
            }
            tot += 1.0;
        }
        beta = (beta / tot).ln();
    } else {
        nonzero = y.iter().any(|&v| v > lv);
    }
    if !nonzero {
        return f64::NEG_INFINITY;
    }
    for _ in 0..maxit {
        let mut dl = 0.0;
        let mut info = 0.0;
        for j in 0..y.len() {
            let mu = (beta + off[j]).exp();
            let den = 1.0 + mu * disp;
            dl += (y[j] - mu) / den * 1.0;
            info += mu / den * 1.0;
        }
        let step = dl / info;
        beta += step;
        if step.abs() < tol {
            break;
        }
    }
    beta
}

/// fit_one_group: the Poisson shortcut when the dispersion is zero
fn fit_one_group(y: &[f64], off: &[f64], disp: f64, maxit: usize, tol: f64, start: f64) -> f64 {
    if disp == 0.0 {
        let mut sum_lib = 0.0;
        for &o in off {
            sum_lib += o.exp();
        }
        let mut sc = 0.0;
        for &v in y {
            sc += v;
        }
        if sc == 0.0 {
            f64::NEG_INFINITY
        } else {
            (sc / sum_lib).ln()
        }
    } else {
        glm_one_group(y, off, disp, maxit, tol, start)
    }
}

/// add_prior (logged in and out): (adjusted priors, adjusted log offsets)
fn add_prior(off: &[f64], prior: f64) -> (Vec<f64>, Vec<f64>) {
    let n = off.len();
    let libs: Vec<f64> = off.iter().map(|o| o.exp()).collect();
    let mut s = 0.0;
    for &l in &libs {
        s += l;
    }
    let ave = s / n as f64;
    let ap: Vec<f64> = libs.iter().map(|&l| prior * l / ave).collect();
    let ao: Vec<f64> = (0..n).map(|i| (libs[i] + 2.0 * ap[i]).ln()).collect();
    (ap, ao)
}

/// aveLogCPM(y, lib.size, prior.count = 2, dispersion)
fn ave_log_cpm(counts: &[Vec<f64>], lib: &[f64], disp: f64) -> Vec<f64> {
    let off: Vec<f64> = lib.iter().map(|l| l.ln()).collect();
    let (ap, ao) = add_prior(&off, 2.0);
    let kc = k();
    counts
        .par_iter()
        .map(|row| {
            let y: Vec<f64> = row.iter().zip(&ap).map(|(a, b)| a + b).collect();
            let b = glm_one_group(&y, &ao, disp, 50, 1e-10, f64::NAN);
            (b + kc.ln_million) / kc.ln2
        })
        .collect()
}

// ------------------------------------------------------------ GLM fits

#[derive(Clone)]
struct Design {
    x: Vec<f64>,
    n: usize,
    p: usize,
}

impl Design {
    fn col(&self, j: usize) -> &[f64] {
        &self.x[j * self.n..(j + 1) * self.n]
    }
    fn rows(&self, keep: &[bool]) -> Design {
        let n = keep.iter().filter(|&&b| b).count();
        let mut x = Vec::with_capacity(n * self.p);
        for j in 0..self.p {
            for i in 0..self.n {
                if keep[i] {
                    x.push(self.x[i + j * self.n]);
                }
            }
        }
        Design { x, n, p: self.p }
    }
    fn cols(&self, which: &[usize]) -> Design {
        let mut x = Vec::with_capacity(self.n * which.len());
        for &j in which {
            x.extend_from_slice(self.col(j));
        }
        Design {
            x,
            n: self.n,
            p: which.len(),
        }
    }
    fn rank(&self) -> usize {
        dqrdc2(self.x.clone(), self.n, self.p, 1e-7).rank
    }
}

enum Kind {
    OneWay {
        group: Vec<usize>,
        nlev: usize,
        /// designunique and its LU when it is not the identity layout
        du: Option<(Vec<f64>, Vec<f64>, Vec<usize>)>,
    },
    Lev {
        qr: Vec<f64>,
        tau: Vec<f64>,
    },
}

struct Model {
    d: Design,
    kind: Kind,
}

struct Fit {
    beta: Vec<f64>,
    mu: Vec<f64>,
    dev: f64,
}

/// designAsFactor: the group of each library, the number of levels
fn design_as_factor(d: &Design) -> (Vec<usize>, usize) {
    let z = (1f64.exp() + std::f64::consts::PI) / 5.0;
    let pw: Vec<f64> = (0..d.p).map(|j| r_pow(z, j as f64)).collect();
    let vals: Vec<f64> = (0..d.n)
        .map(|i| {
            let mut s = LSum::new();
            for j in 0..d.p {
                s.add(d.x[i + j * d.n] * pw[j]);
            }
            s.div(d.p as f64)
        })
        .collect();
    let mut u = vals.clone();
    u.sort_by(|a, b| a.partial_cmp(b).unwrap());
    u.dedup();
    let g = vals
        .iter()
        .map(|v| u.iter().position(|w| w == v).unwrap())
        .collect();
    (g, u.len())
}

impl Model {
    fn new(d: Design) -> Result<Model, String> {
        if d.rank() < d.p {
            return Err("Design matrix not of full rank".into());
        }
        let (group, nlev) = design_as_factor(&d);
        let kind = if nlev == d.p {
            let first: Vec<usize> = (0..nlev)
                .map(|g| group.iter().position(|&x| x == g).unwrap())
                .collect();
            let mut du = vec![0.0; nlev * d.p];
            for g in 0..nlev {
                for j in 0..d.p {
                    du[g + j * nlev] = d.x[first[g] + j * d.n];
                }
            }
            let ones = du.iter().filter(|&&v| v == 1.0).count();
            let zeros = du.iter().filter(|&&v| v == 0.0).count();
            let du = if ones == nlev && zeros == (nlev - 1) * nlev {
                None
            } else {
                let mut lu = du.clone();
                let mut ipiv = vec![0usize; nlev];
                dgetrf2(&mut lu, nlev, 0, 0, nlev, nlev, &mut ipiv);
                Some((du, lu, ipiv))
            };
            Kind::OneWay { group, nlev, du }
        } else {
            let mut qr = d.x.clone();
            let tau = dgeqr2(&mut qr, d.n, d.p);
            Kind::Lev { qr, tau }
        };
        Ok(Model { d, kind })
    }

    /// glmFit's fit (prior.count = 0) of one gene
    fn fit(&self, y: &[f64], off: &[f64], disp: f64, start: Option<&[f64]>) -> Fit {
        match &self.kind {
            Kind::OneWay { group, nlev, du } => {
                let ng = *nlev;
                let st: Option<Vec<f64>> = start.map(|s| match du {
                    Some((du, _, _)) => (0..ng)
                        .map(|g| {
                            let mut v = 0.0;
                            for l in 0..self.d.p {
                                v += s[l] * du[g + l * ng];
                            }
                            v
                        })
                        .collect(),
                    None => s.to_vec(),
                });
                let mut beta = vec![0.0; ng];
                let mut yy = Vec::new();
                let mut oo = Vec::new();
                for g in 0..ng {
                    yy.clear();
                    oo.clear();
                    for j in 0..y.len() {
                        if group[j] == g {
                            yy.push(y[j]);
                            oo.push(off[j]);
                        }
                    }
                    let s0 = st.as_ref().map(|s| s[g]).unwrap_or(f64::NAN);
                    beta[g] = fit_one_group(&yy, &oo, disp, 50, 1e-10, s0);
                }
                for b in beta.iter_mut() {
                    // pmax(beta, -1e8)
                    if !b.is_nan() && *b < -1e8 {
                        *b = -1e8;
                    }
                }
                let mu: Vec<f64> = (0..y.len())
                    .map(|j| (off[j] + beta[group[j]]).exp())
                    .collect();
                if let Some((_, lu, ipiv)) = du {
                    dgetrs(lu, ng, ipiv, &mut beta);
                }
                let dev = nb_deviance(y, &mu, disp);
                Fit { beta, mu, dev }
            }
            Kind::Lev { qr, tau } => {
                let beta = match start {
                    Some(s) => s.to_vec(),
                    None => self.lev_start(qr, tau, y, off, disp),
                };
                self.levenberg(y, off, disp, beta, 250, 1e-6)
            }
        }
    }

    fn lev_start(&self, qr: &[f64], tau: &[f64], y: &[f64], off: &[f64], disp: f64) -> Vec<f64> {
        let (n, p) = (self.d.n, self.d.p);
        let mut sw = 0.0;
        let mut se = 0.0;
        for lib in 0..n {
            let cur_n = off[lib].exp();
            let cw = 1.0 * cur_n / (1.0 + disp * cur_n);
            se += y[lib] * cw / cur_n;
            sw += cw;
        }
        let c = (se / sw).ln();
        let mut eff = vec![c * 1.0; n];
        dorm2r_lt(qr, n, p.min(n), tau, &mut eff);
        // dtrtrs('U','N','N')
        for kk in (0..p).rev() {
            if eff[kk] != 0.0 {
                eff[kk] /= qr[kk + kk * n];
                let bk = eff[kk];
                for i in 0..kk {
                    eff[i] -= bk * qr[i + kk * n];
                }
            }
        }
        eff.truncate(p);
        eff
    }

    fn autofill(&self, beta: &[f64], off: &[f64], mu: &mut [f64]) {
        let n = self.d.n;
        mu.copy_from_slice(off);
        for j in 0..self.d.p {
            let temp = 1.0 * beta[j];
            let c = self.d.col(j);
            for i in 0..n {
                mu[i] += temp * c[i];
            }
        }
        for m in mu.iter_mut() {
            *m = m.exp();
        }
    }

    /// glm_levenberg::fit
    fn levenberg(
        &self,
        y: &[f64],
        off: &[f64],
        disp: f64,
        mut beta: Vec<f64>,
        maxit: usize,
        tol: f64,
    ) -> Fit {
        let kc = k();
        let (n, p) = (self.d.n, self.d.p);
        let mut ymax = 0.0;
        for &c in y {
            if c > ymax {
                ymax = c;
            }
        }
        let mut mu = vec![0.0; n];
        if ymax < kc.low_value {
            return Fit {
                beta: vec![f64::NAN; p],
                mu,
                dev: 0.0,
            };
        }
        self.autofill(&beta, off, &mut mu);
        let mut dev = nb_deviance(y, &mu, disp);
        if p == 0 {
            return Fit { beta, mu, dev };
        }
        let mut ww = vec![0.0; n];
        let mut deriv = vec![0.0; n];
        let mut xtwx = vec![0.0; p * p];
        let mut xc = vec![0.0; p * p];
        let mut dl = vec![0.0; p];
        let mut dbeta = vec![0.0; p];
        let mut beta_new = vec![0.0; p];
        let mut mu_new = vec![0.0; n];
        let mut max_info = -1.0;
        let mut lambda = 0.0;
        let mut iter = 0;
        let mut failed = false;
        loop {
            iter += 1;
            if iter > maxit {
                break;
            }
            for lib in 0..n {
                let m = mu[lib];
                let den = 1.0 + m * disp;
                ww[lib] = m / den * 1.0;
                deriv[lib] = (y[lib] - m) / den * 1.0;
            }
            compute_xtwx(&self.d, &ww, &mut xtwx);
            for c in 0..p {
                let col = self.d.col(c);
                let mut s = 0.0;
                for i in 0..n {
                    s += deriv[i] * col[i];
                }
                dl[c] = s;
                let v = xtwx[c * p + c];
                if v > max_info {
                    max_info = v;
                }
            }
            if iter == 1 {
                lambda = max_info * kc.one_millionth;
                if lambda < kc.supremely_low {
                    lambda = kc.supremely_low;
                }
            }
            let mut lev = 0;
            let mut low_dev = false;
            loop {
                lev += 1;
                loop {
                    for col in 0..p {
                        for r in 0..=col {
                            xc[col * p + r] = xtwx[col * p + r];
                        }
                        xc[col * p + col] += lambda;
                    }
                    if dpotrf2(&mut xc, 0, p, p) {
                        break;
                    }
                    lambda *= 10.0;
                    if lambda <= 0.0 {
                        lambda = kc.ridiculously_low;
                    }
                }
                dbeta.copy_from_slice(&dl);
                dpotrs(&xc, p, &mut dbeta);
                for c in 0..p {
                    beta_new[c] = beta[c] + dbeta[c];
                }
                self.autofill(&beta_new, off, &mut mu_new);
                let dev_new = nb_deviance(y, &mu_new, disp);
                if dev_new / ymax < kc.supremely_low {
                    low_dev = true;
                }
                if dev_new <= dev || low_dev {
                    beta.copy_from_slice(&beta_new);
                    mu.copy_from_slice(&mu_new);
                    dev = dev_new;
                    break;
                }
                lambda *= 2.0;
                if lambda <= 0.0 {
                    lambda = kc.ridiculously_low;
                }
                if lambda / max_info > 1.0 / kc.supremely_low {
                    failed = true;
                    break;
                }
            }
            if failed || low_dev {
                break;
            }
            let mut divergence = 0.0;
            for c in 0..p {
                divergence += dl[c] * dbeta[c];
            }
            if divergence < tol {
                break;
            }
            if lev == 1 {
                lambda /= 10.0;
            }
        }
        Fit { beta, mu, dev }
    }
}

/// compute_xtwx: the upper triangle, column-major
fn compute_xtwx(d: &Design, w: &[f64], out: &mut [f64]) {
    let p = d.p;
    for c1 in 0..p {
        let x1 = d.col(c1);
        for c2 in 0..=c1 {
            let x2 = d.col(c2);
            let mut s = 0.0;
            for lib in 0..d.n {
                s += x1[lib] * x2[lib] * w[lib];
            }
            out[c1 * p + c2] = s;
        }
    }
}

/// glmFit(y, design, dispersion, offset, prior.count) for one gene:
/// (coefficients, unshrunk coefficients, fitted, deviance)
struct GFit {
    coef: Vec<f64>,
    unshrunk: Vec<f64>,
    mu: Vec<f64>,
    dev: f64,
}

struct PriorAdj {
    ap: Vec<f64>,
    ao: Vec<f64>,
}

fn glm_fit_gene(
    m: &Model,
    y: &[f64],
    off: &[f64],
    disp: f64,
    pa: Option<&PriorAdj>,
    start: Option<&[f64]>,
) -> GFit {
    let f = m.fit(y, off, disp, start);
    match pa {
        None => GFit {
            coef: f.beta.clone(),
            unshrunk: f.beta,
            mu: f.mu,
            dev: f.dev,
        },
        Some(pa) => {
            // predFC: addPriorCount then glmFit(prior.count = 0), /log(2)*log(2)
            let ln2 = k().ln2;
            let y2: Vec<f64> = y.iter().zip(&pa.ap).map(|(a, b)| a + b).collect();
            let g = m.fit(&y2, &pa.ao, disp, None);
            GFit {
                coef: g.beta.iter().map(|b| b / ln2 * ln2).collect(),
                unshrunk: f.beta,
                mu: f.mu,
                dev: f.dev,
            }
        }
    }
}

/// compute_apl for one gene (weights 1, adjust = TRUE)
fn compute_apl(y: &[f64], mu: &[f64], disp: f64, d: &Design) -> f64 {
    let n = y.len();
    let mut sum = 0.0;
    let mut ww = vec![0.0; n];
    for lib in 0..n {
        let cm = mu[lib];
        if cm == 0.0 {
            ww[lib] = 0.0;
            continue;
        }
        let curmu = cm * 1.0;
        let cury = y[lib] * 1.0;
        let curd = disp / 1.0;
        let ll = if curd > 0.0 {
            let r = 1.0 / curd;
            let logmur = (curmu + r).ln();
            cury * curmu.ln() - cury * logmur + r * r.ln() - r * logmur + c_lgamma(cury + r)
                - c_lgamma(cury + 1.0)
                - c_lgamma(r)
        } else {
            cury * curmu.ln() - curmu - c_lgamma(cury + 1.0)
        };
        sum += ll;
        sum += 1f64.ln();
        ww[lib] = curmu / (1.0 + curd * curmu);
    }
    let adj = if d.p == 1 {
        let mut s = 0.0;
        for &w in &ww {
            s += w;
        }
        s.abs().ln() / 2.0
    } else {
        let p = d.p;
        let mut a = vec![0.0; p * p];
        compute_xtwx(d, &ww, &mut a);
        dsytf2_upper(&mut a, p);
        let kc = k();
        let mut s = 0.0;
        for i in 0..p {
            let v = a[i * p + i];
            if v < kc.low_value || !v.is_finite() {
                s += kc.log_low_value;
            } else {
                s += v.ln();
            }
        }
        s * 0.5
    };
    sum - adj
}

// ------------------------------------------------------------ interpolation

fn fmm_spline(x: &[f64], y: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = x.len();
    // 1-based arrays as in the C source
    let mut b = vec![0.0; n + 1];
    let mut c = vec![0.0; n + 1];
    let mut d = vec![0.0; n + 1];
    let x1 = |i: usize| x[i - 1];
    let y1 = |i: usize| y[i - 1];
    if n < 3 {
        let t = y1(2) - y1(1);
        b[1] = t / (x1(2) - x1(1));
        b[2] = b[1];
        return (b[1..].to_vec(), c[1..].to_vec(), d[1..].to_vec());
    }
    let nm1 = n - 1;
    d[1] = x1(2) - x1(1);
    c[2] = (y1(2) - y1(1)) / d[1];
    for i in 2..n {
        d[i] = x1(i + 1) - x1(i);
        b[i] = 2.0 * (d[i - 1] + d[i]);
        c[i + 1] = (y1(i + 1) - y1(i)) / d[i];
        c[i] = c[i + 1] - c[i];
    }
    b[1] = -d[1];
    b[n] = -d[nm1];
    c[1] = 0.0;
    c[n] = 0.0;
    if n > 3 {
        c[1] = c[3] / (x1(4) - x1(2)) - c[2] / (x1(3) - x1(1));
        c[n] = c[nm1] / (x1(n) - x1(n - 2)) - c[n - 2] / (x1(nm1) - x1(n - 3));
        c[1] = c[1] * d[1] * d[1] / (x1(4) - x1(1));
        c[n] = -c[n] * d[nm1] * d[nm1] / (x1(n) - x1(n - 3));
    }
    for i in 2..=n {
        let t = d[i - 1] / b[i - 1];
        b[i] -= t * d[i - 1];
        c[i] -= t * c[i - 1];
    }
    c[n] /= b[n];
    for i in (1..=nm1).rev() {
        c[i] = (c[i] - d[i] * c[i + 1]) / b[i];
    }
    b[n] = (y1(n) - y1(n - 1)) / d[n - 1] + d[n - 1] * (c[n - 1] + 2.0 * c[n]);
    for i in 1..=nm1 {
        b[i] = (y1(i + 1) - y1(i)) / d[i] - d[i] * (c[i + 1] + 2.0 * c[i]);
        d[i] = (c[i + 1] - c[i]) / d[i];
        c[i] *= 3.0;
    }
    c[n] *= 3.0;
    d[n] = d[nm1];
    (b[1..].to_vec(), c[1..].to_vec(), d[1..].to_vec())
}

fn quad_solver(a: f64, b: f64, c: f64) -> Option<f64> {
    let back = b * b - 4.0 * a * c;
    if back < 0.0 {
        return None;
    }
    let front = -b / (2.0 * a);
    let back = back.sqrt() / (2.0 * a);
    Some(front - back)
}

/// interpolator::find_max
fn maximize_interpolant(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len();
    let mut maxed = -1.0;
    let mut at: isize = -1;
    for i in 0..n {
        if at < 0 || y[i] > maxed {
            maxed = y[i];
            at = i as isize;
        }
    }
    let at = at as usize;
    let mut x_max = x[at];
    let (b, c, d) = fmm_spline(x, y);
    if at > 0 {
        let (ld, lc, lb) = (d[at - 1], c[at - 1], b[at - 1]);
        if let Some(s) = quad_solver(3.0 * ld, 2.0 * lc, lb) {
            if s > 0.0 && s < x[at] - x[at - 1] {
                let temp = ((ld * s + lc) * s + lb) * s + y[at - 1];
                if temp > maxed {
                    maxed = temp;
                    x_max = s + x[at - 1];
                }
            }
        }
    }
    if at < n - 1 {
        let (rd, rc, rb) = (d[at], c[at], b[at]);
        if let Some(s) = quad_solver(3.0 * rd, 2.0 * rc, rb) {
            if s > 0.0 && s < x[at + 1] - x[at] {
                let temp = ((rd * s + rc) * s + rb) * s + y[at];
                if temp > maxed {
                    x_max = s + x[at];
                }
            }
        }
    }
    x_max
}

// ------------------------------------------------------------ locfit deg 0

/// locfit(y ~ x, weights = 1, alpha = span, deg = 0) evaluated at the data
/// (fitted()): the tree and neighbourhoods depend on x only, so they are
/// built once for all the columns.
struct Loc0 {
    /// neighbourhood (indices, tricube weights) of each vertex
    nb: Vec<(Vec<usize>, Vec<f64>)>,
    /// for each data point: the cell's vertices and (x - ll, ur - ll)
    cell: Vec<(usize, usize, f64, f64)>,
}

fn lf_weight(di: f64, h: f64) -> f64 {
    if h == 0.0 {
        return if di == 0.0 { 1.0 } else { 0.0 };
    }
    let u = (di / h).abs();
    if u > 1.0 {
        return 0.0;
    }
    let u = 1.0 - u * u * u;
    u * u * u
}

/// locfit's nbhd (as in locfit.rs): indices, weights, bandwidth
fn lf_nbhd(xd: &[f64], ord: bool, v: f64, kk: usize) -> (Vec<usize>, Vec<f64>, f64) {
    let n = xd.len();
    let mut ind = Vec::new();
    let mut wt = Vec::new();
    if kk <= n && ord {
        let x = v;
        let mut z: isize = if x <= xd[0] {
            0
        } else if x >= xd[n - 1] {
            n as isize - 1
        } else {
            let (mut l, mut r) = (0usize, n - 1);
            while r - l > 1 {
                let m = (r + l) / 2;
                if xd[m] > x {
                    r = m;
                } else {
                    l = m;
                }
            }
            if (x - xd[l]) > (xd[r] - x) {
                r as isize
            } else {
                l as isize
            }
        };
        let mut h = if kk > 0 {
            let (mut l, mut r) = (z as usize, z as usize);
            if l == 0 {
                r = kk - 1;
            }
            if r == n - 1 {
                l = n - kk;
            }
            while r - l < kk - 1 {
                if (x - xd[l - 1]) < (xd[r + 1] - x) {
                    l -= 1;
                } else {
                    r += 1;
                }
                if l == 0 {
                    r = kk - 1;
                }
                if r == n - 1 {
                    l = n - kk;
                }
            }
            let mut h = x - xd[l];
            if h < xd[r] - x {
                h = xd[r] - x;
            }
            h
        } else {
            0.0
        };
        h /= 1.0;
        if h < 0.0 {
            h = 0.0;
        }
        if xd[z as usize] > x {
            z -= 1;
        }
        let mut i = z;
        while i >= 0 {
            let w = lf_weight((x - xd[i as usize]) / 1.0, h);
            if w > 0.0 {
                ind.push(i as usize);
                wt.push(w);
            } else {
                break;
            }
            i -= 1;
        }
        for i in (z + 1) as usize..n {
            let w = lf_weight((xd[i] - x) / 1.0, h);
            if w > 0.0 {
                ind.push(i);
                wt.push(w);
            } else {
                break;
            }
        }
        return (ind, wt, h);
    }
    let di: Vec<f64> = xd.iter().map(|&x| ((x - v) / 1.0).abs()).collect();
    let h = if kk == 0 {
        0.0
    } else if kk < n {
        let mut s = di.clone();
        s.sort_by(|a, b| a.partial_cmp(b).unwrap());
        s[kk - 1]
    } else {
        let mut m: f64 = 0.0;
        for &x in &di {
            m = m.max(x);
        }
        m * ((kk as f64 / n as f64).ln() / 1.0).exp()
    };
    let h = h.max(0.0);
    for i in 0..n {
        let w = lf_weight(di[i], h);
        if w > 0.0 {
            ind.push(i);
            wt.push(w);
        }
    }
    (ind, wt, h)
}

/// the degree-0 local fit: reginit's weighted mean plus one Newton step
fn lf_mean(y: &[f64], ind: &[usize], kw: Option<&[f64]>) -> f64 {
    let wk = |k: usize| kw.map(|w| w[k]).unwrap_or(1.0);
    let (mut s0, mut s1, mut sb) = (0.0, 0.0, 0.0);
    for (kq, &i) in ind.iter().enumerate() {
        s1 += wk(kq) * (1.0 * y[i]);
        s0 += wk(kq) * 1.0;
        sb += wk(kq) * 1.0 * 0.0;
    }
    if s0 == 0.0 {
        return f64::NAN;
    }
    let c0 = (s1 - sb) / s0;
    let mut lk = 0.0;
    let mut f1 = 0.0;
    let mut z = 0.0;
    for (kq, &i) in ind.iter().enumerate() {
        let th = 0.0 + c0 * 1.0;
        let r = y[i] - th;
        let ww = wk(kq);
        lk += ww * (-1.0 * r * r / 2.0);
        f1 += 1.0 * ww * (1.0 * r);
        z += ww * 1.0 * 1.0 * 1.0;
    }
    // jacob_solve, d = 1
    let dg = if z <= 0.0 { 0.0 } else { 1.0 / z.sqrt() };
    let zs = z * (dg * dg);
    let mut v = f1 * dg;
    let tol = 1.0e-8 * zs;
    let mut w = 0.0 + 1.0 * v;
    let mut rank = 0;
    if zs > tol {
        w /= zs;
        rank = 1;
    }
    v = 0.0 + 1.0 * w;
    v *= dg;
    let delta = if rank == 0 { -lk / f1 } else { v };
    c0 + 1.0 * delta
}

impl Loc0 {
    fn new(x: &[f64], alpha: f64) -> Result<Loc0, String> {
        let n = x.len();
        let ord = (1..n).all(|i| x[i] >= x[i - 1]);
        let mut mn = x[0];
        let mut mx = x[0];
        for &v in &x[1..] {
            mx = mx.max(v);
            mn = mn.min(v);
        }
        let fl = [mn, mx];
        let kk = (n as f64 * alpha + 1e-12) as usize;
        let a0 = if alpha > 1.0 { 1.0 } else { 1.0 / alpha };
        let cut = 0.8f64;
        let cu = cut.min(1.0);
        let nvm = ((100.0 / 100.0) * (((5.0 * a0 / cu + 1.0) * 2.0) as i64) as f64) as usize;
        let mut t = Tree {
            xev: vec![],
            h: vec![],
            lohi: vec![],
            nb: vec![],
            fl,
            cut,
        };
        t.vertex(x, ord, mn, kk, (0, 0));
        t.vertex(x, ord, mx, kk, (0, 0));
        t.grow(x, ord, kk, nvm, [0, 1], mn, mx)?;
        let cell = x
            .iter()
            .map(|&xv| {
                let mut ce = [0usize, 1usize];
                loop {
                    let (ll, ur) = (t.xev[ce[0]], t.xev[ce[1]]);
                    if !t.split(ce, ll, ur) {
                        break;
                    }
                    let h = ur - ll;
                    let nv = t.findpt(ce[0], ce[1]);
                    if (2.0 * (xv - ll)) < h {
                        ce[1] = nv;
                    } else {
                        ce[0] = nv;
                    }
                }
                let (ll, ur) = (t.xev[ce[0]], t.xev[ce[1]]);
                (ce[0], ce[1], xv - ll, ur - ll)
            })
            .collect();
        Ok(Loc0 { nb: t.nb, cell })
    }

    /// fitted values for the response y
    fn fitted(&self, y: &[f64]) -> Vec<f64> {
        let all: Vec<usize> = (0..y.len()).collect();
        let pc = lf_mean(y, &all, None);
        let vc: Vec<f64> = self
            .nb
            .iter()
            .map(|(ind, kw)| lf_mean(y, ind, Some(kw)) - pc * 1.0)
            .collect();
        self.cell
            .iter()
            .map(|&(a, b, h, d)| {
                let f = if d == 0.0 {
                    vc[a]
                } else {
                    ((d - h) * vc[a] + h * vc[b]) / d
                };
                f + pc * 1.0
            })
            .collect()
    }
}

struct Tree {
    xev: Vec<f64>,
    h: Vec<f64>,
    lohi: Vec<(usize, usize)>,
    nb: Vec<(Vec<usize>, Vec<f64>)>,
    fl: [f64; 2],
    cut: f64,
}

impl Tree {
    fn vertex(&mut self, x: &[f64], ord: bool, v: f64, kk: usize, lohi: (usize, usize)) {
        let (ind, kw, h) = lf_nbhd(x, ord, v, kk);
        self.xev.push(v);
        self.h.push(h);
        self.lohi.push(lohi);
        self.nb.push((ind, kw));
    }
    fn split(&self, ce: [usize; 2], ll: f64, ur: f64) -> bool {
        let mut hmin = 0.0;
        for &v in &ce {
            let h = self.h[v];
            if h > 0.0 && (hmin == 0.0 || h < hmin) {
                hmin = h;
            }
        }
        let le = (ur - ll) / 1.0;
        let score = if hmin == 0.0 {
            2.0 * (ur - ll) / (self.fl[1] - self.fl[0])
        } else {
            le / hmin
        };
        self.cut < score
    }
    fn grow(
        &mut self,
        x: &[f64],
        ord: bool,
        kk: usize,
        nvm: usize,
        ce: [usize; 2],
        ll: f64,
        ur: f64,
    ) -> Result<(), String> {
        if !self.split(ce, ll, ur) {
            return Ok(());
        }
        let (i0, i1) = (ce[1].min(ce[0]), ce[1].max(ce[0]));
        if self.xev.len() == nvm {
            return Err("locfit newsplit: out of vertex space".into());
        }
        let mid = (self.xev[i0] + self.xev[i1]) / 2.0;
        self.vertex(x, ord, mid, kk, (i0, i1));
        let nv = self.xev.len() - 1;
        self.grow(x, ord, kk, nvm, [ce[0], nv], ll, (ur + ll) / 2.0)?;
        self.grow(x, ord, kk, nvm, [nv, ce[1]], (ll + ur) / 2.0, ur)
    }
    fn findpt(&self, a: usize, b: usize) -> usize {
        let (i0, i1) = (a.min(b), a.max(b));
        (i1 + 1..self.xev.len())
            .find(|&i| self.lohi[i] == (i0, i1))
            .expect("locfit tree")
    }
}

/// locfitByCol(y, x, weights = 1, span, degree = 0) on the columns of y
fn locfit_by_col(cols: &[Vec<f64>], x: &[f64], span: f64) -> Result<Vec<Vec<f64>>, String> {
    let ntags = x.len();
    if span * ntags as f64 * 1.0 < 2.0 || ntags <= 1 {
        return Ok(cols.to_vec());
    }
    let lf = Loc0::new(x, span)?;
    Ok(cols.par_iter().map(|c| lf.fitted(c)).collect())
}

// ------------------------------------------------------------ zeros

fn zero_key(z: &[bool]) -> Vec<bool> {
    z.to_vec()
}

/// .residDF(zero, design)
fn resid_df(zero: &[Vec<bool>], d: &Design) -> Vec<f64> {
    let nlib = d.n;
    let mut cache: std::collections::HashMap<Vec<bool>, usize> = std::collections::HashMap::new();
    zero.iter()
        .map(|z| {
            let nz = z.iter().filter(|&&b| b).count();
            if nz == 0 {
                (nlib as isize - d.p as isize) as f64
            } else if nz == nlib {
                0.0
            } else {
                let key = zero_key(z);
                let rk = *cache.entry(key).or_insert_with(|| {
                    let keep: Vec<bool> = z.iter().map(|b| !b).collect();
                    d.rows(&keep).rank()
                });
                ((nlib - nz) as isize - rk as isize).max(0) as f64
            }
        })
        .collect()
}

// ------------------------------------------------------------ estimateDisp

struct Disp {
    common: f64,
    trended: Vec<f64>,
    tagwise: Vec<f64>,
}

fn which_min(x: &[f64]) -> usize {
    let mut b = 0;
    for i in 1..x.len() {
        if x[i] < x[b] || (x[b].is_nan() && !x[i].is_nan()) {
            b = i;
        }
    }
    b
}

/// estimateDisp(y, design) for a DGEList: lib = lib.size * norm.factors;
/// also returns AveLogCPM (with the common dispersion)
fn estimate_disp(counts: &[Vec<f64>], d: &Design, lib: &[f64]) -> Result<(Disp, Vec<f64>), String> {
    let ntags = counts.len();
    let nlibs = d.n;
    if d.p >= nlibs {
        return Err("No residual df: setting dispersion to NA".into());
    }
    let off: Vec<f64> = lib.iter().map(|l| l.ln()).collect();
    let sel: Vec<usize> = (0..ntags).filter(|&i| rsum(&counts[i]) >= 5.0).collect();
    let sely: Vec<&Vec<f64>> = sel.iter().map(|&i| &counts[i]).collect();
    let pts: Vec<f64> = (0..21).map(|i| -10.0 + i as f64).collect();
    let sdisp: Vec<f64> = pts.iter().map(|&p| 0.1 * r_pow(2.0, p)).collect();
    let model = Model::new(d.clone())?;
    // zero patterns from glmFit(sely, design, dispersion = 0.05)
    let zf: Vec<Vec<bool>> = sely
        .par_iter()
        .map(|y| {
            let f = model.fit(y, &off, 0.05, None);
            (0..nlibs).map(|j| y[j] < 1e-4 && f.mu[j] < 1e-4).collect()
        })
        .collect();
    // per pattern: the reduced design (None = skip)
    let mut pats: std::collections::HashMap<Vec<bool>, Option<std::sync::Arc<(Vec<bool>, Model)>>> =
        std::collections::HashMap::new();
    for z in &zf {
        if pats.contains_key(z) {
            continue;
        }
        let nzero: Vec<bool> = z.iter().map(|b| !b).collect();
        let v = if !nzero.iter().any(|&b| b) {
            None
        } else if nzero.iter().all(|&b| b) {
            Some(std::sync::Arc::new((nzero, Model::new(d.clone())?)))
        } else {
            let rd = d.rows(&nzero);
            let q = dqrdc2(rd.x.clone(), rd.n, rd.p, 1e-7);
            let rd = rd.cols(&q.pivot[..q.rank]);
            if rd.n == rd.p {
                None
            } else {
                Some(std::sync::Arc::new((nzero, Model::new(rd)?)))
            }
        };
        pats.insert(z.clone(), v);
    }
    let l0: Vec<Vec<f64>> = sely
        .par_iter()
        .zip(zf.par_iter())
        .map(|(y, z)| {
            let mut row = vec![0.0; 21];
            if let Some(pm) = &pats[z] {
                let (keep, m) = (&pm.0, &pm.1);
                let cy: Vec<f64> = (0..nlibs).filter(|&j| keep[j]).map(|j| y[j]).collect();
                let co: Vec<f64> = (0..nlibs).filter(|&j| keep[j]).map(|j| off[j]).collect();
                let mut last: Option<Vec<f64>> = None;
                for i in 0..21 {
                    let f = m.fit(&cy, &co, sdisp[i], last.as_deref());
                    row[i] = compute_apl(&cy, &f.mu, sdisp[i], &m.d);
                    last = Some(f.beta);
                }
            }
            row
        })
        .collect();
    let nsel = sel.len();
    let colsum: Vec<f64> = (0..21)
        .map(|i| {
            let mut s = LSum::new();
            for r in &l0 {
                s.add(r[i]);
            }
            s.get()
        })
        .collect();
    let overall = maximize_interpolant(&pts, &colsum);
    let common = 0.1 * r_pow(2.0, overall);
    let alc = ave_log_cpm(counts, lib, common);
    let cov: Vec<f64> = sel.iter().map(|&i| alc[i]).collect();
    let span = if nsel <= 50 {
        1.0
    } else {
        0.25 + 0.75 * r_pow(50.0 / nsel as f64, 0.5)
    };
    let l0cols: Vec<Vec<f64>> = (0..21).map(|i| l0.iter().map(|r| r[i]).collect()).collect();
    let m0cols = locfit_by_col(&l0cols, &cov, span)?;
    let m0: Vec<Vec<f64>> = (0..nsel)
        .map(|g| (0..21).map(|i| m0cols[i][g]).collect())
        .collect();
    let disp_trend: Vec<f64> = m0
        .par_iter()
        .map(|r| 0.1 * r_pow(2.0, maximize_interpolant(&pts, r)))
        .collect();
    let mut trended = vec![disp_trend[which_min(&cov)]; ntags];
    for (k2, &i) in sel.iter().enumerate() {
        trended[i] = disp_trend[k2];
    }
    // prior.df
    let fits: Vec<(f64, Vec<bool>)> = sely
        .par_iter()
        .zip(disp_trend.par_iter())
        .map(|(y, &dt)| {
            let f = model.fit(y, &off, dt, None);
            let z = (0..nlibs).map(|j| y[j] < 1e-4 && f.mu[j] < 1e-4).collect();
            (f.dev, z)
        })
        .collect();
    let zeros: Vec<Vec<bool>> = fits.iter().map(|f| f.1.clone()).collect();
    let df = resid_df(&zeros, d);
    let s2: Vec<f64> = (0..nsel)
        .map(|i| {
            let mut v = fits[i].0 / df[i];
            if df[i] == 0.0 {
                v = 0.0;
            }
            if v.is_nan() { v } else { v.max(0.0) }
        })
        .collect();
    let sq = squeeze_var(&s2, &df, Some(&cov));
    let prior_df = sq.df_prior;
    let prior_n = prior_df / (nlibs - d.p) as f64;
    let mut tagwise = trended.clone();
    if prior_n <= 1e6 && !prior_n.is_nan() {
        let ind: Vec<f64> = (0..nsel)
            .into_par_iter()
            .map(|g| {
                let r: Vec<f64> = (0..21).map(|i| l0[g][i] + prior_n * m0[g][i]).collect();
                0.1 * r_pow(2.0, maximize_interpolant(&pts, &r))
            })
            .collect();
        for (k2, &i) in sel.iter().enumerate() {
            tagwise[i] = ind[k2];
        }
    }
    Ok((
        Disp {
            common,
            trended,
            tagwise,
        },
        alc,
    ))
}

// ------------------------------------------------------------ TMM

/// R's rank(x, ties = "average")
fn rank_avg(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut o: Vec<usize> = (0..n).collect();
    o.sort_by(|&a, &b| x[a].partial_cmp(&x[b]).unwrap());
    let mut r = vec![0.0; n];
    let mut i = 0;
    while i < n {
        let mut j = i;
        while j < n - 1 && x[o[j]] == x[o[j + 1]] {
            j += 1;
        }
        for kq in i..=j {
            r[o[kq]] = (i + j + 2) as f64 / 2.0;
        }
        i = j + 1;
    }
    r
}

fn calc_factor_tmm(obs: &[f64], rf: &[f64], n_o: f64, n_r: f64) -> f64 {
    let mut lr = Vec::new();
    let mut ae = Vec::new();
    let mut vv = Vec::new();
    for i in 0..obs.len() {
        let l = ((obs[i] / n_o) / (rf[i] / n_r)).log2();
        let a = ((obs[i] / n_o).log2() + (rf[i] / n_r).log2()) / 2.0;
        let v = (n_o - obs[i]) / n_o / obs[i] + (n_r - rf[i]) / n_r / rf[i];
        if l.is_finite() && a.is_finite() && a > -1e10 {
            lr.push(l);
            ae.push(a);
            vv.push(v);
        }
    }
    let mx = lr.iter().fold(f64::NEG_INFINITY, |m, &v| m.max(v.abs()));
    if mx < 1e-6 {
        return 1.0;
    }
    let n = lr.len() as f64;
    let lo_l = (n * 0.3).floor() + 1.0;
    let hi_l = n + 1.0 - lo_l;
    let lo_s = (n * 0.05).floor() + 1.0;
    let hi_s = n + 1.0 - lo_s;
    let rl = rank_avg(&lr);
    let ra = rank_avg(&ae);
    let mut num = LSum::new();
    let mut den = LSum::new();
    for i in 0..lr.len() {
        if rl[i] >= lo_l && rl[i] <= hi_l && ra[i] >= lo_s && ra[i] <= hi_s {
            let a = lr[i] / vv[i];
            if !a.is_nan() {
                num.add(a);
            }
            let b = 1.0 / vv[i];
            if !b.is_nan() {
                den.add(b);
            }
        }
    }
    let mut f = num.get() / den.get();
    if f.is_nan() {
        f = 0.0;
    }
    r_pow(2.0, f)
}

/// calcNormFactors(method = "TMM")
fn calc_norm_factors(counts: &[Vec<f64>], lib: &[f64]) -> Vec<f64> {
    let ns = lib.len();
    let x: Vec<&Vec<f64>> = counts
        .iter()
        .filter(|r| r.iter().any(|&v| v > 0.0))
        .collect();
    if x.is_empty() || ns == 1 {
        return vec![1.0; ns];
    }
    let col = |j: usize| -> Vec<f64> { x.iter().map(|r| r[j]).collect() };
    let f75: Vec<f64> = (0..ns)
        .map(|j| r_quantile7(&col(j), &[0.75])[0] / lib[j])
        .collect();
    let rc = if limma::r_median(&f75) < 1e-20 {
        let cs: Vec<f64> = (0..ns)
            .map(|j| {
                let mut s = LSum::new();
                for r in &x {
                    s.add(r[j].sqrt());
                }
                s.get()
            })
            .collect();
        let mut b = 0;
        for j in 1..ns {
            if cs[j] > cs[b] {
                b = j;
            }
        }
        b
    } else {
        let m = rmean(&f75);
        let a: Vec<f64> = f75.iter().map(|v| (v - m).abs()).collect();
        which_min(&a)
    };
    let rf = col(rc);
    let f: Vec<f64> = (0..ns)
        .map(|i| calc_factor_tmm(&col(i), &rf, lib[i], lib[rc]))
        .collect();
    let lf: Vec<f64> = f.iter().map(|v| v.ln()).collect();
    let g = rmean(&lf).exp();
    f.iter().map(|v| v / g).collect()
}

// ------------------------------------------------------------ exact test

fn q2qnbinom(x: f64, input: f64, output: f64, disp: f64) -> f64 {
    let (mut im, mut om) = (input, output);
    if im < 1e-14 || om < 1e-14 {
        im += 0.25;
        om += 0.25;
    }
    let ri = 1.0 + disp * im;
    let vi = im * ri;
    let ro = 1.0 + disp * om;
    let vo = om * ro;
    let lt = !(x >= im);
    let p1 = rmath::pnorm(x, im, vi.sqrt(), lt, true);
    let p2 = rmath::pgamma(x, im / ri, ri, lt, true);
    let q1 = rmath::qnorm(p1, om, vo.sqrt(), lt, true);
    let q2 = rmath::qgamma(p2, om / ro, ro, lt, true);
    (q1 + q2) / 2.0
}

/// pbinom(x, n, p)
fn pbinom(x: f64, n: f64, p: f64) -> f64 {
    let x = (x + 1e-7).floor();
    if x < 0.0 {
        return 0.0;
    }
    if n <= x {
        return 1.0;
    }
    rmath::pbeta(p, x + 1.0, n - x, false, false)
}

/// binomTest(y1, y2, p = p)
fn binom_test(y1: &[f64], y2: &[f64], p: f64) -> Vec<f64> {
    let y1: Vec<f64> = y1.iter().map(|v| v.round_ties_even()).collect();
    let y2: Vec<f64> = y2.iter().map(|v| v.round_ties_even()).collect();
    let size: Vec<f64> = y1.iter().zip(&y2).map(|(a, b)| a + b).collect();
    let mut pv = vec![1.0; y1.len()];
    if p == 0.5 {
        for i in 0..y1.len() {
            if size[i] > 0.0 {
                pv[i] = (2.0 * pbinom(y1[i].min(y2[i]), size[i], 0.5)).min(1.0);
            }
        }
        return pv;
    }
    let n1 = rsum(&y1);
    let n2 = rsum(&y2);
    let big: Vec<bool> = size.iter().map(|&s| s > 10000.0).collect();
    for i in 0..y1.len() {
        if big[i] {
            pv[i] = chisq_2x2(y1[i], y2[i], n1 - y1[i], n2 - y2[i]);
        }
    }
    let mut done: std::collections::HashMap<u64, Vec<f64>> = std::collections::HashMap::new();
    for i in 0..y1.len() {
        if !(size[i] > 0.0) || big[i] {
            continue;
        }
        let s = size[i];
        let cs = done.entry(s.to_bits()).or_insert_with(|| {
            let m = s as usize;
            let d: Vec<f64> = (0..=m)
                .map(|x| rmath::dbinom_raw(x as f64, s, p, 1.0 - p, false))
                .collect();
            let o = limma::r_order(&d, false);
            let mut cum = vec![0.0; m + 1];
            let mut acc = Ld::ZERO;
            for &oi in &o {
                acc = acc.add(Ld::from_f64(d[oi]));
                cum[oi] = acc.to_f64();
            }
            cum
        });
        pv[i] = cs[y1[i] as usize];
    }
    pv
}

/// chisq.test(matrix(c(a, b, c, d), 2, 2))$p.value (with Yates' correction)
fn chisq_2x2(a: f64, b: f64, c: f64, d: f64) -> f64 {
    let x = [a, b, c, d]; // column-major: x[1,1]=a, x[2,1]=b, x[1,2]=c, x[2,2]=d
    let n = rsum(&x);
    let sr = [rsum(&[a, c]), rsum(&[b, d])];
    let sc = [rsum(&[a, b]), rsum(&[c, d])];
    let e = [
        sr[0] * sc[0] / n,
        sr[1] * sc[0] / n,
        sr[0] * sc[1] / n,
        sr[1] * sc[1] / n,
    ];
    let mut yates: f64 = 0.5;
    for i in 0..4 {
        yates = yates.min((x[i] - e[i]).abs());
    }
    let terms: Vec<f64> = (0..4)
        .map(|i| {
            let t = (x[i] - e[i]).abs() - yates;
            t * t / e[i]
        })
        .collect();
    rmath::pchisq(rsum(&terms), 1.0, false, false)
}

fn exact_test_beta_approx(y1: f64, y2: f64, n1: f64, n2: f64, disp: f64) -> f64 {
    let y = y1 + y2;
    let mu = y / (n1 + n2);
    if y <= 0.0 {
        return 1.0;
    }
    let a1 = n1 * mu / (1.0 + disp * mu);
    let a2 = n2 / n1 * a1;
    let med = rmath::qbeta_lower(0.5, a1, a2);
    if (y1 + 0.5) / y < med {
        2.0 * rmath::pbeta((y1 + 0.5) / y, a1, a2, true, false)
    } else if (y1 - 0.5) / y > med {
        2.0 * rmath::pbeta((y1 - 0.5) / y, a1, a2, false, false)
    } else {
        1.0
    }
}

/// exactTest(y, pair = 1:2) with the double-tail rejection region:
/// (logFC, PValue)
fn exact_test(
    counts: &[Vec<f64>],
    group: &[usize],
    lib: &[f64],
    nf: &[f64],
    disp: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let j: Vec<usize> = (0..group.len()).filter(|&i| group[i] < 2).collect();
    let libs: Vec<f64> = j.iter().map(|&i| lib[i] * nf[i]).collect();
    let g: Vec<usize> = j.iter().map(|&i| group[i]).collect();
    let off: Vec<f64> = libs.iter().map(|l| l.ln()).collect();
    let lib_ave = rmean(&off).exp();
    let ml = rmean(&libs);
    let prior: Vec<f64> = libs.iter().map(|l| 0.125 * l / ml).collect();
    let off_aug: Vec<f64> = (0..libs.len())
        .map(|i| (libs[i] + 2.0 * prior[i]).ln())
        .collect();
    let j1: Vec<usize> = (0..g.len()).filter(|&i| g[i] == 0).collect();
    let j2: Vec<usize> = (0..g.len()).filter(|&i| g[i] == 1).collect();
    let (n1, n2) = (j1.len() as f64, j2.len() as f64);
    let ln2 = k().ln2;
    let res: Vec<(f64, f64)> = counts
        .par_iter()
        .zip(disp.par_iter())
        .map(|(row, &dp)| {
            let y: Vec<f64> = j.iter().map(|&i| row[i]).collect();
            let sub = |idx: &[usize], add: bool| -> (Vec<f64>, Vec<f64>) {
                (
                    idx.iter()
                        .map(|&i| if add { y[i] + prior[i] } else { y[i] })
                        .collect(),
                    idx.iter().map(|&i| off_aug[i]).collect(),
                )
            };
            let (ya, oa) = sub(&j1, true);
            let ab1 = fit_one_group(&ya, &oa, dp, 50, 1e-10, f64::NAN);
            let (yb, ob) = sub(&j2, true);
            let ab2 = fit_one_group(&yb, &ob, dp, 50, 1e-10, f64::NAN);
            let logfc = (ab2 - ab1) / ln2;
            let ab = fit_one_group(&y, &off, dp, 50, 1e-10, f64::NAN);
            let e = ab.exp();
            let om = e * lib_ave;
            let q = |idx: &[usize]| -> Vec<f64> {
                idx.iter()
                    .map(|&i| q2qnbinom(y[i], e * libs[i], om, dp))
                    .collect()
            };
            let q1 = q(&j1);
            let q2 = q(&j2);
            let s1 = if j1.len() > 1 { rsum(&q1) } else { q1[0] }.round_ties_even();
            let s2 = if j2.len() > 1 { rsum(&q2) } else { q2[0] }.round_ties_even();
            let p = if s1 > 900.0 && s2 > 900.0 {
                exact_test_beta_approx(rsum(&q1), rsum(&q2), n1, n2, dp)
            } else if dp <= 0.0 {
                f64::NAN // filled by binomTest below
            } else {
                let s = s1 + s2;
                let mu = s / (n1 + n2);
                let mu1 = n1 * mu;
                let mu2 = n2 * mu;
                if s1 < mu1 || s1 > mu1 {
                    let pbot = rmath::dnbinom_mu(s, (n1 + n2) / dp, s, false);
                    let size1 = n1 / dp;
                    let size2 = n2 / dp;
                    let (from, to) = if s1 < mu1 { (0.0, s1) } else { (s1, s) };
                    let mut acc = LSum::new();
                    let mut xv = from;
                    while xv <= to {
                        acc.add(
                            rmath::dnbinom_mu(xv, size1, mu1, false)
                                * rmath::dnbinom_mu(s - xv, size2, mu2, false),
                        );
                        xv += 1.0;
                    }
                    2.0 * acc.get() / pbot
                } else {
                    1.0
                }
            };
            (logfc, p)
        })
        .collect();
    let logfc: Vec<f64> = res.iter().map(|r| r.0).collect();
    let mut pv: Vec<f64> = res.iter().map(|r| r.1).collect();
    // Poisson rows (dispersion <= 0): binomTest on the rounded sums
    let pois: Vec<usize> = (0..counts.len()).filter(|&i| disp[i] <= 0.0).collect();
    if !pois.is_empty() {
        let mut a = Vec::new();
        let mut b = Vec::new();
        for &i in &pois {
            let row = &counts[i];
            let y: Vec<f64> = j.iter().map(|&t| row[t]).collect();
            let e = fit_one_group(&y, &off, disp[i], 50, 1e-10, f64::NAN).exp();
            let om = e * lib_ave;
            let q1: Vec<f64> = j1
                .iter()
                .map(|&t| q2qnbinom(y[t], e * libs[t], om, disp[i]))
                .collect();
            let q2: Vec<f64> = j2
                .iter()
                .map(|&t| q2qnbinom(y[t], e * libs[t], om, disp[i]))
                .collect();
            a.push(if j1.len() > 1 { rsum(&q1) } else { q1[0] }.round_ties_even());
            b.push(if j2.len() > 1 { rsum(&q2) } else { q2[0] }.round_ties_even());
        }
        let bt = binom_test(&a, &b, n1 / (n1 + n2));
        for (t, &i) in pois.iter().enumerate() {
            // big counts keep exactTestBetaApprox's value
            if !(a[t] > 900.0 && b[t] > 900.0) {
                pv[i] = bt[t];
            }
        }
    }
    for p in pv.iter_mut() {
        if *p > 1.0 {
            *p = 1.0;
        }
    }
    (logfc, pv)
}

// ------------------------------------------------------------ QL test

/// glmQLFit(y, design) (legacy) + glmQLFTest(fit, coef = ncol(design)):
/// (logFC, F, PValue)
fn ql_test(
    counts: &[Vec<f64>],
    d: &Design,
    lib: &[f64],
    trended: &[f64],
    alc: &[f64],
) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>), String> {
    let ntags = counts.len();
    let nlib = d.n;
    let off: Vec<f64> = lib.iter().map(|l| l.ln()).collect();
    let model = Model::new(d.clone())?;
    let (ap, ao) = add_prior(&off, 0.125);
    let pa = PriorAdj { ap, ao };
    let fits: Vec<GFit> = counts
        .par_iter()
        .zip(trended.par_iter())
        .map(|(y, &dp)| glm_fit_gene(&model, y, &off, dp, Some(&pa), None))
        .collect();
    let dev: Vec<f64> = fits
        .iter()
        .map(|f| {
            if f.dev.is_nan() {
                f.dev
            } else {
                f.dev.max(0.0)
            }
        })
        .collect();
    let zero: Vec<Vec<bool>> = counts
        .iter()
        .zip(&fits)
        .map(|(y, f)| (0..nlib).map(|j| f.mu[j] < 1e-4 && y[j] < 1e-4).collect())
        .collect();
    let df_zeros = resid_df(&zero, d);
    let s2: Vec<f64> = (0..ntags)
        .map(|i| {
            if df_zeros[i] == 0.0 {
                0.0
            } else {
                dev[i] / df_zeros[i]
            }
        })
        .collect();
    let df: Vec<f64> = df_zeros
        .iter()
        .map(|&v| if v < 0.99 { 0.0 } else { v })
        .collect();
    let sq = squeeze_var(&s2, &df, Some(alc));
    let coef = d.p - 1;
    let ln2 = k().ln2;
    let logfc: Vec<f64> = fits.iter().map(|f| f.coef[coef] / ln2).collect();
    let d0 = d.cols(&(0..coef).collect::<Vec<_>>());
    let m0 = Model::new(d0)?;
    let dev0: Vec<f64> = counts
        .par_iter()
        .zip(trended.par_iter())
        .map(|(y, &dp)| m0.fit(y, &off, dp, None).dev)
        .collect();
    let df_test = 1.0;
    let max_df = (nlib - d.p) as f64;
    let mut fstat = vec![0.0; ntags];
    let mut pval = vec![0.0; ntags];
    for i in 0..ntags {
        let lr = dev0[i] - dev[i];
        fstat[i] = lr / df_test / sq.var_post[i];
        let mut dft = sq.df_prior + df_zeros[i];
        let cap = ntags as f64 * max_df;
        if dft > cap {
            dft = cap;
        }
        pval[i] = rmath::pf(fstat[i], df_test, dft, false, false);
    }
    // the Poisson bound
    let below: Vec<usize> = (0..ntags)
        .filter(|&i| {
            fits[i]
                .mu
                .iter()
                .any(|&m| (m * trended[i] + 1.0) * sq.var_post[i] < 1.0)
        })
        .collect();
    let pp: Vec<(usize, f64)> = below
        .par_iter()
        .map(|&i| {
            let y = &counts[i];
            let f = model.fit(y, &off, 0.0, Some(&fits[i].unshrunk));
            let f0 = m0.fit(y, &off, 0.0, None);
            let lr = f0.dev - f.dev;
            (i, rmath::pchisq(lr, df_test, false, false))
        })
        .collect();
    for (i, p) in pp {
        if pval[i].is_nan() || p.is_nan() {
            pval[i] = f64::NAN;
        } else if p > pval[i] {
            pval[i] = p;
        }
    }
    Ok((logfc, fstat, pval))
}

// ------------------------------------------------------------ the table

fn quote(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        if c == '"' || c == '\\' {
            o.push('\\');
        }
        o.push(c);
    }
    o.push('"');
    o
}

fn num(v: f64) -> String {
    if v.is_nan() { "NA".into() } else { r_num(v) }
}

/// topTags(object, n = Inf): order(PValue, -abs(logFC)), FDR by BH
fn top_tags(logfc: &[f64], pv: &[f64]) -> (Vec<usize>, Vec<f64>) {
    let n = pv.len();
    let mut o: Vec<usize> = (0..n).collect();
    let key = |a: f64, b: f64| -> std::cmp::Ordering {
        match (a.is_nan(), b.is_nan()) {
            (true, true) => std::cmp::Ordering::Equal,
            (true, false) => std::cmp::Ordering::Greater,
            (false, true) => std::cmp::Ordering::Less,
            _ => a.partial_cmp(&b).unwrap(),
        }
    };
    o.sort_by(|&a, &b| key(pv[a], pv[b]).then(key(-logfc[a].abs(), -logfc[b].abs())));
    let adj = p_adjust_bh(
        &pv.iter()
            .map(|&p| if p.is_nan() { None } else { Some(p) })
            .collect::<Vec<_>>(),
    );
    (o, adj.iter().map(|v| v.unwrap_or(f64::NAN)).collect())
}

/// edgeR as getDiffExpression.pl runs it. `counts` are rows (genes) of
/// library counts; `lib` = (norm.factors, lib.sizes) from HOMER's -norm
/// file (libData[,2], libData[,3]), else calcNormFactors (TMM) on the
/// column sums; `common_disp` is HOMER's no-replicate dispersion (ignored
/// with a batch). Returns the table as write.table writes it (header first,
/// strings quoted) and y$common.dispersion.
pub fn edger_table(
    ids: &[String],
    counts: &[Vec<f64>],
    treatment: &[String],
    batch: Option<&[String]>,
    lib: Option<(Vec<f64>, Vec<f64>)>,
    common_disp: Option<f64>,
) -> Result<(Vec<Vec<String>>, f64), String> {
    let nlib = treatment.len();
    if counts.iter().any(|r| r.len() != nlib) {
        return Err("count rows and groups differ in the number of libraries".into());
    }
    if counts.is_empty() {
        return Err("no counts".into());
    }
    for r in counts {
        for &v in r {
            if v.is_nan() {
                return Err("NA counts not allowed".into());
            }
            if v < 0.0 {
                return Err("Negative counts not allowed".into());
            }
            if v.is_infinite() {
                return Err("Infinite counts not allowed".into());
            }
        }
    }
    let (nf, libsize) = match lib {
        Some((nf, ls)) => {
            if nf.len() != nlib || ls.len() != nlib {
                return Err("norm file does not match the number of libraries".into());
            }
            (nf, ls)
        }
        None => {
            let ls: Vec<f64> = (0..nlib)
                .map(|j| {
                    let mut s = LSum::new();
                    for r in counts {
                        s.add(r[j]);
                    }
                    s.get()
                })
                .collect();
            (calc_norm_factors(counts, &ls), ls)
        }
    };
    let levels = factor_levels(treatment);
    if levels.len() < 2 {
        return Err("need at least two groups".into());
    }
    let group: Vec<usize> = treatment
        .iter()
        .map(|t| levels.iter().position(|l| l == t).unwrap())
        .collect();
    let elib: Vec<f64> = (0..nlib).map(|j| libsize[j] * nf[j]).collect();
    if elib.iter().any(|&l| !(l > 0.0) || !l.is_finite()) {
        return Err("offsets must be finite values (a library size is zero)".into());
    }
    let order: Vec<usize>;
    let mut header = vec![quote("Gene"), quote("logFC"), quote("logCPM")];
    let mut cols: Vec<Vec<f64>>;
    let common;
    if let Some(b) = batch {
        let (x, p, _) = model_matrix(treatment, Some(b));
        let d = Design { x, n: nlib, p };
        let (ds, alc) = estimate_disp(counts, &d, &elib)?;
        common = ds.common;
        let (lfc, f, pv) = ql_test(counts, &d, &elib, &ds.trended, &alc)?;
        let (o, fdr) = top_tags(&lfc, &pv);
        order = o;
        header.extend([quote("F"), quote("PValue"), quote("FDR")]);
        cols = vec![lfc, alc, f, pv, fdr];
    } else {
        let (disp, alc) = match common_disp {
            Some(c) => {
                common = c;
                (vec![c; counts.len()], ave_log_cpm(counts, &elib, c))
            }
            None => {
                let (x, p, _) = model_matrix(treatment, None);
                let d = Design { x, n: nlib, p };
                let (ds, alc) = estimate_disp(counts, &d, &elib)?;
                common = ds.common;
                (ds.tagwise, alc)
            }
        };
        if disp.iter().any(|v| v.is_nan()) {
            return Err("dispersion is NA".into());
        }
        let (lfc, pv) = exact_test(counts, &group, &libsize, &nf, &disp);
        let (o, fdr) = top_tags(&lfc, &pv);
        order = o;
        header.extend([quote("PValue"), quote("FDR")]);
        cols = vec![lfc, alc, pv, fdr];
    }
    let mut out = vec![header];
    for &i in &order {
        let mut r = vec![quote(&ids[i])];
        for c in cols.iter_mut() {
            r.push(num(c[i]));
        }
        out.push(r);
    }
    Ok((out, common))
}

/// homer-rs edger <counts.txt> <groups.txt> [-norm normfile] [-dispersion x] [-o out]
pub fn edger_cmd(args: &[String]) {
    if args.len() < 2 {
        eprintln!(
            "usage: homer-rs edger <counts.txt> <groups.txt> [-norm normfile] [-dispersion x] [-o out.txt]"
        );
        eprintln!(
            "  getDiffExpression.pl's edgeR script: DGEList + calcNormFactors (or -norm lib sizes),"
        );
        eprintln!(
            "  estimateDisp + exactTest (replicates), common dispersion + exactTest (-dispersion,"
        );
        eprintln!(
            "  no replicates), or glmQLFit/glmQLFTest when the groups file has a Batch column."
        );
        eprintln!("  Prints the write.table output; 'Dispersion = ' and the value go to stderr.");
        std::process::exit(1);
    }
    let mut out: Option<String> = None;
    let mut norm: Option<String> = None;
    let mut disp: Option<String> = None;
    let mut i = 2;
    while i < args.len() {
        match args[i].as_str() {
            "-o" if i + 1 < args.len() => {
                out = Some(args[i + 1].clone());
                i += 1;
            }
            "-norm" if i + 1 < args.len() => {
                norm = Some(args[i + 1].clone());
                i += 1;
            }
            "-dispersion" if i + 1 < args.len() => {
                disp = Some(args[i + 1].clone());
                i += 1;
            }
            a => {
                eprintln!("unknown option {}", a);
                std::process::exit(1);
            }
        }
        i += 1;
    }
    let run = || -> Result<(String, f64), String> {
        let t0 = std::time::Instant::now();
        let (ids, _cols, rows) = limma::read_matrix(&args[0])?;
        let (t, b) = limma::read_groups(&args[1])?;
        let lib = match &norm {
            None => None,
            Some(f) => {
                let txt = std::fs::read_to_string(f).map_err(|e| format!("{}: {}", f, e))?;
                let mut nf = Vec::new();
                let mut ls = Vec::new();
                for l in txt.lines().filter(|l| !l.trim().is_empty()).skip(1) {
                    let f = limma::split_delim(l);
                    if f.len() < 3 {
                        return Err("norm file needs three columns".into());
                    }
                    nf.push(limma::parse_num(&f[1])?);
                    ls.push(limma::parse_num(&f[2])?);
                }
                Some((nf, ls))
            }
        };
        let cd = match &disp {
            Some(s) => Some(rmath::r_strtod(s.trim(), false).ok_or("bad -dispersion value")?),
            None => None,
        };
        let t1 = std::time::Instant::now();
        let (tab, common) = edger_table(&ids, &rows, &t, b.as_deref(), lib, cd)?;
        let t2 = std::time::Instant::now();
        let s = limma::write_rows(&tab);
        if std::env::var("HOMER_RS_TIMING").is_ok() {
            eprintln!(
                "read {:?} fit {:?} write {:?}",
                t1 - t0,
                t2 - t1,
                t2.elapsed()
            );
        }
        Ok((s, common))
    };
    match run() {
        Ok((s, common)) => {
            match out {
                Some(f) => {
                    if let Err(e) = std::fs::write(&f, s) {
                        eprintln!("{}: {}", f, e);
                        std::process::exit(1);
                    }
                }
                None => {
                    use std::io::Write;
                    let _ = std::io::stdout().write_all(s.as_bytes());
                }
            }
            let v = if common.is_nan() {
                "NA".to_string()
            } else {
                r_num_digits(common, 7)
            };
            eprintln!("Dispersion = \n{}", v);
        }
        Err(e) => {
            eprintln!("Error: {}", e);
            std::process::exit(1);
        }
    }
}
