//! limma 3.58.1 as getDiffExpression.pl runs it for TAD/PC1 scores:
//!
//! ```r
//! countData <- read.delim(data, row.names=1); colData <- read.delim(groups)
//! design <- model.matrix(~Treatment, data=colData)   # or ~Batch+Treatment
//! fit <- lmFit(countData, design); fit2 <- eBayes(fit)
//! res <- topTable(fit2, n=Inf)
//! write.table(data.frame(TAD=rownames(res), res), sep="\t", row.names=FALSE)
//! ```
//!
//! Ported with R's order of floating-point operations: lm.fit through
//! LINPACK dqrdc2/dqrsl (as R's Cdqrls), chol2inv through reference LAPACK
//! dtrti2/dlauu2, R's long-double sums and means, squeezeVar/fitFDist,
//! trigammaInverse, the moderated t, tmixture B-statistics, the moderated F
//! for several coefficients (topTableF), and topTable's stable sort.
//!
//! Also holds the pieces edgeR reuses: lm.fit, fitFDist/squeezeVar with a
//! spline covariate (splines::ns), median, R's order().
//!
//! Factor levels are sorted in byte (C-locale) order, as R does here (R runs
//! with LC_COLLATE=C); HOMER's group labels are single letters, for which
//! every locale agrees. The F statistic takes the eigen decomposition of the
//! coefficient correlation matrix by Jacobi rotations, not LAPACK dsyevr, so
//! it can differ from R in the last bits.

#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use crate::rfmt::{p_adjust_bh, r_num};
use crate::rmath::{self, LSum, digamma, psigamma, rmean, rsum, trigamma};

// ------------------------------------------------------------ BLAS level 1

/// reference BLAS ddot with unit strides (unrolled by 5)
pub fn ddot(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len();
    let mut t = 0.0;
    let m = n % 5;
    for i in 0..m {
        t += x[i] * y[i];
    }
    if n < 5 {
        return t;
    }
    let mut i = m;
    while i < n {
        t = t
            + x[i] * y[i]
            + x[i + 1] * y[i + 1]
            + x[i + 2] * y[i + 2]
            + x[i + 3] * y[i + 3]
            + x[i + 4] * y[i + 4];
        i += 5;
    }
    t
}

/// reference BLAS dnrm2 (LAPACK 3.12 Blue's algorithm)
pub fn dnrm2(x: &[f64]) -> f64 {
    let tsml = 2f64.powi(-511);
    let tbig = 2f64.powi(486);
    let ssml = 2f64.powi(537);
    let sbig = 2f64.powi(-538);
    let mut notbig = true;
    let (mut asml, mut amed, mut abig) = (0.0f64, 0.0f64, 0.0f64);
    for &v in x {
        let ax = v.abs();
        if ax > tbig {
            abig += (ax * sbig) * (ax * sbig);
            notbig = false;
        } else if ax < tsml {
            if notbig {
                asml += (ax * ssml) * (ax * ssml);
            }
        } else {
            amed += ax * ax;
        }
    }
    let (scl, sumsq);
    if abig > 0.0 {
        if amed > 0.0 || amed.is_nan() {
            abig += (amed * sbig) * sbig;
        }
        scl = 1.0 / sbig;
        sumsq = abig;
    } else if asml > 0.0 {
        if amed > 0.0 || amed.is_nan() {
            let amed = amed.sqrt();
            let asml = asml.sqrt() / ssml;
            let (ymin, ymax) = if asml > amed {
                (amed, asml)
            } else {
                (asml, amed)
            };
            scl = 1.0;
            sumsq = ymax * ymax * (1.0 + (ymin / ymax) * (ymin / ymax));
        } else {
            scl = 1.0 / ssml;
            sumsq = asml;
        }
    } else {
        scl = 1.0;
        sumsq = amed;
    }
    scl * sumsq.sqrt()
}

// ------------------------------------------------------------ LINPACK QR

/// a QR decomposition as R's qr() / lm.fit hold it (column-major n x p)
#[derive(Clone)]
pub struct Qr {
    pub qr: Vec<f64>,
    pub n: usize,
    pub p: usize,
    pub rank: usize,
    pub qraux: Vec<f64>,
    /// 0-based column permutation
    pub pivot: Vec<usize>,
}

/// LINPACK dqrdc2 (R's modified version with limited pivoting)
pub fn dqrdc2(mut x: Vec<f64>, n: usize, p: usize, tol: f64) -> Qr {
    let mut qraux = vec![0.0; p];
    let mut work1 = vec![0.0; p];
    let mut work2 = vec![0.0; p];
    let mut jpvt: Vec<usize> = (0..p).collect();
    if n > 0 {
        for j in 0..p {
            qraux[j] = dnrm2(&x[j * n..j * n + n]);
            work1[j] = qraux[j];
            work2[j] = qraux[j];
            if work2[j] == 0.0 {
                work2[j] = 1.0;
            }
        }
    }
    let lup = n.min(p);
    let mut k = p + 1; // 1-based as in Fortran
    for l in 0..lup {
        // l is 0-based; Fortran l1 = l + 1
        while !(l + 1 >= k || qraux[l] >= work2[l] * tol) {
            // move column l to the end
            for i in 0..n {
                let t = x[l * n + i];
                for j in l + 1..p {
                    x[(j - 1) * n + i] = x[j * n + i];
                }
                x[(p - 1) * n + i] = t;
            }
            let i = jpvt[l];
            let t = qraux[l];
            let tt = work1[l];
            let ttt = work2[l];
            for j in l + 1..p {
                jpvt[j - 1] = jpvt[j];
                qraux[j - 1] = qraux[j];
                work1[j - 1] = work1[j];
                work2[j - 1] = work2[j];
            }
            jpvt[p - 1] = i;
            qraux[p - 1] = t;
            work1[p - 1] = tt;
            work2[p - 1] = ttt;
            k -= 1;
        }
        if l + 1 == n {
            break;
        }
        let ll = l * n + l;
        let mut nrmxl = dnrm2(&x[ll..l * n + n]);
        if nrmxl == 0.0 {
            continue;
        }
        if x[ll] != 0.0 {
            nrmxl = nrmxl.abs() * x[ll].signum();
        }
        let sc = 1.0 / nrmxl;
        for i in l..n {
            x[l * n + i] *= sc;
        }
        x[ll] += 1.0;
        for j in l + 1..p {
            let t = {
                let (a, b) = (&x[ll..l * n + n], &x[j * n + l..j * n + n]);
                -ddot(a, b) / x[ll]
            };
            for i in l..n {
                x[j * n + i] += t * x[l * n + i];
            }
            if qraux[j] != 0.0 {
                let r = x[j * n + l].abs() / qraux[j];
                let mut tt = 1.0 - r * r;
                tt = tt.max(0.0);
                let t = tt;
                if t.abs() < 1e-6 {
                    qraux[j] = dnrm2(&x[j * n + l + 1..j * n + n]);
                    work1[j] = qraux[j];
                } else {
                    qraux[j] *= t.sqrt();
                }
            }
        }
        qraux[l] = x[ll];
        x[ll] = -nrmxl;
    }
    let rank = (k - 1).min(n);
    Qr {
        qr: x,
        n,
        p,
        rank,
        qraux,
        pivot: jpvt,
    }
}

impl Qr {
    /// apply Q' to y (dqrsl's qty)
    pub fn qty(&self, y: &[f64]) -> Vec<f64> {
        let n = self.n;
        let k = self.rank;
        let mut qty = y.to_vec();
        let ju = k.min(n - 1);
        for j in 0..ju {
            if self.qraux[j] == 0.0 {
                continue;
            }
            let mut col = self.qr[j * n + j..j * n + n].to_vec();
            col[0] = self.qraux[j];
            let t = -ddot(&col, &qty[j..]) / col[0];
            for i in 0..n - j {
                qty[j + i] += t * col[i];
            }
        }
        qty
    }

    /// dqrsl job 1110: qty, coefficients b (length k) and residuals
    pub fn solve(&self, y: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let n = self.n;
        let k = self.rank;
        let ju = k.min(n - 1);
        if ju == 0 {
            // n == 1 (or k == 0)
            let qty = y.to_vec();
            let mut b = vec![0.0; k];
            if k > 0 {
                b[0] = y[0] / self.qr[0];
            }
            let mut rsd = vec![0.0; n];
            if k == 0 {
                rsd = y.to_vec();
            }
            return (qty, b, rsd);
        }
        let qty = self.qty(y);
        let mut b: Vec<f64> = qty[..k].to_vec();
        let mut rsd = vec![0.0; n];
        rsd[k..n].copy_from_slice(&qty[k..n]);
        for jj in 0..k {
            let j = k - 1 - jj;
            let d = self.qr[j * n + j];
            if d == 0.0 {
                break;
            }
            b[j] /= d;
            if j > 0 {
                let t = -b[j];
                for i in 0..j {
                    b[i] += t * self.qr[j * n + i];
                }
            }
        }
        for jj in 0..ju {
            let j = ju - 1 - jj;
            if self.qraux[j] == 0.0 {
                continue;
            }
            let mut col = self.qr[j * n + j..j * n + n].to_vec();
            col[0] = self.qraux[j];
            let t = -ddot(&col, &rsd[j..]) / col[0];
            for i in 0..n - j {
                rsd[j + i] += t * col[i];
            }
        }
        (qty, b, rsd)
    }

    /// chol2inv(qr, size = rank): (R'R)^{-1} via LAPACK dpotri (k x k,
    /// column-major, both triangles filled)
    pub fn chol2inv(&self) -> Vec<f64> {
        let k = self.rank;
        let n = self.n;
        let mut a = vec![0.0; k * k];
        for j in 0..k {
            for i in 0..=j {
                a[j * k + i] = self.qr[j * n + i];
            }
        }
        chol2inv_upper(&mut a, k);
        a
    }
}

/// dpotri("U") on the upper triangle of a (k x k column-major), then the
/// lower triangle filled from the upper (as R's La_chol2inv)
pub fn chol2inv_upper(a: &mut [f64], k: usize) {
    // dtrti2: upper, non-unit
    for j in 0..k {
        a[j * k + j] = 1.0 / a[j * k + j];
        let ajj = -a[j * k + j];
        // dtrmv upper, no transpose, non-unit on x = a(0..j, j)
        for jj in 0..j {
            let xj = a[j * k + jj];
            if xj != 0.0 {
                let temp = xj;
                for i in 0..jj {
                    a[j * k + i] += temp * a[jj * k + i];
                }
                a[j * k + jj] = xj * a[jj * k + jj];
            }
        }
        for i in 0..j {
            a[j * k + i] *= ajj;
        }
    }
    // dlauu2: upper, U * U'
    for i in 0..k {
        let aii = a[i * k + i];
        if i + 1 < k {
            // ddot over row i from column i to k-1 (stride lda: sequential)
            let mut s = 0.0;
            for c in i..k {
                s += a[c * k + i] * a[c * k + i];
            }
            a[i * k + i] = s;
            // dgemv N: y(0..i) = aii*y + A(0..i, i+1..k) * x, x = row i cols i+1..
            if i > 0 {
                if aii != 1.0 {
                    if aii == 0.0 {
                        for r in 0..i {
                            a[i * k + r] = 0.0;
                        }
                    } else {
                        for r in 0..i {
                            a[i * k + r] *= aii;
                        }
                    }
                }
                for c in i + 1..k {
                    let temp = a[c * k + i];
                    for r in 0..i {
                        a[i * k + r] += temp * a[c * k + r];
                    }
                }
            }
        } else {
            for r in 0..=i {
                a[i * k + r] *= aii;
            }
        }
    }
    for j in 0..k {
        for i in j + 1..k {
            a[j * k + i] = a[i * k + j];
        }
    }
}

/// lm.fit(x, y) for one response
pub struct LmFit {
    /// coefficients in the original column order (NaN = NA when aliased)
    pub coef: Vec<f64>,
    pub effects: Vec<f64>,
    pub residuals: Vec<f64>,
    pub fitted: Vec<f64>,
    pub rank: usize,
}

pub fn lm_fit_qr(qr: &Qr, y: &[f64]) -> LmFit {
    let (qty, b, rsd) = qr.solve(y);
    let p = qr.p;
    let mut c = vec![0.0; p];
    c[..qr.rank].copy_from_slice(&b);
    for j in qr.rank..p {
        c[j] = f64::NAN;
    }
    let mut coef = vec![0.0; p];
    for j in 0..p {
        coef[qr.pivot[j]] = c[j];
    }
    let fitted = y.iter().zip(&rsd).map(|(a, b)| a - b).collect();
    LmFit {
        coef,
        effects: qty,
        residuals: rsd,
        fitted,
        rank: qr.rank,
    }
}

pub fn lm_fit(x: &[f64], n: usize, p: usize, y: &[f64]) -> (LmFit, Qr) {
    let qr = dqrdc2(x.to_vec(), n, p, 1e-7);
    (lm_fit_qr(&qr, y), qr)
}

// ------------------------------------------------------------ R utilities

/// R's order(x) (radix: stable, NA/NaN last); decreasing keeps ties in
/// their original order too
pub fn r_order(x: &[f64], decreasing: bool) -> Vec<usize> {
    let mut o: Vec<usize> = (0..x.len()).collect();
    o.sort_by(|&a, &b| {
        let (xa, xb) = (x[a], x[b]);
        match (xa.is_nan(), xb.is_nan()) {
            (true, true) => std::cmp::Ordering::Equal,
            (true, false) => std::cmp::Ordering::Greater,
            (false, true) => std::cmp::Ordering::Less,
            _ => {
                if decreasing {
                    xb.partial_cmp(&xa).unwrap()
                } else {
                    xa.partial_cmp(&xb).unwrap()
                }
            }
        }
    });
    o
}

/// R's median (no NAs)
pub fn r_median(x: &[f64]) -> f64 {
    let n = x.len();
    if n == 0 {
        return f64::NAN;
    }
    let mut s = x.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let half = (n + 1) / 2;
    if n % 2 == 1 {
        s[half - 1]
    } else {
        rmean(&[s[half - 1], s[half]])
    }
}

/// quantile(x, probs, type = 7)
pub fn r_quantile7(x: &[f64], probs: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut s = x.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    probs
        .iter()
        .map(|&p| {
            let p = p.min(1.0).max(0.0);
            let index = 1.0 + (n.max(1) - 1) as f64 * p;
            let lo = index.floor();
            let hi = index.ceil();
            let qs = s[lo as usize - 1];
            let xh = s[hi as usize - 1];
            if index > lo && xh != qs {
                let h = index - lo;
                (1.0 - h) * qs + h * xh
            } else {
                qs
            }
        })
        .collect()
}

// ------------------------------------------------------------ splines::ns

struct Spl<'a> {
    knots: &'a [f64],
    ord: usize,
    curs: isize,
    boundary: bool,
    ldel: [f64; 3],
    rdel: [f64; 3],
}

impl<'a> Spl<'a> {
    fn set_cursor(&mut self, x: f64) -> isize {
        let nk = self.knots.len();
        self.curs = -1;
        self.boundary = false;
        for i in 0..nk {
            if self.knots[i] >= x {
                self.curs = i as isize;
            }
            if self.knots[i] > x {
                break;
            }
        }
        let last = (nk - self.ord) as isize;
        if self.curs > last && x == self.knots[last as usize] {
            self.boundary = true;
            self.curs = last;
        }
        self.curs
    }
    fn diff_table(&mut self, x: f64, ndiff: usize) {
        let c = self.curs as usize;
        for i in 0..ndiff {
            self.rdel[i] = self.knots[c + i] - x;
            self.ldel[i] = x - self.knots[c - (i + 1)];
        }
    }
    fn basis_funcs(&mut self, x: f64, b: &mut [f64]) {
        let ordm1 = self.ord - 1;
        self.diff_table(x, ordm1);
        b[0] = 1.0;
        for j in 1..=ordm1 {
            let mut saved = 0.0;
            for r in 0..j {
                let den = self.rdel[r] + self.ldel[j - 1 - r];
                if den != 0.0 {
                    let term = b[r] / den;
                    b[r] = saved + self.rdel[r] * term;
                    saved = self.ldel[j - 1 - r] * term;
                } else {
                    if r != 0 || self.rdel[r] != 0.0 {
                        b[r] = saved;
                    }
                    saved = 0.0;
                }
            }
            b[j] = saved;
        }
    }
    fn evaluate(&mut self, a: &mut [f64], x: f64, nder: usize) -> f64 {
        let ti = self.curs as usize;
        let mut outer = self.ord - 1;
        if self.boundary && nder == self.ord - 1 {
            return 0.0;
        }
        for _ in 0..nder {
            for k in 0..outer {
                // lpt = ti - outer + k
                let lpt = ti - outer + k;
                a[k] =
                    outer as f64 * (a[k + 1] - a[k]) / (self.knots[lpt + outer] - self.knots[lpt]);
            }
            outer -= 1;
        }
        self.diff_table(x, outer);
        while outer > 0 {
            outer -= 1;
            // apt = a, lpt = ldel + outer, rpt = rdel, inner = outer + 1
            for k in 0..=outer {
                let l = self.ldel[outer - k];
                let r = self.rdel[k];
                a[k] = (a[k + 1] * l + a[k] * r) / (r + l);
            }
        }
        a[0]
    }
}

/// splineDesign(knots, x, ord = 4, derivs) for x inside the knots: n x
/// (nk - 4) column-major
fn spline_design(knots: &[f64], x: &[f64], derivs: &[usize]) -> Vec<f64> {
    let ord = 4;
    let nk = knots.len();
    let ncoef = nk - ord;
    let nx = x.len();
    let mut out = vec![0.0; nx * ncoef];
    let mut sp = Spl {
        knots,
        ord,
        curs: 0,
        boundary: false,
        ldel: [0.0; 3],
        rdel: [0.0; 3],
    };
    for i in 0..nx {
        sp.set_cursor(x[i]);
        let io = sp.curs - ord as isize;
        let der = derivs[i % derivs.len()];
        let mut v = [0.0; 4];
        if io < 0 || io > nk as isize {
            v = [f64::NAN; 4];
        } else if der > 0 {
            for ii in 0..ord {
                let mut a = [0.0; 5];
                a[ii] = 1.0;
                v[ii] = sp.evaluate(&mut a, x[i], der);
            }
        } else {
            sp.basis_funcs(x[i], &mut v);
        }
        for j in 0..ord {
            let col = io as usize + j;
            if col < ncoef {
                out[col * nx + i] = v[j];
            }
        }
    }
    out
}

/// a natural cubic spline basis: ns(x, df, intercept = TRUE) and
/// predict(<ns>, newx)
pub struct NsBasis {
    aknots: Vec<f64>,
    boundary: [f64; 2],
    qr_const: Qr,
    pub ncol: usize,
}

impl NsBasis {
    pub fn new(x: &[f64], df: usize) -> NsBasis {
        let mut mn = x[0];
        let mut mx = x[0];
        for &v in x {
            mn = mn.min(v);
            mx = mx.max(v);
        }
        let boundary = [mn, mx];
        let niknots = df as isize - 2;
        let niknots = niknots.max(0) as usize;
        let mut knots = Vec::new();
        if niknots > 0 {
            let lout = niknots + 2;
            let by = 1.0 / (lout - 1) as f64;
            let probs: Vec<f64> = (1..lout - 1).map(|i| i as f64 * by).collect();
            knots = r_quantile7(x, &probs);
            // shove interior knots matching the boundary inside
            let lr = [
                knots.iter().any(|&k| k == boundary[0])
                    && knots.iter().cloned().fold(f64::INFINITY, f64::min) == boundary[0],
                knots.iter().any(|&k| k == boundary[1])
                    && knots.iter().cloned().fold(f64::NEG_INFINITY, f64::max) == boundary[1],
            ];
            if lr[0] {
                let piv = boundary[0];
                let m = knots
                    .iter()
                    .cloned()
                    .filter(|&k| k > piv)
                    .fold(f64::INFINITY, f64::min);
                for k in knots.iter_mut() {
                    if *k == piv {
                        *k += (m - piv) / 8.0;
                    }
                }
            }
            if lr[1] {
                let piv = boundary[1];
                let m = knots
                    .iter()
                    .cloned()
                    .filter(|&k| k < piv)
                    .fold(f64::NEG_INFINITY, f64::max);
                for k in knots.iter_mut() {
                    if *k == piv {
                        *k -= (piv - m) / 8.0;
                    }
                }
            }
        }
        let mut aknots = vec![boundary[0]; 4];
        aknots.extend(vec![boundary[1]; 4]);
        aknots.extend(knots.iter().cloned());
        aknots.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let nb = niknots + 4;
        let cst = spline_design(&aknots, &boundary, &[2, 2]); // 2 x nb
        // t(const): nb x 2
        let mut tc = vec![0.0; nb * 2];
        for r in 0..2 {
            for c in 0..nb {
                tc[r * nb + c] = cst[c * 2 + r];
            }
        }
        let qr_const = dqrdc2(tc, nb, 2, 1e-7);
        NsBasis {
            aknots,
            boundary,
            qr_const,
            ncol: nb - 2,
        }
    }

    /// the basis at x: x.len() x ncol column-major
    pub fn eval(&self, x: &[f64]) -> Vec<f64> {
        let nb = self.ncol + 2;
        let nx = x.len();
        let mut basis = vec![0.0; nx * nb];
        let inside: Vec<usize> = (0..nx)
            .filter(|&i| !(x[i] < self.boundary[0] || x[i] > self.boundary[1]))
            .collect();
        let xin: Vec<f64> = inside.iter().map(|&i| x[i]).collect();
        let bi = spline_design(&self.aknots, &xin, &[0]);
        for (r, &i) in inside.iter().enumerate() {
            for c in 0..nb {
                basis[c * nx + i] = bi[c * xin.len() + r];
            }
        }
        for side in 0..2 {
            let piv = self.boundary[side];
            let rows: Vec<usize> = (0..nx)
                .filter(|&i| if side == 0 { x[i] < piv } else { x[i] > piv })
                .collect();
            if rows.is_empty() {
                continue;
            }
            let tt = spline_design(&self.aknots, &[piv, piv], &[0, 1]); // 2 x nb
            for &i in &rows {
                let d = x[i] - piv;
                for c in 0..nb {
                    basis[c * nx + i] = 1.0 * tt[c * 2] + d * tt[c * 2 + 1];
                }
            }
        }
        // t(qr.qty(qr.const, t(basis)))[, -(1:2)]
        let mut out = vec![0.0; nx * self.ncol];
        let mut row = vec![0.0; nb];
        for i in 0..nx {
            for c in 0..nb {
                row[c] = basis[c * nx + i];
            }
            let q = self.qr_const.qty(&row);
            for c in 0..self.ncol {
                out[c * nx + i] = q[c + 2];
            }
        }
        out
    }
}

// ------------------------------------------------------------ squeezeVar

pub fn trigamma_inverse(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if x < 0.0 {
        return f64::NAN;
    }
    if x > 1e7 {
        return 1.0 / x.sqrt();
    }
    if x < 1e-6 {
        return 1.0 / x;
    }
    let mut y = 0.5 + 1.0 / x;
    let mut iter = 0;
    loop {
        iter += 1;
        let tri = trigamma(y);
        let dif = tri * (1.0 - tri / x) / psigamma(y, 2.0);
        y += dif;
        if -dif / y < 1e-8 {
            break;
        }
        if iter > 50 {
            break;
        }
    }
    y
}

/// fitFDist(x, df1, covariate): (scale per element, df2)
pub fn fit_f_dist(x: &[f64], df1: &[f64], covariate: Option<&[f64]>) -> (Vec<f64>, f64) {
    let n = x.len();
    if n == 0 {
        return (vec![], f64::NAN);
    }
    if n == 1 {
        return (vec![x[0]], 0.0);
    }
    let df1v = |i: usize| if df1.len() == 1 { df1[0] } else { df1[i] };
    let mut ok: Vec<bool> = (0..n)
        .map(|i| df1v(i).is_finite() && df1v(i) > 1e-15)
        .collect();
    if df1.len() == 1 && !ok[0] {
        return (vec![f64::NAN; n], f64::NAN);
    }
    let mut cov: Option<Vec<f64>> = covariate.map(|c| c.to_vec());
    if let Some(c) = cov.as_mut() {
        let fin: Vec<f64> = c.iter().cloned().filter(|v| v.is_finite()).collect();
        if fin.len() < c.len() {
            if !fin.is_empty() {
                let lo = fin.iter().cloned().fold(f64::INFINITY, f64::min);
                let hi = fin.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                for v in c.iter_mut() {
                    if *v == f64::NEG_INFINITY {
                        *v = lo - 1.0;
                    } else if *v == f64::INFINITY {
                        *v = hi + 1.0;
                    }
                }
            } else {
                for v in c.iter_mut() {
                    *v = v.signum();
                }
            }
        }
    }
    for i in 0..n {
        ok[i] = ok[i] && x[i].is_finite() && x[i] > -1e-15;
    }
    let nok = ok.iter().filter(|&&b| b).count();
    if nok == 1 {
        let v = x[ok.iter().position(|&b| b).unwrap()];
        return (vec![v; n], 0.0);
    }
    let notallok = nok < n;
    let idx: Vec<usize> = (0..n).filter(|&i| ok[i]).collect();
    let mut xs: Vec<f64> = idx.iter().map(|&i| x[i]).collect();
    let d1: Vec<f64> = idx.iter().map(|&i| df1v(i)).collect();
    let covok: Option<Vec<f64>> = cov.as_ref().map(|c| idx.iter().map(|&i| c[i]).collect());
    let mut splinedf = 1usize;
    if let Some(c) = covok.as_ref() {
        splinedf = 1 + (nok >= 3) as usize + (nok >= 6) as usize + (nok >= 30) as usize;
        let mut u = c.clone();
        u.sort_by(|a, b| a.partial_cmp(b).unwrap());
        u.dedup();
        splinedf = splinedf.min(u.len());
        if splinedf < 2 {
            let (s, d) = fit_f_dist(&xs, &d1, None);
            return (vec![s[0]; n], d);
        }
    }
    for v in xs.iter_mut() {
        *v = v.max(0.0);
    }
    let mut m = r_median(&xs);
    if m == 0.0 {
        m = 1.0;
    }
    let floor = 1e-5 * m;
    for v in xs.iter_mut() {
        *v = v.max(floor);
    }
    let e: Vec<f64> = xs
        .iter()
        .zip(&d1)
        .map(|(&xv, &d)| xv.ln() - digamma(d / 2.0) + (d / 2.0).ln())
        .collect();
    let mtri = rmean(&d1.iter().map(|&d| trigamma(d / 2.0)).collect::<Vec<_>>());
    match covok {
        None => {
            let emean = rmean(&e);
            let sq: Vec<f64> = e.iter().map(|&v| (v - emean) * (v - emean)).collect();
            let evar = rsum(&sq) / (nok - 1) as f64 - mtri;
            if evar > 0.0 {
                let df2 = 2.0 * trigamma_inverse(evar);
                let s20 = (emean + digamma(df2 / 2.0) - (df2 / 2.0).ln()).exp();
                (vec![s20; n], df2)
            } else {
                (vec![rmean(&xs); n], f64::INFINITY)
            }
        }
        Some(c) => {
            let ns = NsBasis::new(&c, splinedf);
            let design = ns.eval(&c);
            let (fit, _) = lm_fit(&design, nok, ns.ncol, &e);
            let mut emean = vec![0.0; n];
            if notallok {
                for (k, &i) in idx.iter().enumerate() {
                    emean[i] = fit.fitted[k];
                }
                let bad: Vec<usize> = (0..n).filter(|&i| !ok[i]).collect();
                let cbad: Vec<f64> = bad.iter().map(|&i| cov.as_ref().unwrap()[i]).collect();
                let d2 = ns.eval(&cbad);
                for (r, &i) in bad.iter().enumerate() {
                    // design2 %*% coefficients
                    let mut s = 0.0;
                    for c in 0..ns.ncol {
                        s += d2[c * cbad.len() + r] * fit.coef[c];
                    }
                    emean[i] = s;
                }
            } else {
                emean = fit.fitted.clone();
            }
            let rk = fit.rank;
            let sq: Vec<f64> = fit.effects[rk..].iter().map(|&v| v * v).collect();
            let evar = rmean(&sq) - mtri;
            if evar > 0.0 {
                let df2 = 2.0 * trigamma_inverse(evar);
                let a = digamma(df2 / 2.0);
                let b = (df2 / 2.0).ln();
                (emean.iter().map(|&m| (m + a - b).exp()).collect(), df2)
            } else {
                (emean.iter().map(|&m| m.exp()).collect(), f64::INFINITY)
            }
        }
    }
}

pub struct Squeezed {
    pub df_prior: f64,
    pub var_prior: Vec<f64>,
    pub var_post: Vec<f64>,
}

/// squeezeVar(var, df, covariate) (robust = FALSE)
pub fn squeeze_var(var: &[f64], df: &[f64], covariate: Option<&[f64]>) -> Squeezed {
    let n = var.len();
    if n == 1 {
        return Squeezed {
            df_prior: 0.0,
            var_prior: var.to_vec(),
            var_post: var.to_vec(),
        };
    }
    let mut var = var.to_vec();
    if df.len() > 1 {
        for i in 0..n {
            if df[i] == 0.0 {
                var[i] = 0.0;
            }
        }
    }
    let (scale, df2) = fit_f_dist(&var, df, covariate);
    let dfv = |i: usize| if df.len() == 1 { df[0] } else { df[i] };
    let var_post = if df2.is_finite() {
        (0..n)
            .map(|i| (dfv(i) * var[i] + df2 * scale[i]) / (dfv(i) + df2))
            .collect()
    } else {
        scale.clone()
    };
    Squeezed {
        df_prior: df2,
        var_prior: scale,
        var_post,
    }
}

// ------------------------------------------------------------ eigen

/// LAPACK dlaev2: eigen decomposition of [[a, b], [b, c]]
fn dlaev2(a: f64, b: f64, c: f64) -> (f64, f64, f64, f64) {
    let sm = a + c;
    let df = a - c;
    let adf = df.abs();
    let tb = b + b;
    let ab = tb.abs();
    let (acmx, acmn) = if a.abs() > c.abs() { (a, c) } else { (c, a) };
    let rt = if adf > ab {
        adf * (1.0 + (ab / adf) * (ab / adf)).sqrt()
    } else if adf < ab {
        ab * (1.0 + (adf / ab) * (adf / ab)).sqrt()
    } else {
        ab * 2f64.sqrt()
    };
    let (rt1, rt2, sgn1);
    if sm < 0.0 {
        rt1 = 0.5 * (sm - rt);
        sgn1 = -1;
        rt2 = (acmx / rt1) * acmn - (b / rt1) * b;
    } else if sm > 0.0 {
        rt1 = 0.5 * (sm + rt);
        sgn1 = 1;
        rt2 = (acmx / rt1) * acmn - (b / rt1) * b;
    } else {
        rt1 = 0.5 * rt;
        rt2 = -0.5 * rt;
        sgn1 = 1;
    }
    let (cs, sgn2) = if df >= 0.0 {
        (df + rt, 1)
    } else {
        (df - rt, -1)
    };
    let acs = cs.abs();
    let (mut cs1, mut sn1);
    if acs > ab {
        let ct = -tb / cs;
        sn1 = 1.0 / (1.0 + ct * ct).sqrt();
        cs1 = ct * sn1;
    } else if ab == 0.0 {
        cs1 = 1.0;
        sn1 = 0.0;
    } else {
        let tn = -cs / tb;
        cs1 = 1.0 / (1.0 + tn * tn).sqrt();
        sn1 = tn * cs1;
    }
    if sgn1 == sgn2 {
        let tn = cs1;
        cs1 = -sn1;
        sn1 = tn;
    }
    (rt1, rt2, cs1, sn1)
}

/// eigen(x, symmetric = TRUE): values decreasing, vectors as columns
/// (column-major). 2 x 2 follows LAPACK dsyevr (dsytd2 is the identity,
/// dstemr's n = 2 branch with dlaev2) exactly; larger matrices use cyclic
/// Jacobi rotations.
pub fn sym_eigen(a: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    if n == 2 {
        let (mut r1, mut r2, cs, sn) = dlaev2(a[0], a[1], a[3]);
        let mut swap = false;
        if r1 < r2 {
            std::mem::swap(&mut r1, &mut r2);
            swap = true;
        }
        let z1 = if swap { [cs, sn] } else { [-sn, cs] }; // for r2
        let z2 = if swap { [-sn, cs] } else { [cs, sn] }; // for r1
        let (mut w, mut z) = ([r2, r1], [z1, z2]);
        if w[1] < w[0] {
            w.swap(0, 1);
            z.swap(0, 1);
        }
        // R reverses to decreasing order
        return (vec![w[1], w[0]], vec![z[1][0], z[1][1], z[0][0], z[0][1]]);
    }
    let mut m = a.to_vec();
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _ in 0..100 {
        let mut off = 0.0;
        for p in 0..n {
            for q in p + 1..n {
                off += m[q * n + p] * m[q * n + p];
            }
        }
        if off == 0.0 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = m[q * n + p];
                if apq == 0.0 {
                    continue;
                }
                let app = m[p * n + p];
                let aqq = m[q * n + q];
                let theta = (aqq - app) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let mkp = m[p * n + k];
                    let mkq = m[q * n + k];
                    m[p * n + k] = c * mkp - s * mkq;
                    m[q * n + k] = s * mkp + c * mkq;
                }
                for k in 0..n {
                    let mpk = m[k * n + p];
                    let mqk = m[k * n + q];
                    m[k * n + p] = c * mpk - s * mqk;
                    m[k * n + q] = s * mpk + c * mqk;
                }
                for k in 0..n {
                    let vkp = v[p * n + k];
                    let vkq = v[q * n + k];
                    v[p * n + k] = c * vkp - s * vkq;
                    v[q * n + k] = s * vkp + c * vkq;
                }
            }
        }
    }
    let vals: Vec<f64> = (0..n).map(|i| m[i * n + i]).collect();
    let o = r_order(&vals, true);
    let mut ov = Vec::with_capacity(n);
    let mut vecs = vec![0.0; n * n];
    for (c, &j) in o.iter().enumerate() {
        ov.push(vals[j]);
        vecs[c * n..c * n + n].copy_from_slice(&v[j * n..j * n + n]);
    }
    (ov, vecs)
}

// ------------------------------------------------------------ the engine

/// levels of a factor: unique values sorted in byte order
pub fn factor_levels(x: &[String]) -> Vec<String> {
    let mut l: Vec<String> = x.to_vec();
    l.sort();
    l.dedup();
    l
}

/// R's make.names for a column name
pub fn make_name(s: &str) -> String {
    let mut out: String = s
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '.' || c == '_' {
                c
            } else {
                '.'
            }
        })
        .collect();
    let first = out.chars().next();
    let bad = match first {
        None => true,
        Some(c) => {
            c.is_ascii_digit()
                || c == '_'
                || (c == '.' && out[1..].starts_with(|d: char| d.is_ascii_digit()))
        }
    };
    if bad {
        out = format!("X{}", out);
    }
    out
}

/// model.matrix(~Treatment) or model.matrix(~Batch+Treatment): column-major
/// n x p and the column names
pub fn model_matrix(
    treatment: &[String],
    batch: Option<&[String]>,
) -> (Vec<f64>, usize, Vec<String>) {
    let n = treatment.len();
    let mut cols: Vec<Vec<f64>> = vec![vec![1.0; n]];
    let mut names = vec!["(Intercept)".to_string()];
    let mut add = |name: &str, f: &[String]| {
        let lev = factor_levels(f);
        for l in &lev[1..] {
            cols.push(f.iter().map(|v| (v == l) as i32 as f64).collect());
            names.push(format!("{}{}", name, l));
        }
    };
    if let Some(b) = batch {
        add("Batch", b);
    }
    add("Treatment", treatment);
    let p = cols.len();
    let mut x = Vec::with_capacity(n * p);
    for c in cols {
        x.extend(c);
    }
    (x, p, names)
}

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

/// write.table's rendering of a number (NA for NaN that stands for NA)
fn num(v: f64) -> String {
    if v.is_nan() { "NA".into() } else { r_num(v) }
}

/// the limma table: header row then the rows in topTable's order, each cell
/// already as write.table writes it (strings quoted)
pub fn limma_table(
    ids: &[String],
    data: &[Vec<f64>],
    treatment: &[String],
    batch: Option<&[String]>,
) -> Result<Vec<Vec<String>>, String> {
    let ng = data.len();
    let ns = treatment.len();
    if ng == 0 {
        return Err("expression matrix has zero rows".into());
    }
    for r in data {
        if r.len() != ns {
            return Err(
                "row dimension of design doesn't match column dimension of data object".into(),
            );
        }
    }
    let (design, p, coef_names) = model_matrix(treatment, batch);
    let n = ns;
    // Amean = rowMeans(na.rm = TRUE)
    let amean: Vec<f64> = data
        .iter()
        .map(|r| {
            let mut s = LSum::new();
            let mut c = 0usize;
            for &v in r {
                if !v.is_nan() {
                    s.add(v);
                    c += 1;
                }
            }
            s.div(c as f64)
        })
        .collect();
    let qr = dqrdc2(design.clone(), n, p, 1e-7);
    if qr.rank < p {
        return Err(
            "design matrix not of full rank (non-estimable coefficients are not supported)".into(),
        );
    }
    let mut coef = vec![vec![f64::NAN; p]; ng];
    let mut su = vec![vec![f64::NAN; p]; ng];
    let mut sigma = vec![f64::NAN; ng];
    let mut dfres = vec![0.0; ng];
    let all_finite = data.iter().all(|r| r.iter().all(|v| v.is_finite()));
    let cov = qr.chol2inv();
    if all_finite {
        let sd: Vec<f64> = (0..p).map(|j| cov[j * p + j].sqrt()).collect();
        let df = (n - qr.rank) as f64;
        for g in 0..ng {
            let f = lm_fit_qr(&qr, &data[g]);
            coef[g] = f.coef;
            for j in 0..qr.rank {
                su[g][qr.pivot[j]] = sd[j];
            }
            if n > qr.rank {
                // colMeans(effects[(rank+1):n, ]^2)
                let mut s = LSum::new();
                for &e in &f.effects[qr.rank..] {
                    s.add(e * e);
                }
                sigma[g] = s.div((n - qr.rank) as f64).sqrt();
            }
            dfres[g] = df;
        }
    } else {
        for g in 0..ng {
            let obs: Vec<usize> = (0..n).filter(|&i| data[g][i].is_finite()).collect();
            if obs.is_empty() {
                continue;
            }
            let no = obs.len();
            let mut x = vec![0.0; no * p];
            for j in 0..p {
                for (r, &i) in obs.iter().enumerate() {
                    x[j * no + r] = design[j * n + i];
                }
            }
            let y: Vec<f64> = obs.iter().map(|&i| data[g][i]).collect();
            let (f, fq) = lm_fit(&x, no, p, &y);
            let rk = fq.rank;
            let c2 = fq.chol2inv();
            let mut k = 0;
            for j in 0..p {
                if !f.coef[j].is_nan() {
                    su[g][j] = c2[k * rk + k].sqrt();
                    k += 1;
                }
            }
            coef[g] = f.coef.clone();
            dfres[g] = (no - rk) as f64;
            if no > rk {
                let sq: Vec<f64> = f.effects[rk..].iter().map(|&e| e * e).collect();
                sigma[g] = rmean(&sq).sqrt();
            }
        }
    }
    // ---- eBayes
    if dfres.iter().cloned().fold(0.0, f64::max) == 0.0 {
        return Err("No residual degrees of freedom in linear model fits".into());
    }
    if !sigma.iter().any(|s| s.is_finite()) {
        return Err("No finite residual standard deviations".into());
    }
    let s2: Vec<f64> = sigma.iter().map(|&s| s * s).collect();
    let sq = squeeze_var(&s2, &dfres, None);
    let df_prior = sq.df_prior;
    let s2_prior = sq.var_prior[0];
    let s2_post = sq.var_post;
    let mut tstat = vec![vec![f64::NAN; p]; ng];
    for g in 0..ng {
        for j in 0..p {
            tstat[g][j] = coef[g][j] / su[g][j] / s2_post[g].sqrt();
        }
    }
    let df_pooled = {
        let mut s = LSum::new();
        for &d in &dfres {
            if !d.is_nan() {
                s.add(d);
            }
        }
        s.get()
    };
    let df_total: Vec<f64> = dfres
        .iter()
        .map(|&d| (d + df_prior).min(df_pooled))
        .collect();
    let pval: Vec<Vec<f64>> = (0..ng)
        .map(|g| {
            (0..p)
                .map(|j| 2.0 * rmath::pt(-tstat[g][j].abs(), df_total[g], true, false))
                .collect()
        })
        .collect();
    let test: Vec<usize> = (0..p).filter(|&j| coef_names[j] != "(Intercept)").collect();
    let proportion = 0.01f64;
    let mut out: Vec<Vec<String>> = Vec::new();
    if test.len() == 1 {
        let j = test[0];
        // B-statistic for this coefficient
        let lim = [0.1f64 * 0.1 / s2_prior, 4.0f64 * 4.0 / s2_prior];
        let tcol: Vec<f64> = (0..ng).map(|g| tstat[g][j]).collect();
        let scol: Vec<f64> = (0..ng).map(|g| su[g][j]).collect();
        let mut v0 = tmixture_vector(&tcol, &scol, &df_total, proportion, lim);
        if v0.is_nan() {
            v0 = 1.0 / s2_prior;
        }
        let infdf = df_prior > 1e6;
        let lods: Vec<f64> = (0..ng)
            .map(|g| {
                let s = scol[g] * scol[g];
                let r = (s + v0) / s;
                let t2 = tcol[g] * tcol[g];
                let kernel = if infdf {
                    t2 * (1.0 - 1.0 / r) / 2.0
                } else {
                    (1.0 + df_total[g]) / 2.0 * ((t2 + df_total[g]) / (t2 / r + df_total[g])).ln()
                };
                (proportion / (1.0 - proportion)).ln() - r.ln() / 2.0 + kernel
            })
            .collect();
        let pv: Vec<Option<f64>> = (0..ng)
            .map(|g| {
                if pval[g][j].is_nan() {
                    None
                } else {
                    Some(pval[g][j])
                }
            })
            .collect();
        let adj = p_adjust_bh(&pv);
        let ord = r_order(&lods, true);
        out.push(
            ["TAD", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"]
                .iter()
                .map(|s| quote(s))
                .collect(),
        );
        for &g in &ord {
            out.push(vec![
                quote(&ids[g]),
                num(coef[g][j]),
                num(amean[g]),
                num(tcol[g]),
                num(pval[g][j]),
                num(adj[g].unwrap_or(f64::NAN)),
                num(lods[g]),
            ]);
        }
    } else {
        // fit[, coef]: moderated F on the tested coefficients
        let k = test.len();
        let mut cv = vec![0.0; k * k];
        for (a, &ja) in test.iter().enumerate() {
            for (b, &jb) in test.iter().enumerate() {
                cv[b * k + a] = cov[jb * p + ja];
            }
        }
        for i in 0..k {
            if cv[i * k + i] == 0.0 {
                cv[i * k + i] = 1.0;
            }
        }
        let is: Vec<f64> = (0..k).map(|i| (1.0 / cv[i * k + i]).sqrt()).collect();
        let mut cor = vec![0.0; k * k];
        for c in 0..k {
            for r in 0..k {
                cor[c * k + r] = is[r] * cv[c * k + r] * is[c];
            }
            cor[c * k + c] = 1.0;
        }
        let (vals, vecs) = sym_eigen(&cor, k);
        let r = vals.iter().filter(|&&v| v / vals[0] > 1e-8).count();
        let mut q = vec![0.0; k * r];
        for c in 0..r {
            let f = 1.0 / vals[c].sqrt();
            for i in 0..k {
                q[c * k + i] = vecs[c * k + i] * f / (r as f64).sqrt();
            }
        }
        let fstat: Vec<f64> = (0..ng)
            .map(|g| {
                let mut s = 0.0;
                for c in 0..r {
                    let mut z = 0.0;
                    for (i, &j) in test.iter().enumerate() {
                        z += tstat[g][j] * q[c * k + i];
                    }
                    s += z * z;
                }
                s
            })
            .collect();
        let df1 = r as f64;
        let df2: Vec<f64> = dfres.iter().map(|&d| df_prior + d).collect();
        let fp: Vec<f64> = (0..ng)
            .map(|g| {
                if df2[0] > 1e6 {
                    rmath::pchisq(df1 * fstat[g], df1, false, false)
                } else {
                    rmath::pf(fstat[g], df1, df2[g], false, false)
                }
            })
            .collect();
        let pv: Vec<Option<f64>> = fp
            .iter()
            .map(|&v| if v.is_nan() { None } else { Some(v) })
            .collect();
        let adj = p_adjust_bh(&pv);
        let ord = r_order(&fp, false);
        let mut h = vec![quote("TAD")];
        for &j in &test {
            h.push(quote(&make_name(&coef_names[j])));
        }
        for s in ["AveExpr", "F", "P.Value", "adj.P.Val"] {
            h.push(quote(s));
        }
        out.push(h);
        for &g in &ord {
            let mut row = vec![quote(&ids[g])];
            for &j in &test {
                row.push(num(coef[g][j]));
            }
            row.push(num(amean[g]));
            row.push(num(fstat[g]));
            row.push(num(fp[g]));
            row.push(num(adj[g].unwrap_or(f64::NAN)));
            out.push(row);
        }
    }
    Ok(out)
}

/// tmixture.vector
fn tmixture_vector(tstat: &[f64], su: &[f64], df: &[f64], proportion: f64, lim: [f64; 2]) -> f64 {
    let keep: Vec<usize> = (0..tstat.len()).filter(|&i| !tstat[i].is_nan()).collect();
    let mut t: Vec<f64> = keep.iter().map(|&i| tstat[i].abs()).collect();
    let s: Vec<f64> = keep.iter().map(|&i| su[i]).collect();
    let mut d: Vec<f64> = keep.iter().map(|&i| df[i]).collect();
    let ngenes = t.len();
    let ntarget = (proportion / 2.0 * ngenes as f64).ceil() as usize;
    if ntarget < 1 {
        return f64::NAN;
    }
    let p = (ntarget as f64 / ngenes as f64).max(proportion);
    let maxdf = d.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    for i in 0..ngenes {
        if d[i] < maxdf {
            let tail = rmath::pt(t[i], d[i], false, true);
            t[i] = rmath::qt(tail, maxdf, false, true);
            d[i] = maxdf;
        }
    }
    let o = r_order(&t, true);
    let mut v0 = Vec::with_capacity(ntarget);
    for (r0, &i) in o[..ntarget].iter().enumerate() {
        let ts = t[i];
        let v1 = s[i] * s[i];
        let r = (r0 + 1) as f64;
        let p0 = 2.0 * rmath::pt(ts, maxdf, false, false);
        let ptarget = ((r - 0.5) / ngenes as f64 - (1.0 - p) * p0) / p;
        let mut v = 0.0;
        if ptarget > p0 {
            let qtarget = rmath::qt(ptarget / 2.0, maxdf, false, false);
            let z = ts / qtarget;
            v = v1 * (z * z - 1.0);
        }
        v0.push(v.max(lim[0]).min(lim[1]));
    }
    rmean(&v0)
}

// ------------------------------------------------------------ files

/// split a read.delim line: tab-separated, surrounding double quotes removed
pub fn split_delim(line: &str) -> Vec<String> {
    let line = line.strip_suffix('\r').unwrap_or(line);
    line.split('\t')
        .map(|f| {
            let f = f.trim_matches(' ');
            if f.len() >= 2 && f.starts_with('"') && f.ends_with('"') {
                f[1..f.len() - 1].replace("\"\"", "\"")
            } else {
                f.to_string()
            }
        })
        .collect()
}

/// a numeric field as type.convert reads it (NA -> NaN)
pub fn parse_num(s: &str) -> Result<f64, String> {
    let t = s.trim();
    match t {
        "NA" | "" | "NaN" => Ok(f64::NAN),
        "Inf" | "inf" => Ok(f64::INFINITY),
        "-Inf" | "-inf" => Ok(f64::NEG_INFINITY),
        _ => rmath::r_strtod(t, false)
            .or_else(|| t.parse::<f64>().ok())
            .ok_or_else(|| format!("non-numeric value '{}'", s)),
    }
}

/// read.delim(file, row.names = 1): ids, column names, rows
pub fn read_matrix(path: &str) -> Result<(Vec<String>, Vec<String>, Vec<Vec<f64>>), String> {
    let txt = std::fs::read_to_string(path).map_err(|e| format!("{}: {}", path, e))?;
    let mut lines = txt.lines().filter(|l| !l.trim().is_empty());
    let header = split_delim(lines.next().ok_or("empty file")?);
    let mut ids = Vec::new();
    let mut rows = Vec::new();
    for l in lines {
        let f = split_delim(l);
        ids.push(f[0].clone());
        let mut r = Vec::with_capacity(f.len() - 1);
        for v in &f[1..] {
            r.push(parse_num(v)?);
        }
        rows.push(r);
    }
    let cols = header[1..].to_vec();
    Ok((ids, cols, rows))
}

/// read.delim(groups): (Treatment, Batch) by column name
pub fn read_groups(path: &str) -> Result<(Vec<String>, Option<Vec<String>>), String> {
    let txt = std::fs::read_to_string(path).map_err(|e| format!("{}: {}", path, e))?;
    let mut lines = txt.lines().filter(|l| !l.trim().is_empty());
    let header = split_delim(lines.next().ok_or("empty groups file")?);
    let ti = header
        .iter()
        .position(|h| h == "Treatment")
        .ok_or("groups file has no Treatment column")?;
    let bi = header.iter().position(|h| h == "Batch");
    let mut t = Vec::new();
    let mut b = Vec::new();
    for l in lines {
        let f = split_delim(l);
        t.push(f.get(ti).cloned().unwrap_or_default());
        if let Some(bi) = bi {
            b.push(f.get(bi).cloned().unwrap_or_default());
        }
    }
    Ok((t, bi.map(|_| b)))
}

pub fn write_rows(rows: &[Vec<String>]) -> String {
    let mut s = String::new();
    for r in rows {
        s.push_str(&r.join("\t"));
        s.push('\n');
    }
    s
}

/// homer-rs limma <data.txt> <groups.txt> [-batch]
pub fn limma_cmd(args: &[String]) {
    if args.len() < 2 {
        eprintln!("usage: homer-rs limma <data.txt> <groups.txt> [-o out.txt]");
        eprintln!("  runs model.matrix(~[Batch+]Treatment); lmFit; eBayes; topTable(n=Inf)");
        eprintln!("  (Batch is used when the groups file has a Batch column)");
        std::process::exit(1);
    }
    let mut out: Option<String> = None;
    let mut i = 2;
    while i < args.len() {
        if args[i] == "-o" && i + 1 < args.len() {
            out = Some(args[i + 1].clone());
            i += 1;
        }
        i += 1;
    }
    let run = || -> Result<String, String> {
        let t0 = std::time::Instant::now();
        let (ids, _cols, rows) = read_matrix(&args[0])?;
        let (t, b) = read_groups(&args[1])?;
        let t1 = std::time::Instant::now();
        let tab = limma_table(&ids, &rows, &t, b.as_deref())?;
        let t2 = std::time::Instant::now();
        let s = write_rows(&tab);
        if std::env::var("HOMER_RS_TIMING").is_ok() {
            eprintln!(
                "read {:?} fit {:?} write {:?}",
                t1 - t0,
                t2 - t1,
                t2.elapsed()
            );
        }
        Ok(s)
    };
    match run() {
        Ok(s) => match out {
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
        },
        Err(e) => {
            eprintln!("Error: {}", e);
            std::process::exit(1);
        }
    }
}

#[cfg(test)]
mod fmt_tests {
    /// r_num against write.table output for many numbers
    /// (reference/data/t15/rfmt_cases.tsv: hex float, R's text)
    #[test]
    fn r_num_matches_write_table() {
        let Ok(txt) = std::fs::read_to_string("/home/user/reference/data/t15/rfmt_cases.tsv")
        else {
            return;
        };
        let mut bad = 0;
        for l in txt.lines() {
            let (h, want) = l.split_once('\t').unwrap();
            let v = parse_hex(h);
            let got = crate::rfmt::r_num(v);
            if got != want {
                bad += 1;
                if bad < 10 {
                    eprintln!("{} {:e}: got {} want {}", h, v, got, want);
                }
            }
        }
        eprintln!("r_num mismatches: {}", bad);
        assert_eq!(bad, 0);
    }
    fn parse_hex(h: &str) -> f64 {
        let (neg, h) = match h.strip_prefix('-') {
            Some(r) => (true, r),
            None => (false, h),
        };
        let h = h.strip_prefix("0x").unwrap();
        let (m, e) = h.split_once('p').unwrap();
        let e: i32 = e.parse().unwrap();
        let (ip, fp) = m.split_once('.').unwrap_or((m, ""));
        let mut v = u64::from_str_radix(ip, 16).unwrap() as f64;
        let mut sc = 1.0 / 16.0;
        for c in fp.chars() {
            v += c.to_digit(16).unwrap() as f64 * sc;
            sc /= 16.0;
        }
        let r = if e > 1000 {
            v * 2f64.powi(1000) * 2f64.powi(e - 1000)
        } else if e < -1000 {
            v * 2f64.powi(-1000) * 2f64.powi(e + 1000)
        } else {
            v * 2f64.powi(e)
        };
        if neg { -r } else { r }
    }
}
