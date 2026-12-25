//! DESeq2 1.42 as HOMER runs it, without R:
//!
//! - analyzeRepeats.pl / annotatePeaks.pl `-vst`, `-rlog`: `vst()` or
//!   `rlog()` with `blind=TRUE` on `~Treatment`;
//! - getDiffExpression.pl: `DESeqDataSetFromMatrix(design = ~Treatment` or
//!   `~Batch+Treatment)`, size factors from DESeq2 or given (tagDirNorm),
//!   `DESeq()` (or estimateDispersions + nbinomWaldTest) and
//!   `results(dds, tidy=TRUE)` ([`deseq_results`]), and the normalized
//!   tables (`vst`/`rlog` with the design, or blind; [`transform_design`]).
//!
//! Ported from R/core.R, R/vst.R, R/rlog.R, R/fitNbinomGLMs.R, R/results.R
//! and src/DESeq2.cpp, operation by operation so that the numbers agree
//! with R's to the last bit: median-ratio size factors; gene-wise
//! dispersions (linearModelMu or the GLM fit, the Armijo line search of
//! fitDisp with the grid search for rows that do not converge); the
//! parametric trend (glm.fit with Gamma(identity)) or the local one (locfit,
//! see locfit.rs); the prior variance (trigamma, or the Monte-Carlo
//! estimate with R's RNG and loess for few residual degrees of freedom);
//! MAP dispersions; fitBeta's IRLS (LAPACK QR as armadillo calls it) with
//! optim's L-BFGS-B for rows that do not converge; Cook's distances,
//! replacement of outliers and refitting; the Wald test, independent
//! filtering and BH adjustment of results(). R's long double sums, LINPACK
//! dqrdc2, reference BLAS summation orders, armadillo's small-matrix
//! formulas and libm calls are reproduced where they matter. Where DESeq2
//! would take a branch that is not ported (optim for unstable rlog rows),
//! `Unported` is returned and the caller runs R instead.

use crate::locfit::Locfit;
use std::collections::HashMap;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Method {
    Vst,
    Rlog,
}

#[derive(Debug)]
pub enum Failure {
    /// DESeq2 stops with this error (HOMER then keeps the values it had)
    Error(String),
    /// DESeq2 would go down a path homer-rs does not implement
    Unported(String),
}

const MIN_DISP: f64 = 1e-8;

/// R's median
fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// estimateSizeFactorsForMatrix (type "ratio")
fn size_factors(y: &[Vec<f64>], m: usize) -> Result<Vec<f64>, Failure> {
    let lgm: Vec<f64> = y
        .iter()
        .map(|r| row_mean(&r.iter().map(|v| v.ln()).collect::<Vec<f64>>()))
        .collect();
    if lgm.iter().all(|v| v.is_infinite()) {
        return Err(Failure::Error(
            "every gene contains at least one zero, cannot compute log geometric means".into(),
        ));
    }
    Ok((0..m)
        .map(|j| {
            let mut d: Vec<f64> = y
                .iter()
                .zip(&lgm)
                .filter(|(r, g)| g.is_finite() && r[j] > 0.0)
                .map(|(r, g)| r[j].ln() - g)
                .collect();
            median(&mut d).exp()
        })
        .collect())
}

/// R's rowMeans for one row: a long double sum divided by the length
fn row_mean(v: &[f64]) -> f64 {
    let mut s = crate::rmath::LSum::new();
    for &x in v {
        s.add(x);
    }
    s.div(v.len() as f64)
}

/// R's mean(x)
fn r_mean(v: &[f64]) -> f64 {
    crate::rmath::rmean(v)
}

/// matrixStats::rowVars for one row (doubles throughout: the mean, refined
/// once, then the sum of squared deviations)
fn row_var(v: &[f64]) -> f64 {
    let n = v.len() as f64;
    let mut s = 0.0;
    for x in v {
        s += x;
    }
    let mut mu = s / n;
    if mu.is_finite() {
        let mut r = 0.0;
        for x in v {
            r += x - mu;
        }
        mu += r / n;
    }
    let mut q = 0.0;
    for x in v {
        let d = x - mu;
        q += d * d;
    }
    q / (n - 1.0)
}

/// R's seq(from, to, length.out = n) for n > 2
fn r_seq(from: f64, to: f64, n: usize) -> Vec<f64> {
    let by = (to - from) / (n - 1) as f64;
    let mut v = vec![from];
    for i in 1..n - 1 {
        v.push(from + i as f64 * by);
    }
    v.push(to);
    v
}

struct Data {
    /// counts of the rows that are not all zero
    y: Vec<Vec<f64>>,
    norm: Vec<Vec<f64>>,
    base_mean: Vec<f64>,
    m: usize,
    xim: f64,
}

impl Data {
    fn new(y: Vec<Vec<f64>>, sf: &[f64]) -> Data {
        let m = sf.len();
        let norm: Vec<Vec<f64>> = y
            .iter()
            .map(|r| r.iter().zip(sf).map(|(c, s)| c / s).collect())
            .collect();
        let base_mean: Vec<f64> = norm.iter().map(|r| row_mean(r)).collect();
        let inv: Vec<f64> = sf.iter().map(|s| 1.0 / s).collect();
        Data {
            y,
            norm,
            base_mean,
            m,
            xim: r_mean(&inv),
        }
    }
}

/// glm(disps ~ I(1/means), family=Gamma(link="identity"), start=coefs):
/// R's glm.fit IRLS, operation by operation (Cdqrls with tol 1e-11, sums
/// of deviance residuals in long double); returns (coefficients, converged)
fn gamma_glm(y: &[f64], xm: &[f64], start: [f64; 2]) -> Result<([f64; 2], bool), String> {
    let dev_of = |mu: &[f64]| -> f64 {
        let mut s = crate::rmath::LSum::new();
        for (y, m) in y.iter().zip(mu) {
            s.add(-2.0 * ((if *y == 0.0 { 1.0 } else { y / m }).ln() - (y - m) / m));
        }
        s.get()
    };
    let eta_of =
        |c: &[f64; 2]| -> Vec<f64> { xm.iter().map(|x| (0.0 + c[0] * 1.0) + c[1] * x).collect() };
    let valid = |eta: &[f64], mu: &[f64]| {
        eta.iter().all(|e| e.is_finite() && *e != 0.0)
            && mu.iter().all(|m| m.is_finite() && *m > 0.0)
    };
    let mut start = start;
    let mut coefold = start;
    let mut eta = eta_of(&start);
    let mut mu = eta.clone();
    let mut devold = dev_of(&mu);
    let mut conv = false;
    for _ in 0..25 {
        let w: Vec<f64> = mu.iter().map(|m| (1.0 / (m * m)).sqrt()).collect();
        let a: Vec<Vec<f64>> = xm
            .iter()
            .zip(&w)
            .map(|(x, w)| vec![1.0 * w, x * w])
            .collect();
        let z: Vec<f64> = eta
            .iter()
            .zip(y)
            .zip(&mu)
            .zip(&w)
            .map(|(((e, y), m), w)| (e + (y - m) / 1.0) * w)
            .collect();
        let c = RQr::new_tol(&a, 1e-11).coef(&z);
        if c.iter().any(|v| !v.is_finite()) {
            conv = false;
            break;
        }
        start = [c[0], c[1]];
        eta = eta_of(&start);
        mu = eta.clone();
        let mut dev = dev_of(&mu);
        let mut ii = 1;
        while !dev.is_finite() {
            if ii > 25 {
                return Err("inner loop 1; cannot correct step size".into());
            }
            ii += 1;
            start = [(start[0] + coefold[0]) / 2.0, (start[1] + coefold[1]) / 2.0];
            eta = eta_of(&start);
            mu = eta.clone();
            dev = dev_of(&mu);
        }
        if !valid(&eta, &mu) {
            let mut ii = 1;
            while !valid(&eta, &mu) {
                if ii > 25 {
                    return Err("inner loop 2; cannot correct step size".into());
                }
                ii += 1;
                start = [(start[0] + coefold[0]) / 2.0, (start[1] + coefold[1]) / 2.0];
                eta = eta_of(&start);
                mu = eta.clone();
            }
            dev = dev_of(&mu);
        }
        if (dev - devold).abs() / (dev.abs() + 0.1) < 1e-8 {
            conv = true;
            break;
        }
        devold = dev;
        coefold = start;
    }
    Ok((start, conv))
}

/// parametricDispersionFit: (asymptDisp, extraPois)
fn parametric_fit(means: &[f64], disps: &[f64]) -> Result<[f64; 2], String> {
    let mut coefs = [0.1, 1.0];
    let mut iter = 0;
    loop {
        let good: Vec<usize> = (0..means.len())
            .filter(|&i| {
                let r = disps[i] / (coefs[0] + coefs[1] / means[i]);
                r > 1e-4 && r < 15.0
            })
            .collect();
        let y: Vec<f64> = good.iter().map(|&i| disps[i]).collect();
        let x: Vec<f64> = good.iter().map(|&i| 1.0 / means[i]).collect();
        let old = coefs;
        let (c, converged) = gamma_glm(&y, &x, coefs)?;
        coefs = c;
        if !(coefs[0] > 0.0 && coefs[1] > 0.0) {
            return Err("parametric dispersion fit failed".into());
        }
        let ch = (coefs[0] / old[0]).ln().powi(2) + (coefs[1] / old[1]).ln().powi(2);
        if ch < 1e-6 && converged {
            return Ok(coefs);
        }
        iter += 1;
        if iter > 10 {
            return Err("dispersion fit did not converge".into());
        }
    }
}

/// The dispersion trend: DESeq2's parametric fit, or the local regression
/// it substitutes when that fails
enum Trend {
    Parametric([f64; 2]),
    Local(Locfit),
}

impl Trend {
    fn disp(&self, mean: f64) -> f64 {
        match self {
            Trend::Parametric([a, b]) => a + b / mean,
            Trend::Local(fit) => fit.predict(mean.ln()).exp(),
        }
    }
}

/// vst(dds, blind=TRUE) or rlog(dds, blind=TRUE) on a count matrix (rows of
/// samples); all-zero rows give rlog 0, as DESeq2.
pub fn transform(counts: &[Vec<f64>], method: Method) -> Result<Vec<Vec<f64>>, Failure> {
    transform_sf(counts, method, None, None)
}

/// the dispersion trend of the rows `rows`: with the design (blind=FALSE)
/// or intercept-only (blind=TRUE)
fn trend_of(
    all: &Data,
    sf: &[f64],
    rows: &[usize],
    design: Option<&Design>,
) -> Result<Trend, Failure> {
    let blind;
    let design = match design {
        Some(d) => d,
        None => {
            blind = Design {
                x: vec![vec![1.0]; sf.len()],
                names: vec!["Intercept".into()],
                two_level_single: false,
            };
            &blind
        }
    };
    let y: Vec<Vec<f64>> = rows.iter().map(|&i| all.y[i].clone()).collect();
    let g = gene_est(&y, sf, design)?;
    let means: Vec<f64> = rows.iter().map(|&i| all.base_mean[i]).collect();
    let t = fit_trend(&means, &g.gene)?;
    if let (Trend::Parametric([a, b]), true) =
        (&t, std::env::var_os("HOMER_RS_DESEQ2_DEBUG").is_some())
    {
        eprintln!("trend {:.17e} {:.17e}", a, b);
    }
    Ok(t)
}

/// vst() or rlog() with given size factors (else DESeq2's own) and the
/// design the dispersions are estimated with (None: blind)
fn transform_sf(
    counts: &[Vec<f64>],
    method: Method,
    given_sf: Option<&[f64]>,
    design: Option<&Design>,
) -> Result<Vec<Vec<f64>>, Failure> {
    let m = counts.first().map(|r| r.len()).unwrap_or(0);
    if m < 2 {
        return Err(Failure::Error("too few samples".into()));
    }
    let sf = match given_sf {
        Some(s) => s.to_vec(),
        None => size_factors(counts, m)?,
    };
    if method == Method::Vst && counts.len() < 1000 {
        return Err(Failure::Error(
            "less than 'nsub' rows, it is recommended to use varianceStabilizingTransformation directly".into(),
        ));
    }
    let nz: Vec<usize> = (0..counts.len())
        .filter(|&i| counts[i].iter().sum::<f64>() != 0.0)
        .collect();
    let all = Data::new(counts.to_vec(), &sf);
    match method {
        Method::Vst => {
            let mut sub: Vec<usize> = (0..counts.len())
                .filter(|&i| all.base_mean[i] > 5.0)
                .collect();
            if sub.len() < 1000 {
                return Err(Failure::Error(
                    "less than 'nsub' rows with mean normalized count > 5".into(),
                ));
            }
            // o <- order(baseMean); o[round(seq(1, length(o), length=1000))]
            sub.sort_by(|&a, &b| all.base_mean[a].partial_cmp(&all.base_mean[b]).unwrap());
            let picks: Vec<usize> = r_seq(1.0, sub.len() as f64, 1000)
                .into_iter()
                .map(|v| sub[v.round_ties_even() as usize - 1])
                .collect();
            match trend_of(&all, &sf, &picks, design)? {
                Trend::Parametric([a, b]) => Ok(all
                    .norm
                    .iter()
                    .map(|r| {
                        r.iter()
                            .map(|&q| {
                                ((1.0 + b + 2.0 * a * q + 2.0 * (a * q * (1.0 + b + a * q)).sqrt())
                                    / (4.0 * a))
                                    .ln()
                                    / 2f64.ln()
                            })
                            .collect()
                    })
                    .collect()),
                t => Ok(vst_integral(&all, &t)),
            }
        }
        Method::Rlog => {
            let t = trend_of(&all, &sf, &nz, design)?;
            let rows: Vec<Vec<f64>> = nz.iter().map(|&i| counts[i].clone()).collect();
            let d = Data::new(rows, &sf);
            let fit: Vec<f64> = d.base_mean.iter().map(|&q| t.disp(q)).collect();
            let out_nz = rlog_data(&d, &sf, &fit)?;
            let mut out = vec![vec![0.0; m]; counts.len()];
            for (k, &i) in nz.iter().enumerate() {
                out[i] = out_nz[k].clone();
            }
            Ok(out)
        }
    }
}

unsafe extern "C" {
    #[link_name = "asinh"]
    fn c_asinh(x: f64) -> f64;
    #[link_name = "sinh"]
    fn c_sinh(x: f64) -> f64;
}

/// the C library's asinh, as R's (Rust's own differs in the last bits)
fn asinh(x: f64) -> f64 {
    unsafe { c_asinh(x) }
}

fn sinh(x: f64) -> f64 {
    unsafe { c_sinh(x) }
}

/// R's cumsum, which accumulates in long double
fn r_cumsum(v: &[f64]) -> Vec<f64> {
    let mut s = crate::rmath::LSum::new();
    v.iter()
        .map(|&x| {
            s.add(x);
            s.get()
        })
        .collect()
}

/// quantile(x, p) (type 7)
fn quantile7(x: &[f64], p: f64) -> f64 {
    let mut s = x.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = s.len();
    let index = 1.0 + (n as f64 - 1.0).max(0.0) * p;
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
}

/// splinefun(x, y, method = "fmm"): R's fmm_spline coefficients
struct Spline {
    x: Vec<f64>,
    y: Vec<f64>,
    b: Vec<f64>,
    c: Vec<f64>,
    d: Vec<f64>,
}

impl Spline {
    fn fmm(x: Vec<f64>, y: Vec<f64>) -> Spline {
        let n = x.len();
        let (mut b, mut c, mut d) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        if n < 3 {
            let t = y[1] - y[0];
            b[0] = t / (x[1] - x[0]);
            b[1] = b[0];
            return Spline { x, y, b, c, d };
        }
        let nm1 = n - 1;
        // 0-based transcription of the 1-based C code
        d[0] = x[1] - x[0];
        c[1] = (y[1] - y[0]) / d[0];
        for i in 1..nm1 {
            d[i] = x[i + 1] - x[i];
            b[i] = 2.0 * (d[i - 1] + d[i]);
            c[i + 1] = (y[i + 1] - y[i]) / d[i];
            c[i] = c[i + 1] - c[i];
        }
        b[0] = -d[0];
        b[nm1] = -d[n - 2];
        c[0] = 0.0;
        c[nm1] = 0.0;
        if n > 3 {
            c[0] = c[2] / (x[3] - x[1]) - c[1] / (x[2] - x[0]);
            c[nm1] = c[n - 2] / (x[nm1] - x[n - 3]) - c[n - 3] / (x[n - 2] - x[n - 4]);
            c[0] = c[0] * d[0] * d[0] / (x[3] - x[0]);
            c[nm1] = -c[nm1] * d[n - 2] * d[n - 2] / (x[nm1] - x[n - 4]);
        }
        for i in 1..n {
            let t = d[i - 1] / b[i - 1];
            b[i] -= t * d[i - 1];
            c[i] -= t * c[i - 1];
        }
        c[nm1] /= b[nm1];
        for i in (0..nm1).rev() {
            c[i] = (c[i] - d[i] * c[i + 1]) / b[i];
        }
        b[nm1] = (y[nm1] - y[n - 2]) / d[n - 2] + d[n - 2] * (c[n - 2] + 2.0 * c[nm1]);
        for i in 0..nm1 {
            b[i] = (y[i + 1] - y[i]) / d[i] - d[i] * (c[i + 1] + 2.0 * c[i]);
            d[i] = (c[i + 1] - c[i]) / d[i];
            c[i] *= 3.0;
        }
        c[nm1] *= 3.0;
        d[nm1] = d[n - 2];
        Spline { x, y, b, c, d }
    }

    /// spline_eval over a vector (the interval search carries over from one
    /// point to the next, as in R)
    fn eval(&self, u: &[f64]) -> Vec<f64> {
        let n = self.x.len();
        let x = &self.x;
        let mut i = 0usize;
        u.iter()
            .map(|&ul| {
                if ul < x[i] || (i < n - 1 && x[i + 1] < ul) {
                    i = 0;
                    let mut j = n;
                    loop {
                        let k = (i + j) / 2;
                        if ul < x[k] {
                            j = k;
                        } else {
                            i = k;
                        }
                        if j <= i + 1 {
                            break;
                        }
                    }
                }
                let dx = ul - x[i];
                self.y[i] + dx * (self.b[i] + dx * (self.c[i] + dx * self.d[i]))
            })
            .collect()
    }
}

/// getVarianceStabilizedData for a non-parametric trend: numerical
/// integration of 1/sqrt(variance) on an asinh grid, scaled to log2 between
/// the .95 and .999 quantiles of the row means
fn vst_integral(all: &Data, t: &Trend) -> Vec<Vec<f64>> {
    let mut mx = f64::NEG_INFINITY;
    for r in &all.norm {
        for &v in r {
            mx = mx.max(v);
        }
    }
    let xg: Vec<f64> = r_seq(asinh(0.0), asinh(mx), 1000)
        .into_iter()
        .skip(1)
        .map(sinh)
        .collect();
    let integrand: Vec<f64> = xg
        .iter()
        .map(|&x| 1.0 / (t.disp(x) * (x * x) + all.xim * x).sqrt())
        .collect();
    let n = xg.len();
    let knots: Vec<f64> = (0..n - 1)
        .map(|i| asinh((xg[i + 1] + xg[i]) / 2.0))
        .collect();
    let steps: Vec<f64> = (0..n - 1)
        .map(|i| (xg[i + 1] - xg[i]) * (integrand[i + 1] + integrand[i]) / 2.0)
        .collect();
    let splf = Spline::fmm(knots, r_cumsum(&steps));
    let h1 = quantile7(&all.base_mean, 0.95);
    let h2 = quantile7(&all.base_mean, 0.999);
    let s1 = splf.eval(&[asinh(h1)])[0];
    let s2 = splf.eval(&[asinh(h2)])[0];
    let eta = (h2.log2() - h1.log2()) / (s2 - s1);
    let xi = h1.log2() - eta * s1;
    let m = all.m;
    let mut out = vec![vec![0.0; m]; all.norm.len()];
    for j in 0..m {
        let col: Vec<f64> = all.norm.iter().map(|r| asinh(r[j])).collect();
        for (i, v) in splf.eval(&col).into_iter().enumerate() {
            out[i][j] = eta * v + xi;
        }
    }
    out
}

/// Hmisc.wtd.quantile(x, weights, p, normwt=TRUE) for one probability
fn wtd_quantile(x: &[f64], w: &[f64], p: f64) -> f64 {
    let n0 = x.len() as f64;
    let sw: f64 = ld_sum(w.iter().copied());
    let mut idx: Vec<usize> = (0..x.len()).collect();
    idx.sort_by(|&a, &b| x[a].partial_cmp(&x[b]).unwrap());
    let ws: Vec<f64> = idx.iter().map(|&i| w[i] * n0 / sw).collect();
    let xs: Vec<f64> = idx.iter().map(|&i| x[i]).collect();
    let (vals, wts): (Vec<f64>, Vec<f64>) = if xs.windows(2).any(|v| v[0] == v[1]) {
        // tapply(weights, x, sum): grouped by as.character(x), which keeps
        // 15 significant digits, and x read back from those names
        // (each group summed in long double)
        let mut order: Vec<String> = Vec::new();
        let mut sums: HashMap<String, crate::rmath::LSum> = HashMap::new();
        for (v, w) in xs.iter().zip(&ws) {
            let k = crate::annotate::perl_fmt(*v);
            if !sums.contains_key(&k) {
                order.push(k.clone());
            }
            sums.entry(k)
                .or_insert_with(crate::rmath::LSum::new)
                .add(*w);
        }
        (
            order.iter().map(|k| k.parse::<f64>().unwrap()).collect(),
            order.iter().map(|k| sums[k].get()).collect(),
        )
    } else {
        (xs, ws)
    };
    let n: f64 = ld_sum(wts.iter().copied());
    let order = 1.0 + (n - 1.0) * p;
    let low = order.floor().max(1.0);
    let high = (low + 1.0).min(n);
    let frac = order % 1.0;
    let cum = r_cumsum(&wts);
    // approx(cumsum(wts), x, xout, method="constant", f=1, rule=2)
    let at = |v: f64| -> f64 {
        if v <= cum[0] {
            return vals[0];
        }
        if v >= cum[cum.len() - 1] {
            return vals[vals.len() - 1];
        }
        let j = cum.partition_point(|c| *c <= v);
        if cum[j - 1] == v {
            vals[j - 1]
        } else {
            vals[j]
        }
    };
    (1.0 - frac) * at(low) + frac * at(high)
}

/// qnorm(0.975)
const QNORM_975: f64 = 1.959_963_984_540_053_6;

/// rlogData with the default (fitted) intercept
fn rlog_data(d: &Data, sf: &[f64], disp_fit: &[f64]) -> Result<Vec<Vec<f64>>, Failure> {
    let m = d.m;
    let mut lfc = Vec::with_capacity(d.y.len() * m);
    let mut wts = Vec::with_capacity(d.y.len() * m);
    for j in 0..m {
        for i in 0..d.y.len() {
            lfc.push(((d.norm[i][j] + 0.5).log2() - (d.base_mean[i] + 0.5).log2()).abs());
            wts.push(1.0 / (1.0 / d.base_mean[i] + disp_fit[i]));
        }
    }
    let sd = wtd_quantile(&lfc, &wts, 0.95) / QNORM_975;
    let prior_var = sd * sd;
    if std::env::var_os("HOMER_RS_DESEQ2_DEBUG").is_some() {
        eprintln!("betaPriorVar {:.17e}", prior_var);
    }
    let p = m + 1;
    // lambda on the natural-log scale; column 0 is the intercept
    let ln2sq = 2f64.ln().powi(2);
    let mut lambda = vec![1.0 / prior_var / ln2sq; p];
    lambda[0] = 1e-6 / ln2sq;
    let x: Vec<Vec<f64>> = (0..m)
        .map(|j| {
            (0..p)
                .map(|k| if k == 0 || k == j + 1 { 1.0 } else { 0.0 })
                .collect()
        })
        .collect();
    let mut out = Vec::with_capacity(d.y.len());
    let l2e = 1f64.exp().log2();
    for i in 0..d.y.len() {
        // fitNbinomGLMs(lambda, betaTol = 1e-4, useOptim = FALSE): the model
        // matrix is not of full rank, so the starting betas are
        // (log(rowMeans), 0, ...)
        let mut beta0 = vec![0.0; p];
        beta0[0] = d.base_mean[i].ln();
        let r = fit_beta_row(
            &d.y[i],
            sf,
            &x,
            disp_fit[i],
            &beta0,
            &lambda,
            1e-4,
            100,
            0.5,
        );
        let stable = r.beta.iter().all(|v| !v.is_nan());
        let var_pos = r.var.iter().all(|v| *v > 0.0);
        if !stable || !var_pos {
            return Err(Failure::Unported(
                "unstable rlog fit (DESeq2 uses optim)".into(),
            ));
        }
        let b: Vec<f64> = r.beta.iter().map(|v| l2e * v).collect();
        out.push((0..m).map(|j| b[0] + b[j + 1]).collect());
    }
    Ok(out)
}

/// The R script HOMER writes, as a fallback: returns the transformed matrix
/// in row order, or None when R fails.
pub fn transform_with_r(
    r: &str,
    ids: &[String],
    counts: &[Vec<f64>],
    method: Method,
) -> Option<Vec<Vec<String>>> {
    let dir = std::env::temp_dir().join(format!("homer-rs-deseq2-{}", std::process::id()));
    std::fs::create_dir_all(&dir).ok()?;
    let m = counts.first()?.len();
    let mut data = String::from("GeneIDs");
    let mut groups = String::from("Experiment\tTreatment\n");
    for i in 0..m {
        data.push_str(&format!("\tS{}", i));
        groups.push_str(&format!("S{}\tT{}\n", i, i));
    }
    data.push('\n');
    for (id, row) in ids.iter().zip(counts) {
        data.push_str(id);
        for v in row {
            data.push_str(&format!("\t{}", v));
        }
        data.push('\n');
    }
    let p = |f: &str| dir.join(f).to_string_lossy().to_string();
    std::fs::write(p("data.txt"), data).ok()?;
    std::fs::write(p("groups.txt"), groups).ok()?;
    let script = format!(
        "library(DESeq2)\ncountData <- read.delim(\"{}\")\ncolData <- read.delim(\"{}\")\n\n\
dds <- DESeqDataSetFromMatrix(countData, colData,design=~Treatment,tidy=TRUE)\n\
norm <- {}(dds,blind=TRUE)\nnorm_matrix <- assay(norm)\n\
norm_df <- data.frame(Gene=rownames(norm_matrix), norm_matrix)\n\
write.table(norm_df, \"{}\", row.names = FALSE,sep=\"\\t\")\n",
        p("data.txt"),
        p("groups.txt"),
        if method == Method::Rlog {
            "rlog"
        } else {
            "vst"
        },
        p("out.txt")
    );
    std::fs::write(p("script.R"), script).ok()?;
    let ok = std::process::Command::new(r)
        .args(["--no-save", "-f", &p("script.R")])
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()
        .ok()?
        .success();
    let text = std::fs::read_to_string(p("out.txt")).ok();
    let _ = std::fs::remove_dir_all(&dir);
    if !ok {
        return None;
    }
    let mut byid: HashMap<String, Vec<String>> = HashMap::new();
    for line in text?.lines().skip(1) {
        let mut f = line.trim_end_matches('\r').split('\t');
        let id = f.next()?.replace('"', "");
        byid.insert(id, f.map(String::from).collect());
    }
    ids.iter().map(|id| byid.remove(id)).collect()
}

/// `R` on the path, as HOMER's `which R`
pub fn find_r() -> Option<String> {
    let path = std::env::var_os("PATH")?;
    std::env::split_paths(&path)
        .map(|d| d.join("R"))
        .find(|p| p.is_file())
        .map(|p| p.to_string_lossy().to_string())
}

/// The transformation in homer-rs, or with R when DESeq2 would take a path
/// not ported here. Returns the values as text, as HOMER reads them back from
/// R's output; None when DESeq2 fails (HOMER then keeps the counts).
pub fn transform_or_r(
    ids: &[String],
    counts: &[Vec<f64>],
    method: Method,
) -> Option<Vec<Vec<String>>> {
    match transform(counts, method) {
        Ok(t) => Some(
            t.iter()
                .map(|r| r.iter().map(|v| r_format(*v)).collect())
                .collect(),
        ),
        Err(Failure::Error(_)) => None,
        Err(Failure::Unported(why)) => {
            let r = find_r()?;
            eprintln!("\t{}: running R and DESeq2 for this step", why);
            transform_with_r(&r, ids, counts, method)
        }
    }
}

/// R's write.table number format (15 significant digits)
pub fn r_format(v: f64) -> String {
    crate::annotate::perl_fmt(v)
}

// ======================================================================
// The DESeq() test and the transformations with the experimental design
// (blind=FALSE), as getDiffExpression.pl asks of DESeq2:
//
//   dds <- DESeqDataSetFromMatrix(countData, colData, design=~Treatment)
//   dds <- DESeq(dds); res <- results(dds, tidy=TRUE)
//   norm <- rlog(dds, blind=FALSE)   # or vst
//
// Below: ports of the pieces of R's nmath, RNG, loess, lowess and optim's
// L-BFGS-B that DESeq2 relies on, then DESeq2's estimateDispersions
// (gene-wise, trend, MAP), nbinomWaldTest (fitNbinomGLMs), Cook's
// distances, outlier replacement and results() with independent filtering.
// ======================================================================

/// R's nmath, the functions DESeq2 calls (positive arguments only)
mod nmath {
    pub const M_LN_SQRT_2PI: f64 = 0.918938533204672741780329736406;
    pub const M_LN_2PI: f64 = 1.837877066409345483560659472811;
    pub const M_1_SQRT_2PI: f64 = 0.398942280401432677939946059934;
    const M_SQRT_32: f64 = 5.656854249492380195206754896838;

    fn chebyshev_eval(x: f64, a: &[f64], n: usize) -> f64 {
        if !(-1.1..=1.1).contains(&x) {
            return f64::NAN;
        }
        let twox = x * 2.0;
        let (mut b0, mut b1, mut b2) = (0.0, 0.0, 0.0);
        for i in 1..=n {
            b2 = b1;
            b1 = b0;
            b0 = twox * b1 - b2 + a[n - i];
        }
        (b0 - b2) * 0.5
    }

    fn lgammacor(x: f64) -> f64 {
        const ALGMCS: [f64; 5] = [
            0.1666389480451863247205729650822e+0,
            -0.1384948176067563840732986059135e-4,
            0.9810825646924729426157171547487e-8,
            -0.1809129475572494194263306266719e-10,
            0.6221098041892605227126015543416e-13,
        ];
        const XBIG: f64 = 94906265.62425156;
        const XMAX: f64 = 3.745194030963158e306;
        if x < 10.0 {
            f64::NAN
        } else if x >= XMAX {
            1.0 / (x * 12.0)
        } else if x < XBIG {
            let tmp = 10.0 / x;
            chebyshev_eval(tmp * tmp * 2.0 - 1.0, &ALGMCS, 5) / x
        } else {
            1.0 / (x * 12.0)
        }
    }

    const GAMCS: [f64; 22] = [
        0.8571195590989331421920062399942e-2,
        0.4415381324841006757191315771652e-2,
        0.5685043681599363378632664588789e-1,
        -0.4219835396418560501012500186624e-2,
        0.1326808181212460220584006796352e-2,
        -0.1893024529798880432523947023886e-3,
        0.3606925327441245256578082217225e-4,
        -0.6056761904460864218485548290365e-5,
        0.1055829546302283344731823509093e-5,
        -0.1811967365542384048291855891166e-6,
        0.3117724964715322277790254593169e-7,
        -0.5354219639019687140874081024347e-8,
        0.9193275519859588946887786825940e-9,
        -0.1577941280288339761767423273953e-9,
        0.2707980622934954543266540433089e-10,
        -0.4646818653825730144081661058933e-11,
        0.7973350192007419656460767175359e-12,
        -0.1368078209830916025799499172309e-12,
        0.2347319486563800657233471771688e-13,
        -0.4027432614949066932766570534699e-14,
        0.6910051747372100912138336975257e-15,
        -0.1185584500221992907052387126192e-15,
    ];

    /// gammafn for 0 < x <= 10 (the only range lgammafn takes it to)
    fn gammafn_small(x: f64) -> f64 {
        let mut n = x as i64;
        if x < 0.0 {
            n -= 1;
        }
        let y = x - n as f64;
        n -= 1;
        let mut value = chebyshev_eval(y * 2.0 - 1.0, &GAMCS, 22) + 0.9375;
        if n == 0 {
            return value;
        }
        if n < 0 {
            let n = -n;
            for i in 0..n {
                value /= x + i as f64;
            }
            value
        } else {
            for i in 1..=n {
                value *= y + i as f64;
            }
            value
        }
    }

    /// R's lgammafn for x > 0
    pub fn lgammafn(x: f64) -> f64 {
        if x.is_nan() {
            return x;
        }
        if x <= 0.0 && x == x.trunc() {
            return f64::INFINITY;
        }
        let y = x.abs();
        if y < 1e-306 {
            return -y.ln();
        }
        if y <= 10.0 {
            return gammafn_small(x).abs().ln();
        }
        if y > 2.5327372760800758e+305 {
            return f64::INFINITY;
        }
        if x > 1e17 {
            x * (x.ln() - 1.0)
        } else if x > 4934720.0 {
            M_LN_SQRT_2PI + (x - 0.5) * x.ln() - x
        } else {
            M_LN_SQRT_2PI + (x - 0.5) * x.ln() - x + lgammacor(x)
        }
    }

    pub fn stirlerr(n: f64) -> f64 {
        const S0: f64 = 0.083333333333333333333;
        const S1: f64 = 0.00277777777777777777778;
        const S2: f64 = 0.00079365079365079365079365;
        const S3: f64 = 0.000595238095238095238095238;
        const S4: f64 = 0.0008417508417508417508417508;
        const SFERR_HALVES: [f64; 31] = [
            0.0,
            0.1534264097200273452913848,
            0.0810614667953272582196702,
            0.0548141210519176538961390,
            0.0413406959554092940938221,
            0.03316287351993628748511048,
            0.02767792568499833914878929,
            0.02374616365629749597132920,
            0.02079067210376509311152277,
            0.01848845053267318523077934,
            0.01664469118982119216319487,
            0.01513497322191737887351255,
            0.01387612882307074799874573,
            0.01281046524292022692424986,
            0.01189670994589177009505572,
            0.01110455975820691732662991,
            0.010411265261972096497478567,
            0.009799416126158803298389475,
            0.009255462182712732917728637,
            0.008768700134139385462952823,
            0.008330563433362871256469318,
            0.007934114564314020547248100,
            0.007573675487951840794972024,
            0.007244554301320383179543912,
            0.006942840107209529865664152,
            0.006665247032707682442354394,
            0.006408994188004207068439631,
            0.006171712263039457647532867,
            0.005951370112758847735624416,
            0.005746216513010115682023589,
            0.005554733551962801371038690,
        ];
        if n <= 15.0 {
            let nn = n + n;
            if nn == (nn as i64) as f64 {
                return SFERR_HALVES[nn as usize];
            }
            return lgammafn(n + 1.0) - (n + 0.5) * n.ln() + n - M_LN_SQRT_2PI;
        }
        let nn = n * n;
        if n > 500.0 {
            return (S0 - S1 / nn) / n;
        }
        if n > 80.0 {
            return (S0 - (S1 - S2 / nn) / nn) / n;
        }
        if n > 35.0 {
            return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
        }
        (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n
    }

    pub fn bd0(x: f64, np: f64) -> f64 {
        if !x.is_finite() || !np.is_finite() || np == 0.0 {
            return f64::NAN;
        }
        if (x - np).abs() < 0.1 * (x + np) {
            let mut v = (x - np) / (x + np);
            let mut s = (x - np) * v;
            if s.abs() < f64::MIN_POSITIVE {
                return s;
            }
            let mut ej = 2.0 * x * v;
            v *= v;
            for j in 1..1000 {
                ej *= v;
                let s_ = s;
                s += ej / ((j << 1) + 1) as f64;
                if s == s_ {
                    return s;
                }
            }
        }
        x * (x / np).ln() + np - x
    }

    /// dbinom_raw(..., log = TRUE)
    fn dbinom_raw_log(x: f64, n: f64, p: f64, q: f64) -> f64 {
        if p == 0.0 {
            return if x == 0.0 { 0.0 } else { f64::NEG_INFINITY };
        }
        if q == 0.0 {
            return if x == n { 0.0 } else { f64::NEG_INFINITY };
        }
        if x == 0.0 {
            if n == 0.0 {
                return 0.0;
            }
            return if p < 0.1 {
                -bd0(n, n * q) - n * p
            } else {
                n * q.ln()
            };
        }
        if x == n {
            return if q < 0.1 {
                -bd0(n, n * p) - n * q
            } else {
                n * p.ln()
            };
        }
        if x < 0.0 || x > n {
            return f64::NEG_INFINITY;
        }
        let lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(x, n * p) - bd0(n - x, n * q);
        let lf = M_LN_2PI + x.ln() + (-x / n).ln_1p();
        lc - 0.5 * lf
    }

    /// dnbinom(x, size=size, mu=mu, log=TRUE)
    pub fn dnbinom_mu_log(x: f64, size: f64, mu: f64) -> f64 {
        if x.is_nan() || size.is_nan() || mu.is_nan() {
            return x + size + mu;
        }
        if mu < 0.0 || size < 0.0 {
            return f64::NAN;
        }
        if x < 0.0 || !x.is_finite() {
            return f64::NEG_INFINITY;
        }
        if x == 0.0 && size == 0.0 {
            return 0.0;
        }
        let x = x.round();
        if !size.is_finite() {
            // dpois_raw: not reached with DESeq2's dispersion bounds
            return x * mu.ln() - mu - lgammafn(x + 1.0);
        }
        if x == 0.0 {
            return size
                * if size < mu {
                    (size / (size + mu)).ln()
                } else {
                    (-mu / (size + mu)).ln_1p()
                };
        }
        if x < 1e-10 * size {
            let p = if size < mu {
                (size / (1.0 + size / mu)).ln()
            } else {
                (mu / (1.0 + mu / size)).ln()
            };
            return x * p - mu - lgammafn(x + 1.0) + (x * (x - 1.0) / (2.0 * size)).ln_1p();
        }
        let p = if x < size {
            (-x / (size + x)).ln_1p()
        } else {
            (size / (size + x)).ln()
        };
        p + dbinom_raw_log(size, x + size, size / (size + mu), mu / (size + mu))
    }

    /// pnorm(x, lower.tail = FALSE)
    pub fn pnorm_upper(x: f64) -> f64 {
        const A: [f64; 5] = [
            2.2352520354606839287,
            161.02823106855587881,
            1067.6894854603709582,
            18154.981253343561249,
            0.065682337918207449113,
        ];
        const B: [f64; 4] = [
            47.20258190468824187,
            976.09855173777669322,
            10260.932208618978205,
            45507.789335026729956,
        ];
        const C: [f64; 9] = [
            0.39894151208813466764,
            8.8831497943883759412,
            93.506656132177855979,
            597.27027639480026226,
            2494.5375852903726711,
            6848.1904505362823326,
            11602.651437647350124,
            9842.7148383839780218,
            1.0765576773720192317e-8,
        ];
        const D: [f64; 8] = [
            22.266688044328115691,
            235.38790178262499861,
            1519.377599407554805,
            6485.558298266760755,
            18615.571640885098091,
            34900.952721145977266,
            38912.003286093271411,
            19685.429676859990727,
        ];
        const P: [f64; 6] = [
            0.21589853405795699,
            0.1274011611602473639,
            0.022235277870649807,
            0.001421619193227893466,
            2.9112874951168792e-5,
            0.02307344176494017303,
        ];
        const Q: [f64; 5] = [
            1.28426009614491121,
            0.468238212480865118,
            0.0659881378689285515,
            0.00378239633202758244,
            7.29751555083966205e-5,
        ];
        if x.is_nan() {
            return x;
        }
        if x.is_infinite() {
            return if x > 0.0 { 0.0 } else { 1.0 };
        }
        let eps = f64::EPSILON * 0.5;
        let y = x.abs();
        let (cum, ccum);
        let do_del = |xx: f64, temp: f64| -> (f64, f64) {
            let xsq = (xx * 16.0).trunc() / 16.0;
            let del = (xx - xsq) * (xx + xsq);
            let c = (-xsq * (xsq * 0.5)).exp() * (-(del * 0.5)).exp() * temp;
            (c, 1.0 - c)
        };
        if y <= 0.67448975 {
            let (mut xnum, mut xden) = (0.0, 0.0);
            if y > eps {
                let xsq = x * x;
                xnum = A[4] * xsq;
                xden = xsq;
                for i in 0..3 {
                    xnum = (xnum + A[i]) * xsq;
                    xden = (xden + B[i]) * xsq;
                }
            }
            let temp = x * (xnum + A[3]) / (xden + B[3]);
            ccum = 0.5 - temp;
            let _ = 0.5 + temp;
            return ccum;
        } else if y <= M_SQRT_32 {
            let mut xnum = C[8] * y;
            let mut xden = y;
            for i in 0..7 {
                xnum = (xnum + C[i]) * y;
                xden = (xden + D[i]) * y;
            }
            let temp = (xnum + C[7]) / (xden + D[7]);
            let (c, cc) = do_del(y, temp);
            cum = c;
            ccum = cc;
        } else if -8.2924 < x && x < 37.5193 {
            let xsq = 1.0 / (x * x);
            let mut xnum = P[5] * xsq;
            let mut xden = xsq;
            for i in 0..4 {
                xnum = (xnum + P[i]) * xsq;
                xden = (xden + Q[i]) * xsq;
            }
            let mut temp = xsq * (xnum + P[4]) / (xden + Q[4]);
            temp = (M_1_SQRT_2PI - temp) / y;
            let (c, cc) = do_del(x, temp);
            cum = c;
            ccum = cc;
        } else {
            return if x > 0.0 { 0.0 } else { 1.0 };
        }
        // swap_tail
        if x > 0.0 { cum } else { ccum }
    }

    /// qnorm(p, 0, 1) (lower tail, not log)
    pub fn qnorm(p: f64) -> f64 {
        if p.is_nan() {
            return p;
        }
        if p <= 0.0 {
            return f64::NEG_INFINITY;
        }
        if p >= 1.0 {
            return f64::INFINITY;
        }
        let q = p - 0.5;
        if q.abs() <= 0.425 {
            let r = 0.180625 - q * q;
            return q
                * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r
                    + 67265.770927008700853)
                    * r
                    + 45921.953931549871457)
                    * r
                    + 13731.693765509461125)
                    * r
                    + 1971.5909503065514427)
                    * r
                    + 133.14166789178437745)
                    * r
                    + 3.387132872796366608)
                / (((((((r * 5226.495278852854561 + 28729.085735721942674) * r
                    + 39307.89580009271061)
                    * r
                    + 21213.794301586595867)
                    * r
                    + 5394.1960214247511077)
                    * r
                    + 687.1870074920579083)
                    * r
                    + 42.313330701600911252)
                    * r
                    + 1.0);
        }
        let lp = if q > 0.0 { (1.0 - p).ln() } else { p.ln() };
        let mut r = (-lp).sqrt();
        let mut val;
        if r <= 5.0 {
            r += -1.6;
            val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r
                + 0.24178072517745061177)
                * r
                + 1.27045825245236838258)
                * r
                + 3.64784832476320460504)
                * r
                + 5.7694972214606914055)
                * r
                + 4.6303378461565452959)
                * r
                + 1.42343711074968357734)
                / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r
                    + 0.0151986665636164571966)
                    * r
                    + 0.14810397642748007459)
                    * r
                    + 0.68976733498510000455)
                    * r
                    + 1.6763848301838038494)
                    * r
                    + 2.05319162663775882187)
                    * r
                    + 1.0);
        } else {
            r += -5.0;
            val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r
                + 0.0012426609473880784386)
                * r
                + 0.026532189526576123093)
                * r
                + 0.29656057182850489123)
                * r
                + 1.7848265399172913358)
                * r
                + 5.4637849111641143699)
                * r
                + 6.6579046435011037772)
                / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r
                    + 1.8463183175100546818e-5)
                    * r
                    + 7.868691311456132591e-4)
                    * r
                    + 0.0148753612908506148525)
                    * r
                    + 0.13692988092273580531)
                    * r
                    + 0.59983220655588793769)
                    * r
                    + 1.0);
        }
        if q < 0.0 {
            val = -val;
        }
        val
    }

    /// regularized incomplete beta I_x(a, b) by the continued fraction
    fn ibeta(x: f64, a: f64, b: f64) -> f64 {
        if x <= 0.0 {
            return 0.0;
        }
        if x >= 1.0 {
            return 1.0;
        }
        let lbt = lgammafn(a + b) - lgammafn(a) - lgammafn(b) + a * x.ln() + b * (-x).ln_1p();
        let cf = |x: f64, a: f64, b: f64| -> f64 {
            let tiny = 1e-300;
            let (qab, qap, qam) = (a + b, a + 1.0, a - 1.0);
            let mut c = 1.0;
            let mut d = 1.0 - qab * x / qap;
            if d.abs() < tiny {
                d = tiny;
            }
            d = 1.0 / d;
            let mut h = d;
            for m in 1..10000 {
                let m = m as f64;
                let m2 = 2.0 * m;
                let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
                d = 1.0 + aa * d;
                if d.abs() < tiny {
                    d = tiny;
                }
                c = 1.0 + aa / c;
                if c.abs() < tiny {
                    c = tiny;
                }
                d = 1.0 / d;
                h *= d * c;
                let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
                d = 1.0 + aa * d;
                if d.abs() < tiny {
                    d = tiny;
                }
                c = 1.0 + aa / c;
                if c.abs() < tiny {
                    c = tiny;
                }
                d = 1.0 / d;
                let del = d * c;
                h *= del;
                if (del - 1.0).abs() < 1e-16 {
                    break;
                }
            }
            h
        };
        if x < (a + 1.0) / (a + b + 2.0) {
            lbt.exp() * cf(x, a, b) / a
        } else {
            1.0 - lbt.exp() * cf(1.0 - x, b, a) / b
        }
    }

    /// qf(p, df1, df2): solves pf(q) = p by bisection on the beta scale
    pub fn qf(p: f64, df1: f64, df2: f64) -> f64 {
        let (a, b) = (df1 / 2.0, df2 / 2.0);
        let (mut lo, mut hi) = (0.0f64, 1.0f64);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                break;
            }
            if ibeta(mid, a, b) < p {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let t = 0.5 * (lo + hi);
        (df2 / df1) * t / (1.0 - t)
    }
}

/// R's default RNG (Mersenne-Twister, Inversion), for the Monte Carlo of
/// estimateDispersionsPriorVar
struct RRng {
    dummy: [u32; 625],
}

impl RRng {
    fn new(seed: u32) -> RRng {
        let mut seed = seed;
        for _ in 0..50 {
            seed = seed.wrapping_mul(69069).wrapping_add(1);
        }
        let mut dummy = [0u32; 625];
        for d in dummy.iter_mut() {
            seed = seed.wrapping_mul(69069).wrapping_add(1);
            *d = seed;
        }
        dummy[0] = 624;
        RRng { dummy }
    }

    fn mt_genrand(&mut self) -> f64 {
        const N: usize = 624;
        const M: usize = 397;
        const MATRIX_A: u32 = 0x9908b0df;
        const UPPER: u32 = 0x80000000;
        const LOWER: u32 = 0x7fffffff;
        let mag01 = [0u32, MATRIX_A];
        let mut mti = self.dummy[0] as usize;
        let mt = &mut self.dummy[1..];
        if mti >= N {
            let mut kk = 0;
            while kk < N - M {
                let y = (mt[kk] & UPPER) | (mt[kk + 1] & LOWER);
                mt[kk] = mt[kk + M] ^ (y >> 1) ^ mag01[(y & 1) as usize];
                kk += 1;
            }
            while kk < N - 1 {
                let y = (mt[kk] & UPPER) | (mt[kk + 1] & LOWER);
                mt[kk] = mt[kk + M - N] ^ (y >> 1) ^ mag01[(y & 1) as usize];
                kk += 1;
            }
            let y = (mt[N - 1] & UPPER) | (mt[0] & LOWER);
            mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ mag01[(y & 1) as usize];
            mti = 0;
        }
        let mut y = mt[mti];
        mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c5680;
        y ^= (y << 15) & 0xefc60000;
        y ^= y >> 18;
        self.dummy[0] = mti as u32;
        y as f64 * 2.3283064365386963e-10
    }

    fn unif_rand(&mut self) -> f64 {
        let i2_32m1 = 2.328306437080797e-10;
        let x = self.mt_genrand();
        if x <= 0.0 {
            return 0.5 * i2_32m1;
        }
        if 1.0 - x <= 0.0 {
            return 1.0 - 0.5 * i2_32m1;
        }
        x
    }

    fn norm_rand(&mut self) -> f64 {
        const BIG: f64 = 134217728.0;
        let mut u1 = self.unif_rand();
        u1 = (BIG * u1) as i32 as f64 + self.unif_rand();
        nmath::qnorm(u1 / BIG)
    }

    fn exp_rand(&mut self) -> f64 {
        const Q: [f64; 16] = [
            0.6931471805599453,
            0.9333736875190459,
            0.9888777961838675,
            0.9984959252914960,
            0.9998292811061389,
            0.9999833164100727,
            0.9999985691438767,
            0.9999998906925558,
            0.9999999924734159,
            0.9999999995283275,
            0.9999999999728814,
            0.9999999999985598,
            0.9999999999999289,
            0.9999999999999968,
            0.9999999999999999,
            1.0000000000000000,
        ];
        let mut a = 0.0;
        let mut u = self.unif_rand();
        while u <= 0.0 || u >= 1.0 {
            u = self.unif_rand();
        }
        loop {
            u += u;
            if u > 1.0 {
                break;
            }
            a += Q[0];
        }
        u -= 1.0;
        if u <= Q[0] {
            return a + u;
        }
        let mut i = 0;
        let mut ustar = self.unif_rand();
        let mut umin = ustar;
        loop {
            ustar = self.unif_rand();
            if umin > ustar {
                umin = ustar;
            }
            i += 1;
            if u <= Q[i] {
                break;
            }
        }
        a + umin * Q[0]
    }

    fn rgamma(&mut self, a: f64, scale: f64) -> f64 {
        const SQRT32: f64 = 5.656854;
        const EXP_M1: f64 = 0.36787944117144232159;
        const Q1: f64 = 0.04166669;
        const Q2: f64 = 0.02083148;
        const Q3: f64 = 0.00801191;
        const Q4: f64 = 0.00144121;
        const Q5: f64 = -7.388e-5;
        const Q6: f64 = 2.4511e-4;
        const Q7: f64 = 2.424e-4;
        const A1: f64 = 0.3333333;
        const A2: f64 = -0.250003;
        const A3: f64 = 0.2000062;
        const A4: f64 = -0.1662921;
        const A5: f64 = 0.1423657;
        const A6: f64 = -0.1367177;
        const A7: f64 = 0.1233795;
        if a < 1.0 {
            let e = 1.0 + EXP_M1 * a;
            let x;
            loop {
                let p = e * self.unif_rand();
                if p >= 1.0 {
                    let xx = -((e - p) / a).ln();
                    if self.exp_rand() >= (1.0 - a) * xx.ln() {
                        x = xx;
                        break;
                    }
                } else {
                    let xx = (p.ln() / a).exp();
                    if self.exp_rand() >= xx {
                        x = xx;
                        break;
                    }
                }
            }
            return scale * x;
        }
        let s2 = a - 0.5;
        let s = s2.sqrt();
        let d = SQRT32 - s * 12.0;
        let mut t = self.norm_rand();
        let mut x = s + 0.5 * t;
        let ret_val = x * x;
        if t >= 0.0 {
            return scale * ret_val;
        }
        let mut u = self.unif_rand();
        if d * u <= t * t * t {
            return scale * ret_val;
        }
        let r = 1.0 / a;
        let q0 = ((((((Q7 * r + Q6) * r + Q5) * r + Q4) * r + Q3) * r + Q2) * r + Q1) * r;
        let (b, si, c);
        if a <= 3.686 {
            b = 0.463 + s + 0.178 * s2;
            si = 1.235;
            c = 0.195 / s - 0.079 + 0.16 * s;
        } else if a <= 13.022 {
            b = 1.654 + 0.0076 * s2;
            si = 1.68 / s + 0.275;
            c = 0.062 / s + 0.024;
        } else {
            b = 1.77;
            si = 0.75;
            c = 0.1515 / s;
        }
        let qfun = |t: f64| -> f64 {
            let v = t / (s + s);
            if v.abs() <= 0.25 {
                q0 + 0.5
                    * t
                    * t
                    * ((((((A7 * v + A6) * v + A5) * v + A4) * v + A3) * v + A2) * v + A1)
                    * v
            } else {
                q0 - s * t + 0.25 * t * t + (s2 + s2) * (1.0 + v).ln()
            }
        };
        if x > 0.0 {
            let q = qfun(t);
            if (1.0 - u).ln() <= q {
                return scale * ret_val;
            }
        }
        loop {
            let e = self.exp_rand();
            u = self.unif_rand();
            u = u + u - 1.0;
            if u < 0.0 {
                t = b - si * e;
            } else {
                t = b + si * e;
            }
            if t >= -0.71874483771719 {
                let q = qfun(t);
                if q > 0.0 {
                    let w = q.exp_m1();
                    if c * u.abs() <= w * (e - 0.5 * t * t).exp() {
                        break;
                    }
                }
            }
        }
        x = s + 0.5 * t;
        scale * x * x
    }
}

/// rowSums/rowMeans/sum/mean of R: a long double accumulation
fn ld_sum(v: impl IntoIterator<Item = f64>) -> f64 {
    let mut s = crate::rmath::LSum::new();
    for x in v {
        s.add(x);
    }
    s.get()
}

/// Householder QR (LAPACK dgeqr2) of an n x p matrix given by rows
struct Qr {
    a: Vec<Vec<f64>>,
    tau: Vec<f64>,
    p: usize,
}

impl Qr {
    fn new(mut a: Vec<Vec<f64>>) -> Qr {
        let n = a.len();
        let p = a.first().map(|r| r.len()).unwrap_or(0);
        let mut tau = vec![0.0; p];
        for k in 0..p.min(n) {
            let alpha = a[k][k];
            let xnorm = (k + 1..n).map(|i| a[i][k] * a[i][k]).sum::<f64>().sqrt();
            if xnorm == 0.0 {
                tau[k] = 0.0;
                continue;
            }
            let beta = -alpha.signum() * alpha.hypot(xnorm);
            tau[k] = (beta - alpha) / beta;
            let sc = 1.0 / (alpha - beta);
            for i in k + 1..n {
                a[i][k] *= sc;
            }
            a[k][k] = beta;
            // apply H = I - tau v v' to the remaining columns
            for j in k + 1..p {
                let mut w = a[k][j];
                for i in k + 1..n {
                    w += a[i][k] * a[i][j];
                }
                w *= tau[k];
                a[k][j] -= w;
                for i in k + 1..n {
                    let v = a[i][k];
                    a[i][j] -= w * v;
                }
            }
        }
        Qr { a, tau, p }
    }

    fn apply_h(&self, k: usize, b: &mut [f64]) {
        let n = self.a.len();
        if self.tau[k] == 0.0 {
            return;
        }
        let mut w = b[k];
        for i in k + 1..n {
            w += self.a[i][k] * b[i];
        }
        w *= self.tau[k];
        b[k] -= w;
        for i in k + 1..n {
            b[i] -= w * self.a[i][k];
        }
    }

    /// Q' b
    fn qty(&self, b: &mut [f64]) {
        for k in 0..self.p.min(self.a.len()) {
            self.apply_h(k, b);
        }
    }

    /// solves R x = z[..p]
    fn solve_r(&self, z: &[f64]) -> Vec<f64> {
        let p = self.p;
        let mut x = vec![0.0; p];
        for k in (0..p).rev() {
            let mut s = z[k];
            for j in k + 1..p {
                s -= self.a[k][j] * x[j];
            }
            x[k] = s / self.a[k][k];
        }
        x
    }

    /// the rank as R's qr() (LINPACK dqrdc2, tol = 1e-7) would judge it,
    /// approximated by the relative size of R's diagonal
    fn full_rank(&self) -> bool {
        let d: Vec<f64> = (0..self.p).map(|k| self.a[k][k].abs()).collect();
        let mx = d.iter().cloned().fold(0.0, f64::max);
        mx > 0.0 && d.iter().all(|v| *v > 1e-7 * mx)
    }

    /// least squares coefficients for one right hand side
    fn coef(&self, y: &[f64]) -> Vec<f64> {
        let mut b = y.to_vec();
        self.qty(&mut b);
        self.solve_r(&b)
    }
}

/// inverse of a small square matrix (Gauss-Jordan, partial pivoting)
fn mat_inv(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut m: Vec<Vec<f64>> = a.to_vec();
    let mut inv: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
        .collect();
    for c in 0..n {
        let mut piv = c;
        for r in c + 1..n {
            if m[r][c].abs() > m[piv][c].abs() {
                piv = r;
            }
        }
        m.swap(c, piv);
        inv.swap(c, piv);
        let d = m[c][c];
        for j in 0..n {
            m[c][j] /= d;
            inv[c][j] /= d;
        }
        for r in 0..n {
            if r != c {
                let f = m[r][c];
                if f != 0.0 {
                    for j in 0..n {
                        m[r][j] -= f * m[c][j];
                        inv[r][j] -= f * inv[c][j];
                    }
                }
            }
        }
    }
    inv
}

/// determinant of a small square matrix (armadillo's direct formulas up to
/// 3 x 3, else LU)
fn mat_det(a: &[Vec<f64>]) -> f64 {
    let n = a.len();
    match n {
        1 => a[0][0],
        2 => a[0][0] * a[1][1] - a[0][1] * a[1][0],
        3 => {
            let v1 = a[0][0] * (a[2][2] * a[1][1] - a[1][2] * a[2][1]);
            let v2 = a[1][0] * (a[2][2] * a[0][1] - a[0][2] * a[2][1]);
            let v3 = a[2][0] * (a[1][2] * a[0][1] - a[0][2] * a[1][1]);
            v1 - v2 + v3
        }
        _ => {
            let mut m = a.to_vec();
            let mut det = 1.0;
            for c in 0..n {
                let mut piv = c;
                for r in c + 1..n {
                    if m[r][c].abs() > m[piv][c].abs() {
                        piv = r;
                    }
                }
                if piv != c {
                    m.swap(c, piv);
                    det = -det;
                }
                let d = m[c][c];
                if d == 0.0 {
                    return 0.0;
                }
                det *= d;
                for r in c + 1..n {
                    let f = m[r][c] / d;
                    for j in c..n {
                        m[r][j] -= f * m[c][j];
                    }
                }
            }
            det
        }
    }
}

/// X' diag(w) X
fn xtwx(x: &[Vec<f64>], w: &[f64]) -> Vec<Vec<f64>> {
    let p = x[0].len();
    let mut b = vec![vec![0.0; p]; p];
    for a in 0..p {
        for c in 0..p {
            let mut s = 0.0;
            for (i, r) in x.iter().enumerate() {
                s += r[a] * (r[c] * w[i]);
            }
            b[a][c] = s;
        }
    }
    b
}

fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let (n, k, p) = (a.len(), b.len(), b[0].len());
    let mut c = vec![vec![0.0; p]; n];
    for i in 0..n {
        for j in 0..p {
            let mut s = 0.0;
            for l in 0..k {
                s += a[i][l] * b[l][j];
            }
            c[i][j] = s;
        }
    }
    c
}

/// A factor of the experimental design: its values and its sorted levels
#[derive(Clone)]
struct Factor {
    name: String,
    values: Vec<String>,
    levels: Vec<String>,
    /// read.delim makes an all-numeric column numeric: a covariate, not a factor
    numeric: Option<Vec<f64>>,
}

impl Factor {
    fn new(name: &str, values: &[String]) -> Factor {
        let numeric: Option<Vec<f64>> = values
            .iter()
            .map(|v| v.trim().parse::<f64>().ok().filter(|x| x.is_finite()))
            .collect();
        let mut levels: Vec<String> = values.to_vec();
        levels.sort_by(|a, b| r_collate(a, b));
        levels.dedup();
        Factor {
            name: name.to_string(),
            values: values.to_vec(),
            levels,
            numeric,
        }
    }
}

/// sort order of R's sort() on strings in an English locale: case-insensitive
/// first, then lower case before upper case
fn r_collate(a: &str, b: &str) -> std::cmp::Ordering {
    let key = |s: &str| -> Vec<(u8, u8)> {
        s.bytes()
            .map(|c| {
                let l = c.to_ascii_lowercase();
                let alnum = l.is_ascii_alphanumeric();
                (if alnum { 1 } else { 0 }, l)
            })
            .collect()
    };
    let ka: Vec<u8> = key(a).iter().filter(|k| k.0 == 1).map(|k| k.1).collect();
    let kb: Vec<u8> = key(b).iter().filter(|k| k.0 == 1).map(|k| k.1).collect();
    ka.cmp(&kb)
        .then_with(|| {
            let ca: Vec<bool> = a.bytes().map(|c| c.is_ascii_uppercase()).collect();
            let cb: Vec<bool> = b.bytes().map(|c| c.is_ascii_uppercase()).collect();
            ca.cmp(&cb)
        })
        .then_with(|| a.cmp(b))
}

/// The model matrix of ~Batch+Treatment (or ~Treatment), as model.matrix
/// builds it with treatment contrasts
#[derive(Clone)]
pub struct Design {
    x: Vec<Vec<f64>>,
    /// coefficient names as resultsNames() gives them (results() takes the
    /// last; kept for messages)
    #[allow(dead_code)]
    names: Vec<String>,
    /// the single design variable is a factor with two levels (results()'s
    /// Cook's rule)
    two_level_single: bool,
}

impl Design {
    fn new(factors: &[Factor]) -> Result<Design, Failure> {
        let m = factors[0].values.len();
        let mut x: Vec<Vec<f64>> = vec![vec![1.0]; m];
        let mut names = vec!["Intercept".to_string()];
        for f in factors {
            if let Some(v) = &f.numeric {
                if v.iter().all(|a| *a == v[0]) {
                    return Err(Failure::Error(format!(
                        "design has a single variable, with all samples having the same value ({})",
                        f.name
                    )));
                }
                for (i, r) in x.iter_mut().enumerate() {
                    r.push(v[i]);
                }
                names.push(f.name.clone());
                continue;
            }
            if f.levels.len() < 2 {
                return Err(Failure::Error(format!(
                    "design contains one or more variables with all samples having the same value ({})",
                    f.name
                )));
            }
            for l in &f.levels[1..] {
                for (i, r) in x.iter_mut().enumerate() {
                    r.push(if f.values[i] == *l { 1.0 } else { 0.0 });
                }
                names.push(make_name(&format!("{}_{}_vs_{}", f.name, l, f.levels[0])));
            }
        }
        if x.len() < x[0].len() {
            return Err(Failure::Error(
                "the model matrix is not full rank, so the model cannot be fit as specified".into(),
            ));
        }
        if !Qr::new(x.clone()).full_rank() {
            return Err(Failure::Error(
                "the model matrix is not full rank, so the model cannot be fit as specified".into(),
            ));
        }
        let two_level_single =
            factors.len() == 1 && factors[0].numeric.is_none() && factors[0].levels.len() == 2;
        Ok(Design {
            x,
            names,
            two_level_single,
        })
    }

    fn m(&self) -> usize {
        self.x.len()
    }

    fn p(&self) -> usize {
        self.x[0].len()
    }

    /// the cells of the design: the distinct rows of the model matrix, as
    /// ids in order of appearance
    fn cells(&self) -> Vec<usize> {
        let mut seen: Vec<&Vec<f64>> = Vec::new();
        self.x
            .iter()
            .map(|r| match seen.iter().position(|s| *s == r) {
                Some(i) => i,
                None => {
                    seen.push(r);
                    seen.len() - 1
                }
            })
            .collect()
    }

    /// nOrMoreInCell
    fn n_or_more_in_cell(&self, n: usize) -> Vec<bool> {
        let c = self.cells();
        c.iter()
            .map(|a| c.iter().filter(|b| *b == a).count() >= n)
            .collect()
    }

    /// linearMu: as many groups as coefficients
    fn linear_mu(&self) -> bool {
        let c = self.cells();
        c.iter().max().map(|v| v + 1).unwrap_or(0) == self.p()
    }
}

/// make.names for a syntactic name
fn make_name(s: &str) -> String {
    let mut out: String = s
        .chars()
        .map(|c| {
            if c.is_alphanumeric() || c == '.' || c == '_' {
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

/// the log posterior of log(alpha) and its derivative with a design matrix
/// (DESeq2.cpp log_posterior / dlog_posterior, Cox-Reid term)
/// libm's pow, called at run time as DESeq2's compiled C++ does (Rcpp
/// sugar pow(x, -1) is not 1/x there)
fn cpow(x: f64, e: f64) -> f64 {
    x.powf(std::hint::black_box(e))
}

struct LogPost<'a> {
    y: &'a [f64],
    mu: &'a [f64],
    x: &'a [Vec<f64>],
    prior: Option<(f64, f64)>,
}

impl LogPost<'_> {
    fn lp(&self, a: f64) -> f64 {
        let alpha = a.exp();
        let w: Vec<f64> = self.mu.iter().map(|m| 1.0 / (1.0 / m + alpha)).collect();
        let b = xtwx(self.x, &w);
        let cr = -0.5 * arma_det(&b).ln();
        let an = 1.0 / alpha;
        let lg = nmath::lgammafn(an);
        let mut ll = 0.0;
        for (y, m) in self.y.iter().zip(self.mu) {
            ll += nmath::lgammafn(y + an) - lg - y * (m + an).ln() - an * (1.0 + m * alpha).ln();
        }
        let prior = match self.prior {
            Some((mean, s2)) => -0.5 * ((a - mean) * (a - mean)) / s2,
            None => 0.0,
        };
        ll + prior + cr
    }

    fn dlp(&self, a: f64) -> f64 {
        let alpha = a.exp();
        // the compiled pow(pow(mu, -1) + alpha, -1) of dlog_posterior is a
        // division (checked against DESeq2's binary)
        let w: Vec<f64> = self.mu.iter().map(|m| 1.0 / (1.0 / m + alpha)).collect();
        let dw: Vec<f64> = self
            .mu
            .iter()
            .map(|m| -1.0 * cpow(1.0 / m + alpha, -2.0))
            .collect();
        let b = xtwx(self.x, &w);
        let db = xtwx(self.x, &dw);
        let ddetb = arma_det(&b) * arma_trace_mul(&arma_inv(&b), &db);
        let cr = -0.5 * ddetb / arma_det(&b);
        let an = 1.0 / alpha;
        let an2 = 1.0 / (alpha * alpha);
        let dg = r_digamma(an);
        let mut s = 0.0;
        for (y, m) in self.y.iter().zip(self.mu) {
            s += dg + (1.0 + m * alpha).ln()
                - m * alpha * cpow(1.0 + m * alpha, -1.0)
                - r_digamma(y + an)
                + y * cpow(m + an, -1.0);
        }
        let ll = an2 * s;
        let prior = match self.prior {
            Some((mean, s2)) => -1.0 * (a - mean) / s2,
            None => 0.0,
        };
        (ll + cr) * alpha + prior
    }

    /// fitDisp: (log alpha, iterations, initial lp, last lp)
    fn fit(&self, log_alpha: f64) -> (f64, usize, f64, f64) {
        let (kappa_0, tol, maxit, epsilon) = (1.0, 1e-6, 100usize, 1e-4);
        let min_log_alpha = (MIN_DISP / 10.0).ln();
        let mut a = log_alpha;
        let mut lp = self.lp(a);
        let mut dlp = self.dlp(a);
        let mut kappa = kappa_0;
        let initial = lp;
        let mut iter = 0usize;
        let mut accept = 0usize;
        for _ in 0..maxit {
            iter += 1;
            let ap = a + kappa * dlp;
            if ap < -30.0 {
                kappa = (-30.0 - a) / dlp;
            }
            if ap > 10.0 {
                kappa = (10.0 - a) / dlp;
            }
            let theta = -self.lp(a + kappa * dlp);
            let theta_hat = -lp - kappa * epsilon * dlp * dlp;
            if theta <= theta_hat {
                accept += 1;
                a += kappa * dlp;
                let lpnew = self.lp(a);
                let change = lpnew - lp;
                if change < tol {
                    lp = lpnew;
                    break;
                }
                if a < min_log_alpha {
                    break;
                }
                lp = lpnew;
                dlp = self.dlp(a);
                kappa = (kappa * 1.1).min(kappa_0);
                if accept % 5 == 0 {
                    kappa /= 2.0;
                }
            } else {
                kappa /= 2.0;
            }
        }
        (a, iter, initial, lp)
    }

    /// fitDispGrid: exp(log alpha) at the best of two 20-point grids
    fn grid(&self, m: usize) -> f64 {
        let grid = r_seq(MIN_DISP.ln(), (10f64.max(m as f64)).ln(), 20);
        let best = |g: &[f64]| -> f64 {
            let mut bi = 0;
            let mut bv = f64::NEG_INFINITY;
            for (i, &a) in g.iter().enumerate() {
                let v = self.lp(a);
                if v > bv {
                    bv = v;
                    bi = i;
                }
            }
            g[bi]
        };
        let delta = grid[1] - grid[0];
        let a_hat = best(&grid);
        let n = grid.len();
        let (lo, hi) = (a_hat - delta, a_hat + delta);
        let step = (hi - lo) / (n - 1) as f64;
        let fine: Vec<f64> = (0..n)
            .map(|i| if i == n - 1 { hi } else { lo + i as f64 * step })
            .collect();
        best(&fine).exp()
    }
}

const LARGE_BETA: f64 = 30.0;

/// fitBeta for one row (the QR branch): betas on the natural log scale
struct BetaRow {
    beta: Vec<f64>,
    var: Vec<f64>,
    hat: Vec<f64>,
    iter: usize,
}

#[allow(clippy::too_many_arguments)]
fn fit_beta_row(
    y: &[f64],
    nf: &[f64],
    x: &[Vec<f64>],
    alpha: f64,
    beta0: &[f64],
    lambda: &[f64],
    tol: f64,
    maxit: usize,
    minmu: f64,
) -> BetaRow {
    let m = y.len();
    let p = x[0].len();
    let mu_of = |b: &[f64]| -> Vec<f64> {
        (0..m)
            .map(|j| {
                let mut e = 0.0;
                for k in 0..p {
                    e += x[j][k] * b[k];
                }
                (nf[j] * e.exp()).max(minmu)
            })
            .collect()
    };
    let mut beta = beta0.to_vec();
    let mut mu = mu_of(&beta);
    let mut dev_old = 0.0;
    let mut iter = 0usize;
    for t in 0..maxit {
        iter += 1;
        let w: Vec<f64> = mu.iter().map(|m| m / (1.0 + alpha * m)).collect();
        let mut a: Vec<Vec<f64>> = Vec::with_capacity(m + p);
        for j in 0..m {
            let sw = w[j].sqrt();
            a.push(x[j].iter().map(|v| v * sw).collect());
        }
        for k in 0..p {
            let mut r = vec![0.0; p];
            r[k] = lambda[k].sqrt();
            a.push(r);
        }
        let mut acol = vec![0.0; (m + p) * p];
        for (i, row) in a.iter().enumerate() {
            for k in 0..p {
                acol[i + k * (m + p)] = row[k];
            }
        }
        let (q, r) = lapack_qr_econ(m + p, p, acol);
        let mut bz = vec![0.0; m + p];
        for j in 0..m {
            let z = (mu[j] / nf[j]).ln() + (y[j] - mu[j]) / mu[j];
            bz[j] = z * w[j].sqrt();
        }
        let mut gamma: Vec<f64> = (0..p)
            .map(|k| {
                let mut t = 0.0;
                for i in 0..m + p {
                    t += q[i + k * (m + p)] * bz[i];
                }
                t
            })
            .collect();
        r_solve_upper(&r, &mut gamma);
        beta = gamma;
        if beta.iter().any(|v| v.abs() > LARGE_BETA) {
            iter = maxit;
            break;
        }
        mu = mu_of(&beta);
        let size = 1.0 / alpha;
        let mut dev = 0.0;
        for j in 0..m {
            dev += -2.0 * nmath::dnbinom_mu_log(y[j], size, mu[j]);
        }
        let conv = (dev - dev_old).abs() / (dev.abs() + 0.1);
        if conv.is_nan() {
            iter = maxit;
            break;
        }
        if t > 0 && conv < tol {
            break;
        }
        dev_old = dev;
    }
    let w: Vec<f64> = mu.iter().map(|m| m / (1.0 + alpha * m)).collect();
    let xw: Vec<Vec<f64>> = (0..m)
        .map(|j| x[j].iter().map(|v| v * w[j].sqrt()).collect())
        .collect();
    let b = xtwx(x, &w);
    let mut br = b.clone();
    for k in 0..p {
        br[k][k] += lambda[k];
    }
    let inv = arma_inv(&br);
    let hat: Vec<f64> = (0..m)
        .map(|j| {
            let mut h = 0.0;
            for i1 in 0..p {
                for i2 in 0..p {
                    h += xw[j][i1] * (xw[j][i2] * inv[i2][i1]);
                }
            }
            h
        })
        .collect();
    let sigma = mat_mul(&mat_mul(&inv, &b), &inv);
    BetaRow {
        beta,
        var: (0..p).map(|k| sigma[k][k]).collect(),
        hat,
        iter,
    }
}

/// fitNbinomGLMs with betaPrior=FALSE: coefficients and standard errors on
/// the log2 scale
struct GlmFit {
    beta: Vec<Vec<f64>>,
    se: Vec<Vec<f64>>,
    mu: Vec<Vec<f64>>,
    hat: Vec<Vec<f64>>,
    conv: Vec<bool>,
}

fn fit_nbinom_glms(
    y: &[Vec<f64>],
    sf: &[f64],
    x: &[Vec<f64>],
    alpha: &[f64],
    minmu: f64,
) -> Result<GlmFit, Failure> {
    let m = sf.len();
    let p = x[0].len();
    let maxit = 100;
    let ln2 = 2f64.ln();
    let lambda_log2 = vec![1e-6; p];
    let lambda: Vec<f64> = lambda_log2.iter().map(|l| l / (ln2 * ln2)).collect();
    let l2e = 1f64.exp().log2();
    let qrx = LinModel::new(x);
    let mut out = GlmFit {
        beta: Vec::with_capacity(y.len()),
        se: Vec::with_capacity(y.len()),
        mu: Vec::with_capacity(y.len()),
        hat: Vec::with_capacity(y.len()),
        conv: Vec::with_capacity(y.len()),
    };
    for (i, yr) in y.iter().enumerate() {
        // initial betas: least squares of log(normalized counts + .1)
        let ly: Vec<f64> = (0..m).map(|j| (yr[j] / sf[j] + 0.1).ln()).collect();
        let beta0 = qrx.coef(&ly);
        let r = fit_beta_row(yr, sf, x, alpha[i], &beta0, &lambda, 1e-8, maxit, minmu);
        let mut mu: Vec<f64> = (0..m)
            .map(|j| {
                let mut e = 0.0;
                for k in 0..p {
                    e += x[j][k] * r.beta[k];
                }
                sf[j] * e.exp()
            })
            .collect();
        let stable = r.beta.iter().all(|v| !v.is_nan());
        let var_pos = r.var.iter().all(|v| *v > 0.0);
        let mut conv = r.iter < maxit;
        let mut beta: Vec<f64> = r.beta.iter().map(|b| l2e * b).collect();
        let mut se: Vec<f64> = r.var.iter().map(|v| l2e * v.max(0.0).sqrt()).collect();
        if !conv || !stable || !var_pos {
            let start: Vec<f64> = if stable && beta.iter().all(|b| b.abs() < LARGE_BETA) {
                beta.clone()
            } else {
                beta0.clone()
            };
            let a = alpha[i];
            let size = 1.0 / a;
            let sd: Vec<f64> = lambda_log2.iter().map(|l| (1.0 / l).sqrt()).collect();
            let objective = |pv: &[f64]| -> f64 {
                let mut ll = crate::rmath::LSum::new();
                for j in 0..m {
                    let mut e = 0.0;
                    for k in 0..p {
                        e += x[j][k] * pv[k];
                    }
                    // R's 2^e: libm pow (kept from becoming exp2)
                    let mu_j = sf[j] * std::hint::black_box(2.0f64).powf(e);
                    ll.add(nmath::dnbinom_mu_log(yr[j], size, mu_j));
                }
                let mut lp = crate::rmath::LSum::new();
                for k in 0..p {
                    let z = ((pv[k] - 0.0) / sd[k]).abs();
                    lp.add(-(nmath::M_LN_SQRT_2PI + 0.5 * z * z + sd[k].ln()));
                }
                let v = -1.0 * (ll.get() + lp.get());
                if v.is_finite() { v } else { 1e300 }
            };
            let (par, fail) = lbfgsb_optim(&objective, &start, -LARGE_BETA, LARGE_BETA)?;
            if fail == 0 {
                conv = true;
            }
            beta = par.clone();
            let mu_row: Vec<f64> = (0..m)
                .map(|j| {
                    let mut e = 0.0;
                    for k in 0..p {
                        e += x[j][k] * par[k];
                    }
                    sf[j] * std::hint::black_box(2.0f64).powf(e)
                })
                .collect();
            mu = mu_row.clone();
            // (mu_row^-1 + alpha)^-1 in R: libm pow
            let w: Vec<f64> = mu_row
                .iter()
                .map(|mm| cpow(cpow(if *mm < minmu { minmu } else { *mm }, -1.0) + a, -1.0))
                .collect();
            let b = xtwx(x, &w);
            let mut br = b.clone();
            for k in 0..p {
                br[k][k] += lambda[k];
            }
            let inv = r_solve_inv(&br);
            let sigma = mat_mul(&mat_mul(&inv, &b), &inv);
            se = (0..p).map(|k| l2e * sigma[k][k].max(0.0).sqrt()).collect();
        }
        if se.iter().any(|v| v.is_nan()) {
            return Err(Failure::Error("NA standard errors in fitNbinomGLMs".into()));
        }
        out.beta.push(beta);
        out.se.push(se);
        out.mu.push(mu);
        out.hat.push(r.hat);
        out.conv.push(conv);
    }
    Ok(out)
}

/// The dispersion estimates of estimateDispersions() with a design
struct Dispersions {
    /// gene-wise estimates (non-zero rows)
    gene: Vec<f64>,
    /// the fitted mu of the gene-wise step, bounded below by 0.5
    mu: Vec<Vec<f64>>,
}

/// estimateDispersionsGeneEst for the rows y (none all zero)
fn gene_est(y: &[Vec<f64>], sf: &[f64], d: &Design) -> Result<Dispersions, Failure> {
    let m = sf.len();
    let p = d.p();
    let x = &d.x;
    if m == p {
        return Err(Failure::Error(
            "The design matrix has the same number of samples and coefficients to fit, so estimation of dispersion is not possible".into(),
        ));
    }
    let max_disp = 10f64.max(m as f64);
    let minmu = 0.5;
    let xim = r_mean(&sf.iter().map(|s| 1.0 / s).collect::<Vec<f64>>());
    let qrx = LinModel::new(x);
    let n = y.len();
    let mut alpha_init = Vec::with_capacity(n);
    let mut lin_mu: Vec<Vec<f64>> = Vec::with_capacity(n);
    for r in y {
        let norm: Vec<f64> = r.iter().zip(sf).map(|(c, s)| c / s).collect();
        let fitted = qrx.fitted(&norm);
        let mean = row_mean(&norm);
        let var = row_var(&norm);
        let rough = (ld_sum((0..m).map(|j| {
            let mu = fitted[j].max(1.0);
            ((norm[j] - mu) * (norm[j] - mu) - mu) / (mu * mu)
        })) / (m - p) as f64)
            .max(0.0);
        let moments = (var - xim * mean) / (mean * mean);
        alpha_init.push(rough.min(moments).max(MIN_DISP).min(max_disp));
        lin_mu.push(fitted.iter().zip(sf).map(|(f, s)| f * s).collect());
    }
    let mu: Vec<Vec<f64>> = if d.linear_mu() {
        lin_mu
    } else {
        fit_nbinom_glms(y, sf, x, &alpha_init, minmu)?.mu
    };
    let mu: Vec<Vec<f64>> = mu
        .into_iter()
        .map(|r| {
            r.into_iter()
                .map(|v| if v < minmu { minmu } else { v })
                .collect()
        })
        .collect();
    let gene: Vec<f64> = (0..n)
        .map(|i| {
            let lp = LogPost {
                y: &y[i],
                mu: &mu[i],
                x,
                prior: None,
            };
            let init = alpha_init[i];
            let (la, iter, initial, last) = lp.fit(init.ln());
            let mut disp = la.exp().min(max_disp);
            if last < initial + initial.abs() / 1e6 {
                disp = init;
            }
            let conv = iter < 100 && iter != 1;
            if !conv && disp > MIN_DISP * 10.0 {
                disp = lp.grid(m);
            }
            disp.max(MIN_DISP).min(max_disp)
        })
        .collect();
    Ok(Dispersions { gene, mu })
}

/// estimateDispersionsFit: the parametric trend, or local regression when
/// it fails
fn fit_trend(means: &[f64], gene: &[f64]) -> Result<Trend, Failure> {
    let use_fit: Vec<usize> = (0..gene.len())
        .filter(|&i| gene[i] > 100.0 * MIN_DISP)
        .collect();
    if use_fit.is_empty() {
        return Err(Failure::Error(
            "all gene-wise dispersion estimates are within 2 orders of magnitude from the minimum value".into(),
        ));
    }
    let mm: Vec<f64> = use_fit.iter().map(|&i| means[i]).collect();
    let ds: Vec<f64> = use_fit.iter().map(|&i| gene[i]).collect();
    if let Ok(c) = parametric_fit(&mm, &ds) {
        return Ok(Trend::Parametric(c));
    }
    let lm: Vec<f64> = mm.iter().map(|m| m.ln()).collect();
    let ld: Vec<f64> = ds.iter().map(|v| v.ln()).collect();
    Locfit::fit(&lm, &ld, &mm)
        .map(Trend::Local)
        .map_err(Failure::Error)
}

/// R's mad(x)^2
fn mad_sq(v: &[f64]) -> f64 {
    let mut a = v.to_vec();
    let c = median(&mut a);
    let mut d: Vec<f64> = v.iter().map(|x| (x - c).abs()).collect();
    let m = 1.4826 * median(&mut d);
    m * m
}

/// loess(y ~ x, span, degree = 2) with R's defaults (surface =
/// "interpolate": a k-d tree whose vertices carry local quadratic fits,
/// blended by cubic Hermite interpolation), for one predictor; returns the
/// predictions at `at`
fn loess_1d(x: &[f64], y: &[f64], span: f64, at: &[f64]) -> Vec<f64> {
    let n = x.len();
    // the points sorted by x (the k-d tree only ever looks at order)
    let mut ord: Vec<usize> = (0..n).collect();
    ord.sort_by(|&a, &b| x[a].partial_cmp(&x[b]).unwrap());
    let xs: Vec<f64> = ord.iter().map(|&i| x[i]).collect();
    let nf = n.min((n as f64 * span + 1e-5).floor() as usize);
    let fc = (n as f64 * (span * 0.2)).floor() as usize;
    // ehg126: bounding box, a little expanded
    let (alpha, beta) = (xs[0], xs[n - 1]);
    let mu = 0.005 * (beta - alpha).max(1e-10 * alpha.abs().max(beta.abs()) + 1e-30);
    let mut verts = vec![alpha - mu, beta + mu];
    // cells: (lo index, hi index (1-based, inclusive), lower vertex, upper
    // vertex, split value, children)
    struct Cell {
        l: usize,
        u: usize,
        vlo: usize,
        vhi: usize,
        split: Option<(f64, usize, usize)>,
    }
    let mut cells = vec![Cell {
        l: 1,
        u: n,
        vlo: 0,
        vhi: 1,
        split: None,
    }];
    let mut p = 0;
    while p < cells.len() {
        let (l, u) = (cells[p].l, cells[p].u);
        let mut leaf = u - l + 1 <= fc;
        if !leaf {
            leaf = cells.len() + 2 > n.max(200) || (n.max(200) as f64) < verts.len() as f64 + 1.0;
        }
        let mut m = (l + u) / 2;
        if !leaf {
            // ties go with the hi son
            let mut offset: i64 = 0;
            loop {
                let mo = m as i64 + offset;
                if mo >= u as i64 || mo < l as i64 {
                    break;
                }
                let mo = mo as usize;
                if xs[mo - 1] == xs[mo] {
                    offset = -offset;
                    if offset >= 0 {
                        offset += 1;
                    }
                } else {
                    m = mo;
                    break;
                }
            }
            let v = xs[m - 1];
            leaf = verts[cells[p].vlo] == v || verts[cells[p].vhi] == v;
        }
        if !leaf {
            let v = xs[m - 1];
            let vi = match verts.iter().position(|w| *w == v) {
                Some(i) => i,
                None => {
                    verts.push(v);
                    verts.len() - 1
                }
            };
            let (vlo, vhi) = (cells[p].vlo, cells[p].vhi);
            let lo = cells.len();
            cells.push(Cell {
                l,
                u: m,
                vlo,
                vhi: vi,
                split: None,
            });
            cells.push(Cell {
                l: m + 1,
                u,
                vlo: vi,
                vhi,
                split: None,
            });
            cells[p].split = Some((v, lo, lo + 1));
        }
        p += 1;
    }
    // local quadratic fits at the vertices: value and slope
    let vval: Vec<(f64, f64)> = verts
        .iter()
        .map(|&q| {
            let mut dist: Vec<f64> = xs.iter().map(|xi| (xi - q) * (xi - q)).collect();
            let mut sorted = dist.clone();
            sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let rho = sorted[nf - 1] * 1f64.max(span);
            let mut rows: Vec<Vec<f64>> = Vec::new();
            let mut eta: Vec<f64> = Vec::new();
            for (i, d) in dist.iter_mut().enumerate() {
                if *d < rho {
                    let w0 = (*d / rho).sqrt();
                    let w = (1.0 * (1.0 - w0 * w0 * w0).powi(3)).sqrt();
                    let dx = xs[i] - q;
                    rows.push(vec![w, w * dx, w * dx * dx]);
                    eta.push(w * y[ord[i]]);
                }
            }
            // equilibrate the columns, then least squares
            let mut colnor = [1.0; 3];
            for (j, c) in colnor.iter_mut().enumerate() {
                let s = rows.iter().map(|r| r[j] * r[j]).sum::<f64>().sqrt();
                if s > 0.0 {
                    for r in rows.iter_mut() {
                        r[j] /= s;
                    }
                    *c = s;
                }
            }
            let coef = Qr::new(rows).coef(&eta);
            (coef[0] / colnor[0], coef[1] / colnor[1])
        })
        .collect();
    at.iter()
        .map(|&z| {
            let mut j = 0;
            while let Some((xi, lo, hi)) = cells[j].split {
                j = if z <= xi { lo } else { hi };
            }
            let (ll, ur) = (cells[j].vlo, cells[j].vhi);
            let h = (z - verts[ll]) / (verts[ur] - verts[ll]);
            let phi0 = (1.0 - h) * (1.0 - h) * (1.0 + 2.0 * h);
            let phi1 = h * h * (3.0 - 2.0 * h);
            let psi0 = h * (1.0 - h) * (1.0 - h);
            let psi1 = h * h * (h - 1.0);
            phi0 * vval[ll].0
                + phi1 * vval[ur].0
                + (psi0 * vval[ll].1 + psi1 * vval[ur].1) * (verts[ur] - verts[ll])
        })
        .collect()
}

/// hist(x, breaks = -20:20/2, plot = FALSE)$density
fn hist_density(x: &[f64]) -> Vec<f64> {
    let breaks: Vec<f64> = (-20..=20).map(|i| i as f64 / 2.0).collect();
    let nb = breaks.len();
    let diddle = 1e-7 * 0.5;
    let fb: Vec<f64> = (0..nb)
        .map(|i| breaks[i] + if i == 0 { -diddle } else { diddle })
        .collect();
    let mut counts = vec![0usize; nb - 1];
    for &v in x {
        let (mut lo, mut hi) = (0usize, nb - 1);
        if fb[lo] <= v && (v < fb[hi] || v == fb[hi]) {
            while hi - lo >= 2 {
                let new = (hi + lo) / 2;
                if v > fb[new] {
                    lo = new;
                } else {
                    hi = new;
                }
            }
            counts[lo] += 1;
        }
    }
    let n = x.len() as f64;
    counts.iter().map(|&c| c as f64 / (n * 0.5)).collect()
}

/// estimateDispersionsPriorVar for 1 to 3 residual degrees of freedom: the
/// prior variance whose simulated log dispersion residuals best match the
/// observed ones (KL divergence over a grid, smoothed by loess)
fn prior_var_mc(resid: &[f64], df: usize) -> f64 {
    let mut rng = RRng::new(2);
    let obs: Vec<f64> = resid
        .iter()
        .cloned()
        .filter(|v| *v > -10.0 && *v < 10.0)
        .collect();
    let obs_d = hist_density(&obs);
    let grid = r_seq(0.0, 8.0, 200);
    let ldf = (df as f64).ln();
    let kl: Vec<f64> = grid
        .iter()
        .map(|&v| {
            let chi: Vec<f64> = (0..10000)
                .map(|_| rng.rgamma(df as f64 / 2.0, 2.0).ln())
                .collect();
            let sd = v.sqrt();
            let rnd: Vec<f64> = (0..10000)
                .map(|i| {
                    let nr = if sd == 0.0 { 0.0 } else { sd * rng.norm_rand() };
                    chi[i] + nr - ldf
                })
                .filter(|v| *v > -10.0 && *v < 10.0)
                .collect();
            let rnd_d = hist_density(&rnd);
            let small = obs_d
                .iter()
                .chain(rnd_d.iter())
                .cloned()
                .filter(|v| *v > 0.0)
                .fold(f64::INFINITY, f64::min);
            ld_sum(
                obs_d
                    .iter()
                    .zip(&rnd_d)
                    .map(|(o, r)| o * ((o + small).ln() - (r + small).ln())),
            )
        })
        .collect();
    let fine = r_seq(0.0, 8.0, 1000);
    let fitted = loess_1d(&grid, &kl, 0.2, &fine);
    let mut best = 0;
    for i in 1..fitted.len() {
        if fitted[i] < fitted[best] {
            best = i;
        }
    }
    fine[best].max(0.25)
}

/// the dispersion prior variance (estimateDispersionsPriorVar)
fn disp_prior_var(gene: &[f64], fit: &[f64], var_log: f64, m: usize, p: usize) -> f64 {
    if m > p && m - p <= 3 {
        let resid: Vec<f64> = gene
            .iter()
            .zip(fit)
            .filter(|(g, _)| **g >= MIN_DISP * 100.0)
            .map(|(g, f)| g.ln() - f.ln())
            .collect();
        return prior_var_mc(&resid, m - p);
    }
    if m > p {
        (var_log - r_trigamma((m - p) as f64 / 2.0)).max(0.25)
    } else {
        var_log
    }
}

/// varLogDispEsts, as dispersionFunction<- computes it
fn var_log_disp(gene: &[f64], fit: &[f64]) -> Option<f64> {
    let r: Vec<f64> = gene
        .iter()
        .zip(fit)
        .filter(|(g, _)| **g >= MIN_DISP * 100.0)
        .map(|(g, f)| g.ln() - f.ln())
        .collect();
    if r.is_empty() { None } else { Some(mad_sq(&r)) }
}

/// estimateDispersionsMAP for given rows: the final dispersions
#[allow(clippy::too_many_arguments)]
fn disp_map(
    y: &[Vec<f64>],
    mu: &[Vec<f64>],
    x: &[Vec<f64>],
    gene: &[f64],
    fit: &[f64],
    prior_var: f64,
    var_log: f64,
    m: usize,
) -> Vec<f64> {
    let max_disp = 10f64.max(m as f64);
    (0..y.len())
        .map(|i| {
            let init = if gene[i] > 0.1 * fit[i] {
                gene[i]
            } else {
                fit[i]
            };
            let lp = LogPost {
                y: &y[i],
                mu: &mu[i],
                x,
                prior: Some((fit[i].ln(), prior_var)),
            };
            let (la, iter, _, _) = lp.fit(init.ln());
            let mut map = la.exp();
            if iter >= 100 {
                map = lp.grid(m);
            }
            map = map.max(MIN_DISP).min(max_disp);
            let outlier = gene[i].ln() > fit[i].ln() + 2.0 * var_log.sqrt();
            if outlier { gene[i] } else { map }
        })
        .collect()
}

/// mean(x, trim = t)
fn trimmed_mean(v: &[f64], trim: f64) -> f64 {
    let n = v.len();
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if trim >= 0.5 {
        return median(&mut s);
    }
    let lo = (n as f64 * trim).floor() as usize + 1;
    let hi = n + 1 - lo;
    r_mean(&s[lo - 1..hi])
}

/// robustMethodOfMomentsDisp
fn robust_mom_disp(norm: &[Vec<f64>], d: &Design) -> Vec<f64> {
    let three = d.n_or_more_in_cell(3);
    let m = d.m();
    let cells = d.cells();
    norm.iter()
        .map(|r| {
            let v = if three.iter().any(|b| *b) {
                let ncell = cells.iter().max().unwrap() + 1;
                let mut best = f64::NEG_INFINITY;
                let mut first = true;
                for c in 0..ncell {
                    let idx: Vec<usize> = (0..m).filter(|&j| cells[j] == c).collect();
                    if idx.len() < 3 {
                        continue;
                    }
                    let n = idx.len();
                    let k = if n as f64 <= 3.5 {
                        0
                    } else if n as f64 <= 23.5 {
                        1
                    } else {
                        2
                    };
                    let trim = [1.0 / 3.0, 1.0 / 4.0, 1.0 / 8.0][k];
                    let scale = [2.04, 1.86, 1.51][k];
                    let vals: Vec<f64> = idx.iter().map(|&j| r[j]).collect();
                    let cm = trimmed_mean(&vals, trim);
                    let sq: Vec<f64> = vals.iter().map(|v| (v - cm) * (v - cm)).collect();
                    let ve = scale * trimmed_mean(&sq, trim);
                    if first || ve > best || ve.is_nan() {
                        best = ve;
                        first = false;
                    }
                }
                best
            } else {
                let rm = trimmed_mean(r, 1.0 / 8.0);
                let sq: Vec<f64> = r.iter().map(|v| (v - rm) * (v - rm)).collect();
                1.51 * trimmed_mean(&sq, 1.0 / 8.0)
            };
            let mean = row_mean(r);
            ((v - mean) / (mean * mean)).max(0.04)
        })
        .collect()
}

/// R's lowess(x, y, f, iter = 3, delta = 0.01 * diff(range(x))) for sorted x
fn lowess(x: &[f64], y: &[f64], f: f64) -> Vec<f64> {
    let n = x.len();
    let nsteps = 3;
    let delta = 0.01 * (x[n - 1] - x[0]);
    if n < 2 {
        return y.to_vec();
    }
    let mut ys = vec![0.0; n + 1];
    let mut rw = vec![0.0; n + 1];
    let mut res = vec![0.0; n + 1];
    // 1-based views
    let xx: Vec<f64> = std::iter::once(0.0).chain(x.iter().cloned()).collect();
    let yy: Vec<f64> = std::iter::once(0.0).chain(y.iter().cloned()).collect();
    let ns = 2.max(n.min((f * n as f64 + 1e-7) as usize));
    let lowest = |xs: f64,
                  nleft: usize,
                  nright: usize,
                  w: &mut [f64],
                  userw: bool,
                  rw: &[f64]|
     -> Option<f64> {
        let range = xx[n] - xx[1];
        let h = (xs - xx[nleft]).max(xx[nright] - xs);
        let h9 = 0.999 * h;
        let h1 = 0.001 * h;
        let mut a = 0.0;
        let mut j = nleft;
        while j <= n {
            w[j] = 0.0;
            let r = (xx[j] - xs).abs();
            if r <= h9 {
                if r <= h1 {
                    w[j] = 1.0;
                } else {
                    let q = r / h;
                    let c = 1.0 - q * q * q;
                    w[j] = c * c * c;
                }
                if userw {
                    w[j] *= rw[j];
                }
                a += w[j];
            } else if xx[j] > xs {
                break;
            }
            j += 1;
        }
        let nrt = j - 1;
        if a <= 0.0 {
            return None;
        }
        for j in nleft..=nrt {
            w[j] /= a;
        }
        if h > 0.0 {
            let mut a = 0.0;
            for j in nleft..=nrt {
                a += w[j] * xx[j];
            }
            let mut b = xs - a;
            let mut c = 0.0;
            for j in nleft..=nrt {
                c += w[j] * (xx[j] - a) * (xx[j] - a);
            }
            if c.sqrt() > 0.001 * range {
                b /= c;
                for j in nleft..=nrt {
                    w[j] *= b * (xx[j] - a) + 1.0;
                }
            }
        }
        let mut ys = 0.0;
        for j in nleft..=nrt {
            ys += w[j] * yy[j];
        }
        Some(ys)
    };
    let mut iter = 1;
    while iter <= nsteps + 1 {
        let mut nleft = 1;
        let mut nright = ns;
        let mut last = 0usize;
        let mut i = 1usize;
        loop {
            if nright < n {
                let d1 = xx[i] - xx[nleft];
                let d2 = xx[nright + 1] - xx[i];
                if d1 > d2 {
                    nleft += 1;
                    nright += 1;
                    continue;
                }
            }
            // rw is 0-based in the C code: shift it to 1-based here
            let rw1: Vec<f64> = std::iter::once(0.0)
                .chain(rw[..n].iter().cloned())
                .collect();
            match lowest(xx[i], nleft, nright, &mut res, iter > 1, &rw1) {
                Some(v) => ys[i] = v,
                None => ys[i] = yy[i],
            }
            if last + 1 < i {
                let denom = xx[i] - xx[last];
                for j in last + 1..i {
                    let alpha = (xx[j] - xx[last]) / denom;
                    ys[j] = alpha * ys[i] + (1.0 - alpha) * ys[last];
                }
            }
            last = i;
            let cut = xx[last] + delta;
            i = last + 1;
            while i <= n {
                if xx[i] > cut {
                    break;
                }
                if xx[i] == xx[last] {
                    ys[i] = ys[last];
                    last = i;
                }
                i += 1;
            }
            i = (last + 1).max(i - 1);
            if last >= n {
                break;
            }
        }
        for i in 0..n {
            res[i] = yy[i + 1] - ys[i + 1];
        }
        let mut sc = 0.0;
        for i in 0..n {
            sc += res[i].abs();
        }
        sc /= n as f64;
        if iter > nsteps {
            break;
        }
        for i in 0..n {
            rw[i] = res[i].abs();
        }
        let m1 = n / 2;
        let mut srt: Vec<f64> = rw[..n].to_vec();
        srt.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let cmad = if n % 2 == 0 {
            let m2 = n - m1 - 1;
            3.0 * (srt[m1] + srt[m2])
        } else {
            6.0 * srt[m1]
        };
        if cmad < 1e-7 * sc {
            break;
        }
        let c9 = 0.999 * cmad;
        let c1 = 0.001 * cmad;
        for i in 0..n {
            let r = res[i].abs();
            rw[i] = if r <= c1 {
                1.0
            } else if r <= c9 {
                let q = r / cmad;
                (1.0 - q * q) * (1.0 - q * q)
            } else {
                0.0
            };
        }
        iter += 1;
    }
    ys[1..].to_vec()
}

/// The Wald test of DESeq() for the last coefficient, per row (None = NA)
struct Wald {
    lfc: Vec<Option<f64>>,
    se: Vec<Option<f64>>,
    stat: Vec<Option<f64>>,
    pvalue: Vec<Option<f64>>,
    /// Cook's distances (rows x samples) and their maximum per row
    cooks: Vec<Vec<f64>>,
    max_cooks: Vec<Option<f64>>,
}

fn na(v: f64) -> Option<f64> {
    if v.is_nan() { None } else { Some(v) }
}

/// recordMaxCooks
fn record_max_cooks(d: &Design, cooks: &[Vec<f64>]) -> Vec<Option<f64>> {
    let use_s = d.n_or_more_in_cell(3);
    let (m, p) = (d.m(), d.p());
    cooks
        .iter()
        .map(|r| {
            if m > p && use_s.iter().any(|b| *b) {
                let mut mx: Option<f64> = None;
                for j in 0..m {
                    if use_s[j] {
                        let v = r[j];
                        if v.is_nan() {
                            return None;
                        }
                        mx = Some(match mx {
                            Some(a) if a >= v => a,
                            _ => v,
                        });
                    }
                }
                mx
            } else {
                None
            }
        })
        .collect()
}

/// estimateDispersions (gene-wise, trend, MAP) and nbinomWaldTest on the
/// rows y (none all zero); with `fixed`, the trend and prior come from an
/// earlier fit (refitWithoutOutliers)
struct Fitted {
    trend: Trend,
    prior_var: f64,
    var_log: f64,
}

fn dispersions_and_wald(
    y: &[Vec<f64>],
    sf: &[f64],
    d: &Design,
    fixed: Option<&Fitted>,
) -> Result<(Wald, Option<Fitted>), Failure> {
    let m = d.m();
    let p = d.p();
    let ge = gene_est(y, sf, d)?;
    let norm: Vec<Vec<f64>> = y
        .iter()
        .map(|r| r.iter().zip(sf).map(|(c, s)| c / s).collect())
        .collect();
    let base_mean: Vec<f64> = norm.iter().map(|r| row_mean(r)).collect();
    let own: Option<Fitted> = match fixed {
        Some(_) => None,
        None => {
            let trend = fit_trend(&base_mean, &ge.gene)?;
            let fit: Vec<f64> = base_mean.iter().map(|&q| trend.disp(q)).collect();
            let var_log = var_log_disp(&ge.gene, &fit).ok_or_else(|| {
                Failure::Error("variance of dispersion residuals not estimated".into())
            })?;
            let prior_var = disp_prior_var(&ge.gene, &fit, var_log, m, p);
            Some(Fitted {
                trend,
                prior_var,
                var_log,
            })
        }
    };
    let fitted: &Fitted = match fixed {
        Some(f) => f,
        None => own.as_ref().unwrap(),
    };
    let fit: Vec<f64> = base_mean.iter().map(|&q| fitted.trend.disp(q)).collect();
    let disp = disp_map(
        y,
        &ge.mu,
        &d.x,
        &ge.gene,
        &fit,
        fitted.prior_var,
        fitted.var_log,
        m,
    );
    let glm = fit_nbinom_glms(y, sf, &d.x, &disp, 0.5)?;
    if std::env::var_os("HOMER_RS_DESEQ2_DEBUG").is_some() {
        eprintln!(
            "trend {:?} priorVar {} varLog {}",
            match &fitted.trend {
                Trend::Parametric(c) => format!("{:.17e} {:.17e}", c[0], c[1]),
                _ => "local".into(),
            },
            fitted.prior_var,
            fitted.var_log
        );
        for i in 0..y.len() {
            eprintln!(
                "D\t{:.17e}\t{:.17e}\t{:.17e}\t{:.17e}\t{:.17e}",
                base_mean[i],
                ge.gene[i],
                fit[i],
                disp[i],
                glm.beta[i][p - 1]
            );
        }
    }
    let rmd = robust_mom_disp(&norm, d);
    let cooks: Vec<Vec<f64>> = (0..y.len())
        .map(|i| {
            (0..m)
                .map(|j| {
                    let mu = glm.mu[i][j];
                    let v = mu + rmd[i] * mu * mu;
                    let prs = (y[i][j] - mu) * (y[i][j] - mu) / v;
                    let h = glm.hat[i][j];
                    prs / p as f64 * h / ((1.0 - h) * (1.0 - h))
                })
                .collect()
        })
        .collect();
    let max_cooks = record_max_cooks(d, &cooks);
    let last = p - 1;
    let mut w = Wald {
        lfc: Vec::new(),
        se: Vec::new(),
        stat: Vec::new(),
        pvalue: Vec::new(),
        cooks,
        max_cooks,
    };
    for i in 0..y.len() {
        let b = glm.beta[i][last];
        let s = glm.se[i][last];
        let z = b / s;
        w.lfc.push(na(b));
        w.se.push(na(s));
        w.stat.push(na(z));
        w.pvalue.push(na(2.0 * nmath::pnorm_upper(z.abs())));
    }
    let _ = &glm.conv;
    Ok((w, own))
}

/// results()'s independent filtering (pvalueAdjustment): BH-adjusted
/// p-values after dropping the rows of low mean, at the filter threshold
/// that maximizes the number of rejections (lowess-smoothed)
fn independent_filtering(
    base_mean: &[f64],
    pvalue: &[Option<f64>],
    alpha: f64,
) -> Vec<Option<f64>> {
    let n = base_mean.len();
    let lower = r_mean(
        &base_mean
            .iter()
            .map(|b| if *b == 0.0 { 1.0 } else { 0.0 })
            .collect::<Vec<f64>>(),
    );
    let upper = if lower < 0.95 { 0.95 } else { 1.0 };
    let theta: Vec<f64> = if lower == upper {
        vec![lower; 50]
    } else {
        r_seq(lower, upper, 50)
    };
    let cols: Vec<Vec<Option<f64>>> = theta
        .iter()
        .map(|&t| {
            let cut = quantile7(base_mean, t);
            let use_: Vec<usize> = (0..n).filter(|&i| base_mean[i] >= cut).collect();
            let mut col = vec![None; n];
            if !use_.is_empty() {
                let ps: Vec<Option<f64>> = use_.iter().map(|&i| pvalue[i]).collect();
                for (k, v) in crate::rfmt::p_adjust_bh(&ps).into_iter().enumerate() {
                    col[use_[k]] = v;
                }
            }
            col
        })
        .collect();
    let num_rej: Vec<f64> = cols
        .iter()
        .map(|c| {
            c.iter()
                .filter(|v| matches!(v, Some(x) if *x < alpha))
                .count() as f64
        })
        .collect();
    let fit = lowess(&theta, &num_rej, 1.0 / 5.0);
    let maxrej = num_rej.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let j = if maxrej <= 10.0 {
        0
    } else {
        let residual: Vec<f64> = if num_rej.iter().all(|v| *v == 0.0) {
            vec![0.0]
        } else {
            (0..num_rej.len())
                .filter(|&i| num_rej[i] > 0.0)
                .map(|i| num_rej[i] - fit[i])
                .collect()
        };
        let max_fit = fit.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let rmse = r_mean(&residual.iter().map(|r| r * r).collect::<Vec<f64>>()).sqrt();
        let thresh = max_fit - rmse;
        let first = |t: f64| num_rej.iter().position(|v| *v > t);
        first(thresh)
            .or_else(|| first(0.9 * max_fit))
            .or_else(|| first(0.8 * max_fit))
            .unwrap_or(0)
    };
    cols[j].clone()
}

/// DESeq() then results(): per row (baseMean, log2FoldChange, lfcSE, stat,
/// pvalue, padj)
struct Results {
    base_mean: Vec<f64>,
    lfc: Vec<Option<f64>>,
    se: Vec<Option<f64>>,
    stat: Vec<Option<f64>>,
    pvalue: Vec<Option<f64>>,
    padj: Vec<Option<f64>>,
}

/// checks DESeqDataSetFromMatrix makes of the counts
fn check_counts(counts: &[Vec<f64>], m: usize) -> Result<(), Failure> {
    if m < 2 {
        return Err(Failure::Error("too few samples".into()));
    }
    for r in counts {
        if r.len() != m {
            return Err(Failure::Error("rows of unequal length".into()));
        }
        for v in r {
            if !v.is_finite() || *v < 0.0 {
                return Err(Failure::Error(
                    "some values in assay are negative or not finite".into(),
                ));
            }
            if v.fract() != 0.0 {
                return Err(Failure::Error(
                    "some values in assay are not integers".into(),
                ));
            }
        }
    }
    Ok(())
}

fn design_of(treatment: &[String], batch: Option<&[String]>, m: usize) -> Result<Design, Failure> {
    if treatment.len() != m || batch.is_some_and(|b| b.len() != m) {
        return Err(Failure::Error(
            "the number of samples in the groups does not match the counts".into(),
        ));
    }
    let mut f = Vec::new();
    if let Some(b) = batch {
        f.push(Factor::new("Batch", b));
    }
    f.push(Factor::new("Treatment", treatment));
    Design::new(&f)
}

fn run_deseq(counts: &[Vec<f64>], d: &Design, sf: Option<&[f64]>) -> Result<Results, Failure> {
    let m = d.m();
    let p = d.p();
    check_counts(counts, m)?;
    let sf: Vec<f64> = match sf {
        Some(s) => {
            if s.len() != m || s.iter().any(|v| !v.is_finite() || *v <= 0.0) {
                return Err(Failure::Error("invalid size factors".into()));
            }
            s.to_vec()
        }
        None => size_factors(counts, m)?,
    };
    if counts.iter().all(|r| r.iter().all(|v| *v == r[0])) {
        return Err(Failure::Error(
            "all genes have equal values for all samples. will not be able to perform differential analysis".into(),
        ));
    }
    let n = counts.len();
    let nz: Vec<usize> = (0..n)
        .filter(|&i| ld_sum(counts[i].iter().cloned()) != 0.0)
        .collect();
    let y: Vec<Vec<f64>> = nz.iter().map(|&i| counts[i].clone()).collect();
    let (w, own) = dispersions_and_wald(&y, &sf, d, None)?;
    let fitted = own.unwrap();
    let mut base_mean: Vec<f64> = counts
        .iter()
        .map(|r| row_mean(&r.iter().zip(&sf).map(|(c, s)| c / s).collect::<Vec<f64>>()))
        .collect();
    // per row of the full table
    let mut cooks_full: Vec<Option<Vec<f64>>> = vec![None; n];
    let mut max_cooks: Vec<Option<f64>> = vec![None; n];
    let mut lfc = vec![None; n];
    let mut se = vec![None; n];
    let mut stat = vec![None; n];
    let mut pvalue = vec![None; n];
    for (k, &i) in nz.iter().enumerate() {
        cooks_full[i] = Some(w.cooks[k].clone());
        max_cooks[i] = w.max_cooks[k];
        lfc[i] = w.lfc[k];
        se[i] = w.se[k];
        stat[i] = w.stat[k];
        pvalue[i] = w.pvalue[k];
    }
    let cutoff = nmath::qf(0.99, p as f64, (m - p) as f64);
    // refitWithoutOutliers when some cell has 7 or more replicates
    let replaceable = d.n_or_more_in_cell(7);
    let mut replace: Vec<Option<bool>> = vec![None; n];
    if replaceable.iter().any(|b| *b) && m > p {
        let mut new_counts = counts.to_vec();
        for i in 0..n {
            let Some(c) = &cooks_full[i] else { continue };
            let mut any_t = false;
            let mut any_na = false;
            for v in c {
                if v.is_nan() {
                    any_na = true;
                } else if *v > cutoff {
                    any_t = true;
                }
            }
            replace[i] = if any_t {
                Some(true)
            } else if any_na {
                None
            } else {
                Some(false)
            };
            if any_t {
                let norm: Vec<f64> = counts[i].iter().zip(&sf).map(|(c, s)| c / s).collect();
                let tm = trimmed_mean(&norm, 0.2);
                for j in 0..m {
                    if replaceable[j] && c[j] > cutoff {
                        let v = (tm * sf[j]).trunc();
                        new_counts[i][j] = v;
                    }
                }
            }
        }
        let nrefit = replace.iter().filter(|r| **r == Some(true)).count();
        if nrefit > 0 {
            base_mean = new_counts
                .iter()
                .map(|r| row_mean(&r.iter().zip(&sf).map(|(c, s)| c / s).collect::<Vec<f64>>()))
                .collect();
            let all_zero: Vec<bool> = new_counts
                .iter()
                .map(|r| ld_sum(r.iter().cloned()) == 0.0)
                .collect();
            let new_all_zero: Vec<usize> = (0..n)
                .filter(|&i| replace[i] == Some(true) && all_zero[i])
                .collect();
            if nrefit > new_all_zero.len() {
                let rows: Vec<usize> = (0..n)
                    .filter(|&i| replace[i] == Some(true) && !all_zero[i])
                    .collect();
                let ysub: Vec<Vec<f64>> = rows.iter().map(|&i| new_counts[i].clone()).collect();
                let (w2, _) = dispersions_and_wald(&ysub, &sf, d, Some(&fitted))?;
                for (k, &i) in rows.iter().enumerate() {
                    lfc[i] = w2.lfc[k];
                    se[i] = w2.se[k];
                    stat[i] = w2.stat[k];
                    pvalue[i] = w2.pvalue[k];
                }
                for &i in &new_all_zero {
                    lfc[i] = None;
                    se[i] = None;
                    stat[i] = None;
                    pvalue[i] = None;
                }
                if replaceable.iter().all(|b| *b) {
                    max_cooks = vec![None; n];
                } else {
                    let z: Vec<Vec<f64>> = (0..n)
                        .map(|i| match &cooks_full[i] {
                            Some(c) => (0..m)
                                .map(|j| if replaceable[j] { 0.0 } else { c[j] })
                                .collect(),
                            None => vec![f64::NAN; m],
                        })
                        .collect();
                    max_cooks = record_max_cooks(d, &z);
                }
            }
        }
    }
    // results(): the Cook's distance cutoff
    for i in 0..n {
        let Some(mc) = max_cooks[i] else { continue };
        if mc > cutoff {
            let mut filter = true;
            if d.two_level_single {
                let c = cooks_full[i].as_ref().unwrap();
                let mut jm = 0;
                for j in 1..m {
                    if c[j] > c[jm] || c[jm].is_nan() {
                        jm = j;
                    }
                }
                let out = counts[i][jm];
                if counts[i].iter().filter(|v| **v > out).count() >= 3 {
                    filter = false;
                }
            }
            if filter {
                pvalue[i] = None;
            }
        }
    }
    if replace.iter().any(|r| *r == Some(true)) {
        for i in 0..n {
            if replace[i] == Some(true) && base_mean[i] == 0.0 {
                lfc[i] = Some(0.0);
                se[i] = Some(0.0);
                stat[i] = Some(0.0);
                pvalue[i] = Some(1.0);
            }
        }
    }
    let padj = independent_filtering(&base_mean, &pvalue, 0.1);
    Ok(Results {
        base_mean,
        lfc,
        se,
        stat,
        pvalue,
        padj,
    })
}

fn opt_fmt(v: Option<f64>) -> String {
    match v {
        Some(x) if !x.is_nan() => crate::rfmt::r_num(x),
        _ => "NA".into(),
    }
}

/// `dds <- DESeq(dds); results(dds, tidy=TRUE)` (or, with size factors,
/// estimateDispersions and nbinomWaldTest): rows of (row, baseMean,
/// log2FoldChange, lfcSE, stat, pvalue, padj) as R writes them, "NA" for NA.
/// The contrast is the last coefficient: the last Treatment level against
/// the first.
pub fn deseq_results(
    ids: &[String],
    counts: &[Vec<f64>],
    treatment: &[String],
    batch: Option<&[String]>,
    size_factors: Option<&[f64]>,
) -> Result<Vec<Vec<String>>, Failure> {
    let m = treatment.len();
    let d = design_of(treatment, batch, m)?;
    if counts.first().is_some_and(|r| r.len() != m) {
        return Err(Failure::Error(
            "the number of samples in the groups does not match the counts".into(),
        ));
    }
    let r = run_deseq(counts, &d, size_factors)?;
    Ok((0..counts.len())
        .map(|i| {
            vec![
                ids[i].clone(),
                crate::rfmt::r_num(r.base_mean[i]),
                opt_fmt(r.lfc[i]),
                opt_fmt(r.se[i]),
                opt_fmt(r.stat[i]),
                opt_fmt(r.pvalue[i]),
                opt_fmt(r.padj[i]),
            ]
        })
        .collect())
}

/// vst() or rlog() with the experimental design (blind=FALSE: dispersions
/// estimated with ~Treatment or ~Batch+Treatment) or without (blind=TRUE),
/// with given size factors or DESeq2's own; the values of each row as R
/// writes them
pub fn transform_design(
    _ids: &[String],
    counts: &[Vec<f64>],
    method: Method,
    treatment: &[String],
    batch: Option<&[String]>,
    blind: bool,
    size_factors: Option<&[f64]>,
) -> Result<Vec<Vec<String>>, Failure> {
    let m = treatment.len();
    let d = design_of(treatment, batch, m)?;
    check_counts(counts, m)?;
    let t = transform_sf(
        counts,
        method,
        size_factors,
        if blind { None } else { Some(&d) },
    )?;
    Ok(t.iter()
        .map(|r| r.iter().map(|v| crate::rfmt::r_num(*v)).collect())
        .collect())
}

/// a table as read.delim reads it: the header and the rows of fields
fn read_table(path: &str) -> Result<(Vec<String>, Vec<Vec<String>>), String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {}", path, e))?;
    let mut lines = text.lines().map(|l| l.trim_end_matches('\r'));
    let header: Vec<String> = lines
        .next()
        .unwrap_or("")
        .split('\t')
        .map(String::from)
        .collect();
    let rows = lines
        .filter(|l| !l.is_empty())
        .map(|l| l.split('\t').map(String::from).collect())
        .collect();
    Ok((header, rows))
}

/// a string as write.table quotes it
fn r_quote(s: &str) -> String {
    format!("\"{}\"", s.replace('"', "\\\""))
}

/// names as read.delim's check.names makes them (make.names, then unique)
fn check_names(v: &[String]) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for s in v {
        let base = make_name(s);
        let mut name = base.clone();
        let mut k = 0;
        while out.contains(&name) {
            k += 1;
            name = format!("{}.{}", base, k);
        }
        out.push(name);
    }
    out
}

/// The R script getDiffExpression.pl writes, run with R: the text R writes
#[allow(clippy::too_many_arguments)]
pub fn deseq2_with_r(
    r: &str,
    counts_file: &str,
    groups_file: &str,
    norm_file: Option<&str>,
    batch: bool,
    step: &str,
    blind: bool,
) -> Option<String> {
    let dir = std::env::temp_dir().join(format!("homer-rs-deseq2t-{}", std::process::id()));
    std::fs::create_dir_all(&dir).ok()?;
    let p = |f: &str| dir.join(f).to_string_lossy().to_string();
    let abs = |f: &str| {
        std::fs::canonicalize(f)
            .map(|p| p.to_string_lossy().to_string())
            .unwrap_or_else(|_| f.to_string())
    };
    let mut s = String::from("library(DESeq2)\n");
    s.push_str(&format!(
        "countData <- read.delim(\"{}\")\ncolData <- read.delim(\"{}\")\n\n",
        abs(counts_file),
        abs(groups_file)
    ));
    if batch {
        s.push_str("dds <- DESeqDataSetFromMatrix(countData, colData, design= ~Batch+Treatment, tidy=TRUE)\n");
    } else {
        s.push_str(
            "dds <- DESeqDataSetFromMatrix(countData, colData,design=~Treatment,tidy=TRUE)\n",
        );
    }
    if let Some(nf) = norm_file {
        s.push_str(&format!(
            "libData <- read.delim(\"{}\")\n\nnormFactors <- libData[,2]\nlibSizes <- libData[,3]\ncolData(dds)$sizeFactor <- normFactors\n",
            abs(nf)
        ));
    }
    if step == "test" {
        if norm_file.is_some() {
            s.push_str("dds <- estimateDispersions(dds)\ndds <- nbinomWaldTest(dds)\n");
        } else {
            s.push_str("dds <- DESeq(dds)\n");
        }
        s.push_str(&format!(
            "res <- results(dds,tidy=TRUE)\nwrite.table(res,file=\"{}\",sep=\"\\t\",row.names=FALSE)\n",
            p("out.txt")
        ));
    } else {
        s.push_str(&format!(
            "norm <- {}(dds,blind={})\nnorm_matrix <- assay(norm)\nnorm_df <- data.frame(Gene=rownames(norm_matrix), norm_matrix)\nwrite.table(norm_df, \"{}\", row.names = FALSE,sep=\"\\t\")\n",
            step,
            if blind { "TRUE" } else { "FALSE" },
            p("out.txt")
        ));
    }
    std::fs::write(p("script.R"), s).ok()?;
    let ok = std::process::Command::new(r)
        .args(["--no-save", "-f", &p("script.R")])
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()
        .ok()?
        .success();
    let text = std::fs::read_to_string(p("out.txt")).ok();
    let _ = std::fs::remove_dir_all(&dir);
    if !ok {
        return None;
    }
    text
}

/// `homer-rs deseq2 test <counts.txt> <groups.txt> [-norm normfile]` and
/// `homer-rs deseq2 <vst|rlog> <counts.txt> [<groups.txt> [-blind] [-norm normfile]]`:
/// the files getDiffExpression.pl writes for R, and the table R's
/// write.table would write (`-R <R>`: run R and DESeq2 instead). The form
/// without a groups file prints the blind transformation without header.
pub fn deseq2_cmd(args: &[String]) {
    let usage = || -> ! {
        eprintln!(
            "usage: homer-rs deseq2 test <counts.txt> <groups.txt> [-norm normfile] [-R <R>]\n       homer-rs deseq2 <vst|rlog> <counts.txt> [<groups.txt> [-blind] [-norm normfile]] [-R <R>]"
        );
        std::process::exit(1)
    };
    if args.len() < 2 {
        usage();
    }
    let step = args[0].as_str();
    if step == "_fn" {
        // checking the R math ports: deseq2 _fn <name> <x>...
        for v in &args[2..] {
            let x: f64 = v.parse().unwrap_or(f64::NAN);
            let y = match args[1].as_str() {
                "lgamma" => nmath::lgammafn(x),
                "digamma" => r_digamma(x),
                "trigamma" => r_trigamma(x),
                "qnorm" => nmath::qnorm(x),
                "pnorm_upper" => nmath::pnorm_upper(x),
                "qf" => nmath::qf(x, 2.0, 12.0),
                _ => f64::NAN,
            };
            println!("{:.17e}", y);
        }
        return;
    }
    if step == "_beta" {
        // checking fitBeta against DESeq2's C++: deseq2 _beta <file> (line 1:
        // m p; m lines of the design; rows of alpha nf[m] y[m] beta0[p])
        let text = std::fs::read_to_string(&args[1]).unwrap_or_default();
        let mut lines = text.lines();
        let h: Vec<usize> = lines
            .next()
            .unwrap_or("")
            .split_whitespace()
            .map(|v| v.parse().unwrap_or(0))
            .collect();
        let (m, p) = (h[0], h[1]);
        let x: Vec<Vec<f64>> = (0..m)
            .map(|_| {
                lines
                    .next()
                    .unwrap_or("")
                    .split_whitespace()
                    .map(|v| v.parse().unwrap_or(0.0))
                    .collect()
            })
            .collect();
        let ln2 = 2f64.ln();
        let lambda: Vec<f64> = vec![1e-6 / (ln2 * ln2); p];
        for l in lines {
            let v: Vec<f64> = l
                .split_whitespace()
                .map(|v| v.parse().unwrap_or(f64::NAN))
                .collect();
            let r = fit_beta_row(
                &v[1 + m..1 + 2 * m],
                &v[1..1 + m],
                &x,
                v[0],
                &v[1 + 2 * m..1 + 2 * m + p],
                &lambda,
                1e-8,
                100,
                0.5,
            );
            let f: Vec<String> = r
                .beta
                .iter()
                .chain(&r.var)
                .chain(&r.hat)
                .map(|v| format!("{:.17e}", v))
                .collect();
            println!("{}\t{}", f.join("\t"), r.iter);
        }
        return;
    }
    if step == "_lp" {
        // checking the log posterior against DESeq2's C++: deseq2 _lp <file>
        // (line 1: m p usePrior; m lines of the design; then rows of
        // log_alpha prior_mean prior_var y[m] mu[m])
        let text = std::fs::read_to_string(&args[1]).unwrap_or_default();
        let mut lines = text.lines();
        let h: Vec<usize> = lines
            .next()
            .unwrap_or("")
            .split_whitespace()
            .map(|v| v.parse().unwrap_or(0))
            .collect();
        let (m, p, prior) = (h[0], h[1], h[2] == 1);
        let x: Vec<Vec<f64>> = (0..m)
            .map(|_| {
                lines
                    .next()
                    .unwrap_or("")
                    .split_whitespace()
                    .map(|v| v.parse().unwrap_or(0.0))
                    .collect()
            })
            .collect();
        let _ = p;
        for l in lines {
            let v: Vec<f64> = l
                .split_whitespace()
                .map(|v| v.parse().unwrap_or(f64::NAN))
                .collect();
            let lp = LogPost {
                y: &v[3..3 + m],
                mu: &v[3 + m..3 + 2 * m],
                x: &x,
                prior: if prior { Some((v[1], v[2])) } else { None },
            };
            println!("{:.17e}\t{:.17e}", lp.lp(v[0]), lp.dlp(v[0]));
        }
        return;
    }
    if !matches!(step, "test" | "vst" | "rlog") {
        usage();
    }
    let mut pos: Vec<&String> = Vec::new();
    let mut r_path: Option<&String> = None;
    let mut norm_file: Option<&String> = None;
    let mut blind = false;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "-R" => {
                r_path = args.get(i + 1);
                i += 1;
            }
            "-norm" => {
                norm_file = args.get(i + 1);
                i += 1;
            }
            "-blind" => blind = true,
            _ => pos.push(&args[i]),
        }
        i += 1;
    }
    let die = |e: String| -> ! {
        eprintln!("{}", e);
        std::process::exit(1)
    };
    let (header, rows) = read_table(pos[0]).unwrap_or_else(|e| die(e));
    let ids: Vec<String> = rows.iter().map(|r| r[0].clone()).collect();
    let counts: Vec<Vec<f64>> = rows
        .iter()
        .map(|r| {
            r[1..]
                .iter()
                .map(|v| v.trim().parse::<f64>().unwrap_or(f64::NAN))
                .collect()
        })
        .collect();
    if pos.len() < 2 {
        if step == "test" {
            usage();
        }
        let method = if step == "rlog" {
            Method::Rlog
        } else {
            Method::Vst
        };
        let out: Option<Vec<Vec<String>>> = match r_path {
            Some(r) => transform_with_r(r, &ids, &counts, method),
            None => transform_or_r(&ids, &counts, method),
        };
        let Some(out) = out else {
            eprintln!("DESeq2 failed");
            std::process::exit(2)
        };
        for (id, r) in ids.iter().zip(out) {
            println!("{}\t{}", id, r.join("\t"));
        }
        return;
    }
    let (gh, grows) = read_table(pos[1]).unwrap_or_else(|e| die(e));
    let col = |name: &str| -> Option<Vec<String>> {
        let k = gh.iter().position(|h| h == name)?;
        Some(
            grows
                .iter()
                .map(|r| r.get(k).cloned().unwrap_or_default())
                .collect(),
        )
    };
    let treatment = col("Treatment").unwrap_or_else(|| die("no Treatment column".into()));
    let batch = col("Batch");
    let sf: Option<Vec<f64>> = norm_file.map(|f| {
        let (_, nrows) = read_table(f).unwrap_or_else(|e| die(e));
        nrows
            .iter()
            .map(|r| {
                r.get(1)
                    .and_then(|v| v.trim().parse::<f64>().ok())
                    .unwrap_or(f64::NAN)
            })
            .collect()
    });
    if let Some(r) = r_path {
        match deseq2_with_r(
            r,
            pos[0],
            pos[1],
            norm_file.map(|s| s.as_str()),
            batch.is_some(),
            step,
            blind,
        ) {
            Some(t) => print!("{}", t),
            None => {
                eprintln!("DESeq2 failed");
                std::process::exit(2)
            }
        }
        return;
    }
    let res = if step == "test" {
        deseq_results(&ids, &counts, &treatment, batch.as_deref(), sf.as_deref())
    } else {
        let method = if step == "rlog" {
            Method::Rlog
        } else {
            Method::Vst
        };
        transform_design(
            &ids,
            &counts,
            method,
            &treatment,
            batch.as_deref(),
            blind,
            sf.as_deref(),
        )
        .map(|t| {
            ids.iter()
                .zip(t)
                .map(|(id, mut r)| {
                    r.insert(0, id.clone());
                    r
                })
                .collect()
        })
    };
    match res {
        Ok(rows) => {
            let mut out = String::new();
            let head: Vec<String> = if step == "test" {
                [
                    "row",
                    "baseMean",
                    "log2FoldChange",
                    "lfcSE",
                    "stat",
                    "pvalue",
                    "padj",
                ]
                .iter()
                .map(|s| r_quote(s))
                .collect()
            } else {
                let mut h = vec!["Gene".to_string()];
                h.extend(check_names(&header[1..]));
                h.iter().map(|s| r_quote(s)).collect()
            };
            out.push_str(&head.join("\t"));
            out.push('\n');
            for r in rows {
                out.push_str(&r_quote(&r[0]));
                for v in &r[1..] {
                    out.push('\t');
                    out.push_str(v);
                }
                out.push('\n');
            }
            print!("{}", out);
        }
        Err(Failure::Error(e)) => {
            eprintln!("DESeq2 error: {}", e);
            std::process::exit(2)
        }
        Err(Failure::Unported(e)) => {
            eprintln!("not ported: {}", e);
            std::process::exit(3)
        }
    }
}

// ---------------------------------------------------------------------
// optim(par, fn, method = "L-BFGS-B", lower, upper) as fitNbinomGLMsOptim
// calls it: R's lbfgsb.c (L-BFGS-B 2.3 as translated for R), m = 5,
// factr = 1e7, pgtol = 0, maxit = 100, and optim's finite-difference
// gradient (ndeps = 1e-3, kept inside the bounds). Arrays keep the C code's
// 1-based (Fortran) indexing: element (i, j) of a matrix with leading
// dimension d is at i + j * d.
// ---------------------------------------------------------------------

fn lb_ddot(n: usize, a: &[f64], ao: usize, b: &[f64], bo: usize) -> f64 {
    let mut s = 0.0;
    for i in 0..n {
        s += a[ao + i] * b[bo + i];
    }
    s
}

/// LINPACK dpofa (with R's tolerance) on the submatrix whose (1,1) is a[ao]
fn lb_dpofa(a: &mut [f64], ao: usize, lda: usize, n: usize) -> i32 {
    let at = |i: usize, j: usize| ao + (i - 1) + (j - 1) * lda;
    let eps = 1e-14;
    for j in 1..=n {
        let mut s = 0.0;
        for k in 1..j {
            let mut d = 0.0;
            for i in 1..k {
                d += a[at(i, k)] * a[at(i, j)];
            }
            let mut t = a[at(k, j)] - d;
            t /= a[at(k, k)];
            a[at(k, j)] = t;
            s += t * t;
        }
        let s = a[at(j, j)] - s;
        if s <= eps * a[at(j, j)].abs() {
            return j as i32;
        }
        a[at(j, j)] = s.sqrt();
    }
    0
}

/// LINPACK dtrsl, jobs 01 (T x = b, T upper) and 11 (T' x = b, T upper),
/// on b[bo..bo+n]
fn lb_dtrsl(t: &[f64], to: usize, ldt: usize, n: usize, b: &mut [f64], bo: usize, job: u32) -> i32 {
    let tt = |i: usize, j: usize| t[to + (i - 1) + (j - 1) * ldt];
    for info in 1..=n {
        if tt(info, info) == 0.0 {
            return info as i32;
        }
    }
    let bb = |i: usize| bo + i - 1;
    if job == 1 {
        b[bb(n)] /= tt(n, n);
        for jj in 2..=n {
            let j = n - jj + 1;
            let temp = -b[bb(j + 1)];
            for i in 1..=j {
                b[bb(i)] += temp * tt(i, j + 1);
            }
            b[bb(j)] /= tt(j, j);
        }
    } else {
        b[bb(1)] /= tt(1, 1);
        for j in 2..=n {
            let mut d = 0.0;
            for i in 1..j {
                d += tt(i, j) * b[bb(i)];
            }
            b[bb(j)] -= d;
            b[bb(j)] /= tt(j, j);
        }
    }
    0
}

struct Lbfgsb {
    n: usize,
    m: usize,
    l: Vec<f64>,
    u: Vec<f64>,
    nbd: Vec<i32>,
    ws: Vec<f64>,
    wy: Vec<f64>,
    sy: Vec<f64>,
    ss: Vec<f64>,
    wt: Vec<f64>,
    wn: Vec<f64>,
    snd: Vec<f64>,
    z: Vec<f64>,
    r: Vec<f64>,
    d: Vec<f64>,
    t: Vec<f64>,
    wa: Vec<f64>,
    indx: Vec<usize>,
    iwhere: Vec<i32>,
    indx2: Vec<usize>,
    // line search (dcsrch) state
    ls_stage: i32,
    ls_brackt: bool,
    ls_ginit: f64,
    ls_gtest: f64,
    ls_gx: f64,
    ls_gy: f64,
    ls_finit: f64,
    ls_fx: f64,
    ls_fy: f64,
    ls_stx: f64,
    ls_sty: f64,
    ls_stmin: f64,
    ls_stmax: f64,
    ls_width: f64,
    ls_width1: f64,
}

impl Lbfgsb {
    /// bmv: product of the 2m x 2m middle matrix with v = wa[vo+1..],
    /// into p = wa[po+1..]
    fn bmv(&mut self, col: usize, vo: usize, po: usize) -> i32 {
        let m = self.m;
        if col == 0 {
            return 0;
        }
        let sy = |i: usize, j: usize, s: &Self| s.sy[i + j * m];
        self.wa[po + col + 1] = self.wa[vo + col + 1];
        for i in 2..=col {
            let i2 = col + i;
            let mut sum = 0.0;
            for k in 1..i {
                sum += sy(i, k, self) * self.wa[vo + k] / sy(k, k, self);
            }
            self.wa[po + i2] = self.wa[vo + i2] + sum;
        }
        let info = lb_dtrsl(&self.wt, 1 + m, m, col, &mut self.wa, po + col + 1, 11);
        if info != 0 {
            return info;
        }
        for i in 1..=col {
            self.wa[po + i] = self.wa[vo + i] / sy(i, i, self).sqrt();
        }
        let info = lb_dtrsl(&self.wt, 1 + m, m, col, &mut self.wa, po + col + 1, 1);
        if info != 0 {
            return info;
        }
        for i in 1..=col {
            self.wa[po + i] = -self.wa[po + i] / sy(i, i, self).sqrt();
        }
        for i in 1..=col {
            let mut sum = 0.0;
            for k in i + 1..=col {
                sum += sy(k, i, self) * self.wa[po + col + k] / sy(i, i, self);
            }
            self.wa[po + i] += sum;
        }
        0
    }

    #[allow(clippy::too_many_arguments)]
    fn cauchy(
        &mut self,
        x: &[f64],
        g: &[f64],
        theta: f64,
        col: usize,
        head: usize,
        nint: &mut usize,
        sbgnrm: f64,
        epsmch: f64,
    ) -> i32 {
        let (n, m) = (self.n, self.m);
        // xcp is z; p = wa[0..], c = wa[2m..], wbp = wa[4m..], v = wa[6m..]
        let (po, co, wbo, vo) = (0, 2 * m, 4 * m, 6 * m);
        if sbgnrm <= 0.0 {
            self.z[1..=n].copy_from_slice(&x[1..=n]);
            return 0;
        }
        let mut bnded = true;
        let mut nfree = n + 1;
        let mut nbreak = 0usize;
        let mut ibkmin = 0usize;
        let mut bkmin = 0.0;
        let col2 = col * 2;
        let mut f1 = 0.0;
        let (mut tl, mut tu) = (0.0, 0.0);
        for i in 1..=col2 {
            self.wa[po + i] = 0.0;
        }
        for i in 1..=n {
            let neggi = -g[i];
            if self.iwhere[i] != 3 && self.iwhere[i] != -1 {
                if self.nbd[i] <= 2 {
                    tl = x[i] - self.l[i];
                }
                if self.nbd[i] >= 2 {
                    tu = self.u[i] - x[i];
                }
                let xlower = self.nbd[i] <= 2 && tl <= 0.0;
                let xupper = self.nbd[i] >= 2 && tu <= 0.0;
                self.iwhere[i] = 0;
                if xlower {
                    if neggi <= 0.0 {
                        self.iwhere[i] = 1;
                    }
                } else if xupper {
                    if neggi >= 0.0 {
                        self.iwhere[i] = 2;
                    }
                } else if neggi.abs() <= 0.0 {
                    self.iwhere[i] = -3;
                }
            }
            let mut pointr = head;
            if self.iwhere[i] != 0 && self.iwhere[i] != -1 {
                self.d[i] = 0.0;
            } else {
                self.d[i] = neggi;
                f1 -= neggi * neggi;
                for j in 1..=col {
                    self.wa[po + j] += self.wy[i + pointr * n] * neggi;
                    self.wa[po + col + j] += self.ws[i + pointr * n] * neggi;
                    pointr = pointr % m + 1;
                }
                if self.nbd[i] <= 2 && self.nbd[i] != 0 && neggi < 0.0 {
                    nbreak += 1;
                    self.indx2[nbreak] = i;
                    self.t[nbreak] = tl / (-neggi);
                    if nbreak == 1 || self.t[nbreak] < bkmin {
                        bkmin = self.t[nbreak];
                        ibkmin = nbreak;
                    }
                } else if self.nbd[i] >= 2 && neggi > 0.0 {
                    nbreak += 1;
                    self.indx2[nbreak] = i;
                    self.t[nbreak] = tu / neggi;
                    if nbreak == 1 || self.t[nbreak] < bkmin {
                        bkmin = self.t[nbreak];
                        ibkmin = nbreak;
                    }
                } else {
                    nfree -= 1;
                    self.indx2[nfree] = i;
                    if neggi.abs() > 0.0 {
                        bnded = false;
                    }
                }
            }
        }
        if theta != 1.0 {
            for j in 1..=col {
                self.wa[po + col + j] *= theta;
            }
        }
        self.z[1..=n].copy_from_slice(&x[1..=n]);
        if nbreak == 0 && nfree == n + 1 {
            return 0;
        }
        for j in 1..=col2 {
            self.wa[co + j] = 0.0;
        }
        let mut f2 = -theta * f1;
        let f2_org = f2;
        if col > 0 {
            let info = self.bmv(col, po, vo);
            if info != 0 {
                return info;
            }
            f2 -= lb_ddot(col2, &self.wa, vo + 1, &self.wa, po + 1);
        }
        let mut dtm = -f1 / f2;
        let mut tsum = 0.0;
        *nint = 1;
        let mut goto999 = false;
        if nbreak > 0 {
            let mut nleft = nbreak;
            let mut iter = 1;
            let mut tj = 0.0;
            loop {
                let tj0 = tj;
                let ibp;
                if iter == 1 {
                    tj = bkmin;
                    ibp = self.indx2[ibkmin];
                } else {
                    if iter == 2 && ibkmin != nbreak {
                        self.t[ibkmin] = self.t[nbreak];
                        self.indx2[ibkmin] = self.indx2[nbreak];
                    }
                    lb_hpsolb(nleft, &mut self.t, &mut self.indx2, iter - 2);
                    tj = self.t[nleft];
                    ibp = self.indx2[nleft];
                }
                let dt = tj - tj0;
                if dtm < dt {
                    break;
                }
                tsum += dt;
                nleft -= 1;
                iter += 1;
                let dibp = self.d[ibp];
                self.d[ibp] = 0.0;
                let zibp;
                if dibp > 0.0 {
                    zibp = self.u[ibp] - x[ibp];
                    self.z[ibp] = self.u[ibp];
                    self.iwhere[ibp] = 2;
                } else {
                    zibp = self.l[ibp] - x[ibp];
                    self.z[ibp] = self.l[ibp];
                    self.iwhere[ibp] = 1;
                }
                if nleft == 0 && nbreak == n {
                    dtm = dt;
                    goto999 = true;
                    break;
                }
                *nint += 1;
                let dibp2 = dibp * dibp;
                f1 += dt * f2 + dibp2 - theta * dibp * zibp;
                f2 -= theta * dibp2;
                if col > 0 {
                    for j in 1..=col2 {
                        self.wa[co + j] += dt * self.wa[po + j];
                    }
                    let mut pointr = head;
                    for j in 1..=col {
                        self.wa[wbo + j] = self.wy[ibp + pointr * n];
                        self.wa[wbo + col + j] = theta * self.ws[ibp + pointr * n];
                        pointr = pointr % m + 1;
                    }
                    let info = self.bmv(col, wbo, vo);
                    if info != 0 {
                        return info;
                    }
                    let wmc = lb_ddot(col2, &self.wa, co + 1, &self.wa, vo + 1);
                    let wmp = lb_ddot(col2, &self.wa, po + 1, &self.wa, vo + 1);
                    let wmw = lb_ddot(col2, &self.wa, wbo + 1, &self.wa, vo + 1);
                    for j in 1..=col2 {
                        self.wa[po + j] += -dibp * self.wa[wbo + j];
                    }
                    f1 += dibp * wmc;
                    f2 += 2.0 * dibp * wmp - dibp2 * wmw;
                }
                let d1 = epsmch * f2_org;
                if f2 < d1 {
                    f2 = d1;
                }
                if nleft > 0 {
                    dtm = -f1 / f2;
                    continue;
                } else if bnded {
                    f1 = 0.0;
                    f2 = 0.0;
                    dtm = 0.0;
                } else {
                    dtm = -f1 / f2;
                }
                let _ = (f1, f2);
                break;
            }
        }
        if !goto999 {
            if dtm <= 0.0 {
                dtm = 0.0;
            }
            tsum += dtm;
            for i in 1..=n {
                self.z[i] += tsum * self.d[i];
            }
        }
        if col > 0 {
            for j in 1..=col2 {
                self.wa[co + j] += dtm * self.wa[po + j];
            }
        }
        0
    }

    #[allow(clippy::too_many_arguments)]
    fn freev(
        &mut self,
        nfree: &mut usize,
        nenter: &mut usize,
        ileave: &mut usize,
        updatd: bool,
        cnstnd: bool,
        iter: usize,
    ) -> bool {
        let n = self.n;
        *nenter = 0;
        *ileave = n + 1;
        if iter > 0 && cnstnd {
            for i in 1..=*nfree {
                let k = self.indx[i];
                if self.iwhere[k] > 0 {
                    *ileave -= 1;
                    self.indx2[*ileave] = k;
                }
            }
            for i in *nfree + 1..=n {
                let k = self.indx[i];
                if self.iwhere[k] <= 0 {
                    *nenter += 1;
                    self.indx2[*nenter] = k;
                }
            }
        }
        let wrk = *ileave < n + 1 || *nenter > 0 || updatd;
        *nfree = 0;
        let mut iact = n + 1;
        for i in 1..=n {
            if self.iwhere[i] <= 0 {
                *nfree += 1;
                self.indx[*nfree] = i;
            } else {
                iact -= 1;
                self.indx[iact] = i;
            }
        }
        wrk
    }

    #[allow(clippy::too_many_arguments)]
    fn formk(
        &mut self,
        nsub: usize,
        nenter: usize,
        ileave: usize,
        iupdat: usize,
        updatd: bool,
        theta: f64,
        col: usize,
        head: usize,
    ) -> i32 {
        let (n, m) = (self.n, self.m);
        let d2 = 2 * m;
        let wy = |i: usize, j: usize, s: &Self| s.wy[i + j * n];
        let ws = |i: usize, j: usize, s: &Self| s.ws[i + j * n];
        let w1 = |i: usize, j: usize| i + j * d2;
        let upcl;
        if updatd {
            if iupdat > m {
                for jy in 1..m {
                    let js = m + jy;
                    let i2 = m - jy;
                    for k in 0..i2 {
                        self.snd[w1(jy, jy) + k] = self.snd[w1(jy + 1, jy + 1) + k];
                        self.snd[w1(js, js) + k] = self.snd[w1(js + 1, js + 1) + k];
                    }
                    for k in 0..m - 1 {
                        self.snd[w1(m + 1, jy) + k] = self.snd[w1(m + 2, jy + 1) + k];
                    }
                }
            }
            let (pbegin, pend, dbegin, dend) = (1, nsub, nsub + 1, n);
            let iy = col;
            let is = m + col;
            let mut ipntr = head + col - 1;
            if ipntr > m {
                ipntr -= m;
            }
            let mut jpntr = head;
            for jy in 1..=col {
                let js = m + jy;
                let (mut t1, mut t2, mut t3) = (0.0, 0.0, 0.0);
                for k in pbegin..=pend {
                    let k1 = self.indx[k];
                    t1 += wy(k1, ipntr, self) * wy(k1, jpntr, self);
                }
                for k in dbegin..=dend {
                    let k1 = self.indx[k];
                    t2 += ws(k1, ipntr, self) * ws(k1, jpntr, self);
                    t3 += ws(k1, ipntr, self) * wy(k1, jpntr, self);
                }
                self.snd[w1(iy, jy)] = t1;
                self.snd[w1(is, js)] = t2;
                self.snd[w1(is, jy)] = t3;
                jpntr = jpntr % m + 1;
            }
            let jy = col;
            let mut jpntr = head + col - 1;
            if jpntr > m {
                jpntr -= m;
            }
            let mut ipntr = head;
            for i in 1..=col {
                let is = m + i;
                let mut t3 = 0.0;
                for k in pbegin..=pend {
                    let k1 = self.indx[k];
                    t3 += ws(k1, ipntr, self) * wy(k1, jpntr, self);
                }
                ipntr = ipntr % m + 1;
                self.snd[w1(is, jy)] = t3;
            }
            upcl = col - 1;
        } else {
            upcl = col;
        }
        let mut ipntr = head;
        for iy in 1..=upcl {
            let is = m + iy;
            let mut jpntr = head;
            for jy in 1..=iy {
                let js = m + jy;
                let (mut t1, mut t2, mut t3, mut t4) = (0.0, 0.0, 0.0, 0.0);
                for k in 1..=nenter {
                    let k1 = self.indx2[k];
                    t1 += wy(k1, ipntr, self) * wy(k1, jpntr, self);
                    t2 += ws(k1, ipntr, self) * ws(k1, jpntr, self);
                }
                for k in ileave..=n {
                    let k1 = self.indx2[k];
                    t3 += wy(k1, ipntr, self) * wy(k1, jpntr, self);
                    t4 += ws(k1, ipntr, self) * ws(k1, jpntr, self);
                }
                self.snd[w1(iy, jy)] = self.snd[w1(iy, jy)] + t1 - t3;
                self.snd[w1(is, js)] = self.snd[w1(is, js)] - t2 + t4;
                jpntr = jpntr % m + 1;
            }
            ipntr = ipntr % m + 1;
        }
        let mut ipntr = head;
        for is in m + 1..=m + upcl {
            let mut jpntr = head;
            for jy in 1..=upcl {
                let (mut t1, mut t3) = (0.0, 0.0);
                for k in 1..=nenter {
                    let k1 = self.indx2[k];
                    t1 += ws(k1, ipntr, self) * wy(k1, jpntr, self);
                }
                for k in ileave..=n {
                    let k1 = self.indx2[k];
                    t3 += ws(k1, ipntr, self) * wy(k1, jpntr, self);
                }
                if is <= jy + m {
                    self.snd[w1(is, jy)] += t1 - t3;
                } else {
                    self.snd[w1(is, jy)] += -t1 + t3;
                }
                jpntr = jpntr % m + 1;
            }
            ipntr = ipntr % m + 1;
        }
        let wn = |i: usize, j: usize| i + j * d2;
        for iy in 1..=col {
            let is = col + iy;
            let is1 = m + iy;
            for jy in 1..=iy {
                let js = col + jy;
                let js1 = m + jy;
                self.wn[wn(jy, iy)] = self.snd[w1(iy, jy)] / theta;
                self.wn[wn(js, is)] = self.snd[w1(is1, js1)] * theta;
            }
            for jy in 1..iy {
                self.wn[wn(jy, is)] = -self.snd[w1(is1, jy)];
            }
            for jy in iy..=col {
                self.wn[wn(jy, is)] = self.snd[w1(is1, jy)];
            }
            self.wn[wn(iy, iy)] += self.sy[iy + iy * m];
        }
        if lb_dpofa(&mut self.wn, 1 + d2, d2, col) != 0 {
            return -1;
        }
        let col2 = 2 * col;
        for js in col + 1..=col2 {
            let mut b: Vec<f64> = (1..=col).map(|i| self.wn[wn(i, js)]).collect();
            let info = lb_dtrsl(&self.wn, 1 + d2, d2, col, &mut b, 0, 11);
            let _ = info;
            for i in 1..=col {
                self.wn[wn(i, js)] = b[i - 1];
            }
        }
        for is in col + 1..=col2 {
            for js in is..=col2 {
                let d = lb_ddot(col, &self.wn, wn(1, is), &self.wn, wn(1, js));
                self.wn[wn(is, js)] += d;
            }
        }
        if lb_dpofa(&mut self.wn, wn(col + 1, col + 1), d2, col) != 0 {
            return -2;
        }
        0
    }

    fn formt(&mut self, col: usize, theta: f64) -> i32 {
        let m = self.m;
        let ix = |i: usize, j: usize| i + j * m;
        for j in 1..=col {
            self.wt[ix(1, j)] = theta * self.ss[ix(1, j)];
        }
        for i in 2..=col {
            for j in i..=col {
                let k1 = i.min(j) - 1;
                let mut ddum = 0.0;
                for k in 1..=k1 {
                    ddum += self.sy[ix(i, k)] * self.sy[ix(j, k)] / self.sy[ix(k, k)];
                }
                self.wt[ix(i, j)] = ddum + theta * self.ss[ix(i, j)];
            }
        }
        if lb_dpofa(&mut self.wt, 1 + m, m, col) != 0 {
            return -3;
        }
        0
    }

    #[allow(clippy::too_many_arguments)]
    fn cmprlb(
        &mut self,
        x: &[f64],
        g: &[f64],
        theta: f64,
        col: usize,
        head: usize,
        nfree: usize,
        cnstnd: bool,
    ) -> i32 {
        let (n, m) = (self.n, self.m);
        if !cnstnd && col > 0 {
            for i in 1..=n {
                self.r[i] = -g[i];
            }
        } else {
            for i in 1..=nfree {
                let k = self.indx[i];
                self.r[i] = -theta * (self.z[k] - x[k]) - g[k];
            }
            let info = self.bmv(col, 2 * m, 0);
            if info != 0 {
                return -8;
            }
            let mut pointr = head;
            for j in 1..=col {
                let a1 = self.wa[j];
                let a2 = theta * self.wa[col + j];
                for i in 1..=nfree {
                    let k = self.indx[i];
                    self.r[i] += self.wy[k + pointr * n] * a1 + self.ws[k + pointr * n] * a2;
                }
                pointr = pointr % m + 1;
            }
        }
        0
    }

    #[allow(clippy::too_many_arguments)]
    fn subsm(
        &mut self,
        nsub: usize,
        x: &mut [f64],
        theta: f64,
        col: usize,
        head: usize,
        iword: &mut i32,
    ) -> i32 {
        let (n, m) = (self.n, self.m);
        let ns = nsub;
        if ns == 0 {
            return 0;
        }
        // d is self.r here (subsm(..., z, r, ...)): x is z, d is r
        let mut pointr = head;
        for i in 1..=col {
            let (mut t1, mut t2) = (0.0, 0.0);
            for j in 1..=ns {
                let k = self.indx[j];
                t1 += self.wy[k + pointr * n] * self.r[j];
                t2 += self.ws[k + pointr * n] * self.r[j];
            }
            self.wa[i] = t1;
            self.wa[col + i] = theta * t2;
            pointr = pointr % m + 1;
        }
        let m2 = 2 * m;
        let col2 = 2 * col;
        let info = lb_dtrsl(&self.wn, 1 + m2, m2, col2, &mut self.wa, 1, 11);
        if info != 0 {
            return info;
        }
        for i in 1..=col {
            self.wa[i] = -self.wa[i];
        }
        let info = lb_dtrsl(&self.wn, 1 + m2, m2, col2, &mut self.wa, 1, 1);
        if info != 0 {
            return info;
        }
        let mut pointr = head;
        for jy in 1..=col {
            let js = col + jy;
            for i in 1..=ns {
                let k = self.indx[i];
                self.r[i] += self.wy[k + pointr * n] * self.wa[jy] / theta
                    + self.ws[k + pointr * n] * self.wa[js];
            }
            pointr = pointr % m + 1;
        }
        for i in 1..=ns {
            self.r[i] /= theta;
        }
        let mut alpha = 1.0;
        let mut temp1 = alpha;
        let mut ibd = 0;
        for i in 1..=ns {
            let k = self.indx[i];
            let dk = self.r[i];
            if self.nbd[k] != 0 {
                if dk < 0.0 && self.nbd[k] <= 2 {
                    let temp2 = self.l[k] - x[k];
                    if temp2 >= 0.0 {
                        temp1 = 0.0;
                    } else if dk * alpha < temp2 {
                        temp1 = temp2 / dk;
                    }
                } else if dk > 0.0 && self.nbd[k] >= 2 {
                    let temp2 = self.u[k] - x[k];
                    if temp2 <= 0.0 {
                        temp1 = 0.0;
                    } else if dk * alpha > temp2 {
                        temp1 = temp2 / dk;
                    }
                }
                if temp1 < alpha {
                    alpha = temp1;
                    ibd = i;
                }
            }
        }
        if alpha < 1.0 {
            let dk = self.r[ibd];
            let k = self.indx[ibd];
            if dk > 0.0 {
                x[k] = self.u[k];
                self.r[ibd] = 0.0;
            } else if dk < 0.0 {
                x[k] = self.l[k];
                self.r[ibd] = 0.0;
            }
        }
        for i in 1..=ns {
            x[self.indx[i]] += alpha * self.r[i];
        }
        *iword = if alpha < 1.0 { 1 } else { 0 };
        0
    }

    #[allow(clippy::too_many_arguments)]
    fn matupd(
        &mut self,
        itail: &mut usize,
        iupdat: usize,
        col: &mut usize,
        head: &mut usize,
        theta: &mut f64,
        rr: f64,
        dr: f64,
        stp: f64,
        dtd: f64,
    ) {
        let (n, m) = (self.n, self.m);
        if iupdat <= m {
            *col = iupdat;
            *itail = (*head + iupdat - 2) % m + 1;
        } else {
            *itail = *itail % m + 1;
            *head = *head % m + 1;
        }
        for i in 1..=n {
            self.ws[i + *itail * n] = self.d[i];
            self.wy[i + *itail * n] = self.r[i];
        }
        *theta = rr / dr;
        let ix = |i: usize, j: usize| i + j * m;
        if iupdat > m {
            for j in 1..*col {
                for k in 0..j {
                    self.ss[ix(1, j) + k] = self.ss[ix(2, j + 1) + k];
                }
                for k in 0..*col - j {
                    self.sy[ix(j, j) + k] = self.sy[ix(j + 1, j + 1) + k];
                }
            }
        }
        let mut pointr = *head;
        for j in 1..*col {
            self.sy[ix(*col, j)] = lb_ddot(n, &self.d, 1, &self.wy, 1 + pointr * n);
            self.ss[ix(j, *col)] = lb_ddot(n, &self.ws, 1 + pointr * n, &self.d, 1);
            pointr = pointr % m + 1;
        }
        if stp == 1.0 {
            self.ss[ix(*col, *col)] = dtd;
        } else {
            self.ss[ix(*col, *col)] = stp * stp * dtd;
        }
        self.sy[ix(*col, *col)] = dr;
    }

    /// dcsrch: returns the task ("START" on entry for a new search)
    #[allow(clippy::too_many_arguments)]
    fn dcsrch(
        &mut self,
        f: f64,
        g: f64,
        stp: &mut f64,
        ftol: f64,
        gtol: f64,
        xtol: f64,
        stpmin: f64,
        stpmax: f64,
        task: &mut String,
    ) {
        if task.starts_with("START") {
            if *stp < stpmin {
                *task = "ERROR: STP .LT. STPMIN".into();
            }
            if *stp > stpmax {
                *task = "ERROR: STP .GT. STPMAX".into();
            }
            if g >= 0.0 {
                *task = "ERROR: INITIAL G .GE. ZERO".into();
            }
            if task.starts_with("ERROR") {
                return;
            }
            self.ls_brackt = false;
            self.ls_stage = 1;
            self.ls_finit = f;
            self.ls_ginit = g;
            self.ls_gtest = ftol * self.ls_ginit;
            self.ls_width = stpmax - stpmin;
            self.ls_width1 = self.ls_width / 0.5;
            self.ls_stx = 0.0;
            self.ls_fx = self.ls_finit;
            self.ls_gx = self.ls_ginit;
            self.ls_sty = 0.0;
            self.ls_fy = self.ls_finit;
            self.ls_gy = self.ls_ginit;
            self.ls_stmin = 0.0;
            self.ls_stmax = *stp + *stp * 4.0;
            *task = "FG".into();
            return;
        }
        let ftest = self.ls_finit + *stp * self.ls_gtest;
        if self.ls_stage == 1 && f <= ftest && g >= 0.0 {
            self.ls_stage = 2;
        }
        if self.ls_brackt && (*stp <= self.ls_stmin || *stp >= self.ls_stmax) {
            *task = "WARNING: ROUNDING ERRORS PREVENT PROGRESS".into();
        }
        if self.ls_brackt && self.ls_stmax - self.ls_stmin <= xtol * self.ls_stmax {
            *task = "WARNING: XTOL TEST SATISFIED".into();
        }
        if *stp == stpmax && f <= ftest && g <= self.ls_gtest {
            *task = "WARNING: STP = STPMAX".into();
        }
        if *stp == stpmin && (f > ftest || g >= self.ls_gtest) {
            *task = "WARNING: STP = STPMIN".into();
        }
        if f <= ftest && g.abs() <= gtol * (-self.ls_ginit) {
            *task = "CONVERGENCE".into();
        }
        if task.starts_with("WARN") || task.starts_with("CONV") {
            return;
        }
        let gtest = self.ls_gtest;
        if self.ls_stage == 1 && f <= self.ls_fx && f > ftest {
            let mut fm = f - *stp * gtest;
            let mut fxm = self.ls_fx - self.ls_stx * gtest;
            let mut fym = self.ls_fy - self.ls_sty * gtest;
            let mut gm = g - gtest;
            let mut gxm = self.ls_gx - gtest;
            let mut gym = self.ls_gy - gtest;
            let (mut stx, mut sty, mut br, mut smin, mut smax) = (
                self.ls_stx,
                self.ls_sty,
                self.ls_brackt,
                self.ls_stmin,
                self.ls_stmax,
            );
            lb_dcstep(
                &mut stx, &mut fxm, &mut gxm, &mut sty, &mut fym, &mut gym, stp, &mut fm, &mut gm,
                &mut br, &mut smin, &mut smax,
            );
            self.ls_stx = stx;
            self.ls_sty = sty;
            self.ls_brackt = br;
            self.ls_fx = fxm + self.ls_stx * gtest;
            self.ls_fy = fym + self.ls_sty * gtest;
            self.ls_gx = gxm + gtest;
            self.ls_gy = gym + gtest;
        } else {
            let (mut fp, mut dp) = (f, g);
            let (mut stx, mut fx, mut gx, mut sty, mut fy, mut gy, mut br, mut smin, mut smax) = (
                self.ls_stx,
                self.ls_fx,
                self.ls_gx,
                self.ls_sty,
                self.ls_fy,
                self.ls_gy,
                self.ls_brackt,
                self.ls_stmin,
                self.ls_stmax,
            );
            lb_dcstep(
                &mut stx, &mut fx, &mut gx, &mut sty, &mut fy, &mut gy, stp, &mut fp, &mut dp,
                &mut br, &mut smin, &mut smax,
            );
            self.ls_stx = stx;
            self.ls_fx = fx;
            self.ls_gx = gx;
            self.ls_sty = sty;
            self.ls_fy = fy;
            self.ls_gy = gy;
            self.ls_brackt = br;
        }
        if self.ls_brackt {
            if (self.ls_sty - self.ls_stx).abs() >= self.ls_width1 * 0.66 {
                *stp = self.ls_stx + (self.ls_sty - self.ls_stx) * 0.5;
            }
            self.ls_width1 = self.ls_width;
            self.ls_width = (self.ls_sty - self.ls_stx).abs();
        }
        if self.ls_brackt {
            self.ls_stmin = if self.ls_stx > self.ls_sty {
                self.ls_sty
            } else {
                self.ls_stx
            };
            self.ls_stmax = if self.ls_stx < self.ls_sty {
                self.ls_sty
            } else {
                self.ls_stx
            };
        } else {
            self.ls_stmin = *stp + (*stp - self.ls_stx) * 1.1;
            self.ls_stmax = *stp + (*stp - self.ls_stx) * 4.0;
        }
        if *stp < stpmin {
            *stp = stpmin;
        }
        if *stp > stpmax {
            *stp = stpmax;
        }
        if (self.ls_brackt && (*stp <= self.ls_stmin || *stp >= self.ls_stmax))
            || (self.ls_brackt && (self.ls_stmax - self.ls_stmin <= xtol * self.ls_stmax))
        {
            *stp = self.ls_stx;
        }
        *task = "FG".into();
    }
}

fn lb_hpsolb(n: usize, t: &mut [f64], iorder: &mut [usize], iheap: usize) {
    if iheap == 0 {
        for k in 2..=n {
            let ddum = t[k];
            let indxin = iorder[k];
            let mut i = k;
            while i > 1 {
                let j = i / 2;
                if ddum < t[j] {
                    t[i] = t[j];
                    iorder[i] = iorder[j];
                    i = j;
                } else {
                    break;
                }
            }
            t[i] = ddum;
            iorder[i] = indxin;
        }
    }
    if n > 1 {
        let mut i = 1;
        let out = t[1];
        let indxou = iorder[1];
        let ddum = t[n];
        let indxin = iorder[n];
        loop {
            let mut j = i + i;
            if j < n {
                if t[j + 1] < t[j] {
                    j += 1;
                }
                if t[j] < ddum {
                    t[i] = t[j];
                    iorder[i] = iorder[j];
                    i = j;
                    continue;
                }
            }
            break;
        }
        t[i] = ddum;
        iorder[i] = indxin;
        t[n] = out;
        iorder[n] = indxou;
    }
}

#[allow(clippy::too_many_arguments)]
fn lb_dcstep(
    stx: &mut f64,
    fx: &mut f64,
    dx: &mut f64,
    sty: &mut f64,
    fy: &mut f64,
    dy: &mut f64,
    stp: &mut f64,
    fp: &mut f64,
    dp: &mut f64,
    brackt: &mut bool,
    stpmin: &mut f64,
    stpmax: &mut f64,
) {
    let mx = |a: f64, b: f64| if a < b { b } else { a };
    let mn = |a: f64, b: f64| if a > b { b } else { a };
    let sgnd = *dp * (*dx / dx.abs());
    let stpf;
    if *fp > *fx {
        let theta = (*fx - *fp) * 3.0 / (*stp - *stx) + *dx + *dp;
        let s = mx(mx(theta.abs(), dx.abs()), dp.abs());
        let d1 = theta / s;
        let mut gamm = s * (d1 * d1 - *dx / s * (*dp / s)).sqrt();
        if *stp < *stx {
            gamm = -gamm;
        }
        let p = gamm - *dx + theta;
        let q = gamm - *dx + gamm + *dp;
        let r = p / q;
        let stpc = *stx + r * (*stp - *stx);
        let stpq = *stx + *dx / ((*fx - *fp) / (*stp - *stx) + *dx) / 2.0 * (*stp - *stx);
        if (stpc - *stx).abs() < (stpq - *stx).abs() {
            stpf = stpc;
        } else {
            stpf = stpc + (stpq - stpc) / 2.0;
        }
        *brackt = true;
    } else if sgnd < 0.0 {
        let theta = (*fx - *fp) * 3.0 / (*stp - *stx) + *dx + *dp;
        let s = mx(mx(theta.abs(), dx.abs()), dp.abs());
        let d1 = theta / s;
        let mut gamm = s * (d1 * d1 - *dx / s * (*dp / s)).sqrt();
        if *stp > *stx {
            gamm = -gamm;
        }
        let p = gamm - *dp + theta;
        let q = gamm - *dp + gamm + *dx;
        let r = p / q;
        let stpc = *stp + r * (*stx - *stp);
        let stpq = *stp + *dp / (*dp - *dx) * (*stx - *stp);
        if (stpc - *stp).abs() > (stpq - *stp).abs() {
            stpf = stpc;
        } else {
            stpf = stpq;
        }
        *brackt = true;
    } else if dp.abs() < dx.abs() {
        let theta = (*fx - *fp) * 3.0 / (*stp - *stx) + *dx + *dp;
        let s = mx(mx(theta.abs(), dx.abs()), dp.abs());
        let d1 = theta / s;
        let d1 = d1 * d1 - *dx / s * (*dp / s);
        let mut gamm = if d1 < 0.0 { 0.0 } else { s * d1.sqrt() };
        if *stp > *stx {
            gamm = -gamm;
        }
        let p = gamm - *dp + theta;
        let q = gamm + (*dx - *dp) + gamm;
        let r = p / q;
        let stpc = if r < 0.0 && gamm != 0.0 {
            *stp + r * (*stx - *stp)
        } else if *stp > *stx {
            *stpmax
        } else {
            *stpmin
        };
        let stpq = *stp + *dp / (*dp - *dx) * (*stx - *stp);
        if *brackt {
            let mut f = if (stpc - *stp).abs() < (stpq - *stp).abs() {
                stpc
            } else {
                stpq
            };
            let d1 = *stp + (*sty - *stp) * 0.66;
            if *stp > *stx {
                f = mn(d1, f);
            } else {
                f = mx(d1, f);
            }
            stpf = f;
        } else {
            let mut f = if (stpc - *stp).abs() > (stpq - *stp).abs() {
                stpc
            } else {
                stpq
            };
            f = mn(*stpmax, f);
            f = mx(*stpmin, f);
            stpf = f;
        }
    } else if *brackt {
        let theta = (*fp - *fy) * 3.0 / (*sty - *stp) + *dy + *dp;
        let s = mx(mx(theta.abs(), dy.abs()), dp.abs());
        let d1 = theta / s;
        let mut gamm = s * (d1 * d1 - *dy / s * (*dp / s)).sqrt();
        if *stp > *sty {
            gamm = -gamm;
        }
        let p = gamm - *dp + theta;
        let q = gamm - *dp + gamm + *dy;
        let r = p / q;
        stpf = *stp + r * (*sty - *stp);
    } else if *stp > *stx {
        stpf = *stpmax;
    } else {
        stpf = *stpmin;
    }
    if *fp > *fx {
        *sty = *stp;
        *fy = *fp;
        *dy = *dp;
    } else {
        if sgnd < 0.0 {
            *sty = *stx;
            *fy = *fx;
            *dy = *dx;
        }
        *stx = *stp;
        *fx = *fp;
        *dx = *dp;
    }
    *stp = stpf;
}

/// optim(start, f, method = "L-BFGS-B", lower = lo, upper = hi): the
/// parameters and the convergence code
fn lbfgsb_optim(
    f: &dyn Fn(&[f64]) -> f64,
    start: &[f64],
    lo: f64,
    hi: f64,
) -> Result<(Vec<f64>, i32), Failure> {
    let n = start.len();
    let m = 5usize;
    let maxit = 100usize;
    let factr = 1e7;
    let pgtol = 0.0;
    let ndeps = 1e-3;
    let fval = |x: &[f64]| -> Result<f64, Failure> {
        if x[1..=n].iter().any(|v| !v.is_finite()) {
            return Err(Failure::Error("non-finite value supplied by optim".into()));
        }
        let v = f(&x[1..=n]);
        if !v.is_finite() {
            return Err(Failure::Error(
                "L-BFGS-B needs finite values of 'fn'".into(),
            ));
        }
        Ok(v)
    };
    let grad = |x: &[f64], g: &mut [f64]| -> Result<(), Failure> {
        let mut p: Vec<f64> = x[1..=n].to_vec();
        for i in 0..n {
            let xi = x[i + 1];
            let mut eps = ndeps;
            let mut epsused = eps;
            let mut tmp = xi + eps;
            if tmp > hi {
                tmp = hi;
                epsused = tmp - xi;
            }
            p[i] = tmp;
            let v1 = f(&p);
            tmp = xi - eps;
            if tmp < lo {
                tmp = lo;
                eps = xi - tmp;
            }
            p[i] = tmp;
            let v2 = f(&p);
            g[i + 1] = (v1 - v2) / (epsused + eps);
            if !g[i + 1].is_finite() {
                return Err(Failure::Error(format!(
                    "non-finite finite-difference value [{}]",
                    i + 1
                )));
            }
            p[i] = xi;
        }
        Ok(())
    };
    let mut s = Lbfgsb {
        n,
        m,
        l: vec![lo; n + 1],
        u: vec![hi; n + 1],
        nbd: vec![2; n + 1],
        ws: vec![0.0; (n + 1) * (m + 1)],
        wy: vec![0.0; (n + 1) * (m + 1)],
        sy: vec![0.0; (m + 1) * (m + 1)],
        ss: vec![0.0; (m + 1) * (m + 1)],
        wt: vec![0.0; (m + 1) * (m + 1)],
        wn: vec![0.0; (2 * m + 1) * (2 * m + 1)],
        snd: vec![0.0; (2 * m + 1) * (2 * m + 1)],
        z: vec![0.0; n + 1],
        r: vec![0.0; n + 1],
        d: vec![0.0; n + 1],
        t: vec![0.0; n + 1],
        wa: vec![0.0; 8 * m + 1],
        indx: vec![0; n + 1],
        iwhere: vec![0; n + 1],
        indx2: vec![0; n + 1],
        ls_stage: 0,
        ls_brackt: false,
        ls_ginit: 0.0,
        ls_gtest: 0.0,
        ls_gx: 0.0,
        ls_gy: 0.0,
        ls_finit: 0.0,
        ls_fx: 0.0,
        ls_fy: 0.0,
        ls_stx: 0.0,
        ls_sty: 0.0,
        ls_stmin: 0.0,
        ls_stmax: 0.0,
        ls_width: 0.0,
        ls_width1: 0.0,
    };
    let mut x: Vec<f64> = std::iter::once(0.0).chain(start.iter().cloned()).collect();
    let mut g = vec![0.0; n + 1];
    let epsmch = f64::EPSILON;
    let tol = factr * epsmch;
    let (mut col, mut head, mut theta, mut iupdat, mut updatd) =
        (0usize, 1usize, 1.0f64, 0usize, false);
    let mut itail = 0usize;
    let (mut iter, mut nfree) = (0usize, n);
    let (mut nenter, mut ileave) = (0usize, 0usize);
    let mut iword: i32;
    let mut nint = 0usize;
    let (mut dnorm, mut gd): (f64, f64);
    let (mut fold, mut stp, mut gdold, mut dtd, mut stpmx) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let mut sbgnrm;
    let mut wrk = false;
    let mut driver_iter = 0usize;
    // active: project x0 into the box
    let mut cnstnd = false;
    let mut boxed = true;
    for i in 1..=n {
        if s.nbd[i] > 0 {
            if s.nbd[i] <= 2 && x[i] <= s.l[i] {
                if x[i] < s.l[i] {
                    x[i] = s.l[i];
                }
            } else if s.nbd[i] >= 2 && x[i] >= s.u[i] && x[i] > s.u[i] {
                x[i] = s.u[i];
            }
        }
    }
    for i in 1..=n {
        if s.nbd[i] != 2 {
            boxed = false;
        }
        if s.nbd[i] == 0 {
            s.iwhere[i] = -1;
        } else {
            cnstnd = true;
            s.iwhere[i] = if s.nbd[i] == 2 && s.u[i] - s.l[i] <= 0.0 {
                3
            } else {
                0
            };
        }
    }
    let projgr = |s: &Lbfgsb, x: &[f64], g: &[f64]| -> f64 {
        let mut sb = 0.0f64;
        for i in 1..=n {
            let mut gi = g[i];
            if s.nbd[i] != 0 {
                if gi < 0.0 {
                    if s.nbd[i] >= 2 && gi < x[i] - s.u[i] {
                        gi = x[i] - s.u[i];
                    }
                } else if s.nbd[i] <= 2 && gi > x[i] - s.l[i] {
                    gi = x[i] - s.l[i];
                }
            }
            if sb < gi.abs() {
                sb = gi.abs();
            }
        }
        sb
    };
    let mut fx = fval(&x)?;
    grad(&x, &mut g)?;
    sbgnrm = projgr(&s, &x, &g);
    if sbgnrm <= pgtol {
        return Ok((x[1..].to_vec(), 0));
    }
    let reset = |col: &mut usize,
                 head: &mut usize,
                 theta: &mut f64,
                 iupdat: &mut usize,
                 updatd: &mut bool| {
        *col = 0;
        *head = 1;
        *theta = 1.0;
        *iupdat = 0;
        *updatd = false;
    };
    'l222: loop {
        iword = -1;
        let _ = iword;
        let mut skip_to_333 = false;
        if !cnstnd && col > 0 {
            s.z[1..=n].copy_from_slice(&x[1..=n]);
            wrk = updatd;
            nint = 0;
            skip_to_333 = true;
        }
        if !skip_to_333 {
            let info = s.cauchy(&x, &g, theta, col, head, &mut nint, sbgnrm, epsmch);
            if info != 0 {
                reset(&mut col, &mut head, &mut theta, &mut iupdat, &mut updatd);
                continue 'l222;
            }
            wrk = s.freev(&mut nfree, &mut nenter, &mut ileave, updatd, cnstnd, iter);
        }
        // L333
        if !(nfree == 0 || col == 0) {
            if wrk {
                let info = s.formk(nfree, nenter, ileave, iupdat, updatd, theta, col, head);
                if info != 0 {
                    reset(&mut col, &mut head, &mut theta, &mut iupdat, &mut updatd);
                    continue 'l222;
                }
            }
            let mut info = s.cmprlb(&x, &g, theta, col, head, nfree, cnstnd);
            if info == 0 {
                let mut z = std::mem::take(&mut s.z);
                info = s.subsm(nfree, &mut z, theta, col, head, &mut iword);
                s.z = z;
            }
            if info != 0 {
                reset(&mut col, &mut head, &mut theta, &mut iupdat, &mut updatd);
                continue 'l222;
            }
        }
        // L555
        for i in 1..=n {
            s.d[i] = s.z[i] - x[i];
        }
        // L666: lnsrlb, with the function evaluations it asks for
        let mut task = String::from("NEW_SEARCH");
        let mut csave = String::new();
        let mut ifun = 0usize;
        let mut iback = 0usize;
        let mut info = 0i32;
        loop {
            if !task.starts_with("FG_LN") {
                dtd = lb_ddot(n, &s.d, 1, &s.d, 1);
                dnorm = dtd.sqrt();
                stpmx = 1e10;
                if cnstnd {
                    if iter == 0 {
                        stpmx = 1.0;
                    } else {
                        for i in 1..=n {
                            let a1 = s.d[i];
                            if s.nbd[i] != 0 {
                                if a1 < 0.0 && s.nbd[i] <= 2 {
                                    let a2 = s.l[i] - x[i];
                                    if a2 >= 0.0 {
                                        stpmx = 0.0;
                                    } else if a1 * stpmx < a2 {
                                        stpmx = a2 / a1;
                                    }
                                } else if a1 > 0.0 && s.nbd[i] >= 2 {
                                    let a2 = s.u[i] - x[i];
                                    if a2 <= 0.0 {
                                        stpmx = 0.0;
                                    } else if a1 * stpmx > a2 {
                                        stpmx = a2 / a1;
                                    }
                                }
                            }
                        }
                    }
                }
                if iter == 0 && !boxed {
                    let d1 = 1.0 / dnorm;
                    stp = if d1 > stpmx { stpmx } else { d1 };
                } else {
                    stp = 1.0;
                }
                s.t[1..=n].copy_from_slice(&x[1..=n]);
                s.r[1..=n].copy_from_slice(&g[1..=n]);
                fold = fx;
                ifun = 0;
                iback = 0;
                csave = "START".into();
            }
            // L556
            gd = lb_ddot(n, &g, 1, &s.d, 1);
            if ifun == 0 {
                gdold = gd;
                if gd >= 0.0 {
                    info = -4;
                    break;
                }
            }
            s.dcsrch(fx, gd, &mut stp, 1e-3, 0.9, 0.1, 0.0, stpmx, &mut csave);
            if !csave.starts_with("CONV") && !csave.starts_with("WARN") {
                task = "FG_LNSRCH".into();
                ifun += 1;
                iback = ifun - 1;
                if stp == 1.0 {
                    x[1..=n].copy_from_slice(&s.z[1..=n]);
                } else {
                    for i in 1..=n {
                        x[i] = stp * s.d[i] + s.t[i];
                    }
                }
                if iback >= 20 {
                    break;
                }
                fx = fval(&x)?;
                grad(&x, &mut g)?;
                continue;
            }
            task = "NEW_X".into();
            break;
        }
        if info != 0 || iback >= 20 {
            x[1..=n].copy_from_slice(&s.t[1..=n]);
            g[1..=n].copy_from_slice(&s.r[1..=n]);
            fx = fold;
            let _ = fx;
            if col == 0 {
                // ERROR: ABNORMAL_TERMINATION_IN_LNSRCH
                return Ok((x[1..].to_vec(), 52));
            }
            reset(&mut col, &mut head, &mut theta, &mut iupdat, &mut updatd);
            continue 'l222;
        }
        // NEW_X
        iter += 1;
        sbgnrm = projgr(&s, &x, &g);
        driver_iter += 1;
        if driver_iter > maxit {
            return Ok((x[1..].to_vec(), 1));
        }
        // L777
        if sbgnrm <= pgtol {
            return Ok((x[1..].to_vec(), 0));
        }
        let ddum = fold.abs().max(fx.abs()).max(1.0);
        if fold - fx <= tol * ddum {
            return Ok((x[1..].to_vec(), 0));
        }
        for i in 1..=n {
            s.r[i] = g[i] - s.r[i];
        }
        let rr = lb_ddot(n, &s.r, 1, &s.r, 1);
        let (dr, ddum);
        if stp == 1.0 {
            dr = gd - gdold;
            ddum = -gdold;
        } else {
            dr = (gd - gdold) * stp;
            for i in 1..=n {
                s.d[i] *= stp;
            }
            ddum = -gdold * stp;
        }
        if dr <= epsmch * ddum {
            updatd = false;
            continue 'l222;
        }
        updatd = true;
        iupdat += 1;
        s.matupd(
            &mut itail, iupdat, &mut col, &mut head, &mut theta, rr, dr, stp, dtd,
        );
        if s.formt(col, theta) != 0 {
            reset(&mut col, &mut head, &mut theta, &mut iupdat, &mut updatd);
        }
    }
}

// ---------------------------------------------------------------------
// The linear algebra R itself does for DESeq2's R code, operation by
// operation: qr() (LINPACK dqrdc2), qr.Q / qr.R, solve() (LAPACK dgesv,
// which on an upper-triangular R is plain back-substitution, as reference
// dtrsm does it) and %*% (reference dgemm: sums in index order).
// ---------------------------------------------------------------------

/// reference BLAS dnrm2 (LAPACK 3.10+): for values of ordinary size, the
/// square root of the plain sum of squares
fn r_dnrm2(v: impl Iterator<Item = f64>) -> f64 {
    let mut s = 0.0;
    for x in v {
        s += x * x;
    }
    s.sqrt()
}

/// R's qr(x) of the m x p model matrix x (rows of samples): the compact QR,
/// qraux and the rank (tol 1e-7). No pivoting happens for full-rank x.
struct RQr {
    /// column-major m x p
    qr: Vec<f64>,
    qraux: Vec<f64>,
    rank: usize,
    m: usize,
    p: usize,
}

impl RQr {
    fn new(x: &[Vec<f64>]) -> RQr {
        RQr::new_tol(x, 1e-7)
    }

    fn new_tol(x: &[Vec<f64>], tol: f64) -> RQr {
        let n = x.len();
        let p = x[0].len();
        let mut a = vec![0.0; n * p];
        for i in 0..n {
            for j in 0..p {
                a[i + j * n] = x[i][j];
            }
        }
        let at = |i: usize, j: usize| i + j * n;
        let mut qraux = vec![0.0; p];
        let mut work1 = vec![0.0; p];
        let mut work2 = vec![0.0; p];
        for j in 0..p {
            qraux[j] = r_dnrm2((0..n).map(|i| a[at(i, j)]));
            work1[j] = qraux[j];
            work2[j] = if qraux[j] == 0.0 { 1.0 } else { qraux[j] };
        }
        let lup = n.min(p);
        let mut k = p + 1;
        for l in 1..=lup {
            // (rank-deficient columns would be moved to the end here; the
            // designs used are full rank, checked by the caller)
            while !(l >= k || qraux[l - 1] >= work2[l - 1] * tol) {
                for i in 0..n {
                    let t = a[at(i, l - 1)];
                    for j in l..p {
                        a[at(i, j - 1)] = a[at(i, j)];
                    }
                    a[at(i, p - 1)] = t;
                }
                let (t, tt, ttt) = (qraux[l - 1], work1[l - 1], work2[l - 1]);
                for j in l..p {
                    qraux[j - 1] = qraux[j];
                    work1[j - 1] = work1[j];
                    work2[j - 1] = work2[j];
                }
                qraux[p - 1] = t;
                work1[p - 1] = tt;
                work2[p - 1] = ttt;
                k -= 1;
            }
            if l == n {
                break;
            }
            let l0 = l - 1;
            let mut nrmxl = r_dnrm2((l0..n).map(|i| a[at(i, l0)]));
            if nrmxl == 0.0 {
                continue;
            }
            if a[at(l0, l0)] != 0.0 {
                nrmxl = nrmxl.abs().copysign(a[at(l0, l0)]);
            }
            let sc = 1.0 / nrmxl;
            for i in l0..n {
                a[at(i, l0)] *= sc;
            }
            a[at(l0, l0)] += 1.0;
            for j in l..p {
                let mut d = 0.0;
                for i in l0..n {
                    d += a[at(i, l0)] * a[at(i, j)];
                }
                let t = -d / a[at(l0, l0)];
                for i in l0..n {
                    a[at(i, j)] += t * a[at(i, l0)];
                }
                if qraux[j] != 0.0 {
                    let r = a[at(l0, j)].abs() / qraux[j];
                    let tt = (1.0 - r * r).max(0.0);
                    if tt.abs() < 1e-6 {
                        qraux[j] = r_dnrm2((l..n).map(|i| a[at(i, j)]));
                        work1[j] = qraux[j];
                    } else {
                        qraux[j] *= tt.sqrt();
                    }
                }
            }
            qraux[l0] = a[at(l0, l0)];
            a[at(l0, l0)] = -nrmxl;
        }
        let rank = (k - 1).min(n);
        RQr {
            qr: a,
            qraux,
            rank,
            m: n,
            p,
        }
    }

    /// qr.qy(qr, y) (dqrsl, job 10000)
    fn qy(&self, y: &mut [f64]) {
        let n = self.m;
        let ju = self.rank.min(n - 1);
        let at = |i: usize, j: usize| i + j * n;
        for jj in 1..=ju {
            let j = ju - jj;
            if self.qraux[j] == 0.0 {
                continue;
            }
            let diag = self.qraux[j];
            let col = |i: usize| if i == j { diag } else { self.qr[at(i, j)] };
            let mut d = 0.0;
            for i in j..n {
                d += col(i) * y[i];
            }
            let t = -d / diag;
            for i in j..n {
                y[i] += t * col(i);
            }
        }
    }

    /// the least-squares coefficients of y (dqrls: dqrsl job 1110)
    fn coef(&self, y: &[f64]) -> Vec<f64> {
        let n = self.m;
        let k = self.rank;
        let ju = k.min(n - 1);
        let at = |i: usize, j: usize| i + j * n;
        let mut qty = y.to_vec();
        for j in 0..ju {
            if self.qraux[j] == 0.0 {
                continue;
            }
            let diag = self.qraux[j];
            let col = |i: usize| if i == j { diag } else { self.qr[at(i, j)] };
            let mut d = 0.0;
            for i in j..n {
                d += col(i) * qty[i];
            }
            let t = -d / diag;
            for i in j..n {
                qty[i] += t * col(i);
            }
        }
        let mut b: Vec<f64> = qty[..k].to_vec();
        for jj in 1..=k {
            let j = k - jj;
            b[j] /= self.qr[at(j, j)];
            if j != 0 {
                let t = -b[j];
                for i in 0..j {
                    b[i] += t * self.qr[at(i, j)];
                }
            }
        }
        b.resize(self.p, f64::NAN);
        b
    }

    /// qr.Q(qr): m x p, as rows
    fn q(&self) -> Vec<Vec<f64>> {
        let (n, p) = (self.m, self.p);
        let mut q = vec![vec![0.0; p]; n];
        for j in 0..p {
            let mut e = vec![0.0; n];
            e[j] = 1.0;
            self.qy(&mut e);
            for i in 0..n {
                q[i][j] = e[i];
            }
        }
        q
    }

    /// qr.R(qr): p x p upper triangle, as rows
    fn r(&self) -> Vec<Vec<f64>> {
        let (n, p) = (self.m, self.p);
        (0..p)
            .map(|i| {
                (0..p)
                    .map(|j| if j >= i { self.qr[i + j * n] } else { 0.0 })
                    .collect()
            })
            .collect()
    }
}

/// solve(R, b) for upper-triangular R (dgesv: LU leaves R as it is; then
/// reference dtrsm's column back-substitution)
fn r_solve_upper(r: &[Vec<f64>], b: &mut [f64]) {
    let p = r.len();
    for k in (0..p).rev() {
        if b[k] != 0.0 {
            b[k] /= r[k][k];
            for i in 0..k {
                b[i] -= b[k] * r[i][k];
            }
        }
    }
}

/// The pieces of linearModelMu and of fitNbinomGLMs' starting betas
struct LinModel {
    /// qr.Q, m x p
    q: Vec<Vec<f64>>,
    /// x %*% solve(qr.R), m x p
    xr: Vec<Vec<f64>>,
    r: Vec<Vec<f64>>,
}

impl LinModel {
    fn new(x: &[Vec<f64>]) -> LinModel {
        let qr = RQr::new(x);
        let q = qr.q();
        let r = qr.r();
        let p = r.len();
        // Rinv = solve(R): columns of the identity
        let mut rinv = vec![vec![0.0; p]; p];
        for j in 0..p {
            let mut e = vec![0.0; p];
            e[j] = 1.0;
            r_solve_upper(&r, &mut e);
            for i in 0..p {
                rinv[i][j] = e[i];
            }
        }
        let xr: Vec<Vec<f64>> = x
            .iter()
            .map(|row| {
                (0..p)
                    .map(|j| {
                        let mut s = 0.0;
                        for l in 0..p {
                            s += rinv[l][j] * row[l];
                        }
                        s
                    })
                    .collect()
            })
            .collect();
        LinModel { q, xr, r }
    }

    /// linearModelMu for one row: (y %*% Q) %*% t(x %*% Rinv)
    fn fitted(&self, y: &[f64]) -> Vec<f64> {
        let p = self.r.len();
        let z: Vec<f64> = (0..p)
            .map(|k| {
                let mut s = 0.0;
                for (j, v) in y.iter().enumerate() {
                    s += self.q[j][k] * v;
                }
                s
            })
            .collect();
        self.xr
            .iter()
            .map(|row| {
                let mut s = 0.0;
                for k in 0..p {
                    s += row[k] * z[k];
                }
                s
            })
            .collect()
    }

    /// solve(R, t(Q) %*% y) for one row
    fn coef(&self, y: &[f64]) -> Vec<f64> {
        let p = self.r.len();
        let mut b: Vec<f64> = (0..p)
            .map(|k| {
                let mut s = 0.0;
                for (j, v) in y.iter().enumerate() {
                    s += v * self.q[j][k];
                }
                s
            })
            .collect();
        r_solve_upper(&self.r, &mut b);
        b
    }
}

/// R's dpsifn (nmath/polygamma.c) for x > 0, kode = 1, m = 1: returns
/// the scaled n-th derivative term ans (digamma = -ans for n = 0,
/// trigamma = ans for n = 1)
fn r_dpsifn(x: f64, n: i32) -> f64 {
    const BVALUES: [f64; 22] = [
        1.00000000000000000e+00,
        -5.00000000000000000e-01,
        1.66666666666666667e-01,
        -3.33333333333333333e-02,
        2.38095238095238095e-02,
        -3.33333333333333333e-02,
        7.57575757575757576e-02,
        -2.53113553113553114e-01,
        1.16666666666666667e+00,
        -7.09215686274509804e+00,
        5.49711779448621554e+01,
        -5.29124242424242424e+02,
        6.19212318840579710e+03,
        -8.65802531135531136e+04,
        1.42551716666666667e+06,
        -2.72982310678160920e+07,
        6.01580873900642368e+08,
        -1.51163157670921569e+10,
        4.29614643061166667e+11,
        -1.37116552050883328e+13,
        4.88332318973593167e+14,
        -1.92965793419400681e+16,
    ];
    if x.is_nan() {
        return x;
    }
    let xln = x.ln();
    let lrg = 1.0 / (2.0 * f64::EPSILON);
    if n == 0 && x * xln > lrg {
        return -xln;
    } else if n >= 1 && x > n as f64 * lrg {
        return (-(n as f64) * xln).exp() / n as f64;
    }
    let nx0: i32 = 1021;
    let r1m5 = std::f64::consts::LOG10_2;
    let r1m4 = f64::EPSILON * 0.5;
    let wdtol = r1m4.max(0.5e-18);
    let elim = 2.302 * (nx0 as f64 * r1m5 - 3.0);
    let rln = (r1m5 * 53.0).min(18.06);
    let mut fln = rln.max(3.0) - 3.0;
    let yint = 3.50 + 0.40 * fln;
    let slope = 0.21 + fln * (0.0006038 * fln + 0.008677);
    let nn = n;
    let fnn = nn as f64;
    let mut t = (fnn + 1.0) * xln;
    let (mut xdmy, mut xdmln, mut xinc) = (x, xln, 0.0);
    let mut direct = false;
    if t.abs() > elim {
        if t <= 0.0 {
            return f64::NAN;
        }
        // underflow: R sets nz and returns 0 (m = 1)
        return 0.0;
    } else {
        if x < wdtol {
            return x.powi(-n - 1);
        }
        let mut xm = yint + slope * fnn;
        let mx = xm as i32 + 1;
        let xmin = mx as f64;
        if n != 0 {
            xm = -2.302 * rln - 0.0f64.min(xln);
            let arg = 0.0f64.min(xm / n as f64);
            let eps = arg.exp();
            xm = if arg.abs() < 1.0e-3 { -arg } else { 1.0 - eps };
            fln = x * xm / eps;
            xm = xmin - x;
            if xm > 7.0 && fln < 15.0 {
                direct = true;
            }
        }
        if !direct {
            if x < xmin {
                let nxi = x as i32;
                xinc = xmin - nxi as f64;
                xdmy = x + xinc;
                xdmln = xdmy.ln();
            }
            t = fnn * xdmln;
            let t1 = xdmln + xdmln;
            let t2 = t + xdmln;
            let tk = t.abs().max(t1.abs().max(t2.abs()));
            if tk > elim {
                return 0.0;
            }
        }
    }
    if direct {
        let nn2 = fln as i32 + 1;
        let np = n + 1;
        let t1 = (n + 1) as f64 * xln;
        let t = (-t1).exp();
        let mut s = t;
        let mut den = x;
        for _ in 1..=nn2 {
            den += 1.0;
            s += den.powf(-(np as f64));
        }
        return s;
    }
    // L10
    let tss = (-t).exp();
    let tt = 0.5 / xdmy;
    let mut t1 = tt;
    let tst = wdtol * tt;
    if nn != 0 {
        t1 = tt + 1.0 / fnn;
    }
    let rxsq = 1.0 / (xdmy * xdmy);
    let ta = 0.5 * rxsq;
    let mut t = (fnn + 1.0) * ta;
    let mut s = t * BVALUES[2];
    if s.abs() >= tst {
        let mut tk = 2.0;
        for k in 4..=22 {
            t = t * ((tk + fnn + 1.0) / (tk + 1.0)) * ((tk + fnn) / (tk + 2.0)) * rxsq;
            let trm = t * BVALUES[k - 1];
            if trm.abs() < tst {
                break;
            }
            s += trm;
            tk += 2.0;
        }
    }
    s = (s + t1) * tss;
    if xinc != 0.0 {
        let nx = xinc as i32;
        let np = nn + 1;
        if nn == 0 {
            // L20
            for i in 1..=nx {
                s += 1.0 / (x + (nx - i) as f64);
            }
            return s - xdmln;
        }
        let mut xm = xinc - 1.0;
        let mut fx = x + xm;
        for _ in 1..=nx {
            s += fx.powf(-(np as f64));
            xm -= 1.0;
            fx = x + xm;
        }
    }
    if fnn == 0.0 {
        return s - xdmln;
    }
    s
}

/// R's digamma
fn r_digamma(x: f64) -> f64 {
    -r_dpsifn(x, 0)
}

/// R's trigamma
fn r_trigamma(x: f64) -> f64 {
    r_dpsifn(x, 1)
}

/// LU with partial pivoting as LAPACK dgetrf does it (scaling by the
/// reciprocal of the pivot): the determinant as armadillo computes it
fn lapack_det(a: &[Vec<f64>]) -> f64 {
    let n = a.len();
    let mut m = a.to_vec();
    let mut sign = 1.0;
    for c in 0..n {
        let mut piv = c;
        for r in c + 1..n {
            if m[r][c].abs() > m[piv][c].abs() {
                piv = r;
            }
        }
        if piv != c {
            m.swap(c, piv);
            sign = -sign;
        }
        let d = m[c][c];
        if d != 0.0 {
            if d.abs() >= f64::MIN_POSITIVE {
                let rc = 1.0 / d;
                for r in c + 1..n {
                    m[r][c] *= rc;
                }
            } else {
                for r in c + 1..n {
                    m[r][c] /= d;
                }
            }
        }
        for r in c + 1..n {
            let l = m[r][c];
            for j in c + 1..n {
                m[r][j] += -m[c][j] * l;
            }
        }
    }
    let mut v = m[0][0];
    for i in 1..n {
        v *= m[i][i];
    }
    if sign < 0.0 { -v } else { v }
}

/// armadillo's det() of a small symmetric positive matrix
fn arma_det(a: &[Vec<f64>]) -> f64 {
    let n = a.len();
    if n == 1 {
        return a[0][0];
    }
    if n <= 3 {
        let d = mat_det(a);
        let ad = d.abs();
        if ad > f64::EPSILON && ad < 1.0 / f64::EPSILON {
            return d;
        }
    }
    lapack_det(a)
}

/// armadillo's inv() of a small matrix (direct formulas up to 3 x 3)
fn arma_inv(x: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = x.len();
    let (lo, hi) = (f64::EPSILON, 1.0 / f64::EPSILON);
    if n == 1 {
        return vec![vec![1.0 / x[0][0]]];
    }
    if n == 2 {
        let (a, b, c, d) = (x[0][0], x[0][1], x[1][0], x[1][1]);
        let det = a * d - b * c;
        if !(det.abs() < lo || det.abs() > hi || det.is_nan()) {
            return vec![vec![d / det, -b / det], vec![-c / det, a / det]];
        }
    }
    if n == 3 {
        let det = mat_det(x);
        if !(det.abs() < lo || det.abs() > hi || det.is_nan()) {
            let g = |i: usize, j: usize| x[i][j];
            let mut y = vec![vec![0.0; 3]; 3];
            y[0][0] = (g(2, 2) * g(1, 1) - g(2, 1) * g(1, 2)) / det;
            y[1][0] = -(g(2, 2) * g(1, 0) - g(2, 0) * g(1, 2)) / det;
            y[2][0] = (g(2, 1) * g(1, 0) - g(2, 0) * g(1, 1)) / det;
            y[0][1] = -(g(2, 2) * g(0, 1) - g(2, 1) * g(0, 2)) / det;
            y[1][1] = (g(2, 2) * g(0, 0) - g(2, 0) * g(0, 2)) / det;
            y[2][1] = -(g(2, 1) * g(0, 0) - g(2, 0) * g(0, 1)) / det;
            y[0][2] = (g(1, 2) * g(0, 1) - g(1, 1) * g(0, 2)) / det;
            y[1][2] = -(g(1, 2) * g(0, 0) - g(1, 0) * g(0, 2)) / det;
            y[2][2] = (g(1, 1) * g(0, 0) - g(1, 0) * g(0, 1)) / det;
            let check = g(0, 0) * y[0][0] + g(0, 1) * y[1][0] + g(0, 2) * y[2][0];
            if (1.0 - check).abs() < 1e-10 {
                return y;
            }
        }
    }
    // larger (or badly scaled) matrices: LAPACK in armadillo, through
    // inv_sympd (dpotrf + dpotri) when the matrix looks symmetric positive
    // definite
    if n >= 4 && arma_guess_sympd(x) {
        if let Some(v) = lapack_inv_sympd(x) {
            return v;
        }
    }
    // (dgetrf + dgetri; Gauss-Jordan here, equal to rounding)
    mat_inv(x)
}

/// armadillo's sym_helper::guess_sympd_worker
fn arma_guess_sympd(a: &[Vec<f64>]) -> bool {
    let n = a.len();
    let tol = 100.0 * f64::EPSILON;
    let mut max_diag = 0.0;
    for j in 0..n {
        let d = a[j][j];
        if d <= 0.0 {
            return false;
        }
        if d > max_diag {
            max_diag = d;
        }
    }
    for j in 0..n.saturating_sub(1) {
        let a_jj = a[j][j];
        for i in j + 1..n {
            let a_ij = a[i][j];
            let a_ji = a[j][i];
            let a_ij_abs = a_ij.abs();
            let a_ji_abs = a_ji.abs();
            if a_ij_abs >= max_diag {
                return false;
            }
            let delta = (a_ij - a_ji).abs();
            let abs_max = a_ij_abs.max(a_ji_abs);
            if delta > tol && delta > abs_max * tol {
                return false;
            }
            if a_ij_abs + a_ij_abs >= a[i][i] + a_jj {
                return false;
            }
        }
    }
    true
}

/// reference LAPACK dpotrf2 ('L'; recursive) on the n x n block at (o, o)
/// of the column-major a with leading dimension ld; false when not
/// positive definite
fn lp_dpotrf2_l(a: &mut [f64], ld: usize, o: usize, n: usize) -> bool {
    let at = |i: usize, j: usize| (o + i) + (o + j) * ld;
    if n == 0 {
        return true;
    }
    if n == 1 {
        let v = a[at(0, 0)];
        if v <= 0.0 || v.is_nan() {
            return false;
        }
        a[at(0, 0)] = v.sqrt();
        return true;
    }
    let n1 = n / 2;
    let n2 = n - n1;
    if !lp_dpotrf2_l(a, ld, o, n1) {
        return false;
    }
    // DTRSM('R', 'L', 'T', 'N', n2, n1, 1, A11, A21)
    for k in 0..n1 {
        let t = 1.0 / a[at(k, k)];
        for i in 0..n2 {
            a[at(n1 + i, k)] *= t;
        }
        for j in k + 1..n1 {
            let akj = a[at(j, k)];
            if akj != 0.0 {
                for i in 0..n2 {
                    let b = a[at(n1 + i, k)];
                    a[at(n1 + i, j)] -= akj * b;
                }
            }
        }
    }
    // DSYRK('L', 'N', n2, n1, -1, A21, 1, A22)
    for j in 0..n2 {
        for l in 0..n1 {
            let ajl = a[at(n1 + j, l)];
            if ajl != 0.0 {
                let t = -1.0 * ajl;
                for i in j..n2 {
                    let v = a[at(n1 + i, l)];
                    a[at(n1 + i, n1 + j)] += t * v;
                }
            }
        }
    }
    lp_dpotrf2_l(a, ld, o + n1, n2)
}

/// armadillo's inv_sympd: dpotrf('L'), dpotri('L') (dtrti2 and dlauu2 at
/// these sizes) and symmatl
fn lapack_inv_sympd(x: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = x.len();
    let mut a = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            a[i + j * n] = x[i][j];
        }
    }
    if !lp_dpotrf2_l(&mut a, n, 0, n) {
        return None;
    }
    // dtrtri('L', 'N'): a zero diagonal is singular
    if (0..n).any(|i| a[i + i * n] == 0.0) {
        return None;
    }
    // dtrti2('L', 'N')
    for j in (0..n).rev() {
        a[j + j * n] = 1.0 / a[j + j * n];
        let ajj = -a[j + j * n];
        if j + 1 < n {
            // DTRMV('L', 'N', 'N') of A(j+1.., j+1..) on x = A(j+1.., j)
            let m = n - j - 1;
            let o = j + 1;
            for c in (0..m).rev() {
                let xc = a[(o + c) + j * n];
                if xc != 0.0 {
                    for r in (c + 1..m).rev() {
                        let l = a[(o + r) + (o + c) * n];
                        a[(o + r) + j * n] += xc * l;
                    }
                    a[(o + c) + j * n] = xc * a[(o + c) + (o + c) * n];
                }
            }
            for r in 0..m {
                a[(o + r) + j * n] *= ajj;
            }
        }
    }
    // dlauu2('L')
    for i in 0..n {
        let aii = a[i + i * n];
        if i + 1 < n {
            let mut d = 0.0;
            for r in i..n {
                d += a[r + i * n] * a[r + i * n];
            }
            a[i + i * n] = d;
            // DGEMV('T', n-i-1, i, 1, A(i+1, 0), A(i+1, i), aii, A(i, 0) by rows)
            for c in 0..i {
                a[i + c * n] = if aii == 0.0 {
                    0.0
                } else if aii == 1.0 {
                    a[i + c * n]
                } else {
                    aii * a[i + c * n]
                };
            }
            for c in 0..i {
                let mut t = 0.0;
                for r in i + 1..n {
                    t += a[r + c * n] * a[r + i * n];
                }
                a[i + c * n] += 1.0 * t;
            }
        } else {
            for c in 0..=i {
                a[i + c * n] *= aii;
            }
        }
    }
    // symmatl: the lower triangle mirrored
    Some(
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| if i >= j { a[i + j * n] } else { a[j + i * n] })
                    .collect()
            })
            .collect(),
    )
}

/// armadillo's trace(A * B) (two interleaved accumulators)
fn arma_trace_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> f64 {
    let n = a.len().min(b[0].len());
    let ac = a[0].len();
    let (mut acc1, mut acc2) = (0.0, 0.0);
    for k in 0..n {
        let mut j = 1;
        while j < ac {
            let i = j - 1;
            acc1 += a[k][i] * b[i][k];
            acc2 += a[k][j] * b[j][k];
            j += 2;
        }
        let i = j - 1;
        if i < ac {
            acc1 += a[k][i] * b[i][k];
        }
    }
    acc1 + acc2
}

// ---------------------------------------------------------------------
// LAPACK's QR as armadillo's qr_econ calls it (dgeqrf -> dgeqr2, dorgqr ->
// dorg2r, with dlarfg / dlarf / dlapy2 and reference BLAS), for fitBeta.
// Matrices are column-major m x n.
// ---------------------------------------------------------------------

fn lp_dlapy2(x: f64, y: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if y.is_nan() {
        return y;
    }
    let (xa, ya) = (x.abs(), y.abs());
    let w = xa.max(ya);
    let z = xa.min(ya);
    if z == 0.0 || w > f64::MAX {
        w
    } else {
        let q = z / w;
        w * (1.0 + q * q).sqrt()
    }
}

/// dlarfg on alpha = a[ia] and x = a[ix..ix+n-1]: returns tau
fn lp_dlarfg(n: usize, a: &mut [f64], ia: usize, ix: usize) -> f64 {
    if n <= 1 {
        return 0.0;
    }
    let xnorm = r_dnrm2((0..n - 1).map(|i| a[ix + i]));
    if xnorm == 0.0 {
        return 0.0;
    }
    let alpha = a[ia];
    let mut beta = -lp_dlapy2(alpha, xnorm).copysign(alpha);
    let safmin = f64::MIN_POSITIVE / (f64::EPSILON * 0.5);
    let mut knt = 0;
    let mut alpha = alpha;
    if beta.abs() < safmin {
        let rsafmn = 1.0 / safmin;
        loop {
            knt += 1;
            for i in 0..n - 1 {
                a[ix + i] *= rsafmn;
            }
            beta *= rsafmn;
            alpha *= rsafmn;
            if !(beta.abs() < safmin && knt < 20) {
                break;
            }
        }
        let xnorm = r_dnrm2((0..n - 1).map(|i| a[ix + i]));
        beta = -lp_dlapy2(alpha, xnorm).copysign(alpha);
    }
    let tau = (beta - alpha) / beta;
    let sc = 1.0 / (alpha - beta);
    for i in 0..n - 1 {
        a[ix + i] *= sc;
    }
    for _ in 0..knt {
        beta *= safmin;
    }
    a[ia] = beta;
    tau
}

/// dlarf('Left', m, n, v = a[iv..], tau, C = a[ic..] with leading dim ld)
fn lp_dlarf_left(m: usize, n: usize, a: &mut [f64], iv: usize, tau: f64, ic: usize, ld: usize) {
    if tau == 0.0 {
        return;
    }
    let mut lastv = m;
    while lastv > 0 && a[iv + lastv - 1] == 0.0 {
        lastv -= 1;
    }
    if lastv == 0 {
        return;
    }
    // iladlc(lastv, n, C)
    let c = |a: &[f64], i: usize, j: usize| a[ic + i + j * ld];
    let lastc = if n == 0 {
        0
    } else if c(a, 0, n - 1) != 0.0 || c(a, lastv - 1, n - 1) != 0.0 {
        n
    } else {
        let mut col = n;
        loop {
            if col == 0 {
                break 0;
            }
            if (0..lastv).any(|i| c(a, i, col - 1) != 0.0) {
                break col;
            }
            col -= 1;
        }
    };
    if lastc == 0 {
        return;
    }
    let mut work = vec![0.0; lastc];
    for j in 0..lastc {
        let mut t = 0.0;
        for i in 0..lastv {
            t += c(a, i, j) * a[iv + i];
        }
        work[j] = t;
    }
    let alpha = -tau;
    for j in 0..lastc {
        if work[j] != 0.0 {
            let t = alpha * work[j];
            for i in 0..lastv {
                let v = a[iv + i];
                a[ic + i + j * ld] += v * t;
            }
        }
    }
}

/// armadillo's qr_econ(Q, R, A) for m > n: (Q column-major m x n, R as rows)
fn lapack_qr_econ(m: usize, n: usize, mut a: Vec<f64>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let k = m.min(n);
    let mut tau = vec![0.0; k];
    // dgeqr2
    for i in 0..k {
        let ia = i + i * m;
        let ix = (i + 1).min(m - 1) + i * m;
        tau[i] = lp_dlarfg(m - i, &mut a, ia, ix);
        if i + 1 < n {
            let aii = a[ia];
            a[ia] = 1.0;
            lp_dlarf_left(m - i, n - i - 1, &mut a, ia, tau[i], i + (i + 1) * m, m);
            a[ia] = aii;
        }
    }
    let r: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| if j >= i { a[i + j * m] } else { 0.0 })
                .collect()
        })
        .collect();
    // dorg2r
    for i in (0..k).rev() {
        let ia = i + i * m;
        if i + 1 < n {
            a[ia] = 1.0;
            lp_dlarf_left(m - i, n - i - 1, &mut a, ia, tau[i], i + (i + 1) * m, m);
        }
        if i + 1 < m {
            let t = -tau[i];
            for l in i + 1..m {
                a[l + i * m] *= t;
            }
        }
        a[ia] = 1.0 - tau[i];
        for l in 0..i {
            a[l + i * m] = 0.0;
        }
    }
    (a, r)
}

/// R's solve(a) for a small square matrix: LAPACK dgesv (LU with partial
/// pivoting, then the two triangular solves of reference dtrsm) on the
/// identity
fn r_solve_inv(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut lu = a.to_vec();
    let mut piv: Vec<usize> = (0..n).collect();
    for c in 0..n {
        let mut p = c;
        let mut best = lu[c][c].abs();
        for r in c + 1..n {
            if lu[r][c].abs() > best {
                best = lu[r][c].abs();
                p = r;
            }
        }
        if p != c {
            lu.swap(c, p);
            piv.swap(c, p);
        }
        let d = lu[c][c];
        if d != 0.0 {
            if d.abs() >= f64::MIN_POSITIVE {
                let rc = 1.0 / d;
                for r in c + 1..n {
                    lu[r][c] *= rc;
                }
            } else {
                for r in c + 1..n {
                    lu[r][c] /= d;
                }
            }
        }
        for r in c + 1..n {
            let l = lu[r][c];
            for j in c + 1..n {
                lu[r][j] += -lu[c][j] * l;
            }
        }
    }
    let mut inv = vec![vec![0.0; n]; n];
    for j in 0..n {
        // the permuted j-th column of the identity
        let mut b: Vec<f64> = (0..n)
            .map(|i| if piv[i] == j { 1.0 } else { 0.0 })
            .collect();
        for k in 0..n {
            if b[k] != 0.0 {
                for i in k + 1..n {
                    b[i] -= b[k] * lu[i][k];
                }
            }
        }
        for k in (0..n).rev() {
            if b[k] != 0.0 {
                b[k] /= lu[k][k];
                for i in 0..k {
                    b[i] -= b[k] * lu[i][k];
                }
            }
        }
        for i in 0..n {
            inv[i][j] = b[i];
        }
    }
    inv
}
