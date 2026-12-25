//! DESeq2's variance-stabilizing transformations, as HOMER calls them from
//! analyzeRepeats.pl and annotatePeaks.pl (`-vst`, `-rlog`):
//!
//! ```r
//! dds <- DESeqDataSetFromMatrix(countData, colData, design=~Treatment, tidy=TRUE)
//! norm <- vst(dds, blind=TRUE)   # or rlog(dds, blind=TRUE)
//! ```
//!
//! Ported from DESeq2 1.42 (R/core.R, R/vst.R, R/rlog.R, R/fitNbinomGLMs.R,
//! src/DESeq2.cpp): median-ratio size factors, gene-wise dispersions (the
//! Armijo line search of fitDisp, with the grid search for rows that do not
//! converge), the parametric dispersion trend (R's glm with Gamma(identity)),
//! the closed-form parametric VST, and rlog's ridge-penalized negative
//! binomial GLM. Where DESeq2 would take a branch that is not ported here
//! (the local-regression trend when the parametric fit fails, optim for
//! unstable rows), `Unported` is returned and the caller runs R instead.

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

unsafe extern "C" {
    fn lgamma_r(x: f64, sign: *mut i32) -> f64;
}

fn lgamma(x: f64) -> f64 {
    let mut s = 0i32;
    unsafe { lgamma_r(x, &mut s) }
}

fn digamma(mut x: f64) -> f64 {
    let mut r = 0.0;
    while x < 10.0 {
        r -= 1.0 / x;
        x += 1.0;
    }
    let f = 1.0 / (x * x);
    let t = f
        * (-1.0 / 12.0
            + f * (1.0 / 120.0
                + f * (-1.0 / 252.0
                    + f * (1.0 / 240.0
                        + f * (-1.0 / 132.0 + f * (691.0 / 32760.0 + f * (-1.0 / 12.0)))))));
    r + x.ln() - 0.5 / x + t
}

fn trigamma(mut x: f64) -> f64 {
    let mut r = 0.0;
    while x < 10.0 {
        r += 1.0 / (x * x);
        x += 1.0;
    }
    let f = 1.0 / (x * x);
    let t = 1.0 / x
        + f / 2.0
        + f / x
            * (1.0 / 6.0
                + f * (-1.0 / 30.0
                    + f * (1.0 / 42.0
                        + f * (-1.0 / 30.0
                            + f * (5.0 / 66.0 + f * (-691.0 / 2730.0 + f * (7.0 / 6.0)))))));
    r + t
}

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
        .map(|r| r.iter().map(|v| v.ln()).sum::<f64>() / m as f64)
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

/// R's mean(x) is a two-pass sum
fn r_mean(v: &[f64]) -> f64 {
    let n = v.len() as f64;
    let m = v.iter().sum::<f64>() / n;
    if m.is_finite() {
        m + v.iter().map(|x| x - m).sum::<f64>() / n
    } else {
        m
    }
}

fn row_var(v: &[f64], mean: f64) -> f64 {
    v.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (v.len() as f64 - 1.0)
}

/// log posterior of log(alpha) and its derivatives for an intercept-only
/// design (DESeq2.cpp, with the Cox-Reid term of a 1x1 X'WX and no prior)
fn log_post(a: f64, y: &[f64], mu: &[f64]) -> f64 {
    let alpha = a.exp();
    let b: f64 = mu.iter().map(|m| 1.0 / (1.0 / m + alpha)).sum();
    let cr = -0.5 * b.ln();
    let an = 1.0 / alpha;
    let lg = lgamma(an);
    let ll: f64 = y
        .iter()
        .zip(mu)
        .map(|(y, m)| lgamma(y + an) - lg - y * (m + an).ln() - an * (1.0 + m * alpha).ln())
        .sum();
    ll + cr
}

fn dlog_post(a: f64, y: &[f64], mu: &[f64]) -> f64 {
    let alpha = a.exp();
    let b: f64 = mu.iter().map(|m| 1.0 / (1.0 / m + alpha)).sum();
    let db: f64 = mu.iter().map(|m| -1.0 / (1.0 / m + alpha).powi(2)).sum();
    let cr = -0.5 * db / b;
    let an = 1.0 / alpha;
    let an2 = 1.0 / (alpha * alpha);
    let dg = digamma(an);
    let s: f64 = y
        .iter()
        .zip(mu)
        .map(|(y, m)| {
            dg + (1.0 + m * alpha).ln() - m * alpha / (1.0 + m * alpha) - digamma(y + an)
                + y / (m + an)
        })
        .sum();
    (an2 * s + cr) * alpha
}

fn d2log_post(a: f64, y: &[f64], mu: &[f64]) -> f64 {
    let alpha = a.exp();
    let b: f64 = mu.iter().map(|m| 1.0 / (1.0 / m + alpha)).sum();
    let db: f64 = mu.iter().map(|m| -1.0 / (1.0 / m + alpha).powi(2)).sum();
    let d2b: f64 = mu.iter().map(|m| 2.0 / (1.0 / m + alpha).powi(3)).sum();
    let cr = 0.5 * (db / b).powi(2) - 0.5 * d2b / b;
    let an = 1.0 / alpha;
    let an2 = 1.0 / (alpha * alpha);
    let (dg, tg) = (digamma(an), trigamma(an));
    let mut s1 = 0.0;
    let mut s2 = 0.0;
    for (y, m) in y.iter().zip(mu) {
        s1 += dg + (1.0 + m * alpha).ln() - m * alpha / (1.0 + m * alpha) - digamma(y + an)
            + y / (m + an);
        s2 += -an2 * tg
            + m * m * alpha / (1.0 + m * alpha).powi(2)
            + an2 * trigamma(y + an)
            + an2 * y / (m + an).powi(2);
    }
    let ll = -2.0 / alpha.powi(3) * s1 + an2 * s2;
    (ll + cr) * alpha * alpha + dlog_post(a, y, mu)
}

/// fitDisp: returns (log alpha, iterations, initial lp, last lp)
fn fit_disp(y: &[f64], mu: &[f64], log_alpha: f64) -> (f64, usize, f64, f64) {
    let (kappa_0, tol, maxit, epsilon) = (1.0, 1e-6, 100usize, 1e-4);
    let min_log_alpha = (MIN_DISP / 10.0).ln();
    let mut a = log_alpha;
    let mut lp = log_post(a, y, mu);
    let mut dlp = dlog_post(a, y, mu);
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
        let theta = -log_post(a + kappa * dlp, y, mu);
        let theta_hat = -lp - kappa * epsilon * dlp * dlp;
        if theta <= theta_hat {
            accept += 1;
            a += kappa * dlp;
            let lpnew = log_post(a, y, mu);
            let change = lpnew - lp;
            if change < tol {
                lp = lpnew;
                break;
            }
            if a < min_log_alpha {
                break;
            }
            lp = lpnew;
            dlp = dlog_post(a, y, mu);
            kappa = (kappa * 1.1).min(kappa_0);
            if accept % 5 == 0 {
                kappa /= 2.0;
            }
        } else {
            kappa /= 2.0;
        }
    }
    let _ = d2log_post; // DESeq2 records it; not used for the transformations
    (a, iter, initial, lp)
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

/// fitDispGrid (two passes of a 20-point grid on log alpha)
fn fit_disp_grid(y: &[f64], mu: &[f64], m: usize) -> f64 {
    let grid = r_seq(MIN_DISP.ln(), (10f64.max(m as f64)).ln(), 20);
    let best = |g: &[f64]| -> f64 {
        let mut bi = 0;
        let mut bv = f64::NEG_INFINITY;
        for (i, &a) in g.iter().enumerate() {
            let v = log_post(a, y, mu);
            if v > bv {
                bv = v;
                bi = i;
            }
        }
        g[bi]
    };
    let delta = grid[1] - grid[0];
    let a_hat = best(&grid);
    // arma::linspace
    let n = grid.len();
    let (lo, hi) = (a_hat - delta, a_hat + delta);
    let step = (hi - lo) / (n - 1) as f64;
    let fine: Vec<f64> = (0..n)
        .map(|i| if i == n - 1 { hi } else { lo + i as f64 * step })
        .collect();
    best(&fine).exp()
}

struct Data {
    /// counts of the rows that are not all zero
    y: Vec<Vec<f64>>,
    norm: Vec<Vec<f64>>,
    base_mean: Vec<f64>,
    base_var: Vec<f64>,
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
        let base_mean: Vec<f64> = norm
            .iter()
            .map(|r| r.iter().sum::<f64>() / m as f64)
            .collect();
        let base_var: Vec<f64> = norm
            .iter()
            .zip(&base_mean)
            .map(|(r, &mu)| row_var(r, mu))
            .collect();
        let inv: Vec<f64> = sf.iter().map(|s| 1.0 / s).collect();
        Data {
            y,
            norm,
            base_mean,
            base_var,
            m,
            xim: r_mean(&inv),
        }
    }
}

/// estimateDispersionsGeneEst for the intercept-only design
fn gene_dispersions(d: &Data, sf: &[f64]) -> Vec<f64> {
    let m = d.m;
    let max_disp = 10f64.max(m as f64);
    d.y.iter()
        .enumerate()
        .map(|(i, y)| {
            let mean = d.base_mean[i];
            // roughDispEstimate: the linear-model mean is the row mean
            let mu1 = mean.max(1.0);
            let rough = (d.norm[i]
                .iter()
                .map(|v| ((v - mu1) * (v - mu1) - mu1) / (mu1 * mu1))
                .sum::<f64>()
                / (m as f64 - 1.0))
                .max(0.0);
            let moments = (d.base_var[i] - d.xim * mean) / (mean * mean);
            let init = rough.min(moments).max(MIN_DISP).min(max_disp);
            // linearModelMuNormalized
            let mu: Vec<f64> = sf.iter().map(|s| (mean * s).max(0.5)).collect();
            let (la, iter, initial, last) = fit_disp(y, &mu, init.ln());
            let mut disp = la.exp().min(max_disp);
            if last < initial + initial.abs() / 1e6 {
                disp = init;
            }
            let conv = iter < 100 && iter != 1;
            if !conv && disp > MIN_DISP * 10.0 {
                disp = fit_disp_grid(y, &mu, m);
            }
            disp.max(MIN_DISP).min(max_disp)
        })
        .collect()
}

/// Householder least squares for a small dense problem: minimizes |Ax - b|
fn lstsq(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = a.len();
    let p = a[0].len();
    let mut q: Vec<Vec<f64>> = a.to_vec();
    let mut z = b.to_vec();
    for k in 0..p {
        let norm = (k..n).map(|i| q[i][k] * q[i][k]).sum::<f64>().sqrt();
        if norm == 0.0 {
            return None;
        }
        let alpha = if q[k][k] > 0.0 { -norm } else { norm };
        let mut v: Vec<f64> = (k..n).map(|i| q[i][k]).collect();
        v[0] -= alpha;
        let vn: f64 = v.iter().map(|x| x * x).sum();
        if vn == 0.0 {
            continue;
        }
        for j in k..p {
            let s: f64 = (k..n).map(|i| v[i - k] * q[i][j]).sum::<f64>() * 2.0 / vn;
            for i in k..n {
                q[i][j] -= s * v[i - k];
            }
        }
        let s: f64 = (k..n).map(|i| v[i - k] * z[i]).sum::<f64>() * 2.0 / vn;
        for i in k..n {
            z[i] -= s * v[i - k];
        }
    }
    let mut x = vec![0.0; p];
    for k in (0..p).rev() {
        let s: f64 = (k + 1..p).map(|j| q[k][j] * x[j]).sum();
        if q[k][k] == 0.0 {
            return None;
        }
        x[k] = (z[k] - s) / q[k][k];
    }
    Some(x)
}

/// glm(disps ~ I(1/means), family=Gamma(link="identity"), start=coefs):
/// R's glm.fit IRLS; returns (coefficients, converged)
fn gamma_glm(y: &[f64], xm: &[f64], start: [f64; 2]) -> Result<([f64; 2], bool), String> {
    let dev_of = |mu: &[f64]| -> f64 {
        y.iter()
            .zip(mu)
            .map(|(y, m)| -2.0 * ((if *y == 0.0 { 1.0 } else { y / m }).ln() - (y - m) / m))
            .sum()
    };
    let eta_of = |c: &[f64; 2]| -> Vec<f64> { xm.iter().map(|x| c[0] + c[1] * x).collect() };
    let mut start = start;
    let mut coefold = start;
    let mut eta = eta_of(&start);
    let mut mu = eta.clone();
    let mut devold = dev_of(&mu);
    let mut conv = false;
    for _ in 0..25 {
        let w: Vec<f64> = mu.iter().map(|m| (1.0 / (m * m)).sqrt()).collect();
        let a: Vec<Vec<f64>> = xm.iter().zip(&w).map(|(x, w)| vec![*w, x * w]).collect();
        let z: Vec<f64> = eta
            .iter()
            .zip(y)
            .zip(&mu)
            .zip(&w)
            .map(|(((e, y), m), w)| (e + (y - m)) * w)
            .collect();
        let c = lstsq(&a, &z).ok_or("singular fit")?;
        if c.iter().any(|v| !v.is_finite()) {
            break;
        }
        start = [c[0], c[1]];
        eta = eta_of(&start);
        mu = eta.clone();
        let mut dev = dev_of(&mu);
        let mut ii = 0;
        while !dev.is_finite() {
            ii += 1;
            if ii > 25 {
                return Err("inner loop 1; cannot correct step size".into());
            }
            start = [(start[0] + coefold[0]) / 2.0, (start[1] + coefold[1]) / 2.0];
            eta = eta_of(&start);
            mu = eta.clone();
            dev = dev_of(&mu);
        }
        let mut ii = 0;
        while !mu.iter().all(|m| m.is_finite() && *m > 0.0) {
            ii += 1;
            if ii > 25 {
                return Err("inner loop 2; cannot correct step size".into());
            }
            start = [(start[0] + coefold[0]) / 2.0, (start[1] + coefold[1]) / 2.0];
            eta = eta_of(&start);
            mu = eta.clone();
            dev = dev_of(&mu);
        }
        if (dev - devold).abs() / (0.1 + dev.abs()) < 1e-8 {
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

fn trend(d: &Data, sf: &[f64], rows: &[usize]) -> Result<[f64; 2], Failure> {
    let sub = Data::new(rows.iter().map(|&i| d.y[i].clone()).collect(), sf);
    let disp = gene_dispersions(&sub, sf);
    let use_fit: Vec<usize> = (0..disp.len())
        .filter(|&i| disp[i] > 100.0 * MIN_DISP)
        .collect();
    if use_fit.is_empty() {
        return Err(Failure::Error(
            "all gene-wise dispersion estimates are within 2 orders of magnitude from the minimum value".into(),
        ));
    }
    let means: Vec<f64> = use_fit.iter().map(|&i| sub.base_mean[i]).collect();
    let ds: Vec<f64> = use_fit.iter().map(|&i| disp[i]).collect();
    parametric_fit(&means, &ds).map_err(|e| {
        Failure::Unported(format!(
            "the parametric dispersion trend failed ({}); DESeq2 then uses a local regression (locfit)",
            e
        ))
    })
}

/// vst(dds, blind=TRUE) or rlog(dds, blind=TRUE) on a count matrix (rows of
/// samples); all-zero rows give rlog 0, as DESeq2.
pub fn transform(counts: &[Vec<f64>], method: Method) -> Result<Vec<Vec<f64>>, Failure> {
    let m = counts.first().map(|r| r.len()).unwrap_or(0);
    if m < 2 {
        return Err(Failure::Error("too few samples".into()));
    }
    let sf = size_factors(counts, m)?;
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
            let [a, b] = trend(&all, &sf, &picks)?;
            Ok(all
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
                .collect())
        }
        Method::Rlog => {
            let [a, b] = trend(&all, &sf, &nz)?;
            let rows: Vec<Vec<f64>> = nz.iter().map(|&i| counts[i].clone()).collect();
            let d = Data::new(rows, &sf);
            let fit: Vec<f64> = d.base_mean.iter().map(|q| a + b / q).collect();
            let out_nz = rlog_data(&d, &sf, &fit)?;
            let mut out = vec![vec![0.0; m]; counts.len()];
            for (k, &i) in nz.iter().enumerate() {
                out[i] = out_nz[k].clone();
            }
            Ok(out)
        }
    }
}

/// Hmisc.wtd.quantile(x, weights, p, normwt=TRUE) for one probability
fn wtd_quantile(x: &[f64], w: &[f64], p: f64) -> f64 {
    let n0 = x.len() as f64;
    let sw: f64 = w.iter().sum();
    let mut idx: Vec<usize> = (0..x.len()).collect();
    idx.sort_by(|&a, &b| x[a].partial_cmp(&x[b]).unwrap());
    let ws: Vec<f64> = idx.iter().map(|&i| w[i] * n0 / sw).collect();
    let xs: Vec<f64> = idx.iter().map(|&i| x[i]).collect();
    let (vals, wts): (Vec<f64>, Vec<f64>) = if xs.windows(2).any(|v| v[0] == v[1]) {
        // tapply(weights, x, sum): grouped by as.character(x), which keeps
        // 15 significant digits, and x read back from those names
        let mut order: Vec<String> = Vec::new();
        let mut sums: HashMap<String, f64> = HashMap::new();
        for (v, w) in xs.iter().zip(&ws) {
            let k = crate::annotate::perl_fmt(*v);
            if !sums.contains_key(&k) {
                order.push(k.clone());
            }
            *sums.entry(k).or_insert(0.0) += w;
        }
        (
            order.iter().map(|k| k.parse::<f64>().unwrap()).collect(),
            order.iter().map(|k| sums[k]).collect(),
        )
    } else {
        (xs, ws)
    };
    let n: f64 = wts.iter().sum();
    let order = 1.0 + (n - 1.0) * p;
    let low = order.floor().max(1.0);
    let high = (low + 1.0).min(n);
    let frac = order % 1.0;
    let mut cum = Vec::with_capacity(wts.len());
    let mut s = 0.0;
    for w in &wts {
        s += w;
        cum.push(s);
    }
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
const QNORM_975: f64 = 1.959963984540054;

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
    for i in 0..d.y.len() {
        let y = &d.y[i];
        let alpha = disp_fit[i];
        let mut beta = vec![0.0; p];
        beta[0] = d.base_mean[i].ln();
        let mu_of = |beta: &[f64]| -> Vec<f64> {
            (0..m)
                .map(|j| (sf[j] * (beta[0] + beta[j + 1]).exp()).max(0.5))
                .collect()
        };
        let mut mu = mu_of(&beta);
        let mut dev_old = 0.0;
        for t in 0..100 {
            let w: Vec<f64> = mu.iter().map(|m| m / (1.0 + alpha * m)).collect();
            let mut a: Vec<Vec<f64>> = Vec::with_capacity(m + p);
            let mut b: Vec<f64> = Vec::with_capacity(m + p);
            for j in 0..m {
                let sw = w[j].sqrt();
                a.push(x[j].iter().map(|v| v * sw).collect());
                let z = (mu[j] / sf[j]).ln() + (y[j] - mu[j]) / mu[j];
                b.push(z * sw);
            }
            for k in 0..p {
                let mut r = vec![0.0; p];
                r[k] = lambda[k].sqrt();
                a.push(r);
                b.push(0.0);
            }
            let Some(nb) = lstsq(&a, &b) else {
                return Err(Failure::Unported(
                    "singular rlog fit (DESeq2 uses optim)".into(),
                ));
            };
            beta = nb;
            if beta.iter().any(|v| v.abs() > 30.0) {
                break;
            }
            mu = mu_of(&beta);
            let size = 1.0 / alpha;
            let dev: f64 = y
                .iter()
                .zip(&mu)
                .map(|(&y, &m)| {
                    -2.0 * (lgamma(y + size) - lgamma(size) - lgamma(y + 1.0)
                        + size * (size / (size + m)).ln()
                        + if y > 0.0 {
                            y * (m / (size + m)).ln()
                        } else {
                            0.0
                        })
                })
                .sum();
            let conv = (dev - dev_old).abs() / (dev.abs() + 0.1);
            if conv.is_nan() {
                break;
            }
            if t > 0 && conv < 1e-4 {
                break;
            }
            dev_old = dev;
        }
        if beta.iter().any(|v| !v.is_finite()) {
            return Err(Failure::Unported(
                "unstable rlog fit (DESeq2 uses optim)".into(),
            ));
        }
        let l2e = std::f64::consts::LOG2_E;
        out.push((0..m).map(|j| l2e * beta[0] + l2e * beta[j + 1]).collect());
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

/// `homer-rs deseq2 <vst|rlog> <counts.txt>`: the transformation on a table
/// of counts (first column ids, header line), printed as R's write.table
/// would (used to check homer-rs against R and DESeq2)
pub fn deseq2_cmd(args: &[String]) {
    if args.len() < 2 {
        eprintln!("usage: homer-rs deseq2 <vst|rlog> <counts.txt> [-R <R>]");
        std::process::exit(1);
    }
    let method = if args[0] == "rlog" {
        Method::Rlog
    } else {
        Method::Vst
    };
    let text = std::fs::read_to_string(&args[1]).unwrap_or_else(|e| {
        eprintln!("{}: {}", args[1], e);
        std::process::exit(1)
    });
    let mut ids = Vec::new();
    let mut counts = Vec::new();
    for line in text.lines().skip(1) {
        let mut f = line.split('\t');
        ids.push(f.next().unwrap_or("").to_string());
        counts.push(
            f.map(|v| v.parse::<f64>().unwrap_or(0.0))
                .collect::<Vec<f64>>(),
        );
    }
    let r_path = args
        .iter()
        .position(|a| a == "-R")
        .and_then(|i| args.get(i + 1));
    let rows: Option<Vec<Vec<String>>> = match r_path {
        Some(r) => transform_with_r(r, &ids, &counts, method),
        None => transform_or_r(&ids, &counts, method),
    };
    let Some(rows) = rows else {
        eprintln!("DESeq2 failed");
        std::process::exit(2)
    };
    for (id, r) in ids.iter().zip(rows) {
        println!("{}\t{}", id, r.join("\t"));
    }
}
