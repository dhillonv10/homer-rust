//! Statistics routines, ported to reproduce HOMER's numerics (statistics.cpp).
//!
//! These intentionally follow the same formulas and evaluation order as HOMER
//! so that log p-values agree to printed precision.

const MAXIT: i32 = 1000;
const EPS: f64 = 3.0e-7;
const FPMIND: f64 = 1.0e-30;

/// Lanczos log-gamma (Numerical Recipes form used by HOMER).
pub fn gammln(xx: f64) -> f64 {
    const COF: [f64; 6] = [
        76.18009172947146,
        -86.50532032941677,
        24.01409824083091,
        -1.231739572450155,
        0.1208650973866179e-2,
        -0.5396239384953e-5,
    ];
    let x = xx;
    let mut y = xx;
    let mut tmp = x + 5.5;
    tmp -= (x + 0.5) * tmp.ln();
    let mut ser = 1.000000000190015;
    for c in COF.iter() {
        y += 1.0;
        ser += c / y;
    }
    -tmp + (2.5066282746310005 * ser / x).ln()
}

pub fn factln(nn: i64) -> f64 {
    if nn <= 1 {
        0.0
    } else {
        gammln(nn as f64 + 1.0)
    }
}

pub fn bicoln(nn: u32, k: u32) -> f64 {
    factln(nn as i64) - factln(k as i64) - factln(nn as i64 - k as i64)
}

fn betacf(a: f64, b: f64, x: f64) -> f64 {
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIND {
        d = FPMIND;
    }
    d = 1.0 / d;
    let mut h = d;
    let mut m = 1;
    while m <= MAXIT {
        let mf = m as f64;
        let m2 = (2 * m) as f64;
        let mut aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIND {
            d = FPMIND;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIND {
            c = FPMIND;
        }
        d = 1.0 / d;
        h *= d * c;
        aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIND {
            d = FPMIND;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIND {
            c = FPMIND;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
        m += 1;
    }
    h
}

pub fn logbetai(a: f64, b: f64, x: f64) -> f64 {
    let bt = gammln(a + b) - gammln(a) - gammln(b) + a * x.ln() + b * (1.0 - x).ln();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt + betacf(a, b, x).ln() - a.ln()
    } else {
        (1.0 - bt.exp() * betacf(b, a, 1.0 - x) / b).ln()
    }
}

/// log P(X >= k) for X ~ Binomial(n, r), with r clamped to [1/N, (N-1)/N].
pub fn logbinomial(n: u32, k: u32, r: f64, big_n: u32) -> f64 {
    let llimit = 1.0 / big_n as f64;
    let hlimit = (big_n as f64 - 1.0) / big_n as f64;
    let mut r = r;
    if r < llimit {
        r = llimit;
    }
    if r > hlimit {
        r = hlimit;
    }
    if k == 0 {
        return 0.0;
    }
    // n-k+1 is evaluated in unsigned arithmetic in HOMER; k <= n in practice.
    logbetai(k as f64, n.wrapping_sub(k).wrapping_add(1) as f64, r)
}

/// log of the upper-tail hypergeometric probability.
pub fn loghypergeo(big_n: u32, n1: u32, n2: u32, n: u32) -> f64 {
    let min_index = if n1 > n2 { n2 } else { n1 } as i64;
    let c3 = bicoln(big_n, n2);
    let mut p_total = 0.0;
    let mut i = n as i64;
    while i <= min_index {
        let c1 = bicoln(n1, i as u32);
        let c2 = factln((big_n - n1) as i64)
            - factln(n2 as i64 - i)
            - factln((big_n - n1) as i64 - (n2 as i64 - i));
        let p = (c2 + c1) - c3;
        if i == n as i64 {
            p_total = p;
        } else {
            p_total += (1.0 + (p - p_total).exp()).ln();
        }
        i += 1;
    }
    p_total
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Scoring {
    Hypergeometric,
    Binomial,
    /// `-stat zscore` (homer2 denovo): a normal approximation, not a log p-value.
    Zscore,
}

/// Enrichment scorer for ZOOPS counts (weighted target / background totals).
#[derive(Clone, Copy, Debug)]
pub struct Scorer {
    pub method: Scoring,
    pub num_targets: u32,
    pub num_background: u32,
}

impl Scorer {
    pub fn new(method: Scoring, num_t: f64, num_b: f64) -> Self {
        Scorer {
            method,
            num_targets: num_t as u32,
            num_background: num_b as u32,
        }
    }

    pub fn score(&self, pv: f64, nv: f64) -> f64 {
        if self.method == Scoring::Zscore {
            return self.zscore(pv, nv);
        }
        let target = pv as u32;
        let bg = nv as u32;
        match self.method {
            Scoring::Hypergeometric => loghypergeo(
                self.num_targets + self.num_background,
                self.num_targets,
                target + bg,
                target,
            ),
            Scoring::Binomial => {
                let ratio = bg as f64 / self.num_background as f64;
                logbinomial(self.num_targets, target, ratio, self.num_background)
            }
            Scoring::Zscore => unreachable!(),
        }
    }

    /// EnrichmentScorer::scoreEnrichmentZscore (on unrounded counts).
    pub fn zscore(&self, pv: f64, nv: f64) -> f64 {
        let bg = if nv < 1.0 { 1.0 } else { nv };
        let n_b = self.num_background as f64;
        let ratio = bg / n_b;
        let mut std = (n_b * ratio * (1.0 - ratio)).sqrt();
        if std < 1.0 {
            std = 1.0;
        }
        let expected = self.num_targets as f64 * ratio;
        -(pv - expected) / std
    }
}

/// log P(X <= k) for X ~ Binomial(n, r) (HOMER's ilogbinomialD).
pub fn ilogbinomial(n: u32, k: u32, r: f64, big_n: u32) -> f64 {
    let llimit = 1.0 / big_n as f64;
    let hlimit = (big_n as f64 - 1.0) / big_n as f64;
    let mut r = r;
    if r < llimit {
        r = llimit;
    }
    if r > hlimit {
        r = hlimit;
    }
    let r = 1.0 - r;
    let k = n.wrapping_sub(k);
    if k == 0 {
        return 0.0;
    }
    logbetai(k as f64, n.wrapping_sub(k).wrapping_add(1) as f64, r)
}
