//! The one-predictor case of R's locfit (package locfit 1.5-9), as DESeq2's
//! localDispersionFit calls it:
//!
//! ```r
//! fit <- locfit(y ~ x, weights = w)   # alpha=0.7, deg=2, tricube, qgaussian
//! predict(fit, data.frame(x = new))
//! ```
//!
//! Ported from the C sources (lf_nbhd.c, locfit.c, m_max.c, m_jacob.c,
//! m_eigen.c, pcomp.c, procv.c, ev_main.c, ev_atree.c, ev_interp.c) with the
//! same order of floating-point operations: a global weighted quadratic (the
//! "parametric component") centred at the weighted mean of x; local quadratic
//! fits at the vertices of the adaptive tree (ev = rbox(): a cell is split at
//! its midpoint while its length exceeds 0.8 times the smallest bandwidth of
//! its vertices); each fit is one Newton step from the weighted mean, solved
//! with locfit's Jacobi eigen decomposition of the scaled X'WX. Prediction
//! descends the tree to the cell holding the point (or the end cell, beyond
//! the data range), interpolates value and slope of local minus parametric
//! fit with cubic Hermite polynomials (linear outside the range) and adds the
//! parametric component back.

/// nearest-neighbour fraction (alpha)
const NN: f64 = 0.7;
/// rbox() cut
const CUT: f64 = 0.8;
/// maxk
const MK: f64 = 100.0;

pub struct Locfit {
    /// vertex coordinates
    xev: Vec<f64>,
    /// fitted value and slope at each vertex, minus the parametric component
    coef: Vec<[f64; 2]>,
    /// bandwidth at each vertex
    h: Vec<f64>,
    /// the parent vertices of each split vertex (lo < hi); none for 0 and 1
    lohi: Vec<(usize, usize)>,
    /// fitting limits (data range)
    fl: [f64; 2],
    /// parametric component: centre and coefficients
    xbar: f64,
    pc: [f64; 3],
}

struct Data<'a> {
    x: &'a [f64],
    y: &'a [f64],
    w: &'a [f64],
    /// x non-decreasing (locfit then uses its fast 1-d neighbourhood search)
    ord: bool,
}

/// fitfun: the local quadratic basis at x around t (value, or first
/// derivative when deriv)
fn basis(x: f64, t: f64, deriv: bool) -> [f64; 3] {
    let dx = x - t;
    if deriv {
        [0.0, 1.0, 1.0 * dx / 1.0]
    } else {
        let f1 = 1.0 * dx / 1.0;
        [1.0, f1, f1 * dx / 2.0]
    }
}

fn innerprod(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        s += a[i] * b[i];
    }
    s
}

/// eig_dec: Jacobi rotations on the symmetric x (row-major 3x3); returns the
/// rotation matrix, x left with the eigenvalues on its diagonal
fn eig_dec(x: &mut [f64; 9]) -> [f64; 9] {
    const D: usize = 3;
    let mut p = [0.0; 9];
    for i in 0..D {
        p[i * D + i] = 1.0;
    }
    for _ in 0..20 {
        let mut ms = false;
        for i in 0..D {
            for j in i + 1..D {
                if x[i * D + j] * x[i * D + j] > 1.0e-15 * (x[i * D + i] * x[j * D + j]).abs() {
                    let mut c = (x[j * D + j] - x[i * D + i]) / 2.0;
                    let mut s = -x[i * D + j];
                    let r = (c * c + s * s).sqrt();
                    c /= r;
                    s = ((1.0 - c) / 2.0).sqrt() * (2.0 * ((s > 0.0) as i32 as f64) - 1.0);
                    c = ((1.0 + c) / 2.0).sqrt();
                    for k in 0..D {
                        let u = x[i * D + k];
                        let v = x[j * D + k];
                        x[i * D + k] = u * c + v * s;
                        x[j * D + k] = v * c - u * s;
                    }
                    for k in 0..D {
                        let u = x[k * D + i];
                        let v = x[k * D + j];
                        x[k * D + i] = u * c + v * s;
                        x[k * D + j] = v * c - u * s;
                    }
                    x[i * D + j] = 0.0;
                    x[j * D + i] = 0.0;
                    for k in 0..D {
                        let u = p[k * D + i];
                        let v = p[k * D + j];
                        p[k * D + i] = u * c + v * s;
                        p[k * D + j] = v * c - u * s;
                    }
                    ms = true;
                }
            }
        }
        if !ms {
            break;
        }
    }
    p
}

/// jacob_solve with JAC_EIGD: z^{-1} v via the eigen decomposition of the
/// correlation-scaled z; returns the rank
fn jacob_solve(z: &mut [f64; 9], v: &mut [f64; 3]) -> usize {
    const D: usize = 3;
    let mut dg = [0.0; 3];
    for i in 0..D {
        dg[i] = if z[i * (D + 1)] <= 0.0 {
            0.0
        } else {
            1.0 / z[i * (D + 1)].sqrt()
        };
    }
    for i in 0..D {
        for j in 0..D {
            z[i * D + j] *= dg[i] * dg[j];
        }
    }
    let q = eig_dec(z);
    for i in 0..D {
        v[i] *= dg[i];
    }
    // eig_solve
    let mut mx = z[0];
    for i in 1..D {
        if z[i * (D + 1)] > mx {
            mx = z[i * (D + 1)];
        }
    }
    let tol = 1.0e-8 * mx;
    let mut w = [0.0; 3];
    let mut rank = 0;
    for i in 0..D {
        for j in 0..D {
            w[i] += q[j * D + i] * v[j];
        }
    }
    for i in 0..D {
        if z[i * D + i] > tol {
            w[i] /= z[i * (D + 1)];
            rank += 1;
        }
    }
    for i in 0..D {
        v[i] = 0.0;
        for j in 0..D {
            v[i] += q[i * D + j] * w[j];
        }
    }
    for i in 0..D {
        v[i] *= dg[i];
    }
    rank
}

/// locfit() for the quasi-Gaussian family with the identity link: reginit's
/// start, then max_nr's single Newton step (likereg stops the iterations)
fn local_fit(d: &Data, ind: &[usize], kw: &[f64], t: f64) -> Result<[f64; 3], String> {
    let xs: Vec<[f64; 3]> = ind.iter().map(|&i| basis(d.x[i], t, false)).collect();
    let (mut s0, mut s1, mut sb) = (0.0, 0.0, 0.0);
    for (k, &i) in ind.iter().enumerate() {
        s1 += kw[k] * (d.w[i] * d.y[i]);
        s0 += kw[k] * d.w[i];
        sb += kw[k] * d.w[i] * 0.0;
    }
    if s0 == 0.0 {
        return Err("locfit: no points with non-zero weight".into());
    }
    let coef = [(s1 - sb) / s0, 0.0, 0.0];
    // likereg at the start
    let mut lk = 0.0;
    let mut f1 = [0.0; 3];
    let mut z = [0.0; 9];
    for (k, &i) in ind.iter().enumerate() {
        let x = &xs[k];
        let th = 0.0 + innerprod(&coef, x);
        let r = d.y[i] - th;
        let ww = kw[k];
        let pw = d.w[i];
        lk += ww * (-pw * r * r / 2.0);
        for j in 0..3 {
            f1[j] += x[j] * ww * (pw * r);
        }
        let c = ww * pw;
        for a in 0..3 {
            for b in 0..3 {
                z[a * 3 + b] += c * x[a] * x[b];
            }
        }
    }
    let rank = jacob_solve(&mut z, &mut f1);
    let mut delta = f1;
    if rank == 0 {
        delta[0] = -lk / f1[0];
    }
    Ok([
        coef[0] + 1.0 * delta[0],
        coef[1] + 1.0 * delta[1],
        coef[2] + 1.0 * delta[2],
    ])
}

/// nbhd: bandwidth (k-th smallest distance) and tricube weights of the data
/// in the neighbourhood of v, in locfit's order
fn nbhd(d: &Data, v: f64, k: usize) -> (Vec<usize>, Vec<f64>, f64) {
    let n = d.x.len();
    let w_of = |di: f64, h: f64| -> f64 {
        if h == 0.0 {
            return if di == 0.0 { 1.0 } else { 0.0 };
        }
        let u = (di / h).abs();
        if u > 1.0 {
            return 0.0;
        }
        let u = 1.0 - u * u * u;
        u * u * u
    };
    let mut ind = Vec::new();
    let mut wt = Vec::new();
    if k <= n && d.ord {
        // nbhd1: ordered data
        let xd = d.x;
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
        let mut h = if k > 0 {
            let (mut l, mut r) = (z as usize, z as usize);
            if l == 0 {
                r = k - 1;
            }
            if r == n - 1 {
                l = n - k;
            }
            while r - l < k - 1 {
                if (x - xd[l - 1]) < (xd[r + 1] - x) {
                    l -= 1;
                } else {
                    r += 1;
                }
                if l == 0 {
                    r = k - 1;
                }
                if r == n - 1 {
                    l = n - k;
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
            let di = (x - xd[i as usize]) / 1.0;
            let w = w_of(di, h);
            if w > 0.0 {
                ind.push(i as usize);
                wt.push(w);
            } else {
                break;
            }
            i -= 1;
        }
        for i in (z + 1) as usize..n {
            let di = (xd[i] - x) / 1.0;
            let w = w_of(di, h);
            if w > 0.0 {
                ind.push(i);
                wt.push(w);
            } else {
                break;
            }
        }
        return (ind, wt, h);
    }
    let di: Vec<f64> = d.x.iter().map(|&x| ((x - v) / 1.0).abs()).collect();
    let h = if k == 0 {
        0.0
    } else if k < n {
        let mut s = di.clone();
        s.sort_by(|a, b| a.partial_cmp(b).unwrap());
        s[k - 1]
    } else {
        let mut m: f64 = 0.0;
        for &x in &di {
            m = m.max(x);
        }
        m * ((k as f64 / n as f64).ln() / 1.0).exp()
    };
    let h = h.max(0.0);
    for i in 0..n {
        let w = w_of(di[i], h);
        if w > 0.0 {
            ind.push(i);
            wt.push(w);
        }
    }
    (ind, wt, h)
}

fn hermite(x: f64, z: f64) -> [f64; 4] {
    if z == 0.0 {
        return [1.0, 0.0, 0.0, 0.0];
    }
    let h = x / z;
    if h < 0.0 {
        return [1.0, 0.0, h, 0.0];
    }
    if h > 1.0 {
        return [0.0, 1.0, 0.0, h - 1.0];
    }
    let p1 = h * h * (3.0 - 2.0 * h);
    [1.0 - p1, p1, h * (1.0 - h) * (1.0 - h), h * h * (h - 1.0)]
}

impl Locfit {
    /// locfit(y ~ x, weights = w) with the defaults
    pub fn fit(x: &[f64], y: &[f64], w: &[f64]) -> Result<Locfit, String> {
        let n = x.len();
        if n == 0 {
            return Err("fewer than one row in the data".into());
        }
        let ord = (1..n).all(|i| x[i] >= x[i - 1]);
        let d = Data { x, y, w, ord };
        // compparcomp: the global fit at the weighted mean
        let (mut sw, mut xbar) = (0.0, 0.0);
        for i in 0..n {
            sw += w[i];
            xbar += x[i] * w[i];
        }
        xbar /= sw;
        let all: Vec<usize> = (0..n).collect();
        let pc = local_fit(&d, &all, &vec![1.0; n], xbar)?;
        let mut mn = x[0];
        let mut mx = x[0];
        for &v in &x[1..] {
            mx = mx.max(v);
            mn = mn.min(v);
        }
        let mut lf = Locfit {
            xev: Vec::new(),
            coef: Vec::new(),
            h: Vec::new(),
            lohi: Vec::new(),
            fl: [mn, mx],
            xbar,
            pc,
        };
        // atree_guessnv
        let a0 = if NN > 1.0 { 1.0 } else { 1.0 / NN };
        let cu = CUT.min(1.0);
        let nvm = ((MK / 100.0) * (((5.0 * a0 / cu + 1.0) * 2.0) as i64) as f64) as usize;
        let k = (n as f64 * NN + 1e-12) as usize;
        lf.vertex(&d, mn, k, (0, 0))?;
        lf.vertex(&d, mx, k, (0, 0))?;
        lf.grow(&d, k, nvm, [0, 1], mn, mx)?;
        Ok(lf)
    }

    /// procv: the local fit at v, less the parametric component
    fn vertex(&mut self, d: &Data, v: f64, k: usize, lohi: (usize, usize)) -> Result<(), String> {
        let (ind, kw, h) = nbhd(d, v, k);
        let cf = local_fit(d, &ind, &kw, v)?;
        let mut c = [cf[0], cf[1]];
        c[0] -= innerprod(&self.pc, &basis(v, self.xbar, false));
        c[1] -= innerprod(&self.pc, &basis(v, self.xbar, true));
        self.xev.push(v);
        self.coef.push(c);
        self.h.push(h);
        self.lohi.push(lohi);
        Ok(())
    }

    /// atree_split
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
        CUT < score
    }

    /// atree_grow (in one dimension the split vertices are never pseudo
    /// vertices: a cell is split only when longer than cut * min h)
    fn grow(
        &mut self,
        d: &Data,
        k: usize,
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
            return Err("newsplit: out of vertex space".into());
        }
        let mid = (self.xev[i0] + self.xev[i1]) / 2.0;
        self.vertex(d, mid, k, (i0, i1))?;
        let nv = self.xev.len() - 1;
        self.grow(d, k, nvm, [ce[0], nv], ll, (ur + ll) / 2.0)?;
        self.grow(d, k, nvm, [nv, ce[1]], (ll + ur) / 2.0, ur)
    }

    fn findpt(&self, a: usize, b: usize) -> usize {
        let (i0, i1) = (a.min(b), a.max(b));
        (i1 + 1..self.xev.len())
            .find(|&i| self.lohi[i] == (i0, i1))
            .expect("locfit tree")
    }

    /// predict(fit, x): atree_int plus the parametric component
    pub fn predict(&self, x: f64) -> f64 {
        let mut ce = [0usize, 1usize];
        loop {
            let (ll, ur) = (self.xev[ce[0]], self.xev[ce[1]]);
            if !self.split(ce, ll, ur) {
                break;
            }
            let h = ur - ll;
            let nv = self.findpt(ce[0], ce[1]);
            if (2.0 * (x - ll)) < h {
                ce[1] = nv;
            } else {
                ce[0] = nv;
            }
        }
        let (ll, ur) = (self.xev[ce[0]], self.xev[ce[1]]);
        let mut phi = hermite(x - ll, ur - ll);
        phi[2] *= ur - ll;
        phi[3] *= ur - ll;
        let (v0, v1) = (self.coef[ce[0]], self.coef[ce[1]]);
        let f = phi[0] * v0[0] + phi[1] * v1[0] + phi[2] * v0[1] + phi[3] * v1[1];
        f + innerprod(&self.pc, &basis(x, self.xbar, false))
    }
}

#[cfg(test)]
mod tests {
    use super::Locfit;

    /// deterministic pseudo-random numbers in (0, 1)
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        }
    }

    /// datasets: (x, y, w, prediction points)
    fn datasets() -> Vec<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
        let mut out = Vec::new();
        let mut g = Lcg(12345);
        for (case, &n) in [30usize, 200, 1000, 57, 400, 12, 2000, 150]
            .iter()
            .enumerate()
        {
            let mut x: Vec<f64> = (0..n).map(|_| 1.6 + 9.0 * g.next().powi(2)).collect();
            if case % 3 == 1 {
                // sorted x: locfit's fast neighbourhood search
                x.sort_by(|a, b| a.partial_cmp(b).unwrap());
            }
            if case == 4 {
                // ties
                for v in x.iter_mut() {
                    *v = (*v * 4.0).round() / 4.0;
                }
            }
            let y: Vec<f64> = x
                .iter()
                .map(|&v| {
                    (0.05 + 2.0 / v.exp()).ln() + 0.6 * (g.next() - 0.5) + 0.3 * (v * 1.7).sin()
                })
                .collect();
            let w: Vec<f64> = x.iter().map(|&v| v.exp() * (0.5 + g.next())).collect();
            let (mn, mx) = x
                .iter()
                .fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
            let mut p: Vec<f64> = (0..=60)
                .map(|i| mn - 3.0 + (mx - mn + 8.0) * i as f64 / 60.0)
                .collect();
            p.extend(x.iter().take(40));
            p.push(mn);
            p.push(mx);
            out.push((x, y, w, p));
        }
        out
    }

    fn fmt(v: &[f64]) -> String {
        v.iter()
            .map(|x| format!("{:e}", x))
            .collect::<Vec<_>>()
            .join(",")
    }

    /// a fixed case, with R's values (inside and outside the data range)
    #[test]
    fn locfit_fixed() {
        let x = [2.1, 5.3, 3.3, 8.0, 4.4, 6.1, 2.9, 7.2, 9.5, 3.8, 5.9, 6.6];
        let y: Vec<f64> = x.iter().map(|&v: &f64| v.sin() + v / 5.0).collect();
        let w = [3.0, 1.0, 4.0, 1.0, 5.0, 9.0, 2.0, 6.0, 5.0, 3.0, 5.0, 8.0];
        let fit = Locfit::fit(&x, &y, &w).unwrap();
        let want = [
            3.2149943281469473,
            1.3217700373867385,
            0.064309784297815864,
            0.99218715616039332,
            1.8320757490713864,
            -0.44744150626363144,
        ];
        for (&q, &e) in [0.0, 2.1, 4.0, 6.05, 9.5, 12.0].iter().zip(&want) {
            let got = fit.predict(q);
            assert!((got - e).abs() <= 1e-12 * e.abs(), "{} {} {}", q, got, e);
        }
    }

    /// predictions against R's locfit when R and locfit are installed
    #[test]
    fn locfit_matches_r() {
        let Some(r) = crate::deseq2::find_r() else {
            eprintln!("R not found; skipped");
            return;
        };
        let sets = datasets();
        let mut script = String::from("suppressMessages(library(locfit))\noptions(digits=17)\n");
        for (x, y, w, p) in &sets {
            script.push_str(&format!(
                "d <- data.frame(x=c({}), y=c({}))\nwt <- c({})\nfit <- locfit(y ~ x, data=d, weights=wt)\ncat(sprintf('%.17g', predict(fit, data.frame(x=c({})))), '\\n')\n",
                fmt(x),
                fmt(y),
                fmt(w),
                fmt(p)
            ));
        }
        let dir = std::env::temp_dir().join(format!("homer-rs-locfit-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = dir.join("t.R");
        std::fs::write(&f, script).unwrap();
        let out = std::process::Command::new(&r)
            .args(["--no-save", "--slave", "-f", f.to_str().unwrap()])
            .output()
            .unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let text = String::from_utf8_lossy(&out.stdout);
        if !out.status.success() || text.lines().count() < sets.len() {
            eprintln!("R locfit unavailable; skipped");
            return;
        }
        let mut worst: f64 = 0.0;
        for ((x, y, w, p), line) in sets.iter().zip(text.lines()) {
            let fit = Locfit::fit(x, y, w).unwrap();
            let want: Vec<f64> = line
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            assert_eq!(want.len(), p.len());
            let mut case: f64 = 0.0;
            for (&q, &e) in p.iter().zip(&want) {
                let got = fit.predict(q);
                let rel = (got - e).abs() / e.abs().max(1e-300);
                case = case.max(rel);
            }
            eprintln!(
                "n={} vertices={} max rel diff {:e}",
                x.len(),
                fit.xev.len(),
                case
            );
            worst = worst.max(case);
        }
        eprintln!("locfit against R: max rel diff {:e}", worst);
        assert!(worst < 1e-9, "max rel diff {}", worst);
    }
}
