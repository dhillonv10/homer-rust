//! Numbers as R writes them (write.table, write.csv, as.character):
//! 15 significant digits, then fixed or scientific notation, whichever is
//! narrower (fixed on a tie), as R's formatReal with digits = 15.

pub fn r_num(v: f64) -> String {
    r_num_digits(v, 15)
}

/// a number as R's formatReal writes it with `digits` significant digits
/// (15 for write.table, 7 for print/cat/write with the default options)
pub fn r_num_digits(v: f64, digits: i32) -> String {
    if v.is_nan() {
        return "NaN".into();
    }
    if v.is_infinite() {
        return if v > 0.0 { "Inf".into() } else { "-Inf".into() };
    }
    if v == 0.0 {
        return "0".into();
    }
    // formatReal(x, 1, ...) with R_print.digits = 15
    let (neg, kpower, nsig, widens) = scientific(v, digits);
    let mut left = kpower + 1;
    if widens {
        left -= 1;
    }
    let sleft = neg + if left <= 0 { 1 } else { left };
    let right = nsig - left;
    let mut rgt = right.max(0);
    let mxsl = if left < 0 { 1 + neg } else { sleft };
    if rgt < 0 {
        rgt = 0;
    }
    let wf = mxsl + rgt + (rgt != 0) as i32;
    let e = if left > 100 || left <= -99 { 2 } else { 1 };
    let d = nsig - 1;
    let w = neg + (d > 0) as i32 + d + 4 + e;
    if wf <= w {
        format!("{:.*}", rgt as usize, v)
    } else {
        let m = format!("{:.*e}", d as usize, v);
        let (mm, ee) = m.split_once('e').unwrap();
        let ex: i32 = ee.parse().unwrap();
        format!("{}e{}{:02}", mm, if ex < 0 { '-' } else { '+' }, ex.abs())
    }
}

/// R's scientific() (format.c) on x86_64: the significant digits are found
/// from |x| scaled by a power of ten in long double and rounded to an
/// integer, so they can differ from the shortest decimal representation.
/// Returns (neg, kpower, nsig, roundingwidens).
fn scientific(x: f64, digits: i32) -> (i32, i32, i32, bool) {
    use crate::rmath::Ld;
    let neg = (x < 0.0) as i32;
    let r = x.abs();
    let mut kp = r.log10().floor() as i32 - digits + 1;
    // format.c's long double table is initialised from double literals,
    // so 1e23..1e27 carry the double rounding
    const T: [f64; 28] = [
        1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16,
        1e17, 1e18, 1e19, 1e20, 1e21, 1e22, 1e23, 1e24, 1e25, 1e26, 1e27,
    ];
    let tbl = |k: i32| Ld::from_f64(T[k as usize]);
    let mut r_prec = Ld::from_f64(r);
    if kp.abs() <= 27 {
        if kp > 0 {
            r_prec = r_prec.div(tbl(kp));
        } else if kp < 0 {
            r_prec = r_prec.mul(tbl(-kp));
        }
    } else {
        r_prec = r_prec.div(Ld::pow10(kp));
    }
    if tbl(digits - 1).gt(r_prec) {
        r_prec = r_prec.mul(Ld::from_f64(10.0));
        kp -= 1;
    }
    let mut alpha = r_prec.nearbyint().to_f64();
    let mut nsig = digits;
    for _ in 1..=digits {
        alpha /= 10.0;
        if alpha == alpha.floor() {
            nsig -= 1;
        } else {
            break;
        }
    }
    if nsig == 0 && digits > 0 {
        nsig = 1;
        kp += 1;
    }
    let kpower = kp + digits - 1;
    let rgt = (digits - kpower).clamp(0, 27);
    let fuzz = 0.5 / tbl(rgt).to_f64();
    let widens =
        kpower > 0 && kpower <= 27 && tbl(kpower).sub(Ld::from_f64(fuzz)).gt(Ld::from_f64(r));
    (neg, kpower, nsig, widens)
}

/// R's p.adjust(p, method = "BH"); NA (None) stays NA and is not counted
pub fn p_adjust_bh(p: &[Option<f64>]) -> Vec<Option<f64>> {
    let idx: Vec<usize> = (0..p.len()).filter(|&i| p[i].is_some()).collect();
    let n = idx.len();
    let mut out = vec![None; p.len()];
    if n == 0 {
        return out;
    }
    let vals: Vec<f64> = idx.iter().map(|&i| p[i].unwrap()).collect();
    // o <- order(p, decreasing = TRUE) (stable); cummin(n / i * p[o])
    let mut o: Vec<usize> = (0..n).collect();
    o.sort_by(|&a, &b| {
        vals[b]
            .partial_cmp(&vals[a])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut run = f64::INFINITY;
    for (k, &j) in o.iter().enumerate() {
        let i = (n - k) as f64;
        let q = n as f64 / i * vals[j];
        if q < run {
            run = q;
        }
        out[idx[j]] = Some(run.min(1.0));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn formats_like_r() {
        let cases = [
            (0.0001, "1e-04"),
            (1e5, "1e+05"),
            (123456.7, "123456.7"),
            (0.1, "0.1"),
            (1.0, "1"),
            (0.00012345678, "0.00012345678"),
            (1.0 / 3.0, "0.333333333333333"),
            (2e-16, "2e-16"),
            (1e15, "1e+15"),
            (1e-300, "1e-300"),
            (100000.5, "100000.5"),
            (0.000123, "0.000123"),
            (-2.5, "-2.5"),
        ];
        for (v, s) in cases {
            assert_eq!(r_num(v), s, "{}", v);
        }
    }
}
