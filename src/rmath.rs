//! R's nmath routines (R 4.3.3, src/nmath) needed by the limma and edgeR
//! engines, ported with the same order of floating-point operations so that
//! the results agree with R to the last bit wherever the C library's exp/log
//! agree: gamma/lgamma, stirlerr, bd0/ebd0, dbinom_raw, dnbinom_mu,
//! dpois_raw, pnorm/qnorm, pgamma/qgamma, pbeta (TOMS 708 bratio), pt, qt,
//! pf, pchisq, digamma/trigamma/psigamma (Amos' dpsifn), plus R's
//! long-double sums (emulated with a compensated double-double sum).

#![allow(clippy::excessive_precision, clippy::many_single_char_names)]
#![allow(dead_code)]

use std::f64::consts::{LN_2, PI};

pub const DBL_EPSILON: f64 = f64::EPSILON;
pub const DBL_MIN: f64 = f64::MIN_POSITIVE;
pub const DBL_MAX: f64 = f64::MAX;
const M_LN_SQRT_2PI: f64 = 0.918938533204672741780329736406;
const M_LN_SQRT_PID2: f64 = 0.225791352644727432363097614947;
const M_2PI: f64 = 6.283185307179586476925286766559;
const M_LN_2PI: f64 = 1.837877066409345483560659472811;
const M_1_SQRT_2PI: f64 = 0.398942280401432677939946059934;
const M_SQRT_32: f64 = 5.656854249492380195206754896838;
const M_SQRT_PI: f64 = 1.772453850905516027298167483341;
const M_SQRT2: f64 = std::f64::consts::SQRT_2;
const M_PI_2: f64 = std::f64::consts::FRAC_PI_2;
const M_1_PI: f64 = std::f64::consts::FRAC_1_PI;

// ---------------------------------------------------------------- helpers

/// An x87 80-bit long double (64-bit mantissa, round to nearest even),
/// emulated exactly in integer arithmetic: R's sum(), mean(), colSums(),
/// rowSums() and rowMeans() accumulate in LDOUBLE on x86_64.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ld {
    neg: bool,
    /// value = man * 2^exp; man has its top bit set, or is 0 for zero
    exp: i32,
    man: u64,
    /// non-finite values are carried as a plain f64
    special: Option<f64>,
}

impl Ld {
    pub const ZERO: Ld = Ld {
        neg: false,
        exp: 0,
        man: 0,
        special: None,
    };
    pub fn from_f64(x: f64) -> Ld {
        if !x.is_finite() {
            return Ld {
                special: Some(x),
                ..Ld::ZERO
            };
        }
        if x == 0.0 {
            return Ld {
                neg: x.is_sign_negative(),
                ..Ld::ZERO
            };
        }
        let bits = x.to_bits();
        let neg = bits >> 63 == 1;
        let be = ((bits >> 52) & 0x7ff) as i32;
        let frac = bits & ((1u64 << 52) - 1);
        let (m, e) = if be == 0 {
            (frac, -1074)
        } else {
            (frac | (1u64 << 52), be - 1075)
        };
        let lz = m.leading_zeros();
        Ld {
            neg,
            exp: e - lz as i32,
            man: m << lz,
            special: None,
        }
    }
    /// round a 128-bit magnitude (value = m * 2^e) to 64 bits
    fn round128(neg: bool, m: u128, e: i32) -> Ld {
        if m == 0 {
            return Ld { neg, ..Ld::ZERO };
        }
        let lz = m.leading_zeros() as i32;
        // bring the top bit to bit 127
        let m = m << lz;
        let e = e - lz;
        let hi = (m >> 64) as u64;
        let lo = m as u64;
        let half = 1u64 << 63;
        let mut man = hi;
        let mut exp = e + 64;
        if lo > half || (lo == half && (hi & 1) == 1) {
            let (r, of) = man.overflowing_add(1);
            if of {
                man = 1u64 << 63;
                exp += 1;
            } else {
                man = r;
            }
        }
        Ld {
            neg,
            exp,
            man,
            special: None,
        }
    }
    pub fn add(self, o: Ld) -> Ld {
        if self.special.is_some() || o.special.is_some() {
            return Ld::from_f64(self.to_f64() + o.to_f64());
        }
        if o.man == 0 {
            if self.man == 0 {
                return Ld::from_f64(self.to_f64() + o.to_f64());
            }
            return self;
        }
        if self.man == 0 {
            return o;
        }
        let (a, b) = if self.exp > o.exp || (self.exp == o.exp && self.man >= o.man) {
            (self, o)
        } else {
            (o, self)
        };
        // a has the larger magnitude
        let big = (a.man as u128) << 62;
        let shift = (a.exp - b.exp) as u32;
        let bm = (b.man as u128) << 62;
        let (small, sticky) = if shift >= 127 {
            (0u128, true)
        } else {
            let s = bm >> shift;
            (s, (s << shift) != bm)
        };
        let small = small | sticky as u128;
        let e = a.exp - 62;
        if a.neg == b.neg {
            Ld::round128(a.neg, big + small, e)
        } else {
            let r = big - small;
            if r == 0 {
                return Ld::ZERO;
            }
            Ld::round128(a.neg, r, e)
        }
    }
    pub fn neg(self) -> Ld {
        if let Some(v) = self.special {
            return Ld::from_f64(-v);
        }
        Ld {
            neg: !self.neg,
            ..self
        }
    }
    pub fn sub(self, o: Ld) -> Ld {
        self.add(o.neg())
    }
    pub fn div(self, o: Ld) -> Ld {
        if self.special.is_some() || o.special.is_some() || o.man == 0 || self.man == 0 {
            return Ld::from_f64(self.to_f64() / o.to_f64());
        }
        let num = (self.man as u128) << 64;
        let q = num / o.man as u128;
        let r = num % o.man as u128;
        // q has 64 or 65 significant bits: 8 more quotient bits and a
        // sticky bit for the rounding
        let r8 = r << 8;
        let q2 = (q << 8) | (r8 / o.man as u128);
        let q3 = (q2 << 1) | ((r8 % o.man as u128) != 0) as u128;
        Ld::round128(self.neg != o.neg, q3, self.exp - o.exp - 64 - 9)
    }
    pub fn mul(self, o: Ld) -> Ld {
        if self.special.is_some() || o.special.is_some() || o.man == 0 || self.man == 0 {
            return Ld::from_f64(self.to_f64() * o.to_f64());
        }
        let m = (self.man as u128) * (o.man as u128);
        Ld::round128(self.neg != o.neg, m, self.exp + o.exp)
    }
    pub fn gt(self, o: Ld) -> bool {
        self.sub(o).to_f64() > 0.0
    }
    /// round to an integer, ties to even (nearbyintl)
    pub fn nearbyint(self) -> Ld {
        if self.special.is_some() || self.man == 0 || self.exp >= 0 {
            return self;
        }
        let sh = (-self.exp) as u32;
        if sh > 64 {
            return Ld {
                neg: self.neg,
                ..Ld::ZERO
            };
        }
        let m = self.man as u128;
        let int = m >> sh;
        let rem = m - (int << sh);
        let half = 1u128 << (sh - 1);
        let int = if rem > half || (rem == half && int & 1 == 1) {
            int + 1
        } else {
            int
        };
        Ld::round128(self.neg, int, 0)
    }
    /// 10^k correctly rounded to a long double (exact for 0 <= k <= 27);
    /// stands in for glibc's powl(10, k)
    pub fn pow10(k: i32) -> Ld {
        use std::collections::HashMap;
        use std::sync::{Mutex, OnceLock};
        static CACHE: OnceLock<Mutex<HashMap<i32, Ld>>> = OnceLock::new();
        if (0..=27).contains(&k) {
            let mut v = 1u128;
            for _ in 0..k {
                v *= 10;
            }
            return Ld::round128(false, v, 0);
        }
        let c = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
        if let Some(v) = c.lock().unwrap().get(&k) {
            return *v;
        }
        // big integer 10^|k| in base 2^32 (little endian)
        let n = k.unsigned_abs();
        let mut d: Vec<u64> = vec![1];
        for _ in 0..n {
            let mut carry = 0u64;
            for limb in d.iter_mut() {
                let t = *limb * 10 + carry;
                *limb = t & 0xffff_ffff;
                carry = t >> 32;
            }
            if carry > 0 {
                d.push(carry);
            }
        }
        let bitlen = |v: &[u64]| -> u32 {
            let top = *v.last().unwrap();
            (v.len() as u32 - 1) * 32 + (64 - top.leading_zeros())
        };
        let bl = bitlen(&d);
        let res = if k > 0 {
            // top 100 bits plus a sticky bit
            let sh = bl.saturating_sub(100);
            let mut m: u128 = 0;
            let mut sticky = false;
            for b in (0..bl).rev() {
                let bit = (d[(b / 32) as usize] >> (b % 32)) & 1;
                if b >= sh {
                    m = (m << 1) | bit as u128;
                } else if bit == 1 {
                    sticky = true;
                }
            }
            Ld::round128(false, (m << 1) | sticky as u128, sh as i32 - 1)
        } else {
            // 2^s / 10^n by binary long division, s = bitlen + 68
            let s = bl + 68;
            let mut r: Vec<u64> = vec![0; d.len() + 1];
            let mut q: u128 = 0;
            let ge = |a: &[u64], b: &[u64]| -> bool {
                for i in (0..a.len()).rev() {
                    let bi = if i < b.len() { b[i] } else { 0 };
                    if a[i] != bi {
                        return a[i] > bi;
                    }
                }
                true
            };
            for step in 0..=s {
                // r = 2r + (step == 0)
                let mut carry = if step == 0 { 1u64 } else { 0 };
                for limb in r.iter_mut() {
                    let t = (*limb << 1) | carry;
                    *limb = t & 0xffff_ffff;
                    carry = t >> 32;
                }
                let bit = if ge(&r, &d) {
                    let mut borrow = 0i64;
                    for i in 0..r.len() {
                        let di = if i < d.len() { d[i] as i64 } else { 0 };
                        let mut t = r[i] as i64 - di - borrow;
                        if t < 0 {
                            t += 1 << 32;
                            borrow = 1;
                        } else {
                            borrow = 0;
                        }
                        r[i] = t as u64;
                    }
                    1
                } else {
                    0
                };
                q = (q << 1) | bit;
            }
            let sticky = r.iter().any(|&l| l != 0);
            Ld::round128(false, (q << 1) | sticky as u128, -(s as i32) - 1)
        };
        c.lock().unwrap().insert(k, res);
        res
    }
    pub fn to_f64(self) -> f64 {
        if let Some(v) = self.special {
            return v;
        }
        if self.man == 0 {
            return if self.neg { -0.0 } else { 0.0 };
        }
        // round to 53 bits (normal range only; R's values are never subnormal)
        let lo = self.man & 0x7ff;
        let mut m = self.man >> 11;
        let mut e = self.exp + 11;
        if lo > 0x400 || (lo == 0x400 && (m & 1) == 1) {
            m += 1;
            if m == 1u64 << 53 {
                m >>= 1;
                e += 1;
            }
        }
        let v = ldexp(m as f64, e);
        if self.neg { -v } else { v }
    }
}

/// long double accumulator
#[derive(Clone, Copy)]
pub struct LSum {
    s: Ld,
}
impl Default for LSum {
    fn default() -> Self {
        LSum::new()
    }
}
impl LSum {
    pub fn new() -> Self {
        LSum { s: Ld::ZERO }
    }
    #[inline]
    pub fn add(&mut self, x: f64) {
        self.s = self.s.add(Ld::from_f64(x));
    }
    pub fn get(&self) -> f64 {
        self.s.to_f64()
    }
    pub fn ld(&self) -> Ld {
        self.s
    }
    /// (double)(s / n) with the division in long double
    pub fn div(&self, n: f64) -> f64 {
        self.s.div(Ld::from_f64(n)).to_f64()
    }
}
#[inline]
fn split(a: f64) -> (f64, f64) {
    let c = 134217729.0 * a;
    let hi = c - (c - a);
    (hi, a - hi)
}
#[inline]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    let e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    (p, e)
}

/// R_strtod5(str, dec = '.', NA, exact = FALSE): R's own decimal parser,
/// which accumulates the digits in long double (not correctly rounded);
/// read.delim/type.convert read numbers with it. None when nothing parses.
pub fn r_strtod(s: &str, na: bool) -> Option<f64> {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && (b[i] as char).is_ascii_whitespace() {
        i += 1;
    }
    let rest = &s[i..];
    if na && rest.starts_with("NA") {
        return Some(f64::NAN);
    }
    let mut sign = 1.0;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        if b[i] == b'-' {
            sign = -1.0;
        }
        i += 1;
    }
    let rest = s[i..].to_ascii_lowercase();
    if rest.starts_with("nan") {
        return Some(f64::NAN);
    }
    if rest.starts_with("inf") {
        return Some(sign * f64::INFINITY);
    }
    let ten = Ld::from_f64(10.0);
    let mut ans = Ld::ZERO;
    let mut ndigits = 0i32;
    let mut expn = 0i32;
    if rest.len() > 2 && rest.starts_with("0x") {
        // hexadecimal: not used by HOMER's files; fall back on Rust
        return None;
    }
    // the long double accumulation is exact while the integer fits in 64
    // bits, so it is done in u64 until then
    let mut acc: u64 = 0;
    let mut exact = true;
    let digit = |ans: &mut Ld, d: u8, exact: &mut bool, acc: &mut u64| {
        if *exact {
            match acc.checked_mul(10).and_then(|v| v.checked_add(d as u64)) {
                Some(v) => {
                    *acc = v;
                    return;
                }
                None => {
                    *exact = false;
                    *ans = Ld::round128(false, *acc as u128, 0);
                }
            }
        }
        *ans = ten.mul(*ans).add(Ld::from_f64(d as f64));
    };
    while i < b.len() && b[i].is_ascii_digit() {
        digit(&mut ans, b[i] - b'0', &mut exact, &mut acc);
        i += 1;
        ndigits += 1;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            digit(&mut ans, b[i] - b'0', &mut exact, &mut acc);
            i += 1;
            ndigits += 1;
            expn -= 1;
        }
    }
    if exact {
        ans = Ld::round128(false, acc as u128, 0);
    }
    if ndigits == 0 {
        return None;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        i += 1;
        let mut es = 1;
        if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
            if b[i] == b'-' {
                es = -1;
            }
            i += 1;
        }
        let mut n = 0i32;
        while i < b.len() && b[i].is_ascii_digit() {
            n = if n < 9999 {
                n * 10 + (b[i] - b'0') as i32
            } else {
                n
            };
            i += 1;
        }
        expn += es * n;
    }
    if i != b.len() {
        // trailing garbage: type.convert would keep the column as text
        if !s[i..].trim().is_empty() {
            return None;
        }
    }
    if expn + ndigits < -300 {
        for _ in 0..ndigits {
            ans = ans.div(ten);
        }
        expn += ndigits;
    }
    let mut p10 = ten;
    let mut fac = Ld::from_f64(1.0);
    if expn < -307 {
        let mut n = -expn;
        while n != 0 {
            if n & 1 == 1 {
                fac = fac.div(p10);
            }
            n >>= 1;
            p10 = p10.mul(p10);
        }
        ans = ans.mul(fac);
    } else if expn < 0 {
        let mut n = -expn;
        while n != 0 {
            if n & 1 == 1 {
                fac = fac.mul(p10);
            }
            n >>= 1;
            p10 = p10.mul(p10);
        }
        ans = ans.div(fac);
    } else if ans.man != 0 {
        let mut n = expn;
        while n != 0 {
            if n & 1 == 1 {
                fac = fac.mul(p10);
            }
            n >>= 1;
            p10 = p10.mul(p10);
        }
        ans = ans.mul(fac);
    }
    let v = ans.to_f64();
    if v > DBL_MAX {
        return Some(sign * f64::INFINITY);
    }
    Some(sign * v)
}

/// R's sum(x) (long double accumulation)
pub fn rsum(x: &[f64]) -> f64 {
    let mut s = LSum::new();
    for &v in x {
        s.add(v);
    }
    s.get()
}

/// R's mean(x): long double sum / n, then one correction pass
pub fn rmean(x: &[f64]) -> f64 {
    let n = Ld::from_f64(x.len() as f64);
    let mut s = LSum::new();
    for &v in x {
        s.add(v);
    }
    if !s.get().is_finite() {
        // R retries with x/n terms; not needed for finite data
        let mut s2 = LSum::new();
        for &v in x {
            s2.add(v / x.len() as f64);
        }
        return s2.get();
    }
    let m = s.ld().div(n);
    let mut t = Ld::ZERO;
    for &v in x {
        t = t.add(Ld::from_f64(v).sub(m));
    }
    m.add(t.div(n)).to_f64()
}

#[inline]
pub fn fmax2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y { y } else { x }
}
#[inline]
pub fn fmin2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y { x } else { y }
}
#[inline]
fn ldexp(x: f64, e: i32) -> f64 {
    if e > 1000 {
        x * 2f64.powi(1000) * 2f64.powi(e - 1000)
    } else if e < -1000 {
        x * 2f64.powi(-1000) * 2f64.powi(e + 1000)
    } else {
        x * 2f64.powi(e)
    }
}
fn frexp(x: f64) -> (f64, i32) {
    if x == 0.0 || !x.is_finite() {
        return (x, 0);
    }
    let bits = x.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i32;
    if exp == 0 {
        // subnormal
        let (m, e) = frexp(x * 2f64.powi(54));
        return (m, e - 54);
    }
    let e = exp - 1022;
    let m = f64::from_bits((bits & !(0x7ffu64 << 52)) | (1022u64 << 52));
    (m, e)
}
#[inline]
fn r_forceint(x: f64) -> f64 {
    x.round_ties_even()
}
#[inline]
fn r_nonint(x: f64) -> bool {
    (x - r_forceint(x)).abs() > 1e-7 * fmax2(1.0, x.abs())
}
#[inline]
fn r_d_exp(x: f64, lg: bool) -> f64 {
    if lg { x } else { x.exp() }
}
#[inline]
fn r_d0(lg: bool) -> f64 {
    if lg { f64::NEG_INFINITY } else { 0.0 }
}
#[inline]
fn r_d1(lg: bool) -> f64 {
    if lg { 0.0 } else { 1.0 }
}
#[inline]
fn r_dt0(lt: bool, lg: bool) -> f64 {
    if lt { r_d0(lg) } else { r_d1(lg) }
}
#[inline]
fn r_dt1(lt: bool, lg: bool) -> f64 {
    if lt { r_d1(lg) } else { r_d0(lg) }
}
#[inline]
fn r_log1_exp(x: f64) -> f64 {
    if x > -LN_2 {
        (-x.exp_m1()).ln()
    } else {
        (-x.exp()).ln_1p()
    }
}
#[inline]
fn r_d_lval(p: f64, lt: bool) -> f64 {
    if lt { p } else { 0.5 - p + 0.5 }
}
#[inline]
fn r_d_cval(p: f64, lt: bool) -> f64 {
    if lt { 0.5 - p + 0.5 } else { p }
}
#[inline]
fn r_dt_qiv(p: f64, lt: bool, lg: bool) -> f64 {
    if lg {
        if lt { p.exp() } else { -p.exp_m1() }
    } else {
        r_d_lval(p, lt)
    }
}
#[inline]
fn r_dt_civ(p: f64, lt: bool, lg: bool) -> f64 {
    if lg {
        if lt { -p.exp_m1() } else { p.exp() }
    } else {
        r_d_cval(p, lt)
    }
}
#[inline]
fn r_d_log(p: f64, lg: bool) -> f64 {
    if lg { p } else { p.ln() }
}
#[inline]
fn r_d_lexp(x: f64, lg: bool) -> f64 {
    if lg { r_log1_exp(x) } else { (-x).ln_1p() }
}
#[inline]
fn r_dt_log(p: f64, lt: bool, lg: bool) -> f64 {
    if lt { r_d_log(p, lg) } else { r_d_lexp(p, lg) }
}
#[inline]
fn r_dt_clog(p: f64, lt: bool, lg: bool) -> f64 {
    if lt { r_d_lexp(p, lg) } else { r_d_log(p, lg) }
}

// ---------------------------------------------------------------- gamma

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

fn sinpi(x: f64) -> f64 {
    if !x.is_finite() {
        return f64::NAN;
    }
    let mut x = x % 2.0;
    if x <= -1.0 {
        x += 2.0;
    } else if x > 1.0 {
        x -= 2.0;
    }
    if x == 0.0 || x == 1.0 {
        return 0.0;
    }
    if x == 0.5 {
        return 1.0;
    }
    if x == -0.5 {
        return -1.0;
    }
    (PI * x).sin()
}

fn tanpi(x: f64) -> f64 {
    if !x.is_finite() {
        return f64::NAN;
    }
    let mut x = x % 1.0;
    if x <= -0.5 {
        x += 1.0;
    } else if x > 0.5 {
        x -= 1.0;
    }
    if x == 0.0 {
        0.0
    } else if x == 0.5 {
        f64::NAN
    } else if x == 0.25 {
        1.0
    } else if x == -0.25 {
        -1.0
    } else {
        (PI * x).tan()
    }
}

pub fn gammafn(x: f64) -> f64 {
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
    const XMIN: f64 = -170.5674972726612;
    const XMAX: f64 = 171.61447887182298;
    const XSML: f64 = 2.2474362225598545e-308;
    if x.is_nan() {
        return x;
    }
    if x == 0.0 || (x < 0.0 && x == x.round()) {
        return f64::NAN;
    }
    let mut y = x.abs();
    if y <= 10.0 {
        let mut n = x as i32;
        if x < 0.0 {
            n -= 1;
        }
        y = x - n as f64;
        n -= 1;
        let mut value = chebyshev_eval(y * 2.0 - 1.0, &GAMCS, 22) + 0.9375;
        if n == 0 {
            return value;
        }
        if n < 0 {
            if y < XSML {
                return if x > 0.0 {
                    f64::INFINITY
                } else {
                    f64::NEG_INFINITY
                };
            }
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
    } else {
        if x > XMAX {
            return f64::INFINITY;
        }
        if x < XMIN {
            return 0.0;
        }
        let value;
        if y <= 50.0 && y == (y as i32) as f64 {
            let mut v = 1.0;
            let mut i = 2;
            while (i as f64) < y {
                v *= i as f64;
                i += 1;
            }
            value = v;
        } else {
            let corr = if 2.0 * y == ((2.0 * y) as i32) as f64 {
                stirlerr(y)
            } else {
                lgammacor(y)
            };
            value = ((y - 0.5) * y.ln() - y + M_LN_SQRT_2PI + corr).exp();
        }
        if x > 0.0 {
            return value;
        }
        let sinpiy = sinpi(y);
        if sinpiy == 0.0 {
            return f64::INFINITY;
        }
        -PI / (y * sinpiy * value)
    }
}

pub fn lgammafn(x: f64) -> f64 {
    const XMAX: f64 = 2.5327372760800758e+305;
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
        return gammafn(x).abs().ln();
    }
    if y > XMAX {
        return f64::INFINITY;
    }
    if x > 0.0 {
        if x > 1e17 {
            return x * (x.ln() - 1.0);
        } else if x > 4934720.0 {
            return M_LN_SQRT_2PI + (x - 0.5) * x.ln() - x;
        } else {
            return M_LN_SQRT_2PI + (x - 0.5) * x.ln() - x + lgammacor(x);
        }
    }
    let sinpiy = sinpi(y).abs();
    if sinpiy == 0.0 {
        return f64::NAN;
    }
    M_LN_SQRT_PID2 + (x - 0.5) * y.ln() - x - sinpiy.ln() - lgammacor(y)
}

unsafe extern "C" {
    fn lgamma_r(x: f64, sign: *mut i32) -> f64;
}
/// the C library's lgamma (what edgeR's C++ code calls)
pub fn c_lgamma(x: f64) -> f64 {
    let mut s = 0i32;
    unsafe { lgamma_r(x, &mut s) }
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
        if nn == (nn as i32) as f64 {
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
        if s.abs() < DBL_MIN {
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

static BD0_SCALE: [[f64; 4]; 129] = [
    [
        0.6931471824645996,
        -1.9046542121259336e-09,
        -8.78318373858934e-17,
        3.061840738529369e-24,
    ],
    [
        0.6853040456771851,
        -4.2578264469739224e-08,
        -1.1723105396588968e-15,
        6.20339263720161e-23,
    ],
    [
        0.6773988008499146,
        2.274189014883632e-08,
        1.4411920431605914e-15,
        7.046384546650164e-23,
    ],
    [
        0.6699305772781372,
        -4.8293856025338755e-08,
        -8.664795531738382e-16,
        7.049557660755325e-24,
    ],
    [
        0.6624060869216919,
        -4.791602492559832e-08,
        -2.161508226230938e-15,
        7.092968360825275e-23,
    ],
    [
        0.6548244953155518,
        6.237715233226027e-09,
        1.1806699607549086e-16,
        6.660323533535123e-25,
    ],
    [
        0.6471850872039795,
        -4.220866856030625e-08,
        -1.3817589176253094e-15,
        -1.1159932395766606e-23,
    ],
    [
        0.6400018930435181,
        -4.979170142860312e-08,
        4.887013763907625e-16,
        1.6847465694533583e-23,
    ],
    [
        0.6327667236328125,
        -5.406177194799966e-08,
        -2.7224545250006775e-15,
        -2.9070780223955397e-23,
    ],
    [
        0.6249561309814453,
        3.285935434860221e-08,
        1.201672936775467e-16,
        -8.668233185091897e-24,
    ],
    [
        0.6181373596191406,
        -6.406189467789147e-11,
        3.550580962335878e-18,
        -3.623679406748965e-25,
    ],
    [
        0.6107416152954102,
        4.229853800552519e-08,
        1.548143293520366e-15,
        -5.446353118719766e-23,
    ],
    [
        0.6032907962799072,
        5.515817491641428e-08,
        2.1193636784238266e-15,
        1.247109826410663e-22,
    ],
    [
        0.5963221788406372,
        3.28135385530004e-09,
        -1.4033469816541837e-16,
        5.544061982643074e-24,
    ],
    [
        0.5893045663833618,
        4.307998580088679e-08,
        -3.2446651600595306e-15,
        -2.569782398567476e-23,
    ],
    [
        0.5822374820709229,
        -3.983067387025585e-08,
        2.9387905513776885e-15,
        1.6124430498687833e-22,
    ],
    [
        0.5751199722290039,
        2.242384056216906e-09,
        -2.204516403537114e-17,
        4.078543753751354e-25,
    ],
    [
        0.5685046911239624,
        4.422870603093543e-08,
        2.7879957109977287e-16,
        -9.741708794029408e-24,
    ],
    [
        0.5618454217910767,
        2.147161382026752e-08,
        1.3374919170106156e-15,
        -2.326922260336506e-23,
    ],
    [
        0.554580807685852,
        4.57783499996367e-09,
        2.633145912141026e-16,
        2.070995903387998e-23,
    ],
    [
        0.5478278398513794,
        -7.667999568639061e-09,
        6.199095327775322e-16,
        6.341979011056023e-24,
    ],
    [
        0.5410289764404297,
        -3.7302321231891256e-08,
        -3.3801781496424835e-15,
        1.4469198371142414e-22,
    ],
    [
        0.5347557067871094,
        4.382891916066001e-08,
        -8.601820749692393e-16,
        -8.775950563978016e-24,
    ],
    [
        0.5278670787811279,
        1.0839714903454478e-08,
        -4.480281248130319e-16,
        3.8840996084516777e-23,
    ],
    [
        0.5215104818344116,
        4.2031594205127476e-08,
        1.211009992711288e-15,
        -2.3206744819671555e-23,
    ],
    [
        0.5145297050476074,
        -1.2322940889930578e-08,
        2.820084495413274e-16,
        1.880026562185923e-23,
    ],
    [
        0.5080875158309937,
        -1.2297126872340414e-08,
        -4.295835588700959e-16,
        -1.8036626177499945e-23,
    ],
    [
        0.5016034841537476,
        5.9145378372704727e-08,
        1.2728561033550608e-15,
        -5.824094430019416e-23,
    ],
    [
        0.4950772523880005,
        1.4409851090135817e-08,
        -6.381910184083422e-17,
        -3.500509376717118e-25,
    ],
    [
        0.48910707235336304,
        2.745798610703787e-08,
        -1.4470418644525664e-15,
        4.211866896949939e-23,
    ],
    [
        0.4824984669685364,
        1.762245460668055e-08,
        4.128675224747099e-16,
        2.6082691866392177e-23,
    ],
    [
        0.4764525294303894,
        -1.2470243504481004e-08,
        -9.162193924794196e-17,
        3.765782542240376e-24,
    ],
    [
        0.469759464263916,
        -5.450353945946063e-09,
        -4.304846960468561e-16,
        2.074710343707083e-25,
    ],
    [
        0.46363574266433716,
        -1.7013046527125653e-09,
        7.601622738878589e-18,
        -2.0415879231895994e-25,
    ],
    [
        0.4574742913246155,
        6.943684516258486e-10,
        -2.5461310777374286e-17,
        5.5412533419976475e-25,
    ],
    [
        0.4512746334075928,
        1.0731865174307131e-08,
        6.374000219845047e-16,
        3.901547318408994e-23,
    ],
    [
        0.44503629207611084,
        2.8650656958006948e-08,
        -9.155352545558342e-16,
        -4.7365878254772817e-23,
    ],
    [
        0.43938833475112915,
        2.6186132373595683e-08,
        1.3619601577579505e-15,
        -5.2672794844240613e-23,
    ],
    [
        0.4330751895904541,
        1.9065733880552216e-08,
        1.014319201479946e-15,
        1.0145670737413337e-22,
    ],
    [
        0.42735910415649414,
        -1.141359362577532e-08,
        1.3242044582274781e-16,
        -1.0240055893684678e-23,
    ],
    [
        0.42096930742263794,
        -1.2778508917676845e-08,
        6.143525731270704e-16,
        1.419242178938019e-23,
    ],
    [
        0.4151833653450012,
        -7.767916088141646e-09,
        5.955443124124071e-16,
        2.732668133771502e-23,
    ],
    [
        0.4093637466430664,
        1.8807551072086426e-09,
        1.9153331349462894e-16,
        -5.6208063158075e-24,
    ],
    [
        0.40351009368896484,
        -2.0416603518924603e-08,
        -2.93405013148838e-16,
        1.894346911970581e-24,
    ],
    [
        0.39762192964553833,
        1.0016001361634608e-09,
        2.2863242352463633e-17,
        9.458133611770764e-25,
    ],
    [
        0.3916988968849182,
        1.545909711353488e-08,
        1.0962823446210085e-15,
        3.108302239821126e-23,
    ],
    [
        0.3864043951034546,
        -2.076412375373593e-09,
        1.5073464810114547e-16,
        7.412449454375094e-24,
    ],
    [
        0.38041436672210693,
        -8.244395388601333e-09,
        1.4866224964678982e-16,
        -3.927292740683968e-24,
    ],
    [
        0.3743882179260254,
        9.158529934438775e-09,
        5.656919067358501e-16,
        3.4213474905617904e-23,
    ],
    [
        0.36900103092193604,
        -2.2253590969967263e-08,
        6.231405399548338e-16,
        -2.1564751355837555e-23,
    ],
    [
        0.36358463764190674,
        -2.6778728567933285e-08,
        -9.943908455716573e-16,
        -4.704929732945495e-24,
    ],
    [
        0.35745590925216675,
        -2.033036139437172e-08,
        -1.5794492077344114e-15,
        6.318678032068057e-23,
    ],
    [
        0.3519763946533203,
        2.850385882879891e-08,
        -9.566434575519799e-16,
        -6.409595040255684e-24,
    ],
    [
        0.3464667797088623,
        -1.236265312343221e-08,
        -6.003368248279719e-16,
        -2.860901497105794e-24,
    ],
    [
        0.3409265875816345,
        -6.110413286464222e-10,
        1.7467136243918857e-17,
        1.9962587429804357e-25,
    ],
    [
        0.3353555202484131,
        2.167272583619706e-08,
        -1.0918773497788125e-15,
        -3.047574780704126e-23,
    ],
    [
        0.33045530319213867,
        -1.608884048209802e-08,
        -3.833435008838916e-16,
        -7.683741875124221e-24,
    ],
    [
        0.3248254060745239,
        2.801670362373443e-08,
        -2.0725720961098414e-16,
        1.3160777896524739e-23,
    ],
    [
        0.3191636800765991,
        2.6222629401218e-08,
        -1.3995222573204161e-15,
        8.599883909680833e-23,
    ],
    [
        0.31418323516845703,
        2.6826626253750874e-08,
        -9.792556373536439e-16,
        2.2954960929108544e-23,
    ],
    [
        0.3084607720375061,
        1.368350943664609e-08,
        5.591995050742643e-16,
        -1.1938701403427125e-23,
    ],
    [
        0.3034266233444214,
        -8.629042369534545e-09,
        -5.222554219259392e-16,
        3.228770766379237e-23,
    ],
    [
        0.2983669638633728,
        8.688424202318856e-09,
        2.764116793423446e-16,
        -1.0171858868428321e-23,
    ],
    [
        0.29255300760269165,
        -4.91631446664087e-09,
        2.562284723960507e-16,
        -2.6341575505102177e-23,
    ],
    [
        0.28743791580200195,
        -1.3782395669181824e-08,
        7.29039351877645e-16,
        -4.431977943282236e-24,
    ],
    [
        0.28229647874832153,
        2.3770866164340987e-08,
        6.449228392264254e-16,
        3.417536976845211e-23,
    ],
    [
        0.27712851762771606,
        1.4733029018998423e-08,
        6.793364114448283e-16,
        3.593898034032222e-24,
    ],
    [
        0.27193373441696167,
        -1.8933320689029642e-08,
        7.77939410955583e-16,
        2.591972424742619e-23,
    ],
    [
        0.2667117714881897,
        1.4300387263244119e-11,
        -7.458876800955772e-19,
        4.247418782257993e-26,
    ],
    [
        0.2622140049934387,
        7.802219315067305e-09,
        5.022431038767539e-16,
        -2.4063174816868367e-23,
    ],
    [
        0.25694090127944946,
        2.9618050234603288e-08,
        7.279528203645545e-16,
        2.638556081145549e-23,
    ],
    [
        0.2516399025917053,
        -6.44787778725231e-09,
        4.122028133693521e-16,
        7.427559296153698e-24,
    ],
    [
        0.2470736801624298,
        -1.9981829524340355e-09,
        -1.0909757890855787e-16,
        6.236552089808213e-24,
    ],
    [
        0.24171993136405945,
        5.523085988556886e-09,
        -2.686547633696265e-16,
        -2.764495989170092e-24,
    ],
    [
        0.23710808157920837,
        1.0085374313462125e-08,
        -4.775626813761317e-16,
        2.330620598032363e-23,
    ],
    [
        0.231700599193573,
        -1.3946383603524737e-08,
        1.0970921279709183e-17,
        3.229909378627549e-25,
    ],
    [
        0.22704219818115234,
        -6.451284839670279e-09,
        -4.2529947798112047e-16,
        -1.0260254677162862e-23,
    ],
    [
        0.2223619818687439,
        1.4110645096820917e-08,
        6.025568981827254e-16,
        1.9385180739531644e-23,
    ],
    [
        0.21765980124473572,
        -8.286782815503102e-09,
        5.232363919579781e-16,
        5.078443538654066e-23,
    ],
    [
        0.21214580535888672,
        -8.254218641923217e-09,
        3.255553133321774e-16,
        1.571430013634162e-23,
    ],
    [
        0.20739519596099854,
        -1.6149279691290985e-09,
        2.1131592679643073e-17,
        1.4275617427027514e-24,
    ],
    [
        0.20262190699577332,
        8.597639933327628e-09,
        -3.3804619056798137e-16,
        2.5623235609364303e-24,
    ],
    [
        0.19782572984695435,
        1.348296585490516e-08,
        -3.2024568730231384e-16,
        -2.5712252251631252e-23,
    ],
    [
        0.1930064558982849,
        9.956859781112826e-10,
        9.001674563844606e-17,
        -3.754797654135173e-24,
    ],
    [
        0.1889725625514984,
        4.2415360113068346e-09,
        3.8086815297465933e-16,
        -2.1147402916208568e-23,
    ],
    [
        0.18411031365394592,
        6.931054841174955e-09,
        -3.4784858522920016e-16,
        2.4665943434547742e-23,
    ],
    [
        0.17922431230545044,
        5.0739235035734964e-09,
        3.2221329189922637e-16,
        -1.0379009008973928e-23,
    ],
    [
        0.17431432008743286,
        3.794385250444066e-09,
        3.190066898587176e-16,
        2.0292714723890484e-23,
    ],
    [
        0.17020416259765625,
        3.4223344158590407e-09,
        -1.8846416901959178e-16,
        1.1415315069779235e-23,
    ],
    [
        0.16524958610534668,
        -1.3210039284672348e-08,
        -2.3213954359040806e-16,
        3.043054213286757e-24,
    ],
    [
        0.1602703034877777,
        6.007922159767531e-09,
        -7.521047737154288e-17,
        -1.2649106048711768e-25,
    ],
    [
        0.15610191226005554,
        -1.2301535790015805e-08,
        3.0175617567361414e-16,
        -8.633806506327147e-24,
    ],
    [
        0.15191605687141418,
        -1.4845571882915465e-08,
        -3.265830289949929e-16,
        -1.5268151962784823e-23,
    ],
    [
        0.14686977863311768,
        -4.6748995785605985e-09,
        -4.294291341758996e-16,
        1.328295982896899e-23,
    ],
    [
        0.142645001411438,
        9.186472027522541e-09,
        -8.049373155998929e-16,
        1.437998766909278e-23,
    ],
    [
        0.1384023129940033,
        9.86511672351753e-09,
        -8.837306496940929e-16,
        7.295324909194215e-24,
    ],
    [
        0.1332872211933136,
        9.990350768873668e-10,
        3.316946610734358e-17,
        2.7351440526086287e-24,
    ],
    [
        0.129004567861557,
        -7.46120853989396e-09,
        -6.212113165383437e-16,
        1.855187264989731e-24,
    ],
    [
        0.12470348179340363,
        -3.2924463155836747e-09,
        -7.404120132741752e-17,
        1.3246955625609024e-24,
    ],
    [
        0.12038381397724152,
        3.3791991427278845e-09,
        1.6214981996371606e-16,
        -6.00070673940474e-24,
    ],
    [
        0.11604541540145874,
        3.5638392237302696e-10,
        -7.354219635108878e-18,
        7.794312440645008e-26,
    ],
    [
        0.11168810725212097,
        3.136765958089427e-09,
        -8.994406293238225e-19,
        -7.920937558182207e-26,
    ],
    [
        0.10731174051761627,
        -4.728527791542092e-09,
        -4.2976339455270984e-16,
        5.351143287258107e-24,
    ],
    [
        0.10291612148284912,
        2.8332007850906393e-09,
        4.925742757234052e-17,
        2.794436810397303e-24,
    ],
    [
        0.09850110113620758,
        4.970725164810119e-09,
        4.130512756847049e-16,
        6.313449560595865e-25,
    ],
    [
        0.09406651556491852,
        -6.525850970717784e-09,
        -1.3492816627243298e-16,
        -9.079650179574527e-24,
    ],
    [
        0.08961215615272522,
        2.5369617517867482e-09,
        1.6110664594961319e-16,
        -5.189504504486964e-24,
    ],
    [
        0.08603434264659882,
        -5.304795713811927e-09,
        5.127575488441481e-17,
        1.463615545692133e-24,
    ],
    [
        0.08154398202896118,
        2.0112156384755053e-09,
        8.065769331577608e-17,
        -3.0150319017810437e-24,
    ],
    [
        0.07703337073326111,
        5.7495661565099e-09,
        -2.503851097302985e-16,
        -1.846143093040508e-23,
    ],
    [
        0.07250232994556427,
        1.177662634077592e-09,
        -3.525476857925506e-17,
        1.3164077898906505e-24,
    ],
    [
        0.0688626617193222,
        -7.043545302565235e-09,
        2.49712406751501e-16,
        1.0686882487619963e-23,
    ],
    [
        0.06429435312747955,
        -2.422082090447475e-09,
        -2.0555896149129847e-16,
        8.602907613530545e-24,
    ],
    [
        0.0606246218085289,
        7.905943261166115e-12,
        -8.270443345471096e-19,
        -2.3533820836754142e-26,
    ],
    [
        0.056018441915512085,
        -5.139745296034448e-10,
        -3.811651571366802e-17,
        1.9072195442219776e-24,
    ],
    [
        0.052318163216114044,
        -3.5574325707443677e-09,
        9.191155834145393e-17,
        -5.321463973420977e-24,
    ],
    [
        0.04767347127199173,
        -1.8026349302147082e-09,
        1.0329634289704177e-16,
        -2.2283569301283993e-24,
    ],
    [
        0.04394212365150452,
        -1.795005699634089e-09,
        -5.3817402974104447e-17,
        -1.3996196977941442e-24,
    ],
    [
        0.040196798741817474,
        3.8451930528538014e-10,
        -2.4485452721520977e-17,
        -7.386769024377949e-26,
    ],
    [
        0.0354953333735466,
        -3.5901653872016936e-10,
        -2.073207767866976e-17,
        -2.412097216555168e-26,
    ],
    [
        0.0317181795835495,
        6.87235046648027e-10,
        -6.430478093749473e-18,
        1.3508692031871337e-25,
    ],
    [
        0.02792670577764511,
        7.568773385813188e-10,
        -4.22031585165944e-17,
        2.534760563692782e-24,
    ],
    [
        0.02412080392241478,
        -1.1255707477175747e-09,
        4.89700584100947e-17,
        1.4172214525647275e-24,
    ],
    [
        0.01934296265244484,
        1.9068610579431322e-10,
        -1.0635946218849709e-17,
        -5.300489542457734e-25,
    ],
    [
        0.015504186972975731,
        -4.3701048335620385e-10,
        6.61106154763715e-18,
        2.5398086818405174e-25,
    ],
    [
        0.01165061630308628,
        9.168890091615367e-10,
        -1.5848697818454755e-17,
        -1.350491609984469e-24,
    ],
    [
        0.007782140746712685,
        -3.046577434773212e-10,
        7.793435996762285e-18,
        4.660100148208369e-25,
    ],
    [
        0.0038986406289041042,
        -2.1324678134426733e-10,
        1.2541658163801307e-19,
        8.745035431740123e-27,
    ],
    [0.0, 0.0, 0.0, 0.0],
];

fn ebd0(x: f64, m: f64) -> (f64, f64) {
    const SB: i32 = 10;
    const S: f64 = 1024.0;
    const N: i32 = 128;
    let (mut yh, mut yl) = (0.0f64, 0.0f64);
    if x == m {
        return (0.0, 0.0);
    }
    if x == 0.0 {
        return (m, 0.0);
    }
    if m == 0.0 {
        return (f64::INFINITY, 0.0);
    }
    if m / x == f64::INFINITY {
        return (m, 0.0);
    }
    let (r, e) = frexp(m / x);
    if LN_2 * (-e as f64) > 1.0 + DBL_MAX / x {
        return (f64::INFINITY, 0.0);
    }
    let i = ((r - 0.5) * (2 * N) as f64 + 0.5).floor() as usize;
    let f = (S / (0.5 + i as f64 / (2.0 * N as f64)) + 0.5).floor();
    let fg = ldexp(f, -(e + SB));
    if fg == f64::INFINITY {
        return (fg, yl);
    }
    let mut add1 = |d: f64, yh: &mut f64, yl: &mut f64| {
        let d1 = (d + 0.5).floor();
        let d2 = d - d1;
        *yh += d1;
        *yl += d2;
    };
    add1(-x * log1pmx((m * fg - x) / x), &mut yh, &mut yl);
    if fg == 1.0 {
        return (yh, yl);
    }
    for j in 0..4 {
        add1(x * BD0_SCALE[i][j], &mut yh, &mut yl);
        add1(-x * BD0_SCALE[0][j] * e as f64, &mut yh, &mut yl);
        if !yh.is_finite() {
            return (f64::INFINITY, 0.0);
        }
    }
    add1(m, &mut yh, &mut yl);
    add1(-m * fg, &mut yh, &mut yl);
    (yh, yl)
}

pub fn dpois_raw(x: f64, lambda: f64, lg: bool) -> f64 {
    const M_SQRT_2PI: f64 = 2.50662827463100050241576528481104525301;
    const X_LRG: f64 = 2.86111748575702815380240589208115399625e+307;
    if lambda == 0.0 {
        return if x == 0.0 { r_d1(lg) } else { r_d0(lg) };
    }
    if !lambda.is_finite() {
        return r_d0(lg);
    }
    if x < 0.0 {
        return r_d0(lg);
    }
    if x <= lambda * DBL_MIN {
        return r_d_exp(-lambda, lg);
    }
    if lambda < x * DBL_MIN {
        if !x.is_finite() {
            return r_d0(lg);
        }
        return r_d_exp(-lambda + x * lambda.ln() - lgammafn(x + 1.0), lg);
    }
    let (yh, mut yl) = ebd0(x, lambda);
    yl += stirlerr(x);
    let lrg_x = x >= X_LRG;
    let r = if lrg_x {
        M_SQRT_2PI * x.sqrt()
    } else {
        M_2PI * x
    };
    if lg {
        -yl - yh - if lrg_x { r.ln() } else { 0.5 * r.ln() }
    } else {
        (-yl).exp() * (-yh).exp() / if lrg_x { r } else { r.sqrt() }
    }
}

pub fn dbinom_raw(x: f64, n: f64, p: f64, q: f64, lg: bool) -> f64 {
    if p == 0.0 {
        return if x == 0.0 { r_d1(lg) } else { r_d0(lg) };
    }
    if q == 0.0 {
        return if x == n { r_d1(lg) } else { r_d0(lg) };
    }
    let lc;
    if x == 0.0 {
        if n == 0.0 {
            return r_d1(lg);
        }
        lc = if p < 0.1 {
            -bd0(n, n * q) - n * p
        } else {
            n * q.ln()
        };
        return r_d_exp(lc, lg);
    }
    if x == n {
        lc = if q < 0.1 {
            -bd0(n, n * p) - n * q
        } else {
            n * p.ln()
        };
        return r_d_exp(lc, lg);
    }
    if x < 0.0 || x > n {
        return r_d0(lg);
    }
    let lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(x, n * p) - bd0(n - x, n * q);
    let lf = M_LN_2PI + x.ln() + (-x / n).ln_1p();
    r_d_exp(lc - 0.5 * lf, lg)
}

/// dnbinom(x, size, mu = mu)
pub fn dnbinom_mu(x: f64, size: f64, mu: f64, lg: bool) -> f64 {
    if x.is_nan() || size.is_nan() || mu.is_nan() {
        return x + size + mu;
    }
    if mu < 0.0 || size < 0.0 {
        return f64::NAN;
    }
    if r_nonint(x) {
        return r_d0(lg);
    }
    if x < 0.0 || !x.is_finite() {
        return r_d0(lg);
    }
    if x == 0.0 && size == 0.0 {
        return r_d1(lg);
    }
    let x = r_forceint(x);
    if !size.is_finite() {
        return dpois_raw(x, mu, lg);
    }
    if x == 0.0 {
        return r_d_exp(
            size * if size < mu {
                (size / (size + mu)).ln()
            } else {
                (-mu / (size + mu)).ln_1p()
            },
            lg,
        );
    }
    if x < 1e-10 * size {
        let p = if size < mu {
            (size / (1.0 + size / mu)).ln()
        } else {
            (mu / (1.0 + mu / size)).ln()
        };
        return r_d_exp(
            x * p - mu - lgamma1p(x) + (x * (x - 1.0) / (2.0 * size)).ln_1p(),
            lg,
        );
    }
    let p = if lg {
        if x < size {
            (-x / (size + x)).ln_1p()
        } else {
            (size / (size + x)).ln()
        }
    } else {
        size / (size + x)
    };
    let ans = dbinom_raw(size, x + size, size / (size + mu), mu / (size + mu), lg);
    if lg { p + ans } else { p * ans }
}

// ---------------------------------------------------------------- pgamma.c

const SCALEFACTOR: f64 = 1.157920892373162e77; // 2^256
const M_CUTOFF: f64 = LN_2 * 1024.0 / DBL_EPSILON;

fn logcf(x: f64, i: f64, d: f64, eps: f64) -> f64 {
    let mut c1 = 2.0 * d;
    let mut c2 = i + d;
    let mut c4 = c2 + d;
    let mut a1 = c2;
    let mut b1 = i * (c2 - i * x);
    let mut b2 = d * d * x;
    let mut a2 = c4 * c2 - b2;
    b2 = c4 * b1 - i * b2;
    while (a2 * b1 - a1 * b2).abs() > (eps * b1 * b2).abs() {
        let mut c3 = c2 * c2 * x;
        c2 += d;
        c4 += d;
        a1 = c4 * a2 - c3 * a1;
        b1 = c4 * b2 - c3 * b1;
        c3 = c1 * c1 * x;
        c1 += d;
        c4 += d;
        a2 = c4 * a1 - c3 * a2;
        b2 = c4 * b1 - c3 * b2;
        if b2.abs() > SCALEFACTOR {
            a1 /= SCALEFACTOR;
            b1 /= SCALEFACTOR;
            a2 /= SCALEFACTOR;
            b2 /= SCALEFACTOR;
        } else if b2.abs() < 1.0 / SCALEFACTOR {
            a1 *= SCALEFACTOR;
            b1 *= SCALEFACTOR;
            a2 *= SCALEFACTOR;
            b2 *= SCALEFACTOR;
        }
    }
    a2 / b2
}

pub fn log1pmx(x: f64) -> f64 {
    const MIN_LOG1_VALUE: f64 = -0.79149064;
    if !(MIN_LOG1_VALUE..=1.0).contains(&x) {
        x.ln_1p() - x
    } else {
        let r = x / (2.0 + x);
        let y = r * r;
        if x.abs() < 1e-2 {
            let two = 2.0;
            r * ((((two / 9.0 * y + two / 7.0) * y + two / 5.0) * y + two / 3.0) * y - x)
        } else {
            r * (2.0 * y * logcf(y, 3.0, 2.0, 1e-14) - x)
        }
    }
}

pub fn lgamma1p(a: f64) -> f64 {
    if a.abs() >= 0.5 {
        return lgammafn(a + 1.0);
    }
    const EULERS_CONST: f64 = 0.5772156649015328606065120900824024;
    const N: usize = 40;
    const COEFFS: [f64; 40] = [
        0.3224670334241132182362075833230126e-0,
        0.6735230105319809513324605383715000e-1,
        0.2058080842778454787900092413529198e-1,
        0.7385551028673985266273097291406834e-2,
        0.2890510330741523285752988298486755e-2,
        0.1192753911703260977113935692828109e-2,
        0.5096695247430424223356548135815582e-3,
        0.2231547584535793797614188036013401e-3,
        0.9945751278180853371459589003190170e-4,
        0.4492623673813314170020750240635786e-4,
        0.2050721277567069155316650397830591e-4,
        0.9439488275268395903987425104415055e-5,
        0.4374866789907487804181793223952411e-5,
        0.2039215753801366236781900709670839e-5,
        0.9551412130407419832857179772951265e-6,
        0.4492469198764566043294290331193655e-6,
        0.2120718480555466586923135901077628e-6,
        0.1004322482396809960872083050053344e-6,
        0.4769810169363980565760193417246730e-7,
        0.2271109460894316491031998116062124e-7,
        0.1083865921489695409107491757968159e-7,
        0.5183475041970046655121248647057669e-8,
        0.2483674543802478317185008663991718e-8,
        0.1192140140586091207442548202774640e-8,
        0.5731367241678862013330194857961011e-9,
        0.2759522885124233145178149692816341e-9,
        0.1330476437424448948149715720858008e-9,
        0.6422964563838100022082448087644648e-10,
        0.3104424774732227276239215783404066e-10,
        0.1502138408075414217093301048780668e-10,
        0.7275974480239079662504549924814047e-11,
        0.3527742476575915083615072228655483e-11,
        0.1711991790559617908601084114443031e-11,
        0.8315385841420284819798357793954418e-12,
        0.4042200525289440065536008957032895e-12,
        0.1966475631096616490411045679010286e-12,
        0.9573630387838555763782200936508615e-13,
        0.4664076026428374224576492565974577e-13,
        0.2273736960065972320633279596737272e-13,
        0.1109139947083452201658320007192334e-13,
    ];
    const C: f64 = 0.2273736845824652515226821577978691e-12;
    let mut lgam = C * logcf(-a / 2.0, (N + 2) as f64, 1.0, 1e-14);
    for i in (0..N).rev() {
        lgam = COEFFS[i] - a * lgam;
    }
    (a * lgam - EULERS_CONST) * a - log1pmx(a)
}

pub fn logspace_add(logx: f64, logy: f64) -> f64 {
    fmax2(logx, logy) + (-(logx - logy).abs()).exp().ln_1p()
}

fn dpois_wrap(x_plus_1: f64, lambda: f64, lg: bool) -> f64 {
    if !lambda.is_finite() {
        return r_d0(lg);
    }
    if x_plus_1 > 1.0 {
        return dpois_raw(x_plus_1 - 1.0, lambda, lg);
    }
    if lambda > (x_plus_1 - 1.0).abs() * M_CUTOFF {
        r_d_exp(-lambda - lgammafn(x_plus_1), lg)
    } else {
        let d = dpois_raw(x_plus_1, lambda, lg);
        if lg {
            d + (x_plus_1 / lambda).ln()
        } else {
            d * (x_plus_1 / lambda)
        }
    }
}

fn pgamma_smallx(x: f64, alph: f64, lt: bool, lg: bool) -> f64 {
    let mut sum = 0.0;
    let mut c = alph;
    let mut n = 0.0;
    loop {
        n += 1.0;
        c *= -x / n;
        let term = c / (alph + n);
        sum += term;
        if term.abs() <= DBL_EPSILON * sum.abs() {
            break;
        }
    }
    if lt {
        let f1 = if lg { sum.ln_1p() } else { 1.0 + sum };
        let f2;
        if alph > 1.0 {
            let t = dpois_raw(alph, x, lg);
            f2 = if lg { t + x } else { t * x.exp() };
        } else if lg {
            f2 = alph * x.ln() - lgamma1p(alph);
        } else {
            f2 = x.powf(alph) / lgamma1p(alph).exp();
        }
        if lg { f1 + f2 } else { f1 * f2 }
    } else {
        let lf2 = alph * x.ln() - lgamma1p(alph);
        if lg {
            r_log1_exp(sum.ln_1p() + lf2)
        } else {
            let f1m1 = sum;
            let f2m1 = lf2.exp_m1();
            -(f1m1 + f2m1 + f1m1 * f2m1)
        }
    }
}

fn pd_upper_series(x: f64, mut y: f64, lg: bool) -> f64 {
    let mut term = x / y;
    let mut sum = term;
    loop {
        y += 1.0;
        term *= x / y;
        sum += term;
        if term <= sum * DBL_EPSILON {
            break;
        }
    }
    if lg { sum.ln() } else { sum }
}

fn pd_lower_cf(y: f64, d: f64) -> f64 {
    let mut f = 0.0;
    if y == 0.0 {
        return 0.0;
    }
    let mut f0 = y / d;
    if (y - 1.0).abs() < d.abs() * DBL_EPSILON {
        return f0;
    }
    if f0 > 1.0 {
        f0 = 1.0;
    }
    let mut c2 = y;
    let mut c4 = d;
    let mut a1 = 0.0;
    let mut b1 = 1.0;
    let mut a2 = y;
    let mut b2 = d;
    while b2 > SCALEFACTOR {
        a1 /= SCALEFACTOR;
        b1 /= SCALEFACTOR;
        a2 /= SCALEFACTOR;
        b2 /= SCALEFACTOR;
    }
    let mut i = 0.0;
    let mut of = -1.0;
    while i < 200000.0 {
        i += 1.0;
        c2 -= 1.0;
        let mut c3 = i * c2;
        c4 += 2.0;
        a1 = c4 * a2 + c3 * a1;
        b1 = c4 * b2 + c3 * b1;
        i += 1.0;
        c2 -= 1.0;
        c3 = i * c2;
        c4 += 2.0;
        a2 = c4 * a1 + c3 * a2;
        b2 = c4 * b1 + c3 * b2;
        if b2 > SCALEFACTOR {
            a1 /= SCALEFACTOR;
            b1 /= SCALEFACTOR;
            a2 /= SCALEFACTOR;
            b2 /= SCALEFACTOR;
        }
        if b2 != 0.0 {
            f = a2 / b2;
            if (f - of).abs() <= DBL_EPSILON * fmax2(f0, f.abs()) {
                return f;
            }
            of = f;
        }
    }
    f
}

fn pd_lower_series(lambda: f64, mut y: f64) -> f64 {
    let mut term = 1.0;
    let mut sum = 0.0;
    while y >= 1.0 && term > sum * DBL_EPSILON {
        term *= y / lambda;
        sum += term;
        y -= 1.0;
    }
    if y != y.floor() {
        let f = pd_lower_cf(y, lambda + 1.0 - y);
        sum += term * f;
    }
    sum
}

pub fn dnorm(x: f64, mu: f64, sigma: f64, lg: bool) -> f64 {
    if x.is_nan() || mu.is_nan() || sigma.is_nan() {
        return x + mu + sigma;
    }
    if sigma < 0.0 {
        return f64::NAN;
    }
    if !sigma.is_finite() {
        return r_d0(lg);
    }
    if !x.is_finite() && mu == x {
        return f64::NAN;
    }
    if sigma == 0.0 {
        return if x == mu { f64::INFINITY } else { r_d0(lg) };
    }
    let x = ((x - mu) / sigma).abs();
    if !x.is_finite() {
        return r_d0(lg);
    }
    if x >= 2.0 * DBL_MAX.sqrt() {
        return r_d0(lg);
    }
    if lg {
        return -(M_LN_SQRT_2PI + 0.5 * x * x + sigma.ln());
    }
    if x < 5.0 {
        return M_1_SQRT_2PI * (-0.5 * x * x).exp() / sigma;
    }
    if x > (-2.0 * LN_2 * (-1021.0 + 1.0 - 53.0)).sqrt() {
        return 0.0;
    }
    let x1 = ldexp(r_forceint(ldexp(x, 16)), -16);
    let x2 = x - x1;
    M_1_SQRT_2PI / sigma * ((-0.5 * x1 * x1).exp() * ((-0.5 * x2 - x1) * x2).exp())
}

fn dpnorm(mut x: f64, mut lt: bool, lp: f64) -> f64 {
    if x < 0.0 {
        x = -x;
        lt = !lt;
    }
    if x > 10.0 && !lt {
        let mut term = 1.0 / x;
        let mut sum = term;
        let x2 = x * x;
        let mut i = 1.0;
        loop {
            term *= -i / x2;
            sum += term;
            i += 2.0;
            if term.abs() <= DBL_EPSILON * sum {
                break;
            }
        }
        1.0 / sum
    } else {
        let d = dnorm(x, 0.0, 1.0, false);
        d / lp.exp()
    }
}

fn ppois_asymp(x: f64, lambda: f64, lt: bool, lg: bool) -> f64 {
    const COEFS_A: [f64; 8] = [
        -1e99,
        2.0 / 3.0,
        -4.0 / 135.0,
        8.0 / 2835.0,
        16.0 / 8505.0,
        -8992.0 / 12629925.0,
        -334144.0 / 492567075.0,
        698752.0 / 1477701225.0,
    ];
    const COEFS_B: [f64; 8] = [
        -1e99,
        1.0 / 12.0,
        1.0 / 288.0,
        -139.0 / 51840.0,
        -571.0 / 2488320.0,
        163879.0 / 209018880.0,
        5246819.0 / 75246796800.0,
        -534703531.0 / 902961561600.0,
    ];
    let dfm = lambda - x;
    let pt_ = -log1pmx(dfm / x);
    let mut s2pt = (2.0 * x * pt_).sqrt();
    if dfm < 0.0 {
        s2pt = -s2pt;
    }
    let mut res12 = 0.0;
    let mut res1_term = x.sqrt();
    let mut res1_ig = res1_term;
    let mut res2_term = s2pt;
    let mut res2_ig = s2pt;
    for i in 1..8 {
        res12 += res1_ig * COEFS_A[i];
        res12 += res2_ig * COEFS_B[i];
        res1_term *= pt_ / i as f64;
        res2_term *= 2.0 * pt_ / (2 * i + 1) as f64;
        res1_ig = res1_ig / x + res1_term;
        res2_ig = res2_ig / x + res2_term;
    }
    let mut elfb = x;
    let mut elfb_term = 1.0;
    for i in 1..8 {
        elfb += elfb_term * COEFS_B[i];
        elfb_term /= x;
    }
    if !lt {
        elfb = -elfb;
    }
    let f = res12 / elfb;
    let np = pnorm(s2pt, 0.0, 1.0, !lt, lg);
    if lg {
        let n_d_over_p = dpnorm(s2pt, !lt, np);
        np + (f * n_d_over_p).ln_1p()
    } else {
        let nd = dnorm(s2pt, 0.0, 1.0, lg);
        np + f * nd
    }
}

pub fn pgamma_raw(x: f64, alph: f64, lt: bool, lg: bool) -> f64 {
    if x <= 0.0 {
        return r_dt0(lt, lg);
    }
    if x >= f64::INFINITY {
        return r_dt1(lt, lg);
    }
    let res;
    if x < 1.0 {
        res = pgamma_smallx(x, alph, lt, lg);
    } else if x <= alph - 1.0 && x < 0.8 * (alph + 50.0) {
        let sum = pd_upper_series(x, alph, lg);
        let d = dpois_wrap(alph, x, lg);
        res = if !lt {
            if lg {
                r_log1_exp(d + sum)
            } else {
                1.0 - d * sum
            }
        } else if lg {
            sum + d
        } else {
            sum * d
        };
    } else if alph - 1.0 < x && alph < 0.8 * (x + 50.0) {
        let sum;
        let d = dpois_wrap(alph, x, lg);
        if alph < 1.0 {
            if x * DBL_EPSILON > 1.0 - alph {
                sum = r_d1(lg);
            } else {
                let f = pd_lower_cf(alph, x - (alph - 1.0)) * x / alph;
                sum = if lg { f.ln() } else { f };
            }
        } else {
            let s = pd_lower_series(x, alph - 1.0);
            sum = if lg { s.ln_1p() } else { 1.0 + s };
        }
        res = if !lt {
            if lg { sum + d } else { sum * d }
        } else if lg {
            r_log1_exp(d + sum)
        } else {
            1.0 - d * sum
        };
    } else {
        res = ppois_asymp(alph - 1.0, x, !lt, lg);
    }
    if !lg && res < DBL_MIN / DBL_EPSILON {
        pgamma_raw(x, alph, lt, true).exp()
    } else {
        res
    }
}

pub fn pgamma(x: f64, alph: f64, scale: f64, lt: bool, lg: bool) -> f64 {
    if x.is_nan() || alph.is_nan() || scale.is_nan() {
        return x + alph + scale;
    }
    if alph < 0.0 || scale <= 0.0 {
        return f64::NAN;
    }
    let x = x / scale;
    if x.is_nan() {
        return x;
    }
    if alph == 0.0 {
        return if x <= 0.0 {
            r_dt0(lt, lg)
        } else {
            r_dt1(lt, lg)
        };
    }
    pgamma_raw(x, alph, lt, lg)
}

pub fn pchisq(x: f64, df: f64, lt: bool, lg: bool) -> f64 {
    pgamma(x, df / 2.0, 2.0, lt, lg)
}

pub fn dgamma(x: f64, shape: f64, scale: f64, lg: bool) -> f64 {
    if x.is_nan() || shape.is_nan() || scale.is_nan() {
        return x + shape + scale;
    }
    if shape < 0.0 || scale <= 0.0 {
        return f64::NAN;
    }
    if x < 0.0 {
        return r_d0(lg);
    }
    if shape == 0.0 {
        return if x == 0.0 { f64::INFINITY } else { r_d0(lg) };
    }
    if x == 0.0 {
        if shape < 1.0 {
            return f64::INFINITY;
        }
        if shape > 1.0 {
            return r_d0(lg);
        }
        return if lg { -scale.ln() } else { 1.0 / scale };
    }
    if shape < 1.0 {
        let pr = dpois_raw(shape, x / scale, lg);
        return if lg {
            pr + if (shape / x).is_finite() {
                (shape / x).ln()
            } else {
                shape.ln() - x.ln()
            }
        } else {
            pr * shape / x
        };
    }
    let pr = dpois_raw(shape - 1.0, x / scale, lg);
    if lg { pr - scale.ln() } else { pr / scale }
}

// ---------------------------------------------------------------- pnorm, qnorm

pub fn pnorm_both(x: f64, i_tail: i32, lg: bool) -> (f64, f64) {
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
    let (mut cum, mut ccum) = (0.0, 0.0);
    if x.is_nan() {
        return (x, x);
    }
    let eps = DBL_EPSILON * 0.5;
    let lower = i_tail != 1;
    let upper = i_tail != 0;
    let y = x.abs();
    let (mut xnum, mut xden, mut temp, mut xsq, mut del);
    macro_rules! do_del {
        ($X:expr) => {
            xsq = ldexp(ldexp($X, 4).trunc(), -4);
            del = ($X - xsq) * ($X + xsq);
            if lg {
                cum = (-xsq * ldexp(xsq, -1)) - ldexp(del, -1) + temp.ln();
                if (lower && x > 0.0) || (upper && x <= 0.0) {
                    ccum =
                        (-(-xsq * ldexp(xsq, -1)).exp() * (-ldexp(del, -1)).exp() * temp).ln_1p();
                }
            } else {
                cum = (-xsq * ldexp(xsq, -1)).exp() * (-ldexp(del, -1)).exp() * temp;
            }
        };
    }
    macro_rules! swap_tail {
        () => {
            if x > 0.0 {
                temp = cum;
                if lower {
                    cum = ccum;
                }
                ccum = temp;
            }
        };
    }
    if y <= 0.67448975 {
        if y > eps {
            xsq = x * x;
            xnum = A[4] * xsq;
            xden = xsq;
            for i in 0..3 {
                xnum = (xnum + A[i]) * xsq;
                xden = (xden + B[i]) * xsq;
            }
        } else {
            xnum = 0.0;
            xden = 0.0;
        }
        temp = x * (xnum + A[3]) / (xden + B[3]);
        if lower {
            cum = 0.5 + temp;
        }
        if upper {
            ccum = 0.5 - temp;
        }
        if lg {
            if lower {
                cum = cum.ln();
            }
            if upper {
                ccum = ccum.ln();
            }
        }
    } else if y <= M_SQRT_32 {
        xnum = C[8] * y;
        xden = y;
        for i in 0..7 {
            xnum = (xnum + C[i]) * y;
            xden = (xden + D[i]) * y;
        }
        temp = (xnum + C[7]) / (xden + D[7]);
        do_del!(y);
        swap_tail!();
    } else if (lg && y < 1e170)
        || (lower && -37.5193 < x && x < 8.2924)
        || (upper && -8.2924 < x && x < 37.5193)
    {
        xsq = 1.0 / (x * x);
        xnum = P[5] * xsq;
        xden = xsq;
        for i in 0..4 {
            xnum = (xnum + P[i]) * xsq;
            xden = (xden + Q[i]) * xsq;
        }
        temp = xsq * (xnum + P[4]) / (xden + Q[4]);
        temp = (M_1_SQRT_2PI - temp) / y;
        do_del!(x);
        swap_tail!();
    } else if x > 0.0 {
        cum = r_d1(lg);
        ccum = r_d0(lg);
    } else {
        cum = r_d0(lg);
        ccum = r_d1(lg);
    }
    (cum, ccum)
}

pub fn pnorm(x: f64, mu: f64, sigma: f64, lt: bool, lg: bool) -> f64 {
    if x.is_nan() || mu.is_nan() || sigma.is_nan() {
        return x + mu + sigma;
    }
    if !x.is_finite() && mu == x {
        return f64::NAN;
    }
    if sigma <= 0.0 {
        if sigma < 0.0 {
            return f64::NAN;
        }
        return if x < mu { r_dt0(lt, lg) } else { r_dt1(lt, lg) };
    }
    let p = (x - mu) / sigma;
    if !p.is_finite() {
        return if x < mu { r_dt0(lt, lg) } else { r_dt1(lt, lg) };
    }
    let (c, cc) = pnorm_both(p, if lt { 0 } else { 1 }, lg);
    if lt { c } else { cc }
}

pub fn qnorm(p: f64, mu: f64, sigma: f64, lt: bool, lg: bool) -> f64 {
    if p.is_nan() || mu.is_nan() || sigma.is_nan() {
        return p + mu + sigma;
    }
    if lg {
        if p > 0.0 {
            return f64::NAN;
        }
        if p == 0.0 {
            return if lt { f64::INFINITY } else { f64::NEG_INFINITY };
        }
        if p == f64::NEG_INFINITY {
            return if lt { f64::NEG_INFINITY } else { f64::INFINITY };
        }
    } else {
        if !(0.0..=1.0).contains(&p) {
            return f64::NAN;
        }
        if p == 0.0 {
            return if lt { f64::NEG_INFINITY } else { f64::INFINITY };
        }
        if p == 1.0 {
            return if lt { f64::INFINITY } else { f64::NEG_INFINITY };
        }
    }
    if sigma < 0.0 {
        return f64::NAN;
    }
    if sigma == 0.0 {
        return mu;
    }
    let p_ = r_dt_qiv(p, lt, lg);
    let q = p_ - 0.5;
    let mut val;
    if q.abs() <= 0.425 {
        let r = 0.180625 - q * q;
        val = q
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
    } else {
        let lp = if lg && ((lt && q <= 0.0) || (!lt && q > 0.0)) {
            p
        } else {
            (if q > 0.0 { r_dt_civ(p, lt, lg) } else { p_ }).ln()
        };
        let mut r = (-lp).sqrt();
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
        } else if r <= 27.0 {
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
        } else if r >= 6.4e8 {
            val = r * M_SQRT2;
        } else {
            let s2 = -ldexp(lp, 1);
            let mut x2 = s2 - (M_2PI * s2).ln();
            if r < 36000.0 {
                x2 = s2 - (M_2PI * x2).ln() - 2.0 / (2.0 + x2);
                if r < 840.0 {
                    x2 = s2 - (M_2PI * x2).ln()
                        + 2.0 * (-(1.0 - 1.0 / (4.0 + x2)) / (2.0 + x2)).ln_1p();
                    if r < 109.0 {
                        x2 = s2 - (M_2PI * x2).ln()
                            + 2.0
                                * (-(1.0 - (1.0 - 5.0 / (6.0 + x2)) / (4.0 + x2)) / (2.0 + x2))
                                    .ln_1p();
                        if r < 55.0 {
                            x2 = s2 - (M_2PI * x2).ln()
                                + 2.0
                                    * (-(1.0
                                        - (1.0 - (5.0 - 9.0 / (8.0 + x2)) / (6.0 + x2))
                                            / (4.0 + x2))
                                        / (2.0 + x2))
                                        .ln_1p();
                        }
                    }
                }
            }
            val = x2.sqrt();
        }
        if q < 0.0 {
            val = -val;
        }
    }
    mu + sigma * val
}

// ---------------------------------------------------------------- qgamma.c

fn qchisq_appr(p: f64, nu: f64, g: f64, lt: bool, lg: bool, tol: f64) -> f64 {
    const C7: f64 = 4.67;
    const C8: f64 = 6.66;
    const C9: f64 = 6.73;
    const C10: f64 = 13.32;
    if p.is_nan() || nu.is_nan() {
        return p + nu;
    }
    if (lg && p > 0.0) || (!lg && !(0.0..=1.0).contains(&p)) {
        return f64::NAN;
    }
    if nu <= 0.0 {
        return f64::NAN;
    }
    let alpha = 0.5 * nu;
    let c = alpha - 1.0;
    let mut ch;
    let p1 = r_dt_log(p, lt, lg);
    if nu < (-1.24) * p1 {
        let lgam1pa = if alpha < 0.5 {
            lgamma1p(alpha)
        } else {
            alpha.ln() + g
        };
        ch = ((lgam1pa + p1) / alpha + LN_2).exp();
    } else if nu > 0.32 {
        let x = qnorm(p, 0.0, 1.0, lt, lg);
        let p1 = 2.0 / (9.0 * nu);
        ch = nu * (x * p1.sqrt() + 1.0 - p1).powf(3.0);
        if ch > 2.2 * nu + 6.0 {
            ch = -2.0 * (r_dt_clog(p, lt, lg) - c * (0.5 * ch).ln() + g);
        }
    } else {
        ch = 0.4;
        let a = r_dt_clog(p, lt, lg) + g + c * LN_2;
        loop {
            let q = ch;
            let p1 = 1.0 / (1.0 + ch * (C7 + ch));
            let p2 = ch * (C9 + ch * (C8 + ch));
            let t = -0.5 + (C7 + 2.0 * ch) * p1 - (C9 + ch * (C10 + 3.0 * ch)) / p2;
            ch -= (1.0 - (a + 0.5 * ch).exp() * p2 * p1) / t;
            if (q - ch).abs() <= tol * ch.abs() {
                break;
            }
        }
    }
    ch
}

pub fn qgamma(p: f64, alpha: f64, scale: f64, lt: bool, lg: bool) -> f64 {
    const EPS1: f64 = 1e-2;
    const EPS2: f64 = 5e-7;
    const EPS_N: f64 = 1e-15;
    const MAXIT: i32 = 1000;
    const P_MIN: f64 = 1e-100;
    const P_MAX: f64 = 1.0 - 1e-14;
    let i420 = 1.0 / 420.0;
    let i2520 = 1.0 / 2520.0;
    let i5040 = 1.0 / 5040.0;
    if p.is_nan() || alpha.is_nan() || scale.is_nan() {
        return p + alpha + scale;
    }
    if lg {
        if p > 0.0 {
            return f64::NAN;
        }
        if p == 0.0 {
            return if lt { f64::INFINITY } else { 0.0 };
        }
        if p == f64::NEG_INFINITY {
            return if lt { 0.0 } else { f64::INFINITY };
        }
    } else {
        if !(0.0..=1.0).contains(&p) {
            return f64::NAN;
        }
        if p == 0.0 {
            return if lt { 0.0 } else { f64::INFINITY };
        }
        if p == 1.0 {
            return if lt { f64::INFINITY } else { 0.0 };
        }
    }
    if alpha < 0.0 || scale <= 0.0 {
        return f64::NAN;
    }
    if alpha == 0.0 {
        return 0.0;
    }
    let mut max_it_newton = 1;
    if alpha < 1e-10 {
        max_it_newton = 7;
    }
    let mut p_ = r_dt_qiv(p, lt, lg);
    let mut g = lgammafn(alpha);
    let mut ch = qchisq_appr(p, 2.0 * alpha, g, lt, lg, EPS1);
    'phase2: {
        if !ch.is_finite() {
            max_it_newton = 0;
            break 'phase2;
        }
        if ch < EPS2 {
            max_it_newton = 20;
            break 'phase2;
        }
        if p_ > P_MAX || p_ < P_MIN {
            max_it_newton = 20;
            break 'phase2;
        }
        let c = alpha - 1.0;
        let s6 = (120.0 + c * (346.0 + 127.0 * c)) * i5040;
        let ch0 = ch;
        for _ in 1..=MAXIT {
            let q = ch;
            let p1 = 0.5 * ch;
            let p2 = p_ - pgamma_raw(p1, alpha, true, false);
            if !p2.is_finite() || ch <= 0.0 {
                ch = ch0;
                max_it_newton = 27;
                break 'phase2;
            }
            let t = p2 * (alpha * LN_2 + g + p1 - c * ch.ln()).exp();
            let b = t / ch;
            let a = 0.5 * t - b * c;
            let s1 =
                (210.0 + a * (140.0 + a * (105.0 + a * (84.0 + a * (70.0 + 60.0 * a))))) * i420;
            let s2 = (420.0 + a * (735.0 + a * (966.0 + a * (1141.0 + 1278.0 * a)))) * i2520;
            let s3 = (210.0 + a * (462.0 + a * (707.0 + 932.0 * a))) * i2520;
            let s4 =
                (252.0 + a * (672.0 + 1182.0 * a) + c * (294.0 + a * (889.0 + 1740.0 * a))) * i5040;
            let s5 = (84.0 + 2264.0 * a + c * (1175.0 + 606.0 * a)) * i2520;
            ch += t
                * (1.0 + 0.5 * t * s1
                    - b * c * (s1 - b * (s2 - b * (s3 - b * (s4 - b * (s5 - b * s6))))));
            if (q - ch).abs() < EPS2 * ch {
                break 'phase2;
            }
            if (q - ch).abs() > 0.1 * ch {
                if ch < q {
                    ch = 0.9 * q;
                } else {
                    ch = 1.1 * q;
                }
            }
        }
    }
    let mut x = 0.5 * scale * ch;
    if max_it_newton > 0 {
        let (mut p, mut lg) = (p, lg);
        if !lg {
            p = p.ln();
            lg = true;
        }
        if x == 0.0 {
            let _1_p = 1.0 + 1e-7;
            let _1_m = 1.0 - 1e-7;
            x = DBL_MIN;
            p_ = pgamma(x, alpha, scale, lt, lg);
            if (lt && p_ > p * _1_p) || (!lt && p_ < p * _1_m) {
                return 0.0;
            }
        } else {
            p_ = pgamma(x, alpha, scale, lt, lg);
        }
        if p_ == f64::NEG_INFINITY {
            return 0.0;
        }
        for i in 1..=max_it_newton {
            let p1 = p_ - p;
            if p1.abs() < (EPS_N * p).abs() {
                break;
            }
            g = dgamma(x, alpha, scale, lg);
            if g == r_d0(lg) {
                break;
            }
            let mut t = if lg { p1 * (p_ - g).exp() } else { p1 / g };
            t = if lt { x - t } else { x + t };
            p_ = pgamma(t, alpha, scale, lt, lg);
            if (p_ - p).abs() > p1.abs() || (i > 1 && (p_ - p).abs() == p1.abs()) {
                break;
            }
            x = t;
        }
    }
    x
}

// ---------------------------------------------------------------- t, F, beta

pub fn lbeta(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        return a + b;
    }
    let (p, q) = (a.min(b), a.max(b));
    if p < 0.0 {
        return f64::NAN;
    } else if p == 0.0 {
        return f64::INFINITY;
    } else if !q.is_finite() {
        return f64::NEG_INFINITY;
    }
    if p >= 10.0 {
        let corr = lgammacor(p) + lgammacor(q) - lgammacor(p + q);
        q.ln() * -0.5
            + M_LN_SQRT_2PI
            + corr
            + (p - 0.5) * (p / (p + q)).ln()
            + q * (-p / (p + q)).ln_1p()
    } else if q >= 10.0 {
        let corr = lgammacor(q) - lgammacor(p + q);
        lgammafn(p) + corr + p - p * (p + q).ln() + (q - 0.5) * (-p / (p + q)).ln_1p()
    } else if p < 1e-306 {
        lgammafn(p) + (lgammafn(q) - lgammafn(p + q))
    } else {
        (gammafn(p) * (gammafn(q) / gammafn(p + q))).ln()
    }
}

pub fn pbeta_raw(x: f64, a: f64, b: f64, lt: bool, lg: bool) -> f64 {
    if x >= 1.0 {
        return r_dt1(lt, lg);
    }
    if a == 0.0 || b == 0.0 || !a.is_finite() || !b.is_finite() {
        if a == 0.0 && b == 0.0 {
            return if lg { -LN_2 } else { 0.5 };
        }
        if a == 0.0 || a / b == 0.0 {
            return r_dt1(lt, lg);
        }
        if b == 0.0 || b / a == 0.0 {
            return r_dt0(lt, lg);
        }
        return if x < 0.5 {
            r_dt0(lt, lg)
        } else {
            r_dt1(lt, lg)
        };
    }
    if x <= 0.0 {
        return r_dt0(lt, lg);
    }
    let x1 = 0.5 - x + 0.5;
    let (w, wc, _ierr) = toms708::bratio(a, b, x, x1, lg);
    if lt { w } else { wc }
}

pub fn pbeta(x: f64, a: f64, b: f64, lt: bool, lg: bool) -> f64 {
    if x.is_nan() || a.is_nan() || b.is_nan() {
        return x + a + b;
    }
    if a < 0.0 || b < 0.0 {
        return f64::NAN;
    }
    pbeta_raw(x, a, b, lt, lg)
}

pub fn pt(x: f64, n: f64, lt: bool, lg: bool) -> f64 {
    if x.is_nan() || n.is_nan() {
        return x + n;
    }
    if n <= 0.0 {
        return f64::NAN;
    }
    if !x.is_finite() {
        return if x < 0.0 {
            r_dt0(lt, lg)
        } else {
            r_dt1(lt, lg)
        };
    }
    if !n.is_finite() {
        return pnorm(x, 0.0, 1.0, lt, lg);
    }
    let nx = 1.0 + (x / n) * x;
    let val;
    if nx > 1e100 {
        let lval = -0.5 * n * (2.0 * x.abs().ln() - n.ln()) - lbeta(0.5 * n, 0.5) - (0.5 * n).ln();
        val = if lg { lval } else { lval.exp() };
    } else {
        val = if n > x * x {
            pbeta(x * x / (n + x * x), 0.5, n / 2.0, false, lg)
        } else {
            pbeta(1.0 / nx, n / 2.0, 0.5, true, lg)
        };
    }
    let mut lt = lt;
    if x <= 0.0 {
        lt = !lt;
    }
    if lg {
        if lt {
            (-0.5 * val.exp()).ln_1p()
        } else {
            val - LN_2
        }
    } else {
        let v = val / 2.0;
        r_d_cval(v, lt)
    }
}

pub fn pf(x: f64, df1: f64, df2: f64, lt: bool, lg: bool) -> f64 {
    if x.is_nan() || df1.is_nan() || df2.is_nan() {
        return x + df2 + df1;
    }
    if df1 <= 0.0 || df2 <= 0.0 {
        return f64::NAN;
    }
    if x <= 0.0 {
        return r_dt0(lt, lg);
    }
    if x >= f64::INFINITY {
        return r_dt1(lt, lg);
    }
    if df2 == f64::INFINITY {
        if df1 == f64::INFINITY {
            if x < 1.0 {
                return r_dt0(lt, lg);
            }
            if x == 1.0 {
                return if lg { -LN_2 } else { 0.5 };
            }
            return r_dt1(lt, lg);
        }
        return pchisq(x * df1, df1, lt, lg);
    }
    if df1 == f64::INFINITY {
        return pchisq(df2 / x, df2, !lt, lg);
    }
    let r = if df1 * x > df2 {
        pbeta(df2 / (df2 + df1 * x), df2 / 2.0, df1 / 2.0, !lt, lg)
    } else {
        pbeta(df1 * x / (df2 + df1 * x), df1 / 2.0, df2 / 2.0, lt, lg)
    };
    if r.is_nan() { f64::NAN } else { r }
}

pub fn dt(x: f64, n: f64, lg: bool) -> f64 {
    if x.is_nan() || n.is_nan() {
        return x + n;
    }
    if n <= 0.0 {
        return f64::NAN;
    }
    if !x.is_finite() {
        return r_d0(lg);
    }
    if !n.is_finite() {
        return dnorm(x, 0.0, 1.0, lg);
    }
    let t = -bd0(n / 2.0, (n + 1.0) / 2.0) + stirlerr((n + 1.0) / 2.0) - stirlerr(n / 2.0);
    let x2n = x * x / n;
    let mut ax = 0.0;
    let l_x2n;
    let u;
    let lrg_x2n = x2n > 1.0 / DBL_EPSILON;
    if lrg_x2n {
        ax = x.abs();
        l_x2n = ax.ln() - n.ln() / 2.0;
        u = n * l_x2n;
    } else if x2n > 0.2 {
        l_x2n = (1.0 + x2n).ln() / 2.0;
        u = n * l_x2n;
    } else {
        l_x2n = x2n.ln_1p() / 2.0;
        u = -bd0(n / 2.0, (n + x * x) / 2.0) + x * x / 2.0;
    }
    if lg {
        return t - u - (M_LN_SQRT_2PI + l_x2n);
    }
    let i_sqrt_ = if lrg_x2n {
        n.sqrt() / ax
    } else {
        (-l_x2n).exp()
    };
    (t - u).exp() * M_1_SQRT_2PI * i_sqrt_
}

pub fn qt(p: f64, ndf: f64, lt: bool, lg: bool) -> f64 {
    const EPS: f64 = 1.0e-12;
    if p.is_nan() || ndf.is_nan() {
        return p + ndf;
    }
    if lg {
        if p > 0.0 {
            return f64::NAN;
        }
        if p == 0.0 {
            return if lt { f64::INFINITY } else { f64::NEG_INFINITY };
        }
        if p == f64::NEG_INFINITY {
            return if lt { f64::NEG_INFINITY } else { f64::INFINITY };
        }
    } else {
        if !(0.0..=1.0).contains(&p) {
            return f64::NAN;
        }
        if p == 0.0 {
            return if lt { f64::NEG_INFINITY } else { f64::INFINITY };
        }
        if p == 1.0 {
            return if lt { f64::INFINITY } else { f64::NEG_INFINITY };
        }
    }
    if ndf <= 0.0 {
        return f64::NAN;
    }
    if ndf < 1.0 {
        const ACCU: f64 = 1e-13;
        const EPS_: f64 = 1e-11;
        let mut iter = 0;
        let p = r_dt_qiv(p, lt, lg);
        if p > 1.0 - DBL_EPSILON {
            return f64::INFINITY;
        }
        let mut pp = fmin2(1.0 - DBL_EPSILON, p * (1.0 + EPS_));
        let mut ux = 1.0;
        while ux < DBL_MAX && pt(ux, ndf, true, false) < pp {
            ux *= 2.0;
        }
        pp = p * (1.0 - EPS_);
        let mut lx = -1.0;
        while lx > -DBL_MAX && pt(lx, ndf, true, false) > pp {
            lx *= 2.0;
        }
        loop {
            let nx = 0.5 * (lx + ux);
            if pt(nx, ndf, true, false) > p {
                ux = nx;
            } else {
                lx = nx;
            }
            iter += 1;
            if !((ux - lx) / nx.abs() > ACCU && iter < 1000) {
                break;
            }
        }
        return 0.5 * (lx + ux);
    }
    if ndf > 1e20 {
        return qnorm(p, 0.0, 1.0, lt, lg);
    }
    let mut pp = if lg { p.exp() } else { p };
    let neg = (!lt || pp < 0.5) && (lt || pp > 0.5);
    let is_neg_lower = lt == neg;
    if neg {
        pp = 2.0
            * if lg {
                if lt { pp } else { -p.exp_m1() }
            } else {
                r_d_lval(p, lt)
            };
    } else {
        pp = 2.0
            * if lg {
                if lt { -p.exp_m1() } else { pp }
            } else {
                r_d_cval(p, lt)
            };
    }
    let pcap = pp;
    let mut q;
    if (ndf - 2.0).abs() < EPS {
        if pcap > DBL_MIN {
            if 3.0 * pcap < DBL_EPSILON {
                q = 1.0 / pcap.sqrt();
            } else if pcap > 0.9 {
                q = (1.0 - pcap) * (2.0 / (pcap * (2.0 - pcap))).sqrt();
            } else {
                q = (2.0 / (pcap * (2.0 - pcap)) - 2.0).sqrt();
            }
        } else if lg {
            q = if is_neg_lower {
                (-p / 2.0).exp() / M_SQRT2
            } else {
                1.0 / (-p.exp_m1()).sqrt()
            };
        } else {
            q = f64::INFINITY;
        }
    } else if ndf < 1.0 + EPS {
        if pcap == 1.0 {
            q = 0.0;
        } else if pcap > 0.0 {
            q = 1.0 / tanpi(pcap / 2.0);
        } else if lg {
            q = if is_neg_lower {
                M_1_PI * (-p).exp()
            } else {
                -1.0 / (PI * p.exp_m1())
            };
        } else {
            q = f64::INFINITY;
        }
    } else {
        let mut x = 0.0;
        let mut y = 0.0;
        let mut log_p2 = 0.0;
        let a = 1.0 / (ndf - 0.5);
        let b = 48.0 / (a * a);
        let mut c = ((20700.0 * a / b - 98.0) * a - 16.0) * a + 96.36;
        let d = ((94.5 / (b + c) - 3.0) / b + 1.0) * (a * M_PI_2).sqrt() * ndf;
        let p_ok1 = pcap > DBL_MIN || !lg;
        let mut p_ok = p_ok1;
        if p_ok1 {
            y = (d * pcap).powf(2.0 / ndf);
            p_ok = y >= DBL_EPSILON;
        }
        if !p_ok {
            log_p2 = if is_neg_lower {
                r_d_log(p, lg)
            } else {
                r_d_lexp(p, lg)
            };
            x = (d.ln() + LN_2 + log_p2) / ndf;
            y = (2.0 * x).exp();
        }
        if (ndf < 2.1 && pcap > 0.5) || y > 0.05 + a {
            if p_ok {
                x = qnorm(0.5 * pcap, 0.0, 1.0, true, false);
            } else {
                x = qnorm(log_p2, 0.0, 1.0, lt, true);
            }
            y = x * x;
            if ndf < 5.0 {
                c += 0.3 * (ndf - 4.5) * (x + 0.6);
            }
            c = (((0.05 * d * x - 5.0) * x - 7.0) * x - 2.0) * x + b + c;
            y = (((((0.4 * y + 6.3) * y + 36.0) * y + 94.5) / c - y - 3.0) / b + 1.0) * x;
            y = (a * y * y).exp_m1();
            q = (ndf * y).sqrt();
        } else if !p_ok && x < -LN_2 * 53.0 {
            q = ndf.sqrt() * (-x).exp();
        } else {
            y = ((1.0 / (((ndf + 6.0) / (ndf * y) - 0.089 * d - 0.822) * (ndf + 2.0) * 3.0)
                + 0.5 / (ndf + 4.0))
                * y
                - 1.0)
                * (ndf + 1.0)
                / (ndf + 2.0)
                + 1.0 / y;
            q = (ndf * y).sqrt();
        }
        if p_ok1 {
            let m = ((DBL_MAX / 2.0).sqrt() - ndf).abs();
            let mut it = 0;
            loop {
                if it >= 10 {
                    break;
                }
                it += 1;
                y = dt(q, ndf, false);
                if y <= 0.0 {
                    break;
                }
                x = (pt(q, ndf, false, false) - pcap / 2.0) / y;
                if !x.is_finite() || x.abs() <= 1e-14 * q.abs() {
                    break;
                }
                let f = if q.abs() < m {
                    q * (ndf + 1.0) / (2.0 * (q * q + ndf))
                } else {
                    (ndf + 1.0) / (2.0 * (q + ndf / q))
                };
                let del_q = x * (1.0 + x * f);
                if del_q.is_finite() && (q + del_q).is_finite() {
                    q += del_q;
                } else if x.is_finite() && (q + x).is_finite() {
                    q += x;
                } else {
                    break;
                }
            }
        }
    }
    if neg { -q } else { q }
}

/// qbeta(p, a, b) for the lower tail, by bisection/secant on pbeta to full
/// double precision (used only to classify which tail an observation is in)
pub fn qbeta_lower(p: f64, a: f64, b: f64) -> f64 {
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if pbeta(mid, a, b, true, false) < p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

// ---------------------------------------------------------------- psigamma

fn dpsifn(x: f64, n: i32, kode: i32, m: i32) -> (Vec<f64>, i32) {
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
    const N_MAX: i32 = 100;
    let mut ans = vec![0.0f64; m as usize];
    if n < 0 || !(1..=2).contains(&kode) || m < 1 {
        return (ans, 1);
    }
    if x <= 0.0 {
        // not needed by limma/edgeR (arguments are always positive)
        return (vec![f64::NAN; m as usize], 4);
    }
    let xln = x.ln();
    if kode == 1 && m == 1 {
        let lrg = 1.0 / (2.0 * DBL_EPSILON);
        if n == 0 && x * xln > lrg {
            ans[0] = -xln;
            return (ans, 0);
        } else if n >= 1 && x > n as f64 * lrg {
            ans[0] = (-(n as f64) * xln).exp() / n as f64;
            return (ans, 0);
        }
    }
    let mut trm = [0.0f64; 23];
    let mut trmr = vec![0.0f64; (N_MAX + 1) as usize];
    let mut nx: i32 = 1021.min(1024);
    let r1m5 = std::f64::consts::LOG10_2;
    let r1m4 = DBL_EPSILON * 0.5;
    let wdtol = fmax2(r1m4, 0.5e-18);
    let elim = 2.302 * (nx as f64 * r1m5 - 3.0);
    let rln = fmin2(r1m5 * 53.0, 18.06);
    let mut fln = fmax2(rln, 3.0) - 3.0;
    let yint = 3.50 + 0.40 * fln;
    let slope = 0.21 + fln * (0.0006038 * fln + 0.008677);
    let mut mm = m;
    let (mut nn, mut fn_, mut t, mut t1, mut t2, mut xdmy, mut xdmln, mut xinc, mut s);
    let mut xm;
    let mut tk;
    xdmy = 0.0;
    xdmln = 0.0;
    xinc = 0.0;
    nn = 0;
    fn_ = 0;
    let mut goto_l10 = false;
    loop {
        nn = n + mm - 1;
        fn_ = nn;
        t = (fn_ + 1) as f64 * xln;
        if t.abs() > elim {
            if t <= 0.0 {
                return (ans, 2);
            }
        } else {
            if x < wdtol {
                ans[0] = x.powf((-n - 1) as f64);
                if mm != 1 {
                    for k in 1..mm as usize {
                        ans[k] = ans[k - 1] / x;
                    }
                }
                if n == 0 && kode == 2 {
                    ans[0] += xln;
                }
                return (ans, 0);
            }
            xm = yint + slope * fn_ as f64;
            let mx = xm as i32 + 1;
            let xmin = mx as f64;
            if n != 0 {
                xm = -2.302 * rln - fmin2(0.0, xln);
                let arg = fmin2(0.0, xm / n as f64);
                let eps = arg.exp();
                xm = if arg.abs() < 1.0e-3 { -arg } else { 1.0 - eps };
                fln = x * xm / eps;
                xm = xmin - x;
                if xm > 7.0 && fln < 15.0 {
                    break;
                }
            }
            xdmy = x;
            xdmln = xln;
            xinc = 0.0;
            if x < xmin {
                nx = x as i32;
                xinc = xmin - nx as f64;
                xdmy = x + xinc;
                xdmln = xdmy.ln();
            }
            t = fn_ as f64 * xdmln;
            t1 = xdmln + xdmln;
            t2 = t + xdmln;
            tk = fmax2(t.abs(), fmax2(t1.abs(), t2.abs()));
            if tk <= elim {
                goto_l10 = true;
                break;
            }
        }
        mm -= 1;
        ans[mm as usize] = 0.0;
        if mm == 0 {
            return (ans, 0);
        }
    }
    if !goto_l10 {
        nn = fln as i32 + 1;
        let np = n + 1;
        t1 = (n + 1) as f64 * xln;
        t = (-t1).exp();
        s = t;
        let mut den = x;
        for i in 1..=nn as usize {
            den += 1.0;
            trm[i] = den.powf(-(np as f64));
            s += trm[i];
        }
        ans[0] = s;
        if n == 0 && kode == 2 {
            ans[0] = s + xln;
        }
        if mm != 1 {
            let tol = wdtol / 5.0;
            for j in 1..mm as usize {
                t /= x;
                s = t;
                let tols = t * tol;
                den = x;
                for i in 1..=nn as usize {
                    den += 1.0;
                    trm[i] /= den;
                    s += trm[i];
                    if trm[i] < tols {
                        break;
                    }
                }
                ans[j] = s;
            }
        }
        return (ans, 0);
    }
    // L10:
    let mut tss = (-t).exp();
    let tt = 0.5 / xdmy;
    t1 = tt;
    let tst = wdtol * tt;
    if nn != 0 {
        t1 = tt + 1.0 / fn_ as f64;
    }
    let rxsq = 1.0 / (xdmy * xdmy);
    let ta = 0.5 * rxsq;
    t = (fn_ + 1) as f64 * ta;
    s = t * BVALUES[2];
    if s.abs() >= tst {
        tk = 2.0;
        for k in 4..=22usize {
            t = t
                * ((tk + fn_ as f64 + 1.0) / (tk + 1.0))
                * ((tk + fn_ as f64) / (tk + 2.0))
                * rxsq;
            trm[k] = t * BVALUES[k - 1];
            if trm[k].abs() < tst {
                break;
            }
            s += trm[k];
            tk += 2.0;
        }
    }
    s = (s + t1) * tss;
    let mut goto_l20 = false;
    if xinc != 0.0 {
        nx = xinc as i32;
        let np = nn + 1;
        if nx > N_MAX {
            return (ans, 3);
        }
        if nn == 0 {
            goto_l20 = true;
        } else {
            xm = xinc - 1.0;
            let mut fx = x + xm;
            for i in 1..=nx as usize {
                trmr[i] = fx.powf(-(np as f64));
                s += trmr[i];
                xm -= 1.0;
                fx = x + xm;
            }
        }
    }
    if !goto_l20 {
        ans[(mm - 1) as usize] = s;
        if fn_ != 0 {
            for j in 2..=mm {
                fn_ -= 1;
                tss *= xdmy;
                t1 = tt;
                if fn_ != 0 {
                    t1 = tt + 1.0 / fn_ as f64;
                }
                t = (fn_ + 1) as f64 * ta;
                s = t * BVALUES[2];
                if s.abs() >= tst {
                    tk = (4 + fn_) as f64;
                    for k in 4..=22usize {
                        trm[k] = trm[k] * (fn_ + 1) as f64 / tk;
                        if trm[k].abs() < tst {
                            break;
                        }
                        s += trm[k];
                        tk += 2.0;
                    }
                }
                s = (s + t1) * tss;
                if xinc != 0.0 {
                    if fn_ == 0 {
                        goto_l20 = true;
                        break;
                    }
                    xm = xinc - 1.0;
                    let mut fx = x + xm;
                    for i in 1..=nx as usize {
                        trmr[i] *= fx;
                        s += trmr[i];
                        xm -= 1.0;
                        fx = x + xm;
                    }
                }
                ans[(mm - j) as usize] = s;
                if fn_ == 0 {
                    break;
                }
            }
            if !goto_l20 && fn_ != 0 {
                return (ans, 0);
            }
        }
    }
    if goto_l20 {
        for i in 1..=nx {
            s += 1.0 / (x + (nx - i) as f64);
        }
    }
    // L30:
    if kode != 2 {
        ans[0] = s - xdmln;
    } else if xdmy != x {
        let xq = xdmy / x;
        ans[0] = s - xq.ln();
    }
    (ans, 0)
}

pub fn psigamma(x: f64, deriv: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    let n = r_forceint(deriv) as i32;
    let (a, ierr) = dpsifn(x, n, 1, 1);
    if ierr != 0 {
        return f64::NAN;
    }
    let mut ans = -a[0];
    for k in 1..=n {
        ans *= -(k as f64);
    }
    ans
}
pub fn digamma(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    let (a, ierr) = dpsifn(x, 0, 1, 1);
    if ierr != 0 {
        return f64::NAN;
    }
    -a[0]
}
pub fn trigamma(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    let (a, ierr) = dpsifn(x, 1, 1, 1);
    if ierr != 0 {
        return f64::NAN;
    }
    a[0]
}

// ---------------------------------------------------------------- TOMS 708

mod toms708 {
    use super::{DBL_MIN, M_LN_SQRT_2PI, M_SQRT_PI, logspace_add};
    use std::f64::consts::LN_2;

    #[inline]
    fn min(a: f64, b: f64) -> f64 {
        if a < b { a } else { b }
    }
    #[inline]
    fn max(a: f64, b: f64) -> f64 {
        if a > b { a } else { b }
    }
    #[inline]
    fn r_log1_exp(x: f64) -> f64 {
        if x > -LN_2 {
            (-rexpm1(x)).ln()
        } else {
            (-x.exp()).ln_1p()
        }
    }
    #[inline]
    fn d0(lg: bool) -> f64 {
        if lg { f64::NEG_INFINITY } else { 0.0 }
    }
    #[inline]
    fn d1(lg: bool) -> f64 {
        if lg { 0.0 } else { 1.0 }
    }
    #[inline]
    fn d_exp(x: f64, lg: bool) -> f64 {
        if lg { x } else { x.exp() }
    }

    #[derive(Clone, Copy)]
    enum L {
        WBpser,
        W1Bpser,
        Bfrac,
        L140,
        L131,
        EndFromW,
        EndFromW1,
        EndFromW1Log,
        End,
    }

    /// returns (w, w1, ierr)
    pub fn bratio(a: f64, b: f64, x: f64, y: f64, log_p: bool) -> (f64, f64, i32) {
        let mut eps = 2.0 * (0.5 * f64::EPSILON);
        let mut w = d0(log_p);
        let mut w1 = d0(log_p);
        if x.is_nan() || y.is_nan() || a.is_nan() || b.is_nan() {
            return (w, w1, 9);
        }
        if a < 0.0 || b < 0.0 {
            return (w, w1, 1);
        }
        if a == 0.0 && b == 0.0 {
            return (w, w1, 2);
        }
        if !(0.0..=1.0).contains(&x) {
            return (w, w1, 3);
        }
        if !(0.0..=1.0).contains(&y) {
            return (w, w1, 4);
        }
        let z = x + y - 0.5 - 0.5;
        if z.abs() > eps * 3.0 {
            return (w, w1, 5);
        }
        let mut ierr = 0;
        if x == 0.0 {
            if a == 0.0 {
                return (w, w1, 6);
            }
            return (d0(log_p), d1(log_p), 0);
        }
        if y == 0.0 {
            if b == 0.0 {
                return (w, w1, 7);
            }
            return (d1(log_p), d0(log_p), 0);
        }
        if a == 0.0 {
            return (d1(log_p), d0(log_p), 0);
        }
        if b == 0.0 {
            return (d0(log_p), d1(log_p), 0);
        }
        eps = max(eps, 1e-15);
        let a_lt_b = a < b;
        if (if a_lt_b { b } else { a }) < eps * 0.001 {
            if log_p {
                if a_lt_b {
                    w = (-a / (a + b)).ln_1p();
                    w1 = (a / (a + b)).ln();
                } else {
                    w = (b / (a + b)).ln();
                    w1 = (-b / (a + b)).ln_1p();
                }
            } else {
                w = b / (a + b);
                w1 = a / (a + b);
            }
            return (w, w1, 0);
        }
        let (mut a0, mut b0, mut x0, mut y0);
        let mut lambda = 0.0;
        let do_swap;
        let mut n: i32 = 0;
        let mut did_bup = false;
        let mut ierr1 = 0;
        let mut lab;
        if min(a, b) <= 1.0 {
            do_swap = x > 0.5;
            if do_swap {
                a0 = b;
                x0 = y;
                b0 = a;
                y0 = x;
            } else {
                a0 = a;
                x0 = x;
                b0 = b;
                y0 = y;
            }
            if b0 < min(eps, eps * a0) {
                w = fpser(a0, b0, x0, eps, log_p);
                w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
                lab = L::End;
            } else if a0 < min(eps, eps * b0) && b0 * x0 <= 1.0 {
                w1 = apser(a0, b0, x0, eps);
                lab = L::EndFromW1;
            } else {
                lab = L::End; // placeholder
                let mut decided = false;
                if max(a0, b0) > 1.0 {
                    if b0 <= 1.0 {
                        lab = L::WBpser;
                        decided = true;
                    } else if x0 >= 0.29 {
                        lab = L::W1Bpser;
                        decided = true;
                    } else if x0 < 0.1 && (x0 * b0).powf(a0) <= 0.7 {
                        lab = L::WBpser;
                        decided = true;
                    } else if b0 > 15.0 {
                        w1 = 0.0;
                        lab = L::L131;
                        decided = true;
                    }
                } else if a0 >= min(0.2, b0) {
                    lab = L::WBpser;
                    decided = true;
                } else if x0.powf(a0) <= 0.9 {
                    lab = L::WBpser;
                    decided = true;
                } else if x0 >= 0.3 {
                    lab = L::W1Bpser;
                    decided = true;
                }
                if !decided {
                    n = 20;
                    w1 = bup(b0, a0, y0, x0, n, eps, false);
                    did_bup = true;
                    b0 += n as f64;
                    lab = L::L131;
                }
            }
        } else {
            lambda = if (a + b).is_finite() {
                if a > b {
                    (a + b) * y - b
                } else {
                    a - (a + b) * x
                }
            } else {
                a * y - b * x
            };
            do_swap = lambda < 0.0;
            if do_swap {
                lambda = -lambda;
                a0 = b;
                x0 = y;
                b0 = a;
                y0 = x;
            } else {
                a0 = a;
                x0 = x;
                b0 = b;
                y0 = y;
            }
            if b0 < 40.0 {
                if b0 * x0 <= 0.7 || (log_p && lambda > 650.0) {
                    lab = L::WBpser;
                } else {
                    lab = L::L140;
                }
            } else if a0 > b0 {
                if b0 <= 100.0 || lambda > b0 * 0.03 {
                    lab = L::Bfrac;
                } else {
                    lab = L::End;
                    w = basym(a0, b0, lambda, eps * 100.0, log_p);
                    w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
                }
            } else if a0 <= 100.0 || lambda > a0 * 0.03 {
                lab = L::Bfrac;
            } else {
                lab = L::End;
                w = basym(a0, b0, lambda, eps * 100.0, log_p);
                w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
            }
        }
        loop {
            match lab {
                L::L131 => {
                    bgrat(b0, a0, y0, x0, &mut w1, 15.0 * eps, &mut ierr1, false);
                    if w1 == 0.0 || (0.0 < w1 && w1 < DBL_MIN) {
                        if did_bup {
                            w1 = bup(b0 - n as f64, a0, y0, x0, n, eps, true);
                        } else {
                            w1 = f64::NEG_INFINITY;
                        }
                        bgrat(b0, a0, y0, x0, &mut w1, 15.0 * eps, &mut ierr1, true);
                        if ierr1 != 0 {
                            ierr = 10 + ierr1;
                        }
                        lab = L::EndFromW1Log;
                        continue;
                    }
                    if ierr1 != 0 {
                        ierr = 10 + ierr1;
                    }
                    lab = L::EndFromW1;
                }
                L::WBpser => {
                    w = bpser(a0, b0, x0, eps, log_p);
                    w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
                    lab = L::End;
                }
                L::W1Bpser => {
                    w1 = bpser(b0, a0, y0, eps, log_p);
                    w = if log_p {
                        r_log1_exp(w1)
                    } else {
                        0.5 - w1 + 0.5
                    };
                    lab = L::End;
                }
                L::Bfrac => {
                    w = bfrac(a0, b0, x0, y0, lambda, eps * 15.0, log_p);
                    w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
                    lab = L::End;
                }
                L::L140 => {
                    n = b0 as i32;
                    b0 -= n as f64;
                    if b0 == 0.0 {
                        n -= 1;
                        b0 = 1.0;
                    }
                    w = bup(b0, a0, y0, x0, n, eps, false);
                    if w < DBL_MIN && log_p {
                        b0 += n as f64;
                        lab = L::WBpser;
                        continue;
                    }
                    if x0 <= 0.7 {
                        w += bpser(a0, b0, x0, eps, false);
                        lab = L::EndFromW;
                        continue;
                    }
                    if a0 <= 15.0 {
                        n = 20;
                        w += bup(a0, b0, x0, y0, n, eps, false);
                        a0 += n as f64;
                    }
                    bgrat(a0, b0, x0, y0, &mut w, 15.0 * eps, &mut ierr1, false);
                    if ierr1 != 0 {
                        ierr = 10 + ierr1;
                    }
                    lab = L::EndFromW;
                }
                L::EndFromW => {
                    if log_p {
                        w1 = (-w).ln_1p();
                        w = w.ln();
                    } else {
                        w1 = 0.5 - w + 0.5;
                    }
                    lab = L::End;
                }
                L::EndFromW1 => {
                    if log_p {
                        w = (-w1).ln_1p();
                        w1 = w1.ln();
                    } else {
                        w = 0.5 - w1 + 0.5;
                    }
                    lab = L::End;
                }
                L::EndFromW1Log => {
                    if log_p {
                        w = r_log1_exp(w1);
                    } else {
                        w = -w1.exp_m1();
                        w1 = w1.exp();
                    }
                    lab = L::End;
                }
                L::End => {
                    if do_swap {
                        std::mem::swap(&mut w, &mut w1);
                    }
                    return (w, w1, ierr);
                }
            }
        }
    }

    fn fpser(a: f64, b: f64, x: f64, eps: f64, log_p: bool) -> f64 {
        let mut ans;
        let mut t;
        if log_p {
            ans = a * x.ln();
        } else if a > eps * 0.001 {
            t = a * x.ln();
            if t < exparg(1) {
                return 0.0;
            }
            ans = t.exp();
        } else {
            ans = 1.0;
        }
        if log_p {
            ans += b.ln() - a.ln();
        } else {
            ans *= b / a;
        }
        let tol = eps / a;
        let mut an = a + 1.0;
        t = x;
        let mut s = t / an;
        loop {
            an += 1.0;
            t *= x;
            let c = t / an;
            s += c;
            if c.abs() <= tol {
                break;
            }
        }
        if log_p {
            ans += (a * s).ln_1p();
        } else {
            ans *= a * s + 1.0;
        }
        ans
    }

    fn apser(a: f64, b: f64, x: f64, eps: f64) -> f64 {
        let g = 0.577215664901533;
        let bx = b * x;
        let mut t = x - bx;
        let c = if b * eps <= 0.02 {
            x.ln() + psi(b) + g + t
        } else {
            bx.ln() + g + t
        };
        let tol = eps * 5.0 * c.abs();
        let mut j = 1.0;
        let mut s = 0.0;
        loop {
            j += 1.0;
            t *= x - bx / j;
            let aj = t / j;
            s += aj;
            if aj.abs() <= tol {
                break;
            }
        }
        -a * (c + s)
    }

    fn bpser(a: f64, b: f64, x: f64, eps: f64, log_p: bool) -> f64 {
        let mut ans;
        let (mut c, mut t, mut u, mut z);
        if x == 0.0 {
            return d0(log_p);
        }
        let a0 = min(a, b);
        if a0 >= 1.0 {
            z = a * x.ln() - betaln(a, b);
            ans = if log_p { z - a.ln() } else { z.exp() / a };
        } else {
            let mut b0 = max(a, b);
            if b0 < 8.0 {
                if b0 <= 1.0 {
                    if log_p {
                        ans = a * x.ln();
                    } else {
                        ans = x.powf(a);
                        if ans == 0.0 {
                            return ans;
                        }
                    }
                    let apb = a + b;
                    if apb > 1.0 {
                        u = a + b - 1.0;
                        z = (gam1(u) + 1.0) / apb;
                    } else {
                        z = gam1(apb) + 1.0;
                    }
                    c = (gam1(a) + 1.0) * (gam1(b) + 1.0) / z;
                    if log_p {
                        ans += (c * (b / apb)).ln();
                    } else {
                        ans *= c * (b / apb);
                    }
                } else {
                    u = gamln1(a0);
                    let m = (b0 - 1.0) as i32;
                    if m >= 1 {
                        c = 1.0;
                        for _ in 1..=m {
                            b0 += -1.0;
                            c *= b0 / (a0 + b0);
                        }
                        u += c.ln();
                    }
                    z = a * x.ln() - u;
                    b0 += -1.0;
                    let apb = a0 + b0;
                    if apb > 1.0 {
                        u = a0 + b0 - 1.0;
                        t = (gam1(u) + 1.0) / apb;
                    } else {
                        t = gam1(apb) + 1.0;
                    }
                    if log_p {
                        ans = z + (a0 / a).ln() + gam1(b0).ln_1p() - t.ln();
                    } else {
                        ans = z.exp() * (a0 / a) * (gam1(b0) + 1.0) / t;
                    }
                }
            } else {
                u = gamln1(a0) + algdiv(a0, b0);
                z = a * x.ln() - u;
                if log_p {
                    ans = z + (a0 / a).ln();
                } else {
                    ans = a0 / a * z.exp();
                }
            }
        }
        if ans == d0(log_p) || (!log_p && a <= eps * 0.1) {
            return ans;
        }
        let tol = eps / a;
        let mut n = 0.0;
        let mut sum = 0.0;
        let mut w;
        c = 1.0;
        loop {
            n += 1.0;
            c *= (0.5 - b / n + 0.5) * x;
            w = c / (a + n);
            sum += w;
            if !(n < 1e7 && w.abs() > tol) {
                break;
            }
        }
        if log_p {
            if a * sum > -1.0 {
                ans += (a * sum).ln_1p();
            } else {
                ans = f64::NEG_INFINITY;
            }
        } else if a * sum > -1.0 {
            ans *= a * sum + 1.0;
        } else {
            ans = 0.0;
        }
        ans
    }

    fn bup(a: f64, b: f64, x: f64, y: f64, n: i32, eps: f64, give_log: bool) -> f64 {
        let apb = a + b;
        let ap1 = a + 1.0;
        let mu;
        let mut d;
        let mut k;
        if n > 1 && a >= 1.0 && apb >= ap1 * 1.1 {
            let mut m = exparg(1).abs() as i32;
            k = exparg(0) as i32;
            if m > k {
                m = k;
            }
            mu = m;
            d = (-(mu as f64)).exp();
        } else {
            mu = 0;
            d = 1.0;
        }
        let mut ret_val = if give_log {
            brcmp1(mu, a, b, x, y, true) - a.ln()
        } else {
            brcmp1(mu, a, b, x, y, false) / a
        };
        if n == 1 || (give_log && ret_val == f64::NEG_INFINITY) || (!give_log && ret_val == 0.0) {
            return ret_val;
        }
        let nm1 = n - 1;
        let mut w = d;
        k = 0;
        if b > 1.0 {
            if y > 1e-4 {
                let r = (b - 1.0) * x / y - a;
                if r >= 1.0 {
                    k = if r < nm1 as f64 { r as i32 } else { nm1 };
                }
            } else {
                k = nm1;
            }
            for i in 0..k {
                let l = i as f64;
                d *= (apb + l) / (ap1 + l) * x;
                w += d;
            }
        }
        for i in k..nm1 {
            let l = i as f64;
            d *= (apb + l) / (ap1 + l) * x;
            w += d;
            if d <= eps * w {
                break;
            }
        }
        if give_log {
            ret_val += w.ln();
        } else {
            ret_val *= w;
        }
        ret_val
    }

    fn bfrac(a: f64, b: f64, x: f64, y: f64, lambda: f64, eps: f64, log_p: bool) -> f64 {
        if !lambda.is_finite() {
            return f64::NAN;
        }
        let brc = brcomp(a, b, x, y, log_p);
        if brc.is_nan() {
            return f64::NAN;
        }
        if !log_p && brc == 0.0 {
            return 0.0;
        }
        let c = lambda + 1.0;
        let c0 = b / a;
        let c1 = 1.0 / a + 1.0;
        let yp1 = y + 1.0;
        let mut n = 0.0;
        let mut p = 1.0;
        let mut s = a + 1.0;
        let mut an = 0.0;
        let mut bn = 1.0;
        let mut anp1 = 1.0;
        let mut bnp1 = c / c1;
        let mut r = c1 / c;
        loop {
            n += 1.0;
            let mut t = n / a;
            let w = n * (b - n) * x;
            let mut e = a / s;
            let alpha = p * (p + c0) * e * e * (w * x);
            e = (t + 1.0) / (c1 + t + t);
            let beta = n + w / s + e * (c + n * yp1);
            p = t + 1.0;
            s += 2.0;
            t = alpha * an + beta * anp1;
            an = anp1;
            anp1 = t;
            t = alpha * bn + beta * bnp1;
            bn = bnp1;
            bnp1 = t;
            let r0 = r;
            r = anp1 / bnp1;
            if (r - r0).abs() <= eps * r {
                break;
            }
            an /= bnp1;
            bn /= bnp1;
            anp1 = r;
            bnp1 = 1.0;
            if n >= 10000.0 {
                break;
            }
        }
        if log_p { brc + r.ln() } else { brc * r }
    }

    fn brcomp(a: f64, b: f64, x: f64, y: f64, log_p: bool) -> f64 {
        let const_: f64 = 0.398942280401433;
        let (mut c, mut u, mut z);
        if x == 0.0 || y == 0.0 {
            return d0(log_p);
        }
        let a0 = min(a, b);
        if a0 < 8.0 {
            let (lnx, lny);
            if x <= 0.375 {
                lnx = x.ln();
                lny = alnrel(-x);
            } else if y > 0.375 {
                lnx = x.ln();
                lny = y.ln();
            } else {
                lnx = alnrel(-y);
                lny = y.ln();
            }
            z = a * lnx + b * lny;
            if a0 >= 1.0 {
                z -= betaln(a, b);
                return d_exp(z, log_p);
            }
            let mut b0 = max(a, b);
            if b0 >= 8.0 {
                u = gamln1(a0) + algdiv(a0, b0);
                return if log_p {
                    a0.ln() + (z - u)
                } else {
                    a0 * (z - u).exp()
                };
            }
            if b0 <= 1.0 {
                let e_z = d_exp(z, log_p);
                if !log_p && e_z == 0.0 {
                    return 0.0;
                }
                let apb = a + b;
                if apb > 1.0 {
                    u = a + b - 1.0;
                    z = (gam1(u) + 1.0) / apb;
                } else {
                    z = gam1(apb) + 1.0;
                }
                c = (gam1(a) + 1.0) * (gam1(b) + 1.0) / z;
                return if log_p {
                    e_z + (a0 * c).ln() - (a0 / b0).ln_1p()
                } else {
                    e_z * (a0 * c) / (a0 / b0 + 1.0)
                };
            }
            u = gamln1(a0);
            let n = (b0 - 1.0) as i32;
            if n >= 1 {
                c = 1.0;
                for _ in 1..=n {
                    b0 += -1.0;
                    c *= b0 / (a0 + b0);
                }
                u = c.ln() + u;
            }
            z -= u;
            b0 += -1.0;
            let apb = a0 + b0;
            let t;
            if apb > 1.0 {
                u = a0 + b0 - 1.0;
                t = (gam1(u) + 1.0) / apb;
            } else {
                t = gam1(apb) + 1.0;
            }
            if log_p {
                a0.ln() + z + gam1(b0).ln_1p() - t.ln()
            } else {
                a0 * z.exp() * (gam1(b0) + 1.0) / t
            }
        } else {
            let (h, x0, y0, lambda);
            if a <= b {
                h = a / b;
                x0 = h / (h + 1.0);
                y0 = 1.0 / (h + 1.0);
                lambda = a - (a + b) * x;
            } else {
                h = b / a;
                x0 = 1.0 / (h + 1.0);
                y0 = h / (h + 1.0);
                lambda = (a + b) * y - b;
            }
            let mut e = -lambda / a;
            if e.abs() > 0.6 {
                u = e - (x / x0).ln();
            } else {
                u = rlog1(e);
            }
            e = lambda / b;
            let v = if e.abs() <= 0.6 {
                rlog1(e)
            } else {
                e - (y / y0).ln()
            };
            z = if log_p {
                -(a * u + b * v)
            } else {
                (-(a * u + b * v)).exp()
            };
            if log_p {
                -M_LN_SQRT_2PI + 0.5 * (b * x0).ln() + z - bcorr(a, b)
            } else {
                const_ * (b * x0).sqrt() * z * (-bcorr(a, b)).exp()
            }
        }
    }

    fn brcmp1(mu: i32, a: f64, b: f64, x: f64, y: f64, give_log: bool) -> f64 {
        let const_: f64 = 0.398942280401433;
        let (mut c, t, mut u, v, mut z);
        let a0 = min(a, b);
        if a0 < 8.0 {
            let (lnx, lny);
            if x <= 0.375 {
                lnx = x.ln();
                lny = alnrel(-x);
            } else if y > 0.375 {
                lnx = x.ln();
                lny = y.ln();
            } else {
                lnx = alnrel(-y);
                lny = y.ln();
            }
            z = a * lnx + b * lny;
            if a0 >= 1.0 {
                z -= betaln(a, b);
                return esum(mu, z, give_log);
            }
            let mut b0 = max(a, b);
            if b0 >= 8.0 {
                u = gamln1(a0) + algdiv(a0, b0);
                return if give_log {
                    a0.ln() + esum(mu, z - u, true)
                } else {
                    a0 * esum(mu, z - u, false)
                };
            } else if b0 <= 1.0 {
                let ans = esum(mu, z, give_log);
                if ans == (if give_log { f64::NEG_INFINITY } else { 0.0 }) {
                    return ans;
                }
                let apb = a + b;
                if apb > 1.0 {
                    u = a + b - 1.0;
                    z = (gam1(u) + 1.0) / apb;
                } else {
                    z = gam1(apb) + 1.0;
                }
                c = if give_log {
                    gam1(a).ln_1p() + gam1(b).ln_1p() - z.ln()
                } else {
                    (gam1(a) + 1.0) * (gam1(b) + 1.0) / z
                };
                return if give_log {
                    ans + a0.ln() + c - (a0 / b0).ln_1p()
                } else {
                    ans * (a0 * c) / (a0 / b0 + 1.0)
                };
            }
            u = gamln1(a0);
            let n = (b0 - 1.0) as i32;
            if n >= 1 {
                c = 1.0;
                for _ in 1..=n {
                    b0 += -1.0;
                    c *= b0 / (a0 + b0);
                }
                u += c.ln();
            }
            z -= u;
            b0 += -1.0;
            let apb = a0 + b0;
            if apb > 1.0 {
                t = (gam1(apb - 1.0) + 1.0) / apb;
            } else {
                t = gam1(apb) + 1.0;
            }
            if give_log {
                a0.ln() + esum(mu, z, true) + gam1(b0).ln_1p() - t.ln()
            } else {
                a0 * esum(mu, z, false) * (gam1(b0) + 1.0) / t
            }
        } else {
            let (h, x0, y0, lambda);
            if a > b {
                h = b / a;
                x0 = 1.0 / (h + 1.0);
                y0 = h / (h + 1.0);
                lambda = (a + b) * y - b;
            } else {
                h = a / b;
                x0 = h / (h + 1.0);
                y0 = 1.0 / (h + 1.0);
                lambda = a - (a + b) * x;
            }
            let lx0 = -(b / a).ln_1p();
            let mut e = -lambda / a;
            if e.abs() > 0.6 {
                u = e - (x / x0).ln();
            } else {
                u = rlog1(e);
            }
            e = lambda / b;
            if e.abs() > 0.6 {
                v = e - (y / y0).ln();
            } else {
                v = rlog1(e);
            }
            z = esum(mu, -(a * u + b * v), give_log);
            if give_log {
                const_.ln() + (b.ln() + lx0) / 2.0 + z - bcorr(a, b)
            } else {
                const_ * (b * x0).sqrt() * z * (-bcorr(a, b)).exp()
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn bgrat(a: f64, b: f64, x: f64, y: f64, w: &mut f64, eps: f64, ierr: &mut i32, log_w: bool) {
        const NT: usize = 30;
        let mut c = [0.0f64; NT];
        let mut d = [0.0f64; NT];
        let bm1 = b - 0.5 - 0.5;
        let nu = a + bm1 * 0.5;
        let lnx = if y > 0.375 { x.ln() } else { alnrel(-y) };
        let z = -nu * lnx;
        if b * z == 0.0 {
            *ierr = 1;
            return;
        }
        let log_r = b.ln() + gam1(b).ln_1p() + b * z.ln() + nu * lnx;
        let log_u = log_r - (algdiv(b, a) + b * nu.ln());
        let u = log_u.exp();
        if log_u == f64::NEG_INFINITY {
            *ierr = 2;
            return;
        }
        let u_0 = u == 0.0;
        let l = if log_w {
            if *w == f64::NEG_INFINITY {
                0.0
            } else {
                (*w - log_u).exp()
            }
        } else if *w == 0.0 {
            0.0
        } else {
            (w.ln() - log_u).exp()
        };
        let q_r = grat_r(b, z, log_r, eps);
        let v = 0.25 / (nu * nu);
        let t2 = lnx * 0.25 * lnx;
        let mut j = q_r;
        let mut sum = j;
        let mut t = 1.0;
        let mut cn = 1.0;
        let mut n2 = 0.0;
        for n in 1..=NT {
            let bp2n = b + n2;
            j = (bp2n * (bp2n + 1.0) * j + (z + bp2n + 1.0) * t) * v;
            n2 += 2.0;
            t *= t2;
            cn /= n2 * (n2 + 1.0);
            let nm1 = n - 1;
            c[nm1] = cn;
            let mut s = 0.0;
            if n > 1 {
                let mut coef = b - n as f64;
                for i in 1..=nm1 {
                    s += coef * c[i - 1] * d[nm1 - i];
                    coef += b;
                }
            }
            d[nm1] = bm1 * cn + s / n as f64;
            let dj = d[nm1] * j;
            sum += dj;
            if sum <= 0.0 {
                *ierr = 3;
                return;
            }
            if dj.abs() <= eps * (sum + l) {
                *ierr = 0;
                break;
            } else if n == NT {
                *ierr = 4;
            }
        }
        if log_w {
            *w = logspace_add(*w, log_u + sum.ln());
        } else {
            *w += if u_0 {
                (log_u + sum.ln()).exp()
            } else {
                u * sum
            };
        }
    }

    fn grat_r(a: f64, x: f64, log_r: f64, eps: f64) -> f64 {
        if a * x == 0.0 {
            if x <= a { (-log_r).exp() } else { 0.0 }
        } else if a == 0.5 {
            if x < 0.25 {
                let p = erf__(x.sqrt());
                (0.5 - p + 0.5) * (-log_r).exp()
            } else {
                let sx = x.sqrt();
                erfc1(1, sx) / sx * M_SQRT_PI
            }
        } else if x < 1.1 {
            let mut an = 3.0;
            let mut c = x;
            let mut sum = x / (a + 3.0);
            let tol = eps * 0.1 / (a + 1.0);
            loop {
                an += 1.0;
                c *= -(x / an);
                let t = c / (a + an);
                sum += t;
                if t.abs() <= tol {
                    break;
                }
            }
            let j = a * x * ((sum / 6.0 - 0.5 / (a + 2.0)) * x + 1.0 / (a + 1.0));
            let z = a * x.ln();
            let h = gam1(a);
            let g = h + 1.0;
            if (x >= 0.25 && (a < x / 2.59)) || (z > -0.13394) {
                let l = rexpm1(z);
                let q = ((l + 0.5 + 0.5) * j - l) * g - h;
                if q <= 0.0 { 0.0 } else { q * (-log_r).exp() }
            } else {
                let p = z.exp() * g * (0.5 - j + 0.5);
                (0.5 - p + 0.5) * (-log_r).exp()
            }
        } else {
            let mut a2n_1 = 1.0;
            let mut a2n = 1.0;
            let mut b2n_1 = x;
            let mut b2n = x + (1.0 - a);
            let mut c = 1.0;
            let mut an0;
            loop {
                a2n_1 = x * a2n + c * a2n_1;
                b2n_1 = x * b2n + c * b2n_1;
                let am0 = a2n_1 / b2n_1;
                c += 1.0;
                let c_a = c - a;
                a2n = a2n_1 + c_a * a2n;
                b2n = b2n_1 + c_a * b2n;
                an0 = a2n / b2n;
                if (an0 - am0).abs() < eps * an0 {
                    break;
                }
            }
            an0
        }
    }

    fn basym(a: f64, b: f64, lambda: f64, eps: f64, log_p: bool) -> f64 {
        const NUM_IT: usize = 20;
        let e0 = 1.12837916709551;
        let e1 = 0.353553390593274;
        let ln_e0 = 0.120782237635245;
        let mut a0 = [0.0f64; NUM_IT + 1];
        let mut b0 = [0.0f64; NUM_IT + 1];
        let mut c = [0.0f64; NUM_IT + 1];
        let mut d = [0.0f64; NUM_IT + 1];
        let f = a * rlog1(-lambda / a) + b * rlog1(lambda / b);
        let t;
        if log_p {
            t = -f;
        } else {
            t = (-f).exp();
            if t == 0.0 {
                return 0.0;
            }
        }
        let z0 = f.sqrt();
        let z = z0 / e1 * 0.5;
        let z2 = f + f;
        let (h, r0, r1, w0);
        if a < b {
            h = a / b;
            r0 = 1.0 / (h + 1.0);
            r1 = (b - a) / b;
            w0 = 1.0 / (a * (h + 1.0)).sqrt();
        } else {
            h = b / a;
            r0 = 1.0 / (h + 1.0);
            r1 = (b - a) / a;
            w0 = 1.0 / (b * (h + 1.0)).sqrt();
        }
        a0[0] = r1 * 0.66666666666666663;
        c[0] = a0[0] * -0.5;
        d[0] = -c[0];
        let mut j0 = 0.5 / e0 * erfc1(1, z0);
        let mut j1 = e1;
        let mut sum = j0 + d[0] * w0 * j1;
        let mut s = 1.0;
        let h2 = h * h;
        let mut hn = 1.0;
        let mut w = w0;
        let mut znm1 = z;
        let mut zn = z2;
        let mut n = 2;
        while n <= NUM_IT {
            hn *= h2;
            a0[n - 1] = r0 * 2.0 * (h * hn + 1.0) / (n as f64 + 2.0);
            let np1 = n + 1;
            s += hn;
            a0[np1 - 1] = r1 * 2.0 * s / (n as f64 + 3.0);
            for i in n..=np1 {
                let r = (i as f64 + 1.0) * -0.5;
                b0[0] = r * a0[0];
                for m in 2..=i {
                    let mut bsum = 0.0;
                    for j in 1..m {
                        let mmj = m - j;
                        bsum += (j as f64 * r - mmj as f64) * a0[j - 1] * b0[mmj - 1];
                    }
                    b0[m - 1] = r * a0[m - 1] + bsum / m as f64;
                }
                c[i - 1] = b0[i - 1] / (i as f64 + 1.0);
                let mut dsum = 0.0;
                for j in 1..i {
                    dsum += d[i - j - 1] * c[j - 1];
                }
                d[i - 1] = -(dsum + c[i - 1]);
            }
            j0 = e1 * znm1 + (n as f64 - 1.0) * j0;
            j1 = e1 * zn + n as f64 * j1;
            znm1 *= z2;
            zn *= z2;
            w *= w0;
            let t0 = d[n - 1] * w * j0;
            w *= w0;
            let t1 = d[np1 - 1] * w * j1;
            sum += t0 + t1;
            if t0.abs() + t1.abs() <= eps * sum {
                break;
            }
            n += 2;
        }
        if log_p {
            ln_e0 + t - bcorr(a, b) + sum.ln()
        } else {
            let u = (-bcorr(a, b)).exp();
            e0 * t * u * sum
        }
    }

    fn exparg(l: i32) -> f64 {
        let lnb = 0.69314718055995;
        let m = if l == 0 { 1024 } else { -1021 - 1 };
        m as f64 * lnb * 0.99999
    }

    fn esum(mu: i32, x: f64, give_log: bool) -> f64 {
        if give_log {
            return x + mu as f64;
        }
        let w;
        if x > 0.0 {
            if mu > 0 {
                return (mu as f64).exp() * x.exp();
            }
            w = mu as f64 + x;
            if w < 0.0 {
                return (mu as f64).exp() * x.exp();
            }
        } else {
            if mu < 0 {
                return (mu as f64).exp() * x.exp();
            }
            w = mu as f64 + x;
            if w > 0.0 {
                return (mu as f64).exp() * x.exp();
            }
        }
        w.exp()
    }

    pub fn rexpm1(x: f64) -> f64 {
        let p1 = 9.14041914819518e-10;
        let p2 = 0.0238082361044469;
        let q1 = -0.499999999085958;
        let q2 = 0.107141568980644;
        let q3 = -0.0119041179760821;
        let q4 = 5.95130811860248e-4;
        if x.abs() <= 0.15 {
            x * (((p2 * x + p1) * x + 1.0) / ((((q4 * x + q3) * x + q2) * x + q1) * x + 1.0))
        } else {
            let w = x.exp();
            if x > 0.0 {
                w * (0.5 - 1.0 / w + 0.5)
            } else {
                w - 0.5 - 0.5
            }
        }
    }

    fn alnrel(a: f64) -> f64 {
        if a.abs() > 0.375 {
            return (1.0 + a).ln();
        }
        let p1 = -1.29418923021993;
        let p2 = 0.405303492862024;
        let p3 = -0.0178874546012214;
        let q1 = -1.62752256355323;
        let q2 = 0.747811014037616;
        let q3 = -0.0845104217945565;
        let t = a / (a + 2.0);
        let t2 = t * t;
        let w = (((p3 * t2 + p2) * t2 + p1) * t2 + 1.0) / (((q3 * t2 + q2) * t2 + q1) * t2 + 1.0);
        t * 2.0 * w
    }

    fn rlog1(x: f64) -> f64 {
        let a = 0.0566749439387324;
        let b = 0.0456512608815524;
        let p0 = 0.333333333333333;
        let p1 = -0.224696413112536;
        let p2 = 0.00620886815375787;
        let q1 = -1.27408923933623;
        let q2 = 0.354508718369557;
        if !(-0.39..=0.57).contains(&x) {
            let w = x + 0.5 + 0.5;
            return x - w.ln();
        }
        let (mut h, w1);
        if x < -0.18 {
            h = x + 0.3;
            h /= 0.7;
            w1 = a - h * 0.3;
        } else if x > 0.18 {
            h = x * 0.75 - 0.25;
            w1 = b + h / 3.0;
        } else {
            h = x;
            w1 = 0.0;
        }
        let r = h / (h + 2.0);
        let t = r * r;
        let w = ((p2 * t + p1) * t + p0) / ((q2 * t + q1) * t + 1.0);
        t * 2.0 * (1.0 / (1.0 - r) - r * w) + w1
    }

    const ERF_A: [f64; 5] = [
        7.7105849500132e-5,
        -0.00133733772997339,
        0.0323076579225834,
        0.0479137145607681,
        0.128379167095513,
    ];
    const ERF_B: [f64; 3] = [0.00301048631703895, 0.0538971687740286, 0.375795757275549];
    const ERF_P: [f64; 8] = [
        -1.36864857382717e-7,
        0.564195517478974,
        7.21175825088309,
        43.1622272220567,
        152.98928504694,
        339.320816734344,
        451.918953711873,
        300.459261020162,
    ];
    const ERF_Q: [f64; 8] = [
        1.0,
        12.7827273196294,
        77.0001529352295,
        277.585444743988,
        638.980264465631,
        931.35409485061,
        790.950925327898,
        300.459260956983,
    ];
    const ERF_R: [f64; 5] = [
        2.10144126479064,
        26.2370141675169,
        21.3688200555087,
        4.6580782871847,
        0.282094791773523,
    ];
    const ERF_S: [f64; 4] = [
        94.153775055546,
        187.11481179959,
        99.0191814623914,
        18.0124575948747,
    ];

    fn erf__(x: f64) -> f64 {
        let c = 0.564189583547756;
        let (a, b, p, q, r, s) = (&ERF_A, &ERF_B, &ERF_P, &ERF_Q, &ERF_R, &ERF_S);
        let ax = x.abs();
        if ax <= 0.5 {
            let t = x * x;
            let top = (((a[0] * t + a[1]) * t + a[2]) * t + a[3]) * t + a[4] + 1.0;
            let bot = ((b[0] * t + b[1]) * t + b[2]) * t + 1.0;
            return x * (top / bot);
        }
        if ax <= 4.0 {
            let top = ((((((p[0] * ax + p[1]) * ax + p[2]) * ax + p[3]) * ax + p[4]) * ax + p[5])
                * ax
                + p[6])
                * ax
                + p[7];
            let bot = ((((((q[0] * ax + q[1]) * ax + q[2]) * ax + q[3]) * ax + q[4]) * ax + q[5])
                * ax
                + q[6])
                * ax
                + q[7];
            let rr = 0.5 - (-x * x).exp() * top / bot + 0.5;
            return if x < 0.0 { -rr } else { rr };
        }
        if ax >= 5.8 {
            return if x > 0.0 { 1.0 } else { -1.0 };
        }
        let x2 = x * x;
        let mut t = 1.0 / x2;
        let top = (((r[0] * t + r[1]) * t + r[2]) * t + r[3]) * t + r[4];
        let bot = (((s[0] * t + s[1]) * t + s[2]) * t + s[3]) * t + 1.0;
        t = (c - top / (x2 * bot)) / ax;
        let rr = 0.5 - (-x2).exp() * t + 0.5;
        if x < 0.0 { -rr } else { rr }
    }

    fn erfc1(ind: i32, x: f64) -> f64 {
        let c = 0.564189583547756;
        let (a, b, p, q, r, s) = (&ERF_A, &ERF_B, &ERF_P, &ERF_Q, &ERF_R, &ERF_S);
        let mut ret_val;
        let ax = x.abs();
        if ax <= 0.5 {
            let t = x * x;
            let top = (((a[0] * t + a[1]) * t + a[2]) * t + a[3]) * t + a[4] + 1.0;
            let bot = ((b[0] * t + b[1]) * t + b[2]) * t + 1.0;
            ret_val = 0.5 - x * (top / bot) + 0.5;
            if ind != 0 {
                ret_val *= t.exp();
            }
            return ret_val;
        }
        if ax <= 4.0 {
            let top = ((((((p[0] * ax + p[1]) * ax + p[2]) * ax + p[3]) * ax + p[4]) * ax + p[5])
                * ax
                + p[6])
                * ax
                + p[7];
            let bot = ((((((q[0] * ax + q[1]) * ax + q[2]) * ax + q[3]) * ax + q[4]) * ax + q[5])
                * ax
                + q[6])
                * ax
                + q[7];
            ret_val = top / bot;
        } else {
            if x <= -5.6 {
                ret_val = 2.0;
                if ind != 0 {
                    ret_val = (x * x).exp() * 2.0;
                }
                return ret_val;
            }
            if ind == 0 && (x > 100.0 || x * x > -exparg(1)) {
                return 0.0;
            }
            let t = 1.0 / (x * x);
            let top = (((r[0] * t + r[1]) * t + r[2]) * t + r[3]) * t + r[4];
            let bot = (((s[0] * t + s[1]) * t + s[2]) * t + s[3]) * t + 1.0;
            ret_val = (c - t * top / bot) / ax;
        }
        if ind != 0 {
            if x < 0.0 {
                ret_val = (x * x).exp() * 2.0 - ret_val;
            }
        } else {
            let w = x * x;
            let t = w;
            let e = w - t;
            ret_val = (0.5 - e + 0.5) * (-t).exp() * ret_val;
            if x < 0.0 {
                ret_val = 2.0 - ret_val;
            }
        }
        ret_val
    }

    fn gam1(a: f64) -> f64 {
        let mut t = a;
        let d = a - 0.5;
        if d > 0.0 {
            t = d - 0.5;
        }
        if t < 0.0 {
            let r = [
                -0.422784335098468,
                -0.771330383816272,
                -0.244757765222226,
                0.118378989872749,
                9.30357293360349e-4,
                -0.0118290993445146,
                0.00223047661158249,
                2.66505979058923e-4,
                -1.32674909766242e-4,
            ];
            let s1 = 0.273076135303957;
            let s2 = 0.0559398236957378;
            let top = (((((((r[8] * t + r[7]) * t + r[6]) * t + r[5]) * t + r[4]) * t + r[3]) * t
                + r[2])
                * t
                + r[1])
                * t
                + r[0];
            let bot = (s2 * t + s1) * t + 1.0;
            let w = top / bot;
            if d > 0.0 {
                t * w / a
            } else {
                a * (w + 0.5 + 0.5)
            }
        } else if t == 0.0 {
            0.0
        } else {
            let p = [
                0.577215664901533,
                -0.409078193005776,
                -0.230975380857675,
                0.0597275330452234,
                0.0076696818164949,
                -0.00514889771323592,
                5.89597428611429e-4,
            ];
            let q = [
                1.0,
                0.427569613095214,
                0.158451672430138,
                0.0261132021441447,
                0.00423244297896961,
            ];
            let top =
                (((((p[6] * t + p[5]) * t + p[4]) * t + p[3]) * t + p[2]) * t + p[1]) * t + p[0];
            let bot = (((q[4] * t + q[3]) * t + q[2]) * t + q[1]) * t + 1.0;
            let w = top / bot;
            if d > 0.0 {
                t / a * (w - 0.5 - 0.5)
            } else {
                a * w
            }
        }
    }

    fn gamln1(a: f64) -> f64 {
        if a < 0.6 {
            let p0 = 0.577215664901533;
            let p1 = 0.844203922187225;
            let p2 = -0.168860593646662;
            let p3 = -0.780427615533591;
            let p4 = -0.402055799310489;
            let p5 = -0.0673562214325671;
            let p6 = -0.00271935708322958;
            let q1 = 2.88743195473681;
            let q2 = 3.12755088914843;
            let q3 = 1.56875193295039;
            let q4 = 0.361951990101499;
            let q5 = 0.0325038868253937;
            let q6 = 6.67465618796164e-4;
            let w = ((((((p6 * a + p5) * a + p4) * a + p3) * a + p2) * a + p1) * a + p0)
                / ((((((q6 * a + q5) * a + q4) * a + q3) * a + q2) * a + q1) * a + 1.0);
            -a * w
        } else {
            let r0 = 0.422784335098467;
            let r1 = 0.848044614534529;
            let r2 = 0.565221050691933;
            let r3 = 0.156513060486551;
            let r4 = 0.017050248402265;
            let r5 = 4.97958207639485e-4;
            let s1 = 1.24313399877507;
            let s2 = 0.548042109832463;
            let s3 = 0.10155218743983;
            let s4 = 0.00713309612391;
            let s5 = 1.16165475989616e-4;
            let x = a - 0.5 - 0.5;
            let w = (((((r5 * x + r4) * x + r3) * x + r2) * x + r1) * x + r0)
                / (((((s5 * x + s4) * x + s3) * x + s2) * x + s1) * x + 1.0);
            x * w
        }
    }

    fn psi(mut x: f64) -> f64 {
        let piov4 = 0.785398163397448;
        let dx0 = 1.461632144968362341262659542325721325;
        let p1 = [
            0.0089538502298197,
            4.77762828042627,
            142.441585084029,
            1186.45200713425,
            3633.51846806499,
            4138.10161269013,
            1305.60269827897,
        ];
        let q1 = [
            44.8452573429826,
            520.752771467162,
            2210.0079924783,
            3641.27349079381,
            1908.310765963,
            6.91091682714533e-6,
        ];
        let p2 = [
            -2.12940445131011,
            -7.01677227766759,
            -4.48616543918019,
            -0.648157123766197,
        ];
        let q2 = [
            32.2703493791143,
            89.2920700481861,
            54.6117738103215,
            7.77788548522962,
        ];
        let mut xmax1 = i32::MAX as f64;
        let d2 = 0.5 / (0.5 * f64::EPSILON);
        if xmax1 > d2 {
            xmax1 = d2;
        }
        let xsmall = 1e-9;
        let mut aug = 0.0;
        if x < 0.5 {
            if x.abs() <= xsmall {
                if x == 0.0 {
                    return 0.0;
                }
                aug = -1.0 / x;
            } else {
                let mut w = -x;
                let mut sgn = piov4;
                if w <= 0.0 {
                    w = -w;
                    sgn = -sgn;
                }
                if w >= xmax1 {
                    return 0.0;
                }
                let mut nq = w as i32;
                w -= nq as f64;
                nq = (w * 4.0) as i32;
                w = (w - nq as f64 * 0.25) * 4.0;
                let mut n = nq / 2;
                if n + n != nq {
                    w = 1.0 - w;
                }
                let z = piov4 * w;
                let mut m = n / 2;
                if m + m != n {
                    sgn = -sgn;
                }
                n = (nq + 1) / 2;
                m = n / 2;
                m += m;
                if m == n {
                    if z == 0.0 {
                        return 0.0;
                    }
                    aug = sgn * (z.cos() / z.sin() * 4.0);
                } else {
                    aug = sgn * (z.sin() / z.cos() * 4.0);
                }
            }
            x = 1.0 - x;
        }
        if x <= 3.0 {
            let mut den = x;
            let mut upper = p1[0] * x;
            for i in 1..=5 {
                den = (den + q1[i - 1]) * x;
                upper = (upper + p1[i]) * x;
            }
            den = (upper + p1[6]) / (den + q1[5]);
            let xmx0 = x - dx0;
            return den * xmx0 + aug;
        }
        if x < xmax1 {
            let w = 1.0 / (x * x);
            let mut den = w;
            let mut upper = p2[0] * w;
            for i in 1..=3 {
                den = (den + q2[i - 1]) * w;
                upper = (upper + p2[i]) * w;
            }
            aug = upper / (den + q2[3]) - 0.5 / x + aug;
        }
        aug + x.ln()
    }

    fn betaln(a0: f64, b0: f64) -> f64 {
        let e = 0.918938533204673;
        let mut a = min(a0, b0);
        let mut b = max(a0, b0);
        if a < 8.0 {
            if a < 1.0 {
                if b < 8.0 {
                    return gamln(a) + (gamln(b) - gamln(a + b));
                } else {
                    return gamln(a) + algdiv(a, b);
                }
            }
            let w;
            if a < 2.0 {
                if b <= 2.0 {
                    return gamln(a) + gamln(b) - gsumln(a, b);
                }
                if b < 8.0 {
                    w = 0.0;
                    // L40
                    let n = (b - 1.0) as i32;
                    let mut z = 1.0;
                    for _ in 1..=n {
                        b += -1.0;
                        z *= b / (a + b);
                    }
                    return w + z.ln() + (gamln(a) + (gamln(b) - gsumln(a, b)));
                }
                return gamln(a) + algdiv(a, b);
            }
            if b <= 1e3 {
                let n = (a - 1.0) as i32;
                let mut ww = 1.0;
                for _ in 1..=n {
                    a += -1.0;
                    let h = a / b;
                    ww *= h / (h + 1.0);
                }
                let w = ww.ln();
                if b >= 8.0 {
                    return w + gamln(a) + algdiv(a, b);
                }
                let n = (b - 1.0) as i32;
                let mut z = 1.0;
                for _ in 1..=n {
                    b += -1.0;
                    z *= b / (a + b);
                }
                w + z.ln() + (gamln(a) + (gamln(b) - gsumln(a, b)))
            } else {
                let n = (a - 1.0) as i32;
                let mut w = 1.0;
                for _ in 1..=n {
                    a += -1.0;
                    w *= a / (a / b + 1.0);
                }
                w.ln() - n as f64 * b.ln() + (gamln(a) + algdiv(a, b))
            }
        } else {
            let w = bcorr(a, b);
            let h = a / b;
            let u = -(a - 0.5) * (h / (h + 1.0)).ln();
            let v = b * alnrel(h);
            if u > v {
                b.ln() * -0.5 + e + w - v - u
            } else {
                b.ln() * -0.5 + e + w - u - v
            }
        }
    }

    fn gsumln(a: f64, b: f64) -> f64 {
        let x = a + b - 2.0;
        if x <= 0.25 {
            return gamln1(x + 1.0);
        }
        if x <= 1.25 {
            return gamln1(x) + alnrel(x);
        }
        gamln1(x - 1.0) + (x * (x + 1.0)).ln()
    }

    const C0: f64 = 0.0833333333333333;
    const C1: f64 = -0.00277777777760991;
    const C2: f64 = 7.9365066682539e-4;
    const C3: f64 = -5.9520293135187e-4;
    const C4: f64 = 8.37308034031215e-4;
    const C5: f64 = -0.00165322962780713;

    fn bcorr(a0: f64, b0: f64) -> f64 {
        let a = min(a0, b0);
        let b = max(a0, b0);
        let h = a / b;
        let c = h / (h + 1.0);
        let x = 1.0 / (h + 1.0);
        let x2 = x * x;
        let s3 = x + x2 + 1.0;
        let s5 = x + x2 * s3 + 1.0;
        let s7 = x + x2 * s5 + 1.0;
        let s9 = x + x2 * s7 + 1.0;
        let s11 = x + x2 * s9 + 1.0;
        let mut r1 = 1.0 / b;
        let mut t = r1 * r1;
        let mut w =
            ((((C5 * s11 * t + C4 * s9) * t + C3 * s7) * t + C2 * s5) * t + C1 * s3) * t + C0;
        w *= c / b;
        r1 = 1.0 / a;
        t = r1 * r1;
        (((((C5 * t + C4) * t + C3) * t + C2) * t + C1) * t + C0) / a + w
    }

    fn algdiv(a: f64, b: f64) -> f64 {
        let (c, d, h, x);
        if a > b {
            h = b / a;
            c = 1.0 / (h + 1.0);
            x = h / (h + 1.0);
            d = a + (b - 0.5);
        } else {
            h = a / b;
            c = h / (h + 1.0);
            x = 1.0 / (h + 1.0);
            d = b + (a - 0.5);
        }
        let x2 = x * x;
        let s3 = x + x2 + 1.0;
        let s5 = x + x2 * s3 + 1.0;
        let s7 = x + x2 * s5 + 1.0;
        let s9 = x + x2 * s7 + 1.0;
        let s11 = x + x2 * s9 + 1.0;
        let t = 1.0 / (b * b);
        let mut w =
            ((((C5 * s11 * t + C4 * s9) * t + C3 * s7) * t + C2 * s5) * t + C1 * s3) * t + C0;
        w *= c / b;
        let u = d * alnrel(a / b);
        let v = a * (b.ln() - 1.0);
        if u > v { w - v - u } else { w - u - v }
    }

    fn gamln(a: f64) -> f64 {
        let d = 0.418938533204673;
        if a <= 0.8 {
            gamln1(a) - a.ln()
        } else if a <= 2.25 {
            gamln1(a - 0.5 - 0.5)
        } else if a < 10.0 {
            let n = (a - 1.25) as i32;
            let mut t = a;
            let mut w = 1.0;
            for _ in 1..=n {
                t += -1.0;
                w *= t;
            }
            gamln1(t - 1.0) + w.ln()
        } else {
            let t = 1.0 / (a * a);
            let w = (((((C5 * t + C4) * t + C3) * t + C2) * t + C1) * t + C0) / a;
            d + w + (a - 0.5) * (a.ln() - 1.0)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// compares against values R printed with %.17g
    /// (reference/data/t15/gen_rmath.R, gen_sum.R); skipped if absent
    #[test]
    fn matches_r() {
        let path = "/home/user/reference/data/t15/rmath_cases.tsv";
        let Ok(txt) = std::fs::read_to_string(path) else {
            return;
        };
        let mut worst: std::collections::BTreeMap<String, (f64, String)> = Default::default();
        for line in txt.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            if f[0] == "strtod" {
                let got = r_strtod(f[1], false).unwrap();
                let want: f64 = f[2].parse().unwrap();
                let e = worst
                    .entry("strtod".to_string())
                    .or_insert((0.0, String::new()));
                if got != want {
                    *e = (1.0, format!("{} got {:e}", line, got));
                }
                continue;
            }
            let a: Vec<f64> = f[1].split(',').map(|v| v.parse().unwrap()).collect();
            let want: f64 = f[2].parse().unwrap();
            let b = |i: usize| a[i] != 0.0;
            let got = match f[0] {
                "pt" => pt(a[0], a[1], b(2), b(3)),
                "qt" => qt(a[0], a[1], b(2), b(3)),
                "pf" => pf(a[0], a[1], a[2], b(3), b(4)),
                "pchisq" => pchisq(a[0], a[1], b(2), b(3)),
                "pgamma" => pgamma(a[0], a[1], 1.0, b(2), b(3)),
                "qgamma" => qgamma(a[0], a[1], 1.0, b(2), b(3)),
                "pnorm" => pnorm(a[0], 0.0, 1.0, b(1), b(2)),
                "qnorm" => qnorm(a[0], 0.0, 1.0, b(1), b(2)),
                "dnbinom" => dnbinom_mu(a[0], a[1], a[2], false),
                "digamma" => digamma(a[0]),
                "trigamma" => trigamma(a[0]),
                "psigamma2" => psigamma(a[0], 2.0),
                "lgamma" => lgammafn(a[0]),
                "pbeta" => pbeta(a[0], a[1], a[2], true, false),
                "sum" => rsum(&a),
                "mean" => rmean(&a),
                "rowMeans" => {
                    let mut s = LSum::new();
                    for &v in &a {
                        s.add(v);
                    }
                    s.div(a.len() as f64)
                }
                _ => continue,
            };
            let rel = if got == want || (got.is_nan() && want.is_nan()) {
                0.0
            } else {
                ((got - want) / want).abs()
            };
            let e = worst
                .entry(f[0].to_string())
                .or_insert((0.0, String::new()));
            if !(rel <= e.0) {
                *e = (rel, format!("{} got {:e} want {:e}", line, got, want));
            }
        }
        let mut bad = false;
        for (k, (r, l)) in &worst {
            eprintln!("{k}: max rel {r:e}  {l}");
            if !(*r < 1e-13) {
                bad = true;
            }
        }
        assert!(!bad);
    }
}
