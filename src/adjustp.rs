//! adjustPvalueMatrix.pl: Benjamini-Hochberg correction of every value in a
//! matrix (first row and first column are labels). HOMER calls R's
//! p.adjust and writes R's numbers back unchanged; `-homer` uses HOMER's own
//! Statistics::benjaminiFDR instead.

use crate::annotate::{perl_fmt, perl_num};
use crate::rfmt::{p_adjust_bh, r_num};

fn print_cmd() -> ! {
    eprint!(
        "\n\tOptions:\n\t\t-i <inputFile>\n\t\t-logp (input values are logp values)\n\
\t\t\t-inbase <#> (log base for logp - def: 10)\n\t\t\t-outbase <#> (log base for logp - def: 10)\n\
\t\t-flip (flip direction on logp values)\n\t\t-homer (Use homer's BH correction instead of R)\n\n"
    );
    std::process::exit(0);
}

/// Perl's split /\t/: trailing empty fields dropped
fn split_tabs(l: &str) -> Vec<&str> {
    let mut v: Vec<&str> = l.split('\t').collect();
    while v.last() == Some(&"") {
        v.pop();
    }
    v
}

/// R's read.delim on the column of values: a number, NA, or (anything
/// else) a column R cannot adjust
fn r_value(s: &str) -> Result<Option<f64>, ()> {
    let t = s.trim();
    if t == "NA" || t.is_empty() {
        return Ok(None);
    }
    match t {
        "Inf" | "inf" => return Ok(Some(f64::INFINITY)),
        "-Inf" | "-inf" => return Ok(Some(f64::NEG_INFINITY)),
        "NaN" => return Ok(Some(f64::NAN)),
        _ => {}
    }
    t.parse::<f64>().map(Some).map_err(|_| ())
}

/// Statistics::benjaminiFDR
fn homer_bh(p: &[f64]) -> Vec<f64> {
    let n = p.len();
    let mut order: Vec<(f64, usize, f64)> =
        p.iter().enumerate().map(|(i, &v)| (v, i, 1.0)).collect();
    order.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let mut last_fdr = -1e10;
    let mut last_index: i64 = -1;
    for i in 0..n {
        if i + 1 < n && order[i + 1].0 == order[i].0 {
            continue;
        }
        let mut fdr = order[i].0 * n as f64 / (i + 1) as f64;
        if fdr < last_fdr {
            fdr = last_fdr;
        }
        if fdr > 1.0 {
            fdr = 1.0;
        }
        let mut j = i as i64;
        while j > last_index {
            order[j as usize].2 = fdr;
            j -= 1;
        }
        last_fdr = fdr;
        last_index = i as i64;
    }
    order.sort_by_key(|o| o.1);
    order.into_iter().map(|o| o.2).collect()
}

pub fn adjust_pvalue_matrix_cmd(args: &[String]) {
    let mut input = String::new();
    let (mut logp, mut flip, mut homer) = (false, false, false);
    let (mut inbase, mut outbase) = (10.0f64, 10.0f64);
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        let mut next = || {
            i += 1;
            args.get(i).cloned().unwrap_or_default()
        };
        if !a.starts_with('-') {
            input = a.to_string();
        } else {
            match a {
                "-i" => input = next(),
                "-logp" => logp = true,
                "-flip" => flip = true,
                "-homer" => homer = true,
                "-inbase" | "-outbase" => {
                    let v = next();
                    let b = if v == "e" {
                        std::f64::consts::E
                    } else {
                        perl_num(&v)
                    };
                    if a == "-inbase" {
                        inbase = b;
                    } else {
                        outbase = b;
                    }
                }
                _ => print_cmd(),
            }
        }
        i += 1;
    }
    if input.is_empty() {
        eprintln!("!!! Error: Need an input file");
        print_cmd();
    }
    if logp {
        eprintln!(
            "\tTreating p-values as logp (base={}, will output base={})",
            perl_fmt(inbase),
            perl_fmt(outbase)
        );
    } else {
        eprintln!("\tTreating p-values as normal pvalues (i.e. not logp)");
    }
    let text = std::fs::read_to_string(&input).unwrap_or_default();
    let lines: Vec<&str> = text.split_inclusive('\n').collect();
    // the values as HOMER prints them for R (Perl's number formatting)
    let mut pv: Vec<String> = Vec::new();
    let mut pnum: Vec<f64> = Vec::new(); // the same, unrounded (HOMER's -homer)
    for l in lines.iter().skip(1) {
        let l = l.trim_end_matches('\n').replace('\r', "");
        for v in split_tabs(&l).iter().skip(1) {
            if logp {
                let x = perl_num(v);
                let p = if x > 0.0 {
                    inbase.powf(-x)
                } else {
                    inbase.powf(x)
                };
                pv.push(perl_fmt(p));
                pnum.push(p);
            } else {
                pv.push(v.to_string());
                pnum.push(perl_num(v));
            }
        }
    }
    // adjusted values: HOMER keeps its own as numbers, and R's as the text
    // R wrote (so the value is that text read back)
    let adjusted: Vec<(f64, String)> = if homer {
        homer_bh(&pnum)
            .into_iter()
            .map(|v| (v, perl_fmt(v)))
            .collect()
    } else {
        match pv.iter().map(|v| r_value(v)).collect::<Result<Vec<_>, _>>() {
            Ok(p) => p_adjust_bh(&p)
                .into_iter()
                .map(|q| match q {
                    Some(v) => {
                        let t = r_num(v);
                        (perl_num(&t), t)
                    }
                    None => (0.0, "NA".into()),
                })
                .collect(),
            Err(()) => Vec::new(), // R fails on a non-numeric column
        }
    };
    let mut min = 1.0;
    for (v, _) in &adjusted {
        if *v > 0.0 && *v < min {
            min = *v;
        }
    }
    let mut out = String::new();
    let mut warned = false;
    let mut x = 0;
    for (r, og) in lines.iter().enumerate() {
        if r == 0 {
            out.push_str(og);
            continue;
        }
        let l = og.trim_end_matches('\n').replace('\r', "");
        let f = split_tabs(&l);
        if let Some(first) = f.first() {
            out.push_str(first);
        }
        for ov in f.iter().skip(1) {
            let s = adjusted.get(x).cloned();
            x += 1;
            let mut val: Option<f64> = None;
            let (v, mut text) = s.unwrap_or_default();
            if logp {
                let mut w = if v < min {
                    if !warned {
                        eprintln!(
                            "\tWarnning - some logp values are so significant that they won't be corrected"
                        );
                        warned = true;
                    }
                    -perl_num(ov).abs() * inbase.ln() / outbase.ln()
                } else {
                    v.ln() / outbase.ln()
                };
                if perl_num(ov) > 0.0 {
                    w *= -1.0;
                }
                val = Some(w);
            }
            out.push('\t');
            if flip {
                let w = val.unwrap_or(v) * -1.0;
                val = Some(w);
            }
            if let Some(w) = val {
                text = perl_fmt(w);
            }
            out.push_str(&text);
        }
        out.push('\n');
    }
    use std::io::Write;
    let _ = std::io::stdout().lock().write_all(out.as_bytes());
}
