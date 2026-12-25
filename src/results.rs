//! Result files: knownResults.txt, per-motif files, and an HTML summary with
//! SVG sequence logos (the equivalent of findKnownMotifs.pl).

use crate::motif::Motif;
use std::fmt::Write as _;
use std::fs;
use std::io;
use std::path::Path;

/// C-style "%.3e".
pub fn fmt_e3(v: f64) -> String {
    if v == 0.0 {
        return if v.is_sign_negative() {
            "-0.000e+00".into()
        } else {
            "0.000e+00".into()
        };
    }
    if !v.is_finite() {
        return if v.is_nan() {
            "nan".into()
        } else if v > 0.0 {
            "inf".into()
        } else {
            "-inf".into()
        };
    }
    let s = format!("{:.3e}", v);
    let (mant, exp) = s.split_once('e').unwrap();
    let e: i32 = exp.parse().unwrap_or(0);
    format!("{}e{}{:02}", mant, if e < 0 { '-' } else { '+' }, e.abs())
}

/// Benjamini-Hochberg FDR with HOMER's handling of ties.
pub fn benjamini(pvalues: &[f64]) -> Vec<f64> {
    let n = pvalues.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        pvalues[a]
            .partial_cmp(&pvalues[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut fdr = vec![1.0; n];
    let mut last_fdr = -1e10;
    let mut last_index: isize = -1;
    for i in 0..n {
        if i + 1 < n && pvalues[order[i + 1]] == pvalues[order[i]] {
            continue;
        }
        let mut f = pvalues[order[i]] * n as f64 / (i as f64 + 1.0);
        if f < last_fdr {
            f = last_fdr;
        }
        if f > 1.0 {
            f = 1.0;
        }
        let mut j = i as isize;
        while j > last_index {
            fdr[order[j as usize]] = f;
            j -= 1;
        }
        last_fdr = f;
        last_index = i as isize;
    }
    fdr
}

/// SVG sequence logo (probability-scaled letters), after HomerSVGLogo.pm.
/// Format a number the way Perl prints it ("%.15g").
pub fn perl_num(v: f64) -> String {
    if v == 0.0 {
        return "0".to_string();
    }
    let e = format!("{:.14e}", v);
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let trim = |t: &str| -> String {
        if t.contains('.') {
            t.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            t.to_string()
        }
    };
    if exp < -4 || exp >= 15 {
        format!(
            "{}e{}{:02}",
            trim(mant),
            if exp < 0 { '-' } else { '+' },
            exp.abs()
        )
    } else {
        trim(&format!("{:.*}", (14 - exp).max(0) as usize, v))
    }
}

pub fn svg_logo(matrix: &[[f64; 4]]) -> String {
    let text: Vec<[String; 4]> = matrix
        .iter()
        .map(|r| std::array::from_fn(|j| format!("{:.3}", r[j])))
        .collect();
    svg_logo_cells(matrix.len(), |i, j| (matrix[i][j], text[i][j].as_str()))
}

/// SVG sequence logo (HomerSVGLogo::motif2svg). `cell(i, j)` gives the
/// probability at position i, base j, and the text to print for it.
/// Logo style for the SVG logos: -bits scales letters by information
/// content, -rna prints U instead of T (HomerSVGLogo's $bitFlag/$rnaFlag).
pub static LOGO_BITS: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
pub static LOGO_RNA: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

pub fn svg_logo_cells<'a>(len: usize, cell: impl Fn(usize, usize) -> (f64, &'a str)) -> String {
    use std::sync::atomic::Ordering::Relaxed;
    if LOGO_BITS.load(Relaxed) {
        // information content scaling, computed (and printed) as in Perl
        let bits: Vec<[(f64, String); 4]> = (0..len)
            .map(|i| {
                let mut h = 0.0;
                for j in 0..4 {
                    let mut v = cell(i, j).0;
                    if v < 0.001 {
                        v = 0.001;
                    }
                    h += v * v.ln() / 2f64.ln();
                }
                h *= -1.0;
                std::array::from_fn(|j| {
                    let mut b = cell(i, j).0 * (2.0 - (h + 0.0));
                    b /= 2.0;
                    (b, perl_num(b))
                })
            })
            .collect();
        return svg_logo_style(len, |i, j| (bits[i][j].0, bits[i][j].1.as_str()));
    }
    svg_logo_style(len, cell)
}

fn svg_logo_style<'a>(len: usize, cell: impl Fn(usize, usize) -> (f64, &'a str)) -> String {
    let rna = LOGO_RNA.load(std::sync::atomic::Ordering::Relaxed);
    let alpha: [char; 4] = ['A', 'C', 'G', if rna { 'U' } else { 'T' }];
    const COLOR: [&str; 4] = ["#00BB00", "#0000EE", "#F9A500", "#DD0000"];
    const XWIDTH: [f64; 4] = [0.53, 0.59, 0.55, 0.65];
    let xoffset: [f64; 4] = [2.0, 0.0, 0.0, if rna { -1.5 } else { 1.0 }];
    let w = 25.0;
    let h = 50.0;
    let mut s = String::new();
    let _ = writeln!(
        s,
        "<svg width=\"{}\" height=\"{}\">",
        w * len as f64 + 5.0,
        h
    );
    s.push_str(" <g font-family=\"Arial\" font-weight=\"bold\" font-size=\"66.5\">\n");
    for i in 0..len {
        let mut order = [0usize, 1, 2, 3];
        order.sort_by(|&a, &b| {
            cell(i, a)
                .0
                .partial_cmp(&cell(i, b).0)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let x0 = i as f64 * w;
        let mut y = h - 1.0;
        for &k in &order {
            let (prob, text) = cell(i, k);
            let _ = writeln!(
                s,
                "  <text fill=\"{}\" x=\"0\" y=\"0\"  transform=\"matrix({},0,0,{},{},{})\">{}</text>",
                COLOR[k],
                XWIDTH[k],
                text,
                perl_num(x0 + xoffset[k]),
                perl_num(y),
                alpha[k]
            );
            y -= prob * h;
        }
        s.push_str("  \n");
    }
    s.push_str(" </g>\n</svg>\n");
    s
}

fn html_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

/// Write knownResults.txt, knownResults/known#.motif (+ .logo.svg) and
/// knownResults.html. `motifs` must be scored and sorted by logp.
pub fn write_known_results(dir: &str, motifs: &mut [Motif], pvalue_thresh: f64) -> io::Result<()> {
    let known_dir = Path::new(dir).join("knownResults");
    fs::create_dir_all(&known_dir)?;

    struct Row {
        cons: String,
        header: String,
        logp: f64,
        num_t: String,
        pct_t: String,
        num_b: String,
        pct_b: String,
        pval: String,
        matrix: Vec<[f64; 4]>,
    }
    let mut rows = Vec::with_capacity(motifs.len());
    for m in motifs.iter_mut() {
        let mut text = String::new();
        m.print(&mut text);
        // HOMER's Perl re-reads what homer2 printed, so go through the same
        // rounded text values.
        let header = text.lines().next().unwrap_or("").to_string();
        let logp: f64 = format!("{:.6}", m.logp).parse().unwrap_or(m.logp);
        rows.push(Row {
            cons: m.consensus.clone(),
            header,
            logp,
            num_t: format!("{:.1}", m.num_target),
            pct_t: format!("{:.2}%", m.freq_target * 100.0),
            num_b: format!("{:.1}", m.num_background),
            pct_b: format!("{:.2}%", m.freq_background * 100.0),
            pval: format!("1e{}", (m.logp / 2.3026) as i32),
            matrix: m.m.clone(),
        });
    }
    let fdr = benjamini(&rows.iter().map(|r| r.logp.exp()).collect::<Vec<_>>());

    let total_of = |num: &str, pct: &str| -> i64 {
        let n: f64 = num.parse().unwrap_or(0.0);
        let p: f64 = pct.trim_end_matches('%').parse().unwrap_or(0.0);
        if p > 0.0 {
            (n / (p * 0.01) + 0.5).floor() as i64
        } else {
            1
        }
    };
    let (tot_t, tot_b) = match rows.first() {
        Some(r) => (total_of(&r.num_t, &r.pct_t), total_of(&r.num_b, &r.pct_b)),
        None => (1, 1),
    };

    let mut txt = String::new();
    let _ = write!(
        txt,
        "Motif Name\tConsensus\tP-value\tLog P-value\tq-value (Benjamini)"
    );
    let _ = write!(
        txt,
        "\t# of Target Sequences with Motif(of {})\t% of Target Sequences with Motif",
        tot_t
    );
    let _ = writeln!(
        txt,
        "\t# of Background Sequences with Motif(of {})\t% of Background Sequences with Motif",
        tot_b
    );

    let mut html = String::new();
    let title = html_escape(dir);
    let _ = writeln!(
        html,
        "<HTML><HEAD><TITLE>{} - Homer Known Motif Enrichment Results</TITLE></HEAD>",
        title
    );
    html.push_str("<BODY>\n");
    let _ = writeln!(
        html,
        "<H1>Homer Known Motif Enrichment Results ({})</H1>",
        title
    );
    html.push_str("<A HREF=\"homerResults.html\">Homer <i>de novo</i> Motif Results</A><BR/>\n");
    html.push_str("<A HREF=\"geneOntology.html\">Gene Ontology Enrichment Results</A><BR/>\n");
    html.push_str(
        "<A HREF=\"knownResults.txt\">Known Motif Enrichment Results (txt file)</A><BR/>\n",
    );
    let _ = writeln!(
        html,
        "Total Target Sequences = {}, Total Background Sequences = {}</BR>",
        tot_t, tot_b
    );
    html.push_str("<TABLE border=\"1\" cellpading=\"0\" cellspacing=\"0\">\n");
    html.push_str("<TR><TD>Rank</TD><TD>Motif</TD><TD>Name</TD><TD>P-value</TD><TD>log P-pvalue</TD><TD>q-value (Benjamini)</TD>");
    html.push_str(
        "<TD># Target Sequences with Motif</TD><TD>% of Targets Sequences with Motif</TD>",
    );
    html.push_str(
        "<TD># Background Sequences with Motif</TD><TD>% of Background Sequences with Motif</TD>",
    );
    html.push_str("<TD>Motif File</TD>\n<TD>SVG</TD></TR>\n");

    let mut num = 1;
    for (r, (m, f)) in rows.iter().zip(motifs.iter().zip(&fdr)) {
        let lp = fmt_e3(r.logp);
        let q = format!("{:.4}", f);
        let _ = writeln!(
            txt,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            m.name, r.cons, r.pval, lp, q, r.num_t, r.pct_t, r.num_b, r.pct_b
        );
        if r.logp.exp() > pvalue_thresh {
            continue;
        }
        let matrix_file = format!("known{}.motif", num);
        let logo_file = format!("known{}.logo.svg", num);
        // Per-motif file: header as homer2 printed it, plus the matrix.
        let mut mt = String::new();
        let cols: Vec<&str> = r.header.split('\t').collect();
        let _ = writeln!(
            mt,
            "{}\t{}\t{}\t{}\t{}\t{}",
            cols.first().unwrap_or(&""),
            cols.get(1).unwrap_or(&""),
            cols.get(2).unwrap_or(&""),
            cols.get(3).unwrap_or(&""),
            cols.get(4).unwrap_or(&""),
            cols.get(5).unwrap_or(&"")
        );
        for row in &r.matrix {
            let _ = writeln!(
                mt,
                "{:.3}\t{:.3}\t{:.3}\t{:.3}",
                row[0], row[1], row[2], row[3]
            );
        }
        fs::write(known_dir.join(&matrix_file), mt)?;
        let svg = svg_logo(&r.matrix);
        fs::write(known_dir.join(&logo_file), &svg)?;

        let _ = write!(
            html,
            "<TR><TD>{}</TD><TD>\n{}\n</TD><TD>{}</TD>",
            num,
            svg,
            html_escape(&m.name)
        );
        let _ = write!(html, "<TD>{}</TD><TD>{}</TD><TD>{}</TD>", r.pval, lp, q);
        let _ = write!(
            html,
            "<TD>{}</TD><TD>{}</TD><TD>{}</TD><TD>{}</TD>",
            r.num_t, r.pct_t, r.num_b, r.pct_b
        );
        let _ = writeln!(
            html,
            "<TD><A target=\"_blank\" HREF=\"knownResults//{}\">motif file (matrix)</A></TD>",
            matrix_file
        );
        let _ = writeln!(
            html,
            "<TD><A HREF=\"knownResults//{}\">svg</A></TD>\n</TR>",
            logo_file
        );
        num += 1;
    }
    html.push_str("</TABLE></BODY></HTML>\n");
    fs::write(Path::new(dir).join("knownResults.txt"), txt)?;
    fs::write(Path::new(dir).join("knownResults.html"), html)?;
    Ok(())
}
