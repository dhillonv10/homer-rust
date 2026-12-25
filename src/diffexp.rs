//! getDiffExpression.pl: differential expression between groups of
//! experiments in a HOMER table (analyzeRepeats/annotatePeaks/findTADsAndLoops
//! output), with the output matrix variance-stabilized by DESeq2.
//!
//! HOMER writes an R script for each step and runs R with DESeq2, edgeR or
//! limma. homer-rs runs its own ports of those methods (src/deseq2.rs,
//! src/edger.rs, src/limma.rs). HOMER's R script is still built: `-showR`
//! prints it, `-useR` runs it in R instead of the ports, and a step the ports
//! do not cover goes to R when R is installed.
//!
//! Rows are written in input order (HOMER: Perl hash order).

use crate::annotate::{perl_fmt, perl_num};
use std::collections::HashMap;
use std::io::Write;

fn print_cmd() -> ! {
    eprint!(
        "\n\tThis program uses DESeq2/edgeR to find differential expression between sets of genes\n\
\t(homer-rs runs its own DESeq2, edgeR and limma; R is not needed)\n\
\t   Step 1:  Run analyzeRepeats.pl, but use -raw (or analyzeRNA.pl or annotatePeaks.pl)\n\
\t   Step 2:  Run this program using that file (use -repeats/-rna/-peaks to match program)\n\
\tThe output is sent to stdout - appends columns to original file containing data\n\
\tGroup/Batch names below correspond to order of experiments given as tag directories\n\
\n\tUsage: getDiffExpression.pl <data file> <group code...> [options]\n\
\n\t\ti.e. getDiffExpression.pl inputFile.txt groupName1 groupName1 groupName2 > output.txt\n\
\t\t\t(for 2 replicates in first group and 1 in second group)\n\
\n\tTo normalize batch effects, add \"-batch <batch code 1> [batch code2] ...\" to the command\n\
\t\tFor now batch normalization is only available with edgeR and DESeq2\n\
\t\ti.e. getDiffExpression.pl inputFile.txt gName1 gName1 gName2 gName2 -batch 1 2 1 2 > output.txt\n\
\t\t\t(for 2 replicates in each group, where the 1st in each and 2nd in are paired)\n\
\n\t\tUpdate: Expression values are now variance stabalized with DESeq2/rlog by default\n\
\n\tInput File format options (will try to autodetect):\n\
\t\t-rna (for analyzeRNA.pl formatted input, default)\n\
\t\t-repeats (for analyzeRepeats.pl formatted input file)\n\
\t\t-peaks (for annotatePeaks.pl formatted input file)\n\
\t\t-loop or -tad (for output files from findTADsAndLoops.pl)\n\
\t\t-pc1 (for output files from annotatePeaks.pl looking at PC1 bedGraphs, try -pc1options)\n\
\t\t-basic (for simple file with one column of gene identifiers and then the count data)\n\
\n\tAdditional Options:\n\
\t\t-dispersion <#> (edgeR common dispersion to use if no replicates, default: 0.05)\n\
\t\t-norm2total (normalize using tag directory totals, default: normalize to gene totals(i.e.table)\n\
\t\t-AvsA (compare each group vs. each group, default: compare 1st group vs. others)\n\
\t\t-showR (Show the R script HOMER would run for each step)\n\
\t\t-useR (run each step in R, as HOMER does, instead of homer-rs's own DESeq2/edgeR/limma)\n\
\n\tDifferential Expression program selection:\n\
\t\t-DESeq2 (use DESeq2, now the default)\n\
\t\t-DESeq (use DESeq instead of DESeq2 - doesn't support batch mode; needs R with DESeq)\n\
\t\t-edgeR (use edgeR, - doesn't support -norm2total for normalization to total mapped reads)\n\
\t\t-limma (use limma, set to work on linear, non-integer values i.e. TAD IRs, PC1 values, etc.)\n\
\n\tDE List Reporting:\n\
\t\t-export <prefix> (output differential expression gene lists with filename prefix)\n\
\t\t-fdr <#> (FDR threshold for diff. expression reporting, default: 0.05)\n\
\t\t-pvalue <#> (p-value threshold for diff. expression reporting, default: uses -fdr)\n\
\t\t-log2fold <#> (Log2 Fold threshold for diff. expression reporting, default: 1.0)\n\
\n\tExpression value normalization/Variance Stabilization:\n\
\t\t-rlog (Use DESeq2's rlog transform to normalize output matrix, default)\n\
\t\t-vst (Use DESeq2's vst transform, quicker for large sample sets)\n\
\t\t-simpleNorm (Normalize to experiment totals, i.e. basic normalization)\n\
\t\t-raw (do not normalize read counts in output table, keep raw values)\n\
\t\t-normOnly (only normalize data, don't find differentially expressed features)\n\n"
    );
    std::process::exit(0);
}

fn print_cmd_pc1(min_len: &str, bridge: &str, min_pos: &str, max_neg: &str) -> ! {
    eprint!(
        "\n\tPC1 Hi-C analysis options for stitching differentially scoring regions:\n\
\t\t-minRegionSize <#> (minimum size of stitched region to report, def: {min_len})\n\
\t\t-bridgeDistance <#> (maximum distance to merge sig. regions, def: {bridge})\n\
\t\t-minPosPC1 <#> (Minimum value for A compartment PC1 values, def: {min_pos})\n\
\t\t-maxNegPC1 <#> (Maximum value for B compartment PC1 values, def: {max_neg})\n\n"
    );
    std::process::exit(0);
}

/// getAlphaNames: A..Z, then AA, BA, .. ZA, AB, ..
fn alpha_names() -> Vec<String> {
    let mut a: Vec<String> = (b'A'..=b'Z').map(|c| (c as char).to_string()).collect();
    for i in b'A'..=b'Z' {
        for j in b'A'..=b'Z' {
            a.push(format!("{}{}", j as char, i as char));
        }
    }
    a
}

/// Perl's split /\t/: trailing empty fields dropped
fn split_tabs(l: &str) -> Vec<String> {
    let mut v: Vec<String> = l.split('\t').map(String::from).collect();
    while v.last().is_some_and(|s| s.is_empty()) {
        v.pop();
    }
    v
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Deseq2,
    Deseq,
    EdgeR,
    Limma,
}

impl Mode {
    fn name(self) -> &'static str {
        match self {
            Mode::Deseq2 => "DESeq2",
            Mode::Deseq => "DESeq",
            Mode::EdgeR => "edgeR",
            Mode::Limma => "limma",
        }
    }
}

/// one table handed to R (or to the ports): what HOMER writes to its files
struct RInput {
    samples: Vec<String>,
    treatment: Vec<String>,
    batch: Option<Vec<String>>,
    /// NormFactor and LibSize columns of the norm file
    norm: Vec<(String, String)>,
    ids: Vec<String>,
    /// values as printed into the counts file
    values: Vec<Vec<String>>,
}

impl RInput {
    fn counts_text(&self, first: &str) -> String {
        let mut s = String::from(first);
        for x in &self.samples {
            s.push('\t');
            s.push_str(x);
        }
        s.push('\n');
        for (id, v) in self.ids.iter().zip(&self.values) {
            s.push_str(id);
            for x in v {
                s.push('\t');
                s.push_str(x);
            }
            s.push('\n');
        }
        s
    }
    fn groups_text(&self) -> String {
        let mut s = String::from("Sample");
        if self.batch.is_some() {
            s.push_str("\tBatch");
        }
        s.push_str("\tTreatment\n");
        for (k, x) in self.samples.iter().enumerate() {
            s.push_str(x);
            if let Some(b) = &self.batch {
                s.push('\t');
                s.push_str(&b[k]);
            }
            s.push('\t');
            s.push_str(&self.treatment[k]);
            s.push('\n');
        }
        s
    }
    fn norm_text(&self, header: &str) -> String {
        let mut s = String::from(header);
        for (k, (f, l)) in self.norm.iter().enumerate() {
            let _ = writeln!(s, "{}\t{}\t{}", self.samples.get(k).map_or("", |x| x), f, l);
        }
        s
    }
    fn nums(&self) -> Result<Vec<Vec<f64>>, String> {
        self.values
            .iter()
            .map(|r| {
                r.iter()
                    .map(|v| match crate::rmath::r_strtod(v.trim(), true) {
                        Some(x) => Ok(x),
                        None if v.trim() == "NA" || v.trim().is_empty() => Ok(f64::NAN),
                        None => Err(format!("non-numeric value '{}'", v)),
                    })
                    .collect()
            })
            .collect()
    }
    fn norm_nums(&self) -> (Vec<f64>, Vec<f64>) {
        let f = self.norm.iter().map(|x| perl_num(&x.0)).collect();
        let l = self.norm.iter().map(|x| perl_num(&x.1)).collect();
        (f, l)
    }
}

use std::fmt::Write as _;

/// files for one step of R in a temporary directory, as HOMER names them
struct RFiles {
    dir: std::path::PathBuf,
    rand: String,
}

impl RFiles {
    fn new() -> RFiles {
        let rand = format!("{}", crate::ucsc::rand_unit());
        let dir = std::env::temp_dir().join(format!("homer-rs-diffexp-{}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        RFiles { dir, rand }
    }
    fn path(&self, suffix: &str) -> String {
        self.dir
            .join(format!("{}{}", self.rand, suffix))
            .to_string_lossy()
            .to_string()
    }
}

impl Drop for RFiles {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// HOMER's script for normalizing the output matrix
fn norm_script(f: &RFiles, batch: bool, tag_dir_norm: bool, method: &str, blind: bool) -> String {
    let mut s = String::new();
    s.push_str("####### basic script for normalizing with DESeq2 (generated by HOMER) ########\n");
    s.push_str("library(DESeq2)\n#Read Data in\n");
    let _ = write!(
        s,
        "countData <- read.delim(\"{}\")\ncolData <- read.delim(\"{}\")\n\n",
        f.path(".edgeR.in.data.txt"),
        f.path(".edgeR.groups.data.txt")
    );
    if batch {
        s.push_str("dds <- DESeqDataSetFromMatrix(countData, colData, design= ~Batch+Treatment, tidy=TRUE)\n");
    } else {
        s.push_str(
            "dds <- DESeqDataSetFromMatrix(countData, colData,design=~Treatment,tidy=TRUE)\n",
        );
    }
    if tag_dir_norm {
        let _ = write!(
            s,
            "libData <- read.delim(\"{}\")\n\n",
            f.path(".edgeR.norm.data.txt")
        );
        s.push_str("normFactors <- libData[,2]\nlibSizes <- libData[,3]\ncolData(dds)$sizeFactor <- normFactors\n");
    }
    let b = if blind { "TRUE" } else { "FALSE" };
    let _ = writeln!(s, "norm <- {}(dds,blind={})", method, b);
    s.push_str("norm_matrix <- assay(norm)\n");
    s.push_str("norm_df <- data.frame(Gene=rownames(norm_matrix), norm_matrix)\n");
    let _ = writeln!(
        s,
        "write.table(norm_df, \"{}\", row.names = FALSE,sep=\"\\t\")",
        f.path(".edgeR.out.data.txt")
    );
    s
}

/// HOMER's script for one comparison
#[allow(clippy::too_many_arguments)]
fn test_script(
    f: &RFiles,
    mode: Mode,
    batch: bool,
    tag_dir_norm: bool,
    replicates: bool,
    common_disp: &str,
) -> String {
    let inp = f.path(".edgeR.in.data.txt");
    let grp = f.path(".edgeR.groups.data.txt");
    let nrm = f.path(".edgeR.norm.data.txt");
    let out = f.path(".edgeR.out.data.txt");
    let mut s = String::new();
    match mode {
        Mode::Limma => {
            s.push_str("####### basic script for running limma for PC1/TADs (generated by HOMER) ########\n");
            s.push_str("#### input is matrix data - first column is TAD id, others are TAD inclusion scores\n");
            s.push_str("#### <blank> Exp1 Exp2\n#### chr1:300000-400000  2.45  2.01\n");
            s.push_str("library(limma)\n#Read Data in\n");
            let _ = write!(
                s,
                "countData <- read.delim(\"{}\",row.names=1)\ncolData <- read.delim(\"{}\")\n\n",
                inp, grp
            );
            if batch {
                s.push_str("design <-model.matrix(~Batch+Treatment, data=colData)\n");
            } else {
                s.push_str("design <-model.matrix(~Treatment, data=colData)\n");
            }
            s.push_str("fit <- lmFit(countData, design)\nfit2 <- eBayes(fit)\nres <- topTable(fit2,n=Inf)\n");
            s.push_str("tidyResult <- data.frame(TAD=rownames(res), res)\n");
            let _ = write!(
                s,
                "write.table(tidyResult,file=\"{}\",sep=\"\\t\",row.names=FALSE)\n\n",
                out
            );
        }
        Mode::EdgeR => {
            s.push_str("####### basic script for running edgeR (generated by HOMER) ########\n");
            s.push_str("#### input is matrix data - first column is gene id, others are tag un-normalized tag counts\n");
            s.push_str(
                "#### <blank> Exp1 Exp2\n#### NM_123   1233  444\n##### NM_234    424  198\n",
            );
            s.push_str("library(edgeR)\n#Read Data in\n");
            let _ = write!(
                s,
                "countData <- read.delim(\"{}\",row.names=1)\ncolData <- read.delim(\"{}\")\n\n\n",
                inp, grp
            );
            if tag_dir_norm {
                let _ = write!(s, "libData <- read.delim(\"{}\")\n\n", nrm);
                s.push_str("normFactors <- libData[,2]\nlibSizes <- libData[,3]\n");
                s.push_str("y <- DGEList(countData, samples=colData, group=colData$Treatment, lib.size=libSizes,norm.factors=normFactors)\n\n");
            } else {
                s.push_str("y <- DGEList(countData, samples=colData, group=colData$Treatment)\n");
                s.push_str("y <- calcNormFactors(y)\n\n");
            }
            if batch {
                s.push_str("design <-model.matrix(~Batch+Treatment, data=colData)\n");
                s.push_str("y <- estimateDisp(y, design)\nfit <- glmQLFit(y,design)\n");
                s.push_str("qlf <- glmQLFTest(fit,ncol(design))\nres <- topTags(qlf,Inf)\n");
            } else {
                s.push_str("#Estimate Error Model\n");
                if replicates {
                    s.push_str("design <-model.matrix(~Treatment, data=colData)\n");
                    s.push_str("y <- estimateDisp(y, design)\n");
                } else {
                    let _ = writeln!(s, "y$common.dispersion <- {}", common_disp);
                }
                s.push_str("\n#compute p-values, then output\net <- exactTest(y)\nres <- topTags(et,Inf)\n");
            }
            s.push_str("tidyResult <- data.frame(Gene=rownames(res$table), res$table)\n");
            let _ = write!(
                s,
                "write.table(tidyResult,file=\"{}\",sep=\"\\t\",row.names=FALSE)\n\n",
                out
            );
            s.push_str("write(\"Dispersion = \",stderr())\nwrite(y$common.dispersion,stderr())\n");
        }
        Mode::Deseq => {
            s.push_str("####### basic script for running DESeq (generated by HOMER) ########\n");
            s.push_str("library(DESeq)\n#Read Data in\n");
            let _ = write!(
                s,
                "countData <- read.delim(\"{}\",row.names=1)\ncolData <- read.delim(\"{}\")\n\n",
                inp, grp
            );
            if batch {
                let _ = write!(s, "colData <- read.delim(\"{}\")\n\n", grp);
                s.push_str("cds = newCountDataSet(countData,colData)\n");
            } else {
                s.push_str("cds = newCountDataSet(countData,colData[,2])\n");
            }
            if tag_dir_norm {
                let _ = write!(s, "libData <- read.delim(\"{}\")\n\n", nrm);
                s.push_str("normFactors <- libData[,2]\nlibSizes <- libData[,3]\npData(cds)$sizeFactor <- normFactors\n");
            } else {
                s.push_str("cds = estimateSizeFactors(cds)\n");
            }
            if batch {
                s.push_str("cds = estimateDispersions(cds,\"pooled-CR\",modelFormula=count ~Batch+Treatment)\n");
                s.push_str("fit1 = fitNbinomGLMs(cds, count ~Batch + Treatment)\n");
                s.push_str("fit0 = fitNbinomGLMs(cds, count ~Batch)\n");
                s.push_str("pvalsGLM = nbinomGLMTest( fit1, fit0 )\n");
                s.push_str("padjGLM = p.adjust(pvalsGLM, method=\"BH\")\n");
            } else if replicates {
                s.push_str("cds = estimateDispersions(cds)\n");
            } else {
                s.push_str(
                    "cds = estimateDispersions(cds,method=\"blind\", sharingMode=\"fit-only\")\n",
                );
            }
            if batch {
                let _ = write!(
                    s,
                    "write.table(padjGLM,file=\"{}\",sep=\"\\t\",row.names=FALSE)\n\n",
                    out
                );
            } else {
                s.push_str("res = nbinomTest(cds,\"A\",\"B\")\n");
                let _ = write!(
                    s,
                    "write.table(res,file=\"{}\",sep=\"\\t\",row.names=FALSE)\n\n",
                    out
                );
            }
        }
        Mode::Deseq2 => {
            s.push_str("####### basic script for running DESeq (generated by HOMER) ########\n");
            s.push_str("library(DESeq2)\n#Read Data in\n");
            let _ = write!(
                s,
                "countData <- read.delim(\"{}\")\ncolData <- read.delim(\"{}\")\n\n",
                inp, grp
            );
            if batch {
                s.push_str("dds <- DESeqDataSetFromMatrix(countData, colData, design= ~Batch+Treatment, tidy=TRUE)\n");
            } else {
                s.push_str("dds <- DESeqDataSetFromMatrix(countData, colData,design=~Treatment,tidy=TRUE)\n");
            }
            if tag_dir_norm {
                let _ = write!(s, "libData <- read.delim(\"{}\")\n\n", nrm);
                s.push_str("normFactors <- libData[,2]\nlibSizes <- libData[,3]\n\n");
                s.push_str("colData(dds)$sizeFactor <- normFactors\n");
                s.push_str("dds <- estimateDispersions(dds)\ndds <- nbinomWaldTest(dds)\n\n");
            } else {
                s.push_str("dds <- DESeq(dds)\n");
            }
            s.push_str("res <- results(dds,tidy=TRUE)\n");
            let _ = write!(
                s,
                "write.table(res,file=\"{}\",sep=\"\\t\",row.names=FALSE)\n\n",
                out
            );
        }
    }
    s
}

/// run HOMER's script in R; the output file's lines, or R's stderr
fn run_r(
    f: &RFiles,
    inp: &RInput,
    first: &str,
    norm_header: &str,
    script: &str,
) -> Result<Vec<String>, String> {
    let r =
        crate::deseq2::find_r().ok_or_else(|| "R is not installed (not in $PATH)".to_string())?;
    let _ = std::fs::write(f.path(".edgeR.in.data.txt"), inp.counts_text(first));
    let _ = std::fs::write(f.path(".edgeR.groups.data.txt"), inp.groups_text());
    let _ = std::fs::write(f.path(".edgeR.norm.data.txt"), inp.norm_text(norm_header));
    let _ = std::fs::write(f.path(".edgeR.R"), script);
    let err = std::fs::File::create(f.path(".edgeR.out.stderr.txt")).ok();
    let _ = std::process::Command::new(r)
        .arg("--no-save")
        .stdin(std::fs::File::open(f.path(".edgeR.R")).map_err(|e| e.to_string())?)
        .stdout(std::process::Stdio::null())
        .stderr(err.map_or(std::process::Stdio::null(), std::process::Stdio::from))
        .status();
    match std::fs::read_to_string(f.path(".edgeR.out.data.txt")) {
        Ok(t) => Ok(t.lines().map(|l| l.replace('\r', "")).collect()),
        Err(_) => Err(std::fs::read_to_string(f.path(".edgeR.out.stderr.txt")).unwrap_or_default()),
    }
}

fn join_row(r: &[String]) -> String {
    r.join("\t")
}

/// the variance-stabilizing step: R's output lines (header first)
fn normalize(
    inp: &RInput,
    method: &str,
    blind: bool,
    tag_dir_norm: bool,
    use_r: bool,
    f: &RFiles,
    script: &str,
) -> Result<Vec<String>, String> {
    use crate::deseq2::{Failure, Method};
    if !use_r {
        let m = if method == "rlog" {
            Method::Rlog
        } else {
            Method::Vst
        };
        let counts = inp.nums()?;
        let sf = if tag_dir_norm {
            Some(inp.norm_nums().0)
        } else {
            None
        };
        match crate::deseq2::transform_design(
            &inp.ids,
            &counts,
            m,
            &inp.treatment,
            inp.batch.as_deref(),
            blind,
            sf.as_deref(),
        ) {
            Ok(t) => {
                let mut out = vec![String::from("\"Gene\"")];
                for s in &inp.samples {
                    out[0].push_str(&format!("\t\"{}\"", s));
                }
                for (id, r) in inp.ids.iter().zip(t) {
                    out.push(format!("\"{}\"\t{}", id, join_row(&r)));
                }
                return Ok(out);
            }
            Err(Failure::Error(e)) => return Err(e),
            Err(Failure::Unported(why)) => {
                eprintln!("\t(homer-rs: {}; running R)", why);
            }
        }
    }
    run_r(f, inp, "Gene", "Sample\tNormFactor\tlibSize\n", script)
}

/// one comparison: the result table's lines (header first)
#[allow(clippy::too_many_arguments)]
fn compare(
    inp: &RInput,
    mode: Mode,
    tag_dir_norm: bool,
    replicates: bool,
    common_disp: &str,
    use_r: bool,
    f: &RFiles,
    script: &str,
) -> Result<Vec<String>, String> {
    use crate::deseq2::Failure;
    let quote = |rows: Vec<Vec<String>>| {
        rows.into_iter()
            .map(|r| join_row(&r))
            .collect::<Vec<String>>()
    };
    if !use_r {
        match mode {
            Mode::Limma => {
                let data = inp.nums()?;
                return crate::limma::limma_table(
                    &inp.ids,
                    &data,
                    &inp.treatment,
                    inp.batch.as_deref(),
                )
                .map(quote);
            }
            Mode::EdgeR => {
                let counts = inp.nums()?;
                let lib = if tag_dir_norm {
                    Some(inp.norm_nums())
                } else {
                    None
                };
                let cd = if replicates || inp.batch.is_some() {
                    None
                } else {
                    Some(perl_num(common_disp))
                };
                return crate::edger::edger_table(
                    &inp.ids,
                    &counts,
                    &inp.treatment,
                    inp.batch.as_deref(),
                    lib,
                    cd,
                )
                .map(|(t, _)| quote(t));
            }
            Mode::Deseq2 => {
                let counts = inp.nums()?;
                let sf = if tag_dir_norm {
                    Some(inp.norm_nums().0)
                } else {
                    None
                };
                match crate::deseq2::deseq_results(
                    &inp.ids,
                    &counts,
                    &inp.treatment,
                    inp.batch.as_deref(),
                    sf.as_deref(),
                ) {
                    Ok(t) => {
                        let mut out = vec![String::from(
                            "\"row\"\t\"baseMean\"\t\"log2FoldChange\"\t\"lfcSE\"\t\"stat\"\t\"pvalue\"\t\"padj\"",
                        )];
                        for r in t {
                            let mut r = r;
                            r[0] = format!("\"{}\"", r[0]);
                            out.push(join_row(&r));
                        }
                        return Ok(out);
                    }
                    Err(Failure::Error(e)) => return Err(e),
                    Err(Failure::Unported(why)) => eprintln!("\t(homer-rs: {}; running R)", why),
                }
            }
            Mode::Deseq => {} // the old DESeq package: R only
        }
    }
    run_r(f, inp, "Gene", "Sample\tNormFactor\tLibSize\n", script)
}

struct StitchRow {
    s: f64,
    e: f64,
    diff: f64,
    fdr: f64,
    c1: f64,
    c2: f64,
}

#[allow(clippy::too_many_arguments)]
fn stitch_regions(
    data: &[(String, Vec<(String, StitchRow)>)],
    out_file: &str,
    fdr_thresh: f64,
    diff_thresh: f64,
    min_len: f64,
    min_pos: f64,
    max_neg: f64,
    bridge: f64,
    reverse: bool,
) -> usize {
    let mut out = String::from(
        "#PC1 region\tchr\tstart\tend\tstrand\tPC1-cond1\tPC1-cond2\tAvg. Difference\tAvg. FDR\tLength\n",
    );
    let mut n = 0;
    let f = if reverse { -1.0 } else { 1.0 };
    for (chr, rows) in data {
        let mut p: Vec<&StitchRow> = rows.iter().map(|r| &r.1).collect();
        p.sort_by(|a, b| a.s.partial_cmp(&b.s).unwrap_or(std::cmp::Ordering::Equal));
        let mut good = false;
        let (mut cs, mut ce) = (-1.0f64, -1.0f64);
        let (mut ad, mut af, mut a1, mut a2, mut nn) = (0.0, 0.0, 0.0, 0.0, 0.0f64);
        for r in p {
            let sig = r.fdr < fdr_thresh
                && f * r.diff > diff_thresh
                && ((f == 1.0 && r.c1 < max_neg && r.c2 > min_pos)
                    || (f == -1.0 && r.c2 < max_neg && r.c1 > min_pos));
            if sig {
                if !good {
                    good = true;
                    cs = r.s;
                    ad = 0.0;
                    af = 0.0;
                    a1 = 0.0;
                    a2 = 0.0;
                    nn = 0.0;
                }
                ce = r.e;
                ad += f * r.diff;
                af += r.fdr;
                a1 += r.c1;
                a2 += r.c2;
                nn += 1.0;
            } else if good && r.s - ce > bridge {
                ad /= nn;
                af /= nn;
                a1 /= nn;
                a2 /= nn;
                let len = ce - cs;
                if len >= min_len {
                    let _ = writeln!(
                        out,
                        "PC1-{chr}:{}-{}\t{chr}\t{}\t{}\t+\t{}\t{}\t{}\t{}\t{}",
                        perl_fmt(cs),
                        perl_fmt(ce),
                        perl_fmt(cs),
                        perl_fmt(ce),
                        perl_fmt(a1),
                        perl_fmt(a2),
                        perl_fmt(ad),
                        perl_fmt(af),
                        perl_fmt(len)
                    );
                    n += 1;
                }
                good = false;
            }
        }
    }
    let _ = std::fs::write(out_file, out);
    n
}

/// Perl's numeric comparison operand: R's text as Perl reads it
fn pn(s: &str) -> f64 {
    perl_num(s)
}

pub fn get_diff_expression_cmd(args: &[String]) {
    if args.len() < 3 {
        print_cmd();
    }
    let mut cmd = String::from("getDiffExpression.pl");
    for a in args {
        cmd.push(' ');
        cmd.push_str(a);
    }
    let (mut stitch, mut norm_only, mut show_r, mut use_r) = (false, false, false, false);
    let (mut min_len, mut bridge, mut min_pos, mut max_neg) = (
        "100000".to_string(),
        "50000".to_string(),
        "0.0".to_string(),
        "0.0".to_string(),
    );
    let mut col: i64 = -1;
    let mut common_disp = "0.05".to_string();
    let (mut tag_dir_norm, mut avsa, mut tad, mut cp, mut batch_flag) =
        (false, false, false, false, false);
    let mut mode: Option<Mode> = None;
    let mut groups: Vec<String> = Vec::new();
    let mut batch_ids: HashMap<String, usize> = HashMap::new();
    let mut argv_groups: Vec<String> = Vec::new();
    let mut argv_batchs: Vec<String> = Vec::new();
    let mut batch_id = 1;
    let mut fdr_cutoff = "0.05".to_string();
    let mut pvalue_cutoff = String::new();
    let mut log2_cutoff = "1".to_string(); // Perl prints the literal 1.0 as 1
    let mut export = String::new();
    let mut norm_method = String::new();
    let mut i = 1;
    while i < args.len() {
        let a = args[i].as_str();
        let mut val = || {
            i += 1;
            args.get(i).cloned().unwrap_or_default()
        };
        match a {
            "-batch" => batch_flag = true,
            "-export" => export = val(),
            "-AvsA" => avsa = true,
            "-rlog" => norm_method = "rlog".into(),
            "-raw" => norm_method = "raw".into(),
            "-vst" => norm_method = "vst".into(),
            "-simpleNorm" => norm_method = "simple".into(),
            "-normOnly" => norm_only = true,
            "-edgeR" => mode = Some(Mode::EdgeR),
            "-limma" => mode = Some(Mode::Limma),
            "-showR" => show_r = true,
            "-useR" => use_r = true,
            "-pc1options" => print_cmd_pc1(&min_len, &bridge, &min_pos, &max_neg),
            "-DESeq" => mode = Some(Mode::Deseq),
            "-minRegionSize" => min_len = val(),
            "-bridgeDistance" => bridge = val(),
            "-minPosPC1" => min_pos = val(),
            "-maxNegPC1" => max_neg = val(),
            "-DESeq2" => mode = Some(Mode::Deseq2),
            "-rna" => col = 15,
            "-repeats" => col = 8,
            "-fdr" => fdr_cutoff = val(),
            "-pvalue" => pvalue_cutoff = val(),
            "-log2fold" => log2_cutoff = val(),
            "-peaks" => col = 19,
            "-pc1" => {
                col = 19;
                mode = Some(Mode::Limma);
                stitch = true;
                norm_method = "raw".into();
            }
            "-tad" => {
                col = 10;
                tad = true;
                mode = Some(Mode::Limma);
                norm_method = "raw".into();
            }
            "-cp" | "-loop" => col = 10,
            "-basic" => col = 1,
            "-norm2total" => tag_dir_norm = true,
            "-dispersion" => common_disp = val(),
            _ if a.starts_with('-') => {
                eprintln!("!!! {} not recognized!", a);
                print_cmd();
            }
            _ => {
                if batch_flag {
                    if !batch_ids.contains_key(a) {
                        batch_ids.insert(a.to_string(), batch_id);
                        batch_id += 1;
                    }
                    argv_batchs.push(a.to_string());
                } else {
                    if !groups.iter().any(|g| g == a) {
                        groups.push(a.to_string());
                    }
                    argv_groups.push(a.to_string());
                }
            }
        }
        i += 1;
    }
    let alpha = alpha_names();
    let num_groups = groups.len();
    if batch_flag && mode == Some(Mode::Deseq) {
        eprintln!("!!! Sorry - this script will only run -batch mode with edgeR or DESeq2");
        eprintln!("    You should probably be using DESeq2 instead anyway...");
        std::process::exit(0);
    }
    if tag_dir_norm && mode == Some(Mode::EdgeR) {
        let bang = "!".repeat(65);
        eprintln!("{}", bang);
        eprintln!("!!! Unfortunately -norm2total will only work with DESeq or DESeq2");
        eprintln!("    Analysis will continue, but be careful with the results!!!!");
        eprintln!("{}", bang);
    }
    match col {
        15 => eprintln!("\tTreating input as file generated by analyzeRNA.pl (-rna)"),
        8 => eprintln!("\tTreating input as file generated by analyzeRepeats.pl (-repeats)"),
        19 => eprintln!("\tTreating input as file generated by annotatePeaks.pl (-peaks)"),
        10 if tad => {
            eprintln!("\tTreating input as file generated by findTADsAndLoops.pl (-tad)");
            if norm_method.is_empty() {
                norm_method = "raw".into();
            }
        }
        10 => eprintln!("\tTreating input as file generated by findTADsAndLoops.pl (-loop)"),
        -1 => eprintln!("\tAutodetecting input file format..."),
        _ => {}
    }
    if batch_flag {
        eprintln!("\tWill attempt to remove batch effects");
        if argv_groups.len() != argv_batchs.len() {
            eprintln!(
                "!!!! Entered different number of groups and batches on command line (groups={},batch={})!!!!",
                argv_groups.len(),
                argv_batchs.len()
            );
            eprintln!("groups={}", argv_groups.join(" "));
            eprintln!("batch ={}", argv_batchs.join(" "));
            std::process::exit(0);
        }
        // HOMER counts the groups here, not the batches
        if groups.len() < 2 {
            eprintln!(
                "!!!! Warning - you need at least 2 batch codes... otherwise omit \"-batch\" !!!"
            );
            std::process::exit(0);
        }
    }

    // ---- read the table ----
    let text = std::fs::read(&args[0]).unwrap_or_default();
    let text = String::from_utf8_lossy(&text);
    let mut stdout = std::io::BufWriter::new(std::io::stdout().lock());
    let mut col_totals: Vec<f64> = Vec::new();
    let mut tag_dir_totals: Vec<f64> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    let mut def_header = String::new();
    let mut order: Vec<String> = Vec::new(); // ids, first-seen order
    let mut og: HashMap<String, String> = HashMap::new();
    let mut data: HashMap<String, Vec<String>> = HashMap::new();
    let mut stitch_rows: Vec<(String, Vec<(String, StitchRow)>)> = Vec::new();
    let mut chr_of: HashMap<String, String> = HashMap::new();
    let mut count = 0;
    for raw in text.split_inclusive('\n') {
        count += 1;
        let l = raw.trim_end_matches('\n').replace('\r', "");
        let line = split_tabs(&l);
        let first = line.first().cloned().unwrap_or_default();
        if count == 1 && col == -1 {
            if first.contains("analyzeRepeats.pl") {
                col = 8;
                eprintln!("\tAutodetected analyzeRepeats.pl file");
            } else if first.contains("analyzeRNA.pl") {
                col = 15;
                eprintln!("\tAutodetected analyzeRNA.pl file");
            } else if first.contains("annotatePeaks.pl") {
                col = 19;
                eprintln!("\tAutodetected annotatePeaks.pl file");
            } else if first.starts_with("#TAD") {
                col = 10;
                tad = true;
                eprintln!("\tAutodetected findTADsAndLoops.pl file (TADs)");
            } else if first.starts_with("#Loop") || first.starts_with("#CP") {
                col = 10;
                cp = true;
                eprintln!("\tAutodetected findTADsAndLoops.pl file (Loops)");
            } else {
                eprintln!("!!! Warning - could not autodetect the file format !!!");
                eprintln!(
                    "!!! Assuming it might be a simple/basic format with one column of geneIDs... !!"
                );
                col = 1;
            }
        }
        let c = col.max(0) as usize;
        let mut s = first.clone();
        if count == 1 {
            s.push_str(&format!(" (cmd={})", cmd));
        }
        for x in line.iter().skip(1) {
            s.push('\t');
            s.push_str(x);
        }
        if count == 1 {
            let _ = write!(stdout, "{}", s);
            def_header = s;
            for x in line.iter().skip(c) {
                let x = x.replace('"', "");
                if let Some(p) = x.find(char::is_whitespace) {
                    names.push(x[..p].to_string());
                } else {
                    names.push(names.last().cloned().unwrap_or_default());
                }
                col_totals.push(0.0);
                let mut t = 0.0;
                if let Some(p) = x.find(" Total").or_else(|| x.find(" total")) {
                    if let Some(o) = x[..p].rfind('(') {
                        let num = &x[o + 1..p];
                        if !num.is_empty() && num.chars().all(|ch| ch.is_ascii_digit() || ch == '.')
                        {
                            t = perl_num(num);
                        }
                    }
                }
                tag_dir_totals.push(t);
            }
            continue;
        }
        if !og.contains_key(&first) {
            order.push(first.clone());
        }
        og.insert(first.clone(), s);
        let d: Vec<String> = line.iter().skip(c).cloned().collect();
        for (k, x) in d.iter().enumerate() {
            if k < col_totals.len() {
                col_totals[k] += perl_num(x);
            } else {
                col_totals.push(perl_num(x));
            }
        }
        data.insert(first.clone(), d);
        let chr = line.get(1).cloned().unwrap_or_default();
        let row = StitchRow {
            s: perl_num(line.get(2).map_or("", |x| x)),
            e: perl_num(line.get(3).map_or("", |x| x)),
            diff: 0.0,
            fdr: 0.0,
            c1: 0.0,
            c2: 0.0,
        };
        match stitch_rows.iter_mut().find(|(c, _)| *c == chr) {
            Some((_, v)) => match v.iter_mut().find(|(n, _)| *n == first) {
                Some(slot) => slot.1 = row,
                None => v.push((first.clone(), row)),
            },
            None => stitch_rows.push((chr.clone(), vec![(first.clone(), row)])),
        }
        chr_of.insert(first.clone(), chr);
    }
    let mut avg_total: f64 = col_totals.iter().sum();
    if tag_dir_norm {
        avg_total = tag_dir_totals.iter().sum();
    }
    if col_totals.is_empty() {
        let _ = stdout.flush();
        eprintln!(
            "!!! Error: Problem identifying columns totals - file format might not be correct!"
        );
        std::process::exit(0);
    }
    avg_total /= col_totals.len() as f64;
    if tad {
        eprintln!("\tTAD format specified, using limma and skipping value normalization...");
        mode = Some(Mode::Limma);
        if norm_method.is_empty() {
            norm_method = "raw".into();
        }
    }
    if cp {
        eprintln!(
            "\tLoop format specified, using edgeR by performing simple normalization by default..."
        );
        mode = Some(Mode::EdgeR);
        if norm_method.is_empty() {
            norm_method = "simple".into();
        }
    }
    if norm_method.is_empty() {
        norm_method = "rlog".into();
    }
    let c = col.max(0) as usize;

    if norm_method == "simple" {
        for id in &order {
            let v = og.get(id).cloned().unwrap_or_default();
            let mut a = split_tabs(&v);
            for i in c..a.len() {
                let j = i - c;
                if tag_dir_norm {
                    let td = tag_dir_totals.get(j).copied().unwrap_or(0.0);
                    if td < 0.01 {
                        let _ = stdout.flush();
                        eprintln!(
                            "!!! Error: Total reads for {} (column={}) = {}",
                            names.get(j).map_or("", |x| x),
                            i,
                            perl_fmt(td)
                        );
                        std::process::exit(0);
                    }
                    a[i] = format!("{:.2}", perl_num(&a[i]) * avg_total / td);
                } else {
                    let ct = col_totals.get(j).copied().unwrap_or(0.0);
                    if ct < 0.01 {
                        let _ = stdout.flush();
                        eprintln!(
                            "!!! Error: column total for {} = {}",
                            names.get(j).map_or("", |x| x),
                            perl_fmt(ct)
                        );
                        std::process::exit(0);
                    }
                    a[i] = format!("{:.2}", perl_num(&a[i]) * avg_total / ct);
                }
            }
            og.insert(id.clone(), a.join("\t"));
        }
    } else if norm_method == "rlog" || norm_method == "vst" {
        // every row, every sample: rounded counts
        let ns = order
            .first()
            .map(|id| split_tabs(&og[id]).len().saturating_sub(c))
            .unwrap_or(0);
        let samples: Vec<String> = (0..ns).map(|j| format!("Sample{}", alpha[j])).collect();
        let treatment: Vec<String> = (0..ns)
            .map(|j| {
                argv_groups
                    .get(j)
                    .cloned()
                    .unwrap_or_else(|| format!("Sample{}", alpha[j]))
            })
            .collect();
        let batch: Option<Vec<String>> = if batch_flag {
            Some(
                (0..ns)
                    .map(|j| {
                        let b = argv_batchs
                            .get(j)
                            .and_then(|x| batch_ids.get(x))
                            .copied()
                            .unwrap_or(0);
                        alpha[b].clone()
                    })
                    .collect(),
            )
        } else {
            None
        };
        let norm: Vec<(String, String)> = (0..ns)
            .map(|j| {
                let t = tag_dir_totals.get(j).copied().unwrap_or(0.0);
                let f = if t > 0.0 && avg_total > 0.0 {
                    t / avg_total
                } else {
                    1.0
                };
                (perl_fmt(f), perl_fmt(t))
            })
            .collect();
        let ids: Vec<String> = order.clone();
        let values: Vec<Vec<String>> = ids
            .iter()
            .map(|id| {
                split_tabs(&og[id])
                    .iter()
                    .skip(c)
                    .map(|v| perl_fmt((perl_num(v) + 0.5).floor()))
                    .collect()
            })
            .collect();
        let inp = RInput {
            samples,
            treatment,
            batch,
            norm,
            ids,
            values,
        };
        let f = RFiles::new();
        let script = norm_script(&f, batch_flag, tag_dir_norm, &norm_method, norm_only);
        eprintln!(
            "\n\tPerforming variance stabalization ({})...\n",
            norm_method
        );
        if argv_groups.len() > 20 && norm_method == "rlog" {
            eprintln!(
                "\t!!! Warning, number of samples = {} (>20). rlog transformation may take",
                argv_groups.len()
            );
            eprintln!(
                "\t    a long time.  Consider using -vst option instead if you are in a hurry."
            );
        }
        if show_r {
            eprintln!("R --no-save < {}", f.path(".edgeR.R"));
            eprint!("{}", script);
        }
        match normalize(
            &inp,
            &norm_method,
            norm_only,
            tag_dir_norm,
            use_r,
            &f,
            &script,
        ) {
            Ok(lines) => {
                for l in lines.iter().skip(1) {
                    let line = split_tabs(l);
                    let id = line.first().map_or(String::new(), |x| x.replace('"', ""));
                    let Some(v) = og.get(&id).cloned() else {
                        eprintln!("! warning: what id = {}?", id);
                        continue;
                    };
                    let a = split_tabs(&v);
                    let mut s = a.first().cloned().unwrap_or_default();
                    for (i, vv) in a.iter().enumerate().skip(1) {
                        s.push('\t');
                        if i >= c {
                            s.push_str(line.get(i - c + 1).map_or("", |x| x));
                        } else {
                            s.push_str(vv);
                        }
                    }
                    og.insert(id, s);
                }
            }
            Err(e) => {
                eprintln!("\tWarning: Likely a problem with variance stablizing transform");
                eprintln!("\tOften happens without replicates - consider specifying -simpleNorm");
                eprintln!("\tWill report raw counts in output table (no normalization)");
                eprintln!("\tSee {}", f.path(".edgeR.out.stderr.txt"));
                if !e.is_empty() {
                    eprintln!("\t({})", e.trim_end());
                }
            }
        }
    } else if norm_method == "raw" {
        eprintln!("\tWill report raw counts in output table (no normalization)");
    }

    // ---- comparisons ----
    let mut comps: Vec<HashMap<String, String>> = Vec::new();
    if !norm_only {
        let mode = match mode {
            Some(m) => m,
            None => {
                eprintln!(
                    "\n\tWarning: getDiffExpression.pl now defaults to DESeq2 for calculations (instead of edgeR)\n"
                );
                Mode::Deseq2
            }
        };
        eprintln!(
            "\tUsing {} to calculate differential expression/enrichment...",
            mode.name()
        );
        let fdr_c = pn(&fdr_cutoff);
        let p_c = pn(&pvalue_cutoff);
        let l2 = pn(&log2_cutoff);
        for gi in 0..num_groups {
            if gi > 0 && !avsa {
                break;
            }
            for gj in gi + 1..num_groups {
                let mut samples = Vec::new();
                let mut treatment = Vec::new();
                let mut batch = Vec::new();
                let mut totals = Vec::new();
                let mut picked = Vec::new();
                let (mut n_i, mut n_j) = (0, 0);
                for (k, g) in argv_groups.iter().enumerate() {
                    let which = if *g == groups[gi] {
                        n_i += 1;
                        gi
                    } else if *g == groups[gj] {
                        n_j += 1;
                        gj
                    } else {
                        continue;
                    };
                    samples.push(format!("Sample{}", alpha[k]));
                    if batch_flag {
                        let b = argv_batchs
                            .get(k)
                            .and_then(|x| batch_ids.get(x))
                            .copied()
                            .unwrap_or(0);
                        batch.push(alpha[b].clone());
                    }
                    totals.push(tag_dir_totals.get(k).copied().unwrap_or(0.0));
                    treatment.push(alpha[which].clone());
                    picked.push(k);
                }
                let replicates = n_i > 1 || n_j > 1;
                let mut norm = Vec::new();
                if tag_dir_norm && !totals.is_empty() {
                    let avg = totals.iter().sum::<f64>() / totals.len() as f64;
                    for &t in &totals {
                        let f = if t > 0.0 { t / avg } else { 1.0 };
                        norm.push((perl_fmt(f), perl_fmt(t)));
                    }
                }
                let ids: Vec<String> = order.clone();
                let mut c1: HashMap<String, (f64, f64)> = HashMap::new();
                let mut c2: HashMap<String, (f64, f64)> = HashMap::new();
                let values: Vec<Vec<String>> = ids
                    .iter()
                    .map(|id| {
                        let d = &data[id];
                        let get = |k: usize| d.get(k).map_or("", |x| x.as_str());
                        let e1 = c1.entry(id.clone()).or_insert((0.0, 0.0));
                        for (k, g) in argv_groups.iter().enumerate() {
                            if *g == groups[gi] {
                                e1.0 += perl_num(get(k));
                                e1.1 += 1.0;
                            }
                        }
                        let e2 = c2.entry(id.clone()).or_insert((0.0, 0.0));
                        for (k, g) in argv_groups.iter().enumerate() {
                            if *g == groups[gj] {
                                e2.0 += perl_num(get(k));
                                e2.1 += 1.0;
                            }
                        }
                        picked
                            .iter()
                            .map(|&k| {
                                if mode == Mode::Limma {
                                    get(k).to_string()
                                } else {
                                    perl_fmt((perl_num(get(k)) + 0.5).floor())
                                }
                            })
                            .collect()
                    })
                    .collect();
                let inp = RInput {
                    samples,
                    treatment,
                    batch: if batch_flag { Some(batch) } else { None },
                    norm,
                    ids,
                    values,
                };
                let f = RFiles::new();
                if mode == Mode::EdgeR && inp.batch.is_none() && !replicates {
                    eprintln!("\tSetting commonDispersion to {}", common_disp);
                }
                let script =
                    test_script(&f, mode, batch_flag, tag_dir_norm, replicates, &common_disp);
                let res = compare(
                    &inp,
                    mode,
                    tag_dir_norm,
                    replicates,
                    &common_disp,
                    use_r,
                    &f,
                    &script,
                );
                let lines = res.clone().unwrap_or_default();
                let (gi_n, gj_n) = (&groups[gi], &groups[gj]);
                let mut up_out = String::new();
                let mut dn_out = String::new();
                let (mut num_up, mut num_dn, mut num_total) = (0usize, 0usize, 0usize);
                let mut comp: HashMap<String, String> = HashMap::new();
                let lab = if mode == Mode::Limma {
                    "Difference"
                } else {
                    "Log2 Fold Change"
                };
                for (cnt, l) in lines.iter().enumerate() {
                    let l = l.replace('"', "");
                    let line: Vec<String> = split_tabs(&l)
                        .iter()
                        .map(|x| x.trim().to_string())
                        .collect();
                    if cnt == 0 {
                        let h = format!(
                            "\t{gi_n} vs. {gj_n} {lab}\t{gi_n} vs. {gj_n} p-value\t{gi_n} vs. {gj_n} adj. p-value"
                        );
                        let _ = write!(stdout, "{}", h);
                        if !export.is_empty() {
                            up_out = format!("{}{}\n", def_header, h);
                            dn_out = up_out.clone();
                        }
                        continue;
                    }
                    let g = |k: usize| line.get(k).cloned().unwrap_or_default();
                    let (id, mut fc, mut p, mut fdr) = match mode {
                        Mode::Limma if batch_flag => (g(0), g(2), g(5), g(6)),
                        Mode::Limma => (g(0), g(1), g(4), g(5)),
                        Mode::EdgeR if batch_flag => (g(0), g(1), g(4), g(5)),
                        Mode::EdgeR => (g(0), g(1), g(3), g(4)),
                        Mode::Deseq => (g(0), g(5), g(6), g(7)),
                        Mode::Deseq2 => (g(0), g(2), g(5), g(6)),
                    };
                    if fc == "-Inf" || fc == "-inf" {
                        fc = "-10".into();
                    }
                    if fc == "Inf" || fc == "inf" {
                        fc = "10".into();
                    }
                    if fdr == "NA" || pn(&fdr) > 1.0 {
                        fdr = "1".into();
                    }
                    if p == "NA" || pn(&p) > 1.0 {
                        p = "1".into();
                    }
                    let Some(ogv) = og.get(&id) else { continue };
                    let s = format!("\t{}\t{}\t{}", fc, p, fdr);
                    num_total += 1;
                    let (fv, pv, qv) = (pn(&fc), pn(&p), pn(&fdr));
                    if (!pvalue_cutoff.is_empty() && pv < p_c) || qv < fdr_c {
                        if fv > l2 {
                            num_up += 1;
                            if !export.is_empty() {
                                up_out.push_str(&format!("{}{}\n", ogv, s));
                            }
                        } else if fv < -l2 {
                            num_dn += 1;
                            if !export.is_empty() {
                                dn_out.push_str(&format!("{}{}\n", ogv, s));
                            }
                        }
                    }
                    comp.insert(id.clone(), s);
                    if let Some(chr) = chr_of.get(&id) {
                        if let Some((_, rows)) = stitch_rows.iter_mut().find(|(c, _)| c == chr) {
                            if let Some((_, r)) = rows.iter_mut().find(|(n, _)| *n == id) {
                                if let (Some(a), Some(b)) = (c1.get(&id), c2.get(&id)) {
                                    r.diff = fv;
                                    r.fdr = qv;
                                    r.c1 = a.0 / a.1;
                                    r.c2 = b.0 / b.1;
                                }
                            }
                        }
                    }
                }
                if !export.is_empty() {
                    let _ =
                        std::fs::write(format!("{}.Up_{}_vs_{}.txt", export, gj_n, gi_n), &up_out);
                    let _ = std::fs::write(
                        format!("{}.Down_{}_vs_{}.txt", export, gj_n, gi_n),
                        &dn_out,
                    );
                }
                comps.push(comp);
                if num_total == 0 {
                    let _ = stdout.flush();
                    eprintln!("!!! Warnining - something likely failed during R execution.");
                    eprintln!("!!! R script that was used:");
                    for l in script.split_inclusive('\n') {
                        eprint!("\t{}", l);
                    }
                    if !show_r {
                        eprintln!("!!! R execution details:");
                        if let Err(e) = &res {
                            for l in e.split_inclusive('\n') {
                                eprint!("\t{}", l);
                            }
                            if !e.ends_with('\n') {
                                eprintln!();
                            }
                        }
                    }
                    std::process::exit(0);
                }
                if show_r {
                    for l in script.split_inclusive('\n') {
                        eprint!("\t{}", l);
                    }
                }
                let sig = if pvalue_cutoff.is_empty() {
                    format!("FDR<{}", fdr_cutoff)
                } else {
                    format!("p<{}", pvalue_cutoff)
                };
                eprintln!("\tOutput Stats {} vs. {}:", gi_n, gj_n);
                eprintln!("\t\tTotal Genes: {}", num_total);
                eprintln!(
                    "\t\tTotal Up-regulated in {} vs. {}: {} ({:.3}%) [log2fold>{}, {}]",
                    gj_n,
                    gi_n,
                    num_up,
                    num_up as f64 / num_total as f64 * 100.0,
                    log2_cutoff,
                    sig
                );
                eprintln!(
                    "\t\tTotal Dn-regulated in {} vs. {}: {} ({:.3}%) [log2fold<-{}, {}]",
                    gj_n,
                    gi_n,
                    num_dn,
                    num_dn as f64 / num_total as f64 * 100.0,
                    log2_cutoff,
                    sig
                );
                if stitch && !export.is_empty() {
                    let args = (pn(&min_len), pn(&min_pos), pn(&max_neg), pn(&bridge));
                    let nu = stitch_regions(
                        &stitch_rows,
                        &format!("{}.Up_{}_vs_{}.regions.txt", export, gj_n, gi_n),
                        fdr_c,
                        l2,
                        args.0,
                        args.1,
                        args.2,
                        args.3,
                        false,
                    );
                    let nd = stitch_regions(
                        &stitch_rows,
                        &format!("{}.Down_{}_vs_{}.regions.txt", export, gj_n, gi_n),
                        fdr_c,
                        l2,
                        args.0,
                        args.1,
                        args.2,
                        args.3,
                        true,
                    );
                    eprintln!(
                        "\n\t\tTotal continuous domains: {} (Up) and {} (Down)",
                        nu, nd
                    );
                }
            }
        }
    }
    let _ = writeln!(stdout);
    for id in &order {
        let _ = write!(stdout, "{}", og[id]);
        for c in &comps {
            match c.get(id) {
                Some(s) => {
                    let _ = write!(stdout, "{}", s);
                }
                None => {
                    let _ = write!(stdout, "\t0\t1\t1");
                }
            }
        }
        let _ = writeln!(stdout);
    }
    let _ = stdout.flush();
    eprintln!();
}
