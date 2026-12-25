#!/usr/bin/env python3
"""Draw the README figures from the measurements in this directory.

    python3 bench/plot.py

Reads runs.csv and summary.csv and writes time.svg, runs.svg and memory.svg.
Needs only the Python standard library.
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
INK, INK2, GRID, SURFACE = "#191919", "#666666", "#e6e6e6", "#ffffff"
RS, HOMER, THIRD = "#257de0", "#f47230", "#00b894"
FONT = "font-family=\"-apple-system,'Segoe UI',Helvetica,Arial,sans-serif\""


def read(name):
    with open(os.path.join(HERE, name), newline="") as fh:
        return list(csv.DictReader(fh))


def text(x, y, s, size=13, fill=INK, anchor="start", weight="normal"):
    s = s.replace("&", "&amp;").replace("<", "&lt;")
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" '
            f'text-anchor="{anchor}" font-weight="{weight}" {FONT}>{s}</text>')


def dot(x, y, fill, r=6):
    return (f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" '
            f'stroke="{SURFACE}" stroke-width="2"/>')


def svg(name, w, h, body, title):
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" '
           f'width="{w}" height="{h}" role="img" aria-label="{title}">',
           f'<rect width="{w}" height="{h}" fill="{SURFACE}"/>'] + body + ["</svg>"]
    with open(os.path.join(HERE, name), "w") as fh:
        fh.write("\n".join(out) + "\n")


def fmt_time(s):
    if s < 10:
        return f"{s:.1f} s"
    if s < 90:
        return f"{s:.0f} s"
    m, sec = divmod(round(s), 60)
    return f"{m} min" if m >= 20 else f"{m} min {sec} s"


def fmt_tick(v):
    return f"{v:g} s" if v < 10000 else f"{v:,.0f} s"


def fmt_mem(mb):
    return f"{mb / 1024:.1f} GB" if mb >= 1000 else f"{mb:.0f} MB"


def legend(x, y, items):
    out = []
    for label, colour in items:
        out.append(dot(x + 6, y - 4, colour))
        out.append(text(x + 18, y, label, 13, INK2))
        x += 30 + 7.2 * len(label)
    return out


def dumbbell(name, title, subtitle, rows, ticks, fmt, unit_note, better):
    """rows: (label, sublabel, homer value, homer-rs value)."""
    left, right, top, step = 300, 190, 96, 46
    w = 960
    h = top + step * len(rows) + 50
    lo, hi = math.log10(ticks[0][0]), math.log10(ticks[-1][0])
    px = lambda v: left + (math.log10(v) - lo) / (hi - lo) * (w - left - right)
    b = [text(24, 32, title, 17, INK, weight="600"), text(24, 54, subtitle, 13, INK2)]
    b += legend(left, 78, [("HOMER 5.1", HOMER), ("homer-rs", RS)])
    bottom = top + step * len(rows) - 10
    for v, lab in ticks:
        b.append(f'<line x1="{px(v):.1f}" y1="{top - 6}" x2="{px(v):.1f}" y2="{bottom}" stroke="{GRID}"/>')
        b.append(text(px(v), bottom + 18, lab, 12, INK2, "middle"))
    b.append(text(left, bottom + 38, unit_note, 12, INK2))
    for i, (label, sub, hv, rv, *rest) in enumerate(rows):
        sp = rest[0] if rest else None
        y = top + step * i + 14
        b.append(text(24, y - 2, label, 13, INK, weight="600"))
        b.append(text(24, y + 14, sub, 12, INK2))
        b.append(f'<line x1="{px(rv):.1f}" y1="{y}" x2="{px(hv):.1f}" y2="{y}" stroke="#bdbdbd" stroke-width="2"/>')
        b.append(dot(px(hv), y, HOMER))
        b.append(dot(px(rv), y, RS))
        hi_first = hv >= rv
        b.append(text(px(hv) + (11 if hi_first else -11), y + 4, fmt(hv), 12, INK2, "start" if hi_first else "end"))
        b.append(text(px(rv) + (-11 if hi_first else 11), y + 4, fmt(rv), 12, INK2, "end" if hi_first else "start"))
        ratio = sp if sp else hv / rv
        note = f"{ratio:.0f}×" if ratio >= 10 else f"{ratio:.1f}×"
        b.append(text(w - 24, y + 4, f"{note} {better}" if ratio >= 1 else f"{1 / ratio:.1f}× more", 13, INK, "end", "600"))
    svg(name, w, h, b, title)


def scatter(name, runs):
    w, h, left, top, size = 700, 560, 76, 92, 420
    xt = [0.1, 1, 10, 100, 1000, 10000]
    yt = [0.1, 1, 10, 100, 1000, 10000]
    xlo, xhi, ylo, yhi = math.log10(0.1), math.log10(10000), math.log10(0.1), math.log10(10000)
    px = lambda v: left + (math.log10(v) - xlo) / (xhi - xlo) * size
    py = lambda v: top + size - (math.log10(v) - ylo) / (yhi - ylo) * size
    # runs under 0.1 s for HOMER (tiny edge-case inputs) are off the log scale
    runs = [r for r in runs if r[1] >= 0.1]
    n = len(runs)
    b = [text(24, 32, f"Every test run: {n} option sets, HOMER against homer-rs", 17, INK, weight="600"),
         text(24, 54, "One dot per run, same input and options for both. Below the line = homer-rs is faster.", 13, INK2)]
    cols = [("Tag directories, tracks and Hi-C", THIRD), ("Peaks, comparison and helper scripts", HOMER), ("Annotation and quantification", RS)]
    group = {"makeTagDirectory": 0, "analyzeHiC": 0, "findTADsAndLoops": 0, "findTADsAndLoops score": 0, "runHiCpca": 0, "makeUCSCfile": 0, "makeUCSCfile -bigWig": 0, "bedGraphToBigWig": 0, "makeBigWig": 0, "findPeaks": 1, "getTSSfromReads": 1, "findcsRNATSS": 1, "annotateTranscripts": 1, "homerTools": 1, "getMappableRegions": 1, "findHiCDomains": 0, "annotateInteractions": 0, "merge2Dbed": 0, "tagDir2HiCsummary": 0, "getHiCcorrDiff": 0, "findMotifsGenome": 1, "findMotifs": 1, "homer2": 1, "getDifferentialPeaks": 1, "mergePeaks": 1, "adjustPvalueMatrix": 1,
             "annotatePeaks": 2, "analyzeRepeats": 2, "DESeq2 vst": 2, "DESeq2 rlog": 2, "edgeR": 2, "limma": 2, "DESeq2 test": 2, "getDiffExpression": 2, "getDifferentialPeaksReplicates": 1}
    b += legend(left, 78, cols)
    for v in xt:
        if xlo <= math.log10(v) <= xhi:
            b.append(f'<line x1="{px(v):.1f}" y1="{top}" x2="{px(v):.1f}" y2="{top + size}" stroke="{GRID}"/>')
            b.append(text(px(v), top + size + 18, fmt_tick(v), 12, INK2, "middle"))
    for v in yt:
        if ylo <= math.log10(v) <= yhi:
            b.append(f'<line x1="{left}" y1="{py(v):.1f}" x2="{left + size}" y2="{py(v):.1f}" stroke="{GRID}"/>')
            b.append(text(left - 8, py(v) + 4, fmt_tick(v), 12, INK2, "end"))
    b.append(f'<clipPath id="c"><rect x="{left}" y="{top}" width="{size}" height="{size}"/></clipPath>')
    for k, lab in ((1, "same speed"), (10, "10× faster")):
        b.append(f'<line x1="{px(0.1):.1f}" y1="{py(0.1 / k):.1f}" x2="{px(10000):.1f}" y2="{py(10000 / k):.1f}" '
                 f'stroke="#9c9c9c" stroke-dasharray="4 4" clip-path="url(#c)"/>')
        b.append(text(px(10000) + 6, py(10000 / k) + 4, lab, 12, INK2))
    for cmd, hv, rv in runs:
        b.append(dot(px(hv), py(max(rv, 0.1)), cols[group.get(cmd, 1)][1], 5))
    b.append(text(left + size / 2, top + size + 42, "HOMER 5.1 wall time", 12, INK2, "middle"))
    b.append(f'<text transform="translate(22 {top + size / 2}) rotate(-90)" font-size="12" fill="{INK2}" '
             f'text-anchor="middle" {FONT}>homer-rs wall time</text>')
    svg(name, w + 60, h, b, "Per-run wall time, HOMER against homer-rs")


def main():
    runs = read("runs.csv")
    pair = {}
    for r in runs:
        pair.setdefault((r["command"], r["case"]), {})[r["tool"]] = (float(r["wall_s"]), float(r["peak_rss_mb"]))
    summary = {r["key"]: r for r in read("summary.csv")}

    def total(cmd, keep=lambda k: True):
        v = [p for (c, k), p in pair.items() if c == cmd and keep(k)]
        return len(v), sum(p["homer"][0] for p in v), sum(p["homer-rs"][0] for p in v)

    gro = lambda k: k.endswith("-gro")
    oligo = lambda k: k.startswith("norm-o")
    gcn = lambda k: k.startswith("norm-n")
    n_ann, ha, ra = total("annotatePeaks")
    n_fp, hf, rf = total("findPeaks", lambda k: not gro(k))
    n_gro, hg, rg = total("findPeaks", gro)
    n_tag, ht, rt = total("makeTagDirectory", lambda k: k != "gc" and not k.startswith(("norm-o", "norm-n", "hic-")))
    n_hd, hh, rh = total("makeTagDirectory", lambda k: k.startswith("hic-"))
    n_hic, hx, rx = total("analyzeHiC", lambda k: not k.startswith("B"))
    n_dn, hy, ry = total("analyzeHiC", lambda k: k.startswith("B"))
    n_td, hq, rq = total("findTADsAndLoops")
    n_pc, hp, rp = total("runHiCpca")
    n_ol, ho, ro = total("makeTagDirectory", oligo)
    n_gc, hn, rn = total("makeTagDirectory", gcn)
    n_rna, hr, rr = total("analyzeRepeats")
    n_df, hd, rd = total("getDifferentialPeaks")
    n_mg, hm, rm = total("mergePeaks")
    n_u1, hu1, ru1 = total("makeUCSCfile")
    n_u2, hu2, ru2 = total("makeUCSCfile -bigWig")
    n_bw, hb, rb = total("bedGraphToBigWig")
    n_mb, hmb, rmb = total("makeBigWig")
    n_vs, hvs, rvs = total("DESeq2 vst")
    n_rl, hrl, rrl = total("DESeq2 rlog")
    n_dt, hdt, rdt = total("DESeq2 test")
    n_ap, hap, rap = total("adjustPvalueMatrix")
    n_er, her, rer = total("edgeR")
    n_ts, hts, rts = total("findTADsAndLoops score")
    hcs = [total(c) for c in ("findHiCDomains", "annotateInteractions", "merge2Dbed", "tagDir2HiCsummary", "getHiCcorrDiff")]
    n_hc, hhc, rhc = sum(x[0] for x in hcs), sum(x[1] for x in hcs), sum(x[2] for x in hcs)
    n_fo, hfo, rfo = total("findMotifsGenome")
    n_h2, hh2, rh2 = total("homer2")
    n_fx, hfx, rfx = total("findMotifs")
    hts_ = [total(c) for c in sorted({c for (c, k) in pair if c.startswith("homerTools ")})]
    n_ht, hht, rht = sum(x[0] for x in hts_), sum(x[1] for x in hts_), sum(x[2] for x in hts_)
    n_gm, hgm, rgm = total("getMappableRegions")
    tss_ = [total(c) for c in ("getTSSfromReads", "findcsRNATSS", "annotateTranscripts")]
    n_ts3, hts3, rts3 = sum(x[0] for x in tss_), sum(x[1] for x in tss_), sum(x[2] for x in tss_)
    n_ge, hge, rge = total("getDiffExpression")
    n_gr, hgr, rgr = total("getDifferentialPeaksReplicates")
    n_lm, hlm, rlm = total("limma")
    helpers = ["adjustPeakFile", "getDistalPeaks", "getRandomReads", "tagDir2bed", "mergeData", "resizePosFile", "getPartOfPromoter", "getTopPeaks", "getGenesInCategory", "getFocalPeaks", "addDataHeader", "addData", "getPos", "getChrLengths"]
    hs = [total(c) for c in helpers]
    n_hs, hhs, rhs = sum(x[0] for x in hs), sum(x[1] for x in hs), sum(x[2] for x in hs)
    gc = pair[("makeTagDirectory", "gc")]
    full, known = summary["findMotifsGenome_full"], summary["findMotifsGenome_known"]
    rows = [
        ("findMotifsGenome", "41,952 peaks, known + de novo motifs", float(full["homer_wall_s"]), float(full["rs_wall_s"]), float(full["speedup"])),
        ("findMotifsGenome -nomotif", "41,952 peaks, known motifs only", float(known["homer_wall_s"]), float(known["rs_wall_s"]), float(known["speedup"])),
        ("findMotifsGenome, other options", f"{n_fo} option sets on 800 peaks, total", hfo, rfo),
        ("homer2 denovo -stat zscore, -opt", f"{n_h2} option sets, total", hh2, rh2),
        ("findMotifs (FASTA and promoters)", f"{n_fx} option sets, total", hfx, rfx),
        ("homerTools (extract, freq, trim, cluster, ...)", f"{n_ht} option sets, total", hht, rht),
        ("getMappableRegions", f"{n_gm} option sets, total", hgm, rgm),
        ("TSS and transcript scripts (3)", f"{n_ts3} option sets, total", hts3, rts3),
        ("makeTagDirectory, oligo bias", f"{n_ol} option sets, total", ho, ro),
        ("analyzeHiC -distNorm", f"{n_dn} option sets, total", hy, ry),
        ("analyzeHiC", f"{n_hic} option sets, total", hx, rx),
        ("findTADsAndLoops", f"{n_td} option sets, total", hq, rq),
        ("findTADsAndLoops score", f"{n_ts} option sets, total", hts, rts),
        ("Hi-C scripts (5)", f"{n_hc} option sets, total", hhc, rhc),
        ("runHiCpca", f"{n_pc} option sets, total", hp, rp),
        ("analyzeRepeats", f"{n_rna} option sets, total", hr, rr),
        ("annotatePeaks", f"{n_ann} option sets, total", ha, ra),
        ("findPeaks", f"{n_fp} option sets, total", hf, rf),
        ("findPeaks -style groseq", f"{n_gro} option sets, total", hg, rg),
        ("makeTagDirectory -normGC", f"{n_gc} option sets, total", hn, rn),
        ("makeTagDirectory -checkGC", "1 M reads against hg38", gc["homer"][0], gc["homer-rs"][0]),
        ("makeTagDirectory", f"{n_tag} option sets, total", ht, rt),
        ("makeTagDirectory, Hi-C", f"{n_hd} option sets, total", hh, rh),
        ("getDifferentialPeaks", f"{n_df} option sets, total", hd, rd),
        ("mergePeaks", f"{n_mg} option sets, total", hm, rm),
        ("makeUCSCfile", f"{n_u1 + n_u2} option sets, total", hu1 + hu2, ru1 + ru2),
        ("makeBigWig", f"{n_mb} option sets, total", hmb, rmb),
        ("bedGraph to bigWig", f"{n_bw} files, against UCSC's C tool", hb, rb),
        ("DESeq2 vst", f"{n_vs} count tables, against R", hvs, rvs),
        ("DESeq2 rlog", f"{n_rl} count tables, against R", hrl, rrl),
        ("DESeq2 test (DESeq + results)", f"{n_dt} count tables, against R", hdt, rdt),
        ("getDiffExpression", f"{n_ge} option sets, total", hge, rge),
        ("getDifferentialPeaksReplicates", f"{n_gr} option sets, total", hgr, rgr),
        ("edgeR", f"{n_er} count tables, against R", her, rer),
        ("limma", f"{n_lm} tables, against R", hlm, rlm),
        ("adjustPvalueMatrix", f"{n_ap} option sets, total", hap, rap),
        ("Helper scripts (14)", f"{n_hs} option sets, total", hhs, rhs),
    ]
    # the same rows for the README's speed table
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "time_rows.csv"), "w") as f:
        f.write("label,detail,homer_s,rs_s,speedup\n")
        for r in rows:
            f.write(f'"{r[0]}","{r[1]}",{r[2]:.2f},{r[3]:.2f},{(r[4] if len(r) > 4 else r[2] / r[3]):.1f}\n')
    dumbbell("time.svg", "Wall time, HOMER 5.1 against homer-rs",
             "Same inputs and options, 4-core 2.1 GHz Xeon VM. Left is faster.",
             rows, [(1, "1 s"), (10, "10 s"), (60, "1 min"), (600, "10 min"), (3600, "1 h"), (10800, "3 h")],
             fmt_time, "Log scale.", "faster")

    def mem(cmd, case):
        p = pair[(cmd, case)]
        return p["homer"][1], p["homer-rs"][1]

    def worst(cmd, skip=()):
        v = [p for (c, k), p in pair.items() if c == cmd and k not in skip]
        return max(p["homer"][1] for p in v), max(p["homer-rs"][1] for p in v)

    rows = [
        ("annotatePeaks with genes", "27,116 peaks, hg38 RefSeq GTF", *mem("annotatePeaks", "B")),
        ("annotatePeaks with motifs", "largest of the motif runs", *worst_of(pair, "annotatePeaks", "IJKLSTM")),
        ("analyzeRepeats", "largest of the runs", *worst("analyzeRepeats")),
        ("findPeaks", "largest of the runs", *worst("findPeaks", skip=("A-gro", "B-gro", "C-gro"))),
        ("findPeaks -style groseq", "with a mappability track", *mem("findPeaks", "B-gro")),
        ("makeTagDirectory -checkGC", "whole genome in memory", *mem("makeTagDirectory", "gc")),
        ("makeTagDirectory", "largest of the other runs",
         *worst("makeTagDirectory", skip=["gc"] + [k for c, k in pair if k.startswith(("norm-", "hic-"))])),
        ("makeTagDirectory, Hi-C", "largest of the runs", *worst_of(pair, "makeTagDirectory", [k for c, k in pair if k.startswith("hic-")])),
        ("analyzeHiC", "largest of the runs", *worst("analyzeHiC")),
        ("findTADsAndLoops", "largest of the runs", *worst("findTADsAndLoops")),
        ("runHiCpca", "largest of the runs", *worst("runHiCpca")),
        ("mergePeaks", "largest of the runs", *worst("mergePeaks")),
        ("makeUCSCfile", "largest of the runs", *worst("makeUCSCfile")),
        ("bedGraph to bigWig", "largest file, against UCSC's C tool", *worst("bedGraphToBigWig")),
    ]
    dumbbell("memory.svg", "Peak memory, HOMER 5.1 against homer-rs",
             "Largest resident size of the process and its children. Left is smaller.",
             rows, [(10, "10 MB"), (100, "100 MB"), (1024, "1 GB"), (8192, "8 GB")],
             fmt_mem, "Log scale.", "less")

    scatter("runs.svg", [(c, p["homer"][0], p["homer-rs"][0]) for (c, k), p in pair.items()])


def worst_of(pair, cmd, cases):
    v = [p for (c, k), p in pair.items() if c == cmd and k in cases]
    return max(p["homer"][1] for p in v), max(p["homer-rs"][1] for p in v)


if __name__ == "__main__":
    main()
