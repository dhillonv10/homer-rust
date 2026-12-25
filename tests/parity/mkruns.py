#!/usr/bin/env python3
"""Collect the timing logs of the test suites into bench/runs.csv."""
import csv, re, sys
D = '/home/user/reference/data'
out = csv.writer(open('/home/user/homer-rs/bench/runs.csv', 'w', newline=''), lineterminator='\n')
out.writerow(['command', 'case', 'options', 'tool', 'wall_s', 'peak_rss_mb'])
opts = {}
for line in open(f'{D}/t4/rcmp.sh'):
    m = re.match(r'run (\S+) (.*)', line)
    if m: opts[('makeTagDirectory', m[1])] = m[2].replace('../hg38.fa', 'hg38.fa').replace('h.', '')
for line in open(f'{D}/t4/pkcmp.sh'):
    m = re.match(r'want \S+ && fp (\S+) (.*)', line)
    if m: opts[('findPeaks', m[1])] = m[2].replace('h.', '').replace('pk/r.K.', '')
for line in open(f'{D}/t5/cases.txt'):
    p = line.split(None, 1)
    if len(p) == 2:
        opts[('annotatePeaks', p[0])] = p[1].strip().replace('../t4/h.', '').replace('../', '').replace('X.', '')
for r in csv.reader(open(f'{D}/t4/bench.csv')):
    assert r[5] == '0', r
    out.writerow([r[0], r[1], opts[(r[0], r[1])], r[2], r[3], r[4]])
import glob
for f in sorted([f for f in glob.glob(f'{D}/t5/cases*.txt') if f[-6:-4] not in ('10', '11') and not f.endswith('/cases.txt')]):
    for line in open(f):
        p = line.split(None, 1)
        if len(p) == 2:
            opts[('annotatePeaks', p[0])] = p[1].strip().replace('../t4/h.', '').replace('../', '').replace('X.', '')
# last run of each case; homer-rs runs were re-timed in later files
ann = {}
for tool, fs in (('homer', ['stats.homer.csv']), ('homer-rs', ['stats.rs.csv', 'stats.rs3.csv', 'stats.rs7.csv'])):
    for f in fs:
        for r in csv.reader(open(f'{D}/t5/{f}')):
            assert r[3] == '0', r
            ann[(r[0], tool)] = r
# annotatePeaks -vst / -rlog (t5/dqcmp.sh)
for row in csv.reader(open(f'{D}/t5/dq/stats.csv')):
    cmd, case, tool, wall, rss, rc = row
    assert rc == '0', row
    ann[(case, tool)] = [case, wall, rss, rc]
    opts[('annotatePeaks', case)] = 'peaks.txt hg38.fa -nogene -size 1000 -d chip input histone -' + case[1:]
for (case, tool), r in ann.items():
    if (case, 'homer') in ann and (case, 'homer-rs') in ann:
        out.writerow(['annotatePeaks', case, opts[('annotatePeaks', case)], tool, r[1], r[2]])


def last(path):
    """label rows 'command,case,tool,wall,rss,rc'; keep the last run of each."""
    seen = {}
    for r in csv.reader(open(path)):
        assert r[5] == '0', r
        seen[(r[0], r[1], r[2])] = r
    return seen

def script_opts(path, pat, cmd, clean=lambda s: s, prefix=''):
    for line in open(path):
        m = re.match(pat, line)
        if m: opts[(cmd, prefix + m[1])] = clean(m[2].strip())

tidy = lambda s: s.replace('h.', '').replace('../hg38.fa', 'hg38.fa').replace('../t4/', '').replace('../', '')
script_opts(f'{D}/t6/gcmp.sh', r'g (\S+) (.*)', 'findPeaks', tidy)
for k in [k for k in opts if k[0] == 'findPeaks' and len(k[1]) == 1 and k[1] in 'ABCDEF']:
    opts[('findPeaks', k[1] + '-gro')] = opts.pop(k)
script_opts(f'{D}/t6/mpk.sh', r'g (M\d) (.*)', 'findPeaks', tidy)
for k in [k for k in opts if k[0] == 'findPeaks' and re.fullmatch(r'M\d', k[1])]:
    opts[('findPeaks', k[1] + '-mC')] = opts.pop(k)
script_opts(f'{D}/t6/mcmp.sh', r'm (m[A-E]) (.*)', 'makeTagDirectory', tidy)
script_opts(f'{D}/t4/dcmp.sh', r'd (\S+) (.*)', 'getDifferentialPeaks', lambda s: tidy(s).replace('$P', 'peaks.txt'))
script_opts(f'{D}/t4/mcmp.sh', r'm (\S+) (.*)', 'mergePeaks',
            lambda s: s.replace('$P/', '').replace('$A', 'a.txt').replace('$B', 'b.txt').replace('$C', 'c.txt').replace('$D', 'd.txt'))
script_opts(f'{D}/t7/acmp.sh', r'a \w (\S+) (.*)', 'analyzeRepeats', tidy)
for line in sum((open(f'{D}/t8/{f}').read().splitlines() for f in ('cases.txt', 'cases2.txt', 'c_rest.txt')), []):
    n, o = line.split(None, 1)
    opts[('makeTagDirectory', 'norm-' + n)] = tidy(o)

rows = last(f'{D}/t6/bench2.csv')
rows.update(last(f'{D}/t6/bench3.csv'))       # GRO-seq after the scan was sped up
for f in ('t4/df/stats.csv', 't4/mg/stats.csv', 't7/ar/stats.csv'):
    rows.update(last(f'{D}/{f}'))
def last_ok(path, skip=()):
    seen = {}
    for r in csv.reader(open(path)):
        if r[1] in skip:
            continue
        assert r[5] == '0', r
        seen[(r[0], r[1], r[2])] = r
    return seen
# o5: HOMER runs out of memory (14-mer oligo table)
for (cmd, case, tool), r in last_ok(f'{D}/t8/stats.csv', ('o5',)).items():
    rows[(cmd, 'norm-' + case, tool)] = [cmd, 'norm-' + case] + r[2:]
for line in open(f'{D}/t9/cases.txt'):
    n, o = line.split(None, 1)
    opts[('makeTagDirectory', 'hic-' + n)] = tidy(o.strip())
for (cmd, case, tool), r in last(f'{D}/t9/stats.csv').items():
    rows[(cmd, 'hic-' + case, tool)] = [cmd, 'hic-' + case] + r[2:]
for line in open(f'{D}/t10/cases.txt'):
    n, o = line.split(None, 1)
    opts[('analyzeHiC', n)] = o.strip()
for tool, f in (('homer', 'stats.homer.csv'), ('homer-rs', 'stats.rs.csv')):
    for r in csv.reader(open(f'{D}/t10/{f}')):
        assert r[3] == '0', r
        rows[('analyzeHiC', r[0], tool)] = ['analyzeHiC', r[0], tool, r[1], r[2], r[3]]
last_tad = {}
for r in csv.reader(open(f'{D}/t10/tad/stats.csv')):
    _, case, tool = r[0].split()
    last_tad[(case, tool)] = r
for line in open(f'{D}/t10/tad/cases.txt'):
    n, o = line.split(None, 1)
    opts[('findTADsAndLoops', n)] = o.strip()
for (case, tool), r in last_tad.items():
    assert r[3] == '0', r
    rows[('findTADsAndLoops', case, tool)] = ['findTADsAndLoops', case, tool, r[1], r[2], r[3]]
last_pca = {}
for r in csv.reader(open(f'{D}/t11/stats.csv')):
    _, case, tool = r[0].split()
    if tool in ('homer', 'homer-rs'):
        last_pca[(case, tool)] = r
for line in open(f'{D}/t11/cases.txt'):
    n, pre, o = (line.split(None, 2) + [''])[:3]
    opts[('runHiCpca', n)] = o.strip()
# runHiCpca.pl sleeps 5 s before making a background model (every case starts
# without one) and 5 s more when no seed regions are given (P1): left out
for (case, tool), r in last_pca.items():
    assert r[3] == '0', r
    wall = float(r[1])
    if tool == 'homer':
        wall -= 10 if case == 'P1' else 5
    rows[('runHiCpca', case, tool)] = ['runHiCpca', case, tool, '%.2f' % wall, r[2], r[3]]
# t12: browser tracks. bedGraphToBigWig is UCSC's C program (labelled ucsc);
# the cases each tool refuses (W14, X5, X6, B6, B7) are left out.
T12 = {'ucsc': ('makeUCSCfile', 'cases.txt', 1), 'bigwig': ('bedGraphToBigWig', 'bw/cases.txt', 1),
       'ucscbw': ('makeUCSCfile -bigWig', 'bw/mcases.txt', 1), 'makebigwig': ('makeBigWig', 'bw/mkcases.txt', 1)}
refused = {'W14', 'X5', 'X6', 'B6', 'B7'}
last12 = {}
for r in csv.reader(open(f'{D}/t12/stats.csv')):
    kind, case, tool = r[0].split()
    if case in refused:
        continue
    last12[(T12[kind][0], case, 'homer' if tool == 'ucsc' else tool)] = r
for kind, (cmd, f, _) in T12.items():
    for line in open(f'{D}/t12/{f}'):
        if line.strip():
            n, o = (line.split(None, 1) + [''])[:2]
            opts[(cmd, n)] = o.strip()
for (cmd, case, tool), r in last12.items():
    assert r[3] == '0', r
    rows[(cmd, case, tool)] = [cmd, case, tool, r[1], r[2], r[3]]
# t13: DESeq2 vst/rlog on simulated count tables, homer-rs against R + DESeq2.
# Tables where DESeq2 needs its local-regression trend run R in homer-rs too
# (named in r.<case>.err), so they are left out of the speed comparison.
last13 = {}
for r in csv.reader(open(f'{D}/t13/stats.csv')):
    _, case, tool = r[0].split()
    if r[3] != '0' or 'running R' in open(f'{D}/t13/r.{case}.err').read():
        continue  # refusals (c5 vst) and R fallbacks
    last13[(case, 'homer' if tool == 'R' else tool)] = r
for (case, tool), r in last13.items():
    assert r[3] == '0', r
    if (case, 'homer') in last13 and (case, 'homer-rs') in last13:
        rows[('DESeq2 ' + case.split('.')[1], case, tool)] = ['DESeq2 ' + case.split('.')[1], case, tool, r[1], r[2], r[3]]
        opts[('DESeq2 ' + case.split('.')[1], case)] = case.split('.')[0] + '.txt'
# t14: adjustPvalueMatrix.pl (R's p.adjust, or -homer)
cases14 = dict(l.split(None, 1) for l in open(f'{D}/t14/cases.txt') if l.strip())
for r in csv.reader(open(f'{D}/t14/stats.csv')):
    cmd, case, tool, wall, rss, rc = r
    assert rc == '0', r
    rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
    opts[(cmd, case)] = cases14[case].strip()
# t16: small Perl helpers (resizePosFile.pl, mergeData.pl, ...)
cases16 = {}
for l in open(f'{D}/t16/cases.txt'):
    p = l.split()
    if len(p) >= 3 and not l.startswith('#'):
        cases16[p[0]] = ' '.join(p[3:]).replace('$IN/', '')
for r in csv.reader(open(f'{D}/t16/stats.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case not in cases16:
        continue  # cases since commented out
    rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
    opts[(cmd, case)] = cases16[case]
# t15: limma and edgeR (getDiffExpression.pl's R scripts), homer-rs against R
for r in csv.reader(open(f'{D}/t15/stats.csv')):
    cmd, case, tool, wall, rss, rc = r
    tool = 'homer' if tool == 'R' else tool
    rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
    opts[(cmd, case)] = case
# t18 getDiffExpression.pl, t19 getDifferentialPeaksReplicates.pl
for t, cf in (('t18', 'cases.txt'), ('t19', 'cases.txt')):
    cs = dict(l.split(None, 1) for l in open(f'{D}/{t}/{cf}') if l.strip() and not l.startswith('#'))
    for r in csv.reader(open(f'{D}/{t}/stats.csv')):
        cmd, case, tool, wall, rss, rc = r
        if case not in cs:
            continue
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].strip()
# t17: DESeq2's test and design-aware vst/rlog (getDiffExpression.pl's R steps)
import glob as _g, os as _os
for f in sorted(_g.glob(f'{D}/t17/H.*.time')):
    case = _os.path.basename(f)[2:-5]
    r = f'{D}/t17/R.{case}.time'
    if not _os.path.exists(r) or _os.path.exists(f'{D}/t17/R.{case}.fail'):
        continue
    kind = case.split('.')[1]
    cmd = {'test': 'DESeq2 test', 'vst': 'DESeq2 vst', 'vstb': 'DESeq2 vst', 'rlog': 'DESeq2 rlog'}[kind]
    for tool, path in (('homer', r), ('homer-rs', f)):
        rows[(cmd, 'T' + case, tool)] = [cmd, 'T' + case, tool, '%.2f' % float(open(path).read()), '0', '0']
    opts[(cmd, 'T' + case)] = case.split('.')[0] + '.counts.txt ' + kind
# t5/gacmp.sh: annotatePeaks with the genome package, -cTSS, -gff/-gff3
cs = dict(l.split(None, 1) for l in open(f'{D}/t5/cases10.txt') if l.strip() and not l.startswith('#'))
for r in csv.reader(open(f'{D}/t5/stats.ga.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs:
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].strip().replace('../t4/h.', '').replace('../', '').replace('X.', '')
# t5/xcmp.sh: annotatePeaks bedGraph/wig, -nuc/-di, -genomeOntology, motif files, ...
cs = dict(l.split(None, 1) for l in open(f'{D}/t5/cases11.txt') if l.strip() and not l.startswith('#'))
for r in csv.reader(open(f'{D}/t5/stats.x.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs:
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].strip().replace('../t4/h.', '').replace('../', '').replace('X.', '')
# t11/xcmp.sh: runHiCpca -cluster, -customRegions; HOMER's 5 s pauses (no
# seed regions, creating a background model) counted from its log and left
# out; the -sub/-bedGraph cases, which homer-rs refuses, are not timed
import re as _re
cs = {}
for l in open(f'{D}/t11/xcases.txt'):
    p = l.split(None, 3)
    if len(p) == 4 and p[1] == 'ok':
        cs[p[0]] = p[3].strip()
for r in csv.reader(open(f'{D}/t11/stats.x.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs:
        if tool == 'homer':
            n = len(_re.findall(r'(?i)pausing for 5|in 5 seconds', open(f'{D}/t11/x/hw/{case}/log').read()))
            wall = f'{float(wall) - 5 * n:.2f}'
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].replace('../', '')
# t9/xcmp.sh: findMotifsGenome -local/-fdr/-rna and other options, homer2
# -stat zscore/-opt (fm_fdr reads HOMER's own randomized runs, so it is not
# timed); the last run of each case counts
cs = {}
for l in open(f'{D}/t9/xcases.txt'):
    p = l.split(None, 2)
    if len(p) >= 2 and p[0] != 'fm_fdr':
        cs[p[0]] = (p[1], (p[2] if len(p) > 2 else '').strip())
for r in csv.reader(open(f'{D}/t9/stats.x.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs and rc == '0':
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case][1]
# t7/xcmp.sh: analyzeRepeats GFF, -gwasCatalog, packaged rna/repeats annotations
cs = {}
for l in open(f'{D}/t7/xcases.txt'):
    p = l.split(None, 2)
    if len(p) == 3 and not l.startswith('#'):
        cs[p[0]] = p[2].strip()
for r in csv.reader(open(f'{D}/t7/stats.x.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs:
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].replace('../', '')
# t20/cmp.sh: Hi-C scripts (findHiCDomains, annotateInteractions, merge2Dbed,
# tagDir2HiCsummary, getHiCcorrDiff)
cs = {}
for l in open(f'{D}/t20/cases.txt'):
    p = l.split(None, 3)
    if len(p) == 4 and not l.startswith('#') and p[1] != 'err':
        cs[p[0]] = p[3].strip()
for r in csv.reader(open(f'{D}/t20/stats.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs:
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].replace('$IN/', '').replace('$TD/', '')
# t21/cmp.sh: findMotifs.pl, FASTA and promoter modes (the -fdr case reads
# HOMER's own randomized runs, so it is not timed)
cs = {}
for l in open(f'{D}/t21/cases.txt'):
    p = l.split(None, 2)
    if len(p) == 3 and not l.startswith('#') and p[1] != 'fdr':
        cs[p[0]] = p[2].strip()
for r in csv.reader(open(f'{D}/t21/stats.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs and rc == '0':
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].replace('$IN/', '')
# t23/cmp.sh: homerTools subcommands and getMappableRegions (runs that end in
# an error, on purpose, are not timed)
cs = {}
for l in open(f'{D}/t23/cases.txt'):
    p = l.split(None, 1)
    if len(p) == 2 and not l.startswith('#'):
        cs[p[0]] = p[1].strip()
for r in csv.reader(open(f'{D}/t23/stats.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs and rc == '0':
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].replace('/home/user/reference/data/', '').replace('in/', '')
# t22/cmp.sh: getTSSfromReads, findcsRNATSS, annotateTranscripts (error cases
# are not timed)
cs = {}
for l in open(f'{D}/t22/cases.txt'):
    p = l.split(None, 3)
    if len(p) == 4 and not l.startswith('#') and p[1] != 'err':
        cs[p[0]] = p[3].strip()
for r in csv.reader(open(f'{D}/t22/stats.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs and rc == '0':
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].replace('$IN/', '')
# t10/xcmp.sh: analyzeHiC peak files, -ped, -compactionStats, -circos, ...
cs = dict(l.split(None, 1) for l in open(f'{D}/t10/xcases.txt') if l.strip() and not l.startswith('#'))
for r in csv.reader(open(f'{D}/t10/stats.x.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs:
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].strip().replace('../', '')
# t10/tad/score: findTADsAndLoops.pl score
cs = dict(l.split(None, 1) for l in open(f'{D}/t10/tad/score/cases.txt') if l.strip() and not l.startswith('#'))
for r in csv.reader(open(f'{D}/t10/tad/score/stats.csv')):
    cmd, case, tool, wall, rss, rc = r
    if case in cs:
        rows[(cmd, case, tool)] = [cmd, case, tool, wall, rss, rc]
        opts[(cmd, case)] = cs[case].strip().replace('../', '')
both = {(c, k) for (c, k, t) in rows if (c, k, 'homer') in rows and (c, k, 'homer-rs') in rows}
for (cmd, case, tool), r in rows.items():
    if (cmd, case) in both and (cmd, case) in opts:
        out.writerow([cmd, case, opts[(cmd, case)], tool, r[3], r[4]])
    else:
        print('skipped', cmd, case, tool, file=sys.stderr)
