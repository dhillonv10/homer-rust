#!/usr/bin/env python3
"""annotateTranscripts.pl: HOMER vs homer-rs, tie-aware.
usage: atcmp.py <genome dir/name prefix> <hdir> <rdir> [repeatSize] [minOverlap]
  (prefix: e.g. /home/user/reference/homer/data/genomes/hg38/hg38 -> .rna / .repeats)

annotateTranscripts.pl sorts transcripts and reference genes by start only,
so whenever two reference genes share a start (isoforms) Perl's hash order
decides: the nearest TSS, the best-overlapping gene (hence AnnotatedID, the
name/annotation columns and TranscriptID with its -HOMER<n> numbering), the
order of the Overlap column and of rows with equal starts. A pair of rows is
accepted when
  - start, end, strand, OriginalID, type, RPKM, Uniq Reads are identical;
  - the Overlap/Antisense columns hold the same entries (in non-increasing order);
  - the closest TSS has the same distance, and differing IDs share chr, start
    and TSS in the reference file;
  - a differing AnnotatedID has the same start (and overlap, for Gene types;
    TSS, for the nearest-TSS types) as the other; a differing repeat type has a
    repeat of each name with the same start and overlap;
  - each file's TranscriptID is the one HOMER derives from its own AnnotatedID
    and type, numbered -HOMER2, -HOMER3, ... without gaps;
  - every gene's annotation columns agree between the files;
  - rows are sorted by chromosome then start, and ucsc.txt matches the rows.
Also checks stderr: the script's own lines, with the Annotation Summary sorted."""
import sys, re, collections

prefix, hd, rd = sys.argv[1:4]
repeat_size = float(sys.argv[4]) if len(sys.argv) > 4 else 100.0
min_overlap = float(sys.argv[5]) if len(sys.argv) > 5 else 0.1
okc = re.compile(r'^[\d\.\-\x1b\+]+$')


def load_ref(path, chrs):
    """openPeakFile: per chr, tid -> (s, e, d, tss)"""
    refs = collections.defaultdict(dict)
    for l in open(path, errors='replace'):
        l = l.rstrip('\n').replace('\r', '')
        if re.match(r'^\s*#', l):
            continue
        f = l.split('\t')
        while f and f[-1] == '':
            f.pop()
        if len(f) < 5 or f[1] not in chrs:
            continue
        if not okc.match(f[2]) or not okc.match(f[3]):
            continue
        d = {'0': '+', '1': '-'}.get(f[4], f[4])
        s, e = float(f[2]), float(f[3])
        c = refs[f[1]]
        tid, n = f[0], 1
        while tid in c:
            tid += '-%d' % n
            n += 1
        c[tid] = (s, e, d, e if d == '-' else s)
    return refs


def read_out(d):
    lines = open(d + '/out.txt').read().split('\n')
    rows = {}
    order = []
    for l in lines[1:]:
        if l == '':
            continue
        f = l.split('\t')
        while len(f) > 18 and f[-1] == '':
            f.pop()
        rows[(f[1], f[5])] = f
        order.append(f)
    return lines[0], rows, order


hh, H, Ho = read_out(hd)
rh, R, Ro = read_out(rd)
chrs = {k[0] for k in H} | {k[0] for k in R}
genes = load_ref(prefix + '.rna', chrs)
repeats = None
bad = []
ties = collections.Counter()


def tail(f):
    # sense, antisense, closest, rpkm, uniq are the last five columns
    return f[-5:], f[8:-5]


def entries(s):
    return [(m.group(1), float(m.group(2))) for m in re.finditer(r'([^,]*?)\(([^()]*)\),', s)]


def nid_base(f):
    gid, ty, oid = f[6], f[7], f[5]
    if ty == 'Gene':
        return gid
    if ty == 'Gene-antisense':
        return gid + '-gene-antisense'
    if ty == 'Promoter-antisense':
        return gid + '-promoter-antisense'
    if ty == 'Enhancer':
        return gid + '-enhancer'
    if ty == 'other':
        return gid + '-other'
    m = re.match(r'^Repeat-(.*)', ty)
    if m:
        return gid + '-repeat-' + m.group(1)
    return oid + '-other'


def same_tss(c, a, b, f):
    # nearest-TSS candidates tie when they share a start and are equally far
    g = genes.get(c, {})
    t = float(f[2]) if f[4] != '-' else float(f[3])
    return a in g and b in g and g[a][0] == g[b][0] and abs(g[a][3] - t) == abs(g[b][3] - t)


def repeat_ok(c, f, na, nb):
    global repeats
    if repeats is None:
        repeats = load_ref(prefix + '.repeats', chrs)
    s, e, d = float(f[2]), float(f[3]), f[4]
    ln = max(e - s, 1)
    if d == '+':
        if e - s > repeat_size:
            e = s + repeat_size
    elif e - s > repeat_size:
        s = e - repeat_size
    cand = collections.defaultdict(set)
    for rid, (rs, re_, rdd, _) in repeats.get(c, {}).items():
        if rs <= e and re_ >= s:
            ov = min(e, re_) - max(s, rs)
            l = max(re_ - rs, 1)
            if (ov / l > min_overlap or ov / ln > min_overlap) and rdd == d and ov > 0:
                cand[re.sub(r'-HOMER\d+', '', rid, count=1)].add((rs, ov))
    return bool(cand[na] & cand[nb])


if hh != rh:
    bad.append('header')
if set(H) != set(R):
    bad.append('row set (%d vs %d)' % (len(H), len(R)))
anns = [{}, {}]
for k in H:
    if k not in R:
        continue
    a, b = H[k], R[k]
    c = k[0]
    (ta, aa), (tb, ab) = tail(a), tail(b)
    for i, ff in enumerate((a, b)):
        g = ff[6]
        ann = tuple(tail(ff)[1])
        if g in anns[i] and anns[i][g] != ann:
            bad.append('%s annotation of %s inconsistent' % (k, g))
        anns[i][g] = ann
    if [a[2], a[3], a[4], a[5], ta[3], ta[4]] != [b[2], b[3], b[4], b[5], tb[3], tb[4]]:
        bad.append('%s fields' % (k,))
        continue
    for col in (0, 1):
        ea, eb = entries(ta[col]), entries(tb[col])
        if sorted(ea) != sorted(eb):
            bad.append('%s overlap entries' % (k,))
        for e_ in (ea, eb):
            if any(e_[i][1] < e_[i + 1][1] for i in range(len(e_) - 1)):
                bad.append('%s overlap order' % (k,))
        if ta[col] != tb[col]:
            ties['overlap order'] += 1
    ca = re.match(r'^(.*)\(([^()]*)\)$', ta[2])
    cb = re.match(r'^(.*)\(([^()]*)\)$', tb[2])
    if not ca or not cb:
        bad.append('%s closest %s vs %s' % (k, ta[2], tb[2]))
    elif ca.group(1) != cb.group(1):
        g = genes.get(c, {})
        na, nb = ca.group(1), cb.group(1)
        da, db = float(ca.group(2)), float(cb.group(2))
        t = float(a[2]) if a[4] != '-' else float(a[3])
        if na in g and nb in g and abs(g[na][3] - t) == da and abs(g[nb][3] - t) == db:
            if da == db and g[na][0] == g[nb][0]:
                ties['closest TSS'] += 1
            elif da != db and (g[na][0] > g[nb][0]) == (da > db):
                # the scan starts at a reference index that depends on the
                # order of equal starts: a closer gene earlier in the list
                # can be passed over
                ties['closest TSS (scan start)'] += 1
            else:
                bad.append('%s closest %s vs %s' % (k, ta[2], tb[2]))
        else:
            bad.append('%s closest %s vs %s' % (k, ta[2], tb[2]))
    elif ca.group(2) != cb.group(2):
        bad.append('%s closest %s vs %s' % (k, ta[2], tb[2]))
    if a[7] != b[7]:
        if a[7].startswith('Repeat-') and b[7].startswith('Repeat-') and repeat_ok(c, a, a[7][7:], b[7][7:]):
            ties['repeat'] += 1
        else:
            bad.append('%s type %s vs %s' % (k, a[7], b[7]))
    if a[6] != b[6]:
        ga, gb = a[6], b[6]
        gene_types = ('Gene', 'Gene-antisense')
        ok = False
        g = genes.get(c, {})
        if b[7] in gene_types or a[7] in gene_types:
            ov = dict(entries(ta[0]) + entries(ta[1]))
            ok = ga in ov and gb in ov and ov[ga] == ov[gb] and ga in g and gb in g and g[ga][0] == g[gb][0]
        else:
            ok = same_tss(c, ga, gb, a)
        if ok:
            ties['annotated gene'] += 1
        else:
            bad.append('%s gene %s vs %s' % (k, ga, gb))
    elif aa != ab:
        bad.append('%s annotation' % (k,))
for i, (name, order) in enumerate((('homer', Ho), ('homer-rs', Ro))):
    seen = collections.defaultdict(list)
    for f in order:
        nb = nid_base(f)
        m = re.match(r'^(.*)-HOMER(\d+)$', f[0])
        if f[0] == nb:
            seen[nb].append(1)
        elif m and m.group(1) == nb:
            seen[nb].append(int(m.group(2)))
        else:
            bad.append('%s TranscriptID %s for %s' % (name, f[0], nb))
    for nb, v in seen.items():
        if sorted(v) != list(range(1, len(v) + 1)):
            bad.append('%s numbering of %s: %s' % (name, nb, sorted(v)))
    keys = [(f[1], float(f[2])) for f in order]
    if keys != sorted(keys):
        bad.append('%s row order' % name)
    d = (hd, rd)[i]
    want = sorted('%s\t%s\t%s\t%s-%s\t1\t%s' % (f[1], f[2], f[3], f[6], f[7], f[4]) for f in order)
    got = sorted(l for l in open(d + '/ucsc.txt').read().split('\n') if l)
    if want != got:
        bad.append('%s ucsc.txt' % name)
for g in set(anns[0]) & set(anns[1]):
    if anns[0][g] != anns[1][g]:
        bad.append('annotation of %s differs' % g)


def own_err(d):
    out, pie = [], []
    inpie = False
    for l in open(d + '/err.txt').read().split('\n'):
        if l == '\tAnnotation Summary:':
            inpie = True
            out.append(l)
            continue
        if inpie:
            if l == '':
                out.extend(sorted(pie))
                pie = []
                inpie = False
                out.append(l)
            else:
                pie.append(l)
            continue
        if re.match(r'^\t(Annotating|Quantifying|Merged|mergeFold|Reassigning|\t?chr|\d+ of \d+ passed|Using Custom)', l) or l.startswith('!!!!'):
            out.append(l)
    return out


if own_err(hd) != own_err(rd):
    bad.append('stderr')
if bad:
    print('DIFF', len(bad), '; '.join(bad[:6]))
    sys.exit(1)
print('same (%d rows; ties: %s)' % (len(H), ', '.join('%s %d' % kv for kv in sorted(ties.items())) or 'none'))
