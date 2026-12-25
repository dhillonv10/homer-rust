# xcmp.py <mode> <homer> <homer-rs> [gacmp args...]
# Tie-equivalent comparison of annotatePeaks outputs (suite xcmp.sh):
#  table  annotation table: header and every row (keyed by peak ID) equal - via gacmp.py
#         when the table has gene columns - and the Peak Score column in the same order
#         (HOMER orders rows of equal score in Perl hash order)
#  exact  byte for byte
#  mlogic -mlogic file: the motif/code tables and the peak list compared as sets of lines
#         per section, CRM codes in the same order of counts (ties are in hash order)
#  godir  -genomeOntology directory: every file has the same lines and the same sequence of
#         score values, compared as numbers as Perl sorts them (rows of equal score are in Perl hash order); the random name of
#         HOMER's temporary position file is masked; <LI> lines (hash order) as a set
import sys, os, re, subprocess
mode, h, r = sys.argv[1], sys.argv[2], sys.argv[3]
def out(ok, msg=''):
    print(('ok ' if ok else 'DIFF ') + msg); sys.exit(0)
if mode == 'exact':
    a, b = open(h, 'rb').read(), open(r, 'rb').read()
    out(a == b, '' if a == b else '%s: %d vs %d bytes' % (os.path.basename(h), len(a), len(b)))
if mode == 'table':
    H = open(h).read().split('\n'); R = open(r).read().split('\n')
    if H == R: out(True, '(identical, %d rows)' % (len(H) - 2))
    if len(H[0].split('\t')) > 18 and 'Gene Type' in H[0]:
        g = subprocess.run(['python3', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gacmp.py'), h, r] + sys.argv[4:], capture_output=True, text=True).stdout.strip()
        if not g.startswith('ok'): out(False, g)
    else:
        if H[0] != R[0]: out(False, 'header differs')
        if sorted(H[1:]) != sorted(R[1:]):
            d = sorted(set(H[1:]) ^ set(R[1:]))
            out(False, 'rows differ (%d), e.g. %s' % (len(d), d[:2]))
    sc = lambda L: [l.split('\t')[5] for l in L[1:] if l]
    out(sc(H) == sc(R), '(rows tie-equivalent, %d rows)' % (len(H) - 2) if sc(H) == sc(R) else 'row order (scores) differs')
def sections(f):
    return [s.split('\n') for s in open(f).read().split('\n\n\n')]
if mode == 'mlogic':
    A, B = sections(h), sections(r)
    if len(A) != len(B): out(False, 'sections')
    for x, y in zip(A, B):
        if sorted(x) != sorted(y): out(False, 'lines differ')
    cnt = lambda s: [l.split('\t')[1] for l in s[1:] if l]
    out(cnt(A[1]) == cnt(B[1]), '' if cnt(A[1]) == cnt(B[1]) else 'CRM order')
if mode == 'godir':
    fa, fb = sorted(os.listdir(h)), sorted(os.listdir(r))
    if fa != fb: out(False, 'files %s vs %s' % (fa, fb))
    mask = lambda s: re.sub(r'[0-9.e-]+\.pos\b', 'X.pos', s)
    for f in fa:
        ta = mask(open(os.path.join(h, f)).read()); tb = mask(open(os.path.join(r, f)).read())
        if f.endswith('.html'):
            A = re.split(r'(?=<TR>)|\n', ta); B = re.split(r'(?=<TR>)|\n', tb)
            key = lambda t: [float(x) for x in re.findall(r'<TR><TD>[^<]*</TD><TD>([^<]*)</TD>', t)]
        else:
            A = ta.split('\n'); B = tb.split('\n')
            key = lambda t: [float(l.split('\t')[9]) for l in t.split('\n')[1:] if l]
        if sorted(A) != sorted(B):
            d = sorted(set(A) ^ set(B)); out(False, '%s: lines differ (%d) e.g. %s' % (f, len(d), [x[:150] for x in d[:2]]))
        if key(ta) != key(tb): out(False, '%s: order differs' % f)
    out(True, '(%d files)' % len(fa))
out(False, 'unknown mode ' + mode)
