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
for tool, f in (('homer', 'stats.homer.csv'), ('homer-rs', 'stats.rs.csv')):
    for r in csv.reader(open(f'{D}/t5/{f}')):
        assert r[3] == '0', r
        out.writerow(['annotatePeaks', r[0], opts[('annotatePeaks', r[0])], tool, r[1], r[2]])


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
for line in open(f'{D}/t8/cases.txt').read().splitlines() + open(f'{D}/t8/cases2.txt').read().splitlines():
    n, o = line.split(None, 1)
    opts[('makeTagDirectory', 'norm-' + n)] = tidy(o)

rows = last(f'{D}/t6/bench2.csv')
rows.update(last(f'{D}/t6/bench3.csv'))       # GRO-seq after the scan was sped up
for f in ('t4/df/stats.csv', 't4/mg/stats.csv', 't7/ar/stats.csv'):
    rows.update(last(f'{D}/{f}'))
for (cmd, case, tool), r in last(f'{D}/t8/stats.csv').items():
    rows[(cmd, 'norm-' + case, tool)] = [cmd, 'norm-' + case] + r[2:]
both = {(c, k) for (c, k, t) in rows if (c, k, 'homer') in rows and (c, k, 'homer-rs') in rows}
for (cmd, case, tool), r in rows.items():
    if (cmd, case) in both and (cmd, case) in opts:
        out.writerow([cmd, case, opts[(cmd, case)], tool, r[3], r[4]])
    else:
        print('skipped', cmd, case, tool, file=sys.stderr)
