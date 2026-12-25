import sys, re
# norm.py <mode> <file>: canonical form of a file for tie-equivalent comparison
#   sort     lines sorted (Perl hash order of rows)
#   domains  findHiCDomains: Boundary/Domain serial numbers masked (they follow the
#            Perl hash order of chromosomes), lines sorted
#   norm     annotateInteractions: rand() temp-file names masked, comma lists inside
#            a field sorted (members listed in hash order), lines sorted
mode, path = sys.argv[1], sys.argv[2]
data = open(path, 'rb').read().decode('latin-1')
lines = data.split('\n')
if mode == 'derr':
    def r(m):
        try: return '%.10g' % float(m.group(0))
        except ValueError: return m.group(0)
    out = [re.sub(r'-?[0-9.]+e[-+][0-9]+|-?[0-9]+\.[0-9]+', r, l) if re.search(r'Avg:|STD:|boundary set to', l) else l for l in lines]
    sys.stdout.write('\n'.join(out)); sys.exit(0)
if mode == 'aerr':
    out, skip = [], False
    for l in lines:
        if skip and l.startswith('Code (_='):
            skip = False
        if not skip:
            out.append(l)
        if 'for motif direction' in l:
            skip = True
    out.sort()
    sys.stdout.write('\n'.join(out)); sys.exit(0)
mask = set()
if mode == 'norm' and lines:
    mask = {k for k, h in enumerate(lines[0].split('\t')) if h.startswith(('Nearest PromoterID', 'Gene Name', 'Gene Alias', 'Gene Description'))}
out = []
for l in lines:
    if mask:
        l = '\t'.join('X' if k in mask else x for k, x in enumerate(l.split('\t')))
    if mode == 'domains':
        l = re.sub(r'Boundary\d+', 'Boundary', l)
        l = re.sub(r'Domain-\d+-', 'Domain-', l)
    if mode == 'norm':
        l = re.sub(r'\d\.\d+(e-\d+)?\.(\d+\.)?[A-Za-z0-9]+\.tmp', 'RAND.tmp', l)
        l = '\t'.join(','.join(sorted(f.split(','))) if ',' in f else f for f in l.split('\t'))
    out.append(l)
out.sort()
sys.stdout.write('\n'.join(out))
