import sys
# bg2wig.py var|fixed <bedGraph>  -> wiggle on stdout
# var: variableStep blocks (a new header when chrom or span changes), 1-based starts
# fixed: fixedStep blocks of contiguous equal-length intervals
mode, f = sys.argv[1], sys.argv[2]
out = sys.stdout
out.write('track type=wiggle_0 name="%s"\n' % f)
cur = None
last_end = None
for l in open(f):
    if l.startswith('track'):
        continue
    c, s, e, v = l.split()[:4]
    s, e = int(s), int(e)
    span = e - s
    if mode == 'var':
        if cur != (c, span):
            out.write('variableStep chrom=%s span=%d\n' % (c, span))
            cur = (c, span)
        out.write('%d\t%s\n' % (s + 1, v))
    else:
        if cur != (c, span) or last_end != s:
            out.write('fixedStep chrom=%s start=%d step=%d span=%d\n' % (c, s + 1, span, span))
            cur = (c, span)
        last_end = e
        out.write('%s\n' % v)
