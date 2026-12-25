# Test inputs for gacmp.sh: chr19/21/22 of refGene.gtf as GTF, GFF (9th column = transcript ID)
# and NCBI-style GFF3 (gene / mRNA / exon lines, exons shared by transcripts get Parent=a,b)
import re, collections
keep = {'chr19', 'chr21', 'chr22'}
gtf = open('refGene.c3.gtf', 'w'); gff = open('refGene.c3.gff', 'w')
genes = collections.OrderedDict(); tx = collections.OrderedDict(); ex = collections.OrderedDict()
for l in open('refGene.gtf'):
    c = l.rstrip('\n').split('\t')
    if len(c) < 9 or c[0] not in keep: continue
    gtf.write(l)
    g = re.search(r'gene_id "([^"]*)"', c[8]).group(1); t = re.search(r'transcript_id "([^"]*)"', c[8]).group(1)
    if c[2] == 'exon':
        gff.write('\t'.join(c[:8] + [t]) + '\n')
        ex.setdefault((g, c[0], int(c[3]), int(c[4]), c[6]), []).append(t)
    if c[2] == 'transcript':
        tx[(t, c[0], c[3], c[4])] = (g, c[6])
        gs = genes.setdefault((g, c[0], c[6]), [int(c[3]), int(c[4])])
        gs[0] = min(gs[0], int(c[3])); gs[1] = max(gs[1], int(c[4]))
o = open('refGene.c3.gff3', 'w'); o.write('##gff-version 3\n')
for (g, ch, d), (s, e) in genes.items():
    bt = 'protein_coding'
    o.write('%s\tRefSeq\tgene\t%d\t%d\t.\t%s\t.\tID=gene-%s;Name=%s;gene_biotype=%s\n' % (ch, s, e, d, g, g, bt))
for (t, ch, s, e), (g, d) in tx.items():
    o.write('%s\tRefSeq\tmRNA\t%s\t%s\t.\t%s\t.\tID=rna-%s;Parent=gene-%s;gene_id=%s;gene_name=%s;transcript_id=%s;transcript_biotype=%s\n'
            % (ch, s, e, d, t, g, g, g, t, 'mRNA' if t.startswith('NM') else 'lnc_RNA'))
n = 0
for (g, ch, s, e, d), ts in ex.items():
    n += 1
    par = ','.join('rna-' + t for t in ts)
    # a few exons without Parent fall back to their ID; a few use '.' strand
    att = 'ID=exon-%d;Parent=%s;gene=%s;gene_biotype=%s' % (n, par, g, 'protein_coding' if ts[0].startswith('NM') else 'lncRNA')
    if n % 997 == 0: att = 'ID=lone-%d;gene=%s' % (n, g)
    o.write('%s\tRefSeq\texon\t%d\t%d\t.\t%s\t.\t%s\n' % (ch, s, e, '.' if n % 1499 == 0 else d, att))
