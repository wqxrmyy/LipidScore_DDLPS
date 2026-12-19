# Determine the true semantics of annotation file col5 (crosstab purity)
import gzip, os, collections

G = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work", "gse221493")
OUT = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work", "s39_s4_col5_ident.txt")
f = os.path.join(G, 'GSE221493_sc_LPS_atlas_normalized_counts_barcodes.tsv.gz')

rows = []
with gzip.open(f, 'rt', encoding='utf-8', errors='replace') as fh:
    for line in fh:
        rows.append(line.rstrip('\n').split('\t'))

w = open(OUT, 'w', encoding='utf-8')
def p(s=''):
    print(s); w.write(s + '\n')

p('== col5 semantic determination (n=%d cells) ==' % len(rows))
p('')
col5 = [r[4] for r in rows]
for ci, name in [(5, 'col6/L1'), (6, 'col7/L2'), (7, 'col8/L3')]:
    lab = [r[ci] for r in rows]
    # Each col5 value -> label distribution
    m = collections.defaultdict(collections.Counter)
    for v, l in zip(col5, lab):
        m[v][l] += 1
    # Purity: Proportion of main tags in each col5 group (weighted)
    tot = 0; hit = 0; impure = 0; multi = 0
    for v, c in m.items():
        s = sum(c.values()); top = c.most_common(1)[0][1]
        tot += s; hit += top
        if top < s: impure += 1
        if len(c) > 1: multi += 1
    # Reverse: each label -> number of col5 values
    rev = collections.defaultdict(set)
    for v, l in zip(col5, lab):
        rev[l].add(v)
    nmulti = sum(1 for l, s in rev.items() if len(s) > 1)
    p('col5 x %-9s : weighted purity %.6f | col5 groups mixed with another class %d/%d | labels mapping to several col5 values %d/%d'
      % (name, hit / tot, multi, len(m), nmulti, len(rev)))

p('')
p('--- col5 all values (descending order by cell number) ---')
cnt = collections.Counter(col5)
p('uniq = %d' % len(cnt))
for k, v in cnt.most_common():
    p('  %-10s %7d' % (k, v))

p('')
p('--- Sampling verification: representative L3 label of each value of col5 ---')
lab3 = [r[7] for r in rows]
m = collections.defaultdict(collections.Counter)
for v, l in zip(col5, lab3):
    m[v][l] += 1
for k, _ in cnt.most_common(20):
    c = m[k].most_common(3)
    p('  col5=%-10s -> %s' % (k, '; '.join('%s(%d)' % (a, b) for a, b in c)))

p('')
p('--- L1/L2/L3 class counts before QC ---')
for ci, name in [(5, 'L1'), (6, 'L2'), (7, 'L3')]:
    p('  %s uniq = %d' % (name, len(set(r[ci] for r in rows))))

w.close()
print('\nwrote ->', OUT)
