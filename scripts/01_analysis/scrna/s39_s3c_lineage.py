# -*- coding: utf-8 -*-
"""Cell lineage composition sorting: L1/L2/L3 full spectrum + tissue distribution + 7 pairs of paired WD vs DD composition comparison.
Purpose: Provide a factual basis for Step 5 (Cell Type Definition) and Step 7 (Kitagawa Decomposition Layer Selection)."""
import os, gzip, json
from collections import defaultdict, Counter

W = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
G = os.path.join(W, 'gse221493')
ANN = os.path.join(G, 'GSE221493_sc_LPS_atlas_normalized_counts_barcodes.tsv.gz')
OUT = os.path.join(W, 's39_s3c_lineage.txt')

rows = []
with gzip.open(ANN, 'rt', encoding='utf-8', errors='replace') as f:
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) < 10:
            continue
        rows.append((p[0], p[1], p[2], p[4], p[5], p[6], p[7]))   # bc, pat, tissue, grade, L1, L2, L3

log = []
def A(s):
    log.append(s); print(s, flush=True)

n = len(rows)
A('Total number of cells %d' % n)

ORDER = ['nl', 'lipoma', 'WDLPS', 'DDLPS-WD', 'DDLPS-sWD', 'DDLPS-DD', 'DDLPS-DDK']
tissues = [t for t in ORDER if any(r[2] == t for r in rows)]
tissues += [t for t in sorted({r[2] for r in rows}) if t not in tissues]

# ---------- 1. L1 full spectrum × tissue ----------
A('')
A('=' * 100)
A('1. L1 lineage class x tissue (cell counts / within-tissue row percentage %)')
A('=' * 100)
l1s = sorted({r[4] for r in rows}, key=lambda x: -sum(1 for r in rows if r[4] == x))
hdr = '%-24s %8s' % ('L1 lineage', 'total')
for t in tissues:
    hdr += ' %12s' % t
A(hdr)
for l1 in l1s:
    tot = sum(1 for r in rows if r[4] == l1)
    line = '%-24s %8d' % (l1, tot)
    for t in tissues:
        c = sum(1 for r in rows if r[4] == l1 and r[2] == t)
        nt = sum(1 for r in rows if r[2] == t)
        line += ' %7d(%4.1f)' % (c, 100.0 * c / nt if nt else 0)
    A(line)
line = '%-24s %8d' % ('-- total --', n)
for t in tissues:
    line += ' %12d' % sum(1 for r in rows if r[2] == t)
A(line)

# ---------- 2. L2 Category ----------
A('')
A('=' * 100)
A('2. L2 intermediate class (%d class)' % len({r[5] for r in rows}))
A('=' * 100)
l2c = Counter(r[5] for r in rows)
for k, v in l2c.most_common():
    l1 = next(r[4] for r in rows if r[5] == k)
    A('  %-34s %7d   [%s]' % (k, v, l1))

# ---------- 3. L3 Category ----------
A('')
A('=' * 100)
A('3. L3 fine class (%d class)' % len({r[6] for r in rows}))
A('=' * 100)
l3c = Counter(r[6] for r in rows)
for k, v in l3c.most_common():
    l2 = next(r[5] for r in rows if r[6] == k)
    l1 = next(r[4] for r in rows if r[6] == k)
    A('  %-34s %7d   [%s > %s]' % (k, v, l1, l2))

# ---------- 4. 7 pairs: L1 makes up WD vs DD ----------
PAIRS = ['P1', 'P4', 'P7', 'P10', 'P14', 'P15', 'P16']
A('')
A('=' * 100)
A('4. ★ Strict matching 7 cases: L1 composition WD vs DD (within tissue %)')
A('=' * 100)
A('%-24s' % 'L1 lineage' + ''.join(' %14s' % p for p in PAIRS))
comp = {}
for l1 in l1s:
    line = '%-24s' % l1
    for p in PAIRS:
        nd = sum(1 for r in rows if r[1] == p and r[2] == 'DDLPS-DD')
        nw = sum(1 for r in rows if r[1] == p and r[2] == 'DDLPS-WD')
        cd = sum(1 for r in rows if r[1] == p and r[2] == 'DDLPS-DD' and r[4] == l1)
        cw = sum(1 for r in rows if r[1] == p and r[2] == 'DDLPS-WD' and r[4] == l1)
        fd = 100.0 * cd / nd if nd else float('nan')
        fw = 100.0 * cw / nw if nw else float('nan')
        comp[(p, l1)] = (fw, fd)
        line += ' %6.1f>%5.1f' % (fw, fd)
    A(line)

A('')
A('  (format WD>DD; quick view of which lineages expand/contract on dedifferentiation)')
A('')
A('Summary by lineage direction (WD→DD):')
for l1 in l1s:
    ds = [comp[(p, l1)][1] - comp[(p, l1)][0] for p in PAIRS]
    up = sum(1 for d in ds if d > 0)
    A('    %-24s patients with DD > WD: %d/7   median Δ %+6.2f pp' % (l1, up, sorted(ds)[3]))

# ---------- 5. The destination of fat spectrum related classes ----------
A('')
A('=' * 100)
A('5. Fat lineage / tumor-class related L2, L3 distributions')
A('=' * 100)
KEY_L2 = [k for k in l2c if any(s in k for s in ('Adipo', 'Tumor', 'Stem', 'Invasion', 'ECM', 'Hypox', 'Angio', 'Cycling'))]
for k in sorted(KEY_L2, key=lambda x: -l2c[x]):
    A('')
    A('  [L2] %s  (n=%d)' % (k, l2c[k]))
    A('       %s' % ''.join(' %14s' % t for t in tissues))
    line = '       %14s' % 'n'
    for t in tissues:
        c = sum(1 for r in rows if r[5] == k and r[2] == t)
        nt = sum(1 for r in rows if r[2] == t)
        line += ' %7d(%4.1f)' % (c, 100.0 * c / nt if nt else 0)
    A(line)

txt = '\n'.join(log)
open(OUT, 'w', encoding='utf-8').write(txt)
print('\nwritten ->', OUT)
