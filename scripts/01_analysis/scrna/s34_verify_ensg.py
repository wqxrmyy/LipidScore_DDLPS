# -*- coding: utf-8 -*-
"""
S34 · Ensembl REST verification of all ENSG IDs required for Fig6 (follow the same method of project s18_ensembl_ids.json)

Hard rule: never hard-code gene IDs from impression (S14 of this project was withdrawn in full because of a FASN probe mismatch).
Method: POST https://rest.ensembl.org/lookup/id -> Verify display_name == expected symbol.
Output: _work/s34_ensg_verify.json / .txt (for s34_nocontra.py to read to avoid secondary hard coding)
"""
import json, os, urllib.request

W = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
EXPECT = {
    # Locked (D18 six genes + existing)
    'SREBF1': 'ENSG00000072310', 'SCD': 'ENSG00000099194', 'HMGCR': 'ENSG00000113161',
    'ACLY': 'ENSG00000131473', 'PPARG': 'ENSG00000132170', 'FASN': 'ENSG00000169710',
    # Axial genes (existing)
    'RICTOR': 'ENSG00000133030', 'MTOR': 'ENSG00000198793', 'RPTOR': 'ENSG00000141564',
    'CD36': 'ENSG00000135218', 'FABP4': 'ENSG00000170323', 'AKT1': 'ENSG00000142208',
    # ★ Newly added in this round (subject to verification)
    'MAPKAP1': 'ENSG00000119487', 'MLST8': 'ENSG00000148481', 'PRR5': 'ENSG00000186652',
    'PRR5L': 'ENSG00000135362', 'DEPTOR': 'ENSG00000155729',
    'SGK1': 'ENSG00000118515', 'NDRG1': 'ENSG00000104419', 'PRKCA': 'ENSG00000154229',
    # For control/stratification
    'MRC1': 'ENSG00000173593', 'IL10': 'ENSG00000136634', 'CD163': 'ENSG00000177575',
    'MKI67': 'ENSG00000148773', 'PCNA': 'ENSG00000132646', 'TOP2A': 'ENSG00000131747',
    'MCM2': 'ENSG00000117748', 'CCNB1': 'ENSG00000134057', 'ADIPOQ': 'ENSG00000181092',
    'LPAR1': 'ENSG00000198160', 'TGFB1': 'ENSG00000105329',
}

ids = sorted(set(EXPECT.values()))
url = 'https://rest.ensembl.org/lookup/id'
body = json.dumps({'ids': ids}).encode()
req = urllib.request.Request(url, data=body,
                            headers={'Content-Type': 'application/json',
                                     'Accept': 'application/json',
                                     'User-Agent': 'wb-fig6-idcheck/1.0'})
out = {}
try:
    with urllib.request.urlopen(req, timeout=60) as r:
        out = json.load(r)
    err = None
except Exception as e:
    err = '%s: %s' % (type(e).__name__, e)

lines = []
def L(s=''):
    print(s); lines.append(str(s))

L('S34 · Ensembl REST ID verification')
L('=' * 78)
L('Endpoint: %s | Requesting %d IDs' % (url, len(ids)))
if err:
    L('★ Request failed: %s' % err)
else:
    L('Return %d items' % len(out))
L('')
L('%-10s %-20s %-16s %-10s %s' % ('symbol', 'This script is intended to use ENSG', 'Ensembl display', 'consistent', 'biotype'))
L('-' * 84)
ok = bad = miss = 0
res = {}
for sym, e in sorted(EXPECT.items()):
    rec = out.get(e) if isinstance(out, dict) else None
    if not rec:
        L('%-10s %-20s %-16s %-10s %s' % (sym, e, '(not returned)', '★Missing', '-'))
        miss += 1
        res[sym] = {'ensg': e, 'display': None, 'agree': False}
        continue
    disp = rec.get('display_name')
    bio = rec.get('biotype')
    ag = (disp == sym)
    L('%-10s %-20s %-16s %-10s %s' % (sym, e, disp or '-', '✓' if ag else '✗ Conflict', bio or '-'))
    if ag:
        ok += 1
    else:
        bad += 1
    res[sym] = {'ensg': e, 'display': disp, 'biotype': bio, 'agree': bool(ag), 'raw': rec}

L('')
L('Conforming %d | Conflicting %d | Not returning %d' % (ok, bad, miss))
L('')
if bad:
    L('★ Conflict items (need to change the convention lock before using):')
    for s, v in res.items():
        if not v['agree'] and v['display']:
            L('%s: Intended %s is actually %s' % (s, v['ensg'], v['display']))
if miss and not err:
    L('★ Unreturned items: %s (Ensembl will return empty for retired IDs)' %
      ', '.join(s for s, v in res.items() if v['display'] is None))

json.dump({'endpoint': url, 'error': err, 'result': res},
          open(os.path.join(W, 's34_ensg_verify.json'), 'w', encoding='utf-8'),
          ensure_ascii=False, indent=1)
open(os.path.join(W, 's34_ensg_verify.txt'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
print('\n[written] s34_ensg_verify.json / .txt')
