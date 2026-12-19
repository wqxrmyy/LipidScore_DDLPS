# -*- coding: utf-8 -*-
"""Build reference_tiers.csv for the 39 manuscript references.
Uses Crossref-verified metadata (refs_crossref.json) + P1 tier assignment.
"""
import json, os, csv, re

OUT = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
DEST = os.path.join(os.environ.get("LPS_DATA_ROOT", "."), "1", "重构手稿", "v2", "docs")
os.makedirs(DEST, exist_ok=True)

cr = {r['ref']: r for r in json.load(open(os.path.join(OUT, 'refs_crossref.json'), encoding='utf-8'))}

# ref -> (tier, role in the revised narrative, evidence strength, action)
T = {
 1:  ('Tier1','DDLPS clinical pathology and prognostic baseline','high','keep: primary citation for the DDLPS definition and clinical background'),
 2:  ('Tier1','DDLPS immune microenvironment (CD4/M2 infiltration and prognosis)','high','keep: existing evidence on the TME immune phenotype in DDLPS'),
 3:  ('Tier2','DDLPS chemotherapy (cabazitaxel) phase II','moderate','keep but co-cite: covered in one sentence of treatment background'),
 4:  ('Tier2','DDLPS selinexor phase III','moderate','keep but co-cite: covered in one sentence of treatment background'),
 5:  ('Tier1','DDLPS clinical course and prognostic factors','high','keep: basis for the prognostic-factor gap argument'),
 6:  ('Tier1','Sex-dependent prognosis in soft-tissue sarcoma','high','keep, role changed: cite only for previous reports of sex differences, not as support for a male-specific conclusion'),
 7:  ('Tier1','Lipidomic + transcriptomic prognostic markers in WD/DD retroperitoneal LPS','high','keep: the existing lipid-metabolism study closest to this work'),
 8:  ('Tier1','Liposarcoma-muscle metabolic crosstalk sustains tumour growth','high','keep: direct source of the lipid-competition niche concept'),
 9:  ('Tier2','Lipid metabolism regulates ferroptosis','moderate','keep: mechanistic background, can be co-cited with 20/27'),
10:  ('Tier1','mTORC2-PPARγ/CD36-TAM axis promotes LPS progression','high','keep: only direct experimental evidence for the PPARG/CD36 axis; core citation'),
11:  ('Tier1','DDLPS immune landscape and neoantigens','high','keep: supports the immune-exclusion phenotype'),
12:  ('Tier2','Unmet clinical need in DDLPS (Delphi)','moderate','keep: clinical motivation of the Introduction, can be co-cited with 3/4'),
13:  ('Tier2','PPARγ agonist + trabectedin induces adipocytic differentiation (myxoid liposarcoma)','low','WARNING: the cited record is a Correction; replace with the original research article'),
14:  ('Tier2','Effect of age and subtype on operable LPS outcome','moderate','keep: subtype/age stratification background'),
15:  ('Tier3','(formerly used for) sex-tumour metabolism differences','unusable','DELETE: Enzinger 1962 is a histological classification paper, wrongly cited for "sex variation in cancer metabolism"; no DOI. Replace with 38/39 or a dedicated sex-metabolism paper'),
16:  ('Tier1','Liposarcoma immune microenvironment and clinical significance','high','keep: TME immune framework'),
17:  ('Tier1','CD36 uptake of oxidised lipids impairs CD8+ T-cell function','high','keep: core mechanistic citation for the hypothesis on CD36'),
18:  ('Tier2','Glutamine blockade reverses immune evasion','moderate','keep: collateral evidence for metabolic competition, can be co-cited with 28'),
19:  ('Tier1','PPARγ as a nuclear regulator of metabolism/differentiation/growth','high','keep: PPARG biology foundation'),
20:  ('Tier1','CD36-autophagy-lipid metabolism crosstalk and tumour progression','high','keep: CD36 review, supports the dual role of CD36'),
21:  ('Tier1','Role of CD36 in tumour progression and its therapeutic potential','high','keep: CD36 review (complements 20: mechanism vs targeting)'),
22:  ('Tier2','Three-phase cell-cycle phenotype in soft-tissue sarcoma','moderate','keep: background on the cell-cycle activation phenotype, can be co-cited with 23'),
23:  ('Tier2','CENPF as a prognostic and immune-microenvironment marker in LPS','moderate','keep: prior report of cell-cycle/immune crosstalk in LPS'),
24:  ('Tier1','Epigenetic control of metabolic programmes mediates LPS cell plasticity','high','keep: core citation for the dedifferentiation-metabolism coupling hypothesis'),
25:  ('Tier2','Six-gene score predicts LPS survival and immune infiltration','moderate','CAUTION: earlier work of the same paradigm (six-gene score). Can be cited as a published-score comparator but must not be used to support the novelty of this score'),
26:  ('Tier1','Epigenetic disruption of adipogenic enhancers in DDLPS','high','keep: key evidence for the dedifferentiation programme'),
27:  ('Tier2','Tumour metabolic reprogramming review (glucose/lipid/amino acids)','moderate','keep: general metabolic-reprogramming review, can be condensed'),
 28:  ('Tier1','Lipid-metabolism reprogramming shapes the tumour immune microenvironment','high','keep: core lipid-to-immunity citation'),
 29:  ('Tier1','Mediation analysis (bootstrap) methodology','high','keep: methodological basis for the mediation analysis; must match the Methods section'),
 30:  ('Tier1','Immune-checkpoint therapy in DDLPS (MD Anderson experience)','high','keep: clinical relevance of immune checkpoint blockade'),
 31:  ('Tier1','Sequential CDK4/6 + PD-1 phase II (DDLPS)','high','keep: rationale for combination therapy'),
 32:  ('Tier2','Targeted therapy and checkpoint inhibitors in sarcoma','moderate','keep: treatment review, can be co-cited with 30/31'),
 33:  ('Tier1','Antiproliferative effect of CDK4/6 inhibition in CDK4-amplified LPS','high','keep: mechanistic basis of CDK4/6 in LPS (linked to MDM2/CDK4 co-amplification)'),
 34:  ('Tier2','FASN inhibition in preclinical HCC models','moderate','keep: cross-tumour evidence for FASN targeting, can be condensed'),
 35:  ('Tier1','FASN and the tumour adipogenesis phenotype','high','keep: foundation citation for FASN/adipogenesis'),
 36:  ('Tier2','CRISPR knockout of PPARG and preadipocyte differentiation','moderate','keep: methodological collateral for PPARG function'),
 37:  ('Tier1','Neoadjuvant immune checkpoint blockade randomised phase II (DDLPS/UPS)','high','keep: highest-level clinical evidence for ICI in DDLPS'),
 38:  ('Tier1','Sex differences in immune responses','high','keep, role changed: sex x immunity background only; not to support a male-specific prognostic conclusion'),
 39:  ('Tier1','Androgen receptor drives CD8+ T-cell stemness and sex-biased antitumour immunity','high','keep: sex x immunity mechanism (replaces the former primary citation 15)'),
}

rows = []
for n in sorted(T):
    tier, role, ev, action = T[n]
    r = cr.get(n, {})
    rows.append({
        'Ref_No': n,
        'DOI': r.get('doi') or 'NO_DOI',
        'Crossref_status': r.get('cr_status', ''),
        'Crossref_title': (r.get('cr_title') or '')[:160],
        'Crossref_journal': r.get('cr_journal', ''),
        'Crossref_year': r.get('cr_year', ''),
        'Tier': tier,
        'Role_in_new_narrative': role,
        'Evidence_strength': ev,
        'Action': action,
    })

path = os.path.join(DEST, 'reference_tiers.csv')
with open(path, 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

print('wrote', path)
print('total', len(rows))
from collections import Counter
print(Counter(r['Tier'] for r in rows))
print(Counter(r['Crossref_status'] for r in rows))
