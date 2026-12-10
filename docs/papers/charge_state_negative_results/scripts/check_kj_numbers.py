#!/usr/bin/env python3
# Claude Generated (Dec 10, 2026): checks that every converted energy (kcal/mol source -> kJ/mol, factor 4.184, paper rounding)
# appears in main.tex. Run from the paper directory: python3 scripts/check_kj_numbers.py
# check: source kcal value -> paper rounding -> present in main.tex
import json,re,sys
tex=open('main.tex').read()
D='../../../test_cases/revgfnff_q2b_evb/'
f14=json.load(open(D+'f14_species_table.json'))['species']
f15=json.load(open(D+'f15_ez_function.json'))['models']
f111=json.load(open(D+'f111_sqe_anions.json'))['metrics']
f112={r[0]:r for r in json.load(open(D+'f112_c1_result.json'))['single']}
f110=json.load(open(D+'f110_esp_followup.json'))['aprime_summary']
def paper(x):
    x*=4.184
    return f"{float(f'{x:.3g}'):g}" if abs(x)>=10 else f"{x:.2f}"
an=[s for s in f14 if s['role']=='anion']; ca=[s for s in f14 if s['role']=='cation']
def span(rows,el):
    e=[s['err_b2'] for s in rows if s['element']==el]; return max(e)-min(e)
by={s['label']:s for s in f14}
def d(a,b,k): return by[b][k]-by[a][k]
C=[ # (label, kcal source, source tag)
('C anion span',span(an,'C'),'f14'),('N anion span',span(an,'N'),'f14'),('O anion span',span(an,'O'),'f14'),
('P anion span',span(an,'P'),'f14'),('S anion span',span(an,'S'),'f14'),
('C cat span',span(ca,'C'),'f14'),('N cat span',span(ca,'N'),'f14'),('O cat span',span(ca,'O'),'f14'),('P cat span',span(ca,'P'),'f14'),('S cat span',span(ca,'S'),'f14'),
('anion mean',sum(s['err_b2'] for s in an)/len(an),'f14'),('cation mean',sum(s['err_b2'] for s in ca)/len(ca),'f14'),
('M0 anion',f15['b2_anion_M0']['loo_mad'],'f15'),('M0 cation',f15['b2_cation_M0']['loo_mad'],'f15'),
('M5 anion',f15['b2_anion_M5']['loo_mad'],'f15'),('M5 cation',f15['b2_cation_M5']['loo_mad'],'f15'),
('M5h anion',f15['b2_anion_M5h']['loo_mad'],'f15'),('M5h cation',f15['b2_cation_M5h']['loo_mad'],'f15'),('M7 cation',f15['b2_cation_M7']['loo_mad'],'f15'),
('N series model',d('NH2-','(CH3)2N-','pa_b2'),'f14'),('N series DLPNO',d('NH2-','(CH3)2N-','pa_dlpno'),'f14'),
('O series model',d('OH-','CH3O-','pa_b2'),'f14'),('O series DLPNO',d('OH-','CH3O-','pa_dlpno'),'f14'),
('P series DLPNO min',d('PH2-','(CH3)2P-','pa_dlpno'),'f14'),('S series model min',d('SH-','CH3S-','pa_b2'),'f14'),
('NH4 model',d('NH4+','(CH3)3NH+','pa_b2'),'f14'),('NH4 DLPNO',d('NH4+','(CH3)3NH+','pa_dlpno'),'f14'),
('PH4 DLPNO',d('PH4+','(CH3)3PH+','pa_dlpno'),'f14'),('SH3 model',d('H3S+','(CH3)2SH+','pa_b2'),'f14'),
('kappa0.8 M0',f111['b2|sqe|0.8']['anion']['M0'],'f111'),('kappa0.05 M0',f111['b2|sqe|0.05']['anion']['M0'],'f111'),
('kappa0.2 cation',f111['b2|sqe|0.2']['cation']['M0'],'f111'),('kappa0.8 N series',f111['b2|sqe|0.8']['series']['NH2-->(CH3)2N-']['model'],'f111'),
('chi_H PA',f112['chi_eeq:1'][1],'f112'),('chi_H sent',f112['chi_eeq:1'][2],'f112'),('chi_O PA',f112['chi_eeq:8'][1],'f112'),('chi_O sent',f112['chi_eeq:8'][2],'f112'),
('cnf_P PA',f112['cnf_eeq:15'][1],'f112'),
('Coulomb min',min(f110[f'anion|{e}']['spans']['Coulomb'] for e in 'CNOPS'),'f110'),('Coulomb max',max(f110[f'anion|{e}']['spans']['Coulomb'] for e in 'CNOPS'),'f110'),
('Bond min',min(f110[f'anion|{e}']['spans']['Bond'] for e in 'CNOPS'),'f110'),('Bond max',max(f110[f'anion|{e}']['spans']['Bond'] for e in 'CNOPS'),'f110'),
# doc-sourced (precision as printed in the source document)
('EA model lo',554,'DEC l.85'),('EA model hi',652,'DEC'),('EA ref lo',75,'DEC'),('EA ref hi',83,'DEC'),
('F-+H2O model',-141.5,'CSR l.14'),('F-+H2O ref',20.8,'CSR'),('Q1 MAD',69.1,'Q1 l.39'),('P part',58.8,'DEC l.44'),('N part',10.8,'DEC'),
('const a lo',830,'Q2A l.153'),('const a hi',1160,'Q2A'),('const c lo',-950,'Q2A'),('const c hi',-1050,'Q2A'),
('others <=',7,'Q2A l.484'),('Cl',54.4,'DEC'),('Br',37.6,'DEC'),('I',80.0,'DEC'),
('F1.2 C',79.4,'Q2A l.107'),('F1.2 N',76.6,'Q2A'),('F1.2 O',43.0,'Q2A'),('F1.2 P',29.8,'Q2A'),('F1.2 S / limit',15.0,'Q2A'),('P CSR',90.9,'Q2A l.111'),
('M6 anion',90.3,'Q2A'),('insample lo',6,'Q2A l.205'),('J/2 lo',95,'Q2A l.215'),('J/2 hi',170,'Q2A'),
('Br T0',-203,'Q2A l.45'),('Br T3',-9,'Q2A'),('I T0',-170,'Q2A'),('I T3 / halide crit',-20,'Q2A/Q1'),('82.4',82.4,'Q2A'),('40.1',40.1,'Q2A'),('0.23 Eh',145,'Q2A l.79'),
('LOEO',30.1,'Q2A l.431'),('LOEO base',29.4,'Q2A'),('water lo',5.77,'Q2A l.514'),('water hi',27.7,'Q2A'),('IL16 lo',71.2,'Q2A'),('IL16 hi',110.8,'Q2A'),
('crit 20',20,'Q2A l.544'),('dPA<0.1',0.1,'Q2A'),('null space',25.0,'Q2A l.547'),('IL16 RMS',103,'Q2A'),('override',15.1,'Q2A F1.12 corr'),
('EEQBC a',142.9,'f113.out'),('EEQBC c',187.4,'f113.out'),('dip M0',27.6,'f114.out'),('dip lo',7,'Q2A F1.14'),('dip hi',37,'Q2A'),
('EVB lo',9.53,'EVB2 l.57'),('EVB hi',11.48,'EVB2 l.58'),('Marcus',4.3,'EVB2 l.396'),('null',24.8,'EVB2'),('crit 40',40,'Q2A l.497'),
('ionic 5.2',5.2,'Q5 l.97'),('ionic 7.0',7.01,'Q5 l.95'),('P cation span (disc)',28.64,'f14'),
]
bad=0
for lab,v,src in C:
    p=paper(v); ok=re.search(r'(?<![0-9.])'+re.escape(p.lstrip('-'))+r'(?![0-9])',tex) is not None
    if not ok: bad+=1
    print(f"{'OK ' if ok else 'MISS'} {lab:22s} {v:10.3f} kcal -> {p:>8s} kJ  [{src}]")
print('n =',len(C),'missing',bad)
