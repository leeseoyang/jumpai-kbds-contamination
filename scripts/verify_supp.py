# -*- coding: utf-8 -*-
"""K-BDS 등록분과 논문 보충자료 Supplementary Data 2의 구조 단위 대조."""
import json, numpy as np, pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')

SUP='/mnt/user-data/uploads/Downloads/13321_2025_1047_MOESM2_ESM.xlsx'
sup=pd.read_excel(SUP, sheet_name='Sheet1', header=1)
kbds=pd.read_csv('bundle_j/data/jumpai_derived_table.csv')      # code,split,inchikey,human,mouse
cmp_=pd.read_csv('bundle_j/data/jumpai_compounds.csv')          # code,split,smiles,ik
print('보충자료 %d행 / K-BDS %d행'%(len(sup),len(kbds)))

def ik(s):
    m=Chem.MolFromSmiles(s)
    return Chem.MolToInchiKey(m) if m else None
sup['ik_sup']=[ik(s) for s in sup.SMILES]
print('보충자료 SMILES 파싱 실패:', sup.ik_sup.isna().sum())

m=kbds.merge(sup, left_on='code', right_on='id', how='outer', indicator=True)
print('\n[1] 화합물 코드 집합')
print('  양쪽 모두:', (m._merge=='both').sum(),
      '| K-BDS만:', (m._merge=='left_only').sum(),
      '| 보충자료만:', (m._merge=='right_only').sum())

b=m[m._merge=='both'].copy()
print('\n[2] 구조(InChIKey) 일치')
eq=(b.inchikey==b.ik_sup)
print('  완전 일치: %d / %d (%.2f%%)'%(eq.sum(), len(b), 100*eq.mean()))
sk=lambda s: s.str.split('-').str[0]
eqs=(sk(b.inchikey)==sk(b.ik_sup))
print('  스켈레톤 일치: %d / %d (%.2f%%)'%(eqs.sum(), len(b), 100*eqs.mean()))
mis=b[~eq]
if len(mis):
    print('  불일치 예시:'); print(mis[['code','inchikey','ik_sup']].head(5).to_string(index=False))

print('\n[3] 측정값 일치 (허용 오차 1e-4)')
# 보충자료는 일부 값을 검열 표기(>99.99, <1 등)로 싣는다. 부호를 떼고 수치 비교한다.
cens_total=0
for kcol,scol in (('human','HLM'),('mouse','MLM')):
    raw=b[scol].astype(str)
    cens=raw.str.contains(r'[<>]', regex=True)
    cens_total+=int(cens.sum())
    b[scol+'_num']=pd.to_numeric(raw.str.replace(r'^[<>]','',regex=True), errors='coerce')
    v=b.dropna(subset=[kcol,scol+'_num'])
    d=(v[kcol].astype(float)-v[scol+'_num']).abs()
    print('  %s↔%s  n=%d  일치 %d (%.2f%%)  최대차 %.6g  상관 %.8f  (검열 표기 %d건)'%(
        kcol,scol,len(v),int((d<1e-4).sum()),100*(d<1e-4).mean(),d.max(),
        np.corrcoef(v[kcol].astype(float),v[scol+'_num'])[0,1], int(cens.sum())))

print('\n[5] 검열된 관측값이 등록분에서 어떻게 저장되는가')
for scol in ('HLM','MLM'):
    raw=b[scol].astype(str); c=raw[raw.str.contains(r'[<>]',regex=True)]
    print('  %s 검열 %d건:'%(scol,len(c)), dict(c.value_counts()))
ncomp=int((b['HLM'].astype(str).str.contains(r'[<>]',regex=True)|
           b['MLM'].astype(str).str.contains(r'[<>]',regex=True)).sum())
print('  검열 측정 총 %d건 / %d (%.1f%%), 화합물 %d개'%(cens_total,2*len(b),100*cens_total/(2*len(b)),ncomp))

print('\n[4] 분할 일치')
sp_sup=b.id.str.split('_').str[0]
print('  split 일치: %d / %d (%.2f%%)'%((b.split==sp_sup).sum(), len(b), 100*(b.split==sp_sup).mean()))
print('  보충자료 TRAIN %d / TEST %d'%((sp_sup=='TRAIN').sum(),(sp_sup=='TEST').sum()))

out=dict(n_supp=int(len(sup)), n_kbds=int(len(kbds)),
         codes_both=int((m._merge=='both').sum()),
         codes_kbds_only=int((m._merge=='left_only').sum()),
         codes_supp_only=int((m._merge=='right_only').sum()),
         inchikey_exact=int(eq.sum()), inchikey_exact_pct=float(100*eq.mean()),
         skeleton_pct=float(100*eqs.mean()),
         censored_measurements=int(cens_total),
         censored_compounds=int(ncomp),
         split_agreement_pct=float(100*(b['split']==sp_sup).mean()))
json.dump(out, open('contam/supp_match.json','w'), indent=2)
print('\nsaved contam/supp_match.json')
