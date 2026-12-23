# -*- coding: utf-8 -*-
"""오염 크기 측정: 정직한 기준선 vs 저장소 전체를 받아 학습한 경우."""
import json, numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, Descriptors
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
import lightgbm as lgb
RDLogger.DisableLog('rdApp.*')

cmp_ = pd.read_csv('bundle_j/data/jumpai_compounds.csv')      # code, split, smiles, ik
lab  = pd.read_csv('bundle_j/data/jumpai_derived_table.csv')  # code, split, inchikey, human, mouse
df = cmp_.merge(lab[['code','human','mouse']], on='code', how='left')
print('화합물', len(df), '| TRAIN', (df.split=='TRAIN').sum(), '| TEST', (df.split=='TEST').sum())

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
X, keep = [], []
for i, smi in enumerate(df.smiles):
    m = Chem.MolFromSmiles(smi)
    if m is None: continue
    fp = np.array(gen.GetFingerprint(m), dtype=np.uint8)
    d  = np.array([Descriptors.MolWt(m), Descriptors.MolLogP(m), Descriptors.TPSA(m),
                   Descriptors.NumHDonors(m), Descriptors.NumHAcceptors(m),
                   Descriptors.NumRotatableBonds(m), Descriptors.RingCount(m),
                   Descriptors.FractionCSP3(m)], dtype=np.float32)
    X.append(np.concatenate([fp, d])); keep.append(i)
X = np.vstack(X).astype(np.float32)
df = df.iloc[keep].reset_index(drop=True)
print('특징 행렬', X.shape)

def model(seed):
    return lgb.LGBMRegressor(n_estimators=600, learning_rate=0.05, num_leaves=63,
                             min_child_samples=10, subsample=0.8, subsample_freq=1,
                             colsample_bytree=0.4, reg_lambda=1.0,
                             random_state=seed, n_jobs=2, verbose=-1)

def metrics(y, p, thr):
    e = p - y
    out = dict(RMSE=float(np.sqrt((e**2).mean())), MAE=float(np.abs(e).mean()),
               R2=float(1 - (e**2).sum()/((y-y.mean())**2).sum()),
               Spearman=float(spearmanr(y, p).statistic))
    cls = (y < thr).astype(int)
    if 0 < cls.sum() < len(cls):
        out['AUROC'] = float(roc_auc_score(cls, -p))
    return out

SEEDS = [0, 1, 2, 3, 4]
res = {}
for sp in ('human', 'mouse'):
    ok = df[sp].notna().values
    y  = df[sp].values
    isT = (df.split == 'TRAIN').values & ok
    isE = (df.split == 'TEST').values & ok
    thr = float(np.median(y[isT]))                       # 안정/불안정 경계 = 학습셋 중앙값
    print(f'\n[{sp}] 학습 {isT.sum()}  평가 {isE.sum()}  임계값 {thr:.2f}%')
    rows = {'honest': [], 'full': [], 'realistic': []}
    for s in SEEDS:
        # A) 정직: TRAIN만 학습 → TEST 평가 (챌린지 참가자)
        m = model(s).fit(X[isT], y[isT])
        rows['honest'].append(metrics(y[isE], m.predict(X[isE]), thr))
        # B) 전체 오염: TRAIN+TEST 학습 → TEST 평가 (상한)
        tr = isT | isE
        m = model(s).fit(X[tr], y[tr])
        rows['full'].append(metrics(y[isE], m.predict(X[isE]), thr))
        # C) 현실적: 등록분 전체를 받아 자체 9:1 분할로 학습 → 출판 TEST로 보고
        idx = np.where(ok)[0]
        rng = np.random.default_rng(s); rng.shuffle(idx)
        own = idx[:int(len(idx)*0.9)]
        m = model(s).fit(X[own], y[own])
        rows['realistic'].append(metrics(y[isE], m.predict(X[isE]), thr))
    res[sp] = {k: {mk: (float(np.mean([r[mk] for r in v])), float(np.std([r[mk] for r in v])))
                   for mk in v[0]} for k, v in rows.items()}
    for k in ('honest', 'realistic', 'full'):
        d = res[sp][k]
        print('  %-10s ' % k + '  '.join(f'{mk} {d[mk][0]:.3f}±{d[mk][1]:.3f}' for mk in d))
    res[sp]['_meta'] = dict(n_train=int(isT.sum()), n_test=int(isE.sum()), threshold=thr,
                            test_in_own_train_frac=None)

# 현실적 시나리오에서 TEST가 자체 학습셋에 포함된 비율
fr = []
for s in SEEDS:
    idx = np.where(df['human'].notna().values | df['mouse'].notna().values)[0]
    rng = np.random.default_rng(s); rng.shuffle(idx)
    own = set(idx[:int(len(idx)*0.9)].tolist())
    te = np.where((df.split == 'TEST').values)[0]
    fr.append(np.mean([i in own for i in te]))
res['realistic_test_overlap'] = float(np.mean(fr))
print('\n현실적 시나리오에서 출판 TEST의 %.1f%%가 사용자의 학습셋에 포함됨' % (100*np.mean(fr)))
json.dump(res, open('contam/contamination.json','w'), indent=2, ensure_ascii=False)
print('saved contam/contamination.json')
