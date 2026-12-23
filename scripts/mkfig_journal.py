# -*- coding: utf-8 -*-
"""저널 투고 규격 Figure 1. 사용: python3 mkfig_journal.py [en|ko]"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import datetime as dt

LANG = sys.argv[1] if len(sys.argv) > 1 else 'en'
FAM  = 'Liberation Sans' if LANG == 'en' else 'Noto Sans CJK KR'
matplotlib.rcParams.update({
    'font.family': FAM, 'font.size': 7,
    'axes.linewidth': 0.6, 'axes.labelsize': 7, 'axes.titlesize': 7,
    'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5,
    'xtick.direction': 'out', 'ytick.direction': 'out',
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 2.6, 'ytick.major.size': 2.6,
    'legend.fontsize': 6.3, 'legend.frameon': False,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'savefig.bbox': 'standard',
})
T = dict(
 en=dict(pub='Challenge article\npublished', dep='Deposited in K-BDS\nno DOI, PMID or URL',
         gap='99 days', comp='3,498 TRAIN + 483 TEST compounds\ntest-set labels included',
         xl='Difference between duplicate measurements (pp)',
         yl='Duplicate pairs', human='Human', mouse='Mouse',
         med='median', thr='30 pp'),
 ko=dict(pub='챌린지 논문\n출판', dep='K-BDS 등록\nDOI·PMID·URL 없음',
         gap='99일', comp='TRAIN 3,498개 + TEST 483개 화합물\n평가셋 정답 포함',
         xl='중복 측정값 간 차이 (퍼센트포인트)',
         yl='중복 쌍 수', human='사람', mouse='마우스',
         med='중앙값', thr='30 pp'),
)[LANG]

C_H, C_M = '#3B3B3B', '#C8C8C8'
EDGE = '#2B2B2B'

df = pd.read_csv('../bundle_j/data/jumpai_derived_table.csv')
d = {}
for sp in ('human', 'mouse'):
    g = df.dropna(subset=[sp]).groupby('inchikey')[sp].agg(['min', 'max', 'count'])
    g = g[g['count'] > 1]
    d[sp] = (g['max'] - g['min']).values
assert len(d['human']) == 29 and len(d['mouse']) == 29, {k: len(v) for k, v in d.items()}

fig = plt.figure(figsize=(3.42, 3.15))
gs = fig.add_gridspec(2, 1, height_ratios=[0.78, 1.0], hspace=0.34,
                      left=0.135, right=0.985, top=0.93, bottom=0.135)

# ---------- (a) 타임라인 ----------
ax = fig.add_subplot(gs[0])
x0, x1 = dt.date(2025, 8, 5), dt.date(2026, 1, 10)
pub, dep = dt.date(2025, 9, 3), dt.date(2025, 12, 11)
ax.set_xlim(x0, x1); ax.set_ylim(-1.0, 1.0)
for s in ('top', 'right', 'left'):
    ax.spines[s].set_visible(False)
ax.spines['bottom'].set_position(('data', 0))
ax.yaxis.set_visible(False)
ax.xaxis.set_major_locator(mdates.MonthLocator())
ax.xaxis.set_major_formatter(mdates.DateFormatter('%b'))
ax.set_ylim(-1.38, 1.0)
ax.tick_params(axis='x', pad=16)

ax.plot([pub], [0], marker='o', ms=4.0, mfc=EDGE, mec=EDGE, mew=0.6, zorder=5, clip_on=False)
ax.plot([dep], [0], marker='s', ms=4.0, mfc='white', mec=EDGE, mew=0.9, zorder=5, clip_on=False)
ax.vlines([pub], 0, 0.30, lw=0.6, color='#555'); ax.vlines([dep], 0, 0.30, lw=0.6, color='#555')
ax.text(pub, 0.40, T['pub'], ha='center', va='bottom', fontsize=6.4, linespacing=1.25)
ax.text(dep, 0.40, T['dep'], ha='center', va='bottom', fontsize=6.4, linespacing=1.25)
ax.annotate('', xy=(dep, -0.34), xytext=(pub, -0.34),
            arrowprops=dict(arrowstyle='|-|,widthA=0.28,widthB=0.28', lw=0.6, color='#555',
                            shrinkA=0, shrinkB=0))
mid = pub + (dep - pub) / 2
ax.text(mid, -0.34, T['gap'], ha='center', va='center', fontsize=6.4,
        bbox=dict(fc='white', ec='none', pad=1.2))
ax.text(mid, -1.02, T['comp'], ha='center', va='top',
        fontsize=6.3, color='#333', linespacing=1.3)
ax.text(-0.135, 1.02, 'a', transform=ax.transAxes, fontsize=8.5,
        fontweight='bold', va='bottom', ha='left')

# ---------- (b) 히스토그램 ----------
ax2 = fig.add_subplot(gs[1])
bins = np.arange(0, 130, 10)
ax2.hist([d['human'], d['mouse']], bins=bins, color=[C_H, C_M],
         edgecolor=EDGE, linewidth=0.4,
         label=[f"{T['human']} (n=29)", f"{T['mouse']} (n=29)"], zorder=3)
for sp, c in (('human', EDGE), ('mouse', '#8A8A8A')):
    ax2.axvline(np.median(d[sp]), color=c, lw=0.8, ls=(0, (3, 2)), zorder=4)
ax2.axvline(30, color='#777', lw=0.6, ls=(0, (1.5, 1.5)), zorder=2)
ax2.set_xlim(0, 122); ax2.set_ylim(0, 15.6)
ax2.set_xlabel(T['xl'], fontsize=6.9, labelpad=2.5)
ax2.set_xticks(np.arange(0, 101, 25))
ax2.set_yticks(np.arange(0, 16, 5))
for s in ('top', 'right'):
    ax2.spines[s].set_visible(False)
ax2.set_ylabel(T['yl'], fontsize=6.8, labelpad=2.5)
ax2.text(31.5, 15.0, T['thr'], fontsize=6.0, color='#777', ha='left', va='top')
h = [Patch(fc=C_H, ec=EDGE, lw=0.4, label=f"{T['human']} (n=29)"),
     Patch(fc=C_M, ec=EDGE, lw=0.4, label=f"{T['mouse']} (n=29)"),
     Line2D([], [], color=EDGE, lw=0.8, ls=(0, (3, 2)), label=T['med'])]
ax2.legend(handles=h, loc='upper right', handlelength=1.5, handleheight=0.8,
           borderpad=0.2, labelspacing=0.32, borderaxespad=0.1)
ax2.text(-0.135, 1.02, 'b', transform=ax2.transAxes, fontsize=8.5,
         fontweight='bold', va='bottom', ha='left')

suf = '' if LANG == 'en' else '_ko'
fig.savefig(f'fig1_journal{suf}.pdf')
fig.savefig(f'fig1_journal{suf}.png', dpi=600)
print('saved', suf or '(en)',
      {k: (len(v), round(float(np.median(v)), 1), round(float(v.max()), 1)) for k, v in d.items()})
