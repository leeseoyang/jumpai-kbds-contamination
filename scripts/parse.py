import sys, csv, glob, re
from pathlib import Path
from lxml import html as LH

def clean(s):
    return re.sub(r'\s+', ' ', (s or '').replace('\xa0', ' ')).strip()

def parse(type_, out):
    files = sorted(glob.glob(f'raw/{type_}_*.html'),
                   key=lambda p: int(re.search(r'_(\d+)\.html$', p).group(1)))
    heads, rows = None, []
    for f in files:
        doc = LH.parse(f).getroot()
        tbl = doc.xpath('//table')
        if not tbl: 
            print(f'  WARN no table: {f}'); continue
        t = tbl[0]
        if heads is None:
            heads = [re.sub(r'\s*(위로정렬|아래정렬)\s*', '', clean(th.text_content()))
                     for th in t.xpath('.//thead//th')]
        for tr in t.xpath('.//tbody/tr'):
            rows.append([clean(td.text_content()) for td in tr.xpath('./td')])
    with open(out, 'w', newline='', encoding='utf-8-sig') as fh:
        w = csv.writer(fh)
        w.writerow(heads); w.writerows(rows)
    print(f'{type_:10s} {len(rows):>7,} rows  {len(heads)} cols  -> {out}')
    return len(rows)

for t, o in [('Bioassay','kcode_bioassay.csv'),('Structure','kcode_structure.csv'),('Profiling','kcode_profiling.csv')]:
    parse(t, o)
