import pandas as pd, json
m = pd.read_csv('results/v3_table0_country_master.csv', encoding='utf-8-sig')
rate = json.load(open('data/globocan2024_rate.json', encoding='utf-8'))['dataset']
pops = json.load(open('data/globocan2024_populations.json', encoding='utf-8'))
iso2cc = {p['country_iso3']: p['country_code'] for p in pops if 'country_iso3' in p}
allc = {}
for r in rate:
    if r.get('sex') == 0 and r.get('type') == 2 and r.get('prev_time') == 1 and r.get('cancer_code') == 39:
        allc[r['country_code']] = r['total']
m['cc'] = m['iso3'].map(iso2cc)
m['prev1_allcancer'] = m['cc'].map(allc)
ok = m['prev1_allcancer'].notna()
print('all-cancer row matched:', int(ok.sum()), 'of', len(m))
d = (m.loc[ok, 'prev1_sites'] - m.loc[ok, 'prev1_allcancer'])
print('site-sum minus all-cancer: mean %.1f median %.1f min %.1f max %.1f' % (d.mean(), d.median(), d.min(), d.max()))
print('all-cancer total prev1: %.0f  site-sum total: %.0f  ratio %.4f' % (
    m.loc[ok, 'prev1_allcancer'].sum(), m.loc[ok, 'prev1_sites'].sum(),
    m.loc[ok, 'prev1_sites'].sum() / m.loc[ok, 'prev1_allcancer'].sum()))
tmp = m[ok].copy()
tmp['diff'] = tmp['prev1_sites'] - tmp['prev1_allcancer']
g = tmp.groupby('hdi_group').agg(n=('diff','size'), site_sum=('prev1_sites','sum'),
                                  allc_sum=('prev1_allcancer','sum'), diff=('diff','sum'))
g['pct_diff'] = 100*(g['site_sum']/g['allc_sum']-1)
print('\nby HDI group:')
print(g.round(1).to_string())
