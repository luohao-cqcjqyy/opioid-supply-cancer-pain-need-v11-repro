import io
p = 'analyze_v10.py'
s = open(p, encoding='utf-8').read()
lines = s.split('\n')
out = []
skip_until_brace = 0
for i, L in enumerate(lines):
    if L.startswith('cr2 = (G / (G - 1))'):
        out.append('cr2 = (G / (G - 1)) * ((n - 1) / (n - k)) * (bread @ meat @ bread)')
    elif L.startswith('cr2_se = float(np.sqrt(cr2['):
        out.append('cr2_se = float(np.sqrt(cr2[X.columns.get_loc("log_hdi"), X.columns.get_loc("log_hdi")]))')
    elif L.startswith('cr1_se = float(cr1.bse'):
        out.append('cr1_se = float(cr1.bse["log_hdi"])')
    elif '"beta_min": float(loro_df_beta.min())' in L:
        continue
    elif L.strip() == '} if False else {},':
        continue
    elif '"leave_one_region_out": {' in L:
        out.append('    "leave_one_region_out": {"n_fits": len(loro)},')
    elif '"leave_one_country_out_min_country"' in L:
        continue
    else:
        out.append(L)
open(p, 'w', encoding='utf-8').write('\n'.join(out))
print('done')
