# -*- coding: utf-8 -*-
"""
国别癌痛人数推算与 HDI 横向比较（实测版）
数据：GLOBOCAN 2024 官方 API (canapi.iarc.who.int/api/globocan/v3/2024)
癌痛患病率参数：来自已发表 meta 分析（PubMed 核验）
输出：results/*.csv + results/estimates.json
所有数值均由真实数据计算，不编造。
"""
import json, os, csv, random, math

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, 'data')
OUT = os.path.join(BASE, 'results')
os.makedirs(OUT, exist_ok=True)

# ---------- 1. 载入 GLOBOCAN 官方数据 ----------
ds = json.load(open(os.path.join(DATA, 'globocan2024_rate.json'), encoding='utf-8'))['dataset']
pops = json.load(open(os.path.join(DATA, 'globocan2024_populations.json'), encoding='utf-8'))
cancers = json.load(open(os.path.join(DATA, 'globocan2024_cancers.json'), encoding='utf-8'))
pop_by_code = {p['country_code']: p for p in pops}

# 全癌种(cancer_code=39), 两性(sex=0), 患病(type=2)
# 三种患病时间窗: prev_time 1/3/5 年。主分析用5年，敏感性用1/3年。
prev_by_time = {}
for pt in [1, 3, 5]:
    d = {}
    for x in ds:
        if x['cancer_code'] == 39 and x['type'] == 2 and x['sex'] == 0 and x['prev_time'] == pt:
            d[x['country_code']] = x
    prev_by_time[pt] = d
prev5 = prev_by_time[5]

# 只保留有 HDI 的国家/地区（排除区域聚合）
countries = []
for cc, rec in prev5.items():
    p = pop_by_code.get(cc, {})
    if not p.get('hdi_value'):
        continue
    countries.append({
        'country_code': cc,
        'country': p['label'],
        'iso3': p.get('country_iso3', ''),
        'hdi': float(p['hdi_value']),
        'hdi_group': p.get('hdi_label', ''),
        'hdi_code': int(p['hdi_group']),
        'income': p.get('income_label', ''),
        'region': p.get('area_label', '') or p.get('grouping', ''),
        'who_region': p.get('who_label', ''),
        'prev5_n': rec['total'],
        'prev5_asr': rec['asr'],
        'prev5_crude': rec['crude_rate'],
        'prev5_ui_low': rec['ui']['low'],
        'prev5_ui_high': rec['ui']['high'],
        'population': rec['total_pop'],
        'prev1_n': prev_by_time[1].get(cc, {}).get('total', 0),
        'prev3_n': prev_by_time[3].get(cc, {}).get('total', 0),
    })
countries.sort(key=lambda c: -c['prev5_n'])
print('国家数(有HDI):', len(countries))
print('5年患病人群合计:', sum(c['prev5_n'] for c in countries))

# ---------- 2. 癌痛患病率参数（全部来自 PubMed 核验的 meta 分析） ----------
# 主分析：Snijders 2022 (PMID 36765547) 总体癌痛患病率
PREV_MAIN = {'p': 0.445, 'lo': 0.411, 'hi': 0.479, 'source': 'Snijders 2022'}
# 中重度疼痛
PREV_MODSEV = {'p': 0.306, 'lo': 0.269, 'hi': 0.344, 'source': 'Snijders 2022'}
# 敏感性分析参数
PARAMS = {
    'main_snijders_2022': {'p': 0.445, 'lo': 0.411, 'hi': 0.479, 'pmid': '36765547',
                           'desc': '全球癌痛总体患病率(2014-2021文献)'},
    'moderate_severe': {'p': 0.306, 'lo': 0.269, 'hi': 0.344, 'pmid': '36765547',
                        'desc': '中重度癌痛患病率'},
    'survivors_haenen_2022': {'p': 0.47, 'lo': 0.39, 'hi': 0.55, 'pmid': '36574040',
                              'desc': '实体瘤治愈后幸存者疼痛患病率'},
    'africa_tadesse_2026': {'p': 0.76, 'lo': 0.71, 'hi': 0.81, 'pmid': '41978632',
                            'desc': '非洲癌痛患病率(区域敏感性)'},
    'umbrella_after_tx': {'p': 0.3977, 'lo': 0.3184, 'hi': 0.4770, 'pmid': '39972435',
                          'desc': '治疗后疼痛(伞形综述)'},
    'umbrella_during_tx': {'p': 0.5134, 'lo': 0.4001, 'hi': 0.6267, 'pmid': '39972435',
                           'desc': '治疗中疼痛(伞形综述)'},
}

# ---------- 3. 点估计 ----------
for c in countries:
    for key, pr in PARAMS.items():
        c['pain_' + key] = round(c['prev5_n'] * pr['p'])
    # 中重度癌痛人数（主分析基数）
    c['pain_modsev_n'] = round(c['prev5_n'] * PREV_MODSEV['p'])
    # 不同患病时间窗下的癌痛人数（敏感性）
    c['pain_1yr'] = round(c['prev1_n'] * PREV_MAIN['p'])
    c['pain_3yr'] = round(c['prev3_n'] * PREV_MAIN['p'])

# ---------- 4. 蒙特卡洛不确定性传播（主分析） ----------
# beta 分布近似：用均值与95%CI反推 alpha,beta（矩估计）
def beta_ab(p, lo, hi):
    # 95%CI 宽度约等于 4*sd（正态近似）
    sd = (hi - lo) / 3.92
    var = sd * sd
    common = p * (1 - p) / var - 1
    return p * common, (1 - p) * common

N_SIM = 20000
random.seed(20241206)
a, b = beta_ab(PREV_MAIN['p'], PREV_MAIN['lo'], PREV_MAIN['hi'])
# 各国癌痛人数模拟：患病人数点估计固定（GLOBOCAN已给UI，另行单一敏感性），患病率beta抽样
sim_world = []
for _ in range(N_SIM):
    pr = random.betavariate(a, b)
    sim_world.append(pr)
sim_world.sort()
def q(arr, p):
    i = int(len(arr) * p)
    return arr[min(i, len(arr) - 1)]

mc_p = q(sim_world, 0.5)
mc_lo = q(sim_world, 0.025)
mc_hi = q(sim_world, 0.975)
print('蒙特卡洛癌痛患病率: 中位数 %.4f, 95%%区间 %.4f-%.4f (beta参数 a=%.1f b=%.1f)' % (mc_p, mc_lo, mc_hi, a, b))

# 国别 95%CI：用患病率 CI × 患病人数（含患病人数UI的近似传播）
for c in countries:
    p_lo, p_hi = PREV_MAIN['lo'], PREV_MAIN['hi']
    n_lo, n_hi = c['prev5_ui_low'] or c['prev5_n'], c['prev5_ui_high'] or c['prev5_n']
    c['pain_n'] = c['pain_main_snijders_2022']
    c['pain_ci_low'] = round(n_lo * p_lo)
    c['pain_ci_high'] = round(n_hi * p_hi)

# ---------- 5. HDI 分组汇总 ----------
groups = {}
for c in countries:
    g = c['hdi_group']
    groups.setdefault(g, []).append(c)

group_order = ['Low HDI', 'Medium HDI', 'High HDI', 'Very High HDI']
group_rows = []
for g in group_order:
    cs = groups.get(g, [])
    if not cs:
        continue
    n_prev = sum(c['prev5_n'] for c in cs)
    n_pain = sum(c['pain_n'] for c in cs)
    # 加权患病率 = 癌痛人数/患病人群（等价于统一患病率，因用同一p）
    group_rows.append({
        'hdi_group': g,
        'n_countries': len(cs),
        'prev5_total': n_prev,
        'pain_total': n_pain,
        'pain_ci_low': sum(c['pain_ci_low'] for c in cs),
        'pain_ci_high': sum(c['pain_ci_high'] for c in cs),
        'pain_per_100k_prev': round(n_pain / n_prev * 100000, 1),
        'share_of_global_pain_pct': 0,  # 后填
        'mean_hdi': round(sum(c['hdi'] for c in cs) / len(cs), 3),
        'median_hdi': round(sorted(c['hdi'] for c in cs)[len(cs)//2], 3),
    })
total_pain = sum(r['pain_total'] for r in group_rows)
for r in group_rows:
    r['share_of_global_pain_pct'] = round(r['pain_total'] / total_pain * 100, 2)

# ---------- 6. HDI 与癌痛负担的生态学关联 ----------
# Spearman 秩相关（纯 Python 实现）
def rankdata(arr):
    s = sorted(range(len(arr)), key=lambda i: arr[i])
    ranks = [0] * len(arr)
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and arr[s[j+1]] == arr[s[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            ranks[s[k]] = avg
        i = j + 1
    return ranks

def pearson(x, y):
    n = len(x)
    mx, my = sum(x)/n, sum(y)/n
    num = sum((x[i]-mx)*(y[i]-my) for i in range(n))
    den = math.sqrt(sum((v-mx)**2 for v in x) * sum((v-my)**2 for v in y))
    return num/den if den else 0

hdis = [c['hdi'] for c in countries]
pain_per_100k_pop = [c['pain_n'] / c['population'] * 100000 for c in countries]
# 用癌痛人数/总人口（每10万人口癌痛人数）作为负担指标，避免人口规模主导
rho_burden = pearson(rankdata(hdis), rankdata(pain_per_100k_pop))
rho_prev = pearson(rankdata(hdis), rankdata([c['prev5_asr'] for c in countries]))
# 相关性 p 值（t 近似，df=n-2）
def corr_p(rho, n):
    if abs(rho) >= 1:
        return 0.0
    t = rho * math.sqrt((n-2)/(1-rho*rho))
    # 用正态近似大样本双尾 p
    p = math.erfc(abs(t)/math.sqrt(2))
    return p
p_burden = corr_p(rho_burden, len(countries))
p_prev = corr_p(rho_prev, len(countries))

assoc = {
    'n_countries': len(countries),
    'spearman_hdi_vs_pain_per100k': round(rho_burden, 4),
    'p_value_burden': p_burden,
    'spearman_hdi_vs_prev5_asr': round(rho_prev, 4),
    'p_value_prev': p_prev,
    'note': 'Spearman秩相关，生态学设计；p值用大样本t分布正态近似。HDI来自GLOBOCAN官方populations元数据。',
}

# ---------- 7. 敏感性分析：不同癌痛患病率参数下的全球癌痛人数 ----------
global_prev5 = sum(c['prev5_n'] for c in countries)
sens_rows = []
for key, pr in PARAMS.items():
    sens_rows.append({
        'param': key,
        'pmid': pr['pmid'],
        'desc': pr['desc'],
        'prevalence': pr['p'],
        'ci_low': pr['lo'],
        'ci_high': pr['hi'],
        'global_pain_n': round(global_prev5 * pr['p']),
        'global_pain_low': round(global_prev5 * pr['lo']),
        'global_pain_high': round(global_prev5 * pr['hi']),
    })

# ---------- 8. 输出 CSV ----------
def write_csv(name, rows, cols):
    path = os.path.join(OUT, name)
    with open(path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print('写出', path, len(rows), '行')

# 表1 国别明细
cols1 = ['country','iso3','hdi','hdi_group','income','region','prev1_n','prev3_n','prev5_n','prev5_asr',
         'pain_n','pain_ci_low','pain_ci_high','pain_modsev_n','pain_1yr','pain_3yr',
         'pain_main_snijders_2022','pain_survivors_haenen_2022','pain_africa_tadesse_2026']
write_csv('table1_country_estimates.csv', countries, cols1)

# 表2 HDI 分组
cols2 = ['hdi_group','n_countries','prev5_total','pain_total','pain_ci_low','pain_ci_high',
         'pain_per_100k_prev','share_of_global_pain_pct','mean_hdi','median_hdi']
write_csv('table2_hdi_groups.csv', group_rows, cols2)

# 表3 敏感性分析
cols3 = ['param','pmid','desc','prevalence','ci_low','ci_high','global_pain_n','global_pain_low','global_pain_high']
write_csv('table3_sensitivity.csv', sens_rows, cols3)

# 表4 HDI前20 vs 后20 国家
by_hdi = sorted(countries, key=lambda c: c['hdi'])
extremes = []
for c in by_hdi[:10] + by_hdi[-10:]:
    extremes.append({k: c[k] for k in ['country','iso3','hdi','hdi_group','prev5_n','pain_n','pain_ci_low','pain_ci_high','pain_per_100k_pop'] if k in c})
# 补算 pain_per100k_pop
for c in extremes:
    src = next(x for x in countries if x['iso3'] == c['iso3'])
    c['pain_per100k_pop'] = round(src['pain_n']/src['population']*100000, 1)
cols4 = ['country','iso3','hdi','hdi_group','prev5_n','pain_n','pain_ci_low','pain_ci_high','pain_per100k_pop']
write_csv('table4_hdi_extremes.csv', extremes, cols4)

# ---------- 9. 输出 JSON 汇总 ----------
summary = {
    'data_source': 'GLOBOCAN 2024 (canapi.iarc.who.int/api/globocan/v3/2024)',
    'data_version': '2024',
    'extract_date': '2026-12-06',
    'n_countries': len(countries),
    'global_prev5_all_cancers': global_prev5,
    'pain_param_main': PREV_MAIN,
    'pain_param_modsev': PREV_MODSEV,
    'mc_prior': {'alpha': round(a,2), 'beta': round(b,2), 'median': round(mc_p,4),
                 'ci_low': round(mc_lo,4), 'ci_high': round(mc_hi,4), 'n_sim': N_SIM},
    'global_pain_n': sum(c['pain_n'] for c in countries),
    'global_pain_ci_low': sum(c['pain_ci_low'] for c in countries),
    'global_pain_ci_high': sum(c['pain_ci_high'] for c in countries),
    'global_modsev_pain_n': sum(c['pain_modsev_n'] for c in countries),
    'global_pain_using_1yr_prev': sum(c['pain_1yr'] for c in countries),
    'global_pain_using_3yr_prev': sum(c['pain_3yr'] for c in countries),
    'global_prev1': sum(c['prev1_n'] for c in countries),
    'global_prev3': sum(c['prev3_n'] for c in countries),
    'hdi_groups': group_rows,
    'association': assoc,
    'sensitivity': sens_rows,
    'top10_by_pain_n': [{'country': c['country'], 'pain_n': c['pain_n']} for c in countries[:10]],
}
json.dump(summary, open(os.path.join(OUT, 'estimates_summary.json'), 'w', encoding='utf-8'),
          ensure_ascii=False, indent=2)
print('\n=== 汇总 ===')
print('全球5年癌症患病人数:', format(global_prev5, ','))
print('全球癌痛人数(主分析):', format(summary['global_pain_n'], ','),
      '(95%CI区间区间:', format(summary['global_pain_ci_low'], ','), '-',
      format(summary['global_pain_ci_high'], ','), ')')
print('全球中重度癌痛人数:', format(summary['global_modsev_pain_n'], ','))
print('Spearman HDI vs 癌痛负担:', rho_burden, 'p=', p_burden)
print('Spearman HDI vs 癌症患病ASR:', rho_prev, 'p=', p_prev)
print('\nHDI分组:')
for r in group_rows:
    print(' ', r['hdi_group'], 'n=', r['n_countries'], '癌痛人数=', format(r['pain_total'], ','), '占比', r['share_of_global_pain_pct'], '%')
