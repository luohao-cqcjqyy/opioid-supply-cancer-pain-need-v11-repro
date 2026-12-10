#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""V7 reanalysis responding to the BMJ Global Health peer-review report.

All primary inputs are official/public files already downloaded into this project.
No external number is hand-entered except published parameter ranges that are
cited in the manuscript and documented in V7 provenance.
"""
import json
import math
import os
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)
SEED = 20261206
rng = np.random.default_rng(SEED)

HDI_ORDER = ["Low HDI", "Medium HDI", "High HDI", "Very High HDI"]
ALIAS = {
    "Korea, Republic of": "Republic of Korea",
    "The Netherlands": "Netherlands (Kingdom of the)",
    "France (metropolitan)": "France",
    "Iran, Islamic Republic of": "Iran (Islamic Republic of)",
    "Venezuela": "Venezuela (Bolivarian Rep. of)",
    "Congo, Democratic Republic of": "Democratic Republic of the Congo",
    "Congo, Republic of": "Congo",
    "Tanzania, United Republic of": "United Republic of Tanzania",
    "Bosnia Herzegovina": "Bosnia and Herzegovina",
    "Gaza Strip and West Bank": "State of Palestine",
    "The Republic of the Gambia": "Gambia",
    "Cape Verde": "Cabo Verde",
}


def to_native(obj):
    if isinstance(obj, dict):
        return {k: to_native(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_native(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return None if not np.isfinite(obj) else float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, float) and not np.isfinite(obj):
        return None
    return obj


def save_json(name, obj):
    path = os.path.join(OUT, name)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(to_native(obj), f, indent=2, ensure_ascii=False)
    print("WROTE", path)


def save_csv(name, df):
    path = os.path.join(OUT, name)
    df.to_csv(path, index=False, encoding="utf-8-sig")
    print("WROTE", path, "ROWS", len(df))


def fmt_p(p):
    if p is None or not np.isfinite(p):
        return None
    return float(f"{p:.4g}")


def group_supply_need(df, supply_col, need_col):
    ts, tn = df[supply_col].sum(), df[need_col].sum()
    rows = []
    for g in HDI_ORDER:
        s = float(df.loc[df["hdi_group"] == g, supply_col].sum())
        n = float(df.loc[df["hdi_group"] == g, need_col].sum())
        rows.append({
            "hdi_group": g,
            "n_countries": int((df["hdi_group"] == g).sum()),
            "need": n,
            "supply": s,
            "need_share": n / tn if tn else np.nan,
            "supply_share": s / ts if ts else np.nan,
            "snr": (s / ts) / (n / tn) if n and tn and ts else np.nan,
        })
    return pd.DataFrame(rows)


def rank_corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3:
        return np.nan, np.nan
    r = stats.spearmanr(a[ok], b[ok])
    return float(r.statistic), float(r.pvalue)


# ---------------------------------------------------------------------------
# 1. Load official/derived inputs
# ---------------------------------------------------------------------------
master = pd.read_csv(os.path.join(OUT, "v3_table0_country_master.csv"), encoding="utf-8-sig")
master["incb_name"] = master["incb_name"].fillna(master["country"])
sub = pd.read_csv(os.path.join(OUT, "incb_2024_substances.csv"), encoding="utf-8-sig")
factors = json.load(open(os.path.join(BASE, "data", "dome", "ome_factors.json"), encoding="utf-8"))["factors"]
rate = json.load(open(os.path.join(BASE, "data", "globocan2024_rate.json"), encoding="utf-8"))["dataset"]
pops = json.load(open(os.path.join(BASE, "data", "globocan2024_populations.json"), encoding="utf-8"))

DOME6 = ["Pethidine", "Codeine", "Morphine", "Oxycodone", "Hydromorphone", "Fentanyl"]
ALL12 = sorted(sub["substance"].unique().tolist())
BASKETS = {
    "B0_DOME6": DOME6,
    "B1_cancer_related": ["Morphine", "Oxycodone", "Hydromorphone", "Fentanyl"],
    "B2_no_fentanyl": [s for s in DOME6 if s != "Fentanyl"],
    "B3_morphine_oxy_hydro": ["Morphine", "Oxycodone", "Hydromorphone"],
}

sub["mg_per_sddd"] = pd.to_numeric(sub["mg_per_sddd"], errors="coerce")
sub["sdddpmpd"] = pd.to_numeric(sub["sdddpmpd"], errors="coerce")
sub["factor"] = sub["substance"].map(factors)
sub["ome_sdddpmpd"] = sub["sdddpmpd"] * (sub["mg_per_sddd"] / 100.0) * sub["factor"]

# ---------------------------------------------------------------------------
# 2. Zero-report verification using INCB official 2024 Data tables
# ---------------------------------------------------------------------------
incb_tables = pd.read_excel(
    os.path.join(BASE, "data", "incb", "Data_tables_2025_rev.xlsb.xlsx"),
    sheet_name="Data",
)
incb24 = incb_tables[incb_tables["Year"] == 2024].copy()
stat = incb24[incb24["Type"] == "STAT"].copy()
stat["Consumption"] = pd.to_numeric(stat["Consumption"], errors="coerce").fillna(0.0)
stat_dome = stat[stat["Substance"].isin(DOME6)].copy()
stat_all12 = stat[stat["Substance"].isin(ALL12)].copy()

zero_rows = []
for _, row in master[master["reported_zero"] == 1].iterrows():
    name = row["incb_name"]
    s_all = stat[stat["Country"] == name]
    s_dome = stat_dome[stat_dome["Country"] == name]
    s12 = stat_all12[stat_all12["Country"] == name]
    n_stat = len(s_all)
    n_dome_reported = s_dome["Substance"].nunique()
    dome_nonzero = s_dome.loc[s_dome["Consumption"] > 0, "Substance"].unique().tolist()
    all12_nonzero = s12.loc[s12["Consumption"] > 0, "Substance"].unique().tolist()
    if n_stat == 0:
        cls = "no_2024_statistical_submission"
    elif dome_nonzero:
        cls = "inconsistent_statistics_nonzero"
    elif n_dome_reported == len(DOME6):
        cls = "statistics_submitted_zero_all_DOME6"
    else:
        cls = "statistics_submitted_zero_partial_DOME6"
    zero_rows.append({
        "country": row["country"], "incb_name": name, "iso3": row["iso3"],
        "hdi_group": row["hdi_group"], "region": row["region"],
        "need_primary": row["need_primary"],
        "n_stat_rows_2024": n_stat,
        "n_DOME6_with_stat_rows": n_dome_reported,
        "DOME6_stat_nonzero": ";".join(dome_nonzero),
        "ALL12_stat_nonzero": ";".join(all12_nonzero),
        "classification": cls,
    })
zdf = pd.DataFrame(zero_rows)
save_csv("v7_zero_classification.csv", zdf)
class_summary = {
    "n_zero_reported": int(len(zdf)),
    "by_class": zdf["classification"].value_counts().to_dict(),
    "need_by_class": zdf.groupby("classification")["need_primary"].sum().to_dict(),
    "by_hdi_group": pd.crosstab(zdf["hdi_group"], zdf["classification"]).to_dict(),
    "focus_countries": zdf[zdf["country"].isin(["Chile", "Viet Nam", "Pakistan", "Algeria"])].to_dict("records"),
}
save_json("v7_zero_verification_summary.json", class_summary)

# ---------------------------------------------------------------------------
# 3. Supply baskets B0-B3
# ---------------------------------------------------------------------------
basket_rows, basket_group_rows = [], []
b0_country = None
for bname, substances in BASKETS.items():
    s = sub[sub["substance"].isin(substances)].groupby("country")["ome_sdddpmpd"].sum().rename("basket_ome_sdddpmpd")
    d = master.merge(s, left_on="incb_name", right_index=True, how="left")
    d["basket_ome_sdddpmpd"] = d["basket_ome_sdddpmpd"].fillna(0.0)
    d["basket_annual_ome"] = d["basket_ome_sdddpmpd"] * d["population_m"] * 365.0
    d["basket_percase"] = d["basket_annual_ome"] / d["need_primary"].replace(0, np.nan)
    g = group_supply_need(d, "basket_annual_ome", "need_primary")
    g.insert(0, "basket", bname)
    basket_group_rows.append(g)
    total = float(d["basket_annual_ome"].sum())
    vh = g.loc[g["hdi_group"] == "Very High HDI", "supply_share"].iloc[0]
    rho, rho_p = rank_corr(d["basket_percase"].to_numpy(), master["percase_supply"].to_numpy())
    basket_rows.append({
        "basket": bname, "substances": ";".join(substances),
        "global_annual_ome_sddd": total,
        "vh_supply_share": float(vh),
        "vh_snr": float(g.loc[g["hdi_group"] == "Very High HDI", "snr"].iloc[0]),
        "low_snr": float(g.loc[g["hdi_group"] == "Low HDI", "snr"].iloc[0]),
        "spearman_rho_vs_B0": rho,
        "p": fmt_p(rho_p),
    })
    if bname == "B0_DOME6":
        b0_country = d[["iso3", "country", "basket_percase"]].rename(columns={"basket_percase": "B0_percase"})
    else:
        b0_country = b0_country.merge(d[["iso3", "basket_percase"]], on="iso3")
        b0_country = b0_country.rename(columns={"basket_percase": bname + "_percase"})
        b0_country[bname + "_crosses_mean"] = (
            (b0_country["B0_percase"] > b0_country["B0_percase"].mean()) !=
            (b0_country[bname + "_percase"] > b0_country[bname + "_percase"].mean())
        )
save_csv("v7_supply_baskets.csv", pd.DataFrame(basket_rows))
save_csv("v7_supply_baskets_by_hdi.csv", pd.concat(basket_group_rows, ignore_index=True))
save_csv("v7_basket_country_changes.csv", b0_country)

# ---------------------------------------------------------------------------
# 4. Pain-proportion sensitivity
# ---------------------------------------------------------------------------
pain_rows = []
for p in [0.20, 0.306, 0.40, 0.50, 0.60]:
    d = master.copy()
    d["need_sens"] = d["prev1_sites"] * p
    g = group_supply_need(d, "annual_ome_sddd", "need_sens")
    d["percase_sens"] = d["annual_ome_sddd"] / d["need_sens"].replace(0, np.nan)
    rho, rho_p = rank_corr(d["percase_sens"].to_numpy(), master["percase_supply"].to_numpy())
    pain_rows.append({
        "pain_proportion": p,
        "global_need_cases": float(d["need_sens"].sum()),
        "vh_need_share": float(g.loc[g["hdi_group"] == "Very High HDI", "need_share"].iloc[0]),
        "vh_supply_share": float(g.loc[g["hdi_group"] == "Very High HDI", "supply_share"].iloc[0]),
        "vh_snr": float(g.loc[g["hdi_group"] == "Very High HDI", "snr"].iloc[0]),
        "low_snr": float(g.loc[g["hdi_group"] == "Low HDI", "snr"].iloc[0]),
        "rho_percase_vs_primary": rho,
        "p": fmt_p(rho_p),
    })
save_csv("v7_pain_proportion_sensitivity.csv", pd.DataFrame(pain_rows))

# ---------------------------------------------------------------------------
# 5. Death-based denominator (Clark-style 80% of cancer deaths)
# ---------------------------------------------------------------------------
code2iso = {p["country_code"]: p.get("country_iso3") for p in pops if p.get("country_iso3")}
rate_df = pd.DataFrame(rate)
mort = rate_df[(rate_df["type"] == 1) & (~rate_df["cancer_code"].isin([39, 40]))].copy()
mort["iso3"] = mort["country_code"].map(code2iso)
mort_deaths = mort.groupby("iso3")["total"].sum().rename("cancer_deaths_1yr")
d = master.merge(mort_deaths, left_on="iso3", right_index=True, how="left")
d["need_death80"] = d["cancer_deaths_1yr"] * 0.80
g_death = group_supply_need(d, "annual_ome_sddd", "need_death80")
d["percase_death80"] = d["annual_ome_sddd"] / d["need_death80"].replace(0, np.nan)
rho_share, _ = rank_corr((d["need_death80"] / d["need_death80"].sum()).to_numpy(),
                         (d["need_primary"] / d["need_primary"].sum()).to_numpy())
rho_rank, _ = rank_corr(d["percase_death80"].to_numpy(), d["percase_supply"].to_numpy())
death_summary = {
    "n_countries_with_deaths": int(d["cancer_deaths_1yr"].notna().sum()),
    "global_death_need_cases_80pct": float(d["need_death80"].sum()),
    "rho_need_share_death_vs_prevalence": rho_share,
    "rho_percase_death_vs_prevalence": rho_rank,
    "by_hdi_group": g_death.to_dict("records"),
}
save_json("v7_death_denominator.json", death_summary)
save_csv("v7_death_denominator_by_country.csv", d[["iso3", "country", "hdi_group", "cancer_deaths_1yr", "need_death80", "percase_death80"]])

# ---------------------------------------------------------------------------
# 6. Need-side OME model and attribution matrix
# ---------------------------------------------------------------------------
ome_rows = []
for dose, days, label in [(60, 90, "base_60mg_90d"), (30, 30, "low_30mg_30d"), (120, 180, "high_120mg_180d")]:
    d = master.copy()
    d["need_ome_sddd"] = d["need_primary"] * dose * days / 100.0
    g = group_supply_need(d, "annual_ome_sddd", "need_ome_sddd")
    total_need = float(d["need_ome_sddd"].sum())
    total_supply = float(d["annual_ome_sddd"].sum())
    ome_rows.append({
        "scenario": label, "dose_mg_day": dose, "days": days,
        "global_need_ome_sddd": total_need,
        "global_supply_ome_sddd": total_supply,
        "global_supply_need_ratio": total_supply / total_need,
        "global_unmet_ome_sddd": float(np.maximum(total_need - total_supply, 0)),
        "by_hdi_group": g.to_dict("records"),
    })
    save_csv(f"v7_ome_need_{label}.csv", d[["iso3", "country", "hdi_group", "need_primary", "need_ome_sddd", "annual_ome_sddd"]])
save_json("v7_ome_need_model.json", ome_rows)

primary_g = group_supply_need(master, "annual_ome_sddd", "need_primary").set_index("hdi_group")
attr_rows = []
for f in [0.10, 0.25, 0.50, 0.559, 0.75, 1.00]:
    row = {"scenario": f"uniform_f_{f}", "f": f}
    for g in HDI_ORDER:
        row[f"{g}_snr_eff"] = f * float(primary_g.loc[g, "snr"])
    attr_rows.append(row)
diff = {"Very High HDI": (0.10, 0.30), "High HDI": (0.20, 0.40), "Medium HDI": (0.30, 0.50), "Low HDI": (0.40, 0.60)}
for fvh in [0.10, 0.20, 0.30]:
    row = {"scenario": f"differential_f_VH_{fvh}", "f": fvh}
    for g, (lo, hi) in diff.items():
        fg = fvh if g == "Very High HDI" else (lo + hi) / 2
        row[f"{g}_snr_eff"] = fg * float(primary_g.loc[g, "snr"])
    attr_rows.append(row)
attr_df = pd.DataFrame(attr_rows)
save_csv("v7_attribution_matrix.csv", attr_df)
thresholds = {g: 1.0 / float(primary_g.loc[g, "snr"]) for g in HDI_ORDER}
save_json("v7_attribution_thresholds.json", thresholds)

# ---------------------------------------------------------------------------
# 7. Monte Carlo uncertainty propagation
# ---------------------------------------------------------------------------
# GLOBOCAN country-level lognormal SD from sum of site-specific UIs
ui_low = mort_deaths * 0  # placeholder to keep alignment
rate_prev = rate_df[(rate_df["type"] == 2) & (rate_df["prev_time"] == 1) & (~rate_df["cancer_code"].isin([39, 40]))].copy()
rate_prev["iso3"] = rate_prev["country_code"].map(code2iso)
def ui_sum(x, key):
    total = 0.0
    for v in x:
        if isinstance(v, dict):
            total += float(v.get(key, 0) or 0)
    return total

agg = rate_prev.groupby("iso3").agg(total=("total", "sum"), low=("ui", lambda x: ui_sum(x, "low")),
                                    high=("ui", lambda x: ui_sum(x, "high")))
sdlog = ((np.log(agg["high"].clip(lower=1)) - np.log(agg["low"].clip(lower=1))) / (2 * 1.96)).clip(0.01, 0.60)
master["prev_sdlog"] = master["iso3"].map(sdlog).fillna(0.10)
# Snijders 30.6% (95% CI 26.9-34.4) -> normal SD
pain_sd = (0.344 - 0.269) / (2 * 1.96)
# Conversion-factor uncertainty: ±10% as an explicit assumption, no published CI available.
factor_sdlog = math.log(1.10) / 1.96
B = 5000
need_draws = np.zeros(B)
supply_draws = np.zeros(B)
ome_need_draws = np.zeros(B)
coverage_draws = np.zeros(B)
mc_prev = master["prev1_sites"].to_numpy(dtype=float)
mc_sdlog = master["prev_sdlog"].to_numpy(dtype=float)
mc_pop = master["population_m"].to_numpy(dtype=float)
mg_by_sub = sub.pivot_table(index="country", columns="substance", values="mg_per_sddd", aggfunc="first")
sddd_by_sub = sub.pivot_table(index="country", columns="substance", values="sdddpmpd", aggfunc="first")
mg_by_sub = mg_by_sub.reindex(master["incb_name"]).fillna(0.0)
sddd_by_sub = sddd_by_sub.reindex(master["incb_name"]).fillna(0.0)
dome_mg = mg_by_sub[DOME6].to_numpy(dtype=float)
dome_sddd = sddd_by_sub[DOME6].to_numpy(dtype=float)
base_factors = np.array([factors[s] for s in DOME6], dtype=float)
for b in range(B):
    prev_mult = np.exp(rng.normal(-0.5 * mc_sdlog ** 2, mc_sdlog))
    prev_b = mc_prev * prev_mult
    pain_b = float(np.clip(rng.normal(0.306, pain_sd), 0.20, 0.50))
    need_b = prev_b * pain_b
    need_draws[b] = need_b.sum()
    fac_b = base_factors * np.exp(rng.normal(0, factor_sdlog, size=len(DOME6)))
    ome_pmpd_b = np.sum(dome_sddd * (dome_mg / 100.0) * fac_b, axis=1)
    supply_b = np.sum(ome_pmpd_b * mc_pop * 365.0)
    supply_draws[b] = supply_b
    dose_b = float(rng.uniform(30, 120))
    days_b = float(rng.uniform(30, 180))
    ome_need_b = np.sum(need_b) * dose_b * days_b / 100.0
    ome_need_draws[b] = ome_need_b
    coverage_draws[b] = supply_b / ome_need_b

mc = {
    "draws": B,
    "seed": SEED,
    "assumptions": {
        "pain_proportion": "Normal(0.306, SD derived from 95% CI 26.9-34.4), truncated 20-50%",
        "GLOBOCAN_prevalence": "country-specific lognormal SD derived from summed site-specific 95% UIs",
        "DOME_factors": "lognormal with 95% interval +/-10% around Table 1 values (assumption; no published CI)",
        "dose_days": "uniform 30-120 mg/day and 30-180 days/year"
    },
    "need_cases": {"median": float(np.median(need_draws)), "ci95": [float(x) for x in np.quantile(need_draws, [0.025, 0.975])]},
    "supply_ome_sddd": {"median": float(np.median(supply_draws)), "ci95": [float(x) for x in np.quantile(supply_draws, [0.025, 0.975])]},
    "need_ome_sddd": {"median": float(np.median(ome_need_draws)), "ci95": [float(x) for x in np.quantile(ome_need_draws, [0.025, 0.975])]},
    "supply_need_ratio": {"median": float(np.median(coverage_draws)), "ci95": [float(x) for x in np.quantile(coverage_draws, [0.025, 0.975])]},
}
save_json("v7_monte_carlo.json", mc)

# ---------------------------------------------------------------------------
# 8. Regression models, VIF, wild cluster bootstrap, hurdle model
# ---------------------------------------------------------------------------
pos = master[(master["annual_ome_sddd"] > 0) & (master["need_primary"] > 0)].copy()
pos["log_percase"] = np.log(pos["annual_ome_sddd"] / pos["need_primary"])
pos["log_hdi"] = np.log(pos["hdi"])
pos["log_need"] = np.log(pos["need_primary"])
pos["log_pop"] = np.log(pos["population_m"].clip(lower=1))
pos["log_pain_prev"] = np.log(pos["pain_prev_per_100k"].clip(lower=1))
pos["positive"] = 1

models = {}
specs = {
    "hdi_only": "log_percase ~ log_hdi",
    "pain_only": "log_percase ~ log_pain_prev",
    "hdi_pain": "log_percase ~ log_hdi + log_pain_prev",
    "hdi_pain_regionFE": "log_percase ~ log_hdi + log_pain_prev + log_pop + C(region)",
    "offset_equivalent_B": "log_percase ~ log_hdi + C(region)",
    "unconstrained_C": "np.log(annual_ome_sddd) ~ log_hdi + log_need + log_pop + C(region)",
}
for name, formula in specs.items():
    m = smf.ols(formula, data=pos).fit(cov_type="cluster", cov_kwds={"groups": pos["region"]})
    models[name] = m

reg_rows = []
for name, m in models.items():
    for term in ["log_hdi", "log_pain_prev", "log_need", "log_pop"]:
        if term in m.params.index:
            reg_rows.append({
                "model": name, "term": term, "coef": float(m.params[term]),
                "cluster_se": float(m.bse[term]), "p": fmt_p(float(m.pvalues[term])),
                "ci95_low": float(m.conf_int().loc[term, 0]), "ci95_high": float(m.conf_int().loc[term, 1]),
                "r2": float(m.rsquared), "adj_r2": float(m.rsquared_adj),
                "rmse": float(np.sqrt(m.mse_resid)), "n": int(m.nobs),
                "clusters": int(pos["region"].nunique()),
            })
save_csv("v7_regression_models.csv", pd.DataFrame(reg_rows))

# VIF and correlation matrix for unconstrained model C
vif_vars = ["log_hdi", "log_need", "log_pop"]
Xv = sm.add_constant(pos[vif_vars]).to_numpy(dtype=float)
vif = {v: float(variance_inflation_factor(Xv, i + 1)) for i, v in enumerate(vif_vars)}
corr = pos[vif_vars].corr().to_dict()
save_json("v7_vif_correlation.json", {"vif": vif, "correlation_matrix": corr, "n": int(len(pos))})

# Cook's distance and Chad leverage from preferred model B
pref = models["offset_equivalent_B"]
infl = pref.get_influence()
cook = pd.DataFrame({"country": pos["country"].to_numpy(), "iso3": pos["iso3"].to_numpy(),
                     "cooks_d": infl.cooks_distance[0], "leverage": infl.hat_matrix_diag})
save_csv("v7_cooks_distance.csv", cook.sort_values("cooks_d", ascending=False).head(20))
chad = cook[cook["country"].str.contains("Chad", case=False, na=False)].to_dict("records")
save_json("v7_chad_influence.json", chad)

# Wild cluster bootstrap for HDI coefficient in model B (restricted null: no HDI)
y = pos["log_percase"].to_numpy(dtype=float)
X_full = sm.add_constant(pd.get_dummies(pos["region"], drop_first=True, dtype=float).assign(log_hdi=pos["log_hdi"].to_numpy()))
X_restr = sm.add_constant(pd.get_dummies(pos["region"], drop_first=True, dtype=float))
beta_hat = float(np.linalg.lstsq(X_full.to_numpy(), y, rcond=None)[0][X_full.columns.get_loc("log_hdi")])
yhat0 = X_restr.to_numpy() @ np.linalg.lstsq(X_restr.to_numpy(), y, rcond=None)[0]
eps = y - yhat0
clusters = pos["region"].to_numpy()
uniq = np.unique(clusters)
Bw = 5000
wb = np.empty(Bw)
for b in range(Bw):
    w = rng.choice([-1.0, 1.0], size=len(uniq))
    wmap = dict(zip(uniq, w))
    eps_b = eps * np.array([wmap[c] for c in clusters])
    y_b = yhat0 + eps_b
    wb[b] = np.linalg.lstsq(X_full.to_numpy(), y_b, rcond=None)[0][X_full.columns.get_loc("log_hdi")]
p_wild = (1 + np.sum(np.abs(wb) >= abs(beta_hat))) / (Bw + 1)
wild = {
    "model": "log_percase ~ log_hdi + C(region)",
    "beta_hat": beta_hat, "n": int(len(pos)), "clusters": int(len(uniq)),
    "wild_cluster_p": fmt_p(float(p_wild)),
    "wild_distribution_ci95": [float(x) for x in np.quantile(wb, [0.025, 0.975])],
    "draws": Bw, "seed": SEED,
}
save_json("v7_wild_cluster_bootstrap.json", wild)

# Hurdle model: probability of any reported consumption
allm = master.copy()
allm["positive"] = (allm["annual_ome_sddd"] > 0).astype(int)
allm["log_hdi"] = np.log(allm["hdi"])
allm["log_need"] = np.log(allm["need_primary"].clip(lower=1))
logit = smf.glm("positive ~ log_hdi + log_need + C(region)", data=allm, family=sm.families.Binomial()).fit(cov_type="cluster", cov_kwds={"groups": allm["region"]})
ame = float(np.mean(logit.predict(allm.assign(log_hdi=allm["log_hdi"] + 0.1)) - logit.predict(allm)))
pred_rows = []
for hdi in [0.4, 0.6, 0.8]:
    tmp = allm.copy()
    tmp["log_hdi"] = math.log(hdi)
    pred_rows.append({"hdi": hdi, "mean_predicted_report_probability": float(logit.predict(tmp).mean())})
hurdle = {
    "n": int(len(allm)), "n_positive": int(allm["positive"].sum()), "n_zero": int((1 - allm["positive"]).sum()),
    "log_hdi_coef": float(logit.params["log_hdi"]), "log_hdi_p": fmt_p(float(logit.pvalues["log_hdi"])),
    "log_need_coef": float(logit.params["log_need"]), "log_need_p": fmt_p(float(logit.pvalues["log_need"])),
    "ame_log_hdi_plus_0.1": ame,
    "predictions": pred_rows,
    "positive_part_beta_hdi": beta_hat,
}
save_json("v7_hurdle_model.json", hurdle)

# ---------------------------------------------------------------------------
# 9. External validation against DOME SHS cancer estimates (2021)
# ---------------------------------------------------------------------------
shs = pd.read_csv(os.path.join(BASE, "data", "dome", "SHS_1990-2021_FINAL_full.tab"), sep="\t", low_memory=False)
shs21 = shs[shs["year"] == 2021].copy()
shs21["cancer_shs_thousands"] = pd.to_numeric(shs21["h_condition_4"], errors="coerce").fillna(0) + pd.to_numeric(shs21["h_condition_5"], errors="coerce").fillna(0)
shs_country = shs21.groupby("abrev_country")["cancer_shs_thousands"].sum().mul(1000).rename("cancer_shs_2021")
val = master.merge(shs_country, left_on="iso3", right_index=True, how="inner")
rho_val, p_val = rank_corr(val["need_primary"].to_numpy(), val["cancer_shs_2021"].to_numpy())
ratio = float(val["cancer_shs_2021"].sum() / val["need_primary"].sum())
validation = {
    "source": "Harvard Dataverse IAHPC mirror of SHS_1990-2021 FINAL.tab (DOI 10.57687/FK2/NKSJTS); cancer = conditions 4+5, year 2021",
    "n_matched_countries": int(len(val)),
    "global_cancer_shs_2021": float(val["cancer_shs_2021"].sum()),
    "global_primary_need_cases": float(val["need_primary"].sum()),
    "ratio_shs_to_primary_need": ratio,
    "spearman_rho": rho_val, "p": fmt_p(p_val),
    "note": "Magnitude/ranking check only; SHS is a multi-symptom suffering construct and is not a cancer-pain case count.",
    "DOME_percent_SHSNEED_status": "unavailable: primary repository HTTP 500; Harvard mirror contains SHS but no DOME field",
}
save_json("v7_external_validation.json", validation)

# ---------------------------------------------------------------------------
# 10. Additional reporting requested by reviewers
# ---------------------------------------------------------------------------
# Cluster bootstrap CI for HDI coefficient in model B
cluster_names = pos["region"].unique()
bc = 2500
boot_beta = []
for b in range(bc):
    chosen = rng.choice(cluster_names, size=len(cluster_names), replace=True)
    sample = pd.concat([pos[pos["region"] == c] for c in chosen], ignore_index=True)
    try:
        mb = smf.ols("log_percase ~ log_hdi + C(region)", data=sample).fit()
        boot_beta.append(float(mb.params["log_hdi"]))
    except Exception:
        continue
wild["cluster_pairs_bootstrap_ci95"] = [float(x) for x in np.quantile(boot_beta, [0.025, 0.975])]
wild["cluster_pairs_bootstrap_draws"] = len(boot_beta)
save_json("v7_wild_cluster_bootstrap.json", wild)

# Country bootstrap CI for headline HDI-group shares and SNR
bg = 2500
gboot = []
for b in range(bg):
    idx = rng.integers(0, len(master), len(master))
    sample = master.iloc[idx]
    g = group_supply_need(sample, "annual_ome_sddd", "need_primary").set_index("hdi_group")
    for grp in HDI_ORDER:
        gboot.append({
            "hdi_group": grp,
            "need_share": float(g.loc[grp, "need_share"]),
            "supply_share": float(g.loc[grp, "supply_share"]),
            "snr": float(g.loc[grp, "snr"]),
        })
gbdf = pd.DataFrame(gboot)
ci_rows = []
for grp in HDI_ORDER:
    subg = gbdf[gbdf["hdi_group"] == grp]
    for col in ["need_share", "supply_share", "snr"]:
        lo, hi = np.quantile(subg[col].dropna(), [0.025, 0.975])
        ci_rows.append({"hdi_group": grp, "metric": col, "ci95_low": float(lo), "ci95_high": float(hi), "draws": int(len(subg))})
save_csv("v7_group_share_snr_bootstrap_ci.csv", pd.DataFrame(ci_rows))

# ANZCA alternative-factor country ranking and top-10 overlap
alt_factors = dict(factors)
alt_factors["Oxycodone"] = 1.50
alt_factors["Codeine"] = 0.13
alt_ome = sub.copy()
alt_ome["factor_alt"] = alt_ome["substance"].map(alt_factors)
alt_ome["ome_alt"] = alt_ome["sdddpmpd"] * (alt_ome["mg_per_sddd"] / 100.0) * alt_ome["factor_alt"]
alt_country = alt_ome.groupby("country")["ome_alt"].sum().rename("alt_ome_sdddpmpd")
rank = master.merge(alt_country, left_on="incb_name", right_index=True, how="left")
rank["alt_ome_sdddpmpd"] = rank["alt_ome_sdddpmpd"].fillna(0.0)
rank["alt_annual_ome"] = rank["alt_ome_sdddpmpd"] * rank["population_m"] * 365.0
rank["alt_percase"] = rank["alt_annual_ome"] / rank["need_primary"].replace(0, np.nan)
top10_base = rank.nlargest(10, "percase_supply")["country"].tolist()
top10_alt = rank.nlargest(10, "alt_percase")["country"].tolist()
rho_alt, _ = rank_corr(rank["percase_supply"].to_numpy(), rank["alt_percase"].to_numpy())
save_json("v7_anzca_ranking.json", {
    "top10_base": top10_base, "top10_alt": top10_alt,
    "shared": sorted(set(top10_base) & set(top10_alt)),
    "changed": sorted(set(top10_base) ^ set(top10_alt)),
    "spearman_rho": rho_alt,
    "relative_level_change_pct": 100 * (rank["alt_annual_ome"].sum() / rank["annual_ome_sddd"].sum() - 1),
})

# Exploratory policy covariate available in the official SHS repository: GDP per capita
gdp21 = shs21.groupby("abrev_country")["gdp_per_capita"].first().rename("gdp_per_capita_2021")
pol = master.merge(gdp21, left_on="iso3", right_index=True, how="inner")
pol = pol[(pol["annual_ome_sddd"] > 0) & pol["gdp_per_capita_2021"].notna()].copy()
pol["log_percase"] = np.log(pol["annual_ome_sddd"] / pol["need_primary"])
pol["log_hdi"] = np.log(pol["hdi"])
pol["log_gdp"] = np.log(pol["gdp_per_capita_2021"].clip(lower=1))
m0 = smf.ols("log_percase ~ log_hdi + C(region)", data=pol).fit()
m1 = smf.ols("log_percase ~ log_hdi + log_gdp + C(region)", data=pol).fit()
m1_cluster = smf.ols("log_percase ~ log_hdi + log_gdp + C(region)", data=pol).fit(cov_type="cluster", cov_kwds={"groups": pol["region"]})
save_json("v7_policy_covariate_exploratory.json", {
    "covariate": "GDP per capita (2021), SHS repository, exploratory only",
    "n": int(len(pol)),
    "log_gdp_coef": float(m1.params["log_gdp"]),
    "log_gdp_cluster_p": fmt_p(float(m1_cluster.pvalues["log_gdp"])),
    "delta_r2": float(m1.rsquared - m0.rsquared),
    "ATLANTES_2025_status": "country-level indicator file not publicly retrievable at analysis date; not used in statistical models",
})

# ---------------------------------------------------------------------------
# 11. Consolidated summary
# ---------------------------------------------------------------------------
basket_df = pd.read_csv(os.path.join(OUT, "v7_supply_baskets.csv"), encoding="utf-8-sig")
summary = {
    "sample": {
        "matched_countries": int(len(master)),
        "positive_reporters": int((master["annual_ome_sddd"] > 0).sum()),
        "zero_reporters": int((master["reported_zero"] == 1).sum()),
        "regions_positive": int(pos["region"].nunique()),
    },
    "need_primary_cases": float(master["need_primary"].sum()),
    "supply_b0_ome_sddd": float(master["annual_ome_sddd"].sum()),
    "raw_12_substance_sddd": float(master["annual_sddd_sum"].sum()),
    "raw_to_dome_ratio": float(master["annual_sddd_sum"].sum() / master["annual_ome_sddd"].sum()),
    "primary_group_snr": group_supply_need(master, "annual_ome_sddd", "need_primary").to_dict("records"),
    "baskets": basket_df.to_dict("records"),
    "zero_classes": class_summary["by_class"],
    "mc_need_cases_ci95": mc["need_cases"]["ci95"],
    "mc_coverage_ratio_ci95": mc["supply_need_ratio"]["ci95"],
    "external_validation_rho": rho_val,
    "wild_cluster_p": p_wild,
}
save_json("v7_summary.json", summary)
print("V7 ANALYSIS COMPLETE")
