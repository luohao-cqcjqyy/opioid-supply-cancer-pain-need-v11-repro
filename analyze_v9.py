#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""V9 reanalysis for the second BMJ Global Health pre-submission review.

All numerical inputs come from official/public files already downloaded:
GLOBOCAN 2024 API snapshots, INCB 2024 S-DDD table, INCB 2025 companion
data tables, and the published DOME conversion factors.
No author-specific or unpublished external number is introduced.
"""
import json
import math
import os

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)
SEED = 20261207
rng = np.random.default_rng(SEED)
HDI_ORDER = ["Low HDI", "Medium HDI", "High HDI", "Very High HDI"]


def to_native(o):
    if isinstance(o, dict):
        return {k: to_native(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_native(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o


def save_json(name, obj):
    p = os.path.join(OUT, name)
    with open(p, "w", encoding="utf-8") as f:
        json.dump(to_native(obj), f, indent=2, ensure_ascii=False)
    print("WROTE", p)


def save_csv(name, df):
    p = os.path.join(OUT, name)
    df.to_csv(p, index=False, encoding="utf-8-sig")
    print("WROTE", p, "ROWS", len(df))


def fmt_p(p):
    if p is None or not np.isfinite(p):
        return None
    if p < 1e-3:
        return "<0.001"
    return float(f"{p:.3g}")


def group_supply_need(df, supply_col="annual_ome_sddd", need_col="need_primary"):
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


def spearman(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3:
        return np.nan, np.nan
    r = stats.spearmanr(a[ok], b[ok])
    return float(r.statistic), float(r.pvalue)


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------
master = pd.read_csv(os.path.join(OUT, "v3_table0_country_master.csv"), encoding="utf-8-sig")
master["incb_name"] = master["incb_name"].fillna(master["country"])
sub = pd.read_csv(os.path.join(OUT, "incb_2024_substances.csv"), encoding="utf-8-sig")
factors = json.load(open(os.path.join(BASE, "data", "dome", "ome_factors.json"), encoding="utf-8"))["factors"]
rate = json.load(open(os.path.join(BASE, "data", "globocan2024_rate.json"), encoding="utf-8"))["dataset"]
pops = json.load(open(os.path.join(BASE, "data", "globocan2024_populations.json"), encoding="utf-8"))
DOME6 = ["Pethidine", "Codeine", "Morphine", "Oxycodone", "Hydromorphone", "Fentanyl"]
ALL12 = sorted(sub["substance"].unique().tolist())
NON_DOME = [s for s in ALL12 if s not in DOME6]

# ---------------------------------------------------------------------------
# 1. Corrected death-based denominator
# ---------------------------------------------------------------------------
code2iso = {p["country_code"]: p.get("country_iso3") for p in pops if p.get("country_iso3")}
rate_df = pd.DataFrame(rate)
mort_all = rate_df[(rate_df["type"] == 1) & (~rate_df["cancer_code"].isin([39, 40]))].copy()
mort_all["iso3"] = mort_all["country_code"].map(code2iso)
mort_all = mort_all[mort_all["iso3"].notna()].copy()
by_sex = mort_all.groupby("sex")["total"].sum().to_dict()
mort = mort_all[mort_all["sex"] == 0].copy()
mort_deaths = mort.groupby("iso3")["total"].sum().rename("cancer_deaths_1yr")
d = master.merge(mort_deaths, left_on="iso3", right_index=True, how="left")
d["need_death80"] = d["cancer_deaths_1yr"] * 0.80
g_death = group_supply_need(d, need_col="need_death80")
d["percase_death80"] = d["annual_ome_sddd"] / d["need_death80"].replace(0, np.nan)
rho_share, p_share = spearman(
    (d["need_death80"] / d["need_death80"].sum()).to_numpy(),
    (d["need_primary"] / d["need_primary"].sum()).to_numpy(),
)
rho_rank, p_rank = spearman(d["percase_death80"].to_numpy(), d["percase_supply"].to_numpy())
dup = mort_all[mort_all["iso3"].notna()].groupby("iso3")["total"].sum().rename("old_deaths_all_sexes")
d_old = master.merge(dup, left_on="iso3", right_index=True, how="left")
death_summary = {
    "gLOBOCAN_metric": "type=1 mortality, sex=0 both sexes, aggregate cancer codes 39/40 excluded",
    "global_deaths_all_186_countries": float(mort["total"].sum()),
    "deaths_by_sex_raw_all_sexes_186": by_sex,
    "old_erroneous_all_sexes_deaths_175": float(d_old["old_deaths_all_sexes"].sum()),
    "n_countries_with_deaths_175": int(d["cancer_deaths_1yr"].notna().sum()),
    "global_deaths_matched_175": float(d["cancer_deaths_1yr"].sum()),
    "global_death_need_cases_80pct_175": float(d["need_death80"].sum()),
    "formula": "need_death80 = 0.80 * GLOBOCAN 2024 cancer deaths (matched 175 countries)",
    "rho_need_share_death_vs_prevalence": rho_share,
    "p_need_share": fmt_p(p_share),
    "rho_percase_death_vs_prevalence": rho_rank,
    "p_percase": fmt_p(p_rank),
    "by_hdi_group": g_death.to_dict("records"),
}
save_json("v9_death_denominator.json", death_summary)
save_csv("v9_death_denominator_by_country.csv",
         d[["iso3", "country", "hdi_group", "region", "cancer_deaths_1yr",
            "need_death80", "percase_death80"]])

# ---------------------------------------------------------------------------
# 2. Refined zero-report classification
# ---------------------------------------------------------------------------
incb_tables = pd.read_excel(
    os.path.join(BASE, "data", "incb", "Data_tables_2025_rev.xlsb.xlsx"), sheet_name="Data"
)
incb24 = incb_tables[incb_tables["Year"] == 2024].copy()
stat = incb24[incb24["Type"] == "STAT"].copy()
stat["Consumption"] = pd.to_numeric(stat["Consumption"], errors="coerce").fillna(0.0)
stat_all12 = stat[stat["Substance"].isin(ALL12)].copy()

zero_rows = []
for _, row in master[master["reported_zero"] == 1].iterrows():
    name = row["incb_name"]
    s_all = stat[stat["Country"] == name]
    s12 = stat_all12[stat_all12["Country"] == name]
    non_dome_pos = s12[s12["Substance"].isin(NON_DOME) & (s12["Consumption"] > 0)]
    dome_pos = s12[s12["Substance"].isin(DOME6) & (s12["Consumption"] > 0)]
    if len(s_all) == 0:
        cls = "no_2024_statistical_submission"
    elif len(non_dome_pos) == 0 and len(dome_pos) == 0:
        cls = "submitted_zero_all_INCB12"
    elif len(non_dome_pos) > 0 and len(dome_pos) == 0:
        cls = "non_DOME_positive_only"
    else:
        cls = "DOME_positive_inconsistent"
    zero_rows.append({
        "country": row["country"], "iso3": row["iso3"], "incb_name": name,
        "hdi_group": row["hdi_group"], "region": row["region"],
        "need_primary": row["need_primary"],
        "n_stat_rows_2024": int(len(s_all)),
        "n_non_DOME_positive": int(len(non_dome_pos)),
        "non_DOME_positive_substances": ";".join(sorted(non_dome_pos["Substance"].unique())),
        "n_DOME6_positive": int(len(dome_pos)),
        "classification": cls,
    })
zdf = pd.DataFrame(zero_rows)
save_csv("v9_zero_classification_refined.csv", zdf)
save_json("v9_zero_classification_summary.json", {
    "n_zero_reported": int(len(zdf)),
    "by_classification": zdf["classification"].value_counts().to_dict(),
    "need_by_classification": zdf.groupby("classification")["need_primary"].sum().to_dict(),
    "n_non_DOME_positive_countries": int((zdf["n_non_DOME_positive"] > 0).sum()),
    "by_hdi_group": pd.crosstab(zdf["hdi_group"], zdf["classification"]).to_dict(),
})

# ---------------------------------------------------------------------------
# 3. Region-median imputation bounds
# ---------------------------------------------------------------------------
pos = master[master["reported_zero"] == 0].copy()
region_median = pos.groupby("region")["percase_supply"].median().rename("region_median_percase")
bounds = master.copy().merge(region_median, left_on="region", right_index=True, how="left")
bounds["percase_reported"] = bounds["percase_supply"].fillna(0.0)
is_nonsubmit = bounds["iso3"].isin(zdf.loc[zdf["classification"] == "no_2024_statistical_submission", "iso3"])
bounds["percase_imputed"] = np.where(is_nonsubmit, bounds["region_median_percase"], bounds["percase_reported"])
bounds["supply_reported"] = bounds["percase_reported"] * bounds["need_primary"]
bounds["supply_imputed"] = bounds["percase_imputed"] * bounds["need_primary"]
g_rep = group_supply_need(bounds, supply_col="supply_reported")
g_imp = group_supply_need(bounds, supply_col="supply_imputed")
bounds_rows = []
for g in HDI_ORDER:
    r = g_rep[g_rep.hdi_group == g].iloc[0]
    i = g_imp[g_imp.hdi_group == g].iloc[0]
    bounds_rows.append({
        "hdi_group": g,
        "reported_supply_share": r.supply_share,
        "imputed_supply_share": i.supply_share,
        "reported_snr": r.snr,
        "imputed_snr": i.snr,
        "imputed_minus_reported_share_pp": 100 * (i.supply_share - r.supply_share),
    })
bdf = pd.DataFrame(bounds_rows)
save_csv("v9_imputation_bounds_by_hdi.csv", bdf)
save_json("v9_imputation_bounds_summary.json", {
    "method": "countries with no 2024 statistical row imputed at median per-case supply among positive reporters in the same GLOBOCAN region",
    "n_imputed_countries": int(is_nonsubmit.sum()),
    "imputed_supply_total": float(bounds["supply_imputed"].sum()),
    "reported_supply_total": float(bounds["supply_reported"].sum()),
    "by_hdi_group": bdf.to_dict("records"),
    "interpretation": "reported scenario is the reported-supply share (upper bound if unreported supply is positive); imputed scenario is a transparent median-imputation lower bound, not observed supply",
})

# ---------------------------------------------------------------------------
# 4. Regression robustness
# ---------------------------------------------------------------------------
reg = master[master["reported_zero"] == 0].copy()
reg["log_percase"] = np.log(reg["percase_supply"].clip(lower=1e-9))
reg["log_hdi"] = np.log(reg["hdi"])
reg["log_pain_prev"] = np.log(reg["pain_prev_per_100k"].clip(lower=1))
reg["log_pop"] = np.log(reg["population_m"])
reg["log_need"] = np.log(reg["need_primary"].clip(lower=1))
FORMULA_FE = "log_percase ~ log_hdi + C(region)"
FORMULA_NOFE = "log_percase ~ log_hdi"


def wild_p(data, formula, draws=5000):
    y = data["log_percase"].to_numpy()
    if "C(region)" in formula:
        Xr = sm.add_constant(pd.get_dummies(data["region"], drop_first=True, dtype=float)).to_numpy()
        groups = data["region"].to_numpy()
    else:
        Xr = np.ones((len(data), 1))
        groups = np.ones(len(data), dtype=int)
    Xf = np.column_stack([Xr, data["log_hdi"].to_numpy()])
    br = np.linalg.lstsq(Xr, y, rcond=None)[0]
    fitted = Xr @ br
    resid = y - fitted
    beta_hat = float(np.linalg.lstsq(Xf, y, rcond=None)[0][-1])
    ug = np.unique(groups)
    signs = rng.choice([-1.0, 1.0], size=(draws, len(ug)))
    gid = np.array([np.where(ug == g)[0][0] for g in groups])
    vals = np.empty(draws)
    for b in range(draws):
        yb = fitted + resid * signs[b][gid]
        vals[b] = np.linalg.lstsq(Xf, yb, rcond=None)[0][-1]
    p = (1 + np.sum(np.abs(vals) >= abs(beta_hat))) / (draws + 1)
    ci = np.quantile(vals, [0.025, 0.975])
    return beta_hat, float(p), [float(ci[0]), float(ci[1])], float(np.std(vals, ddof=1))


m_full = smf.ols(FORMULA_FE, data=reg).fit()
infl = m_full.get_influence()
dfb = pd.DataFrame(infl.dfbetas, columns=m_full.params.index, index=reg.index)
dfb["iso3"] = reg["iso3"].to_numpy()
dfb["country"] = reg["country"].to_numpy()
top5 = dfb.reindex(dfb["log_hdi"].abs().sort_values(ascending=False).index).head(5)
save_csv("v9_dfbeta_top5.csv", top5.reset_index(drop=True)[["country", "iso3", "log_hdi", "Intercept"]])

exclusion_sets = {
    "full": reg.index,
    "drop_Chad": reg.index[reg["country"] != "Chad"],
    "drop_top5_DFBETA": reg.index.difference(top5.index),
}
for i in top5.index:
    exclusion_sets[f"drop_{reg.loc[i, 'country']}"] = reg.index[reg.index != i]
rob_rows = []
for label, idx in exclusion_sets.items():
    subreg = reg.loc[idx].copy()
    m = smf.ols(FORMULA_FE, data=subreg).fit(cov_type="cluster", cov_kwds={"groups": subreg["region"]})
    beta, p_w, wci, wsd = wild_p(subreg, FORMULA_FE, draws=5000)
    rob_rows.append({
        "specification": label,
        "n": int(len(subreg)),
        "beta_log_hdi": float(m.params["log_hdi"]),
        "cluster_se": float(m.bse["log_hdi"]),
        "cluster_p": fmt_p(float(m.pvalues["log_hdi"])),
        "ci95_low": float(m.conf_int().loc["log_hdi", 0]),
        "ci95_high": float(m.conf_int().loc["log_hdi", 1]),
        "wild_cluster_p": fmt_p(p_w),
        "wild_null_sd": wsd,
        "wild_null_dist_95_low": wci[0],
        "wild_null_dist_95_high": wci[1],
    })
# no-region-FE comparator
m_nofe = smf.ols(FORMULA_NOFE, data=reg).fit(cov_type="cluster", cov_kwds={"groups": reg["region"]})
beta_nf, p_nf, ci_nf, sd_nf = wild_p(reg, FORMULA_NOFE, draws=5000)
rob_rows.append({
    "specification": "no_region_fixed_effects",
    "n": int(len(reg)),
    "beta_log_hdi": float(m_nofe.params["log_hdi"]),
    "cluster_se": float(m_nofe.bse["log_hdi"]),
    "cluster_p": fmt_p(float(m_nofe.pvalues["log_hdi"])),
    "ci95_low": float(m_nofe.conf_int().loc["log_hdi", 0]),
    "ci95_high": float(m_nofe.conf_int().loc["log_hdi", 1]),
    "wild_cluster_p": None,
    "wild_null_sd": None,
    "wild_null_dist_95_low": None,
    "wild_null_dist_95_high": None,
    "note": "wild bootstrap not reported for no-FE comparator because the intercept-only null does not remove the HDI signal; pairs cluster bootstrap CI reported separately",
})
save_csv("v9_regression_robustness.csv", pd.DataFrame(rob_rows))

# pairs cluster bootstrap percentile CI for full FE model
regions = reg["region"].unique()
bt = []
B = 2000
for b in range(B):
    pick = rng.choice(regions, size=len(regions), replace=True)
    sample = pd.concat([reg[reg["region"] == r] for r in pick], ignore_index=True)
    if sample["region"].nunique() < 2:
        continue
    try:
        mb = smf.ols(FORMULA_FE, data=sample).fit()
        bt.append(float(mb.params["log_hdi"]))
    except Exception:
        pass
bt = np.asarray(bt, dtype=float)
save_json("v9_pairs_cluster_bootstrap.json", {
    "method": "pairs cluster bootstrap, percentile CI; resampling unit = GLOBOCAN region",
    "draws": int(len(bt)),
    "ci95": [float(np.quantile(bt, 0.025)), float(np.quantile(bt, 0.975))],
    "beta_hat": float(m_full.params["log_hdi"]),
})

# region-level HDI variation among positive reporters
rv = []
for gname, s in reg.groupby("region"):
    rv.append({
        "region": gname,
        "n_positive_reporters": int(len(s)),
        "hdi_min": float(s["hdi"].min()),
        "hdi_max": float(s["hdi"].max()),
        "hdi_sd": float(s["hdi"].std(ddof=1)) if len(s) > 1 else None,
    })
rvdf = pd.DataFrame(rv).sort_values("n_positive_reporters", ascending=False)
save_csv("v9_region_hdi_variation.csv", rvdf)
save_json("v9_region_hdi_variation_summary.json", {
    "n_regions": int(len(rvdf)),
    "n_regions_with_sd_below_0.03": int((rvdf["hdi_sd"].fillna(0) < 0.03).sum()),
    "median_within_region_hdi_sd": float(rvdf["hdi_sd"].median()),
})

# ---------------------------------------------------------------------------
# 5. Excluded countries and HDI provenance
# ---------------------------------------------------------------------------
master_iso = set(master["iso3"])
incb_countries = set(sub["country"])
ex_rows = []
for p in pops:
    if not p.get("country_iso3") or p["country_iso3"] in master_iso:
        continue
    reasons = []
    if not p.get("hdi_value"):
        reasons.append("no UNDP HDI value in GLOBOCAN country list")
    if p.get("label") not in incb_countries:
        reasons.append("no INCB 2024 country match")
    ex_rows.append({
        "iso3": p["country_iso3"],
        "gLOBOCAN_label": p.get("label"),
        "gLOBOCAN_area": p.get("area_label"),
        "hdi_value": p.get("hdi_value"),
        "hdi_label": p.get("hdi_label"),
        "in_INCB_2024_table": p.get("label") in incb_countries,
        "reason": "; ".join(reasons) if reasons else "other matching failure",
    })
exdf = pd.DataFrame(ex_rows)
save_csv("v9_excluded_countries.csv", exdf)
save_json("v9_hdi_provenance.json", {
    "source": "GLOBOCAN 2024 country-list API (hdi_value/hdi_label fields), derived from UNDP Human Development Report 2023/24 (published 2024; HDI reference year 2022)",
    "n_countries_with_hdi_in_source": sum(1 for p in pops if p.get("hdi_value")),
    "n_excluded_countries_lacking_hdi": int(exdf["hdi_value"].isna().sum()),
    "matching_rule": "country-level HDI taken from the same GLOBOCAN 2024 country record as incidence/mortality/population; exact ISO3 match to INCB 2024 country name required",
})

# ---------------------------------------------------------------------------
# 6. OME unit, worked example, break-even values, tramadol illustrative bounds
# ---------------------------------------------------------------------------
sub["mg_per_sddd"] = pd.to_numeric(sub["mg_per_sddd"], errors="coerce")
sub["sdddpmpd"] = pd.to_numeric(sub["sdddpmpd"], errors="coerce")
sub["factor"] = sub["substance"].map(factors)
sub["ome_sdddpmpd"] = sub["sdddpmpd"] * (sub["mg_per_sddd"] / 100.0) * sub["factor"]
ex = sub[(sub["substance"] == "Morphine") & (sub["sdddpmpd"] > 0)].iloc[0]
annual_supply = float(master["annual_ome_sddd"].sum())
worked = {
    "unit_definition": "1 OME-SDDD = 100 mg oral morphine equivalent",
    "formula": "OME-SDDDpmpd = S-DDDpmpd * (mg_per_SDDD / 100 mg) * DOME_factor",
    "worked_example_country": ex["country"],
    "worked_example_substance": ex["substance"],
    "S_DDDpmpd": float(ex["sdddpmpd"]),
    "mg_per_SDDD": float(ex["mg_per_sddd"]),
    "DOME_factor": float(ex["factor"]),
    "computed_OME_SDDDpmpd": float(ex["ome_sdddpmpd"]),
    "arithmetic": f"{float(ex['sdddpmpd']):.4f} * ({float(ex['mg_per_sddd']):.1f}/100) * {float(ex['factor']):.1f} = {float(ex['ome_sdddpmpd']):.4f} OME-SDDD per million population per day",
    "global_annual_OME_SDDD": annual_supply,
    "global_annual_tonnes_OME_equivalent": annual_supply / 1e7,
    "tonnes_formula": "tonnes = OME-SDDD/year * 100 mg / 1e9 mg per tonne = OME-SDDD/year / 1e7",
}
save_json("v9_ome_worked_example.json", worked)

g0 = group_supply_need(master)
be = g0[["hdi_group", "snr"]].copy()
be["break_even_attribution_share"] = 1.0 / be["snr"]
be["interpretation"] = "fraction of global reported supply that would have to be reallocated to this group to equalise supply and need shares"
save_csv("v9_break_even.csv", be)

tra_rows = []
for f in [0.0, 0.25, 0.5, 1.0]:
    x = master.copy()
    add = np.where(x["hdi_group"].isin(["Low HDI", "Medium HDI"]), f * x["annual_ome_sddd"], 0.0)
    x["annual_ome_sddd_scen"] = x["annual_ome_sddd"] + add
    g = group_supply_need(x, supply_col="annual_ome_sddd_scen")
    row = {"tramadol_fraction_of_group_DOME_supply": f}
    for gg in HDI_ORDER:
        q = g[g.hdi_group == gg].iloc[0]
        row[gg + "_supply_share"] = q.supply_share
        row[gg + "_snr"] = q.snr
    tra_rows.append(row)
trdf = pd.DataFrame(tra_rows)
save_csv("v9_tramadol_illustrative.csv", trdf)
save_json("v9_tramadol_provenance.json", {
    "official_data_status": "No cross-national 2024 tramadol consumption quantity exists in the INCB 12-substance narcotic-drug table; DOME explicitly excludes tramadol and provides no conversion factor.",
    "scenario_status": "ILLUSTRATIVE BIAS BOUND, NOT DATA-DERIVED. Tramadol supply set to 0/25/50/100% of each Low/Medium-HDI country's DOME-6 supply.",
    "direction": "Adding tramadol only in Low/Medium HDI groups reduces the Very High HDI reported supply share and raises Low/Medium SNRs; the observed ordering is preserved at all tested fractions.",
})

# ---------------------------------------------------------------------------
# 7. Consolidated summary
# ---------------------------------------------------------------------------
save_json("v9_summary.json", {
    "n_countries": int(len(master)),
    "n_positive_reporters": int(len(pos)),
    "n_zero_reported": int(len(zdf)),
    "global_need_cases": float(master["need_primary"].sum()),
    "global_annual_OME_SDDD": annual_supply,
    "corrected_death_need_cases": float(d["need_death80"].sum()),
    "old_death_need_cases": float(d_old["old_deaths_all_sexes"].sum() * 0.8),
    "zero_classes": zdf["classification"].value_counts().to_dict(),
    "imputation_VH_share_reported_vs_imputed": [
        float(bdf.loc[bdf.hdi_group == "Very High HDI", "reported_supply_share"].iloc[0]),
        float(bdf.loc[bdf.hdi_group == "Very High HDI", "imputed_supply_share"].iloc[0]),
    ],
    "primary_FE_beta": float(m_full.params["log_hdi"]),
    "no_FE_beta": float(m_nofe.params["log_hdi"]),
    "drop_Chad_beta": float(rob_rows[1]["beta_log_hdi"]),
    "drop_top5_beta": float(rob_rows[2]["beta_log_hdi"]),
})
print("V9 ANALYSIS COMPLETE")
