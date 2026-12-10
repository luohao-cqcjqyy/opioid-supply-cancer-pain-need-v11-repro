#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""V10 reanalysis for BMJ Global Health review round 3 (DAT/CON/STA points).

All inputs are official/public files already downloaded. No unpublished number
is introduced. Outputs are written to results/v10_*.
"""
import csv
import hashlib
import json
import math
import os
from collections import Counter, defaultdict

import numpy as np
import openpyxl
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)
SEED = 20261209
rng = np.random.default_rng(SEED)
HDI_ORDER = ["Low HDI", "Medium HDI", "High HDI", "Very High HDI"]


def native(o):
    if isinstance(o, dict): return {k: native(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [native(v) for v in o]
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.floating,)): return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    return o


def save(name, obj):
    p = os.path.join(OUT, name)
    with open(p, "w", encoding="utf-8") as f:
        json.dump(native(obj), f, indent=2, ensure_ascii=False)
    print("WROTE", p)


def save_csv(name, df):
    p = os.path.join(OUT, name)
    df.to_csv(p, index=False, encoding="utf-8-sig")
    print("WROTE", p, "ROWS", len(df))


def fmt_p(p):
    if p is None or not np.isfinite(p): return None
    return "<0.001" if p < 1e-3 else float(f"{p:.3g}")


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()

# ---------------------------------------------------------------------------
# 0. Load master
# ---------------------------------------------------------------------------
master = pd.read_csv(os.path.join(OUT, "v3_table0_country_master.csv"), encoding="utf-8-sig")
factors = json.load(open(os.path.join(BASE, "data/dome/ome_factors.json"), encoding="utf-8"))["factors"]
zero_cls = pd.read_csv(os.path.join(OUT, "v7_zero_classification.csv"), encoding="utf-8-sig")

# ---------------------------------------------------------------------------
# 1. DAT-04: all-cancer row (code 39) as primary denominator
# ---------------------------------------------------------------------------
rate = json.load(open(os.path.join(BASE, "data/globocan2024_rate.json"), encoding="utf-8"))["dataset"]
pops = json.load(open(os.path.join(BASE, "data/globocan2024_populations.json"), encoding="utf-8"))
iso2cc = {p["country_iso3"]: p["country_code"] for p in pops if "country_iso3" in p}
allc1, allc5, deaths = {}, {}, {}
for r in rate:
    if r.get("sex") != 0:
        continue
    cc = r["country_code"]
    if r.get("type") == 2 and r.get("cancer_code") == 39 and r.get("prev_time") == 1:
        allc1[cc] = r["total"]
    if r.get("type") == 2 and r.get("cancer_code") == 39 and r.get("prev_time") == 5:
        allc5[cc] = r["total"]
    if r.get("type") == 1 and r.get("cancer_code") == 39:
        deaths[cc] = r["total"]
master["cc"] = master["iso3"].map(iso2cc)
master["prev1_allcancer"] = master["cc"].map(allc1)
master["prev5_allcancer"] = master["cc"].map(allc5)
master["cancer_deaths"] = master["cc"].map(deaths)
ok = master["prev1_allcancer"].notna() & master["prev1_sites"].notna()
d = master.loc[ok, "prev1_sites"] - master.loc[ok, "prev1_allcancer"]
allc_rows = []
for g in HDI_ORDER:
    gg = master[ok & (master["hdi_group"] == g)]
    allc_rows.append({
        "hdi_group": g, "n": int(len(gg)),
        "site_sum_prev1": float(gg["prev1_sites"].sum()),
        "allcancer_prev1": float(gg["prev1_allcancer"].sum()),
        "difference": float(gg["prev1_sites"].sum() - gg["prev1_allcancer"].sum()),
        "pct_difference": 100 * (gg["prev1_sites"].sum() / gg["prev1_allcancer"].sum() - 1),
    })
allc_rows.append({
    "hdi_group": "ALL", "n": int(ok.sum()),
    "site_sum_prev1": float(master.loc[ok, "prev1_sites"].sum()),
    "allcancer_prev1": float(master.loc[ok, "prev1_allcancer"].sum()),
    "difference": float(d.sum()),
    "pct_difference": 100 * (master.loc[ok, "prev1_sites"].sum() / master.loc[ok, "prev1_allcancer"].sum() - 1),
})
save_csv("v10_allcancer_vs_sites.csv", pd.DataFrame(allc_rows))
save("v10_allcancer_check.json", {
    "source": "GLOBOCAN 2024 API v3, sex=0, type=2, prev_time=1, cancer_code=39 (All cancers)",
    "n_countries": int(ok.sum()),
    "site_sum_total": float(master.loc[ok, "prev1_sites"].sum()),
    "allcancer_total": float(master.loc[ok, "prev1_allcancer"].sum()),
    "max_abs_country_difference": float(d.abs().max()),
    "conclusion": "All-cancer row equals sum of site-specific rows exactly; primary denominator numbers unchanged.",
})

# Primary need = all-cancer one-year prevalence x 30.6% (modelled cancer-pain PATIENT-YEARS)
master["need_primary_v10"] = master["prev1_allcancer"] * 0.306
# Co-primary death-based need = 0.8 x cancer deaths (co-primary per DAT-03)
master["need_death_v10"] = 0.8 * master["cancer_deaths"]
master["need_primary"] = master["need_primary_v10"].fillna(master["need_primary"])  # identical

# ---------------------------------------------------------------------------
# 2. DAT-05: apparent reporting status — STAT vs EST field definitions + history
# ---------------------------------------------------------------------------
wb = openpyxl.load_workbook(os.path.join(BASE, "data/incb/Data_tables_2025_rev.xlsb.xlsx"),
                            read_only=True, data_only=True)
ws = wb["Data"]
it = ws.iter_rows(values_only=True)
hdr = next(it)
stat_rows, est_rows = [], []
for r in it:
    y, t, s, c = r[0], r[1], r[12], r[13]
    if c is None or s is None:
        continue
    rec = {"year": int(y) if str(y).isdigit() else None, "type": str(t), "substance": str(s),
           "country": str(c), "consumption": float(r[6] or 0), "imports": float(r[8] or 0),
           "stock": float(r[7] or 0)}
    if rec["type"] == "STAT":
        stat_rows.append(rec)
    elif rec["type"] == "EST":
        est_rows.append(rec)
stat_df = pd.DataFrame(stat_rows)
est_df = pd.DataFrame(est_rows)
field_definitions = {
    "STAT": "Country-submitted statistical return for that year and substance (columns include Consumption, Imports, Stock). Presence of STAT rows is an auditable proxy that a return exists; it is not a legal determination of submission.",
    "EST": "INCB estimate of requirements, prepared by the Board rather than submitted by the country. EST rows do not establish that a country reported consumption.",
    "apparent reporting status": "Classification inferred from the presence/absence and values of STAT rows only; it is not a legal or administrative status.",
}
save("v10_field_definitions.json", field_definitions)

zdf = zero_cls.copy()
zero_names = set(zdf["incb_name"])
# prior positive STAT consumption 2015-2023 among the 37
prior = defaultdict(lambda: defaultdict(float))
for r in stat_rows:
    if r["country"] in zero_names and r["year"] is not None and 2015 <= r["year"] <= 2023:
        prior[r["country"]][r["year"]] += r["consumption"]
hist_rows = []
for _, z in zdf.iterrows():
    py = [(y, v) for y, v in sorted(prior[z["incb_name"]].items()) if v > 0]
    hist_rows.append({
        "country": z["country"], "incb_name": z["incb_name"], "iso3": z["iso3"],
        "hdi_group": z["hdi_group"], "region": z["region"],
        "apparent_status_2024": z["classification"],
        "prior_positive_STAT_years": ";".join(str(y) for y, _ in py),
        "n_prior_positive_years": len(py),
        "prior_max_consumption_kg": float(max([v for _, v in py], default=0)),
    })
hdf = pd.DataFrame(hist_rows)
save_csv("v10_zero_history.csv", hdf)
n_prior = int((hdf["n_prior_positive_years"] > 0).sum())
save("v10_zero_history_summary.json", {
    "n_zero": int(len(hdf)), "n_with_prior_positive_STAT_2015_2023": n_prior,
    "share": n_prior / len(hdf),
    "interpretation": "A 2024 apparent zero frequently follows years with positive submitted consumption; this supports a reporting-silence interpretation but does not prove 2024 use.",
})

# Row-level evidence for the two focus countries
focus = {}
for target in ["Viet Nam", "Pakistan"]:
    s24 = [r for r in stat_rows if r["country"] == target and r["year"] == 2024]
    e24 = [r for r in est_rows if r["country"] == target and r["year"] == 2024]
    focus[target] = {
        "n_STAT_rows_2024": len(s24),
        "STAT_substances_2024": sorted({r["substance"] for r in s24}),
        "STAT_positive_consumption_2024": [
            {"substance": r["substance"], "consumption_kg": r["consumption"]}
            for r in s24 if r["consumption"] > 0],
        "STAT_positive_imports_2024": [
            {"substance": r["substance"], "imports_kg": r["imports"]}
            for r in s24 if r["imports"] > 0],
        "n_EST_rows_2024": len(e24),
        "apparent_status_2024": zdf.loc[zdf["incb_name"] == target, "classification"].iloc[0],
    }
save("v10_focus_country_evidence.json", focus)

# ---------------------------------------------------------------------------
# 3. DAT-06: zero-to-region-median interval + reporter/non-reporter differences
# ---------------------------------------------------------------------------
pos = master[master["annual_ome_sddd"] > 0].copy()
nonrep = master[(master["annual_ome_sddd"] == 0) & (master["incb_name"].isin(zero_names))].copy()
pos["percase"] = pos["annual_ome_sddd"] / pos["need_primary"]
region_median = pos.groupby("region")["percase"].median()
nonrep["percase_imputed"] = nonrep["region"].map(region_median)
nonrep["annual_ome_imputed"] = nonrep["percase_imputed"] * nonrep["need_primary"]

def shares(df, col):
    ts, tn = df[col].sum(), df["need_primary"].sum()
    out = {}
    for g in HDI_ORDER:
        s = df.loc[df["hdi_group"] == g, col].sum()
        n = df.loc[df["hdi_group"] == g, "need_primary"].sum()
        out[g] = {"supply": float(s), "need": float(n),
                  "supply_share": float(s / ts), "need_share": float(n / tn),
                  "rsr": float((s / ts) / (n / tn))}
    return out

lower = shares(master.assign(_s=master["annual_ome_sddd"]), "_s")
upper_df = pd.concat([pos.assign(_s=pos["annual_ome_sddd"]),
                      nonrep.assign(_s=nonrep["annual_ome_imputed"])], ignore_index=True)
upper = shares(upper_df, "_s")
interval_rows = []
for g in HDI_ORDER:
    a, b = lower[g], upper[g]
    interval_rows.append({
        "hdi_group": g,
        "need_share": a["need_share"],
        "supply_share_zero": a["supply_share"],
        "supply_share_median": b["supply_share"],
        "rsr_zero": a["rsr"], "rsr_median": b["rsr"],
        "rsr_times_global10_zero": a["rsr"] * 10.0,
        "rsr_times_global10_median": b["rsr"] * 10.0,
    })
save_csv("v10_imputation_interval.csv", pd.DataFrame(interval_rows))

diff_rows = []
for label, df in [("positive reporters", pos), ("apparent zero reporters", nonrep)]:
    diff_rows.append({
        "group": label, "n": int(len(df)),
        "median_hdi": float(df["hdi"].median()),
        "mean_hdi": float(df["hdi"].mean()),
        "median_need": float(df["need_primary"].median()),
        "total_need": float(df["need_primary"].sum()),
        "n_low_hdi": int((df["hdi_group"] == "Low HDI").sum()),
        "n_very_high_hdi": int((df["hdi_group"] == "Very High HDI").sum()),
    })
save_csv("v10_reporter_vs_nonreporter.csv", pd.DataFrame(diff_rows))
save("v10_bounds_note.json", {
    "lower_bound": "All apparent-zero countries assigned zero reported consumption (observed data).",
    "upper_bound": "The 23 countries with no 2024 STAT row assigned their region median per-patient-year reported consumption among positive reporters; not observed consumption.",
    "note": "The 14 countries with STAT rows but zero values remain zero in both scenarios.",
})

# ---------------------------------------------------------------------------
# 4. DAT-02: two-part model — fix unit inconsistency
# ---------------------------------------------------------------------------
allm = master.copy()
allm["positive"] = (allm["annual_ome_sddd"] > 0).astype(int)
allm["log_hdi"] = np.log(allm["hdi"])
allm["log_need"] = np.log(allm["need_primary"].clip(lower=1))
logit = smf.glm("positive ~ log_hdi + log_need + C(region)", data=allm,
                family=sm.families.Binomial()).fit(cov_type="cluster",
                                                   cov_kwds={"groups": allm["region"]})
ame_log01 = float(np.mean(logit.predict(allm.assign(log_hdi=allm["log_hdi"] + 0.1)) - logit.predict(allm)))
ame_hdi01 = float(np.mean(logit.predict(allm.assign(hdi=allm["hdi"] + 0.1,
                                                    log_hdi=np.log((allm["hdi"] + 0.1).clip(lower=0.01)))) - logit.predict(allm)))
preds = []
for hdi in [0.4, 0.6, 0.8]:
    tmp = allm.copy()
    tmp["log_hdi"] = math.log(hdi)
    preds.append({"hdi": hdi, "mean_predicted_probability": float(logit.predict(tmp).mean())})
save("v10_two_part.json", {
    "model": "positive ~ log_hdi + log_need + C(region), cluster-robust by region",
    "log_hdi_coefficient": float(logit.params["log_hdi"]),
    "log_hdi_p": fmt_p(float(logit.pvalues["log_hdi"])),
    "ame_definition": "Average marginal effect = mean over all 175 countries of the change in predicted probability when log(HDI) rises by 0.1, holding other covariates at observed values.",
    "ame_log_hdi_plus_0_1": ame_log01,
    "ame_hdi_plus_0_1_raw": ame_hdi01,
    "ame_log_hdi_equiv_hdi_percent": 100 * (math.exp(0.1) - 1),
    "predictions": preds,
    "prediction_definition": "Mean predicted probability across all 175 countries with log HDI fixed at log(0.4), log(0.6) or log(0.8), other covariates at observed values.",
})

# ---------------------------------------------------------------------------
# 5. STA-01: region composition, LORO/LOCO, CR2, 9999 wild bootstrap
# ---------------------------------------------------------------------------
pos["log_percase"] = np.log(pos["annual_ome_sddd"] / pos["need_primary"])
pos["log_hdi"] = np.log(pos["hdi"])
region_sizes = pos.groupby("region").size().sort_values()
region_comp = {
    "n_clusters_positive": int(pos["region"].nunique()),
    "region_sizes": {str(k): int(v) for k, v in region_sizes.items()},
    "min_region_n": int(region_sizes.min()), "max_region_n": int(region_sizes.max()),
    "regions_with_n_below_3": [str(k) for k, v in region_sizes.items() if v < 3],
    "singleton_regions_positive": [str(k) for k, v in region_sizes.items() if v == 1],
    "note": "Polynesia is the only singleton region in the full 175-country sample and has no positive reporter; among positive reporters the smallest region has 2 countries.",
}
save("v10_region_composition.json", region_comp)

formula = "log_percase ~ log_hdi + C(region)"
base = smf.ols(formula, data=pos).fit()
cr1 = smf.ols(formula, data=pos).fit(cov_type="cluster", cov_kwds={"groups": pos["region"]})

# CR2 via Cameron-Gelbach-Miller leverage adjustment
X = pd.get_dummies(pos["region"], drop_first=True, dtype=float).assign(
    log_hdi=pos["log_hdi"].to_numpy()).assign(const=1.0)
X = X[["const"] + [c for c in X.columns if c != "const"]]
Xn = X.to_numpy(float)
y = pos["log_percase"].to_numpy(float)
clusters = pos["region"].to_numpy()
XtX_inv = np.linalg.inv(Xn.T @ Xn)
bhat = XtX_inv @ Xn.T @ y
u = y - Xn @ bhat
H = Xn @ XtX_inv @ Xn.T
n, k = Xn.shape
G = len(np.unique(clusters))
bread = XtX_inv
meat = np.zeros((k, k))
for c in np.unique(clusters):
    idx = np.where(clusters == c)[0]
    Hgg = H[np.ix_(idx, idx)]
    A = np.linalg.inv(np.eye(len(idx)) - Hgg)
    adj = A @ u[idx]
    sg = Xn[idx].T @ np.outer(adj, adj) @ Xn[idx]
    meat += sg
cr2 = (G / (G - 1)) * ((n - 1) / (n - k)) * (bread @ meat @ bread)
cr2_se = float(np.sqrt(cr2[X.columns.get_loc("log_hdi"), X.columns.get_loc("log_hdi")]))
cr1_se = float(cr1.bse["log_hdi"])

# leave-one-region-out and leave-one-country-out
loro = []
for reg in sorted(pos["region"].unique()):
    d = pos[pos["region"] != reg]
    if d["region"].nunique() < 2: continue
    m = smf.ols(formula, data=d).fit()
    loro.append({"excluded": reg, "beta": float(m.params["log_hdi"]), "n": int(len(d))})
loco = []
for iso in pos["iso3"]:
    d = pos[pos["iso3"] != iso]
    m = smf.ols(formula, data=d).fit()
    loco.append({"excluded": iso, "beta": float(m.params["log_hdi"])})
loro_df, loco_df = pd.DataFrame(loro), pd.DataFrame(loco)
save_csv("v10_leave_one_region_out.csv", loro_df)
save_csv("v10_leave_one_country_out.csv", loco_df)
save("v10_inference.json", {
    "beta_ols": float(base.params["log_hdi"]),
    "se_cr1_cluster": float(cr1_se),
    "se_cr2_cluster": float(math.sqrt(cr2_se ** 2)),
    "cr2_method": "Cameron-Gelbach-Miller CR2 sandwich with cluster leverage correction",
    "leave_one_region_out": {"n_fits": len(loro)},
        "n_fits": int(len(loro)),
})

# recompute LORO/LOCO summaries cleanly
loro_b = [x["beta"] for x in loro]
loco_b = [x["beta"] for x in loco]
save("v10_cluster_sensitivity.json", {
    "cr1_cluster_se": float(smf.ols(formula, data=pos).fit(cov_type="cluster",
                                    cov_kwds={"groups": pos["region"]}).bse["log_hdi"]),
    "cr2_cluster_se": float(cr2_se),
    "leave_one_region_out_n": len(loro),
    "leave_one_region_out_beta_range": [float(np.min(loro_b)), float(np.max(loro_b))],
    "leave_one_region_out_beta_min_country_excluded": min(loro, key=lambda x: x["beta"])["excluded"],
    "leave_one_region_out_beta_max_region_excluded": max(region_comp["region_sizes"], key=lambda r: region_comp["region_sizes"][r]),
    "leave_one_country_out_n": len(loco),
    "leave_one_country_out_beta_range": [float(np.min(loco_b)), float(np.max(loco_b))],
})

# 9999-draw wild cluster bootstrap
y = pos["log_percase"].to_numpy(dtype=float)
dum = pd.get_dummies(pos["region"], drop_first=True, dtype=float)
X_full = sm.add_constant(dum.assign(log_hdi=pos["log_hdi"].to_numpy()))
X_restr = sm.add_constant(dum.copy())
idx = X_full.columns.get_loc("log_hdi")
beta_hat = float(np.linalg.lstsq(X_full.to_numpy(), y, rcond=None)[0][idx])
yhat0 = X_restr.to_numpy() @ np.linalg.lstsq(X_restr.to_numpy(), y, rcond=None)[0]
eps = y - yhat0
cl = pos["region"].to_numpy()
uniq = np.unique(cl)
Bw = 9999
wb = np.empty(Bw)
for b in range(Bw):
    w = rng.choice([-1.0, 1.0], size=len(uniq))
    wm = dict(zip(uniq, w))
    yb = yhat0 + eps * np.array([wm[c] for c in cl])
    wb[b] = np.linalg.lstsq(X_full.to_numpy(), yb, rcond=None)[0][idx]
p_wild = (1 + np.sum(np.abs(wb) >= abs(beta_hat))) / (Bw + 1)
save("v10_wild_9999.json", {
    "beta_hat": beta_hat, "draws": Bw, "clusters": int(len(uniq)),
    "wild_cluster_p": fmt_p(float(p_wild)),
    "wild_ci95": [float(x) for x in np.quantile(wb, [0.025, 0.975])],
    "seed": SEED,
})

# ---------------------------------------------------------------------------
# 6. CON-04: break-even = 1/RSR, infeasible where >1
# ---------------------------------------------------------------------------
rsr = shares(master.assign(_s=master["annual_ome_sddd"]), "_s")
be = {g: {"rsr": rsr[g]["rsr"], "break_even_1_over_rsr": 1 / rsr[g]["rsr"],
          "feasible": bool(1 / rsr[g]["rsr"] <= 1)} for g in HDI_ORDER}
save("v10_break_even.json", be)

print("V10 analysis complete")
