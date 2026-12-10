#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""V11 additions: three data-anchored extensions of the V10 limitations paragraph.

(1) WHO GHO health-system covariates (UHC service coverage index; medical doctors
    per 10 000) added to the region-FE regression, with CR2 and 9999-draw wild
    cluster bootstrap.
(2) Multi-guideline equianalgesic factor sensitivity, using the official oral
    tables of DOME, ANZCA (PM01 Appendix 2, June 2021) and the University of Hong
    Kong pain centre table, recomputing shares and the regression for the oral
    substances whose factors are directly comparable.
(3) Monte Carlo factor uncertainty re-anchored to the observed between-guideline
    dispersion instead of the former arbitrary +/-10% assumption.

All inputs are official/public files already present in the project. Outputs go
to results/v11_*. The V10 main results are left untouched.
"""
import csv
import hashlib
import json
import math
import os
from collections import defaultdict

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from patsy import dmatrix
from scipy import stats

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "results")
WHO = os.path.join(BASE, "data", "who")
os.makedirs(OUT, exist_ok=True)
SEED = 20261209
rng = np.random.default_rng(SEED)
HDI_ORDER = ["Low HDI", "Medium HDI", "High HDI", "Very High HDI"]


def native(o):
    if isinstance(o, dict): return {k: native(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [native(v) for v in o]
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.floating): return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.bool_): return bool(o)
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
# Shared: master sample
# ---------------------------------------------------------------------------
master = pd.read_csv(os.path.join(OUT, "v3_table0_country_master.csv"), encoding="utf-8-sig")
factors = json.load(open(os.path.join(BASE, "data", "dome", "ome_factors.json"), encoding="utf-8"))["factors"]
DOME6 = ["Pethidine", "Codeine", "Morphine", "Oxycodone", "Hydromorphone", "Fentanyl"]

pos = master[(master["annual_ome_sddd"] > 0) & (master["need_primary"] > 0)].copy().reset_index(drop=True)
pos["log_percase"] = np.log(pos["annual_ome_sddd"] / pos["need_primary"])
pos["log_hdi"] = np.log(pos["hdi"])


# ---------------------------------------------------------------------------
# Shared estimator: OLS + CR1 + CR2 + 9999-draw wild cluster bootstrap
# ---------------------------------------------------------------------------
def estimate(formula, data, covariate=None, seed=SEED):
    fit = smf.ols(formula, data=data).fit()
    local_rng = np.random.default_rng(seed)
    beta = float(fit.params["log_hdi"])
    y = data["log_percase"].to_numpy(dtype=float)
    rhs = formula.split("~", 1)[1].strip()
    Xdf = dmatrix(rhs, data, return_type="dataframe")
    X = np.asarray(Xdf, dtype=float)
    names = list(Xdf.columns)
    idx = names.index("log_hdi")
    clusters = data["region"].to_numpy()
    n, k = X.shape
    G = len(np.unique(clusters))
    XtX_inv = np.linalg.inv(X.T @ X)
    bhat = XtX_inv @ X.T @ y
    u = y - X @ bhat
    H = X @ XtX_inv @ X.T
    meat = np.zeros((k, k))
    for c in np.unique(clusters):
        ii = np.where(clusters == c)[0]
        A = np.linalg.inv(np.eye(len(ii)) - H[np.ix_(ii, ii)])
        adj = A @ u[ii]
        meat += X[ii].T @ np.outer(adj, adj) @ X[ii]
    cr2 = (G / (G - 1)) * ((n - 1) / (n - k)) * (XtX_inv @ meat @ XtX_inv)
    cr2_se = float(np.sqrt(cr2[idx, idx]))

    cr1_se = float(fit.get_robustcov_results(cov_type="cluster",
                                             groups=clusters).bse[idx])
    # wild cluster bootstrap: restricted design drops log_hdi
    keep = [i for i, c in enumerate(names) if c != "log_hdi"]
    Xr = X[:, keep]
    yhat0 = Xr @ np.linalg.lstsq(Xr, y, rcond=None)[0]
    eps = y - yhat0
    uniq = np.unique(clusters)
    B = 9999
    wb = np.empty(B)
    for b in range(B):
        w = local_rng.choice([-1.0, 1.0], size=len(uniq))
        wm = dict(zip(uniq, w))
        yb = yhat0 + eps * np.array([wm[c] for c in clusters])
        wb[b] = np.linalg.lstsq(X, yb, rcond=None)[0][idx]
    p_wild = (1 + np.sum(np.abs(wb) >= abs(beta))) / (B + 1)
    return {
        "n": int(n), "clusters": int(G), "beta_log_hdi": beta,
        "se_cr1_cluster": cr1_se, "se_cr2_cluster": cr2_se,
        "wild_cluster_p": fmt_p(float(p_wild)),
        "wild_draws": B, "wild_ci95_null": [float(x) for x in np.quantile(wb, [0.025, 0.975])],
        "covariate_coefficient": float(fit.params[covariate]) if covariate else None,
        "covariate_p": fmt_p(float(fit.pvalues[covariate])) if covariate else None,
    }


# ---------------------------------------------------------------------------
# (1) WHO GHO health-system covariates
# ---------------------------------------------------------------------------
def latest_by_iso(json_path, label):
    d = json.load(open(json_path, encoding="utf-8"))
    rows = d["value"]
    best = {}
    for r in rows:
        iso = r.get("SpatialDim")
        if not iso or r.get("NumericValue") is None: continue
        yr = int(r.get("TimeDim") or 0)
        if yr < 2000 or yr > 2024: continue  # no post-GLOBOCAN-year values
        if iso not in best or yr > best[iso]["year"]:
            best[iso] = {"year": yr, "value": float(r["NumericValue"]),
                         "low": r.get("Low"), "high": r.get("High"),
                         "updated": r.get("Date")}
    return {
        "label": label, "source_url": d["source_url"],
        "indicator_code": d["indicator_code"],
        "retrieved_utc": d["retrieved_utc"],
        "sha256": sha256(json_path),
        "n_countries_2000_2024": len(best),
        "latest": best,
    }


uhc = latest_by_iso(os.path.join(WHO, "who_uhc_index.json"), "UHC Service Coverage Index (SDG 3.8.1)")
doc = latest_by_iso(os.path.join(WHO, "who_medical_doctors_per_10000.json"), "Medical doctors per 10 000 population")
save("v11_who_sources.json", {
    "uhc": {k: v for k, v in uhc.items() if k != "latest"},
    "doctors": {k: v for k, v in doc.items() if k != "latest"},
    "selection_rule": "Latest year with a numeric value in 2000-2024 per ISO3 code; no post-2024 values used.",
})

p = pos.copy()
p["uhc_index"] = p["iso3"].map({k: v["value"] for k, v in uhc["latest"].items()})
p["doctors_per_10k"] = p["iso3"].map({k: v["value"] for k, v in doc["latest"].items()})
p["uhc_year"] = p["iso3"].map({k: v["year"] for k, v in uhc["latest"].items()})
p["doctors_year"] = p["iso3"].map({k: v["year"] for k, v in doc["latest"].items()})
save_csv("v11_who_covariates_by_country.csv",
         p[["iso3", "country", "hdi_group", "region", "uhc_index", "uhc_year",
            "doctors_per_10k", "doctors_year"]])

models = {}
models["base"] = estimate("log_percase ~ log_hdi + C(region)", p)
sub_u = p.dropna(subset=["uhc_index"]).copy()
models["plus_uhc"] = estimate("log_percase ~ log_hdi + uhc_index + C(region)", sub_u, "uhc_index")
sub_d = p.dropna(subset=["doctors_per_10k"]).copy()
models["plus_doctors"] = estimate("log_percase ~ log_hdi + doctors_per_10k + C(region)", sub_d, "doctors_per_10k")
sub_b = p.dropna(subset=["uhc_index", "doctors_per_10k"]).copy()
models["plus_both"] = estimate(
    "log_percase ~ log_hdi + uhc_index + doctors_per_10k + C(region)", sub_b)

cov_sum = {
    "models": models,
    "sample_sizes": {
        "base": int(len(p)),
        "plus_uhc": int(len(sub_u)),
        "plus_doctors": int(len(sub_d)),
        "plus_both": int(len(sub_b)),
    },
    "coverage_pct": {
        "uhc": 100 * len(sub_u) / len(p),
        "doctors": 100 * len(sub_d) / len(p),
    },
    "year_median": {
        "uhc": float(sub_u["uhc_year"].median()) if len(sub_u) else None,
        "doctors": float(sub_d["doctors_year"].median()) if len(sub_d) else None,
    },
    "corr_with_log_hdi": {
        "uhc_index": float(np.corrcoef(sub_u["log_hdi"], sub_u["uhc_index"])[0, 1]),
        "doctors_per_10k": float(np.corrcoef(sub_d["log_hdi"], np.log(sub_d["doctors_per_10k"]))[0, 1]),
    },
    "beta_change_pct": {
        "plus_uhc_vs_base": 100 * (models["plus_uhc"]["beta_log_hdi"] / models["base"]["beta_log_hdi"] - 1),
        "plus_doctors_vs_base": 100 * (models["plus_doctors"]["beta_log_hdi"] / models["base"]["beta_log_hdi"] - 1),
    },
    "note": "Same outcome, region fixed effects and inference as V10; covariates added one at a time to limit collinearity with HDI. Covariate years are reported per country and are not all 2024.",
}
save("v11_regression_covariates.json", cov_sum)


# ---------------------------------------------------------------------------
# (2) Multi-guideline factor sensitivity (oral comparable substances)
# ---------------------------------------------------------------------------
sub = pd.read_csv(os.path.join(OUT, "incb_2024_substances.csv"), encoding="utf-8-sig")
mg_by_sub = sub.pivot_table(index="country", columns="substance", values="mg_per_sddd", aggfunc="first")
sddd_by_sub = sub.pivot_table(index="country", columns="substance", values="sdddpmpd", aggfunc="first")
names = master["incb_name"].tolist()
mg = mg_by_sub.reindex(names).fillna(0.0)
sd = sddd_by_sub.reindex(names).fillna(0.0)
pop = master["population_m"].to_numpy(dtype=float)
need = master["need_primary"].to_numpy(dtype=float)

GUIDELINES = {
    "DOME": {"Morphine": 1.0, "Oxycodone": 1.33, "Hydromorphone": 5.0, "Codeine": 0.417},
    "ANZCA": {"Morphine": 1.0, "Oxycodone": 1.5, "Hydromorphone": 5.0, "Codeine": 0.13},
    "HKU": {"Morphine": 1.0, "Oxycodone": 1.5, "Hydromorphone": 5.0, "Codeine": 0.15},
}
NONCOMPARABLE = ["Pethidine", "Fentanyl"]
guideline_meta = {
    "DOME": "Knaul et al., J Pain Symptom Manage 2025;69(2):204-215, Table 1 (local file data/dome/ome_factors.json)",
    "ANZCA": "Faculty of Pain Medicine, ANZCA, PM01 Appendix 2 Opioid dose equivalence calculation table, June 2021 (https://www.anzca.edu.au/resources/professional-documents/standards-(1)/pm01-appendix-2-opioid-dose-equivalence.pdf)",
    "HKU": "Pain Centre, University of Hong Kong, Opioid Equianalgesic Dose Conversion Table (https://pcpc.hku.hk/wp-content/uploads/2021/05/Opioid-Conversion-Table.pdf)",
    "noncomparable_note": "Pethidine and fentanyl retain DOME factors in all scenarios: ANZCA lists pethidine only for parenteral use (0.4) and fentanyl per transdermal mcg/hour (3), and HKU lists pethidine only parenterally (0.4) and fentanyl parenterally (300). These are not the same route/basis as the mg-per-S-DDD DOME factors and cannot be substituted without changing the measurement construct.",
    "HKU_hydromorphone_note": "The HKU table does not list hydromorphone; its DOME value (5.0) is held fixed in the HKU scenario and this is stated explicitly.",
}

rows = []
for label, fmap in GUIDELINES.items():
    fac = dict(factors)
    fac.update(fmap)
    fac = np.array([fac[s] for s in DOME6], dtype=float)
    m = mg[DOME6].to_numpy(dtype=float)
    s = sd[DOME6].to_numpy(dtype=float)
    ome_pmpd = np.sum(s * (m / 100.0) * fac, axis=1)
    annual = ome_pmpd * pop * 365.0
    df = master.copy()
    df["annual_ome_sddd_scen"] = annual
    df["log_percase"] = np.log((annual / df["need_primary"]).clip(lower=1e-9))
    df = df[df["annual_ome_sddd_scen"] > 0].copy()
    df["log_hdi"] = np.log(df["hdi"])
    est = estimate("log_percase ~ log_hdi + C(region)", df)
    grp = {}
    total_s = annual.sum()
    total_n = need.sum()
    for g in HDI_ORDER:
        sel = master["hdi_group"] == g
        sg = annual[sel.to_numpy()].sum()
        ng = need[sel.to_numpy()].sum()
        grp[g] = {
            "n_countries": int(sel.sum()),
            "supply_share_pct": 100 * sg / total_s,
            "need_share_pct": 100 * ng / total_n,
            "rsr": (sg / total_s) / (ng / total_n),
            "rsr_times_10_pct": 1000 * (sg / total_s) / (ng / total_n),
        }
    rows.append({
        "guideline": label, "total_ome_sddd": float(total_s),
        "tonnes_ome": float(total_s / 1e7),
        "n_positive": int(len(df)), "group_metrics": grp, "regression": est,
    })
save("v11_guideline_sensitivity.json", {"guidelines": guideline_meta, "scenarios": rows})


# ---------------------------------------------------------------------------
# (3) Monte Carlo factor uncertainty anchored to guideline dispersion
# ---------------------------------------------------------------------------
oral = ["Morphine", "Oxycodone", "Hydromorphone", "Codeine"]
disp = {}
for s in oral:
    vals = [GUIDELINES[g][s] for g in GUIDELINES]
    lo, hi = min(vals), max(vals)
    sdlog = math.log(hi / lo) / (2 * 1.96) if hi > lo else 0.0
    disp[s] = {
        "factors": {g: GUIDELINES[g][s] for g in GUIDELINES},
        "min": lo, "max": hi, "ratio_max_over_min": hi / lo,
        "sdlog_assumption": "observed guideline min-max treated as an approximate 95% range: sdlog = ln(max/min)/3.92",
        "sdlog": sdlog,
    }
for s in NONCOMPARABLE:
    disp[s] = {
        "factors": {"DOME": factors[s]},
        "sdlog": math.log(1.10) / 1.96,
        "sdlog_assumption": "no comparable route-matched guideline factor available; former +/-10% assumption retained and flagged",
    }
save("v11_factor_dispersion.json", disp)

B = 5000
need_draws = np.zeros(B)
supply_draws = np.zeros(B)
coverage_draws = np.zeros(B)
mc_prev = master["prev1_sites"].to_numpy(dtype=float)
pain_sd = (0.344 - 0.269) / (2 * 1.96)
# GLOBOCAN country-level SD reproduced from V7 method
rate = json.load(open(os.path.join(BASE, "data", "globocan2024_rate.json"), encoding="utf-8"))["dataset"]
pops = json.load(open(os.path.join(BASE, "data", "globocan2024_populations.json"), encoding="utf-8"))
iso2cc = {x["country_iso3"]: x["country_code"] for x in pops if "country_iso3" in x}
cc2iso = {v: k for k, v in iso2cc.items()}
agg = defaultdict(lambda: [0.0, 0.0, 0.0])
for r in rate:
    if r.get("sex") == 0 and r.get("type") == 2 and r.get("prev_time") == 1 and r.get("cancer_code") not in (39, 40):
        iso = cc2iso.get(r["country_code"])
        if not iso: continue
        ui = r.get("ui") or {}
        agg[iso][0] += float(r.get("total") or 0)
        agg[iso][1] += float((ui.get("low") if isinstance(ui, dict) else 0) or 0)
        agg[iso][2] += float((ui.get("high") if isinstance(ui, dict) else 0) or 0)
sdlog_prev = {}
for iso, (tot, lo, hi) in agg.items():
    if lo > 0 and hi > 0:
        sdlog_prev[iso] = min(0.60, max(0.01, (math.log(hi) - math.log(lo)) / (2 * 1.96)))
mc_sdlog = np.array([sdlog_prev.get(i, 0.10) for i in master["iso3"]])
base_f = np.array([factors[s] for s in DOME6], dtype=float)
sdlog_f = np.array([disp[s]["sdlog"] for s in DOME6], dtype=float)

mgm = mg[DOME6].to_numpy(dtype=float)
sdm = sd[DOME6].to_numpy(dtype=float)
for b in range(B):
    prev_b = mc_prev * np.exp(rng.normal(-0.5 * mc_sdlog ** 2, mc_sdlog))
    pain_b = float(np.clip(rng.normal(0.306, pain_sd), 0.20, 0.50))
    need_b = prev_b * pain_b
    need_draws[b] = need_b.sum()
    fac_b = base_f * np.exp(rng.normal(0, sdlog_f, size=len(DOME6)))
    ome = np.sum(sdm * (mgm / 100.0) * fac_b, axis=1)
    supply_b = float(np.sum(ome * pop * 365.0))
    supply_draws[b] = supply_b
    dose_b = float(rng.uniform(30, 120))
    days_b = float(rng.uniform(30, 180))
    ome_need = need_b.sum() * dose_b * days_b / 100.0
    coverage_draws[b] = supply_b / ome_need

mc = {
    "draws": B, "seed": SEED,
    "factor_distribution": disp,
    "assumptions": {
        "pain_proportion": "Normal(0.306, SD from 95% CI 26.9-34.4), truncated 20-50% (as V7)",
        "GLOBOCAN_prevalence": "country-specific lognormal SD from summed site-specific 95% UIs (as V7)",
        "DOME_factors": "substance-specific lognormal SD anchored to observed DOME/ANZCA/HKU guideline dispersion for four oral substances; +/-10% retained only for pethidine and fentanyl",
        "dose_days": "uniform 30-120 mg/day and 30-180 days/year (as V7)",
    },
    "need_cases": {"median": float(np.median(need_draws)), "ci95": [float(x) for x in np.quantile(need_draws, [0.025, 0.975])]},
    "supply_ome_sddd": {"median": float(np.median(supply_draws)), "ci95": [float(x) for x in np.quantile(supply_draws, [0.025, 0.975])]},
    "supply_need_ratio": {"median": float(np.median(coverage_draws)), "ci95": [float(x) for x in np.quantile(coverage_draws, [0.025, 0.975])]},
}
save("v11_monte_carlo_guideline_anchored.json", mc)

print("V11 complete")
