#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""V4 robustness analyses: regression bootstrap/LOO and alternative OME factors."""
import json
import os
import warnings

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

BASE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(BASE, "results")
SEED = 20261206
np.random.seed(SEED)
warnings.filterwarnings("ignore")

MASTER = os.path.join(RESULTS, "v3_table0_country_master.csv")
SUBSTANCES = os.path.join(RESULTS, "incb_2024_substances.csv")
OME_FACTORS = os.path.join(BASE, "data", "dome", "ome_factors.json")


def write_csv(name, df):
    df.to_csv(os.path.join(RESULTS, name), index=False, encoding="utf-8-sig")


def snr_by_group(df, need_col, supply_col):
    g = df.groupby("hdi_group", sort=True)[[need_col, supply_col]].sum()
    need_share = g[need_col] / g[need_col].sum()
    supply_share = g[supply_col] / g[supply_col].sum()
    out = pd.DataFrame({
        "hdi_group": g.index,
        "need_total": g[need_col].values,
        "supply_total": g[supply_col].values,
        "need_share": need_share.values,
        "supply_share": supply_share.values,
        "snr": (supply_share / need_share).values,
    })
    return out


def fit_loglog(data):
    d = data.dropna(subset=["log_percase", "log_hdi", "log_need_prev", "log_pop", "region"]).copy()
    formula = "log_percase ~ log_hdi + log_need_prev + log_pop + C(region)"
    return smf.ols(formula, data=d).fit(cov_type="cluster", cov_kwds={"groups": d["region"]})


def coefficient_row(model, country=None):
    return {
        "country": country,
        "coef": float(model.params["log_hdi"]),
        "cluster_se": float(model.bse["log_hdi"]),
        "p": float(model.pvalues["log_hdi"]),
        "ci_low": float(model.conf_int().loc["log_hdi", 0]),
        "ci_high": float(model.conf_int().loc["log_hdi", 1]),
    }


def main():
    df = pd.read_csv(MASTER, encoding="utf-8-sig")
    sub = pd.read_csv(SUBSTANCES, encoding="utf-8-sig")
    with open(OME_FACTORS, "r", encoding="utf-8") as f:
        dome_factors = json.load(f)["factors"]

    # ---------- Regression bootstrap and leave-one-out ----------
    reg = df[(df["reported_zero"] == 0) & np.isfinite(df["percase_supply"])].copy()
    reg = reg.dropna(subset=["percase_supply", "hdi", "pain_prev_per_100k", "region"]).copy()
    reg["log_percase"] = np.log(reg["percase_supply"].clip(lower=1e-6))
    reg["log_hdi"] = np.log(reg["hdi"].clip(lower=1e-6))
    reg["log_need_prev"] = np.log(reg["pain_prev_per_100k"].clip(lower=1e-6))
    reg["log_pop"] = np.log(reg["population_m"].clip(lower=1e-6))
    full = fit_loglog(reg)
    full_row = coefficient_row(full, "full_sample")
    print("Full-sample log_hdi:", full_row)

    simple = smf.ols(
        "log_percase ~ log_hdi + log_need_prev + log_pop", data=reg
    ).fit(cov_type="cluster", cov_kwds={"groups": reg["region"]})
    full_rows = []
    for label, mdl in [("region_fixed_effects", full), ("no_region_fixed_effects", simple)]:
        for term in ["log_hdi", "log_need_prev", "log_pop", "Intercept"]:
            full_rows.append({
                "model": label,
                "term": term,
                "coef": float(mdl.params[term]),
                "cluster_se": float(mdl.bse[term]),
                "p": float(mdl.pvalues[term]),
                "ci95_low": float(mdl.conf_int().loc[term, 0]),
                "ci95_high": float(mdl.conf_int().loc[term, 1]),
                "r2": float(mdl.rsquared),
                "n": int(mdl.nobs),
            })
    write_csv("v4_table_regression_full.csv", pd.DataFrame(full_rows))

    boot_rows = []
    n = len(reg)
    attempts = 0
    while len(boot_rows) < 1000 and attempts < 3000:
        attempts += 1
        sample = reg.iloc[np.random.randint(0, n, size=n)].copy()
        if sample["region"].nunique() < 2:
            continue
        try:
            m = fit_loglog(sample)
            row = coefficient_row(m)
            if np.isfinite(row["coef"]) and np.isfinite(row["p"]):
                boot_rows.append(row)
        except Exception:
            continue
    boot = pd.DataFrame(boot_rows)
    boot_q = boot["coef"].quantile([0.025, 0.5, 0.975]).to_dict()
    boot_summary = pd.DataFrame([
        {"metric": "n_bootstrap_success", "value": len(boot)},
        {"metric": "coef_mean", "value": boot["coef"].mean()},
        {"metric": "coef_sd", "value": boot["coef"].std()},
        {"metric": "coef_q2.5", "value": boot_q[0.025]},
        {"metric": "coef_q50", "value": boot_q[0.5]},
        {"metric": "coef_q97.5", "value": boot_q[0.975]},
        {"metric": "frac_positive", "value": (boot["coef"] > 0).mean()},
        {"metric": "frac_p_lt_0.05", "value": (boot["p"] < 0.05).mean()},
        {"metric": "full_sample_coef", "value": full_row["coef"]},
        {"metric": "full_sample_p", "value": full_row["p"]},
    ])
    write_csv("v4_table_regression_bootstrap.csv", boot)
    write_csv("v4_table_regression_bootstrap_summary.csv", boot_summary)

    loo_rows = []
    for _, row in reg.iterrows():
        temp = reg[reg["iso3"] != row["iso3"]]
        try:
            m = fit_loglog(temp)
            r = coefficient_row(m, row["country"])
            r["iso3"] = row["iso3"]
            loo_rows.append(r)
        except Exception:
            continue
    loo = pd.DataFrame(loo_rows)
    loo["abs_delta"] = (loo["coef"] - full_row["coef"]).abs()
    loo_summary = pd.DataFrame([
        {"metric": "n_loo", "value": len(loo)},
        {"metric": "coef_min", "value": loo["coef"].min()},
        {"metric": "coef_max", "value": loo["coef"].max()},
        {"metric": "coef_mean", "value": loo["coef"].mean()},
        {"metric": "frac_p_lt_0.05", "value": (loo["p"] < 0.05).mean()},
        {"metric": "full_sample_coef", "value": full_row["coef"]},
    ])
    write_csv("v4_table_regression_leave_one_out.csv", loo)
    write_csv("v4_table_regression_loo_summary.csv", loo_summary)

    # ---------- Alternative OME factors (ANZCA oral factors where comparable) ----------
    alt_factors = dict(dome_factors)
    alt_factors["Oxycodone"] = 1.5
    alt_factors["Codeine"] = 0.13
    # Hydromorphone and morphine are identical in both tables; fentanyl and
    # pethidine remain at DOME values because ANZCA does not provide an oral
    # mg-to-oral-morphine factor for fentanyl and lists pethidine only parenterally.

    pop_map = dict(zip(df["incb_name"], df["population_m"]))

    def annual_supply(factors):
        out = sub[sub["substance"].isin(factors)].copy()
        out["factor"] = out["substance"].map(factors)
        out["mg_per_sddd"] = pd.to_numeric(out["mg_per_sddd"], errors="coerce")
        out["sdddpmpd"] = pd.to_numeric(out["sdddpmpd"], errors="coerce")
        out["annual_ome"] = (
            out["sdddpmpd"]
            * (out["mg_per_sddd"] / 100.0)
            * out["factor"]
            * out["country"].map(pop_map)
            * 365.0
        )
        return out.groupby("country")["annual_ome"].sum().rename("annual_ome_alt")

    alt_supply = annual_supply(alt_factors)
    df = df.merge(alt_supply, left_on="incb_name", right_index=True, how="left")
    df["annual_ome_alt"] = df["annual_ome_alt"].fillna(0.0)
    df["percase_supply_alt"] = df["annual_ome_alt"] / df["need_primary"].replace(0, np.nan)

    dome_snr = snr_by_group(df, "need_primary", "annual_ome_sddd").rename(
        columns={"supply_total": "dome_supply", "supply_share": "dome_supply_share", "snr": "dome_snr"}
    )
    alt_snr = snr_by_group(df, "need_primary", "annual_ome_alt").rename(
        columns={"supply_total": "alt_supply", "supply_share": "alt_supply_share", "snr": "alt_snr"}
    )
    snr_compare = dome_snr.merge(alt_snr[["hdi_group", "alt_supply", "alt_supply_share", "alt_snr"]], on="hdi_group")
    snr_compare["snr_rank_dome"] = snr_compare["dome_snr"].rank(ascending=False).astype(int)
    snr_compare["snr_rank_alt"] = snr_compare["alt_snr"].rank(ascending=False).astype(int)
    write_csv("v4_table_alternative_factors_snr.csv", snr_compare)

    pos = df[(df["reported_zero"] == 0) & np.isfinite(df["percase_supply"]) & np.isfinite(df["percase_supply_alt"])].copy()
    rho_rank = stats.spearmanr(pos["percase_supply"], pos["percase_supply_alt"])
    rho_need = stats.spearmanr(pos["need_primary"], pos["annual_ome_alt"])
    rho_need_dome = stats.spearmanr(pos["need_primary"], pos["annual_ome_sddd"])
    top_dome = set(pos.nlargest(10, "percase_supply")["country"])
    top_alt = set(pos.nlargest(10, "percase_supply_alt")["country"])
    alt_summary = pd.DataFrame([
        {"metric": "dome_total_annual_ome_sddd", "value": df["annual_ome_sddd"].sum()},
        {"metric": "alt_total_annual_ome_sddd", "value": df["annual_ome_alt"].sum()},
        {"metric": "alt_vs_dome_ratio", "value": df["annual_ome_alt"].sum() / df["annual_ome_sddd"].sum()},
        {"metric": "spearman_percase_dome_vs_alt", "value": rho_rank.statistic},
        {"metric": "spearman_need_vs_alt_supply", "value": rho_need.statistic},
        {"metric": "spearman_need_vs_dome_supply", "value": rho_need_dome.statistic},
        {"metric": "top10_overlap", "value": len(top_dome & top_alt)},
    ])
    write_csv("v4_table_alternative_factors_summary.csv", alt_summary)

    payload = {
        "seed": SEED,
        "full_sample_log_hdi": full_row,
        "bootstrap_summary": boot_summary.to_dict(orient="records"),
        "loo_summary": loo_summary.to_dict(orient="records"),
        "loo_most_influential": loo.nlargest(5, "abs_delta")[
            ["country", "iso3", "coef", "p", "abs_delta"]
        ].to_dict(orient="records"),
        "loo_named_checks": loo[loo["iso3"].isin(["USA", "DEU", "CHN", "IND"])][
            ["country", "iso3", "coef", "p", "abs_delta"]
        ].to_dict(orient="records"),
        "alternative_factors": alt_factors,
        "alternative_factor_note": (
            "ANZCA oral factors replace oxycodone 1.33->1.5 and codeine 0.417->0.13; "
            "morphine and hydromorphone unchanged; fentanyl and pethidine retained at DOME "
            "values because ANZCA does not give a comparable oral mg-to-oral-morphine factor."
        ),
        "alternative_factor_summary": alt_summary.to_dict(orient="records"),
        "snr_compare": snr_compare.to_dict(orient="records"),
    }
    with open(os.path.join(RESULTS, "v4_robustness_summary.json"), "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2)
    print(json.dumps(payload, ensure_ascii=False, indent=2)[:6000])


if __name__ == "__main__":
    main()
