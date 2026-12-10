#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""V14 two small sensitivities requested in review.

1. Population-weighted region-FE log-log regression among positive reporters.
   The primary model remains one country = one observation because the inferential
   unit is the country; this weighted fit asks whether large countries dominate.
2. HDI-group-specific pain proportions. No HDI-specific pooled estimate exists in
   the cited meta-analysis, so we use its published 95% CI endpoints (26.9% and
   34.4%) as bounding values in two opposite monotonic gradients. These are
   bounding scenarios, not observed group-specific prevalence estimates.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

BASE = Path(__file__).resolve().parent
RES = BASE / "results"
master = pd.read_csv(RES / "v3_table0_country_master.csv")
order = ["Low HDI", "Medium HDI", "High HDI", "Very High HDI"]

pos = master[(master["reported_zero"] == 0) & (master["ome_sdddpmpd"] > 0)].copy()
pos["log_percase"] = np.log(pos["annual_ome_sddd"] / pos["need_primary"])
pos["log_hdi"] = np.log(pos["hdi"])
formula = "log_percase ~ log_hdi + C(region)"

unw = smf.ols(formula, data=pos).fit()
wls = smf.wls(formula, data=pos, weights=pos["population_m"]).fit(
    cov_type="cluster", cov_kwds={"groups": pos["region"]})
ci = wls.conf_int().loc["log_hdi"].tolist()
weighted = {
    "model": "WLS log(annual OME-SDDD / need_primary) ~ log HDI + region FE; weights = GLOBOCAN 2024 population (millions)",
    "n": int(wls.nobs),
    "clusters": int(pos["region"].nunique()),
    "beta_log_hdi": float(wls.params["log_hdi"]),
    "cluster_se": float(wls.bse["log_hdi"]),
    "cluster_p": float(wls.pvalues["log_hdi"]),
    "cluster_ci95": [float(x) for x in ci],
    "r2_weighted": float(wls.rsquared),
    "unweighted_beta": float(unw.params["log_hdi"]),
    "why_primary_is_unweighted": "The inferential unit is the country; equal country weights avoid letting China and India alone determine the gradient. The weighted fit is a sensitivity, not the primary estimand.",
}
(RES / "v14_weighted_regression.json").write_text(
    json.dumps(weighted, ensure_ascii=False, indent=2), encoding="utf-8")

supply_share = (master.groupby("hdi_group")["annual_ome_sddd"].sum()
                .reindex(order) / master["annual_ome_sddd"].sum())

lo, hi = 0.269, 0.344  # Snijders 2023, pooled moderate-to-severe pain 95% CI.
scenarios = {
    "primary_common_0.306": np.repeat(0.306, 4),
    "gradient_low_to_high": np.linspace(lo, hi, 4),
    "gradient_high_to_low": np.linspace(hi, lo, 4),
}
rows = []
for name, ps in scenarios.items():
    pmap = dict(zip(order, ps))
    need = pd.Series({
        g: float((master.loc[master["hdi_group"] == g, "prev1_sites"] * pmap[g]).sum())
        for g in order
    })
    share = need / need.sum()
    rsr = supply_share / share
    rows.append({
        "scenario": name,
        **{f"p_{g.split()[0].lower()}": float(pmap[g]) for g in order},
        **{f"need_share_{g.split()[0].lower()}": float(share[g]) for g in order},
        **{f"rsr_{g.split()[0].lower()}": float(rsr[g]) for g in order},
    })
tab = pd.DataFrame(rows)
tab.to_csv(RES / "v14_pain_gradient.csv", index=False, float_format="%.6f")
gradient = {
    "source_of_bounds": "Snijders et al. 2023 pooled moderate-to-severe pain prevalence 30.6% (95% CI 26.9-34.4%); no HDI-specific pooled estimate is available.",
    "interpretation": "Bounding scenarios only; not empirical HDI-specific prevalence estimates.",
    "supply_share_by_group": {g: float(supply_share[g]) for g in order},
    "scenarios": json.loads(tab.to_json(orient="records")),
}
(RES / "v14_pain_gradient.json").write_text(
    json.dumps(gradient, ensure_ascii=False, indent=2), encoding="utf-8")

print(json.dumps(weighted, ensure_ascii=False, indent=2))
print(tab.to_string(index=False))
