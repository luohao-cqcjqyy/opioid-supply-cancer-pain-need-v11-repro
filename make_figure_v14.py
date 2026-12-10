#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""V14 Figure 1: corrected per-capita units, with an auditable unit-check JSON.

Corrections relative to V13:
  - Panel A x: need_primary / (population_millions * 10) = patient-years per 100 000.
    The V13 field pain_prev_per_100k divided by population in thousands but then
    multiplied by 100 000, inflating the value by 1000.
  - Panel A y: annual OME-SDDD / population = ome_sdddpmpd * 365 / 1 000 000.
    INCB reports S-DDD per million inhabitants per day; V13 labelled the raw
    pmpd value as if it were already per person per year (inflated by 1e6/365).
  - Panel B is unchanged numerically: annual OME-SDDD / modelled cancer-pain
    patient-years is already dimensionally correct. The caption states the
    observed maximum so that the power-of-ten tick marks are not read as data.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.nonparametric.smoothers_lowess import lowess

BASE = Path(__file__).resolve().parent
OUT = BASE / "results" / "figure1_v14_corrected_units.png"
AUDIT = BASE / "results" / "v14_figure1_unit_audit.json"

master = pd.read_csv(BASE / "results" / "v3_table0_country_master.csv")
zero = pd.read_csv(BASE / "results" / "v9_zero_classification_refined.csv", encoding="utf-8-sig")
pos = master[(master["reported_zero"] == 0) & (master["ome_sdddpmpd"] > 0)].copy()

# Correct units, derived from the official GLOBOCAN population and INCB S-DDDpmpd fields.
pos["need_per_100k"] = pos["need_primary"] / (pos["population_m"] * 10.0)
pos["annual_ome_per_person"] = pos["ome_sdddpmpd"] * 365.0 / 1_000_000.0
xA = pos["need_per_100k"].astype(float)
yA = pos["annual_ome_per_person"].astype(float)
xB = pos["hdi"].astype(float)
yB = np.log10(pos["percase_supply"].clip(lower=0.01).astype(float))

pop_world = float(master["population_m"].sum() * 1_000_000.0)
need_world = float(master["need_primary"].sum())
supply_world = float(master["annual_ome_sddd"].sum())
global_need_per_100k = need_world / pop_world * 100_000.0
global_supply_per_person = supply_world / pop_world
old_x_factor = float((pos["pain_prev_per_100k"] / pos["need_per_100k"]).median())
old_y_factor = 1_000_000.0 / 365.0
audit = {
    "unit_definitions": {
        "INCB_S_DDDpmpd": "S-DDD per million inhabitants per day (official INCB definition)",
        "need_per_100k": "need_primary / (population_millions * 10)",
        "annual_ome_per_person": "annual_ome_sddd / population = ome_sdddpmpd * 365 / 1e6",
        "percase_supply": "annual_ome_sddd / need_primary (unchanged; already correct)",
    },
    "official_source_files": [
        "results/v3_table0_country_master.csv (GLOBOCAN 2024 API + INCB 2024 official tables)",
        "results/incb_2024_substances.csv (INCB 2024 Consumption_in_S-DDD_2015-2024.xlsx)",
    ],
    "world_population": round(pop_world, 0),
    "world_modelled_cancer_pain_patient_years": round(need_world, 0),
    "world_annual_ome_sddd": round(supply_world, 0),
    "global_need_per_100k": round(global_need_per_100k, 3),
    "global_annual_ome_sddd_per_person": round(global_supply_per_person, 6),
    "v13_x_inflation_factor": round(old_x_factor, 3),
    "v13_y_inflation_factor": round(old_y_factor, 3),
    "panel_need_per_100k": {
        "n": int(len(pos)), "min": round(float(xA.min()), 3),
        "median": round(float(xA.median()), 3), "max": round(float(xA.max()), 3),
    },
    "panel_annual_ome_per_person": {
        "n": int(len(pos)), "min": float(f"{yA.min():.6g}"),
        "median": round(float(yA.median()), 6), "max": round(float(yA.max()), 6),
    },
    "panel_percase_supply": {
        "n": int(len(pos)), "min": round(float(pos["percase_supply"].min()), 4),
        "median": round(float(pos["percase_supply"].median()), 4),
        "max": round(float(pos["percase_supply"].max()), 4),
        "ome_mg_per_sddd": 100,
        "max_ome_grams_per_patient_year": round(float(pos["percase_supply"].max()) * 100 / 1000, 1),
    },
    "usa_check": {
        "population_millions": float(master.loc[master["country"] == "United States of America", "population_m"].iloc[0]),
        "need_primary": float(master.loc[master["country"] == "United States of America", "need_primary"].iloc[0]),
        "ome_sdddpmpd": float(master.loc[master["country"] == "United States of America", "ome_sdddpmpd"].iloc[0]),
    },
}
usa = audit["usa_check"]
usa["corrected_need_per_100k"] = round(usa["need_primary"] / (usa["population_millions"] * 10), 3)
usa["corrected_annual_ome_per_person"] = round(usa["ome_sdddpmpd"] * 365 / 1_000_000, 6)
AUDIT.write_text(json.dumps(audit, ensure_ascii=False, indent=2), encoding="utf-8")

rng = np.random.default_rng(20261207)


def lowess_band(x, y, frac=0.65, n_grid=120, n_boot=400):
    order = np.argsort(x)
    xs, ys = np.asarray(x)[order], np.asarray(y)[order]
    fit = lowess(ys, xs, frac=frac, return_sorted=True)
    grid = np.linspace(xs.min(), xs.max(), n_grid)
    smoothed = np.interp(grid, fit[:, 0], fit[:, 1])
    boots = []
    n = len(xs)
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        if np.unique(xs[idx]).size < 10:
            continue
        f = lowess(ys[idx], xs[idx], frac=frac, return_sorted=True)
        boots.append(np.interp(grid, f[:, 0], f[:, 1]))
    boots = np.asarray(boots)
    lo, hi = np.percentile(boots, [2.5, 97.5], axis=0)
    return fit, grid, smoothed, lo, hi


fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.9))

fitA, gridA, smA, loA, hiA = lowess_band(xA, np.log10(yA.clip(lower=1e-6)), frac=0.65)
axes[0].scatter(xA, yA, s=18, alpha=0.55, color="#1F4E79", edgecolor="none")
axes[0].plot(fitA[:, 0], 10 ** fitA[:, 1], color="#B22222", linewidth=1.8, label="LOWESS (frac=0.65)")
axes[0].fill_between(gridA, 10 ** loA, 10 ** hiA, color="#B22222", alpha=0.15, label="Bootstrap 95% band (400)")
axes[0].axvline(global_need_per_100k, color="#555555", linestyle="--", linewidth=1,
                label=f"Global mean {global_need_per_100k:.0f}/100k")
axes[0].set_yscale("log")
axes[0].set_xlabel("Modelled cancer-pain patient-years per 100 000 population")
axes[0].set_ylabel("Annual OME-SDDD per person (log$_{10}$ scale)")
axes[0].set_title(f"A  Corrected per-capita units (n={len(pos)})")

fitB, gridB, smB, loB, hiB = lowess_band(xB, yB, frac=0.65)
axes[1].scatter(xB, 10 ** yB, s=18, alpha=0.55, color="#1F4E79", edgecolor="none")
axes[1].plot(fitB[:, 0], 10 ** fitB[:, 1], color="#B22222", linewidth=1.8, label="LOWESS (frac=0.65)")
axes[1].fill_between(gridB, 10 ** loB, 10 ** hiB, color="#B22222", alpha=0.15, label="Bootstrap 95% band (400)")
axes[1].set_yscale("log")
axes[1].set_xlabel("Human Development Index")
axes[1].set_ylabel("OME-SDDD per patient-year (log$_{10}$ scale)")
axes[1].set_title(f"B  Per-patient-year supply (n={len(pos)}; max {pos['percase_supply'].max():,.0f})")
axes[1].legend(frameon=False, fontsize=8)

order = ["Low HDI", "Medium HDI", "High HDI", "Very High HDI"]
cls = zero["classification"].map({
    "no_2024_statistical_submission": "No 2024 statistical rows (n=23)",
    "submitted_zero_all_INCB12": "Submitted zero for all 12 INCB substances (n=14)",
}).fillna("Other")
ct = pd.crosstab(zero["hdi_group"], cls).reindex(order).fillna(0)
bottom = np.zeros(len(ct))
styles = [("#B22222", ""), ("#D9A441", "//")]
for (col, vals), (color, hatch) in zip(ct.items(), styles):
    axes[2].bar(range(len(ct)), vals.values, bottom=bottom, color=color,
                hatch=hatch, edgecolor="white", label=col, width=0.65)
    for j, v in enumerate(vals.values):
        if v > 0:
            axes[2].text(j, bottom[j] + v / 2, str(int(v)), ha="center", va="center",
                         fontsize=8, color="white", fontweight="bold")
    bottom += vals.values
axes[2].set_xticks(range(len(ct)))
axes[2].set_xticklabels(["Low", "Medium", "High", "Very High"], fontsize=9)
axes[2].set_ylabel("Zero-reported countries")
axes[2].set_title("C  Apparent reporting status (n=37)")
axes[2].legend(frameon=False, fontsize=7.5, loc="upper right")

for ax in axes:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", alpha=0.15)
    ax.tick_params(labelsize=8)
axes[0].legend(frameon=False, fontsize=7.5)

fig.suptitle("Figure 1. Reported opioid consumption and apparent reporting status across 175 countries",
             fontsize=12, fontweight="bold", color="#1F4E79")
fig.tight_layout(rect=[0, 0, 1, 0.94])
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=300, bbox_inches="tight", facecolor="white")
print(OUT)
print("md5", hashlib.md5(OUT.read_bytes()).hexdigest())
print(AUDIT)
