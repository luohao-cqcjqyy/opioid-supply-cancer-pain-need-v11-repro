#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build V10 Figure 1 with sample sizes, log10 axes and explicit zero-status counts."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.nonparametric.smoothers_lowess import lowess

BASE = Path(r"C:/Users/63509/WorkBuddy/2026-11-29-20-37-57/gbd_globocan")
OUT = BASE / "results" / "figure1_v10_reported_consumption.png"
master = pd.read_csv(BASE / "results" / "v3_table0_country_master.csv")
zero = pd.read_csv(BASE / "results" / "v9_zero_classification_refined.csv", encoding="utf-8-sig")
pos = master[(master["reported_zero"] == 0) & (master["ome_sdddpmpd"] > 0)].copy()

x1 = pos["pain_prev_per_100k"].astype(float)
y1 = pos["ome_sdddpmpd"].astype(float) * 365.0 / 1e6
x2 = pos["hdi"].astype(float)
y2 = np.log10(pos["percase_supply"].clip(lower=0.01).astype(float))
rng = np.random.default_rng(20261207)


def lowess_band(x, y, frac=0.6, n_grid=120, n_boot=400):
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

fit1, grid1, sm1, lo1, hi1 = lowess_band(x1, np.log10(y1.clip(lower=1e-4)), frac=0.65)
axes[0].scatter(x1, y1, s=18, alpha=0.55, color="#1F4E79", edgecolor="none")
axes[0].plot(fit1[:, 0], 10 ** fit1[:, 1], color="#B22222", linewidth=1.8, label="LOWESS")
axes[0].fill_between(grid1, 10 ** lo1, 10 ** hi1, color="#B22222", alpha=0.15, label="Bootstrap 95% band")
axes[0].set_yscale("log")
axes[0].set_xlabel("Modelled cancer-pain patient-years per 100 000 population")
axes[0].set_ylabel("Annual OME-SDDD per person (log$_{10}$ scale)")
axes[0].set_title("A  Comparable per-capita scales (n=138)")

fit2, grid2, sm2, lo2, hi2 = lowess_band(x2, y2, frac=0.65)
axes[1].scatter(x2, 10 ** y2, s=18, alpha=0.55, color="#1F4E79", edgecolor="none")
axes[1].plot(fit2[:, 0], 10 ** fit2[:, 1], color="#B22222", linewidth=1.8, label="LOWESS")
axes[1].fill_between(grid2, 10 ** lo2, 10 ** hi2, color="#B22222", alpha=0.15, label="Bootstrap 95% band")
axes[1].set_yscale("log")
axes[1].set_xlabel("Human Development Index")
axes[1].set_ylabel("OME-SDDD per patient-year (log$_{10}$ scale)")
axes[1].set_title("B  Per-patient-year reported consumption (n=138) (n=138)")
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
axes[0].legend(frameon=False, fontsize=8)

fig.suptitle("Figure 1. Reported opioid consumption and apparent reporting status across 175 countries",
             fontsize=12, fontweight="bold", color="#1F4E79")
fig.tight_layout(rect=[0, 0, 1, 0.94])
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=220, bbox_inches="tight", facecolor="white")
print(OUT)
