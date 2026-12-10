#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""V13 Figure 1: per-capita need versus per-capita supply (panel A), with no rug."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.nonparametric.smoothers_lowess import lowess

BASE = Path(__file__).resolve().parent
OUT = BASE / "results" / "figure1_v13_percapita_need_supply.png"
master = pd.read_csv(BASE / "results" / "v3_table0_country_master.csv")
zero = pd.read_csv(BASE / "results" / "v9_zero_classification_refined.csv", encoding="utf-8-sig")
pos = master[(master["reported_zero"] == 0) & (master["ome_sdddpmpd"] > 0)].copy()

# Panel A: both axes are per-capita / per-person-year quantities.
xA = pos["pain_prev_per_100k"].astype(float)
yA = pos["percap_supply"].astype(float)
# Panel B: HDI versus per-patient-year supply.
xB = pos["hdi"].astype(float)
yB = np.log10(pos["percase_supply"].clip(lower=0.01).astype(float))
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

fitA, gridA, smA, loA, hiA = lowess_band(xA, np.log10(yA.clip(lower=1e-4)), frac=0.65)
axes[0].scatter(xA, yA, s=18, alpha=0.55, color="#1F4E79", edgecolor="none")
axes[0].plot(fitA[:, 0], 10 ** fitA[:, 1], color="#B22222", linewidth=1.8, label="LOWESS (frac=0.65)")
axes[0].fill_between(gridA, 10 ** loA, 10 ** hiA, color="#B22222", alpha=0.15, label="Bootstrap 95% band (400)")
axes[0].set_yscale("log")
axes[0].set_xlabel("Modelled cancer-pain patient-years per 100 000 population")
axes[0].set_ylabel("Annual OME-SDDD per person (log$_{10}$ scale)")
axes[0].set_title("A  Per-capita need vs per-capita supply (n=138)")

fitB, gridB, smB, loB, hiB = lowess_band(xB, yB, frac=0.65)
axes[1].scatter(xB, 10 ** yB, s=18, alpha=0.55, color="#1F4E79", edgecolor="none")
axes[1].plot(fitB[:, 0], 10 ** fitB[:, 1], color="#B22222", linewidth=1.8, label="LOWESS (frac=0.65)")
axes[1].fill_between(gridB, 10 ** loB, 10 ** hiB, color="#B22222", alpha=0.15, label="Bootstrap 95% band (400)")
axes[1].set_yscale("log")
axes[1].set_xlabel("Human Development Index")
axes[1].set_ylabel("OME-SDDD per patient-year (log$_{10}$ scale)")
axes[1].set_title("B  Per-patient-year reported consumption (n=138)")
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
fig.savefig(OUT, dpi=300, bbox_inches="tight", facecolor="white")
print(OUT)
print("md5", hashlib.md5(OUT.read_bytes()).hexdigest())
