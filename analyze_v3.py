#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""V3 reanalysis script: quantitative part of the C1-C8 internal checks.

所有输入均来自已下载的官方/公开数据或经核实的文献参数；缺失的外部参数
不在此脚本内编造，而以可选配置文件读取，未配置时对应分析标记为 unavailable。

输入：
  results/table1_country_estimates.csv       原 GLOBOCAN×meta 推算
  results/incb_2024_substances.csv           INCB 官方逐物质消费明细
  results/globocan2024_site_prev.csv         GLOBOCAN 官方分癌种患病人数
  data/dome/ome_factors.json                 可选：DOME/文献口服吗啡当量换算系数
  data/pain_prevalence/site_weights.json     可选：分癌种疼痛患病率
  data/dome/dome_country_2021.csv            可选：DOME%SHSNEED 国家数据
输出：results/v3_*.csv 与 results/v3_summary.json
"""

import csv
import json
import math
import os
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

SEED = 20261206
rng = np.random.default_rng(SEED)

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
HDI_ORDER = ["Low HDI", "Medium HDI", "High HDI", "Very High HDI"]


def read_csv(path):
    return pd.read_csv(path, encoding="utf-8-sig")


def read_json_if_exists(path):
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)
    return None


def write_csv(name, df):
    path = os.path.join(OUT, name)
    df.to_csv(path, index=False, encoding="utf-8-sig")
    print("WROTE", path, "ROWS", len(df))
    return path


def fmt_p(p):
    if not np.isfinite(p):
        return "NA"
    if p < 1e-300:
        return "<1e-300"
    return f"{p:.3g}"


def boot_spearman_ci(x, y, n_boot=5000):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    if n < 4:
        return (np.nan, np.nan)
    r0 = stats.spearmanr(x, y).statistic
    vals = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        if len(np.unique(x[idx])) < 2 or len(np.unique(y[idx])) < 2:
            continue
        vals.append(stats.spearmanr(x[idx], y[idx]).statistic)
    if not vals:
        return (np.nan, np.nan)
    return tuple(np.quantile(vals, [0.025, 0.975]))


def partial_spearman(x, y, z, n_boot=2000):
    """x 与 y 在控制 z 后的偏秩相关；z 可为单变量或设计矩阵。"""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    Z = np.asarray(z, dtype=float)
    if Z.ndim == 1:
        Z = Z[:, None]
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(Z).all(axis=1)
    x, y, Z = x[ok], y[ok], Z[ok]
    rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(Z, axis=0)
    Xz = np.column_stack([np.ones(len(rx)), rz])
    bx = np.linalg.lstsq(Xz, rx, rcond=None)[0]
    by = np.linalg.lstsq(Xz, ry, rcond=None)[0]
    ex, ey = rx - Xz @ bx, ry - Xz @ by
    r = float(np.corrcoef(ex, ey)[0, 1])
    n = len(rx)
    p = 2 * stats.t.sf(abs(r) * math.sqrt((n - Z.shape[1] - 1) / max(1e-12, 1 - r * r)), n - Z.shape[1] - 1)
    vals = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        rxb, ryb, rzb = rx[idx], ry[idx], rz[idx]
        Xb = np.column_stack([np.ones(n), rzb])
        exb = rxb - Xb @ np.linalg.lstsq(Xb, rxb, rcond=None)[0]
        eyb = ryb - Xb @ np.linalg.lstsq(Xb, ryb, rcond=None)[0]
        if np.std(exb) > 0 and np.std(eyb) > 0:
            vals.append(np.corrcoef(exb, eyb)[0, 1])
    lo, hi = np.quantile(vals, [0.025, 0.975]) if vals else (np.nan, np.nan)
    return {"n": n, "partial_rho": round(r, 4), "p_approx": fmt_p(p),
            "ci95_low": round(float(lo), 4), "ci95_high": round(float(hi), 4)}


def bootstrap_partial_diff(x, y1, z1, y2, z2, n_boot=2000):
    """比较两个偏相关系数 r(x,y1|z1) 与 r(x,y2|z2) 的差异（bootstrap CI）。"""
    x = np.asarray(x, dtype=float)
    y1 = np.asarray(y1, dtype=float)
    y2 = np.asarray(y2, dtype=float)
    Z1 = np.asarray(z1, dtype=float)
    Z2 = np.asarray(z2, dtype=float)
    if Z1.ndim == 1:
        Z1 = Z1[:, None]
    if Z2.ndim == 1:
        Z2 = Z2[:, None]
    ok = (np.isfinite(x) & np.isfinite(y1) & np.isfinite(y2) &
          np.isfinite(Z1).all(axis=1) & np.isfinite(Z2).all(axis=1))
    x, y1, y2, Z1, Z2 = x[ok], y1[ok], y2[ok], Z1[ok], Z2[ok]
    n = len(x)
    diffs = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        try:
            r1 = partial_spearman(x[idx], y1[idx], Z1[idx], n_boot=1)["partial_rho"]
            r2 = partial_spearman(x[idx], y2[idx], Z2[idx], n_boot=1)["partial_rho"]
            diffs.append(float(r1) - float(r2))
        except Exception:
            continue
    if not diffs:
        return {"n": n, "diff": None, "ci95_low": None, "ci95_high": None}
    lo, hi = np.quantile(diffs, [0.025, 0.975])
    return {"n": n, "diff": round(float(np.mean(diffs)), 4),
            "ci95_low": round(float(lo), 4), "ci95_high": round(float(hi), 4)}


def morans_i_region(values, region, n_perm=999):
    """基于 GLOBOCAN 区域二进制权重的 Moran's I（非国界邻接，明确标注）。"""
    y = np.asarray(values, dtype=float)
    reg = np.asarray(region)
    ok = np.isfinite(y)
    y, reg = y[ok], reg[ok]
    n = len(y)
    W = (reg[:, None] == reg[None, :]).astype(float)
    np.fill_diagonal(W, 0)
    S0 = W.sum()
    if n < 3 or S0 == 0:
        return {"n": n, "moran_i": None, "p_perm": None, "weights": "region-binary"}
    z = y - y.mean()
    I = (n / S0) * (W * np.outer(z, z)).sum() / (z ** 2).sum()
    count = 0
    for _ in range(n_perm):
        zp = rng.permutation(z)
        Ip = (n / S0) * (W * np.outer(zp, zp)).sum() / (zp ** 2).sum()
        if Ip >= I:
            count += 1
    return {"n": n, "moran_i": round(float(I), 4), "p_perm": round((count + 1) / (n_perm + 1), 4),
            "weights": "GLOBOCAN region binary; not national-border adjacency"}


def snr_by_group(df, need_col, supply_col):
    gneed = df.groupby("hdi_group")[need_col].sum()
    gsupply = df.groupby("hdi_group")[supply_col].sum()
    tn, ts = gneed.sum(), gsupply.sum()
    rows = []
    for g in HDI_ORDER:
        nd, sp = gneed.get(g, 0.0), gsupply.get(g, 0.0)
        rows.append({
            "hdi_group": g,
            "n_countries": int((df["hdi_group"] == g).sum()),
            "need_n": round(float(nd)),
            "need_share_pct": round(100 * nd / tn, 3) if tn else 0,
            "annual_supply": round(float(sp), 2),
            "supply_share_pct": round(100 * sp / ts, 3) if ts else 0,
            "snr": round(float((sp / ts) / (nd / tn)), 4) if nd and tn and ts else None,
        })
    return pd.DataFrame(rows)


def main():
    # ---------- 1. 读取基础数据 ----------
    base = read_csv(os.path.join(OUT, "table1_country_estimates.csv"))
    sddd = read_csv(os.path.join(BASE, "data", "incb", "incb_sddd_2024.csv"))
    sub = read_csv(os.path.join(OUT, "incb_2024_substances.csv"))
    site = read_csv(os.path.join(OUT, "globocan2024_site_prev.csv"))

    ome_factors = read_json_if_exists(os.path.join(BASE, "data", "dome", "ome_factors.json"))
    site_weights = read_json_if_exists(os.path.join(BASE, "data", "pain_prevalence", "site_weights.json"))
    dome_data = None
    dome_path = os.path.join(BASE, "data", "dome", "dome_country_2021.csv")
    if os.path.exists(dome_path):
        dome_data = read_csv(dome_path)

    # ---------- 2. INCB 逐物质汇总：S-DDD 原始求和与 OME ----------
    sddd_by_country = sub.groupby("country")["sdddpmpd"].sum().rename("sddd_sum_from_detail")
    if ome_factors:
        sub["factor"] = sub["substance"].map(ome_factors.get("factors", {}))
        sub["mg_per_sddd"] = pd.to_numeric(sub["mg_per_sddd"], errors="coerce")
        # OME expressed in morphine-S-DDD equivalents:
        # S-DDDpmpd * (mg per substance S-DDD / 100 mg morphine S-DDD) * OME factor.
        sub["ome_sdddpmpd"] = sub["sdddpmpd"] * (sub["mg_per_sddd"] / 100.0) * sub["factor"]
        included = sub.groupby("country")["ome_sdddpmpd"].sum().rename("ome_sdddpmpd")
        n_included = sub.dropna(subset=["ome_sdddpmpd"]).groupby("country").size().rename("n_dome_substances")
        ome_by_country = pd.concat([included, n_included], axis=1)
    else:
        sub["ome_sdddpmpd"] = np.nan
        ome_by_country = sub.groupby("country")["ome_sdddpmpd"].sum().rename("ome_sdddpmpd")

    # ---------- 3. GLOBOCAN 分癌种需求 ----------
    # 用分癌种表格重新汇总 1 年/5 年全癌种患病数，避免依赖旧推算表的全癌种口径。
    # 39=All cancers and 40=All cancers excl NMSC are aggregate rows; exclude both to avoid duplication.
    site_country = site[~site["cancer_code"].isin([39, 40])].copy()
    site_country["total"] = pd.to_numeric(site_country["total"], errors="coerce").fillna(0)
    p1 = site_country[site_country["prev_time"] == 1].groupby("iso3")["total"].sum().rename("prev1_sites")
    p3 = site_country[site_country["prev_time"] == 3].groupby("iso3")["total"].sum().rename("prev3_sites")
    p5 = site_country[site_country["prev_time"] == 5].groupby("iso3")["total"].sum().rename("prev5_sites")

    if site_weights:
        wmap = site_weights.get("weights", {})
        fallback = float(site_weights.get("fallback_weight", 0.306))
        sc = site_country[site_country["prev_time"] == 1].copy()
        sc["w_mapped"] = sc["cancer_code"].astype(str).map(wmap)
        sc["w_used"] = sc["w_mapped"].fillna(fallback)
        sc["weighted_pain"] = sc["total"] * sc["w_used"]
        site_need = sc.groupby("iso3")["weighted_pain"].sum().rename("need_siteweighted_anypain_1yr")
        site_cov = sc[sc["w_mapped"].notna()].groupby("iso3")["total"].sum().rename("site_covered_prev1")
    else:
        site_need = pd.Series(dtype=float, name="need_siteweighted_anypain_1yr")
        site_cov = pd.Series(dtype=float, name="site_covered_prev1")

    # ---------- 4. 合并国别表 ----------
    base["incb_name"] = base["country"].map(lambda x: ALIAS.get(x, x))
    df = base.merge(sddd, left_on="incb_name", right_on="country", suffixes=("", "_incb"), how="left")
    df = df.merge(sddd_by_country, left_on="incb_name", right_index=True, how="left")
    df = df.merge(ome_by_country, left_on="incb_name", right_index=True, how="left")
    df = df.merge(p1, left_on="iso3", right_index=True, how="left")
    df = df.merge(p3, left_on="iso3", right_index=True, how="left")
    df = df.merge(p5, left_on="iso3", right_index=True, how="left")
    if len(site_need):
        df = df.merge(site_need, left_on="iso3", right_index=True, how="left")
        df = df.merge(site_cov, left_on="iso3", right_index=True, how="left")

    df = df[df["total_sdddpmpd"].notna()].copy()
    df["population_m"] = pd.to_numeric(df["population_1000s"], errors="coerce") / 1000.0
    df["annual_sddd_sum"] = pd.to_numeric(df["total_sdddpmpd"], errors="coerce") * df["population_m"] * 365.0
    df["annual_sddd_detail"] = df["sddd_sum_from_detail"] * df["population_m"] * 365.0
    if ome_factors:
        df["annual_ome_sddd"] = df["ome_sdddpmpd"] * df["population_m"] * 365.0
        supply_col = "annual_ome_sddd"
        supply_percap_col = "ome_sdddpmpd"
    else:
        df["annual_ome_sddd"] = np.nan
        supply_col = "annual_sddd_sum"
        supply_percap_col = "total_sdddpmpd"

    df["need_5yr_445"] = pd.to_numeric(df["prev5_sites"], errors="coerce") * 0.445
    df["need_3yr_445"] = pd.to_numeric(df["prev3_sites"], errors="coerce") * 0.445
    df["need_1yr_445"] = pd.to_numeric(df["prev1_sites"], errors="coerce") * 0.445
    df["need_1yr_306"] = pd.to_numeric(df["prev1_sites"], errors="coerce") * 0.306
    df["need_primary"] = df["need_1yr_306"]

    df["percap_supply"] = df[supply_percap_col]
    df["percase_supply"] = df[supply_col] / df["need_primary"]
    df["reported_zero"] = (df["total_sdddpmpd"].fillna(0) == 0).astype(int)
    df["pain_prev_per_100k"] = df["need_primary"] / (df["population_m"] * 1000.0) * 100000.0
    df["log_pop"] = np.log(df["population_m"].clip(lower=1))

    # ---------- 4b. 国别主表 ----------
    master_cols = ["country", "iso3", "hdi", "hdi_group", "region", "incb_name",
                   "population_m", "prev1_sites", "prev5_sites", "need_primary",
                   "need_1yr_306", "need_siteweighted_anypain_1yr", "need_5yr_445", "total_sdddpmpd", "ome_sdddpmpd",
                   "n_dome_substances", "annual_sddd_sum", "annual_ome_sddd",
                   "percap_supply", "percase_supply", "pain_prev_per_100k", "reported_zero"]
    master_cols = [c for c in master_cols if c in df.columns]
    write_csv("v3_table0_country_master.csv", df[master_cols])

    # ---------- 5. HDI 分组错配 ----------
    snr_main = snr_by_group(df, "need_primary", supply_col)
    snr_sddd = snr_by_group(df, "need_primary", "annual_sddd_sum")
    snr_uniform = snr_by_group(df, "need_1yr_306", supply_col)
    snr_fiveyr = snr_by_group(df, "need_5yr_445", supply_col)
    site_snr = snr_by_group(df, "need_siteweighted_anypain_1yr", supply_col) if "need_siteweighted_anypain_1yr" in df else None
    parts = [
        snr_main.assign(scenario="primary_1yr_306"),
        snr_sddd.assign(scenario="S-DDD_sum_sensitivity"),
        snr_uniform.assign(scenario="uniform_1yr_306_duplicate"),
        snr_fiveyr.assign(scenario="upper_5yr_445"),
    ]
    if site_snr is not None:
        parts.append(site_snr.assign(scenario="siteweighted_anypain_1yr_sensitivity"))
    scenarios = pd.concat(parts, ignore_index=True)
    write_csv("v3_table1_hdi_mismatch_scenarios.csv", scenarios)

    scenario_totals = []
    for col, label in [("need_1yr_306", "1-year prevalence x 30.6% (primary opioid-relevant)"),
                       ("need_1yr_445", "1-year prevalence x 44.5% (any pain)"),
                       ("need_3yr_445", "3-year prevalence x 44.5%"),
                       ("need_5yr_445", "5-year prevalence x 44.5% (upper scenario)"),
                       ("need_siteweighted_anypain_1yr", "1-year site-weighted any-pain sensitivity")]:
        if col in df.columns:
            scenario_totals.append({"scenario": label, "need_total": round(float(df[col].sum()))})
    write_csv("v3_table1b_structural_scenarios.csv", pd.DataFrame(scenario_totals))

    # ---------- 6. 相关、偏相关与 bootstrap ----------
    pos = df[(df["reported_zero"] == 0) & np.isfinite(df["percase_supply"])].copy()
    corr_rows = []

    def add_corr(label, x, y, data):
        v = data[[x, y]].dropna()
        lo, hi = boot_spearman_ci(v[x].values, v[y].values)
        r = stats.spearmanr(v[x], v[y])
        corr_rows.append({
            "comparison": label, "n": len(v), "rho": round(float(r.statistic), 4),
            "p_approx": fmt_p(r.pvalue), "ci95_low": round(float(lo), 4),
            "ci95_high": round(float(hi), 4), "scale": "matched" if x in df.columns else "",
        })

    add_corr("HDI vs per-capita opioid supply (positive reporters)", "hdi", "percap_supply", pos)
    add_corr("cancer-pain prevalence per 100k vs per-capita supply (positive reporters)", "pain_prev_per_100k", "percap_supply", pos)
    add_corr("HDI vs per-case opioid supply (positive reporters)", "hdi", "percase_supply", pos)
    add_corr("total primary need vs total annual supply (positive reporters)", "need_primary", supply_col, pos)
    corr_df = pd.DataFrame(corr_rows)
    write_csv("v3_table2_correlations.csv", corr_df)

    partials = []
    partials.append({"analysis": "per-capita supply ~ pain prevalence | HDI",
                     **partial_spearman(pos["percap_supply"], pos["pain_prev_per_100k"], pos["hdi"])})
    partials.append({"analysis": "per-capita supply ~ HDI | pain prevalence",
                     **partial_spearman(pos["percap_supply"], pos["hdi"], pos["pain_prev_per_100k"])})
    partials.append({"analysis": "total supply ~ total need | population",
                     **partial_spearman(pos[supply_col], pos["need_primary"], pos["population_m"])})
    diff = bootstrap_partial_diff(
        pos["percap_supply"],
        pos["hdi"],
        pos["pain_prev_per_100k"],
        pos["pain_prev_per_100k"],
        pos["hdi"],
    )
    diff["interpretation"] = "r(supply,HDI|pain) - r(supply,pain|HDI)"
    partials.append({"analysis": "difference of partial correlations", **diff})
    write_csv("v3_table3_partial_correlations.csv", pd.DataFrame(partials))

    # ---------- 7. log-log 回归与区域聚类稳健 SE ----------
    reg_df = pos.dropna(subset=["percase_supply", "hdi", "pain_prev_per_100k", "region"]).copy()
    reg_df["log_percase"] = np.log(reg_df["percase_supply"].clip(lower=1e-6))
    reg_df["log_hdi"] = np.log(reg_df["hdi"].clip(lower=1e-6))
    reg_df["log_need_prev"] = np.log(reg_df["pain_prev_per_100k"].clip(lower=1e-6))
    formula = "log_percase ~ log_hdi + log_need_prev + log_pop + C(region)"
    model = smf.ols(formula, data=reg_df).fit(cov_type="cluster", cov_kwds={"groups": reg_df["region"]})
    model_simple = smf.ols("log_percase ~ log_hdi + log_need_prev + log_pop", data=reg_df).fit(
        cov_type="cluster", cov_kwds={"groups": reg_df["region"]})
    reg_rows = []
    for label, mdl in [("region_fixed_effects", model), ("no_region_fixed_effects", model_simple)]:
        for term in mdl.params.index:
            reg_rows.append({
                "model": label, "term": term, "coef": round(float(mdl.params[term]), 4),
                "cluster_se": round(float(mdl.bse[term]), 4),
                "p": fmt_p(float(mdl.pvalues[term])),
                "ci95_low": round(float(mdl.conf_int().loc[term, 0]), 4),
                "ci95_high": round(float(mdl.conf_int().loc[term, 1]), 4),
                "r2": round(float(mdl.rsquared), 4),
            })
    reg_summary = pd.DataFrame(reg_rows)
    write_csv("v3_table4_loglog_regression.csv", reg_summary)

    moran = morans_i_region(reg_df["log_percase"].values, reg_df["region"].values)
    mi_df = pd.DataFrame([moran])
    write_csv("v3_table5_morans_i.csv", mi_df)

    # ---------- 8. 聚类拆分 A/B ----------
    need_q75 = df["need_primary"].quantile(0.75)
    hi_need = df[df["need_primary"] >= need_q75].copy()
    pos_hi = hi_need[hi_need["reported_zero"] == 0].copy()
    cut = pos_hi["percase_supply"].quantile(1 / 3) if len(pos_hi) else np.nan
    cluster_a = pos_hi[pos_hi["percase_supply"] <= cut].sort_values("need_primary", ascending=False)
    cluster_b = hi_need[hi_need["reported_zero"] == 1].sort_values("need_primary", ascending=False)
    cluster_cols = ["country", "iso3", "hdi_group", "region", "need_primary", "percap_supply",
                    "percase_supply", "reported_zero", "cluster_set"]
    ca = cluster_a[cluster_cols[:-1]].assign(cluster_set="A_positive_reported_low_supply")
    cb = cluster_b[cluster_cols[:-1]].assign(cluster_set="B_zero_reported_to_verify")
    clusters = pd.concat([ca, cb], ignore_index=True)
    write_csv("v3_table6_clusters_A_B.csv", clusters)

    # 与原 15 国名单比较
    old = read_csv(os.path.join(OUT, "table7_high_need_low_supply.csv"))
    old_iso = set(old["iso3"])
    a_iso = set(ca["iso3"])
    b_iso = set(cb["iso3"])
    overlap = {
        "old_n": len(old_iso), "new_A_n": len(a_iso), "new_B_n": len(b_iso),
        "old_in_A_n": len(old_iso & a_iso), "old_in_B_n": len(old_iso & b_iso),
        "old_in_A_or_B_n": len(old_iso & (a_iso | b_iso)),
        "A_iso": sorted(a_iso), "B_iso": sorted(b_iso),
        "old_only_iso": sorted(old_iso - (a_iso | b_iso)),
    }
    with open(os.path.join(OUT, "v3_cluster_overlap.json"), "w", encoding="utf-8") as f:
        json.dump(overlap, f, ensure_ascii=False, indent=2)

    # ---------- 9. 归因阈值 ----------
    attr_rows = []
    for _, row in snr_main.iterrows():
        s = row["snr"]
        attr_rows.append({
            "hdi_group": row["hdi_group"], "baseline_snr": s,
            "break_even_attribution_fraction": round(1 / s, 4) if s and s > 0 else None,
            "snr_at_50pct": round(0.5 * s, 4) if s else None,
            "snr_at_25pct": round(0.25 * s, 4) if s else None,
            "snr_at_10pct": round(0.10 * s, 4) if s else None,
        })
    write_csv("v3_table7_attribution_thresholds.csv", pd.DataFrame(attr_rows))

    # ---------- 10. 报告零消费 ----------
    zero_rows = []
    for g in HDI_ORDER:
        subg = df[df["hdi_group"] == g]
        z = subg[subg["reported_zero"] == 1]
        zero_rows.append({
            "hdi_group": g, "n_countries": len(subg), "n_zero_reported": len(z),
            "pct_zero_reported": round(100 * len(z) / len(subg), 1) if len(subg) else 0,
            "zero_need_n": round(float(z["need_primary"].sum())),
            "pct_of_group_need": round(100 * z["need_primary"].sum() / subg["need_primary"].sum(), 2) if subg["need_primary"].sum() else 0,
            "median_hdi_zero": round(float(z["hdi"].median()), 3) if len(z) else None,
        })
    write_csv("v3_table8_zero_reporters.csv", pd.DataFrame(zero_rows))

    # ---------- 11. DOME 收敛效度 ----------
    dome_result = {"status": "unavailable", "reason": "DOME country-level data not found or not verified"}
    if dome_data is not None:
        # 期望字段 iso3 与 DOME%SHSNEED；若字段名不同则不猜测。
        if {"iso3", "dome_pct_shsneed"}.issubset(dome_data.columns):
            m = df.merge(dome_data[["iso3", "dome_pct_shsneed"]], on="iso3", how="inner")
            if len(m) >= 10:
                snr_country = (m[supply_col] / m[supply_col].sum()) / (m["need_primary"] / m["need_primary"].sum())
                r = stats.spearmanr(snr_country, m["dome_pct_shsneed"])
                lo, hi = boot_spearman_ci(snr_country.values, m["dome_pct_shsneed"].values)
                dome_result = {
                    "status": "available", "n": len(m),
                    "rho": round(float(r.statistic), 4), "p_approx": fmt_p(r.pvalue),
                    "ci95_low": round(float(lo), 4), "ci95_high": round(float(hi), 4),
                    "note": "country-level SNR vs DOME%SHSNEED; different years/definitions",
                }
                write_csv("v3_table9_dome_convergence.csv", pd.DataFrame({
                    "iso3": m["iso3"], "country": m["country"], "snr_country": snr_country,
                    "dome_pct_shsneed": m["dome_pct_shsneed"],
                }))
            else:
                dome_result = {"status": "unavailable", "reason": f"only {len(m)} matched countries"}
        else:
            dome_result = {"status": "unavailable", "reason": "DOME columns iso3/dome_pct_shsneed not present"}

    # ---------- 12. 汇总 ----------
    summary = {
        "seed": SEED,
        "matched_countries": int(len(df)),
        "zero_reported_countries": int(df["reported_zero"].sum()),
        "supply_metric": supply_col,
        "supply_metric_available": bool(ome_factors),
        "site_weighted_need_available": bool(site_weights),
        "dome_data_available": bool(dome_data is not None),
        "primary_need_total": round(float(df["need_primary"].sum())),
        "annual_supply_total": round(float(df[supply_col].sum()), 2),
        "need_q75_threshold": round(float(need_q75)),
        "cluster_A_low_supply_cut": round(float(cut), 4) if np.isfinite(cut) else None,
        "cluster_overlap": overlap,
        "morans_i": moran,
        "dome_convergence": dome_result,
        "regression_r2": round(float(model.rsquared), 4),
        "regression_n": int(len(reg_df)),
        "inputs": {
            "ome_factors": os.path.join(BASE, "data", "dome", "ome_factors.json") if ome_factors else None,
            "site_weights": os.path.join(BASE, "data", "pain_prevalence", "site_weights.json") if site_weights else None,
            "dome_country": dome_path if dome_data is not None else None,
        },
    }
    with open(os.path.join(OUT, "v3_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
