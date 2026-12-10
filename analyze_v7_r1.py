#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Address reviewer R1: supply-basket construct validity and excluding substances."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = Path(r"C:/Users/63509/WorkBuddy/2026-11-29-20-37-57/gbd_globocan")
RES = BASE / "results"
master = pd.read_csv(RES / "v3_table0_country_master.csv")
incb = pd.read_csv(RES / "incb_2024_substances.csv", encoding="utf-8-sig")

DOME = {
    "Pethidine": 0.25,
    "Codeine": 0.417,
    "Morphine": 1.0,
    "Oxycodone": 1.33,
    "Hydromorphone": 5.0,
    "Fentanyl": 83.33,
}

# Annual OME-SDDD by country and DOME substance.
incb = incb[incb["substance"].isin(DOME)].copy()
incb["ome_sdddpmpd"] = incb["sdddpmpd"] * (incb["mg_per_sddd"] / 100.0) * incb["substance"].map(DOME)
incb["annual_ome_sddd"] = incb["ome_sdddpmpd"] * (incb["population_1000s"] / 1000.0) * 365.0
sub_country = incb.pivot_table(index="country", columns="substance", values="annual_ome_sddd", aggfunc="sum").fillna(0.0)
for s in DOME:
    if s not in sub_country.columns:
        sub_country[s] = 0.0

# Master country names already follow INCB names in incb_name.
m = master.set_index("incb_name").copy()
for s in DOME:
    m[s] = sub_country[s].reindex(m.index).fillna(0.0)

need = m["need_primary"].copy()
hdi = m["hdi_group"].copy()

# Per-substance contribution to global and VH supply.
rows = []
for s, factor in DOME.items():
    glob = float(m[s].sum())
    vh = float(m.loc[hdi == "Very High HDI", s].sum())
    rows.append({
        "substance": s,
        "dome_factor": factor,
        "global_annual_ome_sddd": glob,
        "vh_annual_ome_sddd": vh,
        "global_share_of_B0_pct": 100 * glob / float(m[list(DOME)].sum().sum()),
        "vh_share_of_B0_pct": 100 * vh / float(m.loc[hdi == "Very High HDI", list(DOME)].sum().sum()),
    })
sub_share = pd.DataFrame(rows).sort_values("vh_share_of_B0_pct", ascending=False)
sub_share.to_csv(RES / "v7_r1_substance_shares.csv", index=False, encoding="utf-8-sig")

baskets = {
    "B0_DOME6": list(DOME),
    "B1_cancer_related_morph_oxy_hydro_fentanyl": ["Morphine", "Oxycodone", "Hydromorphone", "Fentanyl"],
    "B2_exclude_fentanyl": [s for s in DOME if s != "Fentanyl"],
    "B3_exclude_pethidine": [s for s in DOME if s != "Pethidine"],
    "B4_exclude_codeine": [s for s in DOME if s != "Codeine"],
    "B5_exclude_oxycodone": [s for s in DOME if s != "Oxycodone"],
    "B6_morphine_oxy_hydro": ["Morphine", "Oxycodone", "Hydromorphone"],
}

base_percase = m[list(DOME)].sum(axis=1) / need.replace(0, np.nan)
base_top10 = set(m[list(DOME)].sum(axis=1).sort_values(ascending=False).head(10).index)

out = []
for name, subs in baskets.items():
    supply = m[subs].sum(axis=1)
    total = float(supply.sum())
    grp = pd.DataFrame({"hdi": hdi, "need": need, "supply": supply}).groupby("hdi").sum()
    grp["need_share"] = grp["need"] / grp["need"].sum()
    grp["supply_share"] = grp["supply"] / grp["supply"].sum()
    grp["snr"] = grp["supply_share"] / grp["need_share"]
    percase = supply / need.replace(0, np.nan)
    rho, p = spearmanr(percase, base_percase, nan_policy="omit")
    top10 = set(supply.sort_values(ascending=False).head(10).index)
    row = {
        "basket": name,
        "substances": ";".join(subs),
        "global_annual_ome_sddd": total,
        "vh_supply_share": float(grp.loc["Very High HDI", "supply_share"]),
        "vh_snr": float(grp.loc["Very High HDI", "snr"]),
        "vh_break_even_cancer_fraction": float(1 / grp.loc["Very High HDI", "snr"]),
        "low_snr": float(grp.loc["Low HDI", "snr"]),
        "medium_snr": float(grp.loc["Medium HDI", "snr"]),
        "high_snr": float(grp.loc["High HDI", "snr"]),
        "spearman_rho_vs_B0": float(rho),
        "p": float(p),
        "top10_shared_with_B0": len(top10 & base_top10),
    }
    out.append(row)

basket_df = pd.DataFrame(out)
basket_df.to_csv(RES / "v7_r1_supply_baskets_exclusions.csv", index=False, encoding="utf-8-sig")

summary = {
    "note": "Methadone is absent from the INCB 12-substance analgesic table and was not included; INCB does not distinguish transdermal from other fentanyl formulations.",
    "dome_definition_caveat": "DOME originally filters clinically appropriate opioids procured; this analysis applies DOME conversion factors to reported consumption and does not apply indication-level filtering.",
    "vh_fentanyl_share_pct": float(sub_share.loc[sub_share.substance == "Fentanyl", "vh_share_of_B0_pct"].iloc[0]),
    "vh_codeine_share_pct": float(sub_share.loc[sub_share.substance == "Codeine", "vh_share_of_B0_pct"].iloc[0]),
    "vh_pethidine_share_pct": float(sub_share.loc[sub_share.substance == "Pethidine", "vh_share_of_B0_pct"].iloc[0]),
    "vh_morphine_share_pct": float(sub_share.loc[sub_share.substance == "Morphine", "vh_share_of_B0_pct"].iloc[0]),
    "ordering_flips": bool((basket_df["vh_snr"] < 1).any() or (basket_df["low_snr"] > 1).any()),
}
(RES / "v7_r1_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

print(sub_share.to_string(index=False))
print()
print(basket_df[["basket", "global_annual_ome_sddd", "vh_supply_share", "vh_snr", "low_snr", "spearman_rho_vs_B0", "top10_shared_with_B0"]].to_string(index=False))
print()
print(json.dumps(summary, ensure_ascii=False, indent=2))
