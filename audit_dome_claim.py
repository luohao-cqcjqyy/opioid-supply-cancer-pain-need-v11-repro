#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Audit reviewer claim: DOME factor ~ 100/S-DDD => identity; tonnes invalid; codeine/pethidine overestimated."""
import csv, json

BASE = "results"
f = json.load(open("data/dome/ome_factors.json", encoding="utf-8"))["factors"]
DOME6 = list(f)
rows = list(csv.DictReader(open(f"{BASE}/incb_2024_substances.csv", encoding="utf-8-sig")))
master = list(csv.DictReader(open(f"{BASE}/v3_table0_country_master.csv", encoding="utf-8-sig")))
hdi_of = {m["incb_name"]: m["hdi_group"] for m in master}
need_of = {m["incb_name"]: float(m["need_primary"]) for m in master}

# Reconstruct two supply definitions per country
# A: current pipeline: OME-SDDD = sum SDDDpmpd*(mg_per_SDDD/100)*factor*pop_m*365 (in OME-SDDD), x100mg -> mg
# B: DOME Eq1 direct: DOME_mg = sum qty_kg*1000*factor
supply_A = {c: 0.0 for c in hdi_of}
supply_B = {c: 0.0 for c in hdi_of}
subst_A, subst_B = {}, {}
for r in rows:
    c, s = r["country"], r["substance"]
    if c not in hdi_of or s not in f: continue
    d = float(r["mg_per_sddd"]); q = float(r["qty_kg"]); sd = float(r["sdddpmpd"])
    pop = float(r["population_1000s"]) * 1000 / 1e6
    a = sd * (d/100) * f[s] * pop * 365 * 100     # mg OME
    b = q * 1000 * f[s]                            # mg OME
    supply_A[c] += a; supply_B[c] += b
    subst_A[(c,s)] = a; subst_B[(c,s)] = b

groups = ["Low HDI","Medium HDI","High HDI","Very High HDI"]
def group_supply(supply):
    g = {x: 0.0 for x in groups}
    for c,v in supply.items(): g[hdi_of[c]] += v
    return g
gA, gB = group_supply(supply_A), group_supply(supply_B)
totA, totB = sum(gA.values()), sum(gB.values())
need_g = {x:0.0 for x in groups}
for c,v in need_of.items(): need_g[hdi_of[c]] += v
need_tot = sum(need_g.values())

print("=== Total DOME mass ===")
print(f"  A (S-DDD route):   {totA/1e9:.3f} tonnes OME")
print(f"  B (qty x factor):  {totB/1e9:.3f} tonnes OME")
print(f"  difference:        {(totB-totA)/1e9:.3f} tonnes ({(totB/totA-1)*100:.2f}%)")
print()
print("=== HDI shares and supply/need share ratios ===")
print(f"{'Group':16}{'need%':>8}{'A share%':>10}{'A ratio':>9}{'B share%':>10}{'B ratio':>9}")
for x in groups:
    ns = need_g[x]/need_tot*100
    sa = gA[x]/totA*100; sb = gB[x]/totB*100
    print(f"{x:16}{ns:8.2f}{sa:10.3f}{(sa/ns):9.4f}{sb:10.3f}{(sb/ns):9.4f}")
print()
print("=== Substance composition of Low+Medium HDI supply ===")
for label, D, tot in [("A",subst_A,totA),("B",subst_B,totB)]:
    comp = {s:0.0 for s in DOME6}
    for (c,s),v in D.items():
        if hdi_of[c] in ("Low HDI","Medium HDI"): comp[s]+=v
    tt=sum(comp.values())
    print(f"  {label} Low+Medium HDI by substance (total {tt/1e9:.3f} t):")
    for s,v in sorted(comp.items(),key=lambda z:-z[1]):
        print(f"    {s:14}{v/1e9:8.4f} t  {100*v/tt:7.2f}%")
print()
print("=== ANZCA sensitivity in SAME units (direct-qty) ===")
alt = dict(f); alt["Oxycodone"]=1.50; alt["Codeine"]=0.13
ranked=[]
for c in hdi_of:
    base=supply_B[c]
    altv=0.0
    for (cc,s),v in subst_B.items():
        if cc==c: altv += v*(alt[s]/f[s])
    ranked.append((c,base,altv,need_of[c]))
topB=sorted(ranked,key=lambda z:-(z[1]/z[3]))[:10]
topAlt=sorted(ranked,key=lambda z:-(z[2]/z[3]))[:10]
print("  top10 base:", [x[0] for x in topB])
print("  top10 alt :", [x[0] for x in topAlt])
print("  shared:", sorted(set(x[0] for x in topB)&set(x[0] for x in topAlt)))
tb=sum(x[1] for x in ranked); ta=sum(x[2] for x in ranked)
print(f"  total level change: {(ta/tb-1)*100:+.2f}%")
