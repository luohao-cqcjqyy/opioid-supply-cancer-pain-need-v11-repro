#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""从已下载的 GLOBOCAN 2024 API v3 原始 JSON 提取分癌种患病人数。

输入：
  data/globocan2024_rate.json        (API data/rate/0_1_2/... 原始返回)
  data/globocan2024_populations.json (API meta/populations/all/)
  data/globocan2024_cancers.json     (API meta/cancers/all/)
输出：
  results/globocan2024_site_prev.csv（长表：国家×癌种×1年/5年患病人数）
所有字段均直接来自官方 API 返回，不手工填报。
"""

import csv
import json
import os
from collections import defaultdict

BASE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    with open(os.path.join(BASE, "data", name), "r", encoding="utf-8") as f:
        return json.load(f)


def main():
    rate = load("globocan2024_rate.json")["dataset"]
    pops = load("globocan2024_populations.json")
    cancers = load("globocan2024_cancers.json")

    pop_by_code = {p["country_code"]: p for p in pops}
    cancer_by_code = {c["cancer"]: c for c in cancers}
    out_rows = []
    for r in rate:
        # 只保留两性合计的患病人数，1年与5年两个时间窗
        if r.get("sex") != 0 or r.get("type") != 2 or r.get("prev_time") not in (1, 3, 5):
            continue
        p = pop_by_code.get(r.get("country_code"), {})
        c = cancer_by_code.get(r.get("cancer_code"), {})
        out_rows.append({
            "country_code": r["country_code"],
            "country": p.get("label", ""),
            "iso3": p.get("country_iso3", ""),
            "hdi_group": p.get("hdi_label", ""),
            "region": p.get("area_label", ""),
            "cancer_code": r["cancer_code"],
            "cancer_label": c.get("label", ""),
            "prev_time": r["prev_time"],
            "total": r.get("total"),
            "total_pop": r.get("total_pop"),
        })
    out_rows.sort(key=lambda x: (x["country"], x["cancer_code"], x["prev_time"]))
    out_path = os.path.join(BASE, "results", "globocan2024_site_prev.csv")
    with open(out_path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)

    # 按国家汇总，用于与既有全癌种推算表核对
    sums = defaultdict(lambda: [0.0, 0.0, 0.0])
    for r in out_rows:
        if r["cancer_code"] == 39:  # 全癌种汇总行，避免重复
            continue
        idx = {1: 0, 3: 1, 5: 2}[r["prev_time"]]
        sums[(r["country"], r["iso3"])][idx] += r["total"] or 0
    check_path = os.path.join(BASE, "results", "globocan2024_site_prev_by_country.csv")
    with open(check_path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["country", "iso3", "prev1_sum_sites", "prev3_sum_sites", "prev5_sum_sites"])
        w.writeheader()
        for (country, iso3), (p1, p3, p5) in sorted(sums.items()):
            w.writerow({"country": country, "iso3": iso3, "prev1_sum_sites": round(p1),
                        "prev3_sum_sites": round(p3), "prev5_sum_sites": round(p5)})

    print("WROTE", out_path, "ROWS", len(out_rows))
    print("WROTE", check_path, "COUNTRIES", len(sums))


if __name__ == "__main__":
    main()
