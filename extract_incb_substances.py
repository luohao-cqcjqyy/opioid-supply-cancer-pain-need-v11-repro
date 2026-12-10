#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""从 INCB Narcotic Drugs 2025 配套 Excel 提取 2024 年逐国逐物质消费明细。

输入为 INCB 官方公开文件 Consumption_in_S-DDD_2015-2024.xlsx 的 Data 工作表。
输出 results/incb_2024_substances.csv，字段全部来自原表，不手工填报。
"""

import csv
import os

import openpyxl

BASE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(BASE, "data", "incb", "Consumption_in_S-DDD_2015-2024.xlsx")
OUT = os.path.join(BASE, "results", "incb_2024_substances.csv")


def main():
    wb = openpyxl.load_workbook(SRC, read_only=True, data_only=True)
    ws = wb["Data"]
    rows = []
    for row in ws.iter_rows(min_row=2, values_only=True):
        year, country, pop1000, substance, doses, qty_kg, sdddpmpd = row[:7]
        if year != 2024 or not country:
            continue
        rows.append({
            "year": year,
            "country": country,
            "population_1000s": pop1000,
            "substance": substance,
            "mg_per_sddd": doses,
            "qty_kg": qty_kg,
            "sdddpmpd": sdddpmpd,
        })
    rows.sort(key=lambda r: (r["country"], r["substance"]))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["year", "country", "population_1000s", "substance", "mg_per_sddd", "qty_kg", "sdddpmpd"])
        w.writeheader()
        w.writerows(rows)
    print("WROTE", OUT, "ROWS", len(rows))
    print("SUBSTANCES", sorted({r["substance"] for r in rows}))


if __name__ == "__main__":
    main()
