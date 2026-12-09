#!/usr/bin/env python3
## candidate markers from the 2020 Table S1 and 2022 Table S2 (108 markers), for extract_candidate_genos.py
import os
import pandas as pd, openpyxl

## 2020 Table S1
t20 = pd.read_csv("reanalysis/00_data/tableS1_hits.tsv", sep="\t")
t20 = t20[t20.marker.astype(str).str.startswith(("Affx", "G96S"))]
rows = [{"gene": r.gene, "marker": str(r.marker)} for _, r in t20.iterrows()]

## 2022 Table S2 (ARSB has an asterisk)
wb = openpyxl.load_workbook("doi_10_5061_dryad_wh70rxwnt__v20220622/TableS2_Revised_2022v2Final.xlsx", read_only=True, data_only=True)
for sh in ["EMMAX_TableS2", "Meta_TableS2"]:
    for r in wb[sh].iter_rows(values_only=True):
        if r and r[0] and str(r[0]).startswith(("EMMAX", "Overall")) and r[2] and str(r[2]).startswith(("Affx", "G96S")):
            rows.append({"gene": r[1], "marker": str(r[2]).replace("*", "")})
wb.close()

## one row per marker
os.makedirs("reanalysis2022/data", exist_ok=True)
cand = pd.DataFrame(rows).drop_duplicates("marker")
cand.to_csv("reanalysis2022/data/all_candidates.csv", index=False)
print(f"{len(cand)} candidate markers written to reanalysis2022/data/all_candidates.csv")
