#!/usr/bin/env python3
## 2022 metadata xls to csv, for build_grm_1170.py and build_gemma_inputs.py
import pandas as pd

D = "doi_10_5061_dryad_wh70rxwnt__v20220622"

## all records
m = pd.read_excel(f"{D}/WTD_MetaData_Phenos.xls")
m.to_csv(f"{D}/metadata_1170.csv", index=False)

## drop the deer with CWD status "?"
c = m[m.CWD_Binary.astype(str) != "?"].copy()
c["cwd"] = c.CWD_Binary.astype(int)
c.to_csv(f"{D}/metadata_1170_clean.csv", index=False)
print(f"wrote metadata_1170.csv ({len(m)} records) and metadata_1170_clean.csv ({len(c)} records)")
