#!/usr/bin/env python3
## gemma_{bin,scr}_results.tsv from the GEMMA output, run inside reanalysis/02_assoc
import pandas as pd

for t in ["bin", "scr"]:
    a = pd.read_csv(f"output/gemma_{t}.assoc.txt", sep="\t")
    a = a[["rs", "beta", "se", "p_wald", "p_lrt", "p_score"]].rename(columns={"rs": "marker"})
    a.to_csv(f"gemma_{t}_results.tsv", sep="\t", index=False)
