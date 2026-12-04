#!/usr/bin/env python3
## recount the 2020 study's Supplementary Table S1 and compare it with our GEMMA re-runs of the same five models
## 1. builds reanalysis/00_data/tableS1_hits.tsv (read by 05_attenuation_qq.py and 07_mlma_loco.py) from the authors' TableS1_Final.xlsx
## 2. counts marker-model rows, unique markers, and unique markers with a reported P < 5e-5 (82 / 55 / 43 in the manuscript)
## 3. counts unique markers with P < 5e-5 across our five GEMMA re-runs (44 in the manuscript) and the overlap with Table S1
## run from the main project folder (Seabury_data)
import pandas as pd

ROOT = "reanalysis"
XLSX = "doi_10_5061_dryad_xd2547dcw__v20200304/Supplemental_Seabury/TableS1_Final.xlsx"
GEMMA = f"{ROOT}/02_assoc/output"
THR = 5e-5

## read Table S1
## the table has one block per model, and every block after the first starts with a repeated header row
## the last rows are blank plus a note ("TissueScores = CWD-scores"), so keep only rows with a marker and a numeric P
t = pd.read_excel(XLSX)
t = t[t["Marker"].notna() & (t["Marker"] != "Marker")]
t = t[pd.to_numeric(t["P-Value"], errors="coerce").notna()]

## write the hits file used by 05 and 07
hits = pd.DataFrame({
    "trait_model": t["Trait_Model"],
    "gene":        t["Positional Candidate(s) ARS-UCD1.2"],
    "marker":      t["Marker"],
    "chrom":       t["Chromosome"],
    "pos":         t["Position"],
    "p_reported":  t["P-Value"].astype(float),
    "prop_var":    t["Proportion of Variance Explained"],
    "N":           t["Actual Sample Size"],
    "minorA":      t["Minor Allele (Test Allele)"],
    "majorA":      t["Major Allele"],
})
hits.to_csv(f"{ROOT}/00_data/tableS1_hits.tsv", sep="\t", index=False)

## Table S1 counts
print("=== authors' Table S1 ===")
print(hits.trait_model.value_counts(sort=False).to_string())
uniq = hits.drop_duplicates("marker")
n_x = (uniq.chrom.astype(str) == "X").sum()
s1_strict = set(hits.loc[hits.p_reported < THR, "marker"])
print(f"marker-model rows: {len(hits)}")
print(f"unique markers: {len(uniq)} ({len(uniq) - n_x} autosomal, {n_x} X-linked)")
print(f"unique markers with a reported P < {THR:g}: {len(s1_strict)} (largest P listed: {hits.p_reported.max():.1e})")

## our GEMMA re-runs of the same five models (autosomes + chr X, Wald test; see 02_assoc/run_gemma_2020.sh)
## plink codes chr X as 30
models = {
    "gwaa_bin_nocov":    "Binary_NoCovariates",
    "gwaa_bin_cov":      "Binary_Sex,Age,Region",
    "gwaa_bin_covscore": "Binary_Sex,Age,Region,TissueScores",
    "gwaa_scr_nocov":    "IntervalTissueScores_NoCovariates",
    "gwaa_scr_cov":      "IntervalTissueScores_Sex,Age,Region",
}
print(f"\n=== our GEMMA re-runs, P < {THR:g} ===")
ours, chrom = set(), {}
for f, name in models.items():
    d = pd.read_csv(f"{GEMMA}/{f}.assoc.txt", sep="\t")
    h = d[d.p_wald < THR]
    print(f"{name:38s}{len(h):>4d}")
    ours |= set(h.rs)
    chrom.update(dict(zip(h.rs, h.chr)))
n_x_ours = sum(1 for m in ours if chrom[m] == 30)
print(f"unique markers: {len(ours)} ({n_x_ours} X-linked)")
print(f"shared with the {len(s1_strict)} Table S1 markers at P < {THR:g}: {len(ours & s1_strict)}")
print(f"\nwrote {ROOT}/00_data/tableS1_hits.tsv")
