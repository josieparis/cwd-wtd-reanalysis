#!/usr/bin/env python3
## GEMMA input files for the 2022 cohort (BIMBAM genotypes, phenotype, covariates) from the genotype file on stdin
## GEMMA makes its own centred GRM (-gk), a check on the rrBLUP/GCTA h2 that use the VanRaden GRM
## writes reanalysis2022/cluster_h2/gemma/{geno.bimbam, pheno*.txt, covar_*.txt}
import sys, csv, os
import numpy as np

## run from the main project folder:
## unzip -p doi_10_5061_dryad_wh70rxwnt__v20220622.zip 1170_WTD_GWAAs_IncludingGxE.tsv | python3 reanalysis2022/scripts/build_gemma_inputs.py
D   = "doi_10_5061_dryad_wh70rxwnt__v20220622"
OUT = "reanalysis2022/cluster_h2/gemma"
os.makedirs(OUT, exist_ok=True)

## autosomal markers and metadata (age, farm)
auto = set(r["Variant"] for r in csv.DictReader(open(f"{D}/MarkerMap.tsv"), delimiter="\t")
           if str(r["Chromosome"]) in {str(i) for i in range(1, 30)})
md = {r["CMSID"]: r for r in csv.DictReader(open(f"{D}/metadata_1170_clean.csv"))}

## read genotypes from stdin
hdr = sys.stdin.readline().rstrip("\n").split("\t")
idx = [i for i, m in enumerate(hdr) if i >= 4 and m in auto]
markers = [hdr[i] for i in idx]
ids = []; regs = []; sexes = []; bins = []; rows = []
for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    ids.append(f[0]); regs.append(f[1]); sexes.append(f[2]); bins.append(f[3])
    rows.append([f[i] for i in idx])
    if len(ids) % 200 == 0:
        print(f"[prep] {len(ids)} deer", file=sys.stderr, flush=True)

## genotype matrix, keep SNPs with MAF > 0.01
n = len(ids); M = len(markers)
G = np.empty((n, M), dtype=np.float32)
for i, r in enumerate(rows):
    G[i] = [np.nan if x == "?" else float(x) for x in r]
del rows
p = np.nanmean(G, 0) / 2.0
keep = np.where((p > 0.01) & (p < 0.99) & np.isfinite(p))[0]
G = G[:, keep]; markers = [markers[k] for k in keep]; M = len(markers)
print(f"[prep] {n} deer x {M} polymorphic autosomal SNPs", file=sys.stderr, flush=True)

## genotypes
with open(f"{OUT}/geno.bimbam", "w") as g:               # rs, alleleA, alleleB, dosages
    for j in range(M):
        vals = ",".join("NA" if np.isnan(v) else f"{v:.0f}" for v in G[:, j])
        g.write(f"{markers[j]},A,B,{vals}\n")

## phenotype (NA if missing)
with open(f"{OUT}/pheno.txt", "w") as fp:
    for b in bins:
        fp.write((b if b in ("0", "1") else "NA") + "\n")

## covariates: intercept only; + sex, age and region; + sex, age and farm (farms with >= 10 deer)
## missing sex/age get a placeholder in the covar files (those deer are NA in pheno_region/pheno_farm)
known = [b in ("0", "1") for b in bins]
regset = ["East", "Midwest", "South"]                    # East = reference level
farm_n = {}
for k, i in enumerate(ids):
    fm = md.get(i, {}).get("Region_Farm", "")
    if known[k] and fm: farm_n[fm] = farm_n.get(fm, 0) + 1
big = sorted(f for f, c in farm_n.items() if c >= 10)    # 16 farms
getage = lambda i: md.get(i, {}).get("Age_OG", "")
mage = float(np.mean([float(getage(i)) for i in ids if getage(i) not in ("", "NA")]))
with open(f"{OUT}/covar_intercept.txt", "w") as c0, open(f"{OUT}/covar_region.txt", "w") as cr, \
     open(f"{OUT}/covar_farm.txt", "w") as cf, open(f"{OUT}/pheno_region.txt", "w") as pr, \
     open(f"{OUT}/pheno_farm.txt", "w") as pf, open(f"{OUT}/pheno_grm.txt", "w") as pg:
    for k, i in enumerate(ids):
        fm = md.get(i, {}).get("Region_Farm", ""); a = getage(i)
        has_sex = sexes[k] in ("0", "1"); has_age = a not in ("", "NA")
        sx = sexes[k] if has_sex else "0"; ag = float(a) if has_age else mage
        c0.write("1\n")
        rd = "\t".join("1" if regs[k] == r else "0" for r in regset[1:])
        cr.write(f"1\t{sx}\t{ag:.2f}\t{rd}\n")
        fd = "\t".join("1" if fm == ff else "0" for ff in big[1:])
        cf.write(f"1\t{sx}\t{ag:.2f}\t{fd}\n")
        ok = known[k] and has_sex and has_age
        pr.write((bins[k] if ok and regs[k] else "NA") + "\n")
        pf.write((bins[k] if ok and fm in big else "NA") + "\n")
        pg.write((bins[k] if known[k] else "0") + "\n")   # for the GRM

print(f"[prep] wrote geno.bimbam ({M} SNPs), 4 pheno files and 3 covar files "
      f"(region: 2 dummies; farm: {len(big)-1} dummies for {len(big)} farms)", file=sys.stderr)
