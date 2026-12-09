#!/bin/bash

## PLINK steps for the 2022 dataset: plink files, GRM, GRM without chr13 (PRNP), PCA, dosages and the Fig S1 SNP sample

## Set your master path
MASTER=<dir>/Seabury_data
cd $MASTER

WORK_DIR=reanalysis2022/work
B=$WORK_DIR/deer2022
S=reanalysis2022/01_structure
mkdir -p $WORK_DIR $S

## plink files from the Dryad genotypes (120,020 autosomal SNPs)
unzip -p doi_10_5061_dryad_wh70rxwnt__v20220622.zip 1170_WTD_GWAAs_IncludingGxE.tsv | python3 reanalysis2022/scripts/build_bed_2022.py $B
plink --tfile $B --chr-set 29 --make-bed --out $B

## GRM (VanRaden), autosomes, geno 0.05, maf 0.01 (119,962 SNPs)
plink --bfile $B --chr 1-29 --chr-set 29 --geno 0.05 --maf 0.01 --make-rel square gz --out $S/grm2022

## same GRM without chr13 (115,272 SNPs), for the polygenic remainder in Fig 3
plink --bfile $B --chr 1-29 --chr-set 29 --geno 0.05 --maf 0.01 --not-chr 13 --make-rel square gz --out $S/grm2022_no13

## PCA (Fig 1a)
plink --bfile $B --chr 1-29 --chr-set 29 --geno 0.05 --maf 0.01 --pca 20 --out $S/pca2022

## QC'd fileset (119,962 SNPs) and dosages for make_fig2_data.py
plink --bfile $B --chr 1-29 --chr-set 29 --geno 0.05 --maf 0.01 --make-bed --out $WORK_DIR/deer2022_qc
cp $WORK_DIR/deer2022_qc.bim $S/deer2022_qc.bim
plink --bfile $WORK_DIR/deer2022_qc --chr-set 29 --recode A --out $WORK_DIR/deer2022

## Fig S1: 20,000 shared SNPs (seed 42) as 2020 dosages
python3 - <<'PY'
import random
a = set(l.split('\t')[1] for l in open('reanalysis/00_data/deer.bim'))
b = set(l.split('\t')[1] for l in open('reanalysis2022/01_structure/deer2022_qc.bim'))
random.seed(42)
samp = sorted(random.sample(sorted(a & b), 20000))
open('reanalysis2022/work/figS1_snplist.txt', 'w').write('\n'.join(samp) + '\n')
PY
plink --bfile reanalysis/00_data/deer --chr-set 30 no-xy --extract $WORK_DIR/figS1_snplist.txt --recode A --out $WORK_DIR/geno2020
