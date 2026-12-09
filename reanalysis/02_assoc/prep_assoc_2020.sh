#!/bin/bash

## inputs for run_gemma_2020.sh and gcta_mlma_2020.sbatch

## Set your master path
MASTER=<dir>/Seabury_data
cd $MASTER/reanalysis/02_assoc

S=../01_structure
D=../00_data

## binary (deer_bin) and tissue score (deer_scr) as the .fam phenotype
cp $S/deer_auto.bed deer_bin.bed; cp $S/deer_auto.bim deer_bin.bim
cp $S/deer_auto.bed deer_scr.bed; cp $S/deer_auto.bim deer_scr.bim
awk -F'\t' -v OFS='\t' 'NR>1{print $1,$1,0,0,0,$7}' $D/samples.tsv > deer_bin.fam
awk -F'\t' -v OFS='\t' 'NR>1{print $1,$1,0,0,0,$6}' $D/samples.tsv > deer_scr.fam

## + chr X, for the Table S1 models
plink --bfile $D/deer --chr 1-30 --chr-set 29 --geno 0.05 --maf 0.05 --make-bed --out deer_wX
for t in bin scr; do cp deer_wX.bed deer_wX_$t.bed; cp deer_wX.bim deer_wX_$t.bim; cp deer_$t.fam deer_wX_$t.fam; done

## phenotypes for GCTA
awk -F'\t' -v OFS='\t' 'NR>1{print $1,$1,$7}' $D/samples.tsv > pheno_bin.gcta
awk -F'\t' -v OFS='\t' 'NR>1{print $1,$1,$6}' $D/samples.tsv > pheno_scr.gcta

## GEMMA covariates (and + tissue score)
awk -F'\t' 'NR>1{print 1, $4, $5, ($3=="Midwest"), ($3=="South")}' $D/samples.tsv > covar_base.txt
awk -F'\t' 'NR>1{print 1, $4, $5, ($3=="Midwest"), ($3=="South"), $6}' $D/samples.tsv > covar_score.txt

## GRM for GEMMA
zcat < $S/grm.rel.gz | tr '\t' ' ' > gemma_grm.txt
