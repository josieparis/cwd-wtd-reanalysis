[![DOI](https://zenodo.org/badge/github/1403645275.svg)](https://doi.org/10.5281/zenodo.24848507)

#### GitHub repo containing scripts pertaining to the article:

## Confounding of relatedness and exposure invalidates current polygenic genomic predictions for chronic wasting disease in white-tailed deer

#### Josephine R Paris, Aaron Westmoreland, Marty Kardos, W. Chris Funk, Jennifer L Malmberg

Archived under the Zenodo DOI: [10.5281/zenodo.24848507](https://doi.org/10.5281/zenodo.24848507)

----------------------------------------------------------

We re-analysed the data from two studies of chronic wasting disease (CWD) in farmed white-tailed deer:

| Dataset | Deer | Study | Data |
| ------------- | ------------- | ------------- | ------------- |
| 2020 | 807 | Seabury et al. 2020, G3 10:1433 | https://doi.org/10.5061/dryad.xd2547dcw |
| 2022 | 1,170 | Seabury et al. 2022, G3 12:jkac109 | https://doi.org/10.5061/dryad.wh70rxwnt |

781 of the 807 deer from 2020 are also in the 2022 dataset.

Download both Dryad deposits into the main project folder (`Seabury_data`). Keep the zips and unzip each into a folder of the same name (and `Supplemental_Seabury.zip` inside the 2020 one). The R scripts set the working directory at the top (`setwd("<dir>/Seabury_data")`), the shell scripts use `MASTER=<dir>/Seabury_data`, and the python scripts are run from the main project folder.

Rough run order: the data set-up scripts first (`00_build_dataset.py`, `00b_plink_2020.sh`, `build_grm_807.py`, `prep_metadata_2022.py`, `build_grm_1170.py`, `plink_2022.sh`), then the inputs for the cluster runs and the cluster runs, then the analysis scripts, and the `build_table*.R` and `fig*.R` scripts last.

### Folders

| Folder | Contents |
| ------------- | ------------- |
| `reanalysis/scripts` | 2020 dataset: data set-up, plink, PCA, association, genomic prediction |
| `reanalysis/02_assoc` | 2020 GEMMA and GCTA association runs |
| `reanalysis2022/scripts` | 2022 dataset analyses, and the scripts for the figures and tables |
| `reanalysis2022/cluster_h2` | GCTA and GEMMA heritability (run on the cluster) |
| `reanalysis2022/cluster_gxemm`, `cluster_gxemm_2020` | GxEMM gene-by-environment models (run on the cluster) |
| `reanalysis2022/mlma_results` | 2022 GCTA association runs (run on the cluster) |
| `MANUSCRIPT_tables` | table outputs and the supplementary table README |

GCTA and LDAK (used by GxEMM) were run on a Linux cluster. GxEMM is from https://github.com/andywdahl/gxemm.

### Scripts for each table and figure

| Manuscript | Script |
| ------------- | ------------- |
| Fig 1 and Results section 1 | `coresidency.R`, `fig1_structure.R` |
| Table 1 | `build_table1.R` (association runs in `reanalysis/02_assoc`, `cluster_h2/gemma`, `mlma_results`) |
| Table 2, Fig 2a,c | `prediction_lofo.R`, `build_table2.R`, `fig2_prediction_collapse.R` |
| Fig 2b | `relatedness_binned_auc.R` |
| Fig 2d | `within_vs_across_region.R` |
| Fig 3 | `prnp_vs_gebv_threeway.R`, `fig3_prnp_vs_gebv.R` |
| AUC ceiling | `auc_ceiling_wray.R` |
| Table 3 | `build_table3.R`, `h2_with_se.R` |
| Table 4 | `build_table4.R` |
| Table 5, Supplementary Table 5 | `build_table5.R` (GxEMM runs in `cluster_gxemm`) |
| Fig 4 | `fig4_heritability.R` |
| Supplementary Tables 1-4 | `build_supp_tables.R` |
| Supplementary Fig 1 | `figS1_concordance_compute.py`, `fig_s1_concordance.R` |
| Supplementary Fig 2, Supplementary Table 3 | `fig2_calibration.R`, `make_fig2_data.py`, `reanalysis/scripts/04_gwas_lambda.py` |
| Recount of the 2020 study's Table S1 (and `reanalysis/00_data/tableS1_hits.tsv`, used by `05_attenuation_qq.py` and `07_mlma_loco.py`) | `reanalysis/scripts/14_tableS1_recount.py` |
| Associated SNPs at P < 5×10⁻⁵ per model | `reanalysis/scripts/13_threshold_counts.py` |
| Tissue score as a covariate | `tissue_score_covariate.R` |
| Within-farm attenuation | `within_farm_attenuation.R` |
| Winner's curse, PRNP effect size | `reanalysis/scripts/06_winners_curse.py` |
| PRNP in the 2022 deer carried over from 2020 vs new deer | `prnp_carried_vs_new.R` |
| ARSB heterogeneity in the authors' meta-analyses | `arsb_heterogeneity.R` |
| 2020 prediction (Supplementary Table 4) | `reanalysis/scripts/12_table1_reproduce.R` |

### Software

PLINK v1.90b6.24, GEMMA 0.98.5, GCTA 1.94.1, GxEMM 1.0 with LDAK 5, R 4.5.2 (cluster: R 4.5.3), Python 3.9.12.
R packages: rrBLUP 4.6.3, pROC 1.19.0.1, MASS, data.table, readxl, ggplot2, patchwork, dplyr, ggrepel, ggtext, ragg, scales.
