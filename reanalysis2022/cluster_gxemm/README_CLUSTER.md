GxEMM runs (Tables 4-5, Supplementary Table 5, Fig 4a), run on Alpine with R 4.5.3

K_1170.bin and cov_1170.csv (and K_807.bin and cov_807.csv in cluster_gxemm_2020) are made by build_K_from_plink.R.
GxEMM 1.0 is from https://github.com/andywdahl/gxemm (R CMD INSTALL gxemm_1.0.tar.gz, needs msm), and ldak5.linux
from the same repo goes in this folder. LDAK is only used as the solver (--pcgc / --reml) on our GRMs.

sbatch submit_gxemm_all.sh     # 2022 region, farm and farm-adjusted models, ~35 min
Rscript run_gxemm_2020.R       # 2020, in cluster_gxemm_2020

The PCGC standard errors (and so the liability-scale P values) change a little between runs, the point estimates don't.
