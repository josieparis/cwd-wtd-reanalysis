# GCTA inputs for run_gcta_h2_2020.sh (807 deer, PLINK GRM)

library(dplyr)

## working dir
setwd("<dir>/Seabury_data")

OUT  <- "reanalysis2022/cluster_h2/gcta_2020"
NSNP <- 124020          # as used, not used by --reml

## GRM to GCTA binary
ids <- read.table("reanalysis/01_structure/grm.rel.id", stringsAsFactors = FALSE)
K   <- as.matrix(read.table(gzfile("reanalysis/01_structure/grm.rel.gz")))
stopifnot(nrow(K) == ncol(K), nrow(K) == nrow(ids), isSymmetric(unname(K), tol = 1e-6))
lt  <- K[upper.tri(K, diag = TRUE)]
con <- file(file.path(OUT, "deer2020.grm.bin"), "wb");   writeBin(lt, con, size = 4); close(con)
con <- file(file.path(OUT, "deer2020.grm.N.bin"), "wb"); writeBin(rep(NSNP, length(lt)), con, size = 4); close(con)
write.table(ids, file.path(OUT, "deer2020.grm.id"), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")

## phenotypes and covariates
s <- read.delim("reanalysis/00_data/samples.tsv", colClasses = "character")
s <- s[match(ids$V2, s$clean_id), ]
w <- function(d, f) write.table(d, file.path(OUT, f), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
w(s %>% transmute(FID = clean_id, IID = clean_id, binary),        "pheno_bin.txt")
w(s %>% transmute(FID = clean_id, IID = clean_id, score),         "pheno_scr.txt")
w(s %>% transmute(FID = clean_id, IID = clean_id, sex_raw, region), "covar_region.txt")
w(s %>% transmute(FID = clean_id, IID = clean_id, age),           "qcovar_age.txt")
w(s %>% transmute(FID = clean_id, IID = clean_id, age, score),    "qcovar_agescore.txt")
cat(sprintf("wrote deer2020.grm.* (%d deer) and phenotype/covariate files to %s\n", nrow(K), OUT))
