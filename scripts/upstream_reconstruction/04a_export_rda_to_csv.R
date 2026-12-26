# Export Karimi-Lab/MDS_MOFA .Rda files to clean CSVs for Python auditing
dir.create("data/processed/audit_tables", recursive = TRUE, showWarnings = FALSE)

# 1. Shiozawa / Ogawa BMMNC 94 clinical
e1 <- new.env()
load("data/raw/github/Karimi-Lab__MDS_MOFA/Data/MDS_BMMNC_data/MDS_BMMNC_clinical_df_newCat.Rda", envir = e1)
clin_bmmnc <- e1$clinical_bmmnc
clin_bmmnc <- cbind(ID = rownames(clin_bmmnc), clin_bmmnc)
write.csv(clin_bmmnc, "data/processed/audit_tables/shiozawa_bmmnc94_clinical.csv", row.names = FALSE)

# 2. Shiozawa / Ogawa BMMNC 94 genotype (191 cols)
e2 <- new.env()
load("data/raw/github/Karimi-Lab__MDS_MOFA/Data/MDS_BMMNC_data/MDS_BMMNC_genotype_df_newCat.Rda", envir = e2)
geno_bmmnc <- e2$bmmnc_genotype
geno_bmmnc <- cbind(ID = rownames(geno_bmmnc), geno_bmmnc)
write.csv(geno_bmmnc, "data/processed/audit_tables/shiozawa_bmmnc94_genotype.csv", row.names = FALSE)

# 3. GSE19429 survival df
e3 <- new.env()
load("data/raw/github/Karimi-Lab__MDS_MOFA/Data/GSE19429_survival_df.Rda", envir = e3)
surv19429 <- as.data.frame(t(e3$surv_df))
surv19429 <- cbind(ID = rownames(surv19429), surv19429)
write.csv(surv19429, "data/processed/audit_tables/gse19429_survival.csv", row.names = FALSE)

# 4. Shiozawa BMMNC 94 & GSE114922 82 singscore/MOFA view features
e4 <- new.env()
load("data/raw/github/Karimi-Lab__MDS_MOFA/Data/merge_df_for_correlogram.Rda", envir = e4)
m94 <- as.data.frame(e4$merge_df)
m94 <- cbind(ID = rownames(m94), m94)
write.csv(m94, "data/processed/audit_tables/shiozawa_bmmnc94_transcriptome_scores.csv", row.names = FALSE)

e5 <- new.env()
load("data/raw/github/Karimi-Lab__MDS_MOFA/Data/merge_validation_for_corr.Rda", envir = e5)
m82 <- as.data.frame(e5$merge_val)
m82 <- cbind(ID = rownames(m82), m82)
write.csv(m82, "data/processed/audit_tables/gse114922_cd34_82_transcriptome_scores.csv", row.names = FALSE)

cat("Exported all Rda audit tables successfully.\n")
