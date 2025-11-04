library(tableone)
load("1.process data/analysis-dataset.RDS")

df$ptra_miss = ifelse(is.na(df$ptra_score), "missing", "nonmissing")
covars = colnames(df)[grep("covariate", colnames(df))]
covars = covars[-grep("ptra", covars)]
tab3 <- CreateTableOne(vars = covars, strata = "ptra_miss" , data = df)
tab3Mat <- print(tab3, quote = FALSE, noSpaces = TRUE, printToggle = FALSE)
write.csv(tab3Mat, file = "4.process results/ptramiss.csv")