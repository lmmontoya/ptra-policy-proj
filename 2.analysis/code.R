library(SuperLearner)
library(SL.ODTR)

set.seed(8242023)

load("1.process data/analysis-dataset.RDS")
source(file = "2.analysis/to load.R")

SL.library = c("SL.mean", "SL.bayesglm", "SL.glm", "SL.earth")

race = c("all", "black", "white")
outcome = c("FTAvio", "FTAany", "vio", "any")
hearing = c("hear1", "hear2")
ptra_cutoff = c("4", "5")
detainfail = c("include", "exclude")

combos = expand.grid(race = race, outcome = outcome, hearing = hearing, ptra_cutoff = ptra_cutoff, detainfail = detainfail, stringsAsFactors = F)

res_fun = function(i) {
  
  print(paste("start", i))
  data = mk_data(df = df, race = combos$race[i], outcome = combos$outcome[i], hearing = combos$hearing[i], detainfail = combos$detainfail[i], ptra_cutoff = combos$ptra_cutoff[i])
  res = list()
  res$int_res = intmiss_fun(data = data, SL.library = SL.library)
  print(paste("int_res done", i))
  res$cond_res = condmiss_fun(data = data, SL.library = SL.library)
  print(paste("cond_res done", i))
  return(res)
  
}

res = lapply(1:nrow(combos), res_fun)
names(res) = apply(combos, 1, paste, collapse="_")
  
save(res, file = "3.results/results.RData")