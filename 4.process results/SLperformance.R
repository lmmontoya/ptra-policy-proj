library(SuperLearner)
library(SL.ODTR)

run = F

if (run) {
  
  set.seed(8242023)
  
  load("1.process data/analysis-dataset.RDS")
  source(file = "2.analysis/to load.R")
  
  SL.library = c("SL.mean", "SL.bayesglm", "SL.glm", "SL.earth")
  
  race = "all"
  outcome = "FTAvio"
  hearing = "hear1"
  detainfail = "include"
  ptra_cutoff = "5"
  
  data = mk_data(df = df, race = race, outcome = outcome, hearing = hearing, detainfail = detainfail, ptra_cutoff = ptra_cutoff)
  
  id_cluster = data$id_cluster
  A = data$A
  d = data$d
  ptra_delta = data$ptra_delta
  delta = data$delta
  W = data[,grep("W_", colnames(data))]
  Y = data$Y_3level
  Yis0 = as.numeric(Y == "success")
  Yis1 = as.numeric(Y == "fail")
  Yis2 = as.numeric(Y == "detain throughout")
  
  g.reg_A = SuperLearner(Y = A[delta == 1], X = data.frame(W, ptra_delta = ptra_delta)[delta == 1,], SL.library = SL.library, family = "binomial", id = id_cluster[delta == 1], verbose = T)
  g.reg_delta = SuperLearner(Y = delta, X = W, SL.library = SL.library, family = "binomial", id = id_cluster)
  reg.Yis0 = SuperLearner(Y = Yis0[delta == 1 & A == d], X = data.frame(ptra_delta,W)[delta == 1 & A == d,], SL.library = SL.library, family = "binomial", id = id_cluster[delta == 1 & A == d])#, cvControl = list(V = 10L, stratifyCV = T))
  reg.Yis1.given.Yis0 = SuperLearner(Y = Yis1[delta == 1 & A == d], X = data.frame(ptra_delta,W,Yis0)[delta == 1 & A == d,], SL.library = SL.library, family = "binomial", id = id_cluster[delta == 1 & A == d])#, cvControl = list(V = 10L, stratifyCV = T), method = "method.AUC")
  
  g.reg_A_CV = CV.SuperLearner(Y = A[delta == 1], X = data.frame(W, ptra_delta = ptra_delta)[delta == 1,], SL.library = SL.library, family = "binomial", id = id_cluster[delta == 1], verbose = T)
  g.reg_delta_CV = CV.SuperLearner(Y = delta, X = W, SL.library = SL.library, family = "binomial", id = id_cluster)
  reg.Yis0_CV = CV.SuperLearner(Y = Yis0[delta == 1 & A == d], X = data.frame(ptra_delta,W)[delta == 1 & A == d,], SL.library = SL.library, family = "binomial", id = id_cluster[delta == 1 & A == d])#, cvControl = list(V = 10L, stratifyCV = T))
  reg.Yis1.given.Yis0_CV = CV.SuperLearner(Y = Yis1[delta == 1 & A == d], X = data.frame(ptra_delta,W,Yis0)[delta == 1 & A == d,], SL.library = SL.library, family = "binomial", id = id_cluster[delta == 1 & A == d])#, cvControl = list(V = 10L, stratifyCV = T), method = "method.AUC")
  
  save(g.reg_A, g.reg_delta, reg.Yis0, reg.Yis1.given.Yis0,
       g.reg_A_CV, g.reg_delta_CV, reg.Yis0_CV, reg.Yis1.given.Yis0_CV, file = "3.results/SLperformance.RData")
  
}

load("3.results/SLperformance.RData")

df = rbind(data.frame(nuis = "g.reg_delta", lib = g.reg_delta$libraryNames, coef = g.reg_delta$coef, cvRisk = g.reg_delta$cvRisk),
           data.frame(nuis = "g.reg_A", lib = g.reg_A$libraryNames, coef = g.reg_A$coef, cvRisk = g.reg_A$cvRisk),
           data.frame(nuis = "reg.Yis0", lib = reg.Yis0$libraryNames, coef = reg.Yis0$coef, cvRisk = reg.Yis0$cvRisk),
           data.frame(nuis = "reg.Yis1.given.Yis0", lib = reg.Yis1.given.Yis0$libraryNames, coef = reg.Yis1.given.Yis0$coef, cvRisk = reg.Yis1.given.Yis0$cvRisk))
rownames(df) = NULL

write.csv(df, file = "4.process results/SLperf.csv", row.names = F)


library(patchwork)
library(ggplot2)

# Explicitly capture the ggplot objects
p1 <- plot(g.reg_delta_CV)
p2 <- plot(g.reg_A_CV)
p3 <- plot(reg.Yis0_CV)
p4 <- plot(reg.Yis1.given.Yis0_CV)

# Arrange and label them A–D
combined_plot <- (p1 | p2) / (p3 | p4) +
  plot_annotation(tag_levels = "A")

ggsave("4.process results/combined_plot.png", plot = combined_plot,
       width = 10, height = 8, dpi = 300)
