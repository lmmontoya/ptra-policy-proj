# make analytic datasets
mk_data = function(df, race, outcome, hearing, detainfail, ptra_cutoff) {
  
  if (race == "black") {
    df = df[df$covariate18_black == "Black",]
    df$covariate18_black = NULL
  } else if (race == "white") {
    df = df[df$covariate18_black == "White",]
    df$covariate18_black = NULL
  }
  
  if (hearing == "hear2") {
    df = df[df$hear2 == "yes",]
  }
  
  name_Y_3level = paste0("outcome_", hearing, "_", outcome)
  name_Y_count = paste0("numdays_detained_", hearing, "_", outcome)
  
  if (detainfail == "include") {
    df[which(df[,name_Y_3level] == "detain - fail"), name_Y_3level] = "fail"
    df[,name_Y_3level] = as.factor(as.character(df[,name_Y_3level]))
  } else if (detainfail == "exclude") {
    df = df[df[,name_Y_3level] != "detain - fail",]
    df[,name_Y_3level] = as.factor(as.character(df[,name_Y_3level]))
  }
  
  id_cluster = paste0("d", df$district, "j", df$judge)
  
  W = df[,colnames(df)[grep("covariate", colnames(df))]]
  colnames(W) = paste0("W_", substr(colnames(W), start = unlist(gregexpr('_', colnames(W))) + 1, stop = nchar(colnames(W))))
  if (hearing == "hear2") {
    W = data.frame(W, W_decision_hear1 = df$decision_hear1)
  }
  
  A = ifelse(df[,paste0("decision_", hearing)] == "R", 1, 0) 
  d = ifelse(df$ptra_score < as.numeric(ptra_cutoff), 1, 0)
  delta = as.numeric(!is.na(d))
  
  Y_3level = df[,name_Y_3level]
  Y_count = df[,name_Y_count]
  
  toreturn = data.frame(id_cluster = id_cluster, W, A = A, ptra_delta = df$ptra_score, delta = delta, d = d, Y_3level = Y_3level, Y_count = Y_count)
  return(toreturn)
  
}

# generate results for conditional on missingness
condmiss_fun = function(data, SL.library) {
  
  data = data[!is.na(data$d),]
  
  id_cluster = data$id_cluster
  A = data$A
  d = data$d
  W = data[,grep("W_", colnames(data))]
  W$W_ptrascore = data$ptra_delta
  
  g.reg = SuperLearner(Y = A, X = W, SL.library = SL.library, family = "binomial", id = id_cluster, verbose = T)#, cvControl = list(V = 10L, stratifyCV = T), method = "method.AUC")
  g1W = predict(g.reg, type = "response")$pred
  g0W = 1-g1W 
  gAW = ifelse(A == 1, g1W, g0W)
  gAW[gAW<0.001] <- 0.001
  
  print("cond - gAW done")
  
  # another function could start here - for 3-level outcome
  threelevel_condmiss_res = threelevel_condmiss(id_cluster = id_cluster, A = A, d = d, W = W, Y = data$Y_3level, gAW = gAW, SL.library = SL.library)
  names(threelevel_condmiss_res) = paste0("THREELEVEL_CONDMISS_", names(threelevel_condmiss_res))
  
  print("cond - 3 level done")
  
  count_condmiss_res = count_condmiss(id_cluster = id_cluster, A = A, d = d, W = W, Y = data$Y_count, gAW = gAW, SL.library = SL.library)
  names(count_condmiss_res) = paste0("COUNT_CONDMISS_", names(count_condmiss_res))
  
  print("cond - count done")
  
  toreturn = list(threelevel_condmiss_res = threelevel_condmiss_res,
                  count_condmiss_res = count_condmiss_res,
                  gAW = gAW)
  return(toreturn)
  
}


# 3-level outcomes, for conditional on missingness analysis
threelevel_condmiss = function(id_cluster, A, d, W, Y, gAW, SL.library) {
  
  Yis0 = as.numeric(Y == "success")
  Yis1 = as.numeric(Y == "fail")
  Yis2 = as.numeric(Y == "detain throughout")
  
  reg.Yis0 = SuperLearner(Y = Yis0, X = data.frame(A,W), SL.library = SL.library, family = "binomial", id = id_cluster)#, cvControl = list(V = 10L, stratifyCV = T))
  reg.Yis1.given.Yis0 = SuperLearner(Y = Yis1, X = data.frame(A,W,Yis0), SL.library = SL.library, family = "binomial", id = id_cluster)#, cvControl = list(V = 10L, stratifyCV = T), method = "method.AUC")
  
  # Probability Y is 0 (crime)
  Qd.Yis0 = predict(reg.Yis0, newdata = data.frame(A=d,W), type = "response")$pred * (1-predict(reg.Yis1.given.Yis0, newdata = data.frame(A=d,W,Yis0=1), type = "response")$pred)
  ProbYis0.d.obj = tmle.d.fun(A = A, Y = Yis0, d = d, Qd = Qd.Yis0, gAW = gAW, ab = range(Yis0))
  psi_probYis0_d = ProbYis0.d.obj$psi
  ci_probYis0_d = psi_probYis0_d + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(ProbYis0.d.obj$IC)/length(A)))
  psi_probYis0_A =  mean(Yis0)
  IC_Yis0_A = Yis0 - psi_probYis0_A
  ci_probYis0_A = psi_probYis0_A + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(IC_Yis0_A)/length(A)))
  psi_contrast_probYis0_dvsA = psi_probYis0_d - psi_probYis0_A
  var_contrast_probYis0_dvsA = as.numeric(var(ProbYis0.d.obj$IC - IC_Yis0_A)/length(A))
  ci_contrast_probYis0_dvsA = psi_contrast_probYis0_dvsA + c(-1,1)*qnorm(0.975)*sqrt(var_contrast_probYis0_dvsA)
  
  # Probability Y is 1 (no crime)
  Qd.Yis1 = (1 - predict(reg.Yis0, newdata = data.frame(A=d,W), type = "response")$pred) * predict(reg.Yis1.given.Yis0, newdata = data.frame(A=d,W,Yis0=0), type = "response")$pred
  ProbYis1.d.obj = tmle.d.fun(A = A, Y = Yis1, d = d, Qd = Qd.Yis1, gAW = gAW, ab = range(Yis1))
  psi_probYis1_d = ProbYis1.d.obj$psi
  ci_probYis1_d = psi_probYis1_d + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(ProbYis1.d.obj$IC)/length(A)))
  psi_probYis1_A =  mean(Yis1)
  IC_Yis1_A = Yis1 - psi_probYis1_A
  ci_probYis1_A = psi_probYis1_A + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(IC_Yis1_A)/length(A)))
  psi_contrast_probYis1_dvsA = psi_probYis1_d - psi_probYis1_A
  var_contrast_probYis1_dvsA = as.numeric(var(ProbYis1.d.obj$IC - IC_Yis1_A)/length(A))
  ci_contrast_probYis1_dvsA = psi_contrast_probYis1_dvsA + c(-1,1)*qnorm(0.975)*sqrt(var_contrast_probYis1_dvsA)
  
  # Probability Y is 2 (detention)
  Qd.Yis2 = (1 - predict(reg.Yis0, newdata = data.frame(A=d,W), type = "response")$pred) * (1 - predict(reg.Yis1.given.Yis0, newdata = data.frame(A=d,W,Yis0=0), type = "response")$pred)
  ProbYis2.d.obj = tmle.d.fun(A = A, Y = Yis2, d = d, Qd = Qd.Yis2, gAW = gAW, ab = range(Yis2))
  psi_probYis2_d = ProbYis2.d.obj$psi
  ci_probYis2_d = psi_probYis2_d + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(ProbYis2.d.obj$IC)/length(A)))
  psi_probYis2_A =  mean(Yis2)
  IC_Yis2_A = Yis2 - psi_probYis2_A
  ci_probYis2_A = psi_probYis2_A + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(IC_Yis2_A)/length(A)))
  psi_contrast_probYis2_dvsA = psi_probYis2_d - psi_probYis2_A
  var_contrast_probYis2_dvsA = as.numeric(var(ProbYis2.d.obj$IC - IC_Yis2_A)/length(A))
  ci_contrast_probYis2_dvsA = psi_contrast_probYis2_dvsA + c(-1,1)*qnorm(0.975)*sqrt(var_contrast_probYis2_dvsA)
  
  toreturn = c(psi_probYis0_d = psi_probYis0_d, 
               ci_probYis0_d = ci_probYis0_d,
               psi_probYis0_A = psi_probYis0_A, 
               ci_probYis0_A = ci_probYis0_A,
               psi_contrast_probYis0_dvsA = psi_contrast_probYis0_dvsA,
               var_contrast_probYis0_dvsA = var_contrast_probYis0_dvsA,
               ci_contrast_probYis0_dvsA = ci_contrast_probYis0_dvsA,
               psi_probYis1_d = psi_probYis1_d,
               ci_probYis1_d = ci_probYis1_d,
               psi_probYis1_A = psi_probYis1_A, 
               ci_probYis1_A = ci_probYis1_A,
               psi_contrast_probYis1_dvsA = psi_contrast_probYis1_dvsA,
               var_contrast_probYis1_dvsA = var_contrast_probYis1_dvsA,
               ci_contrast_probYis1_dvsA = ci_contrast_probYis1_dvsA,
               psi_probYis2_d = psi_probYis2_d,
               ci_probYis2_d = ci_probYis2_d,
               psi_probYis2_A = psi_probYis2_A, 
               ci_probYis2_A = ci_probYis2_A,
               psi_contrast_probYis2_dvsA = psi_contrast_probYis2_dvsA,
               var_contrast_probYis2_dvsA = var_contrast_probYis2_dvsA,
               ci_contrast_probYis2_dvsA = ci_contrast_probYis2_dvsA)
  
  return(toreturn)
  
}


# count outcomes, for conditional on missingness analysis
count_condmiss = function(W, d, A, Y, id_cluster, SL.library, gAW) {
  
  reg.Y = SuperLearner(Y = Y, X = data.frame(A,W), SL.library = SL.library, family = "gaussian", id = id_cluster)#, cvControl = list(V = 10L, stratifyCV = T))
  
  Qd.Y = predict(reg.Y, newdata = data.frame(A=d,W), type = "response")$pred 
  EY.d.obj = tmle.d.fun(A = A, Y = Y, d = d, Qd = Qd.Y, gAW = gAW, ab = range(Y))
  psi_EY_d = EY.d.obj$psi
  ci_EY_d = psi_EY_d + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(EY.d.obj$IC)/length(A)))
  psi_EY_A = mean(Y)
  IC_YA = Y - psi_EY_A
  ci_EY_A = psi_EY_A + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(IC_YA)/length(A)))
  psi_contrast_EY_dvsA = psi_EY_d - psi_EY_A
  var_contrast_EY_dvsA = as.numeric(var(EY.d.obj$IC - IC_YA)/length(A))
  ci_contrast_EY_dvsA = psi_contrast_EY_dvsA + c(-1,1)*qnorm(0.975)*sqrt(var_contrast_EY_dvsA)
  
  toreturn = c(psi_EYd = psi_EY_d, 
               ci_EYd = ci_EY_d,
               psi_EYA = psi_EY_A, 
               ci_EYA = ci_EY_A,
               psi_contrast_EYdvsA = psi_contrast_EY_dvsA,
               var_contrast_EYdvsA = var_contrast_EY_dvsA,
               ci_contrast_EYdvsA = ci_contrast_EY_dvsA)
  return(toreturn)
  
}


# generate results for intervening on missingness
intmiss_fun = function(data, SL.library) {
  
  id_cluster = data$id_cluster
  A = data$A
  d = data$d
  ptra_delta = data$ptra_delta
  delta = data$delta
  W = data[,grep("W_", colnames(data))]
  
  g.reg_A = SuperLearner(Y = A[delta == 1], X = data.frame(W, ptra_delta = ptra_delta)[delta == 1,], SL.library = SL.library, family = "binomial", id = id_cluster[delta == 1], verbose = T)
  g1_A = predict(g.reg_A, newdata = data.frame(W, ptra_delta = ifelse(is.na(ptra_delta), 999, ptra_delta)), type = "response")$pred
  gA = ifelse(A == 1, g1_A, 1 - g1_A)
  gA[gA<0.001] <- 0.001
  
  print("int - gA done")
  
  g.reg_delta = SuperLearner(Y = delta, X = W, SL.library = SL.library, family = "binomial", id = id_cluster)
  g1_delta = predict(g.reg_delta, type = "response")$pred
  gdelta = ifelse(delta == 1, g1_delta, 1 - g1_delta)
  gdelta[gdelta<0.001] <- 0.001
  
  print("int - gdelta done")
  
  # another function could start here - for 3-level outcome
  threelevel_intmiss_res = threelevel_indmiss(W = W, d = d, A = A, ptra_delta = ptra_delta, delta = delta, Y = data$Y_3level, id_cluster = id_cluster, SL.library = SL.library, gA = gA, gdelta = gdelta)
  names(threelevel_intmiss_res) = paste0("THREELEVEL_INTMISS_", names(threelevel_intmiss_res))
  
  print("int - 3 level done")
  
  count_intmiss_res = count_indmiss(W = W, d = d, A = A, ptra_delta = ptra_delta, delta = delta, Y = data$Y_count, id_cluster = id_cluster, SL.library = SL.library, gA = gA, gdelta = gdelta)
  names(count_intmiss_res) = paste0("COUNT_INTMISS_", names(count_intmiss_res))
  
  print("int - count done")
  
  toreturn = list(threelevel_intmiss_res = threelevel_intmiss_res,
                  count_intmiss_res = count_intmiss_res,
                  gA = gA, gdelta = gdelta)
  return(toreturn)
  
}


# tmle intervening on delta and A = d
tmle.delta.d.fun = function(W, A, delta, Y, d, Qd.inner, gA, gdelta, ab, id_cluster) {
  
  Y01 = (Y-min(ab))/diff(ab)
  Qd.inner.01 = (Qd.inner-min(ab))/diff(ab)
  Qd.inner.01[Qd.inner.01>0.999] <- 0.999
  Qd.inner.01[Qd.inner.01<0.001] <- 0.001
  
  H1 = as.numeric(A == d & delta == 1)/(gA*gdelta)
  H2 = as.numeric(delta == 1)/gdelta
  
  logitQ1 = qlogis(as.numeric(Qd.inner.01))
  Q.reg.update1 = glm(Y01 ~ offset(logitQ1), family = "binomial", weights = H1)
  Q.pred.update1 = plogis(Q.reg.update1$coefficient + logitQ1)
  
  Q.reg2 = SuperLearner(Y = Q.pred.update1[delta == 1], X = W[delta == 1,], SL.library = SL.library, family = "binomial", id = id_cluster[delta == 1])
  Q.predict2 = as.numeric(predict(Q.reg2, newdata = W, type = "response")$pred)
  
  logitQ2 = qlogis(Q.predict2)
  Q.reg.update2 = glm(Q.pred.update1 ~ offset(logitQ2), family = "binomial", weights = H2)
  Q.pred.update2 <- plogis(Q.reg.update2$coefficient + logitQ2)
  
  Psi_TMLE = mean(Q.pred.update2*diff(ab)+min(ab))
  
  Q.pred.update2_rescale = Q.pred.update2*diff(ab)+min(ab)
  Q.pred.update1_rescale = Q.pred.update1*diff(ab)+min(ab)
  
  D0 = Q.pred.update2_rescale - Psi_TMLE
  D1 = H2*(ifelse(is.na(Q.pred.update1_rescale), 999, Q.pred.update1_rescale) - Q.pred.update2_rescale)
  DK = H1*(Y - ifelse(is.na(Q.pred.update1_rescale), 999, Q.pred.update1_rescale))
  
  IC = D0 + D1 + DK
  
  return(list(psi = Psi_TMLE, IC = IC))
  
}


# 3-level outcomes, for intervening on missingness analysis
threelevel_indmiss = function(W, d, A, ptra_delta, delta, Y, SL.library, gA, gdelta, id_cluster) {
  
  Yis0 = as.numeric(Y == "success")
  Yis1 = as.numeric(Y == "fail")
  Yis2 = as.numeric(Y == "detain throughout")
  
  reg.Yis0 = SuperLearner(Y = Yis0[delta == 1 & A == d], X = data.frame(ptra_delta,W)[delta == 1 & A == d,], SL.library = SL.library, family = "binomial", id = id_cluster[delta == 1 & A == d])#, cvControl = list(V = 10L, stratifyCV = T))
  reg.Yis1.given.Yis0 = SuperLearner(Y = Yis1[delta == 1 & A == d], X = data.frame(ptra_delta,W,Yis0)[delta == 1 & A == d,], SL.library = SL.library, family = "binomial", id = id_cluster[delta == 1 & A == d])#, cvControl = list(V = 10L, stratifyCV = T), method = "method.AUC")
  
  # Probability Y is 0 (crime)
  Qd.Yis0.predict1 = predict(reg.Yis0, newdata = data.frame(ptra_delta,W), type = "response")$pred * (1-predict(reg.Yis1.given.Yis0, newdata = data.frame(ptra_delta,W,Yis0=1), type = "response")$pred)
  ProbYis0.d.obj = tmle.delta.d.fun(W = W, A = A, delta = delta, Y = Yis0, d = d, Qd.inner = Qd.Yis0.predict1, gA = gA, gdelta = gdelta, ab = range(Yis0), id_cluster = id_cluster)
  psi_probYis0_d = ProbYis0.d.obj$psi
  ci_probYis0_d = psi_probYis0_d + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(ProbYis0.d.obj$IC)/length(A)))
  psi_probYis0_A =  mean(Yis0)
  IC_Yis0_A = Yis0 - psi_probYis0_A
  ci_probYis0_A = psi_probYis0_A + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(IC_Yis0_A)/length(A)))
  psi_contrast_probYis0_dvsA = psi_probYis0_d - psi_probYis0_A
  var_contrast_probYis0_dvsA = as.numeric(var(ProbYis0.d.obj$IC - IC_Yis0_A)/length(A))
  ci_contrast_probYis0_dvsA = psi_contrast_probYis0_dvsA + c(-1,1)*qnorm(0.975)*sqrt(var_contrast_probYis0_dvsA)
  
  # Probability Y is 1 (no crime)
  Qd.Yis1.predict1 = (1 - predict(reg.Yis0, newdata = data.frame(ptra_delta,W), type = "response")$pred) * predict(reg.Yis1.given.Yis0, newdata = data.frame(ptra_delta,W,Yis0=1), type = "response")$pred
  ProbYis1.d.obj = tmle.delta.d.fun(W = W, A = A, delta = delta, Y = Yis1, d = d, Qd.inner = Qd.Yis1.predict1, gA = gA, gdelta = gdelta, ab = range(Yis1), id_cluster = id_cluster)
  psi_probYis1_d = ProbYis1.d.obj$psi
  ci_probYis1_d = psi_probYis1_d + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(ProbYis1.d.obj$IC)/length(A)))
  psi_probYis1_A =  mean(Yis1)
  IC_Yis1_A = Yis1 - psi_probYis1_A
  ci_probYis1_A = psi_probYis1_A + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(IC_Yis1_A)/length(A)))
  psi_contrast_probYis1_dvsA = psi_probYis1_d - psi_probYis1_A
  var_contrast_probYis1_dvsA = as.numeric(var(ProbYis1.d.obj$IC - IC_Yis1_A)/length(A))
  ci_contrast_probYis1_dvsA = psi_contrast_probYis1_dvsA + c(-1,1)*qnorm(0.975)*sqrt(var_contrast_probYis1_dvsA)
  
  # Probability Y is 2 (detention)
  Qd.Yis2.predict1 = (1 - predict(reg.Yis0, newdata = data.frame(ptra_delta,W), type = "response")$pred) * (1 - predict(reg.Yis1.given.Yis0, newdata = data.frame(ptra_delta,W,Yis0=1), type = "response")$pred)
  ProbYis2.d.obj = tmle.delta.d.fun(W = W, A = A, delta = delta, Y = Yis2, d = d, Qd.inner = Qd.Yis2.predict1, gA = gA, gdelta = gdelta, ab = range(Yis2), id_cluster = id_cluster)
  psi_probYis2_d = ProbYis2.d.obj$psi
  ci_probYis2_d = psi_probYis2_d + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(ProbYis2.d.obj$IC)/length(A)))
  psi_probYis2_A =  mean(Yis2)
  IC_Yis2_A = Yis2 - psi_probYis2_A
  ci_probYis2_A = psi_probYis2_A + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(IC_Yis2_A)/length(A)))
  psi_contrast_probYis2_dvsA = psi_probYis2_d - psi_probYis2_A
  var_contrast_probYis2_dvsA = as.numeric(var(ProbYis2.d.obj$IC - IC_Yis2_A)/length(A))
  ci_contrast_probYis2_dvsA = psi_contrast_probYis2_dvsA + c(-1,1)*qnorm(0.975)*sqrt(var_contrast_probYis2_dvsA)
  
  toreturn = c(psi_probYis0_d = psi_probYis0_d, 
               ci_probYis0_d = ci_probYis0_d,
               psi_probYis0_A = psi_probYis0_A, 
               ci_probYis0_A = ci_probYis0_A,
               psi_contrast_probYis0_dvsA = psi_contrast_probYis0_dvsA,
               var_contrast_probYis0_dvsA = var_contrast_probYis0_dvsA,
               ci_contrast_probYis0_dvsA = ci_contrast_probYis0_dvsA,
               psi_probYis1_d = psi_probYis1_d,
               ci_probYis1_d = ci_probYis1_d,
               psi_probYis1_A = psi_probYis1_A, 
               ci_probYis1_A = ci_probYis1_A,
               psi_contrast_probYis1_dvsA = psi_contrast_probYis1_dvsA,
               var_contrast_probYis1_dvsA = var_contrast_probYis1_dvsA,
               ci_contrast_probYis1_dvsA = ci_contrast_probYis1_dvsA,
               psi_probYis2_d = psi_probYis2_d,
               ci_probYis2_d = ci_probYis2_d,
               psi_probYis2_A = psi_probYis2_A, 
               ci_probYis2_A = ci_probYis2_A,
               psi_contrast_probYis2_dvsA = psi_contrast_probYis2_dvsA,
               var_contrast_probYis2_dvsA = var_contrast_probYis2_dvsA,
               ci_contrast_probYis2_dvsA = ci_contrast_probYis2_dvsA)
  
  return(toreturn)
  
}



# count outcomes, for intervening on missingness analysis
count_indmiss = function(W, d, A, ptra_delta, delta, Y, SL.library, gA, gdelta, id_cluster) {
  
  reg.Y = SuperLearner(Y = Y[delta == 1 & A == d], X = data.frame(ptra_delta,W)[delta == 1 & A == d,], SL.library = SL.library, family = "gaussian", id = id_cluster[delta == 1 & A == d])
  
  Qd.Y = predict(reg.Y, newdata = data.frame(ptra_delta,W), type = "response")$pred  
  EY.d.obj = tmle.delta.d.fun(W = W, A = A, delta = delta, Y = Y, d = d, Qd.inner = Qd.Y, gA = gA, gdelta = gdelta, ab = range(Y), id_cluster = id_cluster)
  psi_EY_d = EY.d.obj$psi
  ci_EY_d = psi_EY_d + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(EY.d.obj$IC)/length(A)))
  psi_EY_A = mean(Y)
  IC_YA = Y - psi_EY_A
  ci_EY_A = psi_EY_A + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var(IC_YA)/length(A)))
  psi_contrast_EY_dvsA = psi_EY_d - psi_EY_A
  var_contrast_EY_dvsA = as.numeric(var(EY.d.obj$IC - IC_YA)/length(A))
  ci_contrast_EY_dvsA = psi_contrast_EY_dvsA + c(-1,1)*qnorm(0.975)*as.numeric(sqrt(var_contrast_EY_dvsA))
  
  toreturn = c(psi_EYd = psi_EY_d, 
               ci_EYd = ci_EY_d,
               psi_EYA = psi_EY_A, 
               ci_EYA = ci_EY_A,
               psi_contrast_EYdvsA = psi_contrast_EY_dvsA,
               var_contrast_EY_dvsA = var_contrast_EY_dvsA,
               ci_contrast_EYdvsA = ci_contrast_EY_dvsA)
  return(toreturn)
  
}


screen.lrt = function (Y, X, family, obsWeights, id, minPvalue = 0.05, 
                       minscreen = 2, ...) {
  
  listp <- apply(X, 2, function(x, Y) {
    glm.with = glm(Y ~ x, family = "binomial", weights = obsWeights)
    glm.without = glm(Y ~ 1, family = "binomial", weights = obsWeights)
    LRT_pval = as.numeric(na.omit(anova(glm.with, glm.without, test = "LRT")$`Pr(>Chi)`))
    return(LRT_pval)
  }, Y = Y)
  whichVariable <- (listp <= minPvalue)
  if (sum(whichVariable) < minscreen) {
    warning("number of variables with p value less than minPvalue is less than minscreen")
    whichVariable[rank(listp) <= minscreen] <- TRUE
  }
  return(whichVariable)
}