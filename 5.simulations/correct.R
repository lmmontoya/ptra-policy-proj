# https://stats.stackexchange.com/questions/103728/simulating-multinomial-logit-data-with-r
library(nnet)
library(ltmle)

set.seed(8232023)

n = 1000      

dgp_fun = function(n, a = NULL, delta = NULL) {
  
  W = rnorm(n)
  
  if (is.null(delta)) {
    delta = rbinom(n, 1, prob = plogis(W+2))
  } else {
    delta = rep(delta, times = n)
  }
  
  k <- 1              # Number of variables
  d <- 5              # Number of categories
  beta = matrix(c(rep(0, times = d), seq(1, 5, length.out = d)), ncol = d, byrow = T, dimnames=list(c("Intercept", "W"), seq_len(d)))
  beta = beta - beta[, 1] # Standardize: category 1 is the reference category
  p <- (function(h) h / rowSums(h))(exp(cbind(1, W) %*% beta))
  s <- 1 + rpois(n, 0)
  ptra_mat <- t(sapply(seq_len(n), function(i) rmultinom(1, s[i], p[i, ])))
  ptra = ptra_delta = factor(apply(ptra_mat, 1, function(x) which(x==1)))
  ptra_delta[delta == 0] = NA
  rm(k, d, beta, p, s)
  
  if (is.null(a)) {
    A = rbinom(n, 1, prob = plogis(ptra_mat%*%seq(from = -1, to = 1, length.out = 5) + delta + W))
  } else {
    A = as.numeric(as.numeric(as.character(ptra)) < 4)
  }
  
  Y = rbinom(n, 1, prob = plogis(ptra_mat%*%seq(from = -1, to = 1, length.out = 5) + delta + W + A))
  
  toreturn = data.frame(W, delta, ptra, ptra_delta, A, Y)
  return(toreturn)
  
}

truth = mean(dgp_fun(10e5, a = "d", delta = 1)$Y)

sim = function(x) {
  
  obs = dgp_fun(n)
  d = as.numeric(as.numeric(as.character(obs$ptra_delta)) < 4)
  
  Q.reg1 = glm(Y ~ ptra_delta + W, data = obs[obs$A == d & obs$delta == 1,], family = "binomial")
  Q.predict1 = predict(Q.reg1, newdata = obs, type = "response")

  g.reg_A = glm(A ~ ptra_delta + W, data = obs[obs$delta == 1,], family = "binomial")
  g1_A = predict(g.reg_A, newdata = data.frame(W = obs$W, ptra_delta = as.factor(ifelse(is.na(obs$ptra_delta), 1, obs$ptra_delta))), type = "response")
  gA = ifelse(obs$A == 1, g1_A, 1 - g1_A)
  
  g.reg_delta = glm(delta ~ W, data = obs, family = "binomial")
  g1_delta = predict(g.reg_delta, type = "response")
  gdelta = ifelse(obs$delta == 1, g1_delta, 1 - g1_delta)
  
  wt1 = as.numeric(obs$A == d & obs$delta == 1)/(gA*gdelta)
  
  obs$logitQ1 = qlogis(Q.predict1)
  Q.reg.update1 = glm(Y ~ offset(logitQ1), family = "binomial", data = obs, weights = wt1)
  Q.pred.update1 <- predict(Q.reg.update1, type = "response", newdata = obs)
  
  Q.reg2 = glm(Q.pred.update1 ~ W + delta, data = obs, family = "binomial")
  Q.predict2 = predict(Q.reg2, newdata = data.frame(W = obs$W, delta = 1), type = "response")
  
  wt2 = as.numeric(obs$delta == 1)/gdelta
  
  obs$logitQ2 = qlogis(Q.predict2)
  Q.reg.update2 = glm(Q.pred.update1 ~ offset(logitQ2), family = "binomial", data = obs, weights = wt2)
  Q.pred.update2 <- predict(Q.reg.update2, type = "response", newdata = obs) 
  #Q.pred.update2b <- plogis(Q.reg.update2$coefficient + qlogis(Q.predict2))
  
  psi = mean(Q.pred.update2)
  
  D0 = Q.pred.update2 - psi
  D1 = wt2*(ifelse(is.na(Q.pred.update1), 999, Q.pred.update1) - Q.pred.update2)
  DK = wt1*(obs$Y - ifelse(is.na(Q.pred.update1), 999, Q.pred.update1))
  
  IC = D0 + D1 + DK
  
  CI = psi + c(-1,1)*qnorm(.975)*sqrt(var(IC)/n)
  
  toreturn = c(psi = psi, CI = CI)
  print(x)
  return(toreturn)
  
}

B = 1000
res = data.frame(do.call('rbind', lapply(1:B, sim)))
mean(res$psi - truth)
var(res$psi)
mean(res$psi - truth)^2 + var(res$psi)
mean(res$CI2 > truth & res$CI1 < truth)

df_forcond = dgp_fun(10e5, a = "d", delta = NULL)
truth_cond = mean(df_forcond$Y[df_forcond$delta == 1])
mean(res$psi - truth_cond)
var(res$psi)
mean(res$psi - truth_cond)^2 + var(res$psi)
mean(res$CI2 > truth_cond & res$CI1 < truth_cond)
