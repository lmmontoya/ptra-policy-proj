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
  imputation = mice::mice(subset(obs, select = c(W, ptra_delta)), maxit = 5, method = "pmm")
  obs[,c("W", "ptra_delta")] = mice::complete(imputation, 1) # getting the first imputed dataset
  d = as.numeric(as.numeric(as.character(obs$ptra_delta)) < 4)
  
  Q.reg = glm(Y ~ ptra_delta + W, data = obs[obs$A == d,], family = "binomial")
  Q.predict = predict(Q.reg, newdata = obs, type = "response")

  g.reg_A = glm(A ~ ptra_delta + W, data = obs, family = "binomial")
  g1_A = predict(g.reg_A, newdata = data.frame(W = obs$W, ptra_delta = obs$ptra_delta), type = "response")
  gA = ifelse(obs$A == 1, g1_A, 1 - g1_A)

  wt = as.numeric(obs$A == d)/(gA)
  
  obs$logitQ = qlogis(Q.predict)
  Q.reg.update = glm(Y ~ offset(logitQ), family = "binomial", data = obs, weights = wt)
  Q.pred.update <- predict(Q.reg.update, type = "response", newdata = obs)
  
  psi = mean(Q.pred.update)

  IC = wt*(obs$Y - Q.pred.update) + Q.pred.update - psi
  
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
