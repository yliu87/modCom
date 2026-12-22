#-------------------------------------------------------------------------------
# IRT models
#
# Author: Yang Liu
#
# Last modified: 12/20/2026
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# source code and packages
#-------------------------------------------------------------------------------
source("StochApprox.R")
require(nloptr)
require(mirt)
require(statmod)

#-------------------------------------------------------------------------------
# IRT models
#-------------------------------------------------------------------------------
# prob.1dim: response-pattern probabilities, one-factor model
prob.1dim <- function(
  theta,     # slopes[7], intercepts[7], guessing logits[6] (num[20])
  pattern,   # binary response patterns (int[n x 7])
  quad,      # quadrature (list[2]; nodes[nquad] and weights[nquad])
  log.p = F  # return log marginal probabilities? (bool)
)
{
  # initialize
  n <- nrow(pattern)  # number of patterns
  nquad <- length(quad$nodes)  # number of quadrature points
  a <- theta[1:7]  # slopes
  d <- theta[8:14]  # intercepts
  log.g <- c(-Inf, plogis(theta[15:20], log.p = T))  # guessing log-prob
  log.ng <- c(0, plogis(theta[15:20], 
    lower.tail = F, log.p = T))  # no-guessing log-prob

  # conditional probabilities
  # 2PL conditional probabilities 
  eta <- a %o% quad$nodes + d  # linear predictors (num[7 x nquad])
  logP <- plogis(eta, log.p = T)  # correct
  logQ <- plogis(eta, lower.tail = F, log.p = T) + log.ng  # incorrect

  # log-base = log(g + (1 - g) * plogis(eta))
  # use two-term log-sum-exp to compute 3PL conditional probabilities
  log.base <- logP[2:7, ] + log.ng[2:7]
  logP[2:7, ] <- pmax(log.base, log.g[2:7]) + 
    log1p( exp( -abs(log.base - log.g[2:7]) ) )

  # use the complement when success is near one
  near.one <- ( logQ < -log(2) )
  logP[near.one] <- log1p( -exp(logQ[near.one]) )

  # vectorize over all patterns and nodes
  cloglik <- matrix(0, n, nquad)
  for ( j in seq_len(7) )
  {
    logIRF <- rbind(logQ[j, ], logP[j, ])
    cloglik <- cloglik + logIRF[pattern[, j] + 1, ]
  }

  # integrate with log-sum-exp
  jloglik <- sweep(cloglik, 2, log(quad$weights), `+`)
  row.max <- apply(jloglik, 1, max)
  log.prob <- row.max + 
    log( rowSums( exp( sweep(jloglik, 1, row.max, `-`) ) ) )

  # return
  if (log.p) log.prob   # log-marginal probabilities (num[n])
  else exp(log.prob)  # marginal probabilitie (num[n])
}

# prob.2pl: response-pattern probabilities, one-factor 2PL model
prob.2pl <- function(
  theta,     # slopes[7], intercepts[7] (num[14])
  pattern,   # binary response patterns (int[n x 7])
  quad,      # quadrature (list[2]; nodes[nquad] and weights[nquad])
  log.p = F  # return log marginal probabilities? (bool)
)
{
  # initialize
  n <- nrow(pattern)  # number of patterns
  nquad <- length(quad$nodes)  # number of quadrature points
  a <- theta[1:7]  # slopes
  d <- theta[8:14]  # intercepts

  # 2PL conditional probabilities at each quadrature node
  eta <- a %o% quad$nodes + d
  logP <- plogis(eta, log.p = T)  # correct
  logQ <- plogis(eta, lower.tail = F, log.p = T)  # incorrect

  # vectorize over all patterns and nodes
  cloglik <- matrix(0, n, nquad)
  for ( j in seq_len(7) )
  {
    logIRF <- rbind(logQ[j, ], logP[j, ])
    cloglik <- cloglik + logIRF[pattern[, j] + 1, ]
  }

  # integrate with log-sum-exp
  jloglik <- sweep(cloglik, 2, log(quad$weights), `+`)
  row.max <- apply(jloglik, 1, max)
  log.prob <- row.max + log( rowSums( exp(
    sweep(jloglik, 1, row.max, `-`)
  ) ) )

  # return
  if (log.p) log.prob  # log marginal probabilities (num[n])
  else exp(log.prob)  # marginal probabilities (num[n])
}

# prob.efa2: response-pattern probabilities, two-factor EFA model
prob.efa2 <- function(
  theta,     # factor-1 slopes[7], factor-2 slopes[6], intercepts[7] (num[20])
  pattern,   # binary response patterns (int[n x 7])
  quad,      # one-factor quadrature (list[2]; nodes and weights)
  log.p = F  # return log marginal probabilities? (bool)
)
{
  # initialize
  n <- nrow(pattern)  # number of patterns
  a1 <- theta[1:7]  # factor-1 slopes
  a2 <- c(0, theta[8:13])  # factor-2 slopes
  d <- theta[14:20]  # intercepts

  # outer-product quadrature for two independent factors; factor 1 varies fastest
  nodes <- as.matrix( expand.grid(quad$nodes, quad$nodes) )
  log.weights <- c( outer(log(quad$weights), log(quad$weights), `+`) )
  nquad2 <- nrow(nodes)  # total number of two-dimensional quadrature points

  # 2PL conditional probabilities at each pair of factor nodes
  eta <- a1 %o% nodes[, 1] + a2 %o% nodes[, 2] + d
  logP <- plogis(eta, log.p = T)  # correct
  logQ <- plogis(eta, lower.tail = F, log.p = T)  # incorrect

  # vectorize over all patterns and joint nodes
  cloglik <- matrix(0, n, nquad2)
  for ( j in seq_len(7) )
  {
    logIRF <- rbind(logQ[j, ], logP[j, ])
    cloglik <- cloglik + logIRF[pattern[, j] + 1, ]
  }

  # integrate with log-sum-exp
  jloglik <- sweep(cloglik, 2, log.weights, `+`)
  row.max <- apply(jloglik, 1, max)
  log.prob <- row.max + log( rowSums( exp(
    sweep(jloglik, 1, row.max, `-`)
  ) ) )

  # return
  if (log.p) log.prob  # log marginal probabilities (num[n])
  else exp(log.prob)  # marginal probabilities (num[n])
}

# prob.bifac: response-pattern probabilities, bifactor model
prob.bifac <- function(
  theta,     # general slopes[7], specific slopes[5 + 1], intercepts[7]
  pattern,   # binary response patterns (int[n x 7])
  quad,      # one-factor quadrature (list[2]; nodes and weights)
  log.p = F  # return log marginal probabilities? (bool)
)
{
  # initialize
  n <- nrow(pattern)  # number of patterns
  nquad <- length(quad$nodes)  # number of one-dimensional quadrature points
  a.gen <- theta[1:7]  # general-factor slopes
  a.spec1 <- theta[8:12]  # quintuplet-specific slopes
  a.spec2 <- rep(theta[13], 2)  # shared doublet-specific slope
  d <- theta[14:20]  # intercepts
  log.weights <- log(quad$weights)  # one-factor log quadrature weights

  # integrate one specific factor conditional on general factor
  condLogProb <- function(
    items,    # items loaded on the specific factor (int[nitems])
    a.spec,   # specific loadings (num[nitems])
    gen.fac   # general factor value (num)
  )
  {
    # log probability correct and wrong
    eta <- a.spec %o% quad$nodes + a.gen[items] * gen.fac + d[items]
    logP <- plogis(eta, log.p = T)  # correct
    logQ <- plogis(eta, lower.tail = F, log.p = T)  # incorrect

    # compute conditional log-likelihood
    cloglik <- matrix(0, n, nquad)
    nitems <- length(items)
    for ( j in seq_len(nitems) )
    {
      logIRF <- rbind(logQ[j, ], logP[j, ])
      cloglik <- cloglik + logIRF[pattern[ , items[j] ] + 1, ]
    }

    # marginalization by log-sum-exp
    jloglik <- sweep(cloglik, 2, log.weights, `+`)
    row.max <- apply(jloglik, 1, max)
    row.max + log( rowSums( exp( sweep(jloglik, 1, row.max, `-`) ) ) )
  }

  # two item clusters are independent conditional on the general factor
  gloglik <- matrix(0, n, nquad)
  for (q in seq_len(nquad))
  {
    gloglik[, q] <- condLogProb(1:5, a.spec1, quad$nodes[q]) +
      condLogProb(6:7, a.spec2, quad$nodes[q])
  }

  # integrate the general factor with log-sum-exp
  jloglik <- sweep(gloglik, 2, log.weights, `+`)
  row.max <- apply(jloglik, 1, max)
  log.prob <- row.max + log( rowSums( exp(
    sweep(jloglik, 1, row.max, `-`)
  ) ) )

  # return
  if (log.p) log.prob  # log marginal probabilities (num[n])
  else exp(log.prob)  # marginal probabilities (num[n])
}

# prob.dina: response-pattern probabilities, higher-order DINA model
prob.dina <- function(
  theta,     # item int[7], item slp[7], attr int[3], attr slp[3]
  pattern,   # binary response patterns (int[n x 7])
  quad,      # higher-order-factor quadrature (list[2]; nodes and weights)
  log.p = F  # return log marginal probabilities? (bool)
)
{
  # initialize
  n <- nrow(pattern)  # number of response patterns
  nquad <- length(quad$nodes)  # number of higher-order quadrature points
  lambda0 <- theta[1:7]  # item intercepts (guessing logits)
  lambda1 <- theta[8:14]  # item slopes
  beta0 <- theta[15:17]  # attribute intercepts
  beta1 <- theta[18:20]  # higher-order factor slopes
  # attribute patterns
  alpha <- rbind(
    c(0, 0, 0),
    c(1, 0, 0),
    c(0, 1, 0),
    c(1, 1, 0),
    c(0, 0, 1),
    c(1, 0, 1),
    c(0, 1, 1),
    c(1, 1, 1)
  )
  nalpha <- nrow(alpha)  # eight attribute patterns

  # conditional attribute probabilities at each higher-order factor node
  eta.att <- beta1 %o% quad$nodes + beta0
  logP.att <- plogis(eta.att, log.p = T)  # mastery
  logQ.att <- plogis(eta.att, lower.tail = F, log.p = T)  # non-mastery
  cloglik.att <- matrix(0, nalpha, nquad)
  for ( k in seq_len(3) )
  {
    logIRF <- rbind(logQ.att[k, ], logP.att[k, ])
    cloglik.att <- cloglik.att + logIRF[alpha[, k] + 1, ]
  }

  # marginalize the higher-order factor for all eight attribute patterns
  jloglik.att <- sweep(cloglik.att, 2, log(quad$weights), `+`)
  row.max <- apply(jloglik.att, 1, max)
  log.pi.att <- row.max + log( rowSums( exp(
    sweep(jloglik.att, 1, row.max, `-`)
  ) ) )  # log-sum-exp

  # ideal attribute-pattern indicator
  # Q-matrix rows: 100, 100, 110, 010, 011, 001, 001
  ideal <- rbind(
    c(0, 1, 0, 1, 0, 1, 0, 1),  # item 1: attr 1
    c(0, 1, 0, 1, 0, 1, 0, 1),  # item 2: attr 1
    c(0, 0, 0, 1, 0, 0, 0, 1),  # item 3: attrs 1 and 2
    c(0, 0, 1, 1, 0, 0, 1, 1),  # item 4: attr 2
    c(0, 0, 0, 0, 0, 0, 1, 1),  # item 5: attrs 2 and 3
    c(0, 0, 0, 0, 1, 1, 1, 1),  # item 6: attr 3
    c(0, 0, 0, 0, 1, 1, 1, 1)   # item 7: attr 3
  )

  # log-linear DINA: only intercept and highest-order attribute interaction
  eta.item <- lambda0 + lambda1 * ideal
  logP.item <- plogis(eta.item, log.p = T)  # correct
  logQ.item <- plogis(eta.item, lower.tail = F, log.p = T)  # incorrect
  cloglik.item <- matrix(0, n, nalpha)
  for ( j in seq_len(7) )
  {
    logIRF <- rbind(logQ.item[j, ], logP.item[j, ])
    cloglik.item <- cloglik.item + logIRF[pattern[, j] + 1, ]
  }

  # then marginalize the eight attribute patterns
  jloglik.item <- sweep(cloglik.item, 2, log.pi.att, `+`)
  row.max <- apply(jloglik.item, 1, max)
  log.prob <- row.max + log( rowSums( exp(
    sweep(jloglik.item, 1, row.max, `-`)
  ) ) )  # log-sum-exp

  # return
  if (log.p) log.prob  # log marginal probabilities (num[n])
  else exp(log.prob)  # marginal probabilities (num[n])
}

# distKL: KL divergence KL(pi0 || P(theta)) for response patterns
distKL <- function(
  theta,     # IRT parameters (num[q])
  model,     # model (char)
  pattern,   # binary response patterns (int[n x 7])
  quad,      # quadrature nodes and weights (list[2])
  pi0        # population probabilities in pattern row order (num[n])
)
{
  pos <- pi0 > 0  # indicators of non-zero masses
  prob.model <- get( paste0("prob.", model) )  # function to compute probs
  log.prob <- prob.model(theta, pattern[pos, , drop = F], quad, 
    log.p = T)  # model-implied marginal log-probs
  sum( pi0[pos] * (log(pi0[pos]) - log.prob) )  # KL divergence
}

# distL2: squared L2 distance between pi0 and IRT pattern probabilities
distL2 <- function(
  theta,     # IRT parameters (num[q])
  model,     # model (char)
  pattern,   # binary response patterns (int[n x 7])
  quad,      # quadrature nodes and weights (list[2])
  pi0        # population probabilities in pattern row order (num[n])
)
{
  prob.model <- get( paste0("prob.", model) )  # function to compute probs
  prob <- prob.model(theta, pattern, quad)  # model-implied marginal probs
  sum( (pi0 - prob)^2 )
}

# irtSolve: minimize discrepancy between empirical and IRT pattern probabilities
irtSolve <- function(
  theta,             # starting IRT parameters (num[q])
  model,             # model name: "1dim", "2pl", "efa2", "bifac", or "dina" (char)
  pattern,           # seven-item response patterns (int[n x 7])
  quad,              # one-factor quadrature nodes and weights (list[2])
  pi0,               # empirical pattern proportions (num[n])
  distFun = distKL,  # discrepancy function
  lower,             # lower bounds on parameters (num[q])
  upper,             # upper bounds on parameters (num[q])
  control = list()   # additional nloptr options (list)
)
{
  # optimization controls
  opts <- modifyList(list(xtol_rel = 1e-4, ftol_abs = 1e-8,
    maxeval = 50000), control)  # overwrite default options
  opts$algorithm <- "NLOPT_LN_BOBYQA"  # bounded optimization without gradients

  # objective function
  objFun <- function(theta)
    distFun(theta, model = model, pattern = pattern, quad = quad, pi0 = pi0)

  # optimization by nloptr
  fit <- nloptr(
    x0 = theta,
    eval_f = objFun,
    lb = lower, ub = upper, 
    opts = opts
  )

  # return standard nloptr output
  fit
}

#-------------------------------------------------------------------------------
# random number generation
#-------------------------------------------------------------------------------
# rdirichlet: generate a Dirichlet random vector from a Gamma sequence
rdirichlet <- function(
  n,      # number of samples (int)
  alpha   # concentration parameters (num[ncat])
) 
{
  ncat <- length(alpha)  # number of categories
  x <- matrix(rgamma(n * ncat, rep(alpha, each = n), rate = 1), n, ncat) 
  x / rowSums(x)
}

# unifKL: generate a random pattern distribution for KL distance
unifKL <- function(ncat = 128)
  c( rdirichlet(1, rep(0.5, ncat) ) )

# unifL2: generate a random pattern distribution for L2 distance
unifL2 <- function(ncat = 128)
  c( rdirichlet(1, rep(1, ncat) ) )

#-------------------------------------------------------------------------------
# fitting propensity and close fit
#-------------------------------------------------------------------------------
# irtSimMinD: MC sample of minimum discrepancies
irtSimMinD <- function(
  theta,             # starting IRT parameters (num[q])
  model,             # IRT model name (char)
  quad,              # quadrature nodes and weights (list[2])
  dist = "KL",       # distance (char)
  lower,             # lower bounds on parameters (num[q])
  upper,             # upper bounds on parameters (num[q])
  control = list(),  # additional nloptr options (list)
  nsim = 10000       # number of simulations (int)
)
{
  # check existence of distance function and uniform generator
  dist.name <- paste0("dist", dist)
  if ( exists(dist.name, mode = "function") )
    distFun <- get(dist.name)  # distance function
  else
    stop( paste(dist.name, "does not exist.") )
  unif.name <- paste0("unif", dist)
  if ( exists(unif.name, mode = "function") )
    unifGen <- get(unif.name)  # uniform generator
  else
    stop( paste(unif.name, "does not exist.") )

  # initialize
  pattern <- 
    as.matrix( expand.grid( rep(list(0:1), 7) ) )  # all response patterns
  d <- numeric(nsim)  # minimum discrepancy functions
  status <- integer(nsim)  # convergence status

  # main simulation loop
  for ( r in seq_len(nsim) )
  {
    cat("\rreplication", r)
    pi.sim <- unifGen( nrow(pattern) )
    sol <- irtSolve(  # minimum distance solution
      theta = theta,
      model = model,
      pattern = pattern,
      quad = quad,
      pi0 = pi.sim,
      distFun = distFun,
      lower = lower,
      upper = upper,
      control = control
    )
    d[r] <- sol$objective
    status[r] <- sol$status
  }
  cat('\n')

  # return
  list(
    d = d,            # minimized discrepancies (num[nsim])
    status = status   # convergence status (int[nsim])
  )
}

# irtCloseFit: estimate the lower-tail cutoff of minimum discrepancy
irtCloseFit <- function(
  theta,             # starting IRT parameters (num[q])
  model,             # IRT model name (char)
  quad,              # quadrature nodes and weights (list[2])
  dist = "KL",       # distance (char)
  lower,             # lower bounds on parameters (num[q])
  upper,             # upper bounds on parameters (num[q])
  control = list(),  # additional nloptr options (list)
  prop = 0.05,       # target proportion (num; in [0, 1])
  niter = 1000,      # number of iterations (int)
  gain = c(1, 0.6),  # constants defining learning rate (num[2])
  x0 = 0.5           # starting cutoff (num)
)
{
  # check existence of distance function and uniform generator
  dist.name <- paste0("dist", dist)
  if ( exists(dist.name, mode = "function") )
    distFun <- get(dist.name)  # distance function
  else
    stop( paste(dist.name, "does not exist.") )
  unif.name <- paste0("unif", dist)
  if ( exists(unif.name, mode = "function") )
    unifGen <- get(unif.name)  # uniform generator
  else
    stop( paste(unif.name, "does not exist.") )

  # all response patterns
  pattern <- as.matrix( expand.grid( rep(list(0:1), 7) ) )

  # estimating function; record optimizer status for each random distribution
  estFun <- function(
    pi.sim,  # random population pattern probabilities (num[n])
    x        # threshold value (num)
  )
  {
    sol <- irtSolve(  # minimum distance solution
      theta = theta,
      model = model,
      pattern = pattern,
      quad = quad,
      pi0 = pi.sim,
      distFun = distFun,
      lower = lower,
      upper = upper,
      control = control
    )
    (sol$objective <= x) - prop  # subtract target proportion
  }

  # stochastic approximation
  res <- robbins.monro(
    x0 = x0,
    ghat = estFun, 
    ugen = function() unifGen(nrow(pattern)),
    proj = function(x) x,
    niter = niter,
    gain = gain
  )
  res
}

#-------------------------------------------------------------------------------
# test call
#-------------------------------------------------------------------------------
#=======================================
# initialize
#=======================================
quad <- gauss.quad.prob(21, dist = "normal")  # quadrature
nsim <- 50000   # replications per model and distance
control <- list(
  maxeval = 10000,
  ftol_abs = 1e-6
)  # tuning

#=======================================
# one-dimensional model (2PL)
#=======================================
# model-specific initializations
start <- c(
  rep(1, 7),  # slopes
  rep(0, 7)   # intercepts
)
lower <- c(
  rep(-10, 7),  # slopes
  rep(-10, 7)   # intercepts
)
upper <- c(
  rep(10, 7),  # slopes
  rep(10, 7)   # intercepts
)

# KL divergence
samp.2pl.kl <- irtSimMinD(
  theta = start,
  model = "2pl",
  quad = quad,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.2pl.kl, "samp-twopl-kl.rds")

# squared L2 distance
samp.2pl.l2 <- irtSimMinD(
  theta = start,
  model = "2pl",
  quad = quad,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.2pl.l2, "samp-twopl-l2.rds")

#=======================================
# one-dimensional model (2PL + 3PL)
#=======================================
# model-specific initializations
start <- c(
  rep(1, 7),  # slopes
  rep(0, 7),  # intercepts
  rep(0, 6)   # guessing logits
)
lower <- c(
  rep(-10, 7),  # slopes
  rep(-10, 7),  # intercepts
  rep(-10, 6)   # guessing logits
)
upper <- c(
  rep(10, 7),  # slopes
  rep(10, 7),  # intercepts
  rep(10, 6)   # guessing logits
)

# KL divergence
samp.1dim.kl <- irtSimMinD(
  theta = start,
  model = "1dim",
  quad = quad,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.1dim.kl, "samp-unidim-kl.rds")

# squared L2 distance
samp.1dim.l2 <- irtSimMinD(
  theta = start,
  model = "1dim",
  quad = quad,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.1dim.l2, "samp-unidim-l2.rds")

#=======================================
# two-factor EFA
#=======================================
# model-specific initializations
start <- c(
  rep(0.5, 7),  # slopes for 1st factor
  rep(0.5, 6),  # slopes for 2nd factor
  rep(0, 7)    # intercepts
)
lower <- c(
  rep(-10, 7),  # slopes for 1st factor
  rep(-10, 6),  # slopes for 2nd factor
  rep(-10, 7)   # intercepts
)
upper <- c(
  rep(10, 7),  # slopes for 1st factor
  rep(10, 6),  # slopes for 2nd factor
  rep(10, 7)   # intercepts
)

# KL divergence
samp.efa2.kl <- irtSimMinD(
  theta = start,
  model = "efa2",
  quad = quad,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.efa2.kl, "samp-efa2-kl.rds")

# squared L2 distance
samp.efa2.l2 <- irtSimMinD(
  theta = start,
  model = "efa2",
  quad = quad,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.efa2.l2, "samp-efa2-l2.rds")

#=======================================
# bifactor
#=======================================
# model-specific initializations
start <- c(
  rep(0.5, 7),  # slopes for general factor
  rep(0.5, 5),  # slopes for first specific factor
  0.5,          # shared slope for second specific factor
  rep(0, 7)     # intercepts
)
lower <- c(
  rep(-10, 7),  # slopes for general factor
  rep(-10, 5),  # slopes for first specific factor
  -10,          # shared slope for second specific factor
  rep(-10, 7)   # intercepts
)
upper <- c(
  rep(10, 7),  # slopes for general factor
  rep(10, 5),  # slopes for first specific factor
  10,          # shared slope for second specific factor
  rep(10, 7)   # intercepts
)

# KL divergence
samp.bifac.kl <- irtSimMinD(
  theta = start,
  model = "bifac",
  quad = quad,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.bifac.kl, "samp-bifac-kl.rds")

# squared L2 distance
samp.bifac.l2 <- irtSimMinD(
  theta = start,
  model = "bifac",
  quad = quad,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.bifac.l2, "samp-bifac-l2.rds")

#=======================================
# higher-order DINA
#=======================================
# model-specific initializations
start <- c(
  rep(0, 7),  # item intercepts
  rep(1, 7),  # ideal-response effects
  rep(0, 3),  # attribute intercepts
  rep(1, 3)   # higher-order slopes
)
lower <- c(
  rep(-10, 7),  # item intercepts
  rep(-10, 7),  # ideal-response effects
  rep(-10, 3),  # attribute intercepts
  rep(-10, 3)   # higher-order slopes
)
upper <- c(
  rep(10, 7),  # item intercepts
  rep(10, 7),  # ideal-response effects
  rep(10, 3),  # attribute intercepts
  rep(10, 3)   # higher-order slopes
)

# KL divergence
samp.dina.kl <- irtSimMinD(
  theta = start,
  model = "dina",
  quad = quad,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.dina.kl, "samp-dina-kl.rds")

# squared L2 distance
samp.dina.l2 <- irtSimMinD(
  theta = start,
  model = "dina",
  quad = quad,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.dina.l2, "samp-dina-l2.rds")
