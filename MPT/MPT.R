#-------------------------------------------------------------------------------
# MPT model for source-monitoring data 
#
# Author: Yang Liu
#
# Note: The unconstrained model has 7 parameters; however, it is not identified.
# Restricted models can be estimated by imposing linear constraints (via a
# constant matrix C).
#
# Last modified: 12/21/2026
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# source code and packages
#-------------------------------------------------------------------------------
source("StochApprox.R")
require(nloptr)

#-------------------------------------------------------------------------------
# MPT model
#-------------------------------------------------------------------------------
# par2Prob: convert 7 MPT parameters to multinomial probabilities
par2Prob <- function(
  mpt.par,   # MPT parameters (num[7])
  deriv = F  # return probabilities and their Jacobian? (bool)
)
{
  # initialize
  ret <- list(
    P = NULL,  # conditional multinomial probabilities (num[3 x 3])
    DP = NULL  # row-major probability Jacobian (num[9 x 7])
  )

  # map to MPT parameters
  D1 <- mpt.par[1]  # P(detecting an old item from source A)
  D2 <- mpt.par[2]  # P(detecting an old item from source B)
  d1 <- mpt.par[3]  # P(correctly identify source | detecting from A)
  d2 <- mpt.par[4]  # P(correctly identify source | detecting from B)
  a <- mpt.par[5]  # P(guess A | detecting old item but fail to identify source)
  b <- mpt.par[6]  # P(guess old | source undetected)
  g <- mpt.par[7]  # P(guess A | undetected item guessed to be old)

  # map to multinomial probabilities
  ret$P <- rbind(
    c( D1 * d1 + D1 * (1 - d1) * a + (1 - D1) * b * g,
      D1 * (1 - d1) * (1 - a) + (1 - D1) * b * (1 - g),
      (1 - D1) * (1 - b) ),  # source A
    c( D2 * (1 - d2) * a + (1 - D2) * b * g,
      D2 * d2 + D2 * (1 - d2) * (1 - a) + (1 - D2) * b * (1 - g),
      (1 - D2) * (1 - b) ),  # source B
    c(b * g, b * (1 - g), 1 - b)  # new
  )

  # rows are true sources; columns are observed responses
  dimnames(ret$P) <- list(
    sources = c("A", "B", "N"),
    responses = c("A", "B", "N")
  )

  # optionally compute derivatives
  if (deriv)
  {
    # derivatives with respect to D1, D2, d1, d2, a, b, g
    J <- array( 0, c(3, 3, 7) )  # source x response x parameter

    # item detection
    J[1, , 1] <- c(d1 + (1 - d1) * a - b * g,
      (1 - d1) * (1 - a) - b * (1 - g), b - 1)
    J[2, , 2] <- c( (1 - d2) * a - b * g,
      d2 + (1 - d2) * (1 - a) - b * (1 - g), b - 1 )

    # source discrimination and guessing after detection
    J[1, , 3] <- c(D1 * (1 - a), -D1 * (1 - a), 0)
    J[2, , 4] <- c(-D2 * a, D2 * a, 0)
    J[1, , 5] <- c(D1 * (1 - d1), -D1 * (1 - d1), 0)
    J[2, , 5] <- c(D2 * (1 - d2), -D2 * (1 - d2), 0)

    # guessing after nondetection
    J[1, , 6] <- c( (1 - D1) * g, (1 - D1) * (1 - g), D1 - 1 )
    J[2, , 6] <- c( (1 - D2) * g, (1 - D2) * (1 - g), D2 - 1 )
    J[3, , 6] <- c(g, 1 - g, -1)
    J[1, , 7] <- c( (1 - D1) * b, -(1 - D1) * b, 0 )
    J[2, , 7] <- c( (1 - D2) * b, -(1 - D2) * b, 0 )
    J[3, , 7] <- c(b, -b, 0)

    # Jacobian rows follow row-major ordering as.vector( t(P) )
    ret$DP <- matrix(aperm( J, c(2, 1, 3) ), 9, 7)
  }

  ret
}

# distKL: KL divergences KL(P0 || P(mpt.par))
distKL <- function(
  theta,     # free parameters (num[q])
  C,         # linear parameter transformation (num[7 x q])
  P0,        # population conditional multinomial probabilities (num[3 x 3])
  deriv = F  # return objective and gradient? (bool)
)
{
  # initialize
  mpt.par <- as.vector(C %*% theta)  # D1, D2, d1, d2, a, b, g
  pos <- P0 > 0  # indicators of non-zero masses
  ret <- list(
    f = 0,  # KL divergence value (num)
    gr = NULL  # gradient w/r.t. theta (num[q])
  )

  # KL divergence: equally weight the three source conditions
  prob <- par2Prob(mpt.par, deriv = deriv)  # multinomial probs and derivs
  ret$f <- sum( P0[pos] * (log(P0[pos]) - log(prob$P[pos]) ) )

  # chain rule through the cell probabilities and the parameter transformation
  if (deriv)
  {
    W <- matrix(0, 3, 3)  # derivative of KL with respect to each cell probability
    W[pos] <- - P0[pos] / prob$P[pos]
    gr <- crossprod( prob$DP, c( t(W) ) )  # d KL / d mpt.par; row-major order
    ret$gr <- c( crossprod(C, gr) )  # d KL / d theta = t(C) %*% gr
  }

  ret
}

# distL2: squared L2 distance sum( ( P0 - P(mpt.par) )^2 )
distL2 <- function(
  theta,     # free parameters (num[q])
  C,         # linear parameter transformation (num[7 x q])
  P0,        # population conditional multinomial probabilities (num[3 x 3])
  deriv = F  # return objective and gradient? (bool)
)
{
  # initialize
  mpt.par <- as.vector(C %*% theta)  # D1, D2, d1, d2, a, b, g
  ret <- list(
    f = 0,  # squared L2 distance (num)
    gr = NULL  # gradient w/r.t. theta (num[q])
  )

  # squared L2 distance: equally weight the three source conditions
  prob <- par2Prob(mpt.par, deriv = deriv)  # multinomial probs and derivs
  ret$f <- sum( (P0 - prob$P)^2 )  # squared L2 distance

  # chain rule through the cell probabilities and the parameter transformation
  if (deriv)
  {
    W <- 2 * (prob$P - P0)  # derivative of squared L2 distance w/r.t. each cell
    gr <- crossprod( prob$DP, c( t(W) ) )  # d L2 / d mpt.par; row-major order
    ret$gr <- c( crossprod(C, gr) )  # d L2 / d theta = t(C) %*% gr
  }

  ret
}

# mptSolve: minimize divergence using bound-constrained L-BFGS in nloptr
mptSolve <- function(
  theta,             # starting values (num[q])
  C,                 # linear parameter transformation (num[7 x q])
  P0,                # population conditional probabilities (num[3 x 3])
  distFun = distKL,  # divergence function
  lower,             # lower bounds on free parameters (num[q])
  upper,             # upper bounds on free parameters (num[q])
  control = list()   # additional nloptr options (list)
)
{
  # optimization controls
  opts <- modifyList(list(xtol_rel = 1e-8, ftol_abs = 1e-12,
    maxeval = 2000), control)  # overwrite default options
  opts$algorithm <- "NLOPT_LD_LBFGS"  # use L-BFGS

  # objective function
  objFun <- function(theta)
  {
    ret <- distFun(theta, C = C, P0 = P0, deriv = T)
    list(objective = ret$f, gradient = ret$gr)
  }

  # pass the combined objective and gradient to the bounded optimizer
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

# unifKL: generate from uniform distribution w/r.t. KL divergence
unifKL <- function()
  rdirichlet(3, rep(0.5, 3) )

# unifL2: generate from uniform distribution w/r.t. L2 distance
unifL2 <- function()
  rdirichlet(3, rep(1, 3) )

#-------------------------------------------------------------------------------
# fitting propensity and close fit
#-------------------------------------------------------------------------------
# mptSimMinD: Monte Carlo sample of minimum MPT discrepancies
mptSimMinD <- function(
  theta,             # starting values (num[q])
  C,                 # linear parameter transformation (num[7 x q])
  dist = "KL",       # distance (char)
  lower,             # lower bounds on free parameters (num[q])
  upper,             # upper bounds on free parameters (num[q])
  control = list(),  # additional nloptr options (list)
  nsim = 10000       # number of simulations (int)
)
{
  # match the distance to its uniform generator
  distFun <- get(paste0("dist", dist), mode = "function")
  unifGen <- get(paste0("unif", dist), mode = "function")

  # initialize
  d <- numeric(nsim)       # minimized discrepancies
  status <- integer(nsim)  # convergence codes

  for ( r in seq_len(nsim) )
  {
    cat("\rreplication", r)
    Psim <- unifGen()  # one multinomial probability vector per source
    sol <- mptSolve(
      theta = theta,
      C = C,
      P0 = Psim,
      distFun = distFun,
      lower = lower,
      upper = upper,
      control = control
    )
    d[r] <- sol$objective
    status[r] <- sol$status
  }
  cat("\n")

  list(d = d, status = status)
}

# mptCloseFit: determine close-fit threshold for MPT models
mptCloseFit <- function(
  theta,             # starting values (num[q])
  C,                 # linear parameter transformation (num[7 x q])
  dist = "KL",       # distance (char)
  lower,             # lower bounds on free parameters (num[q])
  upper,             # upper bounds on free parameters (num[q])
  control = list(),  # additional nloptr options (list)
  prop = 0.05,       # target proportion (num; in [0, 1])
  niter = 1000,      # number of iterations (int)
  gain = c(1, 0.6)   # constants defining learning rate (num[2])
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

  # estimating function
  estFun <- function(
    Psim,  # pre-generatd multinomial probability vectors (num[3 x 3])
    x      # threshold value (num)
  )
  {
    sol <- mptSolve(  # minimum distance solution
      theta = theta,
      C = C,
      P0 = Psim,
      distFun = distFun,
      lower = lower,
      upper = upper,
      control = control
    )
    (sol$objective <= x) - prop  # subtract target proportion
  }

  # projection to positive part
  pos <- function(x)
    x 
  # max(x, 0)

  # stochastic approximation
  res <- robbins.monro(
    x0 = 0.5, 
    ghat = estFun, 
    ugen = unifGen,
    proj = pos,
    niter = niter,
    gain = gain
  )

  res
}

#-------------------------------------------------------------------------------
# source-monitoring models
#-------------------------------------------------------------------------------
# table 8 model of Batchelder & Riefer (1990): D1 = D2, d1 = d2, a = g
# constraint matrix
C4 <- matrix(c(
  1, 0, 0, 0,
  1, 0, 0, 0,
  0, 1, 0, 0,
  0, 1, 0, 0,
  0, 0, 1, 0,
  0, 0, 0, 1,
  0, 0, 1, 0 
), 7, 4, byrow = T)

# Model 5A Wu et al (2010): D1 = D2, d1 = d2
# constraint matrix
C5a <- matrix(c(
  1, 0, 0, 0, 0,
  1, 0, 0, 0, 0,
  0, 1, 0, 0, 0,
  0, 1, 0, 0, 0,
  0, 0, 1, 0, 0,
  0, 0, 0, 1, 0,
  0, 0, 0, 0, 1 
), 7, 5, byrow = T)

# Model 5B Wu et al (2010): D1 = D2, a = g
# constraint matrix
C5b <- matrix(c(
  1, 0, 0, 0, 0,
  1, 0, 0, 0, 0,
  0, 1, 0, 0, 0,
  0, 0, 1, 0, 0,
  0, 0, 0, 1, 0,
  0, 0, 0, 0, 1,
  0, 0, 0, 1, 0 
), 7, 5, byrow = T)

# Model 5C Wu et al (2010): d1 = d2, a = g
# constraint matrix
C5c <- matrix(c(
  1, 0, 0, 0, 0,
  0, 1, 0, 0, 0,
  0, 0, 1, 0, 0,
  0, 0, 1, 0, 0,
  0, 0, 0, 1, 0,
  0, 0, 0, 0, 1,
  0, 0, 0, 1, 0 
), 7, 5, byrow = T)

# Model 6A Wu et al (2010): D1 = D2
# constraint matrix
C6a <- matrix(c(
  1, 0, 0, 0, 0, 0,
  1, 0, 0, 0, 0, 0,
  0, 1, 0, 0, 0, 0,
  0, 0, 1, 0, 0, 0,
  0, 0, 0, 1, 0, 0,
  0, 0, 0, 0, 1, 0,
  0, 0, 0, 0, 0, 1 
), 7, 6, byrow = T)

# Model 6B Wu et al (2010): d1 = d2
# constraint matrix
C6b <- matrix(c(
  1, 0, 0, 0, 0, 0,
  0, 1, 0, 0, 0, 0,
  0, 0, 1, 0, 0, 0,
  0, 0, 1, 0, 0, 0,
  0, 0, 0, 1, 0, 0,
  0, 0, 0, 0, 1, 0,
  0, 0, 0, 0, 0, 1 
), 7, 6, byrow = T)

# Model 6C Wu et al (2010): a = g
# constraint matrix
C6c <- matrix(c(
  1, 0, 0, 0, 0, 0,
  0, 1, 0, 0, 0, 0,
  0, 0, 1, 0, 0, 0,
  0, 0, 0, 1, 0, 0,
  0, 0, 0, 0, 1, 0,
  0, 0, 0, 0, 0, 1,
  0, 0, 0, 0, 1, 0 
), 7, 6, byrow = T)

#-------------------------------------------------------------------------------
# Monte Carlo simulations
#-------------------------------------------------------------------------------
# initialize
nsim <- 50000  # replications per model and distance
control <- list()

#=======================================
# Model 4
#=======================================
start <- rep(0.5, 4)
lower <- rep(1e-8, 4)
upper <- rep(1 - 1e-8, 4)

# KL divergence
samp.4.kl <- mptSimMinD(
  theta = start,
  C = C4,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.4.kl, file.path("samp-model4-kl.rds"))

# squared L2 distance
samp.4.l2 <- mptSimMinD(
  theta = start,
  C = C4,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.4.l2, file.path("samp-model4-l2.rds"))

#=======================================
# Model 5A
#=======================================
start <- rep(0.5, 5)
lower <- rep(1e-8, 5)
upper <- rep(1 - 1e-8, 5)

# KL divergence
samp.5a.kl <- mptSimMinD(
  theta = start,
  C = C5a,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.5a.kl, file.path("samp-model5a-kl.rds"))

# squared L2 distance
samp.5a.l2 <- mptSimMinD(
  theta = start,
  C = C5a,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.5a.l2, file.path("samp-model5a-l2.rds"))

#=======================================
# Model 5B
#=======================================
start <- rep(0.5, 5)
lower <- rep(1e-8, 5)
upper <- rep(1 - 1e-8, 5)

# KL divergence
samp.5b.kl <- mptSimMinD(
  theta = start,
  C = C5b,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.5b.kl, file.path("samp-model5b-kl.rds"))

# squared L2 distance
samp.5b.l2 <- mptSimMinD(
  theta = start,
  C = C5b,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.5b.l2, file.path("samp-model5b-l2.rds"))

#=======================================
# Model 5C
#=======================================
start <- rep(0.5, 5)
lower <- rep(1e-8, 5)
upper <- rep(1 - 1e-8, 5)

# KL divergence
samp.5c.kl <- mptSimMinD(
  theta = start,
  C = C5c,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.5c.kl, file.path("samp-model5c-kl.rds"))

# squared L2 distance
samp.5c.l2 <- mptSimMinD(
  theta = start,
  C = C5c,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.5c.l2, file.path("samp-model5c-l2.rds"))

#=======================================
# Model 6A
#=======================================
start <- rep(0.5, 6)
lower <- rep(1e-8, 6)
upper <- rep(1 - 1e-8, 6)

# KL divergence
samp.6a.kl <- mptSimMinD(
  theta = start,
  C = C6a,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.6a.kl, file.path("samp-model6a-kl.rds"))

# squared L2 distance
samp.6a.l2 <- mptSimMinD(
  theta = start,
  C = C6a,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.6a.l2, file.path("samp-model6a-l2.rds"))

#=======================================
# Model 6B
#=======================================
start <- rep(0.5, 6)
lower <- rep(1e-8, 6)
upper <- rep(1 - 1e-8, 6)

# KL divergence
samp.6b.kl <- mptSimMinD(
  theta = start,
  C = C6b,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.6b.kl, file.path("samp-model6b-kl.rds"))

# squared L2 distance
samp.6b.l2 <- mptSimMinD(
  theta = start,
  C = C6b,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.6b.l2, file.path("samp-model6b-l2.rds"))

#=======================================
# Model 6C
#=======================================
start <- rep(0.5, 6)
lower <- rep(1e-8, 6)
upper <- rep(1 - 1e-8, 6)

# KL divergence
samp.6c.kl <- mptSimMinD(
  theta = start,
  C = C6c,
  dist = "KL",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.6c.kl, file.path("samp-model6c-kl.rds"))

# squared L2 distance
samp.6c.l2 <- mptSimMinD(
  theta = start,
  C = C6c,
  dist = "L2",
  lower = lower,
  upper = upper,
  control = control,
  nsim = nsim
)
saveRDS(samp.6c.l2, file.path("samp-model6c-l2.rds"))
