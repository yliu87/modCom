#-------------------------------------------------------------------------------
# Monte Carlo summary for seven-item IRT models
#
# Author: Yang Liu
#
# Last modified: 12/22/2026
#-------------------------------------------------------------------------------

# irtAdaptCut: adaptive cutoff accounting for mass at zero
irtAdaptCut <- function(
  d,            # minimum discrepancies from converged fits (num)
  alpha = .01,  # target conditional close-fit proportion (num)
  zero = 1e-8   # tolerance for zero discrepancy (num)
)
{
  p0 <- mean(d <= zero, na.rm = T)
  alpha.star <- alpha + (1 - alpha) * p0
  quantile(d, probs = alpha.star, na.rm = T)
}

#-------------------------------------------------------------------------------
# convergence indicators (status = 1-4) and adaptive cutoffs
#-------------------------------------------------------------------------------
#=======================================
# higher-order DINA
#=======================================
# KL divergence
samp.dina.kl <- readRDS("samp-dina-kl.rds")
conv.dina.kl <- samp.dina.kl$status %in% 1:4
cut.dina.kl <- irtAdaptCut(samp.dina.kl$d[conv.dina.kl])
# squared L2 distance
samp.dina.l2 <- readRDS("samp-dina-l2.rds")
conv.dina.l2 <- samp.dina.l2$status %in% 1:4
cut.dina.l2 <- irtAdaptCut(samp.dina.l2$d[conv.dina.l2])

#=======================================
# one-dimensional model (2PL + 3PL)
#=======================================
# KL divergence
samp.unidim.kl <- readRDS("samp-unidim-kl.rds")
conv.unidim.kl <- samp.unidim.kl$status %in% 1:4
cut.unidim.kl <- irtAdaptCut(samp.unidim.kl$d[conv.unidim.kl])
# squared L2 distance
samp.unidim.l2 <- readRDS("samp-unidim-l2.rds")
conv.unidim.l2 <- samp.unidim.l2$status %in% 1:4
cut.unidim.l2 <- irtAdaptCut(samp.unidim.l2$d[conv.unidim.l2])

#=======================================
# bifactor model
#=======================================
# KL divergence
samp.bifac.kl <- readRDS("samp-bifac-kl.rds")
conv.bifac.kl <- samp.bifac.kl$status %in% 1:4
cut.bifac.kl <- irtAdaptCut(samp.bifac.kl$d[conv.bifac.kl])
# squared L2 distance
samp.bifac.l2 <- readRDS("samp-bifac-l2.rds")
conv.bifac.l2 <- samp.bifac.l2$status %in% 1:4
cut.bifac.l2 <- irtAdaptCut(samp.bifac.l2$d[conv.bifac.l2])

#=======================================
# two-factor EFA
#=======================================
# KL divergence
samp.efa2.kl <- readRDS("samp-efa2-kl.rds")
conv.efa2.kl <- samp.efa2.kl$status %in% 1:4
cut.efa2.kl <- irtAdaptCut(samp.efa2.kl$d[conv.efa2.kl])
# squared L2 distance
samp.efa2.l2 <- readRDS("samp-efa2-l2.rds")
conv.efa2.l2 <- samp.efa2.l2$status %in% 1:4
cut.efa2.l2 <- irtAdaptCut(samp.efa2.l2$d[conv.efa2.l2])

#-------------------------------------------------------------------------------
# summarize cutoffs and convergence rates
#-------------------------------------------------------------------------------
cut.kl <- c(cut.dina.kl, cut.unidim.kl, cut.bifac.kl, cut.efa2.kl)
cut.l2 <- c(cut.dina.l2, cut.unidim.l2, cut.bifac.l2, cut.efa2.l2)
conv.kl <- c(
  mean(conv.dina.kl), mean(conv.unidim.kl),
  mean(conv.bifac.kl), mean(conv.efa2.kl)
)
conv.l2 <- c(
  mean(conv.dina.l2), mean(conv.unidim.l2),
  mean(conv.bifac.l2), mean(conv.efa2.l2)
)

# seven binary items give 128 patterns with one sum constraint.
df <- 2^7 - 1 - 20  # df = 107
tab <- cbind(
  conv.kl,
  2 * cut.kl,
  sqrt(2 * cut.kl),
  sqrt(2 * cut.kl / df),
  conv.l2,
  cut.l2,
  sqrt(cut.l2),
  sqrt(cut.l2 / df)
)
rownames(tab) <- c("dina", "unidim", "bifac", "efa2")
colnames(tab) <- c(
  "kl.conv.rate",
  "kl.disc",
  "kl.metric",
  "kl.rmsea",
  "l2.conv.rate",
  "l2.disc",
  "l2.metric",
  "l2.rmsea"
)
