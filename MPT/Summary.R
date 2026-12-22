#-------------------------------------------------------------------------------
# Monte Carlo summary for source-monitoring MPT models
#
# Author: Yang Liu
#
# Last modified: 12/21/2026
#-------------------------------------------------------------------------------

# mptAdaptCut: adaptive cutoff accounting for mass at zero
mptAdaptCut <- function(
  d,            # sample of minimum discrepancies (num[nsim])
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
# Model 4
#=======================================
# KL divergence
samp.4.kl <- readRDS(file.path("samp-model4-kl.rds"))
conv.4.kl <- samp.4.kl$status %in% 1:4
cut.4.kl <- mptAdaptCut(samp.4.kl$d[conv.4.kl])
# squared L2 distance
samp.4.l2 <- readRDS(file.path("samp-model4-l2.rds"))
conv.4.l2 <- samp.4.l2$status %in% 1:4
cut.4.l2 <- mptAdaptCut(samp.4.l2$d[conv.4.l2])

#=======================================
# Model 5A
#=======================================
# KL divergence
samp.5a.kl <- readRDS(file.path("samp-model5a-kl.rds"))
conv.5a.kl <- samp.5a.kl$status %in% 1:4
cut.5a.kl <- mptAdaptCut(samp.5a.kl$d[conv.5a.kl])
# squared L2 distance
samp.5a.l2 <- readRDS(file.path("samp-model5a-l2.rds"))
conv.5a.l2 <- samp.5a.l2$status %in% 1:4
cut.5a.l2 <- mptAdaptCut(samp.5a.l2$d[conv.5a.l2])

#=======================================
# Model 5B
#=======================================
# KL divergence
samp.5b.kl <- readRDS(file.path("samp-model5b-kl.rds"))
conv.5b.kl <- samp.5b.kl$status %in% 1:4
cut.5b.kl <- mptAdaptCut(samp.5b.kl$d[conv.5b.kl])
# squared L2 distance
samp.5b.l2 <- readRDS(file.path("samp-model5b-l2.rds"))
conv.5b.l2 <- samp.5b.l2$status %in% 1:4
cut.5b.l2 <- mptAdaptCut(samp.5b.l2$d[conv.5b.l2])

#=======================================
# Model 5C
#=======================================
# KL divergence
samp.5c.kl <- readRDS(file.path("samp-model5c-kl.rds"))
conv.5c.kl <- samp.5c.kl$status %in% 1:4
cut.5c.kl <- mptAdaptCut(samp.5c.kl$d[conv.5c.kl])
# squared L2 distance
samp.5c.l2 <- readRDS(file.path("samp-model5c-l2.rds"))
conv.5c.l2 <- samp.5c.l2$status %in% 1:4
cut.5c.l2 <- mptAdaptCut(samp.5c.l2$d[conv.5c.l2])

#=======================================
# Model 6A
#=======================================
# KL divergence
samp.6a.kl <- readRDS(file.path("samp-model6a-kl.rds"))
conv.6a.kl <- samp.6a.kl$status %in% 1:4
cut.6a.kl <- mptAdaptCut(samp.6a.kl$d[conv.6a.kl])
# squared L2 distance
samp.6a.l2 <- readRDS(file.path("samp-model6a-l2.rds"))
conv.6a.l2 <- samp.6a.l2$status %in% 1:4
cut.6a.l2 <- mptAdaptCut(samp.6a.l2$d[conv.6a.l2])

#=======================================
# Model 6B
#=======================================
# KL divergence
samp.6b.kl <- readRDS(file.path("samp-model6b-kl.rds"))
conv.6b.kl <- samp.6b.kl$status %in% 1:4
cut.6b.kl <- mptAdaptCut(samp.6b.kl$d[conv.6b.kl])
# squared L2 distance
samp.6b.l2 <- readRDS(file.path("samp-model6b-l2.rds"))
conv.6b.l2 <- samp.6b.l2$status %in% 1:4
cut.6b.l2 <- mptAdaptCut(samp.6b.l2$d[conv.6b.l2])

#=======================================
# Model 6C
#=======================================
# KL divergence
samp.6c.kl <- readRDS(file.path("samp-model6c-kl.rds"))
conv.6c.kl <- samp.6c.kl$status %in% 1:4
cut.6c.kl <- mptAdaptCut(samp.6c.kl$d[conv.6c.kl])
# squared L2 distance
samp.6c.l2 <- readRDS(file.path("samp-model6c-l2.rds"))
conv.6c.l2 <- samp.6c.l2$status %in% 1:4
cut.6c.l2 <- mptAdaptCut(samp.6c.l2$d[conv.6c.l2])

#-------------------------------------------------------------------------------
# summarize cutoffs and convergence rates
#-------------------------------------------------------------------------------
cut.kl <- c(
  cut.4.kl, cut.5a.kl, cut.5b.kl, cut.5c.kl,
  cut.6a.kl, cut.6b.kl, cut.6c.kl
)
cut.l2 <- c(
  cut.4.l2, cut.5a.l2, cut.5b.l2, cut.5c.l2,
  cut.6a.l2, cut.6b.l2, cut.6c.l2
)
rate.kl <- c(
  mean(conv.4.kl), mean(conv.5a.kl), mean(conv.5b.kl), mean(conv.5c.kl),
  mean(conv.6a.kl), mean(conv.6b.kl), mean(conv.6c.kl)
)
rate.l2 <- c(
  mean(conv.4.l2), mean(conv.5a.l2), mean(conv.5b.l2), mean(conv.5c.l2),
  mean(conv.6a.l2), mean(conv.6b.l2), mean(conv.6c.l2)
)
df <- 6 - c(4, 5, 5, 5, 6, 6, 6)
tab <- cbind(
  rate.kl,
  2 * cut.kl,
  sqrt(2 * cut.kl),
  sqrt(2 * cut.kl / df),
  rate.l2,
  cut.l2,
  sqrt(cut.l2),
  sqrt(cut.l2 / df)
)
rownames(tab) <- c(
  "model4", 
  "model5a", 
  "model5b", 
  "model5c", 
  "model6a", 
  "model6b", 
  "model6c"
)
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
