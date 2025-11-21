############################################################
## STAT 5200 Take-Home Exam – Cong Ye
############################################################

## 0. Setup ------------------------------------------------------------

## Clear workspace (optional)
rm(list = ls())

## Load packages
## (install if needed: install.packages("lmtest"))
library(olsrr)

## Read data (assumes file is in working directory)
## Adjust file name/path if your txt has a different name.
dat <- read.table("takehomedata_2025.txt", header = TRUE)

## Basic variable setup
dat$region   <- factor(dat$region)
dat$region   <- relevel(dat$region, ref = "plains")  # plains as baseline
dat$log_tn   <- log(dat$tn)
dat$log_chl  <- log(dat$chl)
dat$log_secchi <- log(dat$secchi)

## Split by region (used later)
dat_P <- subset(dat, region == "plains")
dat_O <- subset(dat, region == "ozarks")


############################################################
## Part I: Chlorophyll and Nitrogen Relation
############################################################

## 1.1 Exploratory scatterplots ----------------------------------------

## Figure p1.1: Scatterplots under different transformations
pdf("figure/exam/p1.1.pdf", width = 7, height = 3)
par(mfrow = c(1, 3))

plot(dat$tn, dat$chl,
     xlab = "TN", ylab = "Chl",
     main = "Chl vs TN (original)")
plot(dat$tn, dat$log_chl,
     xlab = "TN", ylab = "log(Chl)",
     main = "log(Chl) vs TN")
plot(dat$log_tn, dat$log_chl,
     xlab = "log(TN)", ylab = "log(Chl)",
     main = "log(Chl) vs log(TN)")

par(mfrow = c(1, 1))
dev.off()


## 1.2 Pooled log–log linear models (Model 1 & Model 2) ----------------

## Full model: log_chl ~ log_tn * region
mod_log_full <- lm(log_chl ~ log_tn * region, data = dat)

## Reduced model: log_chl ~ log_tn
mod_log_red  <- lm(log_chl ~ log_tn, data = dat)

## Summaries
summary(mod_log_full)
summary(mod_log_red)

## ANOVA (F-test) comparing reduced vs full
anova(mod_log_red, mod_log_full)

## Extract key quantities for tables
resdf_full <- df.residual(mod_log_full)
resdf_red  <- df.residual(mod_log_red)
rss_full   <- sum(residuals(mod_log_full)^2)
rss_red    <- sum(residuals(mod_log_red)^2)
sigma_full <- summary(mod_log_full)$sigma
sigma_red  <- summary(mod_log_red)$sigma

R2_full    <- summary(mod_log_full)$r.squared
adjR2_full <- summary(mod_log_full)$adj.r.squared
R2_red     <- summary(mod_log_red)$r.squared
adjR2_red  <- summary(mod_log_red)$adj.r.squared

c(resdf_full = resdf_full, rss_full = rss_full,
  sigma_full = sigma_full, R2_full = R2_full, adjR2_full = adjR2_full)
c(resdf_red = resdf_red, rss_red = rss_red,
  sigma_red = sigma_red, R2_red = R2_red, adjR2_red = adjR2_red)


## 1.3 Diagnostics for reduced model (Model 2) -------------------------

pdf("figure/exam/p1.2.pdf", width = 7, height = 7)
par(mfrow = c(2, 2))
plot(mod_log_red)
par(mfrow = c(1, 1))
dev.off()

## Breusch–Pagan test for heteroskedasticity:
## variance modeled as function of log_tn and region
ols_test_breusch_pagan(mod_log_red)


## 1.4 Region-specific toy fits (log–log) ----------------------

## Separate regressions by region (for exploratory variance comparison)
lm_P_chl <- lm(log_chl ~ log_tn, data = dat_P)
lm_O_chl <- lm(log_chl ~ log_tn, data = dat_O)

summary(lm_P_chl)
summary(lm_O_chl)

sigma_P_chl <- summary(lm_P_chl)$sigma
sigma_O_chl <- summary(lm_O_chl)$sigma

sigma_P_chl
sigma_O_chl

## Boxplot of residuals by region from pooled reduced model (exploratory)
res_red <- residuals(mod_log_red)

pdf("figure/exam/p1_box_res_by_region.pdf", width = 5, height = 4)
boxplot(res_red ~ dat$region,
        xlab = "Region", ylab = "Residuals from pooled log–log model",
        main = "Residuals by region (exploratory)")
dev.off()


## 1.5 P(Y > Z | x) under reduced model (common distribution) ----------

## Under Model 2, log(Chl) | TN is identical in both regions, so P = 0.5.
## Still, define a function for completeness.

P_YgtZ_reduced <- function(tn_value) {
  ## tn_value is TN on original scale
  ## Under the reduced model, P is 0.5 for all tn.
  rep(0.5, length(tn_value))
}

## Example at TN = 0.70
P_YgtZ_reduced(0.70)


## 1.6 P(Y > Z | x) under full model (common sigma) --------------------

## Extract coefficients from full log–log model
coef_full <- coef(mod_log_full)
beta0 <- coef_full["(Intercept)"]
beta1 <- coef_full["log_tn"]
beta2 <- coef_full["regionozarks"]
beta3 <- coef_full["log_tn:regionozarks"]
sigma_full <- summary(mod_log_full)$sigma

## Mean log(Chl) functions for plains (P) and Ozarks (O) under full model
mu_P_full <- function(tn_value) {
  x <- log(tn_value)
  beta0 + beta1 * x
}

mu_O_full <- function(tn_value) {
  x <- log(tn_value)
  (beta0 + beta2) + (beta1 + beta3) * x
}

## P(Y > Z | x) under full model with common sigma
P_YgtZ_full <- function(tn_value) {
  mP <- mu_P_full(tn_value)
  mO <- mu_O_full(tn_value)
  num <- mP - mO
  den <- sqrt(2) * sigma_full
  pnorm(num / den)
}

## Value at TN = 0.70
P_YgtZ_full(0.70)

## Curve for TN in [0.40, 1.00]
tn_seq <- seq(0.40, 1.00, by = 0.01)
p_full_seq <- P_YgtZ_full(tn_seq)

pdf("figure/exam/p1.3.pdf", width = 5, height = 4)
plot(tn_seq, p_full_seq, type = "l",
     ylim = c(0, 1),
     xlab = "TN",
     ylab = "P(Chl_plains > Chl_ozarks | TN)",
     main = "P(Y > Z | x) under full log–log model")
abline(h = 0.5, lty = 2, col = "gray")
dev.off()


## 1.7 Alternative P(Y > Z | x) using region-specific sigmas -----------

## Use region-specific regressions and variances
mu_P_sep <- function(tn_value) {
  predict(lm_P_chl, newdata = data.frame(log_tn = log(tn_value)))
}
mu_O_sep <- function(tn_value) {
  predict(lm_O_chl, newdata = data.frame(log_tn = log(tn_value)))
}

P_YgtZ_sep <- function(tn_value) {
  mP <- mu_P_sep(tn_value)
  mO <- mu_O_sep(tn_value)
  num <- mP - mO
  den <- sqrt(sigma_P_chl^2 + sigma_O_chl^2)
  pnorm(num / den)
}

## Example at TN = 0.70
P_YgtZ_sep(0.70)

## (Optional) curve if you want to compare
p_sep_seq <- P_YgtZ_sep(tn_seq)

## Example overlay plot (not used in main text)
# pdf("figure/exam/p1_prob_compare.pdf", width = 5, height = 4)
# plot(tn_seq, p_full_seq, type = "l", ylim = c(0,1),
#      xlab = "TN", ylab = "P(Chl_plains > Chl_ozarks)",
#      main = "P(Y > Z | x): common vs region-specific sigma")
# lines(tn_seq, p_sep_seq, col = "red", lty = 2)
# legend("topright", legend = c("Full model common sigma", "Separate sigmas"),
#        col = c("black", "red"), lty = c(1,2), bty = "n")
# dev.off()



############################################################
## Part II: Secchi Depth and Chlorophyll Relation
############################################################

## 2.1 Exploratory plots -----------------------------------------------

pdf("figure/exam/p2.1.pdf", width = 7, height = 3)
par(mfrow = c(1, 3))

plot(dat$chl, dat$secchi,
     xlab = "Chl", ylab = "Secchi",
     main = "Secchi vs Chl (original)")
plot(dat$chl, dat$log_secchi,
     xlab = "Chl", ylab = "log(Secchi)",
     main = "log(Secchi) vs Chl")
plot(dat$log_chl, dat$secchi,
     xlab = "log(Chl)", ylab = "Secchi",
     main = "Secchi vs log(Chl)")

par(mfrow = c(1, 1))
dev.off()


## 2.2 Gamma GLMs: reduced and full -----------------------------------

## Reduced model (Model 4): log(mu) = beta0 + beta1*log_chl
mod_secchi_red <- glm(
  secchi ~ log_chl,
  family = Gamma(link = "log"),
  data   = dat
)

## Full model (Model 3): log(mu) = beta0 + beta1*log_chl
##                       + beta2*region + beta3*log_chl:region
mod_secchi_full <- glm(
  secchi ~ log_chl * region,
  family = Gamma(link = "log"),
  data   = dat
)

summary(mod_secchi_red)
summary(mod_secchi_full)

## AIC/BIC comparison
AIC(mod_secchi_red, mod_secchi_full)
BIC(mod_secchi_red, mod_secchi_full)


## 2.3 Likelihood ratio test (Gamma GLM with dispersion) ---------------

## Deviances and df
dev_red  <- deviance(mod_secchi_red)
dev_full <- deviance(mod_secchi_full)
df_red   <- df.residual(mod_secchi_red)
df_full  <- df.residual(mod_secchi_full)

dev_red
dev_full
df_red
df_full

## Dispersion estimate (from full model)
phi_hat <- summary(mod_secchi_full)$dispersion
phi_hat

## Raw deviance difference
dev_diff <- dev_red - dev_full
df_diff  <- df_red - df_full

dev_diff
df_diff

## Scaled LR statistic and p-value
LR_scaled <- dev_diff / phi_hat
p_LR_gamma <- pchisq(LR_scaled, df = df_diff, lower.tail = FALSE)

LR_scaled
p_LR_gamma

## Cross-check with built-in LRT
anova(mod_secchi_red, mod_secchi_full, test = "LRT")


## 2.4 Optional diagnostics (Gamma GLM) --------------------------------

## Deviance residuals by region (exploratory)
res_dev <- residuals(mod_secchi_full, type = "deviance")

pdf("figure/exam/p2_box_devres_by_region.pdf", width = 5, height = 4)
boxplot(res_dev ~ dat$region,
        xlab = "Region",
        ylab = "Deviance residuals (Gamma GLM)",
        main = "Deviance residuals by region")
dev.off()



############################################################
## Part III: Full Maximum Likelihood for Gamma Regression
############################################################

## 3.1 Design matrices for full and reduced models ---------------------

## Response
y <- dat$secchi

## Model matrices (no intercept in model.matrix; include it via formula)
X_full <- model.matrix(~ log_chl * region, data = dat)     # full: beta0,beta1,beta2,beta3
X_red  <- model.matrix(~ log_chl, data = dat)              # reduced: beta0,beta1

p_full <- ncol(X_full)
p_red  <- ncol(X_red)


## 3.2 Gamma log-likelihood function -----------------------------------

## We parameterize with beta (regression) and log_phi to enforce phi > 0.
gamma_negloglik <- function(par, y, X) {
  p       <- ncol(X)
  beta    <- par[1:p]
  log_phi <- par[p + 1]
  phi     <- exp(log_phi)                 # phi > 0
  eta     <- as.vector(X %*% beta)
  mu      <- exp(eta)                     # log link: mu = exp(eta)

  shape <- 1 / phi                        # k = 1/phi
  scale <- phi * mu                       # theta_i = phi * mu_i

  ## Gamma density with shape=k and scale=theta
  ll <- sum(dgamma(y, shape = shape, scale = scale, log = TRUE))

  return(-ll)   # optim minimizes
}


## 3.3 Starting values from GLM fits -----------------------------------

## Full model starting values
beta_start_full <- coef(mod_secchi_full)
phi_start_full  <- summary(mod_secchi_full)$dispersion
par_start_full  <- c(beta_start_full, log(phi_start_full))

## Reduced model starting values
beta_start_red <- coef(mod_secchi_red)
phi_start_red  <- summary(mod_secchi_red)$dispersion
par_start_red  <- c(beta_start_red, log(phi_start_red))


## 3.4 Optim for full and reduced models -------------------------------

## Full ML fit
opt_full <- optim(
  par       = par_start_full,
  fn        = gamma_negloglik,
  y         = y,
  X         = X_full,
  method    = "BFGS",
  hessian   = TRUE,
  control   = list(maxit = 1000)
)

opt_full$convergence   # should be 0 for success
par_hat_full <- opt_full$par
logLik_full  <- -opt_full$value

par_hat_full
logLik_full

## Reduced ML fit
opt_red <- optim(
  par       = par_start_red,
  fn        = gamma_negloglik,
  y         = y,
  X         = X_red,
  method    = "BFGS",
  hessian   = TRUE,
  control   = list(maxit = 1000)
)

opt_red$convergence
par_hat_red <- opt_red$par
logLik_red  <- -opt_red$value

par_hat_red
logLik_red


## 3.5 Likelihood ratio test (full ML) ---------------------------------

## Full ML LRT for H0: beta2 = beta3 = 0 (no region effect)

LR_stat_ML <- 2 * (logLik_full - logLik_red)
df_diff_ML <- p_full - p_red  # should be 2
p_LR_ML    <- pchisq(LR_stat_ML, df = df_diff_ML, lower.tail = FALSE)

LR_stat_ML
df_diff_ML
p_LR_ML
