## =====================================================================================
##  Code example: childhood adversity -> midlife burden at ages 50, 55 and 60 -> incident CVD
##
##  This script runs the core analyses of the paper on a SIMULATED data set,
##  code_example_data.csv (n = 2,000; made by simulate_example_data.R). The cohort data (HRS, ELSA,
##  SHARE, MHAS and CHARLS) are available from the study websites after registration and cannot be
##  redistributed, so the numbers below are not those of the paper.
##    Aim 1a  Linear mixed model: difference in the prevalence of each burden between participants
##            with and without the adversity at ages 50, 55 and 60, and its change per 5 years.
##    Aim 1b  Patterns of each burden between ages 50 and 60 (never, onset, remitted, persistent):
##            distribution and relative risk ratios vs never (multinomial logistic regression).
##    Aim 2   Structured life-course approach (Mishra et al., Int J Epidemiol 2009): Cox models
##            stratified by cohort for the saturated, critical-period, sensitive-period,
##            accumulation, onset, remission and null models; each model compared with the saturated
##            model (likelihood ratio test; adequate if P >= 0.10) and by AIC; the same comparison
##            among participants without and with the adversity, and burden x adversity interaction
##            tests in the sensitive-period, accumulation and critical period 60 models.
##    Aim 3   Parametric g-formula with interventional effects: CVD cases per 1000 exposed
##            participants at 3 and 5 years prevented when the burden of exposed participants (in all
##            windows or in one window) is replaced by the distribution among unexposed participants
##            with the same covariates and earlier burden; death without CVD is a competing event;
##            percentile bootstrap 95% CIs.
##  In the full analysis these steps are run in each of 10 multiply imputed data sets (combined by
##  Rubin's rules and, for likelihood ratio tests, the D2 rule), in each cohort (200 bootstrap
##  samples for the g-formula), and pooled across cohorts by DerSimonian-Laird random-effects
##  meta-analysis; here the two simulated cohorts are analyzed together (Cox models stratified by
##  cohort; cohort as a covariate elsewhere).
##
##  System requirements: R >= 4.1 (tested on Linux with R 4.5.3 and on macOS); packages data.table,
##  lme4, survival and nnet. No special hardware.
##  Installation: install.packages(c("data.table", "lme4", "survival", "nnet"))  (about 1 minute)
##  Demo: put code_example.R and code_example_data.csv in the same folder, then from that folder run
##        Rscript code_example.R   (run time about 30 seconds on a standard laptop)
##  Expected output: the result tables listed at the end of this file (fixed random seed).
##
##  code_example_data.csv: one row per participant (n = 2,000; simulated, not real data)
##    id               participant identifier
##    cohort           cohort (A or B)
##    female           1 = woman, 0 = man
##    birth_year       year of birth
##    pedu             parental education tertile (1 = lowest, 3 = highest)
##    adversity        childhood adversity (1 = yes, 0 = no)
##    dep_50/55/60     elevated depressive symptoms in the age 50, 55 and 60 windows (1 = yes)
##    slp_50/55/60     sleep problems in each window (1 = yes)
##    cm_50/55/60      cardiometabolic burden (>=2 of smoking, obesity, diabetes, hypertension) in each window
##    time             years from baseline (the interview at ages 58-62) to CVD, death or censoring
##    event            1 = incident CVD (heart disease or stroke)
##    death            1 = death without CVD (competing event)
## =====================================================================================

suppressMessages({ library(data.table); library(lme4); library(survival); library(nnet) })
options(width = 120)

## ---------- 1. Data ----------
D <- fread("code_example_data.csv")
D[, `:=`(byear_c = (birth_year - 1950) / 10, x = adversity, cohB = as.numeric(cohort == "B"),
         pedu2 = as.numeric(pedu == 2), pedu3 = as.numeric(pedu == 3))]
W <- c(50, 55, 60)
BU <- c(dep = "Elevated depressive symptoms", slp = "Sleep problems", cm = "Cardiometabolic burden")
est_ci <- function(e, se, f = identity, d = 2) sprintf(paste0("%.", d, "f (%.", d, "f, %.", d, "f)"), f(e), f(e - 1.96 * se), f(e + 1.96 * se))
fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

## ---------- 2. Aim 1a: linear mixed model with a participant random intercept ----------
aim1 <- rbindlist(lapply(names(BU), function(bu) {
  long <- rbindlist(lapply(W, function(t) D[, .(id, win = t, y = get(paste0(bu, "_", t)), x, female, byear_c, pedu, cohort)]))
  m1 <- lmer(y ~ factor(win) * x + female + byear_c + factor(pedu) + cohort + (1 | id), data = long)
  b <- fixef(m1); V <- as.matrix(vcov(m1))
  gaps <- sapply(W, function(t) {
    L <- setNames(rep(0, length(b)), names(b)); L["x"] <- 1
    if (t != W[1]) L[sprintf("factor(win)%d:x", t)] <- 1
    est_ci(100 * sum(L * b), 100 * sqrt(drop(t(L) %*% V %*% L)))
  })
  long[, w5 := (win - 55) / 5]
  m2 <- lmer(y ~ w5 * x + female + byear_c + factor(pedu) + cohort + (1 | id), data = long)
  e <- fixef(m2)["w5:x"]; se <- sqrt(vcov(m2)["w5:x", "w5:x"])
  data.table(burden = BU[bu], age50 = gaps[1], age55 = gaps[2], age60 = gaps[3],
             change_per5y = est_ci(100 * e, 100 * se), P_change = fmt_p(2 * pnorm(-abs(e / se))))
}))

## ---------- 3. Aim 1b: burden patterns between ages 50 and 60 (multinomial logistic regression) ----------
PAT <- c("never", "onset", "remitted", "persistent")
aim1b <- rbindlist(lapply(names(BU), function(bu) {
  b50 <- D[[paste0(bu, "_50")]]; b60 <- D[[paste0(bu, "_60")]]
  pat <- factor(ifelse(b50 == 0 & b60 == 0, "never", ifelse(b50 == 0, "onset", ifelse(b60 == 0, "remitted", "persistent"))), levels = PAT)
  dist <- sapply(0:1, function(a) sprintf("%.1f", 100 * prop.table(table(pat[D$x == a]))))
  m <- multinom(pat ~ x + female + byear_c + factor(pedu) + cohort, data = D, trace = FALSE)
  s <- summary(m)
  data.table(burden = BU[bu], pattern = PAT, `distribution, % (no / yes)` = paste(dist[, 1], "/", dist[, 2]),
             `RRR vs never` = c("1 (reference)", est_ci(s$coefficients[PAT[-1], "x"], s$standard.errors[PAT[-1], "x"], exp)))
}))

## ---------- 4. Aim 2: structured life-course approach, Cox models stratified by cohort ----------
lc_terms <- function(x50, x55, x60) {
  pat <- x50 * 4 + x55 * 2 + x60
  list(saturated = sapply(1:7, function(p) as.numeric(pat == p)),
       critical50 = cbind(x50), critical55 = cbind(x55), critical60 = cbind(x60), sensitive = cbind(x50, x55, x60),
       accumulation = cbind(count = x50 + x55 + x60),
       onset = cbind(onset = as.numeric((x50 == 0 & x55 == 1) | (x55 == 0 & x60 == 1))),
       remission = cbind(remission = as.numeric((x50 == 1 & x55 == 0) | (x55 == 1 & x60 == 0))),
       null = matrix(0, length(x50), 0))
}
fit_lc <- function(d, bu, adjust_x = TRUE) {                      # all life-course models in data d
  Tm <- lc_terms(d[[paste0(bu, "_50")]], d[[paste0(bu, "_55")]], d[[paste0(bu, "_60")]])
  Z <- as.matrix(d[, c(if (adjust_x) "x", "female", "byear_c", "pedu2", "pedu3"), with = FALSE])
  fits <- lapply(Tm, function(M) coxph(Surv(d$time, d$event) ~ cbind(M, Z) + strata(d$cohort), ties = "breslow"))
  ll <- sapply(fits, function(f) f$loglik[2]); k <- sapply(Tm, ncol)
  tab <- data.table(model = names(Tm), df = k, AIC = -2 * ll + 2 * (k + ncol(Z)))
  tab[, `:=`(dAIC = AIC - min(AIC), p_vs_saturated = ifelse(model == "saturated", NA, pchisq(2 * (ll["saturated"] - ll), 7 - k, lower.tail = FALSE)))]
  ok <- tab[model != "saturated" & p_vs_saturated >= 0.10]
  list(tab = tab, fits = fits, preferred = if (nrow(ok)) ok[which.min(AIC), model] else "none adequate")
}
hr <- function(f, n) { b <- coef(f)[seq_len(n)]; est_ci(b, sqrt(diag(vcov(f)))[seq_len(n)], exp) }
lr_int <- function(bu, model) {                                     # burden x adversity interaction (LR test)
  M <- lc_terms(D[[paste0(bu, "_50")]], D[[paste0(bu, "_55")]], D[[paste0(bu, "_60")]])[[model]]
  Z <- as.matrix(D[, .(x, female, byear_c, pedu2, pedu3)])
  f0 <- coxph(Surv(D$time, D$event) ~ cbind(M, Z) + strata(D$cohort), ties = "breslow")
  f1 <- coxph(Surv(D$time, D$event) ~ cbind(M, Z, M * D$x) + strata(D$cohort), ties = "breslow")
  pchisq(2 * (f1$loglik[2] - f0$loglik[2]), ncol(M), lower.tail = FALSE)
}
aim2 <- list(); aim2_hr <- list(); aim2_strata <- list()
for (bu in names(BU)) {
  r <- fit_lc(D, bu)
  aim2[[bu]] <- r$tab[, .(burden = BU[bu], model, df, dAIC = round(dAIC, 1), P_vs_saturated = fmt_p(p_vs_saturated),
                          preferred = ifelse(model == r$preferred, "<-", ""))]
  aim2_hr[[bu]] <- data.table(burden = BU[bu], term = c("sensitive: age 50", "sensitive: age 55", "sensitive: age 60", "accumulation: per window"),
                              HR = c(hr(r$fits$sensitive, 3), hr(r$fits$accumulation, 1)))
  s0 <- fit_lc(D[x == 0], bu, FALSE); s1 <- fit_lc(D[x == 1], bu, FALSE)
  aim2_strata[[bu]] <- data.table(burden = BU[bu],
    `preferred, no adversity` = s0$preferred, `preferred, adversity` = s1$preferred,
    `accumulation HR, no` = hr(s0$fits$accumulation, 1), `accumulation HR, yes` = hr(s1$fits$accumulation, 1),
    `P-int sensitive` = fmt_p(lr_int(bu, "sensitive")), `P-int accumulation` = fmt_p(lr_int(bu, "accumulation")),
    `P-int critical60` = fmt_p(lr_int(bu, "critical60")))
}
aim2 <- rbindlist(aim2); aim2_hr <- rbindlist(aim2_hr); aim2_strata <- rbindlist(aim2_strata)

## ---------- 5. Aim 3: parametric g-formula with interventional effects ----------
breslow <- function(T, status, lp) {                                # Breslow cumulative baseline hazard at event times
  ut <- sort(unique(T[status == 1])); o <- order(T); rs <- rev(cumsum(rev(exp(lp)[o])))
  idx <- findInterval(ut, T[o], left.open = TRUE) + 1; dd <- tabulate(match(T[status == 1], ut), length(ut))
  list(t = ut, H = cumsum(dd / rs[idx]))
}
SEQ <- unlist(lapply(W, function(t) paste(names(BU), t, sep = "_")))   # 50 -> 55 -> 60; dep -> slp -> cm in each window
SCEN <- list(natural = character(), psych_all = paste(rep(c("dep", "slp"), 3), rep(W, each = 2), sep = "_"),
             cm_all = paste("cm", W, sep = "_"), both_all = SEQ,
             psych_50 = c("dep_50", "slp_50"), psych_60 = c("dep_60", "slp_60"), cm_50 = "cm_50", cm_60 = "cm_60")
gformula <- function(d, HZ = c(3, 5), grid_step = 0.05, R = 2) {
  GRID <- seq(0, max(HZ), by = grid_step); hz_i <- match(round(HZ / grid_step), round(GRID / grid_step)) - 1
  C <- as.matrix(d[, .(female, byear_c, pedu2, pedu3, cohB)]); x <- d$x; Bv <- lapply(setNames(SEQ, SEQ), function(s) d[[s]])
  # (i) sequential logistic models for the 9 window-specific burdens, given adversity, covariates and all earlier burden
  mods <- lapply(setNames(seq_along(SEQ), SEQ), function(i)
    glm.fit(cbind(1, x, C, do.call(cbind, Bv[SEQ[seq_len(i - 1)]])), Bv[[SEQ[i]]], family = binomial())$coefficients)
  # (ii) cause-specific Cox models for CVD and for death without CVD (follow-up truncated at the longest horizon)
  T <- pmin(pmax(d$time, 0.01), max(HZ)); s1 <- as.numeric(d$event == 1 & d$time <= max(HZ)); s2 <- as.numeric(d$death == 1 & d$time <= max(HZ))
  Zh <- cbind(x, C, do.call(cbind, Bv))
  haz <- lapply(list(s1, s2), function(st) { b <- coef(coxph(Surv(T, st) ~ Zh, ties = "breslow")); B <- breslow(T, st, drop(Zh %*% b))
    ix <- findInterval(GRID + 1e-9, B$t); list(b = b, H = ifelse(ix >= 1, B$H[pmax(ix, 1)], 0)) })
  # (iii) Monte Carlo simulation (sample copied R times; common random numbers across scenarios)
  r <- rep(seq_len(nrow(d)), R); xs <- x[r]; Cs <- C[r, , drop = FALSE]; U <- lapply(setNames(SEQ, SEQ), function(s) runif(length(r)))
  sapply(SCEN, function(target) {
    sim <- list()
    for (i in seq_along(SEQ)) {
      s <- SEQ[i]; past <- do.call(cbind, sim[SEQ[seq_len(i - 1)]])
      lp <- drop(cbind(1, xs, Cs, past) %*% mods[[s]])
      if (s %in% target) lp <- ifelse(xs == 1, drop(cbind(1, 0, Cs, past) %*% mods[[s]]), lp)   # exposed: distribution of comparable unexposed
      sim[[s]] <- as.numeric(U[[s]] < plogis(lp))
    }
    Zs <- cbind(xs, Cs, do.call(cbind, sim[SEQ]))
    e1 <- exp(drop(Zs %*% haz[[1]]$b)); e2 <- exp(drop(Zs %*% haz[[2]]$b))
    S <- exp(-outer(e1, haz[[1]]$H) - outer(e2, haz[[2]]$H))                 # free of CVD and alive
    inc <- e1 * sweep(S[, -length(GRID), drop = FALSE], 2, diff(haz[[1]]$H), `*`)   # CVD increments with death competing
    cif <- t(apply(inc, 1, cumsum))[, hz_i, drop = FALSE]
    c(sapply(seq_along(HZ), function(h) c(mean(cif[xs == 0, h]), mean(cif[xs == 1, h]))))
  })
}
metrics <- function(g, HZ = c(3, 5)) {
  out <- c()
  for (h in seq_along(HZ)) {
    i0 <- 2 * h - 1; i1 <- 2 * h
    m <- c(excess = 1000 * (g[i1, "natural"] - g[i0, "natural"]), 1000 * (g[i1, "natural"] - g[i1, names(SCEN)[-1]]))
    names(m) <- paste0(HZ[h], "y_", c("excess", paste0("prevented_", names(SCEN)[-1])))
    out <- c(out, m)
  }
  out
}
set.seed(2026)                                                     # Monte Carlo draws and bootstrap samples
pt <- metrics(gformula(D))
boot <- t(replicate(50, metrics(gformula(D[sample(.N, .N, TRUE)]))))   # full analysis: 200 bootstrap samples per cohort
aim3 <- data.table(horizon = sub("y_.*", " years", names(pt)), quantity = sub("^\\d+y_", "", names(pt)),
                   `per 1000 (95% CI)` = sprintf("%.2f (%.2f, %.2f)", pt, apply(boot, 2, quantile, 0.025), apply(boot, 2, quantile, 0.975)))
aim3[, `% of excess` := ifelse(quantity == "excess", "", sprintf("%.0f%%", 100 * pt / rep(pt[grepl("excess", names(pt))], each = length(SCEN))))]

## ---------- 6. Results ----------
cat("\nAim 1a: adversity yes vs no, difference in prevalence (percentage points, 95% CI)\n"); print(aim1)
cat("\nAim 1b: burden patterns between ages 50 and 60\n"); print(aim1b)
cat("\nAim 2: life-course models, total sample (dAIC vs best model; LR test vs saturated model; <- = preferred)\n"); print(aim2)
print(aim2_hr)
cat("\nAim 2: by adversity (preferred model in each stratum) and burden x adversity interaction tests\n"); print(aim2_strata)
cat("\nAim 3: g-formula, CVD cases per 1000 exposed participants (50 bootstrap samples)\n"); print(aim3)


## ---------- Expected output (R 4.5.3; data.table, lme4, survival and nnet current CRAN versions) ----------
##
## Aim 1a: adversity yes vs no, difference in prevalence (percentage points, 95% CI)
##                          burden              age50               age55              age60         change_per5y P_change
##                          <char>             <char>              <char>             <char>               <char>   <char>
## 1: Elevated depressive symptoms 7.22 (3.44, 11.01)  6.78 (2.99, 10.56) 1.78 (-2.01, 5.56) -2.72 (-5.05, -0.40)    0.022
## 2:               Sleep problems  5.25 (0.89, 9.60)   5.22 (0.86, 9.58)  5.21 (0.85, 9.57)  -0.02 (-2.77, 2.73)    0.991
## 3:       Cardiometabolic burden  4.19 (0.02, 8.36) -1.53 (-5.69, 2.64) 3.03 (-1.13, 7.20)  -0.58 (-3.06, 1.90)    0.648
##
## Aim 1b: burden patterns between ages 50 and 60
##                           burden    pattern distribution, % (no / yes)      RRR vs never
##                           <char>     <char>                     <char>            <char>
##  1: Elevated depressive symptoms      never                68.3 / 62.6     1 (reference)
##  2: Elevated depressive symptoms      onset                12.8 / 11.4 1.01 (0.75, 1.35)
##  3: Elevated depressive symptoms   remitted                11.2 / 15.3 1.53 (1.16, 2.03)
##  4: Elevated depressive symptoms persistent                 7.7 / 10.7 1.55 (1.12, 2.15)
##  5:               Sleep problems      never                52.2 / 46.1     1 (reference)
##  6:               Sleep problems      onset                17.9 / 18.7 1.21 (0.94, 1.56)
##  7:               Sleep problems   remitted                15.6 / 16.5 1.21 (0.92, 1.58)
##  8:               Sleep problems persistent                14.3 / 18.7 1.47 (1.13, 1.92)
##  9:       Cardiometabolic burden      never                59.3 / 53.6     1 (reference)
## 10:       Cardiometabolic burden      onset                17.9 / 18.6 1.11 (0.86, 1.42)
## 11:       Cardiometabolic burden   remitted                 9.6 / 11.4 1.30 (0.95, 1.77)
## 12:       Cardiometabolic burden persistent                13.3 / 16.3 1.27 (0.97, 1.67)
##
## Aim 2: life-course models, total sample (dAIC vs best model; LR test vs saturated model; <- = preferred)
##                           burden        model    df  dAIC P_vs_saturated preferred
##                           <char>       <char> <int> <num>         <char>    <char>
##  1: Elevated depressive symptoms    saturated     7   8.5
##  2: Elevated depressive symptoms   critical50     1  16.2          0.003
##  3: Elevated depressive symptoms   critical55     1  16.5          0.003
##  4: Elevated depressive symptoms   critical60     1   7.3          0.093
##  5: Elevated depressive symptoms    sensitive     3   2.8          0.678
##  6: Elevated depressive symptoms accumulation     1   0.0          0.743        <-
##  7: Elevated depressive symptoms        onset     1  20.2         <0.001
##  8: Elevated depressive symptoms    remission     1  24.5         <0.001
##  9: Elevated depressive symptoms         null     0  24.7         <0.001
## 10:               Sleep problems    saturated     7   6.8
## 11:               Sleep problems   critical50     1  20.7         <0.001
## 12:               Sleep problems   critical55     1  19.0         <0.001
## 13:               Sleep problems   critical60     1  11.1          0.012
## 14:               Sleep problems    sensitive     3   2.9          0.393
## 15:               Sleep problems accumulation     1   0.0          0.520        <-
## 16:               Sleep problems        onset     1  30.4         <0.001
## 17:               Sleep problems    remission     1  32.1         <0.001
## 18:               Sleep problems         null     0  30.1         <0.001
## 19:       Cardiometabolic burden    saturated     7   6.9
## 20:       Cardiometabolic burden   critical50     1  11.8          0.010
## 21:       Cardiometabolic burden   critical55     1  27.7         <0.001
## 22:       Cardiometabolic burden   critical60     1   5.3          0.111
## 23:       Cardiometabolic burden    sensitive     3   0.0          0.898        <-
## 24:       Cardiometabolic burden accumulation     1   2.1          0.306
## 25:       Cardiometabolic burden        onset     1  28.4         <0.001
## 26:       Cardiometabolic burden    remission     1  31.3         <0.001
## 27:       Cardiometabolic burden         null     0  30.5         <0.001
##                           burden        model    df  dAIC P_vs_saturated preferred
##                           <char>       <char> <int> <num>         <char>    <char>
##                           burden                     term                HR
##                           <char>                   <char>            <char>
##  1: Elevated depressive symptoms        sensitive: age 50 1.26 (0.99, 1.61)
##  2: Elevated depressive symptoms        sensitive: age 55 1.27 (1.00, 1.62)
##  3: Elevated depressive symptoms        sensitive: age 60 1.52 (1.20, 1.94)
##  4: Elevated depressive symptoms accumulation: per window 1.35 (1.21, 1.50)
##  5:               Sleep problems        sensitive: age 50 1.25 (1.00, 1.56)
##  6:               Sleep problems        sensitive: age 55 1.34 (1.07, 1.67)
##  7:               Sleep problems        sensitive: age 60 1.49 (1.20, 1.86)
##  8:               Sleep problems accumulation: per window 1.36 (1.22, 1.50)
##  9:       Cardiometabolic burden        sensitive: age 50 1.44 (1.13, 1.83)
## 10:       Cardiometabolic burden        sensitive: age 55 1.03 (0.81, 1.30)
## 11:       Cardiometabolic burden        sensitive: age 60 1.57 (1.25, 1.98)
## 12:       Cardiometabolic burden accumulation: per window 1.33 (1.21, 1.47)
##
## Aim 2: by adversity (preferred model in each stratum) and burden x adversity interaction tests
##                          burden preferred, no adversity preferred, adversity accumulation HR, no accumulation HR, yes
##                          <char>                  <char>               <char>              <char>               <char>
## 1: Elevated depressive symptoms            accumulation         accumulation   1.32 (1.14, 1.52)    1.39 (1.17, 1.64)
## 2:               Sleep problems            accumulation         accumulation   1.34 (1.17, 1.54)    1.38 (1.17, 1.62)
## 3:       Cardiometabolic burden               sensitive         accumulation   1.33 (1.17, 1.50)    1.32 (1.12, 1.56)
##    P-int sensitive P-int accumulation P-int critical60
##             <char>             <char>           <char>
## 1:           0.729              0.521            0.301
## 2:           0.229              0.637            0.736
## 3:           0.841              0.973            0.762
##
## Aim 3: g-formula, CVD cases per 1000 exposed participants (50 bootstrap samples)
##     horizon            quantity    per 1000 (95% CI) % of excess
##      <char>              <char>               <char>      <char>
##  1: 3 years              excess 13.72 (-4.22, 31.31)
##  2: 3 years prevented_psych_all   5.28 (2.21, 11.37)         38%
##  3: 3 years    prevented_cm_all    3.40 (0.66, 6.51)         25%
##  4: 3 years  prevented_both_all   8.58 (4.14, 13.87)         63%
##  5: 3 years  prevented_psych_50    4.00 (1.19, 6.62)         29%
##  6: 3 years  prevented_psych_60  -0.12 (-2.08, 3.00)         -1%
##  7: 3 years     prevented_cm_50    3.02 (0.63, 5.96)         22%
##  8: 3 years     prevented_cm_60   0.40 (-0.53, 1.67)          3%
##  9: 5 years              excess 21.19 (-6.96, 47.92)
## 10: 5 years prevented_psych_all   8.07 (3.30, 16.95)         38%
## 11: 5 years    prevented_cm_all    5.25 (1.01, 9.95)         25%
## 12: 5 years  prevented_both_all  13.20 (5.98, 21.52)         62%
## 13: 5 years  prevented_psych_50   6.06 (1.89, 10.00)         29%
## 14: 5 years  prevented_psych_60  -0.17 (-3.15, 4.47)         -1%
## 15: 5 years     prevented_cm_50    4.67 (0.96, 9.42)         22%
## 16: 5 years     prevented_cm_60   0.60 (-0.77, 2.54)          3%
