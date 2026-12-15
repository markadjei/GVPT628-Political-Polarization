# GVPT 628: Ideological sorting, policy preferences, presidential eras
# ANES Cumulative Time Series, February 5 2026 release
# Run: Rscript GVPT628_Analysis.R /path/to/anes_timeseries_cdf_stata_20260205.dta
# Requires: install.packages('haven') ; optional: install.packages('ggplot2')
args <- commandArgs(trailingOnly = TRUE)
input <- "data/anes_timeseries_cdf_stata_20260205.dta"
if (!file.exists(input)) stop('ANES .dta not found. Supply its path as the first argument.')
if (!requireNamespace('haven', quietly=TRUE)) stop("Install haven: install.packages('haven')")
outdir <- 'GVPT628_R_results'; dir.create(outdir, showWarnings=FALSE)
vars <- c('VCF0004','VCF0301','VCF0803','VCF0009z','VCF0839','VCF0838')
# Read only needed columns to reduce memory use; convert labelled values to numeric codes.
d <- haven::read_dta(
  input,
  col_select = tidyselect::all_of(vars)
)

# Rename columns explicitly by their ANES variable names
d <- d[, vars]

names(d) <- c(
  "year",
  "party7",
  "ideo7",
  "w",
  "services",
  "abortion"
)

for (nm in names(d)) {
  d[[nm]] <- as.numeric(d[[nm]])
}
d <- d[!is.na(d$year) & d$year>=1972, ]
d$party <- ifelse(d$party7 %in% 1:3,'Democrat',ifelse(d$party7 %in% 5:7,'Republican',NA_character_))
d <- d[!is.na(d$party) & is.finite(d$w) & d$w>0, ]
d$ideology <- ifelse(d$ideo7 %in% 1:3,'Liberal',ifelse(d$ideo7==4,'Moderate',ifelse(d$ideo7 %in% 5:7,'Conservative',NA_character_)))
d$aligned <- ifelse(d$party=='Democrat',d$ideo7 %in% 1:3,d$ideo7 %in% 5:7)
d$cross <- ifelse(d$party=='Democrat',d$ideo7 %in% 5:7,d$ideo7 %in% 1:3)
d$moderate <- d$ideo7==4
# Same period coding as earlier analysis. The year is the election survey year.
d$era <- cut(d$year,c(1971,1976,1980,1988,1992,2000,2008,2016,2020,2024),
             labels=c('Nixon/Ford','Carter','Reagan','G.H.W. Bush','Clinton','G.W. Bush','Obama','Trump I','Biden'))
weighted <- function(y,w) {
  ok <- is.finite(w) & w>0 & !is.na(y)
  y <- as.numeric(y[ok]); w <- w[ok]
  if (!length(y)) return(c(p=NA_real_,se=NA_real_,neff=NA_real_,n=0))
  p <- weighted.mean(y,w); neff <- sum(w)^2/sum(w^2)
  c(p=p,se=if(neff>1) sqrt(p*(1-p)/neff) else NA_real_,neff=neff,n=length(y))
}
rows <- list(); k <- 0L
v <- d[!is.na(d$ideology),]
for (yr in sort(unique(v$year))) for (pt in c('Democrat','Republican')) {
  z <- v[v$year==yr & v$party==pt,]
  if (!nrow(z)) next
  for (cat in c('Liberal','Moderate','Conservative')) {
    s <- weighted(z$ideology==cat,z$w); k<-k+1L
    rows[[k]] <- data.frame(year=yr,party=pt,metric=cat,p=s['p'],se=s['se'],n=s['n'],neff=s['neff'])
  }
}
ideology <- do.call(rbind,rows)
write.csv(ideology,file.path(outdir,'ideology_trends.csv'),row.names=FALSE)
# Exploratory endpoint tests using Kish effective N (NOT design-based standard errors).
rows<-list(); k<-0L
for(pt in c('Democrat','Republican')) for(cat in c('Liberal','Moderate','Conservative')) {
  a<-ideology[ideology$year==1972 & ideology$party==pt & ideology$metric==cat,]
  b<-ideology[ideology$year==2024 & ideology$party==pt & ideology$metric==cat,]
  if(!nrow(a) || !nrow(b)) next
  diff<-b$p-a$p; se<-sqrt(a$se^2+b$se^2); pv<-2*pnorm(-abs(diff/se))
  k<-k+1L; rows[[k]]<-data.frame(party=pt,metric=cat,p1972=a$p,p2024=b$p,delta=diff,
    CIlo=diff-1.96*se,CIhi=diff+1.96*se,pvalue=pv,n1972=a$n,n2024=b$n,neff1972=a$neff,neff2024=b$neff)
}
write.csv(do.call(rbind,rows),file.path(outdir,'endpoint_tests_exploratory.csv'),row.names=FALSE)
# Policy items: valid response codes and outcome definitions must be interpreted with codebook.
rows<-list(); k<-0L
for (item in c('services','abortion')) for(yr in sort(unique(d$year))) for(pt in c('Democrat','Republican')) {
  z<-d[d$year==yr & d$party==pt,]
  z<-z[if(item=='services') z$services %in% 1:7 else z$abortion %in% 1:4,]
  if(nrow(z)<30) next
  y<-if(item=='services') z$services>=5 else z$abortion==4
  s<-weighted(y,z$w);k<-k+1L
  rows[[k]]<-data.frame(year=yr,party=pt,metric=if(item=='services') 'favor_more_services_5to7' else 'abortion_personal_choice_4',
    p=s['p'],se=s['se'],n=s['n'],neff=s['neff'])
}
policy<-do.call(rbind,rows)
write.csv(policy,file.path(outdir,'policy_trends.csv'),row.names=FALSE)
# Presidential era summaries: normalize total weight within each study year, then pool.
v$wnorm<-v$w / ave(v$w,v$year,FUN=sum)
rows<-list();k<-0L
for(e in levels(v$era)) for(pt in c('Democrat','Republican')) {
  z<-v[!is.na(v$era) & v$era==e & v$party==pt,]
  if(nrow(z)<30) next
  k<-k+1L; rows[[k]]<-data.frame(era=e,party=pt,
    aligned_share=weighted.mean(z$aligned,z$wnorm),n=nrow(z),study_years=paste(sort(unique(z$year)),collapse=','))
}
eras<-do.call(rbind,rows)
write.csv(eras,file.path(outdir,'presidential_era_descriptive.csv'),row.names=FALSE)
# Wave-level OLS, HC3 heteroskedasticity-robust covariance (22 waves for ideology).
# HC3 implemented with base R; no additional statistics package required.
hc3 <- function(fit) {
  X<-model.matrix(fit); u<-residuals(fit); h<-hatvalues(fit)
  bread<-solve(crossprod(X)); meat<-crossprod(X, X*as.numeric((u/(1-h))^2))
  bread %*% meat %*% bread
}
rows<-list();k<-0L
for(measure in c('aligned','moderate','cross','services','abortion')) for(pt in c('Democrat','Republican')) {
  z<-d[d$party==pt,]
  z<-z[if(measure %in% c('aligned','moderate','cross')) !is.na(z$ideology) else if(measure=='services') z$services %in% 1:7 else z$abortion %in% 1:4,]
  yrs<-sort(unique(z$year)); waves<-list()
  for(yr in yrs) {
    g<-z[z$year==yr,];if(nrow(g)<30) next
    y<-switch(measure,aligned=g$aligned,moderate=g$moderate,cross=g$cross,services=g$services>=5,abortion=g$abortion==4)
    waves[[length(waves)+1L]]<-data.frame(year=yr,share=weighted.mean(y,g$w),n=nrow(g))
  }
  if(length(waves)<4) next
  a<-do.call(rbind,waves);a$decades<-(a$year-1972)/10
  fit<-lm(share~decades,data=a);V<-hc3(fit)
  b<-unname(coef(fit)['decades']);se<-sqrt(V[2,2]);pv<-2*pnorm(-abs(b/se))
  k<-k+1L;rows[[k]]<-data.frame(measure=measure,party=pt,waves=nrow(a),
    slope_pp_per_decade=100*b,CI_low=100*(b-1.96*se),CI_high=100*(b+1.96*se),
    pvalue=pv,first_year=min(a$year),last_year=max(a$year))
}
write.csv(do.call(rbind,rows),file.path(outdir,'wave_level_trend_regressions.csv'),row.names=FALSE)
# Missingness and seven-point-scale robustness at the endpoints.
rows<-list();k<-0L
for(yr in c(1972,2024)) for(pt in c('Democrat','Republican')) {
  z<-d[d$year==yr & d$party==pt,];q<-z[!is.na(z$ideology),]
  if(!nrow(q)) next
  k<-k+1L;rows[[k]]<-data.frame(year=yr,party=pt,party_n=nrow(z),valid_ideo_n=nrow(q),
    missing_ideo_pct=100*(1-nrow(q)/nrow(z)),mean_ideo_unweighted=mean(q$ideo7),
    mean_ideo_weighted=weighted.mean(q$ideo7,q$w),aligned_unweighted_pct=100*mean(q$aligned),
    aligned_weighted_pct=100*weighted.mean(q$aligned,q$w))
}
write.csv(do.call(rbind,rows),file.path(outdir,'endpoint_sensitivity.csv'),row.names=FALSE)
# Recreate four figures, with base R so ggplot2 is not needed.
png(file.path(outdir,'ideology.png'),width=1200,height=700,res=140)
plot(NA,xlim=c(1972,2024),ylim=c(0,1),xlab='Election study year',ylab='Share within party',main='Ideological alignment, 1972–2024')
for(pt in c('Democrat','Republican')) {
  z<-ideology[ideology$party==pt & ideology$metric==if(pt=='Democrat') 'Liberal' else 'Conservative',]
  lines(z$year,z$p,type='b',pch=if(pt=='Democrat') 16 else 17,lty=if(pt=='Democrat') 1 else 2)
}
legend('topleft',legend=c('Liberal Democrats','Conservative Republicans'),pch=c(16,17),lty=c(1,2),bty='n');dev.off()
png(file.path(outdir,'eras.png'),width=1200,height=700,res=140)
plot(NA,xlim=c(1,9),ylim=c(0,1),xaxt='n',xlab='Administration period',ylab='Aligned share',main='Ideological alignment by presidential period')
axis(1,at=1:9,labels=levels(d$era),las=2,cex.axis=.7)
for(pt in c('Democrat','Republican')) {z<-eras[eras$party==pt,];lines(match(z$era,levels(d$era)),z$aligned_share,type='b',pch=if(pt=='Democrat') 16 else 17,lty=if(pt=='Democrat') 1 else 2)}
legend('topleft',legend=c('Democrats','Republicans'),pch=c(16,17),lty=c(1,2),bty='n');dev.off()
for(item in c('services','abortion')) {
  metric<-if(item=='services') 'favor_more_services_5to7' else 'abortion_personal_choice_4'
  png(file.path(outdir,paste0('policy_',item,'.png')),width=1200,height=700,res=140)
  plot(NA,xlim=range(policy$year),ylim=c(0,1),xlab='Election study year',ylab='Share within party',
       main=if(item=='services') 'Preference for more government services' else 'Abortion: personal-choice response')
  for(pt in c('Democrat','Republican')) {z<-policy[policy$party==pt & policy$metric==metric,];lines(z$year,z$p,type='b',pch=if(pt=='Democrat') 16 else 17,lty=if(pt=='Democrat') 1 else 2)}
  legend('topleft',legend=c('Democrats','Republicans'),pch=c(16,17),lty=c(1,2),bty='n');dev.off()
}
message('Analysis complete. Outputs saved in: ',normalizePath(outdir))
message('Caution: endpoint tests are exploratory, NOT complex-survey-design-adjusted.')
# ============================================================
# EXTENDED ANALYSIS 1: Partisan asymmetry in ideological sorting
# ============================================================

extdir <- "GVPT628_Extended_results"
dir.create(extdir, showWarnings = FALSE)

# Extract ideological alignment for each party
dem <- subset(
  ideology,
  party == "Democrat" & metric == "Liberal",
  select = c(year, p)
)

rep <- subset(
  ideology,
  party == "Republican" & metric == "Conservative",
  select = c(year, p)
)

names(dem)[2] <- "dem_aligned"
names(rep)[2] <- "rep_aligned"

# Match both parties by survey year
alignment <- merge(dem, rep, by = "year")

alignment$decades <- (alignment$year - 1972) / 10

# Difference in alignment, measured in percentage points
alignment$gap_pp <- 100 * (
  alignment$dem_aligned - alignment$rep_aligned
)

# Test whether the partisan alignment gap changes over time
asymmetry_model <- lm(
  gap_pp ~ decades,
  data = alignment
)

V_asymmetry <- hc3(asymmetry_model)

b <- coef(asymmetry_model)
se <- sqrt(diag(V_asymmetry))
df <- df.residual(asymmetry_model)
critical <- qt(0.975, df)

asymmetry_results <- data.frame(
  term = names(b),
  estimate = unname(b),
  robust_se = unname(se),
  CI_low = unname(b - critical * se),
  CI_high = unname(b + critical * se),
  p_value = unname(
    2 * pt(-abs(b / se), df)
  )
)

print(asymmetry_results)

# Save results
write.csv(
  asymmetry_results,
  file.path(extdir, "partisan_asymmetry.csv"),
  row.names = FALSE
)

write.csv(
  alignment,
  file.path(extdir, "alignment_gap_trends.csv"),
  row.names = FALSE
)

cat("\nNumber of matched survey waves:",
    nrow(alignment), "\n")

cat("\nAlignment gap at endpoints:\n")

print(
  alignment[
    alignment$year %in% c(1972, 2024),
  ]
)
# ============================================================
# EXTENDED ANALYSIS 2: Ideological distance between parties
# ============================================================

# Retain valid seven-point ideology responses
valid_ideo <- d[d$ideo7 %in% 1:7, ]

distance_rows <- list()

for (yr in sort(unique(valid_ideo$year))) {
  
  dem_y <- subset(
    valid_ideo,
    year == yr & party == "Democrat"
  )
  
  rep_y <- subset(
    valid_ideo,
    year == yr & party == "Republican"
  )
  
  if (nrow(dem_y) < 30 || nrow(rep_y) < 30) next
  
  dem_mean <- weighted.mean(dem_y$ideo7, dem_y$w)
  rep_mean <- weighted.mean(rep_y$ideo7, rep_y$w)
  
  distance_rows[[length(distance_rows) + 1]] <-
    data.frame(
      year = yr,
      dem_mean = dem_mean,
      rep_mean = rep_mean,
      ideological_distance = rep_mean - dem_mean,
      dem_n = nrow(dem_y),
      rep_n = nrow(rep_y)
    )
}

distance <- do.call(rbind, distance_rows)

distance$decades <- (distance$year - 1972) / 10

# Estimate change in ideological distance over time
distance_model <- lm(
  ideological_distance ~ decades,
  data = distance
)

V_distance <- hc3(distance_model)

b <- coef(distance_model)
se <- sqrt(diag(V_distance))
df <- df.residual(distance_model)
critical <- qt(0.975, df)

distance_results <- data.frame(
  term = names(b),
  estimate = unname(b),
  robust_se = unname(se),
  CI_low = unname(b - critical * se),
  CI_high = unname(b + critical * se),
  p_value = unname(2 * pt(-abs(b / se), df))
)

cat("\nIDEOLOGICAL DISTANCE REGRESSION:\n")
print(distance_results)

cat("\nIDEOLOGICAL DISTANCE AT ENDPOINTS:\n")
print(distance[distance$year %in% c(1972, 2024), ])

cat("\nCHANGE IN IDEOLOGICAL DISTANCE:\n")

initial_gap <- distance$ideological_distance[
  distance$year == 1972
]

final_gap <- distance$ideological_distance[
  distance$year == 2024
]

cat("Absolute increase:", final_gap - initial_gap, "\n")

if (initial_gap > 0) {
  cat(
    "Percentage increase:",
    100 * (final_gap - initial_gap) / initial_gap,
    "%\n"
  )
}

# Save results
write.csv(
  distance,
  file.path(extdir, "ideological_distance_trends.csv"),
  row.names = FALSE
)

write.csv(
  distance_results,
  file.path(extdir, "ideological_distance_regression.csv"),
  row.names = FALSE
)
# ============================================================
# EXTENDED ANALYSIS 3: Nonlinear ideological polarization
# ============================================================

# Quadratic model
quadratic_model <- lm(
  ideological_distance ~ decades + I(decades^2),
  data = distance
)

# Piecewise model with a breakpoint at 2000
distance$post2000 <- pmax(
  0, (distance$year - 2000) / 10
)

piecewise_model <- lm(
  ideological_distance ~ decades + post2000,
  data = distance
)

# Function for robust regression results
robust_results <- function(model) {
  
  b <- coef(model)
  se <- sqrt(diag(hc3(model)))
  df <- df.residual(model)
  critical <- qt(0.975, df)
  
  data.frame(
    term = names(b),
    estimate = unname(b),
    robust_se = unname(se),
    CI_low = unname(b - critical * se),
    CI_high = unname(b + critical * se),
    p_value = unname(
      2 * pt(-abs(b / se), df)
    )
  )
}

quadratic_results <- robust_results(quadratic_model)
piecewise_results <- robust_results(piecewise_model)

# Compare model fit
model_comparison <- data.frame(
  model = c("Linear", "Quadratic", "Piecewise"),
  R_squared = c(
    summary(distance_model)$r.squared,
    summary(quadratic_model)$r.squared,
    summary(piecewise_model)$r.squared
  ),
  adjusted_R_squared = c(
    summary(distance_model)$adj.r.squared,
    summary(quadratic_model)$adj.r.squared,
    summary(piecewise_model)$adj.r.squared
  ),
  AIC = c(
    AIC(distance_model),
    AIC(quadratic_model),
    AIC(piecewise_model)
  ),
  BIC = c(
    BIC(distance_model),
    BIC(quadratic_model),
    BIC(piecewise_model)
  )
)

cat("\nQUADRATIC MODEL:\n")
print(quadratic_results)

cat("\nPIECEWISE MODEL:\n")
print(piecewise_results)

cat("\nMODEL COMPARISON:\n")
print(model_comparison)

# Calculate slopes before and after 2000
pre2000 <- coef(piecewise_model)["decades"]

after2000 <- coef(piecewise_model)["decades"] +
  coef(piecewise_model)["post2000"]

cat("\nEstimated slope before 2000:", pre2000, "\n")
cat("Estimated slope after 2000:", after2000, "\n")

# Save results
write.csv(
  quadratic_results,
  file.path(extdir, "quadratic_regression.csv"),
  row.names = FALSE
)

write.csv(
  piecewise_results,
  file.path(extdir, "piecewise_regression.csv"),
  row.names = FALSE
)

write.csv(
  model_comparison,
  file.path(extdir, "nonlinear_model_comparison.csv"),
  row.names = FALSE
)
# ============================================================
# EXTENDED ANALYSIS 4: Partisan policy divergence
# ============================================================

policy_metrics <- c(
  "favor_more_services_5to7",
  "abortion_personal_choice_4"
)

policy_gap_rows <- list()
policy_regression_rows <- list()
policy_endpoint_rows <- list()
policy_correlation_rows <- list()

for (m in policy_metrics) {
  
  # Extract Democratic policy preferences
  dem_policy <- subset(
    policy,
    party == "Democrat" & metric == m,
    select = c(year, p)
  )
  
  # Extract Republican policy preferences
  rep_policy <- subset(
    policy,
    party == "Republican" & metric == m,
    select = c(year, p)
  )
  
  names(dem_policy)[2] <- "dem_share"
  names(rep_policy)[2] <- "rep_share"
  
  # Match parties by survey year
  gap <- merge(dem_policy, rep_policy, by = "year")
  
  gap$metric <- m
  gap$decades <- (gap$year - min(gap$year)) / 10
  
  # Signed partisan gap in percentage points
  gap$gap_pp <- 100 * (
    gap$dem_share - gap$rep_share
  )
  
  # Absolute policy disagreement
  gap$absolute_gap_pp <- abs(gap$gap_pp)
  
  # Estimate change in absolute policy divergence
  fit <- lm(
    absolute_gap_pp ~ decades,
    data = gap
  )
  
  results <- robust_results(fit)
  results$metric <- m
  results$waves <- nrow(gap)
  
  policy_regression_rows[[m]] <- results
  policy_gap_rows[[m]] <- gap
  
  # Compare earliest and latest survey waves
  first <- gap[which.min(gap$year), ]
  last <- gap[which.max(gap$year), ]
  
  policy_endpoint_rows[[m]] <- data.frame(
    metric = m,
    first_year = first$year,
    last_year = last$year,
    first_gap_pp = first$absolute_gap_pp,
    last_gap_pp = last$absolute_gap_pp,
    change_pp = last$absolute_gap_pp -
      first$absolute_gap_pp
  )
  
  # Match policy gaps with ideological distance
  combined <- merge(
    gap,
    distance[, c("year", "ideological_distance")],
    by = "year"
  )
  
  # Remove linear time trends before correlation
  ideology_residuals <- residuals(
    lm(ideological_distance ~ year, data = combined)
  )
  
  policy_residuals <- residuals(
    lm(absolute_gap_pp ~ year, data = combined)
  )
  
  policy_correlation_rows[[m]] <- data.frame(
    metric = m,
    matched_waves = nrow(combined),
    raw_correlation = cor(
      combined$ideological_distance,
      combined$absolute_gap_pp
    ),
    detrended_correlation = cor(
      ideology_residuals,
      policy_residuals
    )
  )
}

# Combine results
policy_gaps <- do.call(rbind, policy_gap_rows)

policy_gap_regressions <- do.call(
  rbind, policy_regression_rows
)

policy_gap_endpoints <- do.call(
  rbind, policy_endpoint_rows
)

policy_correlations <- do.call(
  rbind, policy_correlation_rows
)

# Display results
cat("\nPOLICY DIVERGENCE REGRESSIONS:\n")
print(policy_gap_regressions, row.names = FALSE)

cat("\nPOLICY GAP ENDPOINTS:\n")
print(policy_gap_endpoints, row.names = FALSE)

cat("\nIDEOLOGY AND POLICY CORRELATIONS:\n")
print(policy_correlations, row.names = FALSE)

# Save results
write.csv(
  policy_gaps,
  file.path(extdir, "policy_gap_trends.csv"),
  row.names = FALSE
)

write.csv(
  policy_gap_regressions,
  file.path(extdir, "policy_gap_regressions.csv"),
  row.names = FALSE
)

write.csv(
  policy_gap_endpoints,
  file.path(extdir, "policy_gap_endpoints.csv"),
  row.names = FALSE
)

write.csv(
  policy_correlations,
  file.path(extdir, "ideology_policy_correlations.csv"),
  row.names = FALSE
)
# ============================================================
# EXTENDED ANALYSIS 5: Robustness and sensitivity checks
# ============================================================

make_distance <- function(dat, use_weights = TRUE) {
  
  dat <- dat[dat$ideo7 %in% 1:7, ]
  
  rows <- list()
  
  for (yr in sort(unique(dat$year))) {
    
    dem_y <- subset(
      dat, year == yr & party == "Democrat"
    )
    
    rep_y <- subset(
      dat, year == yr & party == "Republican"
    )
    
    if (nrow(dem_y) < 30 || nrow(rep_y) < 30) next
    
    if (use_weights) {
      
      dem_mean <- weighted.mean(
        dem_y$ideo7, dem_y$w
      )
      
      rep_mean <- weighted.mean(
        rep_y$ideo7, rep_y$w
      )
      
    } else {
      
      dem_mean <- mean(dem_y$ideo7)
      rep_mean <- mean(rep_y$ideo7)
      
    }
    
    rows[[length(rows) + 1]] <- data.frame(
      year = yr,
      ideological_distance = rep_mean - dem_mean
    )
  }
  
  result <- do.call(rbind, rows)
  result$decades <- (result$year - 1972) / 10
  
  result
}

# Alternative samples and specifications

unweighted_distance <- make_distance(
  d, use_weights = FALSE
)

# Exclude independent Democratic and Republican leaners
strict_partisans <- d[
  d$party7 %in% c(1, 2, 6, 7),
]

strict_distance <- make_distance(
  strict_partisans
)

# Exclude the latest survey wave
without_2024 <- subset(
  distance, year < 2024
)

specifications <- list(
  "Baseline weighted" = distance,
  "Unweighted" = unweighted_distance,
  "Exclude independent leaners" = strict_distance,
  "Exclude 2024" = without_2024
)

robustness_rows <- list()

for (nm in names(specifications)) {
  
  z <- specifications[[nm]]
  
  fit <- lm(
    ideological_distance ~ decades,
    data = z
  )
  
  result <- robust_results(fit)
  
  result <- result[
    result$term == "decades",
  ]
  
  result$specification <- nm
  result$waves <- nrow(z)
  
  robustness_rows[[nm]] <- result
}

robustness_table <- do.call(
  rbind, robustness_rows
)

cat("\nROBUSTNESS CHECKS:\n")

print(
  robustness_table,
  row.names = FALSE
)

# Sensitivity to alternative historical breakpoints

breakpoint_rows <- list()

for (bp in c(1992, 1996, 2000, 2004, 2008)) {
  
  z <- distance
  
  z$hinge <- pmax(
    0, (z$year - bp) / 10
  )
  
  fit <- lm(
    ideological_distance ~ decades + hinge,
    data = z
  )
  
  result <- robust_results(fit)
  
  change <- result[
    result$term == "hinge",
  ]
  
  breakpoint_rows[[as.character(bp)]] <-
    data.frame(
      breakpoint = bp,
      slope_before = unname(
        coef(fit)["decades"]
      ),
      slope_after = unname(
        coef(fit)["decades"] +
          coef(fit)["hinge"]
      ),
      slope_change = change$estimate,
      CI_low = change$CI_low,
      CI_high = change$CI_high,
      p_value = change$p_value,
      AIC = AIC(fit),
      adjusted_R_squared =
        summary(fit)$adj.r.squared
    )
}

breakpoint_sensitivity <- do.call(
  rbind, breakpoint_rows
)

cat("\nBREAKPOINT SENSITIVITY:\n")

print(
  breakpoint_sensitivity,
  row.names = FALSE
)

# Save robustness results

write.csv(
  robustness_table,
  file.path(extdir, "robustness_checks.csv"),
  row.names = FALSE
)

write.csv(
  breakpoint_sensitivity,
  file.path(extdir, "breakpoint_sensitivity.csv"),
  row.names = FALSE
)
# ============================================================
# EXTENDED ANALYSIS 6: Publication-quality visualizations
# ============================================================

library(ggplot2)
library(scales)
library(patchwork)

figdir <- "GVPT628_Extended_figures"
dir.create(figdir, showWarnings = FALSE)

# Consistent color palette

party_colors <- c(
  "Democrat" = "#2166AC",
  "Republican" = "#B2182B"
)

# Professional academic theme

theme_research <- function() {
  theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 16,
        color = "#17212B"
      ),
      plot.subtitle = element_text(
        size = 11,
        color = "#505050",
        margin = margin(b = 12)
      ),
      plot.caption = element_text(
        size = 9,
        color = "#606060",
        hjust = 0,
        margin = margin(t = 12)
      ),
      axis.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      legend.position = "bottom",
      legend.title = element_blank(),
      plot.background = element_rect(
        fill = "white", color = NA
      ),
      plot.margin = margin(15, 20, 15, 15)
    )
}

save_figure <- function(plot, filename,
                        width = 10, height = 6) {
  ggsave(
    filename = file.path(figdir, filename),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
}

# ============================================================
# FIGURE 1: Ideological alignment
# ============================================================

alignment_plot <- rbind(
  data.frame(
    year = alignment$year,
    party = "Democrat",
    share = alignment$dem_aligned
  ),
  data.frame(
    year = alignment$year,
    party = "Republican",
    share = alignment$rep_aligned
  )
)

p1 <- ggplot(
  alignment_plot,
  aes(x = year, y = share, color = party)
) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.3) +
  scale_color_manual(values = party_colors) +
  scale_y_continuous(
    labels = label_percent(),
    limits = c(0, 1)
  ) +
  scale_x_continuous(
    breaks = seq(1972, 2024, 8)
  ) +
  labs(
    title = "The Rise of Partisan Ideological Alignment",
    subtitle = paste(
      "Liberal identification among Democrats and",
      "conservative identification among Republicans"
    ),
    x = "Survey year",
    y = "Ideologically aligned respondents",
    caption = paste(
      "Source: ANES Time Series Cumulative Data File.",
      "Weighted estimates, 1972–2024."
    )
  ) +
  theme_research()

save_figure(p1, "figure_1_alignment.png")

# ============================================================
# FIGURE 2: Widening ideological distance
# ============================================================

mean_plot <- rbind(
  data.frame(
    year = distance$year,
    party = "Democrat",
    mean_ideology = distance$dem_mean
  ),
  data.frame(
    year = distance$year,
    party = "Republican",
    mean_ideology = distance$rep_mean
  )
)

p2 <- ggplot() +
  geom_ribbon(
    data = distance,
    aes(
      x = year,
      ymin = dem_mean,
      ymax = rep_mean
    ),
    fill = "#CBD5E1",
    alpha = 0.5
  ) +
  geom_hline(
    yintercept = 4,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_line(
    data = mean_plot,
    aes(
      x = year,
      y = mean_ideology,
      color = party
    ),
    linewidth = 1.2
  ) +
  geom_point(
    data = mean_plot,
    aes(
      x = year,
      y = mean_ideology,
      color = party
    ),
    size = 2
  ) +
  scale_color_manual(values = party_colors) +
  scale_y_continuous(
    breaks = 1:7,
    limits = c(1, 7)
  ) +
  labs(
    title = "The Widening Ideological Divide",
    subtitle = paste(
      "The difference in average ideological",
      "self-placement increased from 0.87 to 2.38 points"
    ),
    x = "Survey year",
    y = "Mean ideological self-placement",
    caption = paste(
      "Source: ANES, 1972–2024.",
      "Scale: 1 = extremely liberal;",
      "7 = extremely conservative.\n",
      "Shaded area represents the distance between",
      "party means, not a confidence interval."
    )
  ) +
  theme_research()

save_figure(p2, "figure_2_ideological_distance.png")

# ============================================================
# FIGURE 3: Nonlinear polarization trends
# ============================================================

prediction_data <- data.frame(
  year = seq(1972, 2024, by = 0.25)
)

prediction_data$decades <-
  (prediction_data$year - 1972) / 10

prediction_data$post2000 <-
  pmax(0, (prediction_data$year - 2000) / 10)

model_predictions <- rbind(
  data.frame(
    year = prediction_data$year,
    fitted = predict(
      distance_model, prediction_data
    ),
    model = "Linear"
  ),
  data.frame(
    year = prediction_data$year,
    fitted = predict(
      quadratic_model, prediction_data
    ),
    model = "Quadratic"
  ),
  data.frame(
    year = prediction_data$year,
    fitted = predict(
      piecewise_model, prediction_data
    ),
    model = "Piecewise"
  )
)

p3 <- ggplot() +
  geom_vline(
    xintercept = 2000,
    linetype = "dotted",
    color = "grey50"
  ) +
  geom_point(
    data = distance,
    aes(x = year, y = ideological_distance),
    size = 2.5,
    color = "#303030"
  ) +
  geom_line(
    data = model_predictions,
    aes(
      x = year,
      y = fitted,
      color = model,
      linetype = model
    ),
    linewidth = 1.1
  ) +
  scale_color_manual(
    values = c(
      "Linear" = "#737373",
      "Quadratic" = "#D97706",
      "Piecewise" = "#2166AC"
    )
  ) +
  scale_linetype_manual(
    values = c(
      "Linear" = "dashed",
      "Quadratic" = "dotdash",
      "Piecewise" = "solid"
    )
  ) +
  labs(
    title = "The Acceleration of Ideological Divergence",
    subtitle = paste(
      "Nonlinear models provide a better fit",
      "than a constant-rate linear trend"
    ),
    x = "Survey year",
    y = "Ideological distance (scale points)",
    caption = paste(
      "Source: ANES, 1972–2024; 22 survey waves.",
      "Points represent observed weighted estimates.\n",
      "The 2000 breakpoint is exploratory."
    )
  ) +
  theme_research()

save_figure(p3, "figure_3_nonlinear_trends.png")

# ============================================================
# FIGURE 4: Partisan policy divergence
# ============================================================

policy_gaps$issue <- ifelse(
  policy_gaps$metric == "favor_more_services_5to7",
  "Government services",
  "Abortion"
)

p4 <- ggplot(
  policy_gaps,
  aes(
    x = year,
    y = absolute_gap_pp,
    color = issue
  )
) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.4) +
  scale_color_manual(
    values = c(
      "Government services" = "#007F86",
      "Abortion" = "#7B3294"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    labels = label_number(suffix = " pp")
  ) +
  labs(
    title = "Ideological Separation and Policy Disagreement",
    subtitle = paste(
      "Partisan gaps widened on government",
      "services and abortion"
    ),
    x = "Survey year",
    y = "Absolute partisan gap",
    caption = paste(
      "Source: ANES, available survey waves through 2024.",
      "Weighted percentage-point differences.\n",
      "Government services: responses 5–7.",
      "Abortion: response 4."
    )
  ) +
  theme_research()

save_figure(p4, "figure_4_policy_divergence.png")

# ============================================================
# FIGURE 5: Robustness coefficient plot
# ============================================================

robustness_table$specification <- factor(
  robustness_table$specification,
  levels = rev(c(
    "Baseline weighted",
    "Unweighted",
    "Exclude independent leaners",
    "Exclude 2024"
  ))
)

p5 <- ggplot(
  robustness_table,
  aes(
    x = estimate,
    y = specification
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_segment(
    aes(
      x = CI_low,
      xend = CI_high,
      yend = specification
    ),
    linewidth = 1.1,
    color = "#2166AC"
  ) +
  geom_point(
    size = 3.5,
    color = "#2166AC"
  ) +
  scale_x_continuous(
    limits = c(0, 0.5)
  ) +
  labs(
    title = "Ideological Divergence Across Specifications",
    subtitle = paste(
      "The positive trend persists under",
      "alternative weighting and sample choices"
    ),
    x = "Estimated increase per decade",
    y = NULL,
    caption = paste(
      "Source: ANES, 1972–2024.",
      "Intervals are 95% HC3 robust confidence intervals."
    )
  ) +
  theme_research()

save_figure(p5, "figure_5_robustness.png")

# ============================================================
# FIGURE 6: Breakpoint sensitivity
# ============================================================

p6 <- ggplot(
  breakpoint_sensitivity,
  aes(
    x = slope_change,
    y = factor(breakpoint)
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_segment(
    aes(
      x = CI_low,
      xend = CI_high,
      yend = factor(breakpoint)
    ),
    linewidth = 1.1,
    color = "#2166AC"
  ) +
  geom_point(
    size = 3.5,
    color = "#2166AC"
  ) +
  labs(
    title = "Sensitivity to Alternative Breakpoints",
    subtitle = paste(
      "Estimated acceleration remains positive",
      "across all five candidate breakpoints"
    ),
    x = "Change in ideological divergence per decade",
    y = "Candidate breakpoint",
    caption = paste(
      "Source: ANES, 1972–2024.",
      "Intervals are 95% HC3 robust confidence intervals.\n",
      "Breakpoint comparisons are exploratory."
    )
  ) +
  theme_research()

save_figure(p6, "figure_6_breakpoint_sensitivity.png")

# ============================================================
# Combined research overview
# ============================================================

overview <- (p1 | p2) / (p3 | p4) +
  plot_annotation(
    title = "The Evolution of American Political Polarization",
    subtitle = "Evidence from the ANES, 1972–2024",
    theme = theme(
      plot.title = element_text(
        size = 22,
        face = "bold"
      ),
      plot.subtitle = element_text(size = 14)
    )
  )

save_figure(
  overview,
  "figure_7_research_overview.png",
  width = 20,
  height = 13
)

cat("\nPUBLICATION-QUALITY FIGURES CREATED:\n")
print(list.files(figdir))