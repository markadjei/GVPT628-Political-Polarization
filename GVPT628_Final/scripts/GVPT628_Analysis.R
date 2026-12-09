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
