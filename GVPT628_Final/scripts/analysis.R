# GVPT 628: Ideological sorting in the United States, 1972-2024
# Input: data/anes.dta (ANES CDF February 5 2026 release)
# Packages: haven, dplyr, tidyr, ggplot2, readr
library(haven); library(dplyr); library(tidyr); library(ggplot2); library(readr)
raw <- read_dta('data/anes.dta')
d <- raw %>% transmute(year=as.numeric(VCF0004), party7=as.numeric(VCF0301),
 ideology7=as.numeric(VCF0803), weight=as.numeric(VCF0009z)) %>%
 filter(year>=1972) %>% mutate(
 party=case_when(party7 %in% 1:3 ~ 'Democrat',party7 %in% 5:7 ~ 'Republican',TRUE ~ NA_character_),
 ideology=case_when(ideology7 %in% 1:3 ~ 'Liberal',ideology7==4 ~ 'Moderate',ideology7 %in% 5:7 ~ 'Conservative',TRUE ~ NA_character_),
 crosspressured=(party=='Democrat' & ideology=='Conservative') | (party=='Republican' & ideology=='Liberal'),
 aligned=(party=='Democrat' & ideology=='Liberal') | (party=='Republican' & ideology=='Conservative')) %>%
 filter(!is.na(party),!is.na(ideology),!is.na(weight),weight>0)
trends <- d %>% group_by(year,party) %>% summarise(n=n(),
 liberal=100*sum(weight[ideology=='Liberal'])/sum(weight),
 moderate=100*sum(weight[ideology=='Moderate'])/sum(weight),
 conservative=100*sum(weight[ideology=='Conservative'])/sum(weight),
 crosspressured=100*sum(weight[crosspressured])/sum(weight),
 aligned=100*sum(weight[aligned])/sum(weight),.groups='drop')
write_csv(trends,'data/weighted_trends.csv')
for (metric in c('aligned','crosspressured','moderate')) {
 p <- ggplot(trends,aes(x=year,y=.data[[metric]],color=party)) +
 geom_line(linewidth=1) + geom_point(size=1.5) +
 labs(x='Election study year',y='Weighted share (%)',color=NULL,title=paste('Trend in',metric,'identification')) +
 theme_minimal(base_size=13) + theme(legend.position='bottom')
 ggsave(paste0('figures/',metric,'.png'),p,width=9,height=5,dpi=180)
}
# Limitations: no confidence intervals; review year-specific missingness and weighting
# instructions before treating differences as statistically significant.
