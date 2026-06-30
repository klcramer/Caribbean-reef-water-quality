
#........................................................................................
#											
#                           DATA SUMMARIES AND STATISTICAL ANALYSES FOR PAPER 
#                  "Historical and modern data sources reveal long-term declines in 
#                             Caribbean coral reef water quality" by Cramer, et al.
#
#                                      KATIE CRAMER, JUNE 2026
#........................................................................................


 # packages for plotting and summarizing
require(gplots)
require(ggplot2)
require(plyr)
require(vegan)
require(plotrix)
require(scales) 
require(stats)
require(paletteer)
require(lubridate)

 # packages for modeling
require(lme4)
require(sjPlot)
require(emmeans)
require(effects)
require(AICcmodavg)
require(lsmeans)
require(DHARMa)
require(nlme)
require(splines)
require(marginaleffects)
require(MuMIn)
require(lmerTest)
 

# ........ OPEN DATA FILE ....................

CaseData <- read.csv("WQdataset.csv",header=T,as.is=T) 
str(CaseData)


# ...................... REGIONAL ANALYSES ...................................#

################################################################################

#..........FIG 3 - ANNUAL AVERAGES BY SITE (COLOR CODED BY COUNTRY) ..........

 #... Color code values in plot by country ...#
rb.vec <- paletteer_d("ggsci::category20_d3") #this palette looks best

CaseData$color <- rep(0,nrow(CaseData))
CaseData$color <- ifelse(CaseData$country == "Bahamas",rb.vec[1],"NA")
CaseData$color <- ifelse(CaseData$country == "Barbados",rb.vec[2],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Belize",rb.vec[3],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Bermuda",rb.vec[4],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Bonaire",rb.vec[5],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Colombia",rb.vec[6],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Costa Rica",rb.vec[7],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Cuba",rb.vec[8],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Curacao",rb.vec[9],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Jamaica",rb.vec[10],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Mexico",rb.vec[11],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Panama",rb.vec[12],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Puerto Rico",rb.vec[13],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Saba",rb.vec[14],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "United States",rb.vec[15],CaseData$color)
CaseData$color <- ifelse(CaseData$country == "Venezuela",rb.vec[16],CaseData$color)

### .... DIN - annual by site ............... ###
DIN.yr <- data.frame(cbind(as.character(CaseData$country),as.character(CaseData$site),
 as.character(CaseData$studyID),as.numeric(CaseData$year),as.numeric(CaseData$DIN),
 as.character(CaseData$color)))
DIN.yr <- DIN.yr[complete.cases(DIN.yr), ]
colnames(DIN.yr) <- c("country","site","studyID","year","DIN","color") 
DIN.yr$DIN <- as.numeric(as.character(DIN.yr$DIN))
DIN.yr$year <- as.numeric(as.character(DIN.yr$year))

 #... Remove reef sites that span less than 5 years ... #
# Compute year span for each reef site
DIN.yr.span <- ddply(DIN.yr, .(country,site), summarise,
  year.span=max(year)-min(year))
# Determine which reef sites have a span < 5 years
DIN.remove <- DIN.yr.span$site[DIN.yr.span$year.span<5] 
# Remove these reef sites from the dataset for summarizing
DIN.yr.sub <- subset(DIN.yr, !(site %in% DIN.remove))
# Exclude Laguna Larga, Cuba - extremely high DIN values and is a restricted lagoon w little water flow
DIN.yr.sub <- subset(DIN.yr.sub, site !="Laguna Larga")
str(DIN.yr.sub)
# Compute average of replicate measurements within a site and year 
DIN.yr2 <- ddply(DIN.yr.sub, .(country,site,year,color), summarise,
  DIN=mean(DIN)) 
DIN.yr2$year <- as.numeric(as.character(DIN.yr2$year))

 #... Overall Caribbean trend - generalized linear mixed effects model with country as random effect ...#
 # Plot DIN by year and site (color coded by country)
plot(jitter(DIN.yr2$year),jitter(DIN.yr2$DIN),pch=21,col="gray50",bg=DIN.yr2$color,cex=2,ylim=c(0,20),cex.axis=2)

 #... Comparison of models --> DIN  as function of year (fixed effect) and site (random effect) ...#
 # gaussian
m1.DIN <- lmer(DIN ~ year + (1|country),data=DIN.yr2)
summary(m1.DIN)
 # plot marginal effects (including fixed and random effects)... using sjPlot package
plot_model(m1.DIN, type = "pred", terms = "year",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1)
 # plot model fit (via residuals plots) --> fit not great - Cuba has very high variation
plot(simulateResiduals(m1.DIN))
 # try rescaling year? fit not any better than original glm model
DIN.yr2.scale <- transform(DIN.yr2,year_scale=scale(year))

 # gamma - model doesn't converge 
m.DIN.gamma <- glmer(DIN ~ year + (1|country),family = Gamma(link = "log"),data=DIN.yr2)
  # rescale year for gamma model --> this converges and fits better than gaussian glm
m.DIN.gamma.scale <- glmer(DIN ~ year_scale + (1|country),family = Gamma(link = "log"),data=DIN.yr2.scale, verbose=TRUE)
plot(simulateResiduals(m.DIN.gamma.scale))

 # negative binomial - this model does not converge
m.DIN.nb <- glmer.nb(DIN ~ year + (1|country),data=DIN.yr2, verbose=TRUE)
 # neg binomial with year scaled --> this is best fit so far !!
m.DIN.nb.scale <- glmer.nb(DIN ~ year_scale + (1|country),data=DIN.yr2.scale, verbose=TRUE)
plot(simulateResiduals(m.DIN.nb.scale))
a <- plot_model(m.DIN.nb.scale, type = "pred", terms = "year_scale[all]",title="",legend.title="",
 ci.style = "whisker",ci.lvl=0.95,pch=1, bias_correction = TRUE) 

 # polynomial fit (cubic splines) --> almost as good as nb.scaled
library(splines)
m.DIN.cs <- glmer(DIN ~ ns(year,2) + (1|country),data=DIN.yr2, verbose=TRUE, family = "poisson")
plot(simulateResiduals(m.DIN.cs))
plot_model(m.DIN.cs, type = "pred", terms = "year[all]",title="",legend.title="",
 ci.style = "whisker",ci.lvl=0.95,pch=1) 
summary(m.DIN.cs)
tab_model(m.DIN.cs)
 # try polynomial linear model (no random effect) -->  worse than cubic spline (many outliers)
m.DIN.poly.lm <- lm(DIN ~ poly(year,2,raw=TRUE),data=DIN.yr2)
plot(simulateResiduals(m.DIN.poly.lm))
plot_model(m.DIN.poly.lm, type = "pred", terms = "year[all]",title="",legend.title="",
 ci.style = "whisker",ci.lvl=0.95,pch=1) 
 # poly another way  --> worse than cubic spline (many outliers)
m.DIN.poly.2 <- lmer(DIN ~ year + I(year^2) + (1|country),data=DIN.yr2, verbose=TRUE)
plot(simulateResiduals(m.DIN.poly.2))
 # polynomial lm with random effect --> worse than cubic spline (many outliers)
poly.lm <- lmer(DIN ~ poly(year,2,raw=TRUE) + (1|country),data=DIN.yr2)
ranef(poly.lm)
plot(simulateResiduals(poly.lm))
plot_model(poly.lm, type = "pred", terms = "year[all]",title="",legend.title="",
 ci.style = "whisker",ci.lvl=0.95,pch=1) 

# ... Negative binomial with year re-scaled is best overall fit ...#
 # extract model outputs 
ranef(m.DIN.nb.scale) 
tab_model(m.DIN.nb.scale)
 # extract fitted values by year (averaged over all sites) for this model
print(a[1],n=Inf,na.print="")


### .... SRP - annual by site ............... ###
SRP.yr <- data.frame(cbind(as.character(CaseData$country),as.character(CaseData$site),as.character(CaseData$studyID),
 as.numeric(CaseData$year),as.numeric(CaseData$SRP),as.character(CaseData$color)))
SRP.yr <- SRP.yr[complete.cases(SRP.yr), ]
colnames(SRP.yr) <- c("country","site","studyID","year","SRP","color") 
SRP.yr$SRP <- as.numeric(as.character(SRP.yr$SRP))
SRP.yr$year <- as.numeric(as.character(SRP.yr$year))

 #... Remove reef sites that span less than 5 years ... #
# Compute year span for each site
SRP.yr.span <- ddply(SRP.yr, .(country,site), summarise,
  year.span=max(year)-min(year))
# Determine which reef sites have a span < 5 years
SRP.remove <- SRP.yr.span$site[SRP.yr.span$year.span<5] 
# Remove these reef sites from the dataset for summarizing
SRP.yr.sub <- subset(SRP.yr, !(site %in% SRP.remove))
# Exclude Laguna Larga, Cuba - extremely high SRP values and is a restricted lagoon w little water flow
SRP.yr.sub <- subset(SRP.yr.sub, site !="Laguna Larga")
str(SRP.yr.sub)
# Compute average of replicate measurements within a site and year 
SRP.yr2 <- ddply(SRP.yr.sub, .(country,site,year,color), summarise, SRP=mean(SRP)) 
SRP.yr2$year <- as.numeric(as.character(SRP.yr2$year)) 

 #... Overall Caribbean trend - generalized linear mixed effects model with country as random effect ...#
 # Plot SRP by year and site (color coded by country)
plot(jitter(SRP.yr2$year),jitter(SRP.yr2$SRP),pch=21,col="gray50",bg=SRP.yr2$color,cex=1.7)

 #... Comparison of models --> SRP  as function of year (fixed effect) and site (random effect) ...#
 # gaussian
m1.SRP <- lmer(SRP ~ year + (1|country),data=SRP.yr2)
summary(m1.SRP) ## not a great fit, but the best of all models explored. 
 # plot marginal effects (including fixed and random effects)... using sjPlot
b <- plot_model(m1.SRP, type = "pred", terms = "year",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1) 
 # plot model fit (via residuals plots) --> fit ok - some outliers
m1.SRP.res <- simulateResiduals(m1.SRP)
plot(m1.SRP.res)
 # plot residuals v country
plot(as.factor(SRP.yr2$country), m1.SRP.res$scaledResiduals)
 # model performance (AIC and R2)
summary(m1.SRP)
tab_model(m1.SRP)

 # negative binomial --> worse fit than linear model
m.SRP.nb <- glmer.nb(SRP ~ year + (1|country),data=SRP.yr2, verbose=TRUE)
plot(simulateResiduals(m.SRP.nb))
 # negative binomial with year rescaled --> fit even worse
SRP.yr2.scale <- transform(SRP.yr2,year_scale=scale(year))
m.SRP.nb.scale <- glmer.nb(SRP ~ year_scale + (1|country),data=SRP.yr2.scale)
m.SRP.nb.scale.res <-(simulateResiduals(m.SRP.nb.scale))
 # plot model fit (via residuals plots) --> terrible fit
plot(m.SRP.nb.scale.res)

 # gamma - model doesn't converge 
m.SRP.gamma <- glmer(SRP ~ year + (1|country),family = Gamma(link = "log"),data=SRP.yr2)
 # gamma with year rescaled 
m.SRP.gamma.scale <- glmer(SRP ~ year_scale + (1|country),family = Gamma(link = "log"),
 data=SRP.yr2.scale, verbose=TRUE) 
m.SRP.gamma.scale.res <- simulateResiduals(m.SRP.gamma.scale)
plot_model(m.SRP.gamma.scale, type = "pred", terms = "year_scale",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1) 
 # plot model fit (via residuals plots) --> worse fit than glm
plot(m.SRP.gamma.scale.res)
 # plot residuals v country
plot(as.factor(SRP.yr2.scale$country), m.SRP.gamma.scale.res$scaledResiduals)
 # model performance 
summary(m.SRP.gamma.scale)
tab_model(m.SRP.gamma.scale)

 # polynomial fit (cubic splines) --> poor fit
m.SRP.cs <- glmer(SRP ~ ns(year,2) + (1|country),data=SRP.yr2, verbose=TRUE, family = "poisson")
plot(simulateResiduals(m.SRP.cs))
 # cubic splines with year rescaled --> still poor fit
m.SRP.cs.scale <- glmer(SRP ~ ns(year_scale,2) + (1|country),data=SRP.yr2.scale, verbose=TRUE, family = "poisson")
plot(simulateResiduals(m.SRP.cs.scale))
 # poly another way (with poission dist) --> this does not converge
m.SRP.poly.2 <- lmer(SRP ~ year + I(year^2) + (1|country),data=SRP.yr2, 
 verbose=TRUE) 
 # poly with poission - year rescaled --> glm still better fit 
m.SRP.poly.2.scale <- lmer(SRP ~ year_scale + I(year_scale^2) + (1|country),data=SRP.yr2.scale, 
 verbose=TRUE) 
plot(simulateResiduals(m.SRP.poly.2.scale))

# ... Glm model is best overall fit ...#
 # extract model outputs 
ranef(m1.SRP) 
tab_model(m1.SRP)
 # extract fitted values by year (averaged over all sites) for this model
print(b[1],n=Inf,na.print="")


### .... N:P - annual by site ............... ### 
N.P.yr <- data.frame(cbind(as.character(CaseData$country),as.character(CaseData$site),as.character(CaseData$studyID),
 as.numeric(CaseData$year),as.numeric(CaseData$N.P),as.character(CaseData$color)))
N.P.yr <- N.P.yr[complete.cases(N.P.yr), ]
colnames(N.P.yr) <- c("country","site","studyID","year","N.P","color") 
N.P.yr$N.P <- as.numeric(as.character(N.P.yr$N.P))
N.P.yr$year <- as.numeric(as.character(N.P.yr$year))

 # remove reef sites that span less than 5 years
# compute year span for each studyID
N.P.yr.span <- ddply(N.P.yr, .(country,site), summarise,
  year.span=max(year)-min(year))
# determine which reef sites have a span < 5 years
N.P.remove <- N.P.yr.span$site[N.P.yr.span$year.span<5] 
# remove these reef sites from the dataset for summarizing
N.P.yr.sub <- subset(N.P.yr, !(site %in% N.P.remove))
# exclude Laguna Larga, Cuba - extremely high N.P values and is a restricted lagoon w little water flow
N.P.yr.sub <- subset(N.P.yr.sub, site !="Laguna Larga")
str(N.P.yr.sub)
# Compute average of replicate measurements within a site and year 
N.P.yr2 <- ddply(N.P.yr.sub, .(country,studyID,year,color), summarise,
  N.P=mean(N.P)) 
N.P.yr2$year <- as.numeric(as.character(N.P.yr2$year)) 

 #... Overall Caribbean trend - generalized linear mixed effects model with country as random effect ...#
 # Plot N:P by year and site (color coded by country)
plot(jitter(N.P.yr2$year),jitter(N.P.yr2$N.P),pch=21,col="gray50",bg=N.P.yr2$color,cex=1.7,ylim=c(0,320),xlim=c(1970,2020))

 #... Comparison of models --> N:P  as function of year (fixed effect) and site (random effect) ...#
# gaussian
m1.N.P <- lmer(N.P ~ year + (1|country),data=N.P.yr2) # singular fit - are random effects very small?
ranef(m1.N.P) # --> yes, random effects essentially zero - use glm
lm.N.P <- lm(N.P ~ year,data=N.P.yr2) # --> best fit!!
 # plot fixed effects (no random effects for this model)... using sjPlot
c <- plot_model(lm.N.P, type = "pred", terms = "year",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1) 
 # plot model fit (via residuals plots) - fit ok 
plot(simulateResiduals(m1.N.P))

#... Extract model outputs for linear model ...#
 # fitted values by year (averaged over all sites) 
print(c[1],n=Inf,na.print="")
tab_model(lm.N.P)


### .... Secchi depth - annual by site ............... ### 
Secchi.yr <- data.frame(cbind(as.character(CaseData$country),as.character(CaseData$site),
 as.character(CaseData$studyID),as.numeric(CaseData$year),as.numeric(CaseData$Secchi),
 as.character(CaseData$color)))
Secchi.yr <- Secchi.yr[complete.cases(Secchi.yr), ]
colnames(Secchi.yr) <- c("country","site","studyID","year","Secchi","color") 
Secchi.yr$Secchi <- as.numeric(as.character(Secchi.yr$Secchi))
Secchi.yr$year <- as.numeric(as.character(Secchi.yr$year))

 # remove reef sites that span less than 5 years
# compute year span for each studyID
Secchi.yr.span <- ddply(Secchi.yr, .(country,site), summarise,
  year.span=max(year)-min(year))
# determine which reef sites have a span < 5 years
Secchi.remove <- Secchi.yr.span$site[Secchi.yr.span$year.span<5] 
# remove these reef sites from the dataset for summarizing
Secchi.yr.sub <- subset(Secchi.yr, !(site %in% Secchi.remove))
# exclude Laguna Larga, Cuba - extremely high Secchi values and is a restricted lagoon w little water flow
Secchi.yr.sub <- subset(Secchi.yr.sub, site !="Laguna Larga")
str(Secchi.yr.sub)
# Compute average of replicate measurements within a site and year 
Secchi.yr2 <- ddply(Secchi.yr.sub, .(country,studyID,year,color), summarise,
  Secchi=mean(Secchi)) 
Secchi.yr2$year <- as.numeric(as.character(Secchi.yr2$year)) 

 #... Overall Caribbean trend - generalized linear mixed effects model with country as random effect ...#
 # Plot Secchi by year and site (color coded by country)
plot(jitter(Secchi.yr2$year),jitter(Secchi.yr2$Secchi),pch=21,col="gray50",bg=Secchi.yr2$color,cex=1.7)

 #... Comparison of models --> N:P  as function of year (fixed effect) and site (random effect) ...#
 # gaussian
m1.Secchi <- lmer(Secchi ~ year + (1|country),data=Secchi.yr2)
# plot model fit (via residuals plots) --> fit not great 
plot(simulateResiduals(m1.Secchi))

 # negative binomial --> this fits better than m1 model (gaussian dist)
m.Secchi.nb <- glmer.nb(Secchi ~ year + (1|country),data=Secchi.yr2, verbose=TRUE)
plot(simulateResiduals(m.Secchi.nb))
d <- plot_model(m.Secchi.nb, type = "pred", terms = "year",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1) 
 # neg binomial with year rescaled --> fit about the same as negative binomial
Secchi.yr2.scale <- transform(Secchi.yr2,year_scale=scale(year))
m.Secchi.nb.scale <- glmer.nb(Secchi ~ year_scale + (1|country),data=Secchi.yr2.scale, verbose=TRUE) 
plot(simulateResiduals(m.Secchi.nb.scale))
plot_model(m.Secchi.gamma.scale, type = "pred", terms = "year_scale",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1) 

 # gamma - model doesn't converge
m.Secchi.gamma <- glmer(Secchi ~ year + (1|country),family = Gamma(link = "log"),data=Secchi.yr2)
 # gamma with year rescaled --> terrible fit
m.Secchi.gamma.scale <- glmer(Secchi ~ year_scale + (1|country),family = Gamma(link = "log"),
 data=Secchi.yr2.scale, verbose=TRUE) 
plot(simulateResiduals(m.Secchi.gamma.scale))
plot_model(m.Secchi.gamma.scale, type = "pred", terms = "year_scale",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1) 

 # polynomial fit (cubic splines) --> neg binomial fit is better
m.Secchi.cs <- glmer(Secchi ~ ns(year,2) + (1|country),data=Secchi.yr2, verbose=TRUE, family = "poisson")
plot(simulateResiduals(m.Secchi.cs))
 # cubic splines with year rescaled --> neg binomial fit is still better
m.Secchi.cs.scale <- glmer(Secchi ~ ns(year_scale,2) + (1|country),data=Secchi.yr2.scale, verbose=TRUE, family = "poisson")
plot(simulateResiduals(m.Secchi.cs.scale)) 
 # poly another way (with poission dist) --> neg binomial fit is still better
m.Secchi.poly.2 <- lmer(Secchi ~ year + I(year^2) + (1|country),data=Secchi.yr2, 
 verbose=TRUE) 
plot(simulateResiduals(m.Secchi.poly.2)) 
 # poly with poission - year rescaled --> neg binomial fit is still better
m.Secchi.poly.2.scale <- lmer(Secchi ~ year_scale + I(year_scale^2) + (1|country),data=Secchi.yr2.scale, 
 verbose=TRUE) 
plot(simulateResiduals(m.Secchi.poly.2.scale))

 # extract model outputs 
ranef(m.Secchi.nb) 
tab_model(m.Secchi.nb)
 # extract fitted values by year (averaged over all sites) for this model
print(d[1],n=Inf,na.print="")


#..........FIG 4 - WATER QUALITY V CORAL COVER --> AVERAGE BY SITE AND DECADE .......... #

# DIN
avg.decade.DIN <- ddply(CaseData, .(site,decade), summarise,DIN=mean(as.numeric(na.omit(DIN))),
cc=mean(as.numeric(na.omit(coral.cover))))
avg.decade.DIN.df <- na.omit(avg.decade.DIN)
str(avg.decade.DIN.df)

# N.P
avg.decade.N.P <- ddply(CaseData, .(site,decade), summarise,N.P=mean(as.numeric(na.omit(N.P))),
cc=mean(as.numeric(na.omit(coral.cover))))
avg.decade.N.P.df <- na.omit(avg.decade.N.P)
str(avg.decade.N.P.df)

# SRP
avg.decade.SRP <- ddply(CaseData, .(site,decade), summarise,SRP=mean(as.numeric(na.omit(SRP))),
cc=mean(as.numeric(na.omit(coral.cover))))
avg.decade.SRP.df <- na.omit(avg.decade.SRP)
str(avg.decade.SRP.df)

# Secchi
avg.decade.Secchi <- ddply(CaseData, .(site,decade), summarise,Secchi=mean(as.numeric(na.omit(Secchi))),
cc=mean(as.numeric(na.omit(coral.cover))))
avg.decade.Secchi.df <- na.omit(avg.decade.Secchi)
str(avg.decade.Secchi.df)

# ...Create color vectors for DIN, SRP, N:P, Secchi ...#
 # determine number of sites for each WQ parameter
avg.decade.DIN.df$color <- rep(0,nrow(avg.decade.DIN.df))
unique(avg.decade.DIN.df$site) # n = 13 sites
unique(avg.decade.SRP.df$site) # n = 13 sites
unique(avg.decade.N.P.df$site) # n = 13 sites
unique(avg.decade.Secchi.df$site) # n = 7 sites

# DIN
avg.decade.DIN.df$color <- rep(0,nrow(avg.decade.DIN.df))
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Bellairs Research Institute","yellow2","NA")
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Carysfort Reef","maroon",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Discovery Bay" ,"deeppink1",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Puerto Morelos","blue",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Alligator Reef","cyan",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Looe Key","palegreen2",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Brighton","darkorange",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Fitts Village","dodgerblue",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Greensleeves","green",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Sandridge","purple",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Sandy Lane","beige",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Spring Gardens","lavender",avg.decade.DIN.df$color)
avg.decade.DIN.df$color <- ifelse(avg.decade.DIN.df$site == "Glovers Reef","orchid1",avg.decade.DIN.df$color)
# SRP
avg.decade.SRP.df$color <- rep(0,nrow(avg.decade.SRP.df))
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Bellairs Research Institute","yellow2","NA")
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Carysfort Reef","maroon",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Discovery Bay" ,"deeppink1",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Puerto Morelos","blue",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Alligator Reef","cyan",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Looe Key","palegreen2",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Brighton","darkorange",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Fitts Village","dodgerblue",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Greensleeves","green",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Sandridge","purple",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Sandy Lane","beige",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Spring Gardens","lavender",avg.decade.SRP.df$color)
avg.decade.SRP.df$color <- ifelse(avg.decade.SRP.df$site == "Glovers Reef","orchid1",avg.decade.SRP.df$color)
# N:P
avg.decade.N.P.df$color <- rep(0,nrow(avg.decade.N.P.df))
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Bellairs Research Institute","yellow2","NA")
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Carysfort Reef","maroon",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Discovery Bay" ,"deeppink1",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Puerto Morelos","blue",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Alligator Reef","cyan",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Looe Key","palegreen2",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Brighton","darkorange",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Fitts Village","dodgerblue",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Greensleeves","green",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Sandridge","purple",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Sandy Lane","beige",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Spring Gardens","lavender",avg.decade.N.P.df$color)
avg.decade.N.P.df$color <- ifelse(avg.decade.N.P.df$site == "Glovers Reef","orchid1",avg.decade.N.P.df$color)
# Secchi
c9 <- c("yellow2", "palegreen2","maroon", "orchid1", "deeppink1", "cyan","blue")
avg.decade.Secchi.df$color <- ifelse(avg.decade.Secchi.df$site == "Bellairs Research Institute",c9[1],"NA")
avg.decade.Secchi.df$color <- ifelse(avg.decade.Secchi.df$site == "Carrie Bow Cay",c9[2],avg.decade.Secchi.df$color)
avg.decade.Secchi.df$color <- ifelse(avg.decade.Secchi.df$site == "Carysfort Reef",c9[3],avg.decade.Secchi.df$color)
avg.decade.Secchi.df$color <- ifelse(avg.decade.Secchi.df$site == "Chengue Bay" ,c9[4],avg.decade.Secchi.df$color)
avg.decade.Secchi.df$color <- ifelse(avg.decade.Secchi.df$site == "Discovery Bay" ,c9[5],avg.decade.Secchi.df$color)
avg.decade.Secchi.df$color <- ifelse(avg.decade.Secchi.df$site == "La Parguera",c9[6],avg.decade.Secchi.df$color)
avg.decade.Secchi.df$color <- ifelse(avg.decade.Secchi.df$site == "Puerto Morelos",c9[7],avg.decade.Secchi.df$color)


 # ...... GLMMs - coral cover as a function of WQ param (fixed effect) and site (random effect) .... #

 #.... DIN .............
# gaussian
m1.DIN.cc <- lmer(cc ~ DIN + (1|site),data=avg.decade.DIN.df) 
ranef(m1.DIN.cc) # there are random effects
summary(m1.DIN.cc) # p value for DIN = 0.42 --> not sig
plot(simulateResiduals(m1.DIN.cc)) 
tab_model(m1.DIN.cc)

 # negative binomial --> also not a great fit
m.DIN.cc.nb <- glmer.nb(cc ~ DIN + (1|site),data=avg.decade.DIN.df, verbose=TRUE)
plot(simulateResiduals(m.DIN.cc.nb))
r.squaredGLMM(m.DIN.cc.nb) # p value for DIN = 0.57 --> not sig
summary(m.DIN.cc.nb)
tab_model(m.DIN.cc.nb)

 # gamma - worse fit than negative binomial 
m.DIN.cc.gamma <- glmer(cc ~ DIN + (1|site),data=avg.decade.DIN.df,family = Gamma(link = "log"))
summary(m.DIN.cc.gamma) # --> DIN not sig predictor of coral cover
plot(simulateResiduals(m.DIN.cc.gamma))

 # polynomial fit (cubic splines) --> worse than neg binomial
m.DIN.cc.cs <- glmer(cc ~ ns(DIN,2) + (1|site),data=avg.decade.DIN.df, verbose=TRUE, family = "poisson")
plot(simulateResiduals(m.DIN.cc.cs))
summary(m.DIN.cc.cs)
 # polymomial another way --> wierd fit and DIN still not sig
m.DIN.cc.poly <- glmer(cc ~ poly(DIN,2,raw=TRUE) + (1|site),data=avg.decade.DIN.df, verbose=TRUE, 
 family="poisson") # model residuals look best here, but shape of curve does not at all reflect data
plot(simulateResiduals(m.DIN.cc.poly))
summary(m.DIN.cc.poly) 
# --> none of these models show that DIN is sig predictor of coral cover

 #.... SRP .....................
# gaussian  --> poor fit
m1.SRP.cc <- lmer(cc ~ SRP + (1|site),data=avg.decade.SRP.df) 
ranef(m1.SRP.cc) # there are random effects
summary(m1.SRP.cc) # p value for SRP = 0.88 --> not sig
plot(simulateResiduals(m1.SRP.cc)) 

 # negative binomial --> also not a great fit
m.SRP.cc.nb <- glmer.nb(cc ~ SRP + (1|site),data=avg.decade.SRP.df, verbose=TRUE)
plot(simulateResiduals(m.SRP.cc.nb))
plot_model(m.SRP.cc.nb, type = "pred", terms = "SRP",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1) 
summary(m.SRP.cc.nb) # p value for SRP = 0.64 --> not significant
tab_model(m.SRP.cc.nb)

 # gamma - worse fit than negative binomial 
m.SRP.cc.gamma <- glmer(cc ~ SRP + (1|site),data=avg.decade.SRP.df,family = Gamma(link = "log"))
summary(m.SRP.cc.gamma) # p value for SRP = 0.35 --> not significant
plot(simulateResiduals(m.SRP.cc.gamma))

 # polynomial fit (cubic splines) --> poor fit as well
m.SRP.cc.cs <- glmer(cc ~ ns(SRP,2) + (1|site),data=avg.decade.SRP.df, verbose=TRUE, family = "poisson")
plot(simulateResiduals(m.SRP.cc.cs))
summary(m.SRP.cc.cs) # second slope for SRP is significant, but is driven by only one point
tab_model(m.SRP.cc.cs) 
plot_model(m.SRP.cc.cs, type = "pred", terms = "SRP",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1) 
   # even though second degree is significant and R2 is high, 
   # this is driven by one outlier point so not very informative
 # polymomial another way --> wierd fit and SRP still not sig
m.SRP.cc.poly <- glmer(cc ~ poly(SRP,2,raw=TRUE) + (1|site),data=avg.decade.SRP.df, verbose=TRUE, 
 family="poisson") # model residuals look best here, but shape of curve does not at all reflect data
plot(simulateResiduals(m.SRP.cc.poly))
summary(m.SRP.cc.poly) 
# --> none of these models reliably show that SRP is sig predictor of coral cover

 # ...... N:P ............... 
# gausssian
m1.N.P.cc <- lmer(cc ~ N.P + (1|site),data=avg.decade.N.P.df) 
plot(avg.decade.N.P.df$N.P,avg.decade.N.P.df$cc)
ranef(m1.N.P.cc) # there are random effects
summary(m1.N.P.cc) #N:P not significant predictor of coral cover
plot(simulateResiduals(m1.N.P.cc)) # --> fit ok
tab_model(m1.N.P.cc) # low conditional R2 and N:P not sig

 # negative binomial - fit is worse than gaussian
m.N.P.nb.cc <- glmer.nb(cc ~ N.P + (1|site),data=avg.decade.N.P.df, verbose=TRUE)
plot(simulateResiduals(m.N.P.nb.cc))
summary(m.N.P.nb.cc) # N:P not significant
tab_model(m.N.P.nb.cc)

 # gamma --> terrible fit 
m.N.P.gamma.cc <- glmer(cc ~ N.P + (1|site),data=avg.decade.N.P.df,family = Gamma(link = "log"))
plot(simulateResiduals(m.N.P.gamma.cc))
summary(m.N.P.gamma.cc) #N:P not a sig predictor
#tab_model(m.N.P.gamma.cc)

 # polynomial(cubic splines) --> best fit so far! 
# model residuals look best here, but shape of curve does not fit data points as well
m.N.P.cc.cs <- glmer(cc ~ ns(N.P,2) + (1|site),data=avg.decade.N.P.df, verbose=TRUE, family = "poisson")
plot(simulateResiduals(m.N.P.cc.cs))
plot_model(m.N.P.cc.cs, type = "pred", terms = "N.P[all]",title="",legend.title="",
 ci.style = "whisker",ci.lvl=0.95,pch=1) 
tab_model(m.N.P.cc.cs)
 # try polymomial another way
# very similar to cubic splines - curve does not reflect spread of data points well
m.N.P.poly.cc <- glmer(cc ~ poly(N.P,2,raw=TRUE) + (1|site),data=avg.decade.N.P.df, 
 verbose=TRUE, family="poisson") 
plot(simulateResiduals(m.N.P.poly.cc))
plot_model(m.N.P.poly.cc, type = "pred", terms = "N.P[all]",title="",legend.title="",
 ci.style = "whisker",ci.lvl=0.95,pch=1) 
tab_model(m.N.P.poly.cc)

 # polynomial lm with random effect  
  # --> this is the best overall fit considering diagnostic plots and comparison with data points!
poly.N.P.cc.lm <- lmer(cc ~ poly(N.P,2,raw=TRUE) + (1|site),data=avg.decade.N.P.df)
summary(poly.N.P.cc.lm)
plot(simulateResiduals(poly.N.P.lm))
plot_model(poly.N.P.cc.lm, type = "pred", terms = "N.P[all]",title="",legend.title="",
 ci.style = "whisker",ci.lvl=0.95,pch=1) 
tab_model(poly.N.P.cc.lm)


#... Secchi depth ......
 # gaussian
m1.Secchi.cc <- lmer(cc ~ Secchi + (1|site),data=avg.decade.Secchi.df) 
ranef(m1.Secchi.cc) # there are random effects 
plot_model(m1.Secchi.cc, type = "pred", terms = "Secchi",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1) 
 # plot model fit (via residuals plots) --> poor fit 
plot(simulateResiduals(m1.Secchi.cc))
r.squaredGLMM(m1.Secchi)
tab_model(m1.Secchi.cc) # non-significant

 # Neg binomial --> better fit than gaussian
m.Secchi.cc.nb <- glmer.nb(cc ~ Secchi + (1|site),data=avg.decade.Secchi.df, verbose=TRUE)
plot(simulateResiduals(m.Secchi.cc.nb))
plot_model(m.Secchi.cc.nb, type = "pred", terms = "Secchi",title="",legend.title="",
ci.style = "whisker",ci.lvl=0.95,pch=1) 
ranef(m.Secchi.cc.nb) #still random effects
tab_model(m.Secchi.cc.nb) # non-significant

 # gamma --> worse fit so far
m.Secchi.cc.gamma <- glmer(cc ~ Secchi + (1|site),data=avg.decade.Secchi.df,family = Gamma(link = "log"))
plot(simulateResiduals(m.Secchi.cc.gamma))
tab_model(m.Secchi.cc.gamma) # non-significant

 # polynomial fit (cubic splines)
m.Secchi.cc.cs <- glmer(cc ~ ns(Secchi,2) + (1|site),data=avg.decade.Secchi.df, verbose=TRUE, family = "poisson")
plot(simulateResiduals(m.Secchi.cc.cs))
plot_model(m.Secchi.cc.cs, type = "pred", terms = "Secchi[all]",title="",legend.title="",
 ci.style = "whisker",ci.lvl=0.95,pch=1) 
tab_model(m.Secchi.cc.cs) #1st degree polynomial is significant (p = 0.05)
 # try polymomial another way --> still worse than nb
m.Secchi.cc.poly <- glmer(cc ~ poly(Secchi,2,raw=TRUE) + (1|site),data=avg.decade.Secchi.df, 
 verbose=TRUE, family="poisson") # model residuals look best here, but shape of curve does not at all reflect data
plot(simulateResiduals(m.Secchi.cc.poly))
plot_model(m.Secchi.cc.poly, type = "pred", terms = "Secchi[all]",title="",legend.title="",
 ci.style = "whisker",ci.lvl=0.95,pch=1) 
tab_model(m.Secchi.cc.poly) # non-significant

 # the polynomial fits are being influenced by a single point in the mid-range of Secchi depths 
  # and have worse fits than than nb --> negative binomial is still the best fit



#................. CASE STUDIES ANALYSES ........................................ #

###################################################################################

# .... Case study location #1 - Discovery Bay, Jamaica ........ 

Jamaica <- subset(CaseData, (site %in% c("Discovery Bay")))
str(Jamaica)

# get yearly averages for water quality metrics and coral cover, averaged over all sites in DiscoBay
 # DIN
Jamaica.DIN <- data.frame(cbind(as.numeric(Jamaica$year),as.numeric(Jamaica$DIN),as.numeric(Jamaica$DIN.sd)))
#Jamaica.DIN <- Jamaica.DIN[complete.cases(Jamaica.DIN), ]
colnames(Jamaica.DIN) <- c("year","DIN","DIN.sd")
DIN.yr <- Jamaica.DIN
 # SRP
Jamaica.SRP <- data.frame(cbind(as.numeric(Jamaica$year),as.numeric(Jamaica$SRP),as.numeric(Jamaica$SRP.sd)))
#Jamaica.SRP <- Jamaica.SRP[complete.cases(Jamaica.SRP), ]
colnames(Jamaica.SRP) <- c("year","SRP","SRP.sd")
SRP.yr <- Jamaica.SRP
 # N.P
Jamaica.N.P <- data.frame(cbind(as.numeric(Jamaica$year),as.numeric(Jamaica$N.P),as.numeric(Jamaica$N.P.sd)))
#Jamaica.N.P <- Jamaica.N.P[complete.cases(Jamaica.N.P), ]
colnames(Jamaica.N.P) <- c("year","N.P","N.P.sd")
N.P.yr <- Jamaica.N.P
 # Secchi
Jamaica.Secchi <- data.frame(cbind(as.numeric(Jamaica$year),as.numeric(Jamaica$Secchi),as.numeric(Jamaica$Secchi.sd)))
Jamaica.Secchi <- Jamaica.Secchi[complete.cases(Jamaica.Secchi), ]
colnames(Jamaica.Secchi) <- c("year","Secchi","Secchi.sd")
#Secchi.yr <- ddply(Jamaica.Secchi, .(year), summarise,
#  Secchi.yr=mean(as.numeric(Secchi)))
Secchi.yr <- Jamaica.Secchi
 # coral.cover
Jamaica.cc <- data.frame(cbind(as.numeric(Jamaica$year),as.numeric(Jamaica$coral.cover),as.numeric(Jamaica$cc.sd)))
Jamaica.cc<- Jamaica.cc[complete.cases(Jamaica.cc), ]
colnames(Jamaica.cc) <- c("year","cc","cc.sd")
#cc.yr <- ddply(Jamaica.cc, .(year), summarise,
#  cc.yr=mean(as.numeric(cc)),cc.sd.yr=sd(as.numeric(cc)))
cc.yr <- Jamaica.cc

# Correlations between WQ and coral cover
 # SRP v cc
SRP.joint.df <- merge(SRP.yr,cc.yr, by="year")
cor.test(SRP.joint.df$SRP,SRP.joint.df$cc) # no correlation 
 # DIN v cc
DIN.joint.df <- merge(DIN.yr,cc.yr, by="year")
cor.test(DIN.joint.df$DIN,DIN.joint.df$cc) # no correlation 


# ..... Case study location #2 - Belize -> Carrie Bow Cay and Glovers Atoll ...................

#............. Carrie Bow Cay (CBC) ...........................

Belize <- subset(CaseData, (site %in% c("Carrie Bow Cay")))
str(Belize)

 # CBC Secchi and coral cover data -- plot lagoonal and offshore reef sites on same plot (different colors?) 
# Secchi
Belize.lagoon <- subset(Belize, (studyID %in% c(23)))
Belize.offshore <- subset(Belize, (studyID %in% c(30)))
 # lagoon (reef) site
Belize.Secchi.lagoon <- data.frame(cbind(as.numeric(Belize.lagoon$year),as.numeric(Belize.lagoon$Secchi),
 as.numeric(Belize.lagoon$Secchi.sd)))
Belize.Secchi.lagoon <- Belize.Secchi.lagoon[complete.cases(Belize.Secchi.lagoon), ]
colnames(Belize.Secchi.lagoon) <- c("year","Secchi","Secchi.sd")
Secchi.yr.lagoon <- Belize.Secchi.lagoon
 # offshore site (east of dropoff of barrier reef)
Belize.Secchi.offshore <- data.frame(cbind(as.numeric(Belize.offshore$year),as.numeric(Belize.offshore$Secchi),
 as.numeric(Belize.offshore$Secchi.sd)))
Belize.Secchi.offshore <- Belize.Secchi.offshore[complete.cases(Belize.Secchi.offshore), ]
colnames(Belize.Secchi.offshore) <- c("year","Secchi","Secchi.sd")
Secchi.yr.offshore <- Belize.Secchi.offshore

 # coral.cover (lagoon site only)
Belize.cc <- data.frame(cbind(as.numeric(Belize$year),as.numeric(Belize$coral.cover)))
Belize.cc <- Belize.cc[complete.cases(Belize.cc), ]
colnames(Belize.cc) <- c("year","cc")
cc.yr <- ddply(Belize.cc, .(year), summarise,
  cc.yr=mean(as.numeric(cc)),cc.sd.yr=sd(as.numeric(cc)))

 # Secchi v cc
require(dplyr)
joint.df <- full_join(Secchi.yr.lagoon,cc.yr, by="year") 
cor.test(joint.df$Secchi,joint.df$cc.yr) # no correlation --> Secchi data start after cc declined

 #   ...... Glovers Reef --> nutrients and cc ......
   #  --> not enough data points that line up in time to test for correlation bw WQ and cc 
Belize2 <- subset(CaseData, (site %in% c("Glovers Reef")))
str(Belize2) # this shows you the structure of the dataset
 # DIN
Belize2.DIN <- data.frame(cbind(Belize2$site,as.numeric(Belize2$year),as.numeric(Belize2$DIN),as.numeric(Belize2$DIN.sd)))
#Belize2.DIN <- Belize2.DIN[complete.cases(Belize2.DIN), ]
colnames(Belize2.DIN) <- c("site","year","DIN","DIN.sd")
 # SRP
Belize2.SRP <- data.frame(cbind(as.numeric(Belize2$year),as.numeric(Belize2$SRP),as.numeric(Belize2$SRP.sd)))
#Belize2.SRP <- Belize2.SRP[complete.cases(Belize2.SRP), ]
colnames(Belize2.SRP) <- c("year","SRP","SRP.sd")
 # N.P
Belize2.N.P <- data.frame(cbind(as.numeric(Belize2$year),as.numeric(Belize2$N.P),as.numeric(Belize2$N.P.sd)))
#Belize2.N.P <- Belize2.N.P[complete.cases(Belize2.N.P), ]
colnames(Belize2.N.P) <- c("year","N.P","N.P.sd")
 # Coral Cover
Belize2.cc <- data.frame(cbind(as.numeric(Belize2$year),as.numeric(Belize2$coral.cover),as.numeric(Belize2$cc.sd)))
colnames(Belize2.cc) <- c("year","coral.cover","cc.sd")


# ....... Case study location #3 - Quintana Roo, Mexico (6 sites) .........
Mexico <- subset(CaseData, (district.region %in% c("Quintana Roo")))
str(Mexico) 

# assign colors to sites
Mexico$color <- rep(0,nrow(Mexico))
Mexico$color <- ifelse(Mexico$site == "Akumal","yellow2","NA")
Mexico$color <- ifelse(Mexico$site == "Isla Mujeres","cyan",Mexico$color)
Mexico$color <- ifelse(Mexico$site == "Mahahual" ,"deeppink1",Mexico$color)
Mexico$color <- ifelse(Mexico$site == "Puerto Morelos","dodgerblue",Mexico$color)
Mexico$color <- ifelse(Mexico$site == "Punta Cancun","darkorange",Mexico$color)
Mexico$color <- ifelse(Mexico$site == "Punta Nizuc","palegreen2",Mexico$color)

# get yearly averages for water quality metrics and coral cover
# d15N
 #..Some studies have multiple replicates for a year (Rico thesis), some have already been averaged by year
 # Obtain yearly averages and sds for Rico thesis first
Rico <- subset(Mexico, (reference %in% c("Rico Thesis")))
Rico.d15N <- data.frame(cbind(Rico$site,as.numeric(Rico$year),as.numeric(Rico$d15N),Rico$color))
Rico.d15N <- Rico.d15N[complete.cases(Rico.d15N), ]
colnames(Rico.d15N) <- c("site","year","d15N","color")
Rico.d15N.yr <- ddply(Rico.d15N, .(site,year,color), summarise,
  d15N.yr=mean(as.numeric(as.character(d15N))),d15N.sd.yr=sd(as.numeric(as.character(d15N))))
Rico.d15N.yr$year <- as.numeric(as.character(Rico.d15N.yr$year))
 # Now do rest of studies
not.Rico <- subset(Mexico, (! reference %in% c("Rico Thesis")))
not.Rico.d15N <- data.frame(cbind(not.Rico$site,as.numeric(not.Rico$year),as.numeric(not.Rico$d15N),
 as.numeric(not.Rico$d15N.sd),not.Rico$color))
not.Rico.d15N <- not.Rico.d15N[complete.cases(not.Rico.d15N), ]
colnames(not.Rico.d15N) <- c("site","year","d15N.yr","d15N.sd.yr","color")
not.Rico.d15N$year <- as.numeric(as.character(not.Rico.d15N$year))
 # Merge the two dataframes
Mexico.d15N <- rbind(Rico.d15N.yr,not.Rico.d15N)
 # DIN
Mexico.DIN <- data.frame(cbind(Mexico$site,as.numeric(Mexico$year),as.numeric(Mexico$DIN),as.numeric(Mexico$DIN.sd),
 Mexico$color))
colnames(Mexico.DIN) <- c("site","year","DIN.yr","DIN.sd.yr","color")
Mexico.DIN2 <- subset(Mexico.DIN, !is.na(DIN.yr))
Mexico.DIN2 <- subset(Mexico.DIN2, site!="Punta Nizuc")
Mexico.DIN2$year <- as.numeric(as.character(Mexico.DIN2$year))
 # SRP
Mexico.SRP <- data.frame(cbind(Mexico$site,as.numeric(Mexico$year),as.numeric(Mexico$SRP),as.numeric(Mexico$SRP.sd),
 Mexico$color))
colnames(Mexico.SRP) <- c("site","year","SRP.yr","SRP.sd.yr","color")
Mexico.SRP2 <- subset(Mexico.SRP, !is.na(SRP.yr))
Mexico.SRP2 <- subset(Mexico.SRP2, site!="Punta Nizuc")
Mexico.SRP2$year <- as.numeric(as.character(Mexico.SRP2$year))
 # N.P
Mexico.N.P <- data.frame(cbind(Mexico$site,as.numeric(Mexico$year),as.numeric(Mexico$N.P),as.numeric(Mexico$N.P.sd),
 Mexico$color))
colnames(Mexico.N.P) <- c("site","year","N.P.yr","N.P.sd.yr","color")
Mexico.N.P2 <- subset(Mexico.N.P, !is.na(N.P.yr))
Mexico.N.P2 <- subset(Mexico.N.P2, site!="Punta Nizuc")
Mexico.N.P2$year <- as.numeric(as.character(Mexico.N.P2$year))
 # Secchi
Mexico.Secchi <- data.frame(cbind(Mexico$site,as.numeric(Mexico$year),as.numeric(Mexico$Secchi),as.numeric(Mexico$Secchi.sd),
 Mexico$color))
colnames(Mexico.Secchi) <- c("site","year","Secchi.yr","Secchi.sd.yr","color")
Mexico.Secchi2 <- subset(Mexico.Secchi, !is.na(Secchi.yr))
Mexico.Secchi2$year <- as.numeric(as.character(Mexico.Secchi2$year))
 # coral.cover
Mexico.coral.cover <- data.frame(cbind(Mexico$site,as.numeric(Mexico$year),as.numeric(Mexico$coral.cover),as.numeric(Mexico$cc.sd),
 Mexico$color))
colnames(Mexico.coral.cover) <- c("site","year","coral.cover.yr","cc.sd.yr","color")
Mexico.coral.cover2 <- subset(Mexico.coral.cover, !is.na(coral.cover.yr))
Mexico.coral.cover2$year <- as.numeric(as.character(Mexico.coral.cover2$year))
 # two values for 1978 at Puerto Morelos - get yearly average
Mexico.cc <- ddply(Mexico.coral.cover2, .(site,year,color), summarise,
  cc.yr=mean(as.numeric(as.character(coral.cover.yr))))

# test for correlation between d15N and cc at Puerto Morelos
PM.d15N <- subset(Mexico.d15N,(site %in% c("Puerto Morelos")))
joint.df <- full_join(PM.d15N ,Mexico.cc, by=c("year","site","color"))
cor.test(as.numeric(joint.df$d15N.yr),as.numeric(joint.df$cc.yr)) 
# no correlation --> Secchi data start after cc had already declined


# ....... Case study location #4 - Barbados (7 sites) ...........
Barbados <- subset(CaseData, (country %in% c("Barbados")))
str(Barbados) 

# assign colors to sites
Barbados$color <- rep(0,nrow(Barbados))
Barbados$color <- ifelse(Barbados$site == "Bellairs Research Institute","yellow2","NA")
Barbados$color <- ifelse(Barbados$site == "Brighton","cyan",Barbados$color)
Barbados$color <- ifelse(Barbados$site == "Spring Garden" ,"deeppink1",Barbados$color)
Barbados$color <- ifelse(Barbados$site == "Fitts Village","dodgerblue",Barbados$color)
Barbados$color <- ifelse(Barbados$site == "Sandy Lane","#F7B6D2FF",Barbados$color)
Barbados$color <- ifelse(Barbados$site == "Greensleeves","palegreen2",Barbados$color)
Barbados$color <- ifelse(Barbados$site == "Sandridge","#BCBD22FF",Barbados$color)

# get yearly averages for water quality metrics and coral cover
 # DIN
Barbados.DIN <- data.frame(cbind(Barbados$site,as.numeric(Barbados$year),as.numeric(Barbados$DIN),as.numeric(Barbados$DIN.sd),
 Barbados$color))
colnames(Barbados.DIN) <- c("site","year","DIN.yr","DIN.sd.yr","color")
Barbados.DIN <- subset(Barbados.DIN, !is.na(DIN.yr))
Barbados.DIN2 <- ddply(Barbados.DIN, .(site,year,color), summarise,
  DIN.yr2=mean(as.numeric(as.character(DIN.yr))),DIN.sd.yr2=sd(as.numeric(as.character(DIN.yr))))
# average DIN across all sites
Barbados.DIN.all <- ddply(Barbados.DIN, .(year), summarise,
  DIN.yr.all=mean(as.numeric(as.character(DIN.yr))),DIN.sd.yr.all=sd(as.numeric(as.character(DIN.yr))))
Barbados.DIN2$year <- as.numeric(as.character(Barbados.DIN2$year))
 # SRP
Barbados.SRP <- data.frame(cbind(Barbados$site,as.numeric(Barbados$year),as.numeric(Barbados$SRP),as.numeric(Barbados$SRP.sd),
 Barbados$color))
colnames(Barbados.SRP) <- c("site","year","SRP.yr","SRP.sd.yr","color")
Barbados.SRP <- subset(Barbados.SRP, !is.na(SRP.yr))
Barbados.SRP2 <- ddply(Barbados.SRP, .(site,year,color), summarise,
  SRP.yr2=mean(as.numeric(as.character(SRP.yr))),SRP.sd.yr2=sd(as.numeric(as.character(SRP.yr))))
# average SRP across all sites
Barbados.SRP.all <- ddply(Barbados.SRP, .(year), summarise,
  SRP.yr.all=mean(as.numeric(as.character(SRP.yr))),SRP.sd.yr.all=sd(as.numeric(as.character(SRP.yr))))
Barbados.SRP2$year <- as.numeric(as.character(Barbados.SRP2$year))
 # N.P
Barbados.N.P <- data.frame(cbind(Barbados$site,as.numeric(Barbados$year),as.numeric(Barbados$N.P),as.numeric(Barbados$N.P.sd),
 Barbados$color))
colnames(Barbados.N.P) <- c("site","year","N.P.yr","N.P.sd.yr","color")
Barbados.N.P <- subset(Barbados.N.P, !is.na(N.P.yr))
Barbados.N.P2 <- ddply(Barbados.N.P, .(site,year,color), summarise,
  N.P.yr2=mean(as.numeric(as.character(N.P.yr))),N.P.sd.yr2=sd(as.numeric(as.character(N.P.yr))))
# average N.P across all sites
Barbados.N.P.all <- ddply(Barbados.N.P, .(year), summarise,
  N.P.yr.all=mean(as.numeric(as.character(N.P.yr))),N.P.sd.yr.all=sd(as.numeric(as.character(N.P.yr))))
Barbados.N.P2$year <- as.numeric(as.character(Barbados.N.P2$year)) 
 # Secchi (NOT PLOTTED --> unexplained jump from 18m to 30m in a decade)
Barbados.Secchi <- data.frame(cbind(Barbados$site,as.numeric(Barbados$year),as.numeric(Barbados$Secchi),as.numeric(Barbados$Secchi.sd),
 Barbados$color))
colnames(Barbados.Secchi) <- c("site","year","Secchi.yr","Secchi.sd.yr","color")
Barbados.Secchi <- subset(Barbados.Secchi, !is.na(Secchi.yr))
Barbados.Secchi2 <- ddply(Barbados.Secchi, .(site,year,color), summarise,
  Secchi.yr2=mean(as.numeric(as.character(Secchi.yr))),Secchi.sd.yr2=sd(as.numeric(as.character(Secchi.yr))))
Barbados.Secchi2$year <- as.numeric(as.character(Barbados.Secchi2$year))
 # coral.cover
Barbados.coral.cover <- data.frame(cbind(Barbados$site,as.numeric(Barbados$year),as.numeric(Barbados$coral.cover),as.numeric(Barbados$cc.sd),
 Barbados$color))
colnames(Barbados.coral.cover) <- c("site","year","coral.cover.yr","cc.sd.yr","color")
Barbados.coral.cover <- subset(Barbados.coral.cover, !is.na(coral.cover.yr))
Barbados.coral.cover2 <- ddply(Barbados.coral.cover, .(site,year,color), summarise,
  coral.cover.yr2=mean(as.numeric(as.character(coral.cover.yr))),cc.sd.yr2=sd(as.numeric(as.character(coral.cover.yr))))
Barbados.coral.cover.all <- ddply(Barbados.coral.cover, .(year), summarise,
  coral.cover.yr.all=mean(as.numeric(as.character(coral.cover.yr))),coral.cover.sd.yr.all=sd(as.numeric(as.character(coral.cover.yr))))
Barbados.coral.cover2$year <- as.numeric(as.character(Barbados.coral.cover2$year))

 # correlation between coral cover and nutrients --> no significant corelations
Barbados.merged.NP <- merge(Barbados.N.P2, Barbados.coral.cover2, by = c("site","year"))
 cor.test(Barbados.merged.NP$N.P.yr2,Barbados.merged.NP$coral.cover.yr2)
Barbados.merged.SRP <- merge(Barbados.SRP2, Barbados.coral.cover2, by = c("site","year"))
 cor.test(Barbados.merged.SRP$SRP.yr2,Barbados.merged.SRP$coral.cover.yr2)
Barbados.merged.DIN <- merge(Barbados.DIN2, Barbados.coral.cover2, by = c("site","year"))
 cor.test(Barbados.merged.DIN$DIN.yr2,Barbados.merged.DIN$coral.cover.yr2)


# ..... Case study location #5 - Florida Keys (Looe Key, Carysfort, and Alligator Keys) ........ #

## SOME YEARS HAVE ONLY ONE SAMPLE AND A STANARD DEVIATION. OTHERS HAVE MULLTIPLE SAMPLES SO SD NEEDS TO BE COMPUTED VIA DDPLY 
 ## WAS TOO COMPLICATED TO MANIPULATE DATA IN R, SO CREATED PIVOT TABLE IN EXCEL WITH ANNUAL AVERAGES BY SITE --> READ THIS FILE
FLKeys <- read.csv("FLKeys.avg.csv",header=T,as.is=T)
str(FLKeys) 

# assign colors to sites
FLKeys$color <- rep(0,nrow(FLKeys))
FLKeys$color <- ifelse(FLKeys$site == "Alligator Reef","yellow2","NA")
FLKeys$color <- ifelse(FLKeys$site == "Carysfort Reef","cyan",FLKeys$color)
FLKeys$color <- ifelse(FLKeys$site == "Looe Key","dodgerblue",FLKeys$color)#F7B6D2FF

# get yearly averages for water quality metrics and coral cover 

FLKeys.DIN <- data.frame(cbind(FLKeys$site,as.numeric(FLKeys$year),as.numeric(FLKeys$DIN),as.numeric(FLKeys$DIN.sd),
 FLKeys$color))
colnames(FLKeys.DIN) <- c("site","year","DIN.yr","DIN.sd.yr","color")
FLKeys.DIN2 <- subset(FLKeys.DIN, !is.na(DIN.yr))
FLKeys.DIN2$year <- as.numeric(as.character(FLKeys.DIN2$year))
 # SRP
FLKeys.SRP <- data.frame(cbind(FLKeys$site,as.numeric(FLKeys$year),as.numeric(FLKeys$SRP),as.numeric(FLKeys$SRP.sd),
 FLKeys$color))
colnames(FLKeys.SRP) <- c("site","year","SRP.yr","SRP.sd.yr","color")
FLKeys.SRP2 <- subset(FLKeys.SRP, !is.na(SRP.yr))
FLKeys.SRP2$year <- as.numeric(as.character(FLKeys.SRP2$year))
 # N.P
FLKeys.N.P <- data.frame(cbind(FLKeys$site,as.numeric(FLKeys$year),as.numeric(FLKeys$N.P),as.numeric(FLKeys$N.P.sd),
 FLKeys$color))
colnames(FLKeys.N.P) <- c("site","year","N.P.yr","N.P.sd.yr","color")
FLKeys.N.P2 <- subset(FLKeys.N.P, !is.na(N.P.yr))
FLKeys.N.P2$year <- as.numeric(as.character(FLKeys.N.P2$year)) 
 # turbidity
FLKeys.turbidity <- data.frame(cbind(FLKeys$site,as.numeric(FLKeys$year),as.numeric(FLKeys$turbidity),as.numeric(FLKeys$turbidity.sd),
 FLKeys$color))
colnames(FLKeys.turbidity) <- c("site","year","turbidity.yr","turbidity.sd.yr","color")
FLKeys.turbidity2 <- subset(FLKeys.turbidity, !is.na(turbidity.yr))
FLKeys.turbidity2$year <- as.numeric(as.character(FLKeys.turbidity2$year))
 # coral.cover
FLKeys.coral.cover <- data.frame(cbind(FLKeys$site,as.numeric(FLKeys$year),as.numeric(FLKeys$coral.cover),as.numeric(FLKeys$cc.sd),
 FLKeys$color))
colnames(FLKeys.coral.cover) <- c("site","year","coral.cover.yr","cc.sd.yr","color")
FLKeys.coral.cover2 <- subset(FLKeys.coral.cover, !is.na(coral.cover.yr))
FLKeys.coral.cover2$year <- as.numeric(as.character(FLKeys.coral.cover2$year))

 # correlation between coral cover and nutrients --> none of these are significant

FLKeys.merged.NP <- merge(FLKeys.N.P2, FLKeys.coral.cover2, by = c("site","year"))
 cor.test(as.numeric(FLKeys.merged.NP$N.P.yr),as.numeric(FLKeys.merged.NP$coral.cover.yr))
FLKeys.merged.SRP <- merge(FLKeys.SRP2, FLKeys.coral.cover2, by = c("site","year"))
 cor.test(as.numeric(FLKeys.merged.DIN$DIN.yr),as.numeric(FLKeys.merged.DIN$coral.cover.yr))
FLKeys.merged.DIN <- merge(FLKeys.DIN2, FLKeys.coral.cover2, by = c("site","year"))
 cor.test(as.numeric(FLKeys.merged.DIN$DIN.yr),as.numeric(FLKeys.merged.DIN$coral.cover.yr))
FLKeys.merged.turbidity <- merge(FLKeys.turbidity2, FLKeys.coral.cover2, by = c("site","year"))
 cor.test(as.numeric(FLKeys.merged.turbidity$turbidity.yr),as.numeric(FLKeys.merged.turbidity$coral.cover.yr))
