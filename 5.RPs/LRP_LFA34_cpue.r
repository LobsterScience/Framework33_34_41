### reference points and relative fishing mortality from final model


library(splines)
library(MASS) ##for glm.nb function

#remotes::install_github("TobieSurette/gulf.spatial", dependencies = TRUE)

library(sdmTMB)
library(sdmTMBextra)

##these are used to make the mesh
library(dplyr)
library(ggplot2)
require(sdmTMB)
require(bio.lobster)
require(bio.utilities)
require(lubridate)
require(devtools)
require(dplyr)
require(ggplot2)
options(stringAsFactors=F)
require(sf)
la()
crs_utm20 <- 32620

figpath = 'C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/Documents/Figures/SurveyIndices/CommercialB'
b = read.csv(file.path(figpath,'LFA34CommercialBiomassIndex.csv'))

b$year = b$LYEAR
ggplot(subset(b),aes(year,est/1000,ymin=lwr/1000,ymax=upr/1000))+geom_point()+geom_ribbon(alpha=.25)+geom_path()+
    theme_test(base_size = 14)+labs(x='Year',y='Commercial Biomass')


mx <- b %>%
  summarise(mean_top3 = mean(sort(est, decreasing = TRUE)[1:3]))

BMSYLRP = mx*.4/1000
LRPEIV = 74.8
LRPEIVBuff = 96.5

###total landings and landings by vessel


com=read.csv(file.path(project.datadirectory('Framework_LFA33_34_41'),'LFA34MultipleModelsCPUE.csv'))
g = subset(com,model=='biased_corrected')
g$year = g$SYEAR
gl = lobster.db('seasonal.landings')
gl$year= as.numeric(substring(gl$SYEAR,6,9))
gl = subset(gl,select=c(year,LFA34))

gg = merge(gl,g)
maxl =max(gg$LFA34)
maxv = max(gg$mean)
ggplot(subset(gg), aes(x = year)) +
  geom_bar(aes(y =LFA34), stat = "identity", width = 0.75,alpha=.25) +
  geom_point(data = subset(gg), aes(y = mean * (maxl /maxv)),size=3)+
  geom_line(data = subset(gg), aes(y = mean * (maxl /maxv)),linewidth=1.1) +
  labs(x = "Season Year", y = "Landings (t)") +
  scale_y_continuous(
    limits = c(0, 30000),
    expand = c(0, 0),
    sec.axis = sec_axis(~ . * (maxv / maxl), name = "Mean CPUE")) + 
  scale_x_continuous(breaks = seq(1990, 2023, by = 5), expand = c(0.01, 0)) + 
  guides(fill = "none", color = "none") 




g5 = merge(gg,b,by='year')
g5$est1000 = g5$est/1000
with(g5,plot(est1000,mean))



########################################################################
#########################MLE#############################################

#                 #reduces parameter correlatoin somewhat
                  
                  
                  ## Create centred predictor
                  g5$invX  <- 1 / g5$est1000
                  g5$invXc <- g5$invX - mean(g5$invX, na.rm = TRUE)
                  
                  ## Fit centred model
                  a2 <- glm(
                    mean ~ invXc,
                    data   = g5,
                    family = gaussian(link = "inverse")
                  )
                  
                  ## Check coefficient correlation
                  cov2cor(vcov(a2))
                  
                  ## Generate likelihood surface
                  logLik_prof <- function(beta0, beta1, X, Y) {
                    eta <- beta0 + beta1 * X
                    if (any(eta <= 0)) return(NA)
                    mu <- 1 / eta
                    rss <- sum((Y - mu)^2)
                    n   <- length(Y)
                    sigma2_hat <- rss / n
                     -n/2 * (log(2 * pi * sigma2_hat) + 1)
                    }
                  
                  ## Grid around centred-model estimates
                  b0 <- coef(a2)[1]
                  b1 <- coef(a2)[2]
                  
                  beta0_seq <- seq(b0 - .2, b0 + .4, length.out = 300)
                  beta1_seq <- seq(b1 - 2500, b1 + 3500, length.out = 600)
                  
                  likelihood_matrix <- outer(beta0_seq,beta1_seq,
                  Vectorize(function(B0, B1)  logLik_prof(beta0 = B0,beta1 = B1,X = g5$invXc,Y = g5$mean)))
                  
                  likelihood_df <- expand.grid(Beta0 = beta0_seq, Beta1 = beta1_seq)
                  likelihood_df$LogLik <- as.vector(likelihood_matrix)
                  
                  ## Relative log-likelihood
                  maxll <- max(likelihood_df$LogLik, na.rm = TRUE)
                  likelihood_df$DeltaLL <- likelihood_df$LogLik - maxll
                  
                  ## 95% likelihood-ratio contour
                  crit95 <- -0.5 * qchisq(0.95, df = 2)
                  
                  ## Asymptotic confidence ellipse
                  library(car)
                  
                  el <- ellipse(
                    center = coef(a2),
                    shape  = vcov(a2),
                    radius = sqrt(qchisq(0.95, 2))
                  )
                  
                  el <- as.data.frame(el)
                  names(el) <- c("Beta0", "Beta1")
                  
                  ## Plot
                  library(ggplot2)
                  
                  ggplot(likelihood_df,aes(Beta0, Beta1, z = DeltaLL)) +
                    geom_contour_filled(breaks=seq(-10,0,by=.5)) +
                    geom_contour(colour = "white", linewidth = 0.3) +
                    geom_contour(
                      breaks = crit95,
                      colour = "red",
                      linewidth = 1.2
                    ) +
                    geom_path(
                      data = el,
                      aes(Beta0, Beta1),
                      colour = "black",
                      linewidth = 1.2,
                      inherit.aes = FALSE
                    ) +
                    geom_point(
                      aes(
                        x = coef(a2)[1],
                        y = coef(a2)[2]
                      ),
                      size = 3
                    ) +
                    labs(
                      x = expression(beta[0]),
                      y = expression(beta[1]),
                      fill = expression(Delta * log(L))
                    ) +
                    theme_bw()        
                  
              
                  
                  #####joint precision matrix
                      
                  newdat <- data.frame(
                    est1000 = seq(min(g5$est1000),
                                  max(g5$est1000),
                                  length.out = 10000)
                  )
                  
                  xbar <- mean(1/g5$est1000)
                  b0 <- coef(a2)[1]
                  b1 <- coef(a2)[2]
                  mL = mean(g$mean[which(g$year <1996)],na.rm=T)
                  LRP <- 1 / (xbar + (1/mL - b0)/b1)
                  
                  
                  invG <- function(x, b0, b1, xbar){
                    1 / (b0 + b1 * (1/x - xbar))
                  }
                  library(MASS)
                  
                  beta_hat <- coef(a2)
                  vcov_matrix <- vcov(a2)
                  
                  n_samples <- 1000
                  
                  samples <- mvrnorm(
                    n = n_samples,
                    mu = beta_hat,
                    Sigma = vcov_matrix
                  )
                  
                  ests <- seq(35,150,by=.1)
                  
                  LRP_jp <- numeric(n_samples)
                  
                  for(i in 1:n_samples){
                    
                    y <- invG(
                      x = ests,
                      b0 = samples[i,1],
                      b1 = samples[i,2],
                      xbar = xbar
                    )
                    
                    LRP_jp[i] <- ests[which.min(abs(y - mL))]
                  }
                  LRP_jp <- 1 /
                    (xbar +
                       (1/mL - samples[,1]) /
                       samples[,2])
                  
                  ggplot(
                    data.frame(LRP = LRP_jp),
                    aes(LRP)
                  ) +
                    geom_histogram(bins = 30) +
                    geom_vline(
                      xintercept = LRP,
                      colour = "red",
                      linewidth = 1.2
                    ) +
                    labs(
                      x = "LRP",
                      y = "Frequency"
                    )
###########################################################
########### bayesian to explore the errors in variables
require(brms)
options(brms.backend = "cmdstanr")
g5$sE = g5$est1000
g5$invE  <- 1/g5$sE
g5$invEc <- g5$invE - mean(g5$invE)

model <- brm(
  mean ~ invEc,
  data = g5,
  family = gaussian(link = "inverse"),
  prior = c(
    set_prior("normal(0, 1)", class = "Intercept"),
    set_prior("normal(0, 50)", class = "b")
  ),
  chains = 4,
  iter = 4000,
  cores = 4
)

# prediction grid on original x-scale
nd <- data.frame(
  est1000 = seq(min(g5$est1000),
                max(g5$est1000),
                length.out = 500)
)

# recreate transformed covariates
nd$invE  <- 1 / nd$est1000
nd$invEc <- nd$invE - mean(g5$invE)

# posterior expected values
ep <- posterior_epred(model, newdata = nd)

# summarize posterior distribution
nd$fit <- apply(ep, 2, mean)
nd$lwr <- apply(ep, 2, quantile, probs = 0.025)
nd$upr <- apply(ep, 2, quantile, probs = 0.975)

ggplot() +
  geom_ribbon(data = nd,
              aes(x = est1000,
                  ymin = lwr,
                  ymax = upr),
              fill = "grey70",
              alpha = 0.5) +
  geom_line(data = nd,
            aes(x = est1000,
                y = fit),
            linewidth = 1.2,
            colour = "blue") +
  geom_point(data = g5,
             aes(x = est1000,
                 y = mean),
             size = 2) +
  theme_bw() +
  labs(x = "est1000",
       y = "CPUE")



###dist of params
ggplot(as.data.frame(model),aes(b_Intercept,b_invEc))+
  geom_hex(bins = 70) +
  scale_fill_continuous(type = "viridis") +
  scale_x_continuous(limits=c(0.03,.08))
theme_bw()
mod = as.data.frame(model)



xs = data.frame(invEc=seq(0.0001,max(g5$invEc),length.out=20))
xp = as.data.frame(model)

qua = quantile(xp$b_Intercept,c(0.025,0.975))
  qub = quantile(xp$b_invEc,c(0.025,0.975))
xp = subset(xp,b_Intercept>=qua[1] & b_Intercept<=qua[2] & b_invEc>=qub[1] & b_invEc<=qub[2])

jnk = list()
for(i in 1:nrow(xp)){
  xs$Pred = 1/(xp[i,'b_Intercept']+xp[i,'b_invEc']*xs$invEc)
  xs$i = i
  jnk[[i]] = xs
}
kk = bind_rows(jnk)
bk = aggregate(Pred~invEc,data=kk, FUN=function(x) quantile(x,c( 0.025,0.975)))

###LRP from base model
ests = seq(1,2000,by=.1)
invE = 1/ests
mInv = mean(invE)
#distribution of LRP  

LRP <- 1/(((1/mL) - xp$b_Intercept)/ xp$b_invEc+mInv)



ggplot(g5, aes(est1000, MEAN_T)) + geom_point(size=2)+geom_errorbar(data=g5, aes(est1000, ymin=lCI,ymax=uCI),linetype='dotted')+geom_errorbarh(data=g5, aes(xmin= lwr/1000,xmax=upr/1000),linetype='dotted')+theme_test()+
geom_line(data=kk,aes(x=sE,y=Pred,group=i),colour='blue',alpha=.01) +labs(x='Survey Commercial Biomass',y='Mean Landings per Vessel')+theme_test(base_size = 14)


######errors in variables
i=0
gsa <- function(row) {
    mm = findMoments(as.numeric(row['lwr'])/1000,as.numeric(row['upr'])/1000,dist='lnorm')
    rlnorm(1, mean = mm$xbar, sd = sqrt(mm$sig2))
}

junk2 = junk=list()
iter=20
targets = c(5,6,7,8,9,10,10.25)
for(i in 1:iter){
  g5a = g5
  g5a$sE <- apply(g5, 1, gsa)
  g5a$invX = 1 / g5a$sE
  muInvE = mean(g5a$invX)
  g5a$invEc = g5a$invX - muInvE
  um = update(model, newdata=g5a)
  xp = as_draws_df(um)

  res = list()
  for(j in 1:length(targets)){
    ytar = targets[j]
    tmp = with(xp,1/(((1/ytar - b_Intercept)/b_invEc)+muInvE))
    res[[j]] = data.frame(iter=i,target=ytar,sE = tmp)
  }
  junk2[[i]] = bind_rows(res)
  junk[[i]]  = as.data.frame(um)
}

dd = bind_rows(junk)
  ggplot(dd,aes(b_Intercept,b_invEc))+
  geom_hex(bins = 70) +
  scale_fill_continuous(type = "viridis") +
  scale_x_continuous(limits=c(0.03,.07))+
  scale_y_continuous(limits=c(-30,200))+
theme_test(base_size=14)+ labs(x='Intercept',y='Slope')

df = bind_rows(junk2)
  aggregate(sE~target,data=df,FUN=summary)



nd <- data.frame(
  est1000 = seq(min(g5$est1000),
                max(g5$est1000),
                length.out = 500)
)

# recreate transformed covariates
nd$invE  <- 1 / nd$est1000
nd$invEc <- nd$invE - mean(g5$invE)

# posterior expected values
ep <- posterior_epred(model, newdata = nd)

# summarize posterior distribution
nd$fit <- apply(ep, 2, mean)
nd$lwr <- apply(ep, 2, quantile, probs = 0.025)
nd$upr <- apply(ep, 2, quantile, probs = 0.975)

ggplot() +
  geom_ribbon(data = nd,
              aes(x = est1000,
                  ymin = lwr,
                  ymax = upr),
              fill = "grey70",
              alpha = 0.5) +
  geom_line(data = nd,
            aes(x = est1000,
                y = fit),
            linewidth = 1.2,
            colour = "blue") +
  geom_point(data = g5,
             aes(x = est1000,
                 y = MEAN_T),
             size = 2) +
  theme_bw() +
  labs(x = "est1000",
       y = "Predicted MEAN_T")



ggplot(g5, aes(est1000, MEAN_T)) + geom_point(size=2)+geom_errorbar(data=g5, aes(est1000, ymin=lCI,ymax=uCI),linetype='dotted')+geom_errorbarh(data=g5, aes(xmin= lwr/1000,xmax=upr/1000),linetype='dotted')+theme_test()+
geom_line(data=tos,aes(x=sE,y=Pred,group=i),colour='blue',alpha=.005) +labs(x='Survey Commercial Biomass',y='Landings per Vessel')+theme_test(base_size = 14)


####lrp
LRP

ggplot(as.data.frame(LRP_jp),aes(LRP_jp))+geom_density()+geom_density(data=data.frame(LRP_buff),aes(LRP_buff),colour='red')+
  geom_density(data=data.frame(LRP),aes(LRP),colour='blue')+geom_vline(xintercept = c(mean(LRP_jp),mean(LRP_buff),mean(LRP)),colour=c('black','red','blue'),linewidth=1, linetype='dotted')+
  labs(x='LRP',y='Frequency') +theme_test(base_size = 14)
mean(LRP); quantile(LRP, c(0.025,0.975))      
mean(LRP_jp); quantile(LRP_jp, c(0.025,0.975))     
mean(LRP_buff); quantile(LRP_buff, c(0.025,0.975))  


b = aggregate(Pred~sE,data=tos, FUN=function(x) quantile(x,c( 0.025,0.975)))


#EIV
ggplot() + geom_point(data=g5, aes(x=est1000,y= MEAN_T),size=2)+geom_errorbar(data=g5, aes(est1000,y=MEAN_T, ymin=lCI,ymax=uCI),linetype='dotted')+geom_errorbarh(data=g5, aes(y=MEAN_T,xmin= lwrB/1000,xmax=uprB/1000),linetype='dotted')+theme_test()+
  geom_ribbon(data=b, aes(x=sE, ymin=Pred[,1],ymax=Pred[,2]),fill='blue', colour='blue', alpha=0.2) +
 labs(x='Survey Commercial Biomass',y='Mean Landings per Vessel')+theme_test(base_size = 14)+
  geom_vline(xintercept=LRP_jp,colour='grey',alpha=.01)+geom_hline(yintercept=mL,colour='black',linetype='dashed')+geom_vline(xintercept=mean(LRP_jp),colour='black')

#Buff
ggplot() + geom_point(data=g5, aes(x=est1000,y= MEAN_T),size=2)+geom_errorbar(data=g5, aes(est1000,y=MEAN_T, ymin=lCI,ymax=uCI),linetype='dotted')+geom_errorbarh(data=g5, aes(y=MEAN_T,xmin= lwrB/1000,xmax=uprB/1000),linetype='dotted')+theme_test()+
  geom_ribbon(data=b, aes(x=sE, ymin=Pred[,1],ymax=Pred[,2]),fill='blue', colour='blue', alpha=0.2) +
  labs(x='Survey Commercial Biomass',y='Mean Landings per Vessel')+theme_test(base_size = 14)+
  geom_vline(xintercept=LRP_buff,colour='red',alpha=.005)+geom_hline(yintercept=mL*1.25,colour='black',linetype='dashed')+geom_vline(xintercept=mean(LRP_buff),colour='black')

#Buff
ggplot() + geom_point(data=g5, aes(x=est1000,y= MEAN_T),size=2)+geom_errorbar(data=g5, aes(est1000,y=MEAN_T, ymin=lCI,ymax=uCI),linetype='dotted')+geom_errorbarh(data=g5, aes(y=MEAN_T,xmin= lwrB/1000,xmax=uprB/1000),linetype='dotted')+theme_test()+
  geom_ribbon(data=bk, aes(x=sE, ymin=Pred[,1],ymax=Pred[,2]),fill='blue', colour='blue', alpha=0.2) +
  labs(x='Survey Commercial Biomass',y='Mean Landings per Vessel')+theme_test(base_size = 14)+
  geom_vline(xintercept=LRP,colour='blue',alpha=.005)+geom_hline(yintercept=mL,colour='black',linetype='dashed')+geom_vline(xintercept=mean(LRP),colour='black')


mean(LRP)


