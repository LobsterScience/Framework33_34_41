require(gstat)
require(purrr)
require(patchwork)
require(sdmTMB)
require(sdmTMBextra)
require(splines)
require(bio.lobster)
require(bio.utilities)
require(lubridate)
require(devtools)
require(dplyr)
require(ggplot2)
require(INLA)
options(stringAsFactors=F)
require(PBSmapping)
require(sf)
require(blockCV)
la()
fd=file.path(project.datadirectory('Framework_LFA33_34_41'),'outputs','SURVEYS')
setwd(fd)
crs_utm20 <- 32620
sf_use_s2(FALSE) #needed for cropping

a = readRDS('Survey_data_package.rds')
aT = a[[1]]
bB = a[[2]]
cC = a[[3]]
aT$LYEAR = aT$LYEAR+1 #to match syear
aT = subset(aT,SOURCE %ni% c('MNR' , 'Scallop Survey') & LYEAR>1998 & LYEAR<2026) 

sf_use_s2(FALSE) #needed for cropping
aT$X1000 <- st_coordinates(aT)[,1]
aT$Y1000 <- st_coordinates(aT)[,2]
aT <- st_crop( aT, xmin = 124, xmax = 665, ymin = 4540, ymax = 5094)

survey = as_tibble(subset(aT,z>3 & !is.na(Legal_wt) & z<500))
survey$of = log(as.numeric(survey$OFFSET))

spde <- make_mesh(survey, xy_cols = c("X1000", "Y1000"),
                  cutoff = 12)
#plot(spde)
#n vertices
spde$mesh$n

# Add on the barrier mesh component:
bspde <- add_barrier_mesh(
  spde, cC, range_fraction = .1,
  proj_scaling = 1, plot = F
)



survey$lz = log(survey$z)

path=file.path('Model_outputs/models_Nov26')
dir.create(path,recursive = T)
mod.label <- "m8"

m <- sdmTMB(
  data = survey,
  formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz)+s(DYEAR,bs='cc'), 
  offset = survey$of,
  mesh = bspde,
  spatial = "on",
  family =  tweedie(),
  time = "LYEAR",
  spatiotemporal = "ar1"
)
saveRDS(m,file=file.path(path,paste0('legallobster_1999on',mod.label,'.rds')))
mdg <- sdmTMB(
  data = survey,
  formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz)+s(DYEAR,bs='cc'), 
  offset = survey$of,
  mesh = bspde,
  spatial = "on",
  family =  delta_gamma(),
  time = "LYEAR",
  spatiotemporal = "ar1"
)

m = readRDS(file=file.path(path,paste0('legallobster_1999on',mod.label,'.rds')))

survey$resM <- residuals(mdg, type = "mle-mvn")

#residuals plots 
qq <- qqnorm(survey$resM, plot.it = FALSE)

q1 <- quantile(survey$resM, 0.25)
q3 <- quantile(survey$resM, 0.75)

z1 <- qnorm(0.25)
z3 <- qnorm(0.75)

slope <- (q3 - q1) / (z3 - z1)
intercept <- q1 - slope * z1

qq = ggplot(
  data.frame(
    theoretical = qq$x,
    sample = qq$y
  ),
  aes(theoretical, sample)
) +
  geom_point(size = 1) +
  geom_abline(
    intercept = intercept,
    slope = slope,
    colour = "red",
    linewidth = 1
  ) +
  theme_test(base_size =14)+
  labs(x='Theoretical Quantiles',y='Sample Quantiles')

resDis = ggplot(survey, aes(x = resM)) +
  geom_histogram(bins = 30,
                 colour = "black",
                 fill = "grey80") +
  theme_test(base_size = 14) +
  labs(
    x = "MLE-MVN residual",
    y = "Count"
  )

survey$fit <- fitted(m)

resfit = ggplot(survey, aes(fit, resM)) +
  geom_point(alpha = 0.3, size = 1) +
  geom_smooth(
    method = "loess",
    se = FALSE,
    colour = "red"
  ) +
  scale_x_log10() +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_test(base_size = 14) +
  labs(
    x = "Fitted values (log scale)",
    y = "MLE-MVN residuals"
  )


(qq | resDis) / resfit


p1 <- ggplot(survey, aes(LYEAR, resM)) +
  geom_point(alpha = 0.2) +
  geom_smooth(se = FALSE, colour = "red") +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_test(base_size = 14) +
  labs(x = "Year", y = "Residual")

p2 <- ggplot(survey, aes(Glor, resM)) +
  geom_point(alpha = 0.2) +
  geom_smooth(se = FALSE, colour = "red") +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_test(base_size = 14) +
  labs(x = "Temperature", y = "Residual")

p3 <- ggplot(survey, aes(z, resM)) +
  geom_point(alpha = 0.2) +
  geom_smooth(se = FALSE, colour = "red") +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_test(base_size = 14) +
  labs(x = "Depth", y = "Residual")

p4 <- ggplot(survey, aes(DYEAR, resM)) +
  geom_point(alpha = 0.2) +
  geom_smooth(se = FALSE, colour = "red") +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_test(base_size = 14) +
  labs(x = "Decimal year", y = "Residual")

(p1 | p2) / (p3 | p4)
#residual mean and Sd by fiited bin

brks <- quantile(survey$fit, probs = seq(0, 1, 0.05), na.rm = TRUE)

survey$bin <- cut(
  survey$fit,
  breaks = brks,
  include.lowest = TRUE
)



diag <- survey |>
  group_by(bin) |>
  summarise(
    mean_res = mean(resM),
    sd_res = sd(resM),
    n = n(),
    .groups = "drop"
  )

p5 <- ggplot(diag, aes(bin, mean_res, group = 1)) +
  geom_point(size = 2) +
  geom_line() +
  geom_hline(yintercept = 0, linetype = 2, colour = "red") +
  scale_y_continuous(limits = c(-.5,.5))+
  theme_test() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Mean residual", x = NULL)

p6 <- ggplot(diag, aes(bin, sd_res, group = 1)) +
  geom_point(size = 2) +
  geom_line() +
  geom_hline(yintercept = 1, linetype = 2, colour = "red") +
  scale_y_continuous(limits = c(.7,1.2))+
  theme_test() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Residual SD", x = "Fitted Value Breaks")

p5 / p6


#spatial 
spatialRes = ggplot(survey,
       aes(X1000, Y1000, colour = resM)) +
  geom_point() +
  scale_colour_gradient2(name='Residuals')+  theme_test_adam() 



obsvfit = ggplot(survey,
       aes(Legal_wt,fit)) +
  geom_point(alpha = 0.2) +
  geom_abline(intercept = 0, slope = 1, colour = "red")+
  theme_test(base_size = 14)+
  labs(x='Observed Values',y='Fitted Values')


vg <- variogram(
  resM ~ 1,
  locations = ~ X1000 + Y1000,
  data = survey
)

ggplot(vg, aes(dist, gamma)) +
  geom_point() +
  geom_line() +
  theme_test(base_size = 14) +
  scale_y_continuous(limits=c(0.85,1))+
  geom_hline(yintercept = 1,linetype='dashed')+
  labs(
    x = "Distance",
    y = "Semivariance"
  )

library(gstat)
library(dplyr)
library(purrr)
library(ggplot2)

vg <- split(survey, survey$YEAR) |>
  imap_dfr(~{
    
    v <- variogram(
      resM ~ 1,
      locations = ~ X1000 + Y1000,
      data = .x
    )
    
    v$YEAR <- .y
    v
  })

ggplot(vg, aes(dist, gamma)) +
  geom_point(size = 0.8) +
  geom_line() +
  geom_hline(yintercept = 1,
             linetype = 2,
             colour = "red") +
  facet_wrap(~YEAR) +
  theme_test(base_size = 12) +
  theme(
    strip.text = element_text(size = 5),
    strip.background = element_rect(fill = "grey90"),
    strip.switch.pad.grid = unit(0.05, "cm")
  )+
  labs(
    x = "Distance",
    y = "Semivariance"
  )

v = survey |>
  count(LYEAR)


ff = readRDS(file.path( project.datadirectory("bio.lobster"), "data","maps","bathy_LFAPolysSF.rds")) #~1km2
ff = subset(ff,z<max(survey$z) & z>5)



temp=readRDS(file.path(bio.lobster::project.datadirectory('bio.lobster.glorys'),"Glorys1994_2025wBiasCorrColumn_doy_oct19.rds"))
library(data.table)
setDT(temp)
if(SummerMonths){
  #temp -glory = est
#glory+est =temp
# July + August
out <- temp[DOY >= 182 & DOY <= 243,.(
              temp = mean(EST+GLORYS_TEMP, na.rm = TRUE),
              depth = first(depth)
              ),by = .(X, Y)]

out = as.data.frame(out)
names(out) = c('X1000','Y1000','Glor','z')

out = st_as_sf(out,coords=c('X1000','Y1000'),crs=32620)
#downscaling
library(gstat)

# ensure same CRS
ff <- st_transform(ff, st_crs(out))

# IDW interpolation of Glor onto ff locations
idw.pred <- gstat::idw(
  formula = Glor ~ 1,
  locations = out,
  newdata = ff,
  idp = 2
)

ff$Glor <- idw.pred$var1.pred

}

##if you need to define dyear
if(DYEAR){
  temp[, DATE := as.Date(DOY - 1,
                         origin = paste0(YR, "-01-01"))]
    temp[, sept1 := as.Date(
    ifelse(
      format(DATE, "%m-%d") >= "09-01",
      paste0(YR, "-09-01"),
      paste0(YR - 1, "-09-01")
    )
  )]
  temp[, DYEAR := as.numeric(DATE - sept1) / 365.25]
  temp[, DYEAR_BIN := round(DYEAR*10) / 10]
  temp[, LYEAR := ifelse(month(DATE) >= 9,
                         year(DATE),
                         year(DATE) - 1)]
  temp[, Glory := EST+GLORYS_TEMP]
  
  temp = as.data.frame(temp)
  temp = subset(temp, select=c(X,Y,DYEAR_BIN,Glory,depth))
  names(temp) = c('X1000','Y1000','DYEAR','Glor','z')
  
  out = st_as_sf(temp,coords=c('X1000','Y1000'),crs=32620)
  #downscaling
  library(gstat)
  
  # ensure same CRS
  ff <- ff |>
    tidyr::crossing(
      DYEAR = seq(0, 1, by = 0.1)
    )
  ff <- st_transform(st_as_sf(ff), st_crs(out))
  
  idw.pred <- list()
    d = sort(unique(ff$DYEAR))
    for(i in 1:length(d)){
      x = subset(out, floor(DYEAR*10) == floor(d[i]*10))
      y = subset(ff, floor(DYEAR*10) == floor(d[i]*10))
      y$Glor  = gstat::idw(    Glor ~ 1,    locations =x ,  newdata   = y,  idp = 2)$var1.pred
      idw.pred[[i]] = y
     }
  
  dw = bind_rows(idw.pred)
  }
saveRDS(dw,'downscaledDYEAR_glorys4preds.rds')
dw = readRDS('downscaledDYEAR_glorys4preds.rds')

ff = dw

ff <- ff |>
  tidyr::crossing(LYEAR = unique(survey$LYEAR)) |>
  st_as_sf()

sg = st_coordinates(ff)
ff$X1000 = sg[,1]
ff$Y1000 = sg[,2]
ff$SOURCE='ILTS'
f = as_tibble(ff)
f$lz = log(f$z)

#f34 = subset(f,LFA==34 &z>=5 & DYEAR %in% c(0,.2,.4,.6,.8,1))
f34 = subset(f,LFA==34 &z>=5 & DYEAR ==.8)
g34 = predict(m,newdata=f34,return_tmb_object = T,offset = rep(log(1e6),times=nrow(f34))) #bathy is ~1km2 grid, offset is in log m2
g34I = get_index(g34,bias_correct = F)


######trends by grid
g34no = predict(m,newdata=f34,return_tmb_object = F,offset = rep(log(1e6),times=nrow(f34))) #bathy is ~1km2 grid, offset is in log m2
g34no$pred = m$family$linkinv(g34no$est)
v = aggregate(pred~X1000+Y1000+LYEAR+LFA+V2,data=g34no,FUN=mean)
layerDir=file.path(project.datadirectory("bio.lobster"), "data","maps")
r<-readRDS(file.path( layerDir,"GridPolysSF.rds"))
gr = st_make_valid(st_as_sf(r))
gr = st_transform(gr,crs=32620)
st_geometry(gr) = st_geometry(gr)/1000
st_crs(gr) = 32620
vs = st_as_sf(v,coords=c('X1000','Y1000'),crs=32620)
vsg = st_join(vs,gr)
vsg$LFA = vsg$LFA.x
va = aggregate(pred~GRID_NO+LYEAR,data=vsg,FUN=sum)
vg = sort(as.numeric(unique(va$GRID_NO)))
ggplot(subset(va,GRID_NO %in% vg[1:8]) ,aes(LYEAR,pred))+geom_point()+facet_wrap(~GRID_NO)


gg = st_as_sf(readRDS(file.path(git.repo,'bio.lobster.data','mapping_data','GridGroupings_DepthPruned_37Split.rds')))
gg = subset(gg,LFA==34)
gg = st_transform(gg,crs=32620)
st_geometry(gg) = st_geometry(gg)/1000
st_crs(gg) = 32620
vs = st_as_sf(v,coords=c('X1000','Y1000'),crs=32620)
vsgg = st_join(vs,gg)
vsgg = subset(vsgg,!is.na(GridGroup))
vsgg$LFA = vsgg$LFA.x
va = aggregate(pred~GridGroup+LYEAR,data=vsgg,FUN=sum)
ggplot(subset(va) ,aes(LYEAR,pred/1000))+geom_point()+facet_wrap(~GridGroup)



##LYEAR to match with SYEAR from 
ggplot(subset(g34I),aes(x=LYEAR,y=est/1000,ymin=lwr/1000,ymax=upr/1000))+geom_point()+geom_line()+geom_ribbon(alpha=.25)+theme_test(base_size = 14)+labs(x='Year',y='Commercial Biomass (x000)')

v = lobster.db('seasonal.landings')
v=subset(v,select=c(SYEAR,LFA34))
v$SYEAR = as.numeric(substr(v$SYEAR,6,9))
gv = merge(g34I,v)

ggplot(subset(gv,SYEAR<2026),aes(x=SYEAR,y=LFA34/(est/1000),ymin=LFA34/(lwr/1000),ymax=LFA34/(upr/1000)))+geom_point()+geom_line()+geom_ribbon(alpha=.25)+theme_test(base_size = 14)+labs(x='Year',y='Relative Fishing Mortality')


cog34 = get_cog(g34,format = 'wide')
wcog34 <- cog34 |>
  pivot_wider(
    id_cols = c(YEAR, type),
    names_from = coord,
    values_from = c(est, lwr, upr, se),
    names_glue = "{coord}_{.value}"
  )
yrs = sort(unique(cog34$LYEAR))
lab_yrs <- yrs[
  ((yrs - min(yrs)) %% 5 == 0) |
    yrs == max(yrs)
]
require(ggrepel)
labs <- subset(cog34, LYEAR %in% lab_yrs)
ggplot(cog34, aes(est_x, est_y)) +
  geom_path() +
  geom_point() +
  geom_text_repel(
    data = labs,
    aes(label = LYEAR)
  )+
  labs(x='Longitude',y = 'Latitude')+
  theme_test()




ind34g502 = get_index(g34,bias_correct = F)

a = lm(est_y~est_x,data=cog34)

b = lm(Y~X,data=coy)


 ggplot(subset(ind34g501),aes(x=LYEAR,y=est,ymin=lwr,ymax=upr))+geom_point()+geom_line()+geom_ribbon(alpha=.25)+theme_test(base_size = 14)+labs(x='Year',y='Commercial Abundance (x000) ')

f41 = subset(f,LFA==41 & z>=5)
g41 = predict(m,newdata=f41,return_tmb_object = T,offset = rep(log(1e6),times=nrow(f41)))
ind41 = get_index_split(m,newdata=f41,offset = rep(log(1e6),times=nrow(f41)),bias_correct = T,nsplit =5)
ggplot(subset(ind41g5),aes(x=LYEAR,y=est/1000,ymin=lwr/1000,ymax=upr/1000))+geom_point()+geom_line()+geom_ribbon(alpha=.25)+theme_test(base_size = 14)+labs(x='Year',y='Commercial Abundance (x000)')

###everywhere
fall = subset(f,z>=5 & DYEAR == .8)
g = predict(m,newdata=fall,return_tmb_object = T,offset = rep(log(1e6),times=nrow(fall)))
h = g$data
h$pred = m$family$linkinv(h$est)
gsf = st_as_sf(h)


sf_use_s2(FALSE) #needed for cropping

ns_coast =readRDS(file.path( project.datadirectory("bio.lobster"), "data","maps","CoastSF.rds"))
st_crs(ns_coast) <- 4326 # 'WGS84'; necessary on some installs
ns_coast <- suppressWarnings(suppressMessages(
  st_crop(ns_coast,
          c(xmin = -68, ymin = 41, xmax = -64, ymax = 47.5))))

ns_coast = st_transform(ns_coast,32620) 
st_geometry(ns_coast) <- st_geometry(ns_coast)/1000
st_crs(ns_coast) <- 32620



rL = readRDS(file.path( project.datadirectory("bio.lobster"), "data","maps","LFAPolysSF.rds"))
rL = rL[rL$LFA %in% c(34),]
st_crs(rL) <- 4326
crs_utm20 <- 32620
#rL = rL[-which(!(st_is_valid(rL))),]
rL <- suppressWarnings(suppressMessages(
  st_crop(rL,
          c(xmin = -67.5, ymin = 42, xmax = -62.1, ymax = 46))))
rL <- st_transform(rL, crs_utm20)
st_geometry(rL) <- st_geometry(rL)/1000
st_crs(rL) <- 32620


gsfr = subset(gsf,LFA %in% c(34))

#mm = c(0.,max(quantile(gsfr$pred,.999)))
#gsfr$CommB = ifelse(gsfr$pred>mm[2],mm[2],gsfr$pred)
gsfr$CommN = gsfr$pred
gb = ggplot(subset(gsfr, LYEAR %in% c(2010:2016))) +
  geom_sf(aes(fill=CommN,color=CommN),size=2.1) + 
  scale_fill_viridis_c(trans='log') +
  scale_color_viridis_c(trans='log') +
  facet_wrap(~LYEAR) +
  geom_sf(data=ns_coast,fill='black')+
  geom_sf(data=rL,colour='black',fill=NA)+
  
  theme_test_adam()+
  coord_sf(xlim = c(st_bbox(ns_coast)$xmin,st_bbox(gsfr)$xmax),
           ylim = c(st_bbox(gsfr)$ymin,st_bbox(gsfr)$ymax),
           expand = FALSE)


j1 = gb + transition_time(as.integer(year))+labs(title="Year: {frame_time}")
animate(j1,duration=25,height=7,width=7,units="in",res=250)
anim_save(filename = 'ModelM7anim.gif')


