#vessel and fishing characteristics

require(bio.lobster)
require(ggplot2)
require(bio.utilities)
require(devtools)
require(ggpubr)
load_all('~/git/bio.utilities')
la()
theme_set(theme_test(base_size = 14))
fig_dir = file.path('C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/Documents/Figures/FiguresFishingCharact')
#cpue index
co = readRDS(file.path(project.datadirectory('Framework_LFA33_34_41'),'CPUE','unBIASED_CPUE.rds'))
cpu = co[[1]]

d = lobster.db('vessels.by.port')
#d = subset(d,LFA %in% 33:34 & YR_FISHED>2004 & YR_FISHED<2025)
d = subset(d, YR_FISHED>2004 & YR_FISHED<2026 & LFA %in% 33:34 )
d = na.zero(d)
d1 = aggregate(cbind(GROSS_TONNAGE, BHP, LOA, BREADTH, DEPTH,YEAR_BUILT)~VR_NUMBER+LFA+YR_FISHED,data=d,FUN=min)
d = na.zero(d1,rev=T)
d$YR_FISHED = as.numeric(d$YR_FISHED)
d = subset(d,YEAR_BUILT>1900)
d$Age_of_Vessel = as.numeric(d$YR_FISHED)-d$YEAR_BUILT
d$YR_FISHED = as.character(d$YR_FISHED)
l = aggregate(Age_of_Vessel~LFA,data=d,FUN=median)
oo = aggregate(Age_of_Vessel~YR_FISHED+LFA,data=d,FUN=function(x) quantile(x,probs=c(0.25,.5,.75)))
ocp = merge(oo,cpu,by.x=c('LFA','YR_FISHED'),by.y=c('LFA','SYEAR'))

ggplot(oo,aes(x=as.numeric(YR_FISHED),y=Age_of_Vessel[,2],ymin=Age_of_Vessel[,1],ymax=Age_of_Vessel[,3]))+
  geom_point()+geom_errorbar(width=0)+
    facet_wrap(~LFA)+
  xlab('Fishing Season')+
  ylab('Age of Vessel')+
  geom_hline(data=l,aes(yintercept=Age_of_Vessel),color='red')
ggsave(file.path(fig_dir,'33_34_ageof_vessel.png'))

ggplot(ocp,aes(x=unBCPUE,y=Age_of_Vessel[,2],label=YR_FISHED))+geom_point()+geom_path()+facet_wrap(~LFA)+
  xlab('CPUE')+ylab('Age of Vessel')+geom_text(data=subset(ocp,YR_FISHED %in% c(2006,2025)),aes(label=YR_FISHED,x=unBCPUE,y=Age_of_Vessel[,2]))


w=ggplot(d,aes(YEAR_BUILT,GROSS_TONNAGE))+geom_point()+theme_test()+facet_wrap(~LFA)+ xlab('Year Vessel Manufactured')+ylab('Gross Tonnage')
x=ggplot(d,aes(YEAR_BUILT,BHP))+geom_point()+theme_test()+facet_wrap(~LFA)+ xlab('Year Vessel Manufactured')+ylab('Brake Horse Power')
y=ggplot(d,aes(YEAR_BUILT,LOA))+geom_point()+theme_test()+facet_wrap(~LFA)+ xlab('Year Vessel Manufactured')+ylab('Length Overall')+geom_hline(yintercept=50,colour='red')
z=ggplot(subset(d,BREADTH>10 & BREADTH<35),aes(YEAR_BUILT,BREADTH))+geom_point()+theme_test()+facet_wrap(~LFA)+ xlab('Year Vessel Manufactured')+ylab('Vessel Breadth')

ggpubr::ggarrange(w+rremove("xlab"),x,ncol=1)
ggsave(file.path(fig_dir,'33_34_vessel_characteristics_a.png'))
ggpubr::ggarrange(y+rremove("xlab"),z,ncol = 1)
ggsave(file.path(fig_dir,'33_34_vessel_characteristics_b.png'))
#Demographics on Lic

o = lobster.db('licence_ages')
o = subset(o, LFA %in% 33:34)
o$id = paste(o$LICENCE_ID,o$FIN,o$LFA)
ui = unique(o$id)

ou = list()
m=0
for(i in 1:length(ui)){
      ju = subset(o,id==ui[i])
      nr = nrow(ju)
      for(j in 1:nr){
        m=m+1
      bd = lubridate::year(ju$BIRTHDATE[j])
      sd = lubridate::year(ju$START_DATE[j])
      ed = lubridate::year(ju$END_DATE[j])
      if(ed==4444) ed=2024
      ou[[m]] = data.frame(fishingyrs=sd:ed,birthyear=bd,lfa=ju$LFA[j],lic=ju$LICENCE_ID[j])
      }
}

o = do.call(rbind,ou)
o$Age = o$fishingyrs-o$birthyear
o = subset(o,fishingyrs>1994 &fishingyrs<2025) #missing info prior to 1995
oo = aggregate(Age~lfa+fishingyrs,data=o,FUN=function(x) quantile(x,probs=c(0.25,.5,.75)))

o$ageflag = ifelse(is.na(o$Age),0,1)
ol = aggregate(ageflag~lfa+fishingyrs,data=o,FUN=sum)
ol1 = aggregate(ageflag~lfa+fishingyrs,data=o,FUN=length)

ggplot(oo,aes(x=fishingyrs,y=Age[,2],ymin=Age[,1],ymax=Age[,3]))+geom_point()+geom_errorbar(width=0)+facet_wrap(~lfa)+xlab('Fishing Season')+ylab('Age')
ggsave(file.path(fig_dir,'33_34_age_of_harvesters.png'))


####stacking partnerships
o = lobster.db('licence_ages')
o = subset(o, LFA %in% 33:34)
o$id = paste(o$LICENCE_ID,o$FIN,o$LFA)
ui = unique(o$id)

ou = list()
m=0
for(i in 1:length(ui)){
  ju = subset(o,id==ui[i])
  nr = nrow(ju)
  for(j in 1:nr){
    m=m+1
    sd = lubridate::year(ju$START_DATE[j])
    ed = lubridate::year(ju$END_DATE[j])
    if(ed==4444 | ed>2024) ed=2024
    ou[[m]] = data.frame(fishingyrs=sd:ed,lfa=ju$LFA[j],lic=ju$LICENCE_ID[j],type=ju$LIC_SUBTYPE[j])
  }
}

o = do.call(rbind,ou)
o = subset(o,fishingyrs>1998 &fishingyrs<2025) #missing info prior to 1995
o$type = ifelse(o$type %in% c('STACKED','PARTNERSHIP A'),'Stacked-Partnership',o$type)
o=subset(o,type %ni% c('EDUCATIONAL','TEMPORARY'))
z = aggregate(lic~fishingyrs+lfa+type,data=o,FUN=function(x) length(unique(x)))
zp = aggregate(lic~fishingyrs+lfa,data=o,FUN=function(x) length(unique(x)))
names(zp)[3]='tot'
z = merge(z,zp)
z$Licence_Type=z$lic/z$tot
ggplot(z,aes(fill=type,y=lic,x=fishingyrs))+geom_bar(position = 'stack',stat='identity')+facet_wrap(~lfa)+xlab('Fishing Season')+ylab('Proportion of Licence Category')
ggsave(file.path(fig_dir,'33_34_licence_type.png'))

#Logbook Processing

a = lobster.db('process.logs.unfiltered')
a = subset(a, LFA %in% c( 33,34) & SYEAR <2026 & SYEAR>2005)


f = lobster.db('season.dates')
b = lobster.db('community_code')
f$days = f$END_DATE-f$START_DATE

sd = aggregate(days~LFA+SYEAR,data=subset(f,LFA %in% 33:34),FUN=sum)
md = aggregate(days~LFA,data=subset(sd,SYEAR>2004),FUN=median)
names(md)[2]='medP'

z=ggplot(subset(sd,SYEAR>2004),aes(SYEAR,days))+geom_point()+facet_wrap(~LFA)+xlab('Fishing Season')+ylab('Length of Season (days)')+geom_hline(data=md,aes(yintercept=medP),color='red')


a$DYR = lubridate::decimal_date(a$DATE_FISHED) - lubridate::year(a$DATE_FISHED)
a$WYR = ceiling(a$DYR*52)
a$DWYR = lubridate::year(a$DATE_FISHED) + a$WYR/52
a$P=1

#how many trips
a$ID = paste(a$LICENCE_ID,a$DATE_FISHED,sep="_")
x1 = aggregate(ID~SYEAR+LICENCE_ID+LFA,data=subset(a,WEIGHT_KG>0 & NUM_OF_TRAPS>0),FUN=function(x) length(unique(x)))
x1$P=x1$ID
x1 = merge(x1,sd)
x1$Pp = x1$P/as.numeric(x1$days)

 xx = aggregate(P~SYEAR+LFA,data=x1,FUN=function(x) quantile(x,probs=c(0.25,.5,.75)))
 xp = aggregate(Pp~SYEAR+LFA,data=x1,FUN=function(x) quantile(x,probs=c(0.25,.5,.75)))

 md = aggregate(Pp[,2]~LFA,data=xp,FUN=median)
names(md)[2]='medP'
   
#ggplot(xx,aes(x=SYEAR,y=P[,2],ymin=P[,1],ymax=P[,3]))+geom_point()+geom_errorbar(width=0)+facet_wrap(~LFA)+xlab('Fishing Season')+ylab('Number of Trips')
y=ggplot(xp,aes(x=SYEAR,y=Pp[,2],ymin=Pp[,1],ymax=Pp[,3]))+geom_point()+geom_errorbar(width=0)+facet_wrap(~LFA)+xlab('Fishing Season')+ylab('Number Trips / Season Length ')+geom_hline(data=md,aes(yintercept=medP),color='red')

ggpubr::ggarrange(z+rremove('xlab'),y,ncol=1)
ggsave(file.path(fig_dir,'33_34_proportion_of_season_fishing.png'))

###distribution of CPUE per trip see if that changes and is the reason for fewer trips

xa = aggregate(cbind(WEIGHT_KG, NUM_OF_TRAPS)~SYEAR+LFA+ID,data=subset(a,NUM_OF_TRAPS>0 & WEIGHT_KG>0),FUN=sum)
xa$Pc = xa$WEIGHT_KG/xa$NUM_OF_TRAPS
xx = aggregate(Pc~SYEAR+LFA,data=xa,FUN=function(x) quantile(x,probs=c(0.25,.5,.75)))
ggplot(xx,aes(x=SYEAR,y=Pc[,2],ymin=Pc[,1],ymax=Pc[,3]))+geom_point()+geom_errorbar(width=0)+facet_wrap(~LFA)+xlab('Fishing Season')+ylab('Median CPUE Per Trip')+theme_test()
ggsave(file.path(fig_dir,'33_34_CPUEperTrips.png'))

##trips and cpues

xg = merge(xp,xx)

ggplot(xg,aes(x=Pc[,2],y=Pp[,2],label=SYEAR))+geom_point()+geom_path()+facet_wrap(~LFA)+
  xlab('CPUE')+ylab('Number of Trips / Season Length')+geom_text(data=subset(xg,SYEAR %in% c(2006,2024)),aes(label=SYEAR,x=Pc[,2],y=Pp[,2]))+theme_test()
ggsave(file.path(fig_dir,'33_34_CPUEperandSeasonLength.png'))




####################################################################################################################################
####merge vessel info and licence info into logs
require(dplyr)
d$bCat = ifelse(d$BREADTH<20,"<20",ifelse(d$BREADTH>=20&d$BREADTH<25,"20-24",">25"))

d_proportions <- d %>%
  group_by(LFA, YR_FISHED, bCat) %>%
  summarise(n = n(), .groups = "drop_last") %>%  # Count records per bCat
  mutate(prop = n / sum(n)) %>%                 # Calculate proportion within group
  ungroup()

ggplot(subset(d_proportions,!is.na(bCat)), aes(x = (YR_FISHED), y = prop, fill = bCat)) +
  geom_bar(stat = "identity") +
  facet_wrap(~LFA) +
  labs(x = "Year Fished", y = "Proportion Reporting", fill = "Breadth (ft)") +
  scale_x_discrete(breaks=seq(min(d$YR_FISHED),max(d$YR_FISHED),by=5))+
  theme_test()
ggsave(file.path(fig_dir,'33_34_Vesel_breadth.png'))


av = merge(a,d,by.x=c('VR_NUMBER','SYEAR','LFA'),by.y=c('VR_NUMBER','YR_FISHED','LFA'))
#avo = merge(av,o[,c('lic','fishingyrs','lfa','Age')],by.x=c('LICENCE_ID','SYEAR','LFA'),by.y=c('lic','fishingyrs','lfa'))

av$bCat = ifelse(av$BREADTH<20,"<20",ifelse(av$BREADTH>=20&av$BREADTH<25,"20-24",">25"))
vo = aggregate(cbind(WEIGHT_KG,NUM_OF_TRAPS)~LFA+SYEAR+bCat,data=av,FUN=sum)
vo$CPUE=vo$WEIGHT_KG/vo$NUM_OF_TRAPS

vo$Fishing_Season =vo$SYEAR
vo$Breadth_Category = as.character(vo$bCat)

vol = split(vo,f=list(vo$LFA,vo$bCat))
junk = list()
for(i in 1:length(vol)){
        z = vol[[i]]
        j = which.max(z$CPUE)
        zp = z[j:nrow(z),]
        op = (lm(CPUE~Fishing_Season,data=zp))
        zp$pred = predict(op)
        zp$coef = coef(op)[[2]]
        junk[[i]]=zp
}
jj = do.call(rbind,junk)


ggplot(vo,aes(x=Fishing_Season,y=CPUE,group=Breadth_Category,colour=Breadth_Category))+scale_fill_discrete(labels=c('<20','20-24','>25'))+geom_line(size=1.3)+facet_wrap(~LFA)+
  geom_line(data=jj,aes(x=Fishing_Season,y=pred,group=Breadth_Category,colour=Breadth_Category),linetype='dotted',size=1.3)+xlab('Fishing Season')+ylab('CPUE')
ggsave(file.path(fig_dir,'33_34_cpue_by_vessel_breadth.png'))

#are the larger vessels fishing further from shore and are they seeing an advantage in catch from it
    
    gtot = readRDS(file.path(git.repo,'bio.lobster.data','mapping_data','centroids_of_grids_dist2shore_33_34_41.rds'))
    gtot$geometry <- NULL
    aav = subset(av,!is.na(GRID_NUM) & !is.na(bCat))
    ag = merge(aav,gtot,by.x=c("LFA","GRID_NUM"),by.y = c('LFA','GRID_NO'))
    
    aga = aggregate(cbind(WEIGHT_KG,NUM_OF_TRAPS)~LFA+GRID_NUM+dist_to_shore+LICENCE_ID+bCat+SYEAR,data=ag,FUN=sum)
    aga$wC = aga$WEIGHT_KG * aga$dist_to_shore
    aga$wT = aga$NUM_OF_TRAPS * aga$dist_to_shore
    
    agaa =aggregate(cbind(WEIGHT_KG,NUM_OF_TRAPS,wC,wT)~LFA+LICENCE_ID+bCat+SYEAR,data=aga,FUN=sum)
    agaa$CW_dist =  agaa$wC/agaa$WEIGHT_KG
    agaa$EW_dist =  agaa$wT/agaa$NUM_OF_TRAPS

agw = aggregate(cbind(CW_dist,EW_dist)~LFA+bCat+SYEAR,data=agaa,FUN = function(x) quantile(x,c(0.25,.5,.75)))
agw$Breadth = agw$bCat
ggplot(agw,aes(x=SYEAR,y=CW_dist[,2],group=Breadth,colour=Breadth))+scale_fill_discrete(labels=c('<20','20-24','>25'))+geom_line(size=1.3)+facet_wrap(~LFA)+xlab('Fishing Season')+ylab('Distance from Shore')
ggsave(file.path(fig_dir,'33_34_catchweighted_distance_fromshore_vesselBread.png'))


#how many grids per year are they fishing
a = lobster.db('process.logs')
a = subset(a, LFA %in% c(33, 34) & SYEAR <2025 & SYEAR>2005)

xg = aggregate(cbind(WEIGHT_KG, NUM_OF_TRAPS)~SYEAR+LICENCE_ID+LFA+GRID_NUM,data=a,FUN=sum)
xgg = aggregate(GRID_NUM~SYEAR+LICENCE_ID+LFA,data=subset(xg,GRID_NUM>0),FUN=length)
xgga = aggregate(GRID_NUM~SYEAR+LFA,data=xgg,FUN=function(x) c(mean(x),quantile(x,c(0.025,.975))))

ggplot(xgga,aes(SYEAR,y=GRID_NUM[,1],ymin=GRID_NUM[,2],ymax=GRID_NUM[,3]))+geom_point()+geom_errorbar(width=0)+geom_line()+facet_wrap(~LFA)+theme_test()+ylab('Number of Reported Grids')+xlab('Fishing Season')
ggsave(file.path(fig_dir,'33_34_num_reporting_grids.png'))


####value per trip
a = lobster.db('process.logs')
a = subset(a, LFA %in% c(33, 34) & SYEAR <2026 & SYEAR>2005)

xg = aggregate(cbind(WEIGHT_KG, NUM_OF_TRAPS)~SYEAR+LICENCE_ID+LFA+GRID_NUM,data=a,FUN=sum)
sp = lobster.db('process_slips')
sp$woy = lubridate::week(sp$Date)

sp = aggregate(PRICE~woy+LFA+SYEAR,data=sp,FUN=median)
sp$date <- as.Date(sp$woy * 7, origin = "2024-01-01")

ggplot(subset(sp,SYEAR>2006 &SYEAR<2026 & LFA %in% c(33,34)), aes(date, PRICE, colour = factor(LFA))) +
  geom_line() +  facet_wrap(~SYEAR) +  scale_x_date(    date_breaks = "1 month",    labels = function(x) {      m <- format(x, "%b")
      ifelse(m %in% c("Jan", "Apr", "Jul", "Oct"), m, "")  }  ) +
      theme(    axis.text.x = element_text(angle = 45, hjust = 1) )+
  theme(
    strip.text = element_text(size = 8),
    strip.switch.pad.wrap = unit(0.05, "cm")
  )+
  labs(x="",y='Ex-vessel Price',colour="LFA")
ggsave(file.path(fig_dir,'33_34_ex_vessel_price.png'))

a$woy = lubridate::week(a$DATE_FISHED)

asp = merge(a,sp)
asp$valuePerTrip = asp$WEIGHT_KG*2.20462*(asp$PRICE)
asp$valuePerTrap = asp$WEIGHT_KG*2.20462*(asp$PRICE)/asp$NUM_OF_TRAPS

oo = aggregate(valuePerTrip~LFA+SYEAR,data=asp,FUN=function(x) quantile(x,probs=c(0.25,.5,.75)))
oa = aggregate(valuePerTrap~LFA+SYEAR,data=asp,FUN=function(x) quantile(x,probs=c(0.25,.5,.75)))

ggplot(oo,aes(x=SYEAR,y=valuePerTrip[,2],ymin=valuePerTrip[,1],ymax=valuePerTrip[,3]))+geom_point()+geom_errorbar(width=0)+facet_wrap(~LFA)+xlab('Fishing Season')+ylab('Value Per Trip')+theme_test(base_size = 14)
ggsave(file.path(fig_dir,'33_34_value_per_trip.png'))


ggplot(oa,aes(x=SYEAR,y=valuePerTrap[,2],ymin=valuePerTrap[,1],ymax=valuePerTrap[,3]))+geom_point()+geom_errorbar(width=0)+facet_wrap(~LFA)+xlab('Fishing Season')+ylab('Value Per Trap')+theme_test(base_size = 14)


oq = aggregate(WEIGHT_KG~LFA+SYEAR,data=asp,FUN=function(x) quantile(x,probs=c(0.25,.5,.75)))

ggplot(oq,aes(x=SYEAR,y=WEIGHT_KG[,2],ymin=WEIGHT_KG[,1],ymax=WEIGHT_KG[,3]))+geom_point()+geom_errorbar(width=0)+facet_wrap(~LFA)+xlab('Fishing Season')+ylab('Landings Per Trip')+theme_test(base_size = 14)



x1 = aggregate(WEIGHT_KG~SYEAR+LFA+WOS,data=subset(asp,WEIGHT_KG>0 & NUM_OF_TRAPS>0),FUN=sum)
x1$P=x1$WEIGHT_KG


xxx = split(x1,f=list(x1$LFA,x1$SYEAR))
junk = list()

for(i in 1:length(xxx)){
  o = xxx[[i]]
  o$prp = cumsum(o$P) / sum(o$P)
  junk[[i]] = o  
}
x1a = do.call(rbind,junk)
x1a$Fishing_Season =x1a$SYEAR
ggplot(subset(x1a),aes(x=WOS,y=prp,group=Fishing_Season,colour=Fishing_Season))+scale_colour_viridis_c(option='inferno')+geom_line()+facet_wrap(~LFA)+xlab('Week of Season')+ylab('Proportion of Total Landings')+theme_test(base_size = 14)
ggsave(file.path(fig_dir,'33_34_timing_of_landings.png'))

###2020 was a crazy early year not much in the end

x1 = aggregate(valuePerTrip~SYEAR+LFA+WOS,data=subset(asp,WEIGHT_KG>0 & NUM_OF_TRAPS>0),FUN=sum)
x1$P=x1$valuePerTrip


xxx = split(x1,f=list(x1$LFA,x1$SYEAR))
junk = list()

for(i in 1:length(xxx)){
  o = xxx[[i]]
  o$prp = cumsum(o$P) / sum(o$P)
  junk[[i]] = o  
}
x1a = do.call(rbind,junk)
x1a$Fishing_Season =x1a$SYEAR
ggplot(subset(x1a),aes(x=WOS,y=prp,group=Fishing_Season,colour=Fishing_Season))+scale_colour_viridis_c(option='inferno')+geom_line()+facet_wrap(~LFA)+xlab('Week of Season')+ylab('Proportion of Total Income')+theme_test(base_size = 14)
ggsave(file.path(fig_dir,'33_34_propor_total_income.png'))



####timing of trips
a = lobster.db('process.logs')
a = subset(a, LFA %in% c( 33,34) & SYEAR <2026 & SYEAR>2005)
a$ID = paste(a$LICENCE_ID,a$DATE_FISHED,sep="-")
x1 = aggregate(ID~SYEAR+LICENCE_ID+LFA+WOS,data=subset(a,WEIGHT_KG>0 & NUM_OF_TRAPS>0),FUN=function(x) length(unique(x)))
x1$P=x1$ID

x1a = aggregate(P~SYEAR+LFA+WOS,data=x1,FUN=sum)

xxx = split(x1a,f=list(x1a$LFA,x1a$SYEAR))
junk = list()

for(i in 1:length(xxx)){
  o = xxx[[i]]
  o$prp = cumsum(o$P) / sum(o$P)
  junk[[i]] = o  
}
x1a = do.call(rbind,junk)
x1a$Fishing_Season =x1a$SYEAR
ggplot(x1a,aes(x=WOS,y=prp,group=Fishing_Season,colour=Fishing_Season))+scale_colour_viridis_c(option='inferno')+geom_line()+facet_wrap(~LFA)+xlab('Week of Season')+ylab('Proportion of Total Trips')+theme_test(base_size = 14)
ggsave(file.path(fig_dir,'33_34_propor_total_trips.png'))


x1aa = aggregate(P~LFA,data=x1a,FUN=max)
names(x1aa)[2]='Pmax'
x1a = merge(x1a,x1aa)
x1a$prop = x1a$P/x1a$Pmax

x1a$YR = as.numeric(x1a$SYEAR)
x1a$YR1 = x1a$YR+x1a$prop


#######################################################
######################


####timing of landings
a = lobster.db('process.logs')
a = subset(a, LFA %in% c( 33,34) & SYEAR <2026 & SYEAR>2005)

x1 = aggregate(WEIGHT_KG~SYEAR+LICENCE_ID+LFA+WOS,data=subset(a,WEIGHT_KG>0 & NUM_OF_TRAPS>0),FUN=sum)
x1$P=x1$WEIGHT_KG

x1a = aggregate(P~SYEAR+LFA+WOS,data=x1,FUN=sum)

xxx = split(x1a,f=list(x1a$LFA,x1a$SYEAR))
junk = list()
ju=list()

for(i in 1:length(xxx)){
  o = xxx[[i]]
  o = o[order(o$WOS),]
  o$prp = cumsum(o$P) / sum(o$P)
  junk[[i]] = o  
  ju[[i]] = data.frame(yr = unique(o$SYEAR),LFA=unique(o$LFA),L50 = o$WOS[which.min(abs(o$prp-.5))])
}
x1a = do.call(rbind,junk)
x1a$Fishing_Season =x1a$SYEAR
ggplot(x1a,aes(x=WOS,y=prp,group=Fishing_Season,colour=Fishing_Season))+scale_colour_viridis_c(option='inferno')+geom_line()+facet_wrap(~LFA)+xlab('Week of Season')+ylab('Proportion of Total Landings')+theme_test(base_size = 14)
ggsave(file.path(fig_dir,'33_34_timing_landings.png'))

###week of season to 50% landings
x1aa = do.call(rbind,ju)
x1aa$Fishing_Season =x1aa$SYEAR
ggplot(x1aa,aes(x=yr,y=L50))+scale_colour_viridis_c(option='inferno')+geom_line()+facet_wrap(~LFA)+xlab('Fishing Season')+ylab('Day of Season to 50% Landings')+theme_test(base_size = 14)



x1aa = aggregate(P~LFA,data=x1a,FUN=max)
names(x1aa)[2]='Pmax'
x1a = merge(x1a,x1aa)
x1a$prop = x1a$P/x1a$Pmax

x1a$YR = as.numeric(x1a$SYEAR)
x1a$YR1 = x1a$YR+x1a$prop







#############################################

#expand
lfa = c(33,34)
ouu = list()
for(i in 1:length(lfa)){
  m = subset(x1a,LFA==lfa[i])
  mi = min(m$WOS)
  mx = max(m$WOS)
  si = min(m$SYEAR)
  sx = max(m$SYEAR)
  da = data.frame(LFA=lfa[i],SYEAR=rep(si:sx,times=length(mi:mx)),WOS=rep(mi:mx,each=length(si:sx)))
  ouu[[i]] = da
}

v=do.call(rbind,ouu)
xx = merge(x1a,v,all.y=T)

ggplot(xx,aes(x=WOS,y=YR1,group=SYEAR))+geom_line()+facet_wrap(~LFA)+xlab('Fishing Season')+ylab('Number of Trips')+geom_hline(yintercept=2006:2024)+theme_test()



##cpue and landings
lan = lobster.db('seasonal.landings')
lan$SYEAR=substr(lan$SYEAR,6,9)
require(tidyr)
lan = lan %>% select(SYEAR,LFA33,LFA34) %>% pivot_longer(starts_with('LFA'))
lan$LFA = substr(lan$name,4,6)

v = merge(cpu,lan)

ggplot(v,aes(x=unBCPUE,y=value))+geom_point()+geom_path()+facet_wrap(~LFA)

############fuel


x = read.csv(file.path(project.datadirectory('bio.lobster'),'data','EconomicData','fuelData.csv'))
xx = subset(x, GEO=='Halifax, Nova Scotia' & Type.of.fuel=="Diesel fuel at full service filling stations")
xx$date = as.Date(paste(xx$REF_DATE,'14',sep="-"), '%Y-%m-%d')

xy = subset(x, GEO=='Halifax, Nova Scotia' & Type.of.fuel=="Diesel fuel at self service filling stations")
xy$date = as.Date(paste(xy$REF_DATE,'14',sep="-"), '%Y-%m-%d')

xx = rbind(xx[,c('date','VALUE')],xy[,c('date','VALUE')])

plot(xx$date,xx$VALUE,xlim=c(min(xx$date),max(xy$date)),ylim=c(min(xx$VALUE),max(xy$VALUE)))
points(xy$date,xy$VALUE,col='red')


b = lobster.db('inflation')
b = subset(b,year>2001)
b$nInf = b$amount[1:nrow(b)]/b$amount[1]

bw = merge(xx,b,by.x='SYEAR',by.y='year')
bw$infPr = bw$mnV/bw$nInf #adjusted to 2002



p = lobster.db('process.logs')
p = subset(p,LFA %in% c(33,34))
p$mn = month(p$DATE_FISHED)
p$d = mday(p$DATE_FISHED)
p$mergeDate = as.Date(paste(year(p$DATE_FISHED),month(p$DATE_FISHED),14,sep="-"))
pp = merge(p,xx,by.x='mergeDate',by.y='date')

sp = lobster.db('process_slips')
sp$woy = lubridate::week(sp$Date)

#seasonal price
sp$value*sp$WT_LBS
wtPri =aggregate(cbind(value,WT_LBS)~LFA+SYEAR,data=sp,FUN=sum)
wtPri$mnV = wtPri$value/wtPri$WT_LBS

ggplot(subset(wtPri,LFA %in% c(33,34) & SYEAR>2003 & SYEAR < 2026),aes(SYEAR,mnV))+geom_point()+geom_path()+facet_wrap(~LFA)+labs(x='Fishing Season',y='Weighted Price per lb')
ggsave(file.path(fig_dir,'33_34_weighted_price_per_lb.png'))

b = lobster.db('inflation')
b = subset(b,year>2001)
b$nInf = b$amount[1:nrow(b)]/b$amount[1]

bw = merge(wtPri,b,by.x='SYEAR',by.y='year')
bw$infPr = bw$mnV/bw$nInf #adjusted to 2002


ggplot(subset(bw,LFA %in% c(33,34) & SYEAR>2003 & SYEAR < 2026),aes(SYEAR,infPr))+geom_point()+geom_path()+facet_wrap(~LFA)+labs(x='Fishing Season',y='Inflation Adjusted Weighted Price per lb')
ggsave(file.path(fig_dir,'33_34_weighted_price_per_lb_inflationto2002value.png'))


sp = aggregate(PRICE~woy+LFA+SYEAR,data=sp,FUN=median)
#ggplot(subset(sp,SYEAR>2006 & LFA %in% c(35,36,38)),aes(woy,PRICE, group=LFA,colour=LFA))+geom_path()+facet_wrap(~SYEAR)+theme_test()
pp$woy = lubridate::week(pp$DATE_FISHED)

asp = merge(pp,sp)

asp$valuePerTrip = asp$PRICE*asp$WEIGHT_KG*2.20462

asp = subset(asp,SYEAR<2026)
oo = aggregate(valuePerTrip~LFA+SYEAR,data=asp,FUN=function(x) quantile(x,probs=c(0.25,.5,.75)))
oa = aggregate(VALUE~LFA+SYEAR,data=asp,FUN=function(x) quantile(x,probs=c(.5)))

ggplot(oo,aes(x=SYEAR,y=valuePerTrip[,2],ymin=valuePerTrip[,1],ymax=valuePerTrip[,3]))+geom_point()+geom_errorbar(width=0)+facet_wrap(~LFA)+
  xlab('Fishing Season')+ylab('Value Per Trip')+theme_test(base_size = 14)
ggsave(file.path(fig_dir,'33_34_value_per_trip.png'))

o5 = subset(oo,LFA==33)
a5 = subset(oa,LFA==33)

oa = merge(oo,oa)
#ggplot(oa,aes(x=VALUE,y=valuePerTrip[,2]))+geom_point()+geom_path()+geom_text(data=subset(oa,yr %in% c(min(yr),max(yr))),aes(label=yr,x=wMM,y=rMM),position = position_nudge(y=c(-.023,.023)))+
#  facet_wrap(~LFA)


scaleright1 = max(a5$VALUE)/max(o5$valuePerTrip[,2])
g1 = ggplot(data = o5,aes(x=SYEAR,y=valuePerTrip[,2]))+geom_point() +geom_path(lwd=1.2)+
  geom_point(data=a5,aes(x=SYEAR,y=VALUE/scaleright1),colour='grey66')+
  geom_line(data=a5,aes(x=SYEAR,y=VALUE/scaleright1),colour='black',lwd=1.2,linetype='dotted')+
  scale_y_continuous(name='Value Per Trip', sec.axis= sec_axis(~.*scaleright1, name= 'Mean Fuel Price Per Trip',breaks = round(seq(0,max(a5$VALUE),length=6))))+
  labs(x = "Year") 

fuel_min <- min(a5$VALUE, na.rm = TRUE)
fuel_max <- max(a5$VALUE, na.rm = TRUE)

trip_min <- min(o5$valuePerTrip[,2], na.rm = TRUE)
trip_max <- max(o5$valuePerTrip[,2], na.rm = TRUE)

scale_factor <- (trip_max - trip_min) / (fuel_max - fuel_min)

g1 <- ggplot(data = o5,
             aes(x = SYEAR, y = valuePerTrip[,2])) +
        geom_point() +
        geom_path(lwd = 1.2) +
    geom_point(
    data = a5,
    aes(y = (VALUE - fuel_min) * scale_factor + trip_min),
    colour = "grey66"
    ) +
   geom_line(
    data = a5,
    aes(y = (VALUE - fuel_min) * scale_factor + trip_min),
    colour = "black",
    lwd = 1.2,
    linetype = "dotted"
  ) +
  
  scale_y_continuous(
    name = "Value Per Trip",
    sec.axis = sec_axis(
      ~ (. - trip_min) / scale_factor + fuel_min,
      name = "Mean Fuel Price Per Trip"
    )
  ) +
  
  labs(x = "Year",title='LFA 33')




o6 = subset(oo,LFA==34)
a6 = subset(oa,LFA==34)

scaleright = max(a6$VALUE)/max(o6$valuePerTrip[-1,2])
g2 = ggplot(data = subset(o6,SYEAR>2004),aes(x=SYEAR,y=valuePerTrip[,2]))+geom_point() +geom_path(lwd=1.2)+
  geom_line(data=a6,aes(x=SYEAR,y=VALUE/scaleright),colour='black',lwd=1.2,linetype='dotted')+
  
  scale_y_continuous(name='Value Per Trip', sec.axis= sec_axis(~.*scaleright, name= 'Mean Fuel Price Per Trip',breaks = seq(0,max(a6$VALUE),length=6)))+
  labs(x = "Year",title='LFA 34') 

ggpubr::ggarrange(g1,g2,ncol=1)
ggsave(file.path(fig_dir,'33_34_valueperTrip_fuel.png'))

ple = aggregate(cbind(NUM_OF_TRAPS,WEIGHT_KG,TotalV)~SYEAR+LFA+LICENCE_ID,data=asp,FUN=sum)
plm = aggregate(VALUE~SYEAR+LFA+LICENCE_ID,data=asp,FUN=mean)


sp = aggregate(PRICE~woy+LFA+SYEAR,data=sp,FUN=median)
ggplot(subset(sp,SYEAR>2006 & LFA %in% c(33,34)),aes(woy,PRICE, group=LFA,colour=LFA))+geom_path()+facet_wrap(~SYEAR)+theme_test()
a$woy = lubridate::week(a$DATE_FISHED)

asp = merge(a,sp)
asp$valuePerTrip = asp$WEIGHT_KG*2.20462*(asp$PRICE)
asp$valuePerTrap = asp$WEIGHT_KG*2.20462*(asp$PRICE)/asp$NUM_OF_TRAPS
