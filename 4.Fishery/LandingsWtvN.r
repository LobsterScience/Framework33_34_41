require(tidyr)
require(mgcv)
require(bio.lobster)
require(sf)
require(devtools)
require(dplyr)
la()
require(bio.utilities)
load_all('C:/Users/Cooka/Documents/git/bio.utilities')

setwd(file.path(project.datadirectory('Framework_LFA33_34_41')))
figpath = 'C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/Documents/Figures/FootPrints'
dir.create(figpath,recursive = T)

aT = lobster.db('process.logs')
a34 = subset(aT,LFA==34 &SYEAR>1998 & SYEAR<2026)
a33 = subset(aT,LFA==33 &SYEAR>2005 & SYEAR<2026)
aT = bind_rows(a34,a33)
aT$GRID_NO = aT$GRID_NUM
aT$DOY = lubridate::yday(aT$DATE_FISHED)
gg = read.csv(file.path(project.datadirectory('bio.lobster'),'data','maps','GridGroups.csv'))
aT=merge(aT,subset(gg,select=c(LFA,GRID_NUM,GridGrouping)))


a4 = lobster.db('process.logs41')
a4 = subset(a4, yr>2005 & yr<2026)
a4$SYEAR = a4$yr
a4$DATE_FISHED = a4$FV_FISHED_DATETIME
a4$WEIGHT_KG = a4$ADJCATCH_KG

coa = st_as_sf(readRDS(file.path(git.repo,'bio.lobster.data','mapping_data','CoastSF.rds')))
coa= st_make_valid(coa)
coa = subset(coa,PROVINCE=='Nova Scotia')
coa = subset(coa,st_area(coa)==max(st_area(coa))) # remove islands and cape breton


logs = subset(aT,select=c(LFA, GridGrouping, SYEAR, DATE_FISHED,WEIGHT_KG,NUM_OF_TRAPS))
l41 = subset(a4,select=c(LFA, OFFAREA, SYEAR, DATE_FISHED,WEIGHT_KG,NUM_OF_TRAPS))
st_geometry(l41) = NULL
names(l41) = names(logs)
l41$LFA = as.character(l41$LFA)
l41$DATE_FISHED = as.Date(l41$DATE_FISHED)
logs = bind_rows(logs,l41)

r = st_as_sf(readRDS(file.path(git.repo,'bio.lobster.data','mapping_data','GridGroupings_DepthPruned_37Split.rds')))
r = st_as_sf(r)

off = st_as_sf(readRDS(file.path(git.repo,'bio.lobster.data','mapping_data','LFA41Offareas.rds')))
off = st_as_sf(off)
roff = bind_rows(off,r)


b = lobster.db('seasonal.landings')
b = subset(b,!is.na(SYEAR))
b$SYEAR = 1976:2026
b$LFA38B <- NULL
b1 = b = subset(b, SYEAR<2026,select=c(SYEAR, LFA33,LFA34))
b = reshape(b,idvar='SYEAR', varying=list(2:3),direction='long')
b$LFA=rep(c(33,34),each=nrow(b1))
b$time <- NULL
names(b)[1:2]=c('YR','SlipLand')
sliplan = b

d = lobster.db('annual.landings')
d = subset(d,YR>2004 & YR<2026, select=c(YR,LFA41))
names(d)[1:2]=c('YR','SlipLand')
d$LFA = 41
bd = rbind(d,b)

bup = aggregate(cbind(WEIGHT_KG,NUM_OF_TRAPS)~SYEAR+LFA,data=logs,FUN=sum)
bup$CPUE = bup$WEIGHT_KG/bup$NUM_OF_TRAPS
bAll = merge(bd,bup,by.x=c('YR','LFA'),by.y=c('SYEAR','LFA'))

logs = subset(logs, LFA %in% c(33,34,41))

#block the season into semi regluar approx 60 day blocks
logs <- logs %>%
  mutate(DATE_FISHED = as.Date(DATE_FISHED)) %>%
  group_by(LFA, SYEAR) %>%
  mutate(
    season_start = min(DATE_FISHED, na.rm = TRUE),
    season_end = max(DATE_FISHED, na.rm = TRUE),
    season_days = as.numeric(season_end - season_start) + 1,
    n_blocks = max(1, round(season_days[1] / 60)),
    block = pmin( n_blocks, floor(as.numeric(DATE_FISHED - season_start) *n_blocks / season_days) + 1),
    block_start = season_start +
      ceiling((block - 1) * season_days / n_blocks),
    block_end = season_start +
      ceiling(block * season_days / n_blocks) - 1
  ) %>%
  ungroup()

blocks <- logs %>%
  group_by(LFA, SYEAR, block, block_start, block_end) %>%
  summarise(
    n_records = n(),
    total_weight = sum(WEIGHT_KG, na.rm = TRUE),
    total_traps = sum(NUM_OF_TRAPS, na.rm = TRUE),
    CPUE = total_weight / total_traps,
    .groups = "drop"
  )


sL= split(logs,f=list(logs$LFA, logs$SYEAR))
sL = rm.from.list(sL)
cpue.lst<-list()
cpue.ann = list()

for(i in 1:length(sL)){
  tmp<-sL[[i]]
  tmp = tmp[,c('DATE_FISHED','WEIGHT_KG','NUM_OF_TRAPS')]
  names(tmp)<-c('time','catch','effort')
  tmp$date<-as.Date(tmp$time)
  first.day<-min(tmp$date)
  tmp$time<-julian(tmp$date,origin=first.day-1)
  g<-biasCorrCPUE(tmp,by.time = F)
  cpue.lst[[i]] <- c(lfa=unique(sL[[i]]$LFA),yr = unique(sL[[i]]$SYEAR) ,g)
}

cc =as.data.frame(do.call(rbind,cpue.lst))

cAll = merge(bAll,cc,by.x=c('LFA','YR'),by.y=c('lfa','yr'))

cAll$NTRAPs = cAll$SlipLand*1000/as.numeric(cAll$unBCPUE)
cAll$NTRAPSU = cAll$SlipLand*1000/as.numeric(cAll$l95)
cAll$NTRAPSL = cAll$SlipLand*1000/as.numeric(cAll$u95)


###########################################
#part the effort and landings to grids

partEffort = list()

for(i in 1:length(sL)){
  tmp = sL[[i]]
  tTH = aggregate(NUM_OF_TRAPS~LFA,data=tmp,FUN=sum)
  tC = subset(cAll, LFA==unique(tmp$LFA) & YR == unique(tmp$SYEAR)) 
  pTH = aggregate(NUM_OF_TRAPS~GridGrouping+block+LFA+SYEAR,data=tmp,FUN=sum)
  pTH$BTTH = pTH$NUM_OF_TRAPS / tTH$NUM_OF_TRAPS * tC$NTRAPs
  pTH$BlTH = pTH$NUM_OF_TRAPS / tTH$NUM_OF_TRAPS * tC$NTRAPSL
  pTH$BuTH = pTH$NUM_OF_TRAPS / tTH$NUM_OF_TRAPS * tC$NTRAPSU
  tTH = aggregate(WEIGHT_KG~LFA,data=tmp,FUN=sum)
  tC = subset(cAll, LFA==unique(tmp$LFA) & YR == unique(tmp$SYEAR)) 
  pTHa = aggregate(WEIGHT_KG~GridGrouping+block+LFA+SYEAR,data=tmp,FUN=sum)
  pTH$BL = pTHa$WEIGHT_KG / (tTH$WEIGHT_KG )* (tC$SlipLand*1000)
  
  partEffort[[i]] = pTH
}

partEffort = do.call(rbind, partEffort)

names(partEffort)[c(6,9)]=c('TrapHauls','Landings')
lan = subset(partEffort,select=c(LFA,GridGrouping,block,SYEAR,TrapHauls,Landings))

as = readRDS('C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/DistanceToShore/atseaDistToShore.RDS')
#add in timeblock
as <- as %>%
  left_join(
    blocks %>%
      select(LFA, SYEAR, block, block_start, block_end),
    by = join_by(
      LFA,
      SYEAR,
      between(STARTDATE, block_start, block_end)
    )
  )
as$ABUNDANCE = 1
as$kept = ifelse(as$CARLENGTH>82 & as$SEX<3,as$ABUNDANCE,0)
as$kept = ifelse(as$CARLENGTH==82 & as$SEX<3,as$ABUNDANCE/2,as$ABUNDANCE)
as$rCL = round(as$CARLENGTH)

xc = aggregate(kept~rCL+SYEAR+LFA+GridGroup+block,data=as,FUN=sum)
xc$GridGrouping =  sub("^(41|L.._)", "", xc$GridGroup)
xc$GridGrouping <- dplyr::recode(
  xc$GridGrouping,
  "GBk" = "GBANK",
  "GBs" = "GBASIN",
  "SEB" = "SEBROWNS",
  "SWB" = "SWBROWNS"
)
xc$Wt = lobLW(CL=xc$rCL,sex=1)


# -------------------------------------------------------
# 1. Prepare size-frequency data
# -------------------------------------------------------

sf <- xc %>%
  rename(Block = block) %>%
  group_by(LFA, SYEAR, GridGrouping, Block, rCL) %>%
  summarise(
    N = sum(kept, na.rm = TRUE),
    wt = weighted.mean(Wt, kept, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(LFA, SYEAR, GridGrouping, Block) %>%
  mutate(
    PropN = N / sum(N)
  ) %>%
  ungroup()

# -------------------------------------------------------
# 2. Function to pool size frequencies
# -------------------------------------------------------

pool_sf <- function(dat) {
  
  dat %>%
    group_by(SYEAR, rCL) %>%
    summarise(
      PropN = sum(PropN),
      wt = weighted.mean(wt, N, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    complete(
      SYEAR,
      rCL,
      fill = list(PropN = 0)
    ) %>%
    group_by(rCL) %>%
    summarise(
      PropN = mean(PropN),
      wt = mean(wt, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      PropN = PropN / sum(PropN)
    )
}

# -------------------------------------------------------
# 3. Match landings to size-frequency data
# -------------------------------------------------------

match_landings <- function(lan, sf) {
  lan <- lan %>%
    rename(Block = block) %>%
    mutate(ID = row_number())  
  
  results <- vector("list", nrow(lan))
  
  for (i in seq_len(nrow(lan))) {
    
    x <- lan[i, ]
    
    # Exact match
    tmp <- sf %>%
      filter(
        LFA == x$LFA,
        SYEAR == x$SYEAR,
        GridGrouping == x$GridGrouping,
        Block == x$Block
      )
    
    level <- "Exact"
    
    # +/- 5 years
    if (nrow(tmp) == 0) {
      
      tmp <- sf %>%
        filter(
          LFA == x$LFA,
          GridGrouping == x$GridGrouping,
          Block == x$Block,
          abs(SYEAR - x$SYEAR) <= 5
        )
      
      level <- "5-year"
    }
    
    # +/- 10 years
    if (nrow(tmp) == 0) {
      
      tmp <- sf %>%
        filter(
          LFA == x$LFA,
          GridGrouping == x$GridGrouping,
          Block == x$Block,
          abs(SYEAR - x$SYEAR) <= 10
        )
      
      level <- "10-year"
    }
    
    # Grid grouping only
    if (nrow(tmp) == 0) {
      
      tmp <- sf %>%
        filter(
          LFA == x$LFA,
          GridGrouping == x$GridGrouping
        )
      
      level <- "Grid only"
    }
    
    # No match
    if (nrow(tmp) == 0) {
      
      results[[i]] <- x %>%
        mutate(
          rCL = NA_real_,
          NumberAtLength = NA_real_,
          MatchLevel = "Unmatched"
        )
      
      next
    }
    
    # Pool size frequencies
    tmp <- pool_sf(tmp)
    
    # Mean individual weight (grams)
    mean_wt <- sum(tmp$PropN * tmp$wt)
    
    # Total number landed
    total_n <- x$Landings * 1000 / mean_wt
    
    # Allocate numbers at length
    results[[i]] <- x %>%
      tidyr::crossing(
        tmp %>% select(rCL, PropN, wt)
      ) %>%
      mutate(
        MeanWeight_g = mean_wt,
        TotalN = total_n,
        NumberAtLength = TotalN * PropN,
        MatchLevel = level
      )
    }
  
  bind_rows(results)
}

# -------------------------------------------------------
# 4. Run
# -------------------------------------------------------

landings_at_length <- match_landings(lan, sf)
library(dplyr)
library(tidyr)
library(flextable)
library(officer)
library(janitor)

tab <- landings_at_length %>%
  distinct(ID, LFA, MatchLevel) %>%
  count(LFA, MatchLevel) %>%
  pivot_wider(
    names_from = LFA,
    names_prefix = "LFA ",
    values_from = n,
    values_fill = 0
  ) %>%
  janitor::adorn_totals("row")

ft <- tab %>%
  flextable() %>%
  theme_booktabs() %>%
  autofit()

# Save as an editable Word table
save_as_docx(
  "Table 1. Landings records by matching level" = ft,
  path = "Landings_Match_Table.docx"
)


biomass_check <- landings_at_length %>%
  filter(MatchLevel != "Unmatched") %>%
  group_by(ID, LFA, SYEAR, GridGrouping, Block) %>%
  summarise(
    Original_kg = first(Landings),
    Estimated_kg = sum(NumberAtLength * wt) / 1000,
    Difference = Estimated_kg - Original_kg,
    .groups = "drop"
  )

summary(biomass_check$Difference)###close to zero



total_landings_n <- landings_at_length %>%
  group_by(SYEAR, LFA) %>%
  summarise(
    TotalN = sum(NumberAtLength, na.rm = TRUE),
    TotalKg = sum(Landings[!duplicated(ID)], na.rm = TRUE),
    .groups = "drop"
  )

total_landings_n <- total_landings_n %>%
                    group_by(LFA) %>%
                    mutate(
                      scale_n = as.numeric(scale(TotalN)),
                      scale_w = as.numeric(scale(TotalKg))
                    ) %>%
                  ungroup()


ggplot(total_landings_n,aes(x=SYEAR))+
  geom_line(aes(y=scale_n,colour='Number'),lwd=1.25)+
  geom_line(aes(y=scale_w,colour='Weight'),lwd=1.25)+
  scale_colour_manual(name='Metric',values=c('Number' = 'red', 'Weight' = 'blue'))+
  facet_wrap(~LFA,scales='free_y')+labs(x='Fishing Season',y='Scaled Landings')+
  theme_test(base_size = 14)
save_ggplot(filename = 'C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/Documents/Figures/Fishery/Landings_wt_n.png')
