
# source('/home/cooka@ENT/git/Framework33_34_41/3.STModel/CommercialB/multimodelCommercialB_coreArea.r')


require(tidyr)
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

aT = subset(aT,SOURCE %ni% c('MNR','Scallop Survey'))

sf_use_s2(FALSE) #needed for cropping
aT$X1000 <- st_coordinates(aT)[,1]
aT$Y1000 <- st_coordinates(aT)[,2]
aT <- st_crop( aT, xmin = 124, xmax = 665, ymin = 4540, ymax = 5094)
aT$LYEAR = aT$LYEAR+1 #to match syear	
survey = as_tibble(subset(aT,z>5 & !is.na(Legal_wt) & z<500 & LYEAR %in% 1999:2025))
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



i = which(survey$SOURCE=='Snow crab survey')
survey$lz = log(survey$z)

survey$IDS = "I"
or1 = as_tibble(survey)
#moving to blockCV for folds
surv_sf <- st_as_sf(survey, coords = c("X1000", "Y1000"), crs = 32620)
set.seed(3)
blo <- cv_spatial(surv_sf, k = 5, size = 50)
#cv_plot(blo, surv_sf)

or1$fold_id = blo$folds_ids
path=file.path('Model_outputs/models_Nov30')
dir.create(path,recursive = T)
#source(('C:/Users/cooka/Documents/git/Framework_LFA33_34_41/3.STModel/setupMultimodelTable.r'))
# source('/home/cooka@ENT/git/Framework33_34_41/3.STModel/setupMultimodelTable.r')
models = c('m2d','m3d','m4d')
notes <- c(
  "no mnr", 'no scallop', 'delta models',
  "run using block cv",
'1999-2025',
'delta gamma'
  )

writeLines(notes, "notes.txt")
################################################################################################################################
if('m1' %in% models){
  mod.label <- "m1" 
  m <- sdmTMB(
    data = or1,
    formula = Lobster ~ 0+SOURCE, 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  nbinom2(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE, 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  nbinom2(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m1 = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  mod.select <- ca
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}
if('m1d' %in% models){
  mod.label <- "m1d" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE, 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  delta_gamma(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE, 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  delta_gamma(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m1d = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  mod.select <- ca
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}


if('m2d' %in% models){
  mod.label <- "m2d" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor), 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  delta_gamma(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor), 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  delta_gamma(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m2d = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  mod.select <- bind_rows(mod.select,ca)
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}
if('m3d' %in% models){
  mod.label <- "m3d" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz), 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  delta_gamma(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz), 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  delta_gamma(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m3d = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  mod.select <- bind_rows(mod.select,ca)
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}
if('m4d' %in% models){
  mod.label <- "m4d" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz)+s(DYEAR,bs='cc'), 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  delta_gamma(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz)+s(DYEAR,bs='cc'), 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  delta_gamma(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m4d = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  mod.select <- bind_rows(mod.select,ca)
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}


if('m2' %in% models){
  mod.label <- "m2" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE, 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  tweedie(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE, 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  tweedie(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m2 = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  mod.select <- bind_rows(mod.select,ca)
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}

if('m3' %in% models){
  mod.label <- "m3" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor), 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  nbinom2(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor), 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  nbinom2(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m3 = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  mod.select <- bind_rows(mod.select,ca)
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}

if('m4' %in% models){
  mod.label <- "m4" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor), 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  tweedie(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor), 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  tweedie(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m4 = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  mod.select <- bind_rows(mod.select,ca)
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}

if('m5' %in% models){
  mod.label <- "m5" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz), 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  nbinom2(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz), 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  nbinom2(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m5 = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  mod.select <- bind_rows(mod.select,ca)
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}

if('m6' %in% models){
  mod.label <- "m6" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz), 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  tweedie(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz), 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  tweedie(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m6 = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}

if('m7' %in% models){
  mod.label <- "m7" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz)+s(DYEAR,bs='cc'), 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  nbinom2(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
    m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz)+s(DYEAR,bs='cc'), 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  nbinom2(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m7 = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  mod.select <- bind_rows(mod.select,ca)
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}

if('m8' %in% models){
  mod.label <- "m8" 
  m <- sdmTMB(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz)+s(DYEAR,bs='cc'), 
    offset = or1$of,
    mesh = bspde,
    spatial = "on",
    family =  tweedie(),
    time = "LYEAR",
    spatiotemporal = "ar1"
  )
  
  m_cv <- sdmTMB_cv(
    data = or1,
    formula = Legal_wt ~ 0+SOURCE+s(Glor)+s(lz)+s(DYEAR,bs='cc'), 
    offset = 'of',
    mesh = bspde,
    spatial = "on",
    family =  tweedie(),
    time = "LYEAR",
    spatiotemporal = "ar1",
    fold_ids='fold_id',
    k_folds = 5
  )
  m8 = m
  ca <-sdmTMB_cv_stats(response_var = 'Legal_wt',offset_var = 'of')
  saveRDS(m,file=file.path(path,paste0('totLegal_wt_',mod.label,'.rds')))
  saveRDS(mod.select,file=file.path(path,'totLegal_wt_model_selection.rds'))
}
