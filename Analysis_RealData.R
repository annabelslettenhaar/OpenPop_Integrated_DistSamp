library(tidyverse)
library(sf)
library(terra)
library(parallel)
library(nimble)

# SETUP #
#-------#

## Set seed
mySeed <- 32
set.seed(mySeed)

## Set number of chains
nchains <- 2

## Source all functions in "R" folder
sourceDir <- function(path, trace = TRUE, ...) {
  for (nm in list.files(path, pattern = "[.][RrSsQq]$")) {
    if(trace) cat(nm,":")
    source(file.path(path, nm), ...)
    if(trace) cat("\n")
  }
}
sourceDir('R')


## Set and store switches/toggles 

# (Re-)downloading data
# downloadData <- FALSE
downloadData <- TRUE

# Aggregation to area level
areaAggregation <- TRUE 

# Recruitment per adult or per adult female
R_perF <- FALSE

# Drop observations of juveniles with no adults present
R_parent_drop0 <- TRUE

# Aggregation level for reproduction data
# NOTE: if this is not defined, will default to group level
sumR.Level <- "line" # Summing at the group level now that the spatial structure is grid-based

# Time variation in survival
survVarT <- TRUE

# Rodent covariate on reproduction
fitRodentCov <- TRUE

# Other covariates
fitMeanTemp <- TRUE
fitTempAnom <- TRUE
fitPCA1 <- TRUE
fitPCA2 <- TRUE
# Add more if more arrive

# Test run or not
testRun <- TRUE

# Run MCMC in parallel
parallelMCMC <- FALSE

# Include only sampled grid cells
gridOnlyTransects <- TRUE

# DOWNLOAD/FETCH DATA #
#---------------------#

if(downloadData){
  #Rype_arkiv <- downloadLN(datasets = "Fjellstyrene", versions = 1.6, save = TRUE)
  Rype_arkiv <- downloadLN(datasets = c("Fjellstyrene", "Statskog", "FeFo"), versions = c(1.7, 1.8, 1.12), save = TRUE)
}else{
  stop("downloadData = FALSE not supported yet. There is an issue with encoding when using LivingNorwayR::initializeDwCArchive() that needs to be resolved first.")
  #Rype_arkiv <- initializeDwCArchive("data/Rype_arkiv.zip")
}


# WRANGLE LINE TRANSECT DATA #
#----------------------------#

## Set localities/areas and time period of interest
localities <- listLocations()
# areas <- listAreas()
areas <- listAreas()[c(5, 17, 34)]
# areas <- listAreas()[c(5, 12, 13, 15, 20, 23, 27, 34, 37, 39)]
minYear <- 2013
maxYear <- 2018

## List duplicate transects to remove
duplTransects <- listDuplTransects()

## Extract transect and observational data from DwC archive
LT_data <- wrangleData_LineTrans(DwC_archive_list = Rype_arkiv, 
                                 duplTransects = duplTransects,
                                 #localities = localities,
                                 areas = areas,
                                 areaAggregation = areaAggregation,
                                 minYear = minYear, maxYear = maxYear)

# Check whether spatial object succeeded
library(mapview)
mapview(LT_data$d_spatial,
        zcol = "verbatimLocality")

# # Spatial structure V1 #
# #----------------------#
# 
# ## No grid yet, only transects and their coordinates, implementing a spatial spline
# ## Eventually this will be replaced with a function rather than the raw code to keep it clean
# 
# # Project transects to another spatial unit (UTM instead of WGS84)
# # We do this so we can eventually measure grid cells in meters easily
# d_spatial_utm <- st_transform(LT_data$d_spatial, 25833)
# 
# # Define transect centroids as the 'knots' for the spatial field
# d_spatial_utm <- d_spatial_utm %>%
#   select(locationID) %>%
#   distinct()
# 
# tran_centroids <- st_centroid(d_spatial_utm)
# coords <- st_coordinates(tran_centroids)
# tran_centroids$x <- coords[,1]
# tran_centroids$y <- coords[,2]
# 
# basis_df <- st_drop_geometry(tran_centroids)
# basis_df %>%
#   arrange(locationID)
# 
# # run smoothCon to create the spatial spline structure
# library(mgcv)
# sm <- smoothCon(
#   s(x, y, bs = "tp", k = 50),
#   data = basis_df,
#   absorb.cons = TRUE
# )
# 
# # Extract relevant structure data as input for nimble later
# X <- sm[[1]]$X # matrix dimensions
# K <- ncol(X)


# SET UP SPATIAL GRID #
#---------------------#

d_grid <- setupGrid(d_trans = LT_data$d_trans,
                    d_spatial = LT_data$d_spatial,
                    d_obs_spatial = LT_data$d_obs_spatial,
                    areaAggregation = areaAggregation,
                    gridOnlyTransects = gridOnlyTransects,
                    grid_cell_size = 5000)


# WRANGLE COVARIATES #
#---------------------#

## Spring temperature
# d_temp_raw <- downloadData_Temp(minYear = minYear,
#                                 maxYear = maxYear,
#                                 grid_poly = d_grid$grid_poly)
# 
# saveRDS(d_temp_raw, file = "data/d_temp_raw_comparison")

d_temp <- wrangleData_Temp(minYear = minYear,
                           maxYear = maxYear,
                           areas = areas,
                           grid_df = d_grid$grid_df,
                           startday_ST = 121, endday_ST = 153,
                           startday_GDD = 91, endday_GDD = 304,
                           GDD_base = 0,
                           # d_temp_raw = d_temp_raw
                           d_temp_raw = readRDS("data/d_temp_raw")
                           )

## Snow depth

# d_snow_raw <- downloadData_SnowDepth(minYear = minYear,
#                                 maxYear = maxYear,
#                                 grid_poly = d_grid$grid_poly)
# 
# saveRDS(d_snow_raw, file = "data/d_snow_raw")

d_snow <- wrangleData_Snow(minYear = minYear,
                           maxYear = maxYear,
                           areas = areas,
                           grid_df = d_grid$grid_df,
                           startday = 60, endday = 121,
                           # d_temp_raw = d_temp_raw
                           d_snow_raw = readRDS("data/d_snow_raw")
)


## Rodents
d_rodent <- wrangleData_Rodent(duplTransects = duplTransects,
                               #localities = localities,
                               areas = areas,
                               areaAggregation = areaAggregation,
                               minYear = minYear, maxYear = maxYear)

## PCA habitat covariates

## PCA covariates from Bakkestuen et al. 2008
## Maps owned by NINA, shared by Lasse

d_pca <- wrangleData_PCACov(d_grid = d_grid,
                            pca_path = "data/PCA_maps",
                            areas = areas)

# ## test for correlations
# 
# cor.test(d_pca$PCA1, d_pca$PCA2)
# # cor.test(map_all$PCA1, map_all$PCA2)
# vif <- 1 / (1 - cor(d_pca$PCA1, d_pca$PCA2)^2)


# PREPARE INPUT DATA FOR INTEGRATED MODEL #
#-----------------------------------------#

## Reformat data into vector/array list for analysis with Nimble
input_data <- prepareInputData(d_trans = LT_data$d_trans, 
                               d_obs = LT_data$d_obs,
                               d_rodent = d_rodent,
                               d_pca = d_pca,
                               #localities = localities, 
                               areas = areas,
                               areaAggregation = areaAggregation,
                               excl_neverObs = TRUE,
                               R_perF = R_perF,
                               R_parent_drop0 = R_parent_drop0,
                               sumR.Level = "line",
                               dataVSconstants = TRUE,
                               save = TRUE,
                               grid_df = d_grid$grid_df,
                               transect_grid_lookup = d_grid$transect_grid_lookup,
                               obs_segment_lookup = d_grid$obs_segment_lookup
                               # grid_area_lookup = d_grid$grid_area_lookup
                               # basis_df = basis_df
                               )


# MODEL SETUP #
#-------------#

## Write model code
modelCode <- writeModelCode_grid(survVarT = survVarT)

## Expand seeds for simulating initial values
MCMC.seeds <- expandSeed_MCMC(seed = mySeed, 
                              nchains = nchains)

## Setup for model using nimbleDistance::dHN
model_setup <- setupModel(modelCode = modelCode,
                          R_perF = R_perF,
                          survVarT = survVarT, 
                          fitRodentCov = fitRodentCov,
                          nim.data = input_data$nim.data,
                          nim.constants = input_data$nim.constants,
                          testRun = testRun, 
                          nchains = 2,
                          initVals.seed = MCMC.seeds,
                          # niter = 200000,
                          niter = 20000,
                          # nthin = 30,
                          nthin = 10,
                          # nburn = 111000,
                          nburn = 10000)


# MODEL (TEST) RUN #
#------------------#

if(!parallelMCMC){
  t.start <- Sys.time()
  IDSM.out <- nimbleMCMC(code = model_setup$modelCode,
                         data = input_data$nim.data, 
                         constants = input_data$nim.constants,
                         inits = model_setup$initVals, 
                         monitors = model_setup$modelParams,
                         nchains = model_setup$mcmcParams$nchains, 
                         niter = model_setup$mcmcParams$niter, 
                         nburnin = model_setup$mcmcParams$nburn, 
                         thin = model_setup$mcmcParams$nthin, 
                         samplesAsCodaMCMC = TRUE, 
                         setSeed = MCMC.seeds)
  Sys.time() - t.start
  

}else{
  
  ## Add toggles to constants
  input_data$nim.constants$fitRodentCov <- fitRodentCov
  input_data$nim.constants$survVarT <- survVarT
  input_data$nim.constants$R_perF <- R_perF
  
  ## Set up cluster
  this_cluster <- makeCluster(model_setup$mcmcParams$nchains)
  #clusterEvalQ(this_cluster, library(nimble))
  #clusterEvalQ(this_cluster, library(nimbleDistance))
  
  ## Collect chain-specific information
  per_chain_info <- vector("list", model_setup$mcmcParams$nchains)
  for(i in 1:model_setup$mcmcParams$nchains){
    per_chain_info[[i]] <- list(mySeed = MCMC.seeds[i],
                                inits = model_setup$initVals[[i]])
  }
  
  ## Run chains in parallel
  t.start <- Sys.time()
  IDSM.out <- parLapply(cl = this_cluster,
                            X = per_chain_info,
                            fun = runMCMC_allcode,
                            model_setup = model_setup,
                            input_data = input_data)
  
  Sys.time() - t.start
  
  
  stopCluster(this_cluster)
  
}

saveRDS(IDSM.out, file = "ModelComparison17-11_climhabROD.rds")

# Quick check whether the spline is doing something: 
samples <- as.matrix(IDSM.out)

spatial_mean <- colMeans(
  samples[, grep("spatial.D1", colnames(samples))]
)

hist(spatial_mean,
     breaks = 20,
     main = "Posterior mean spatial effects")




# TIDY UP POSTERIOR SAMPLES #
#---------------------------#

IDSM.out.tidy <- tidySamples(IDSM.out = IDSM.out, 
                             save = FALSE,
                             fileName = "rypeIDSM_dHN_multiArea_realData_allAreas_tidy.rds")



# MAKE POSTERIOR SUMMARIES PER AREA #
#-----------------------------------#

PostSum.list <- summarisePost_areas(mcmc.out = IDSM.out.tidy, 
                                    N_areas = input_data$nim.constant$N_areas, 
                                    area_names = input_data$nim.constant$area_names, 
                                    N_sites = input_data$nim.constant$N_sites, 
                                    min_years = input_data$nim.constant$min_years, 
                                    max_years = input_data$nim.constant$max_years, 
                                    minYear = minYear, maxYear = maxYear,
                                    fitRodentCov = fitRodentCov,
                                    save = TRUE)


# OPTIONAL: MCMC TRACE PLOTS #
#----------------------------#

plotMCMCTraces(mcmc.out = IDSM.out.tidy,
               fitRodentCov = fitRodentCov,
               survVarT = survVarT)


# OPTIONAL: TIME SERIES PLOTS #
#-----------------------------#

plotTimeSeries(mcmc.out = IDSM.out.tidy, 
               N_areas = input_data$nim.constant$N_areas, 
               area_names = input_data$nim.constant$area_names, 
               N_sites = input_data$nim.constant$N_sites, 
               min_years = input_data$nim.constant$min_years, 
               max_years = input_data$nim.constant$max_years, 
               minYear = minYear, maxYear = maxYear,
               VitalRates = TRUE, DetectParams = TRUE, Densities = TRUE)


# OPTIONAL: PLOT VITAL RATE POSTERIORS #
#--------------------------------------#

plotPosteriorDens_VR(mcmc.out = IDSM.out.tidy,
                     N_areas = input_data$nim.constant$N_areas, 
                     area_names = input_data$nim.constant$area_names, 
                     N_years = input_data$nim.constant$N_years,
                     minYear = minYear,
                     survAreaIdx = input_data$nim.constants$SurvAreaIdx,
                     survVarT = survVarT,
                     fitRodentCov = fitRodentCov) 


# OPTIONAL: PLOT COVARIATE PREDICTIONS #
#--------------------------------------#

if(fitRodentCov){
  plotCovPrediction(mcmc.out = IDSM.out.tidy,
                    effectParam = "betaR.R",
                    covName = "Rodent occupancy",
                    minCov = 0, 
                    maxCov = 1,
                    meanCov = d_rodent$meanCov,
                    sdCov = d_rodent$sdCov,
                    covData = d_rodent$rodentAvg,
                    N_areas = input_data$nim.constant$N_areas, 
                    area_names = input_data$nim.constant$area_names,
                    fitRodentCov = fitRodentCov)
}


# OPTIONAL: CHECK WITHIN-AREA DENSITY DEPENDENCE #
#------------------------------------------------#

checkDD(mcmc.out = IDSM.out.tidy, 
        N_areas = input_data$nim.constant$N_areas, 
        area_names = input_data$nim.constant$area_names, 
        N_sites = input_data$nim.constant$N_sites, 
        min_years = input_data$nim.constant$min_years, 
        max_years = input_data$nim.constant$max_years)


# OPTIONAL: CHECK VITAL RATE SAMPLING CORRELATIONS #
#--------------------------------------------------#

checkVRcorrs(mcmc.out = IDSM.out.tidy, 
             N_areas = input_data$nim.constant$N_areas, 
             area_names = input_data$nim.constant$area_names, 
             area_coord = LT_data$d_coord,
             min_years = input_data$nim.constant$min_years, 
             max_years = input_data$nim.constant$max_years)


# OPTIONAL: CALCULATE AND PLOT VARIANCE DECOMPOSITION #
#-----------------------------------------------------#

plotVarDecomposition(mcmc.out = IDSM.out.tidy, 
                     N_areas = input_data$nim.constants$N_areas, 
                     N_years = input_data$nim.constants$N_years, 
                     fitRodentCov = fitRodentCov, 
                     RodentOcc_data = input_data$nim.data$RodentOcc,
                     saveResults = TRUE)
  

# OPTIONAL: MAP PLOTS #
#---------------------#

## Make map of Norwegian municipalities ("fylke")
NorwayMunic.map <- setupMap_NorwayMunic(shp.path = "data/norway_municipalities/norway_municipalities.shp",
                                        d_trans = LT_data$d_trans,
                                        areas = areas, areaAggregation = areaAggregation)

## Plot population growth rate, density, and vital rates on map
plotMaps(PostSum.list = PostSum.list, 
         mapNM = NorwayMunic.map,
         minYear = minYear, maxYear = maxYear,
         fitRodentCov = fitRodentCov)


# OPTIONAL: LATITUDE PATTERN PLOTS #
#----------------------------------#

plotLatitude(PostSum.list = PostSum.list, 
             area_coord = LT_data$d_coord,
             minYear = minYear, maxYear = maxYear,
             fitRodentCov = fitRodentCov)


# OPTIONAL: GENERATION TIME #
#---------------------------#

GT_estimates <- extract_GenTime(mcmc.out = IDSM.out.tidy, 
                                N_areas = input_data$nim.constants$N_areas, 
                                area_names = input_data$nim.constant$area_names, 
                                area_coord = LT_data$d_coord,
                                mapNM = NorwayMunic.map,
                                save = TRUE)


# OPTIONAL: MODEL COMPARISON (PLOTS) #
#------------------------------------#

plotModelComparison(modelPaths = c("rypeIDSM_dHN_multiArea_realData_allAreas_tidy.rds",
                                   "rypeIDSM_dHN_multiArea_realData_allAreas_tidy_noTelemetry.rds"), 
                    modelChars = c("Including telemetry",
                                   "Without telemetry"), 
                    N_areas = input_data$nim.constants$N_areas, 
                    area_names = areas, 
                    N_sites = input_data$nim.constants$N_sites, 
                    N_years = input_data$nim.constants$N_years, 
                    minYear = minYear, 
                    maxYear = maxYear, 
                    max_years = input_data$nim.constants$max_years, 
                    survAreaIdx = input_data$nim.constants$SurvAreaIdx, 
                    plotPath = "Plots/Comp_noTelemetry", 
                    returnData = FALSE)
