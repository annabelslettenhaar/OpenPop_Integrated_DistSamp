#' Extract Weather Data for Ptarmigan Transects
#'
#' This function processes ptarmigan transect data, samples points along transects,
#' retrieves weather data from the NVE GridTimeSeries API for a specified date range
#' and parameter, and calculates mean, standard deviation, and z-standardized values
#' for the chick-rearing period (24 June–15 July) per area and year.
#'
#' @param minYear Integer. The starting year for weather data extraction (e.g., 1990).
#' @param maxYear Integer. The ending year for weather data extraction (e.g., 2020).
#' @param areas string or vector of strings. Names of areas to extract
#' data for.
#' @param startday Integer. Julian day at which the relevant temperature period starts
#' @param endday Integer. Julian day at which the relevant temperature period ends
#'
#' @import purrr httr jsonlite
#' @export

wrangleData_Snow <- function(minYear, maxYear, 
                             areas, 
                             grid_df, 
                             startday, endday,
                             d_snow_raw) {
  
  
  minYear <- d_snow_raw$minYear
  maxYear <- d_snow_raw$maxYear
  df.snow <- d_snow_raw$df.snow_raw
  
  ## Select only the late winter/early spring period
  df.snow$julianday <- as.numeric(format(df.snow$Date,"%j"))
  snowdepth <- df.snow %>%
    filter(julianday >= startday, julianday <= endday)
  snowdepth$Year <- as.numeric(format(snowdepth$Date,"%Y"))
  
  ## Late winter snow depth summary dataframe
  ## Get average snow depth per grid cell and year
  snowdepth_summary <- snowdepth %>%
    group_by(grid_id, Year) %>%
    summarise(snow_mean = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    mutate(YearIdx = Year - minYear + 1)
  
  ## Setup array x, g, t for easy input in nimble
  areas <- areas
  N_areas <- length(areas)
  grid_count <- grid_df %>%
    dplyr::group_by(spatialUnit) %>%
    dplyr::summarise(count = n())
  N_grid <- grid_count$count
  N_years <- length(minYear:maxYear)
  snow_array <- array(0, dim = c(N_areas, max(N_grid), N_years))
  
  for(x in 1:N_areas){
    grid_area <- grid_df[grid_df$spatialUnit == areas[x], ]
    grid_area <- dplyr::arrange(grid_area, grid_id)
    N_grid_x <- nrow(grid_area)
    for(g in 1:N_grid_x){
      this_grid <- grid_area$grid_id[g]
      snow_sub <- snowdepth_summary[snowdepth_summary$grid_id == this_grid, ] 
      for(t in 1:N_years){
        if(t %in% snow_sub$YearIdx){
          snow_array[x,g,t] <- snow_sub$snow_mean[snow_sub$YearIdx == t]
        }
      }
    }
  }
  
  ## Long-term mean spring snow depth per grid
  mean_snow_array <- apply(snow_array, c(1,2), mean, na.rm = TRUE)
  
  ## Snow depth anomalies per year
  snow_anom_array <- array(NA, dim = dim(snow_array))
  
  for(x in 1:N_areas){
    for(g in 1:max(N_grid)){
      snow_anom_array[x,g,] <- snow_array[x,g,] - mean_snow_array[x,g]
    }
  }
  
  ## Standardizing snow depth (separately for mean and anomaly)
  mean_snow_mean <- mean(mean_snow_array, na.rm = TRUE)
  mean_snow_sd <- sd(mean_snow_array, na.rm = TRUE)
  mean_snow_std <- (mean_snow_array - mean_snow_mean) / mean_snow_sd
  
  anom_mean <- mean(snow_anom_array, na.rm = TRUE)
  anom_sd <- sd(snow_anom_array, na.rm = TRUE)
  snow_anom_std <- (snow_anom_array - anom_mean) / anom_sd
  
  return(
    list(
      MeanSD = mean_snow_std,
      SDAnom = snow_anom_std,
      N_grid = N_grid,
      areas = areas))
}
