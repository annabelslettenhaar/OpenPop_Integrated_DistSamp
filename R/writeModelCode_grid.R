#' Write integrated distance sampling model code
#'
#' @param survVarT logical. If TRUE, writes code for a model including random
#' year variation in survival probability. If FALSE, assumed constant survival
#' probability across time.
#' @return an R call object specifying the model structure for integrated 
#' distance sampling model. 
#' @export
#'
#' @examples

writeModelCode_grid <- function(survVarT, telemetryData){
  
  IDSM.code <- nimble::nimbleCode({
    
    # N_areas = number of areas
    # N_sites[x] = number of sites in area x
    # N_grid[x] = number of grid cells in area x
    # N_ageC = number of age classes
    # N_years = number of years
    # N_sumR_obs[x] = number of data points in juvenile:adult ratio counts
    
    # N_exp[x, a, j, t] = Number of age class a individuals in site j of area x in year t
    # Density[x, a, j, t] = Density of age class a individuals in site j of area x in year t
    # Density[x, a, g, t] = Density of age class a individuals in grid-cell g of area x in year t
    # L[x, j, t] = length of transect line in site j of area x in year t
    # X_grid[x, g, k] = Value of spline basis function k at grid cell g in area x
    # W = truncation distance for line transect surveys
    
    # Mu.D1[x] = average initial density in area x
    
    # S[x, t] = annual survival from year t to t+1 in area x
    # S[x, g, t] = annual survival from year t to t+1 in grid cell g of area x
    # R_year[x, t] = recruitment rate in year t in area x
    # R_year[x, g, t] = recruitment rate in year t in grid cell g of area x
    # p[x, t] = average distance sampling detection rate in area x in year t
    # sigma[x, t] = average distance sampling detection decay rate in area x in year t
    
    # eps.D1[x, j] = random site effect on initial density area x (site j)
    # eps.D1[x, g] = random grid effect on initial density area x (grid-cell g)
    
    # spatial.D1[x, g] = smooth spatial effect on initial density for grid cell g in area x
    
    
    
    ####################
    # POPULATION MODEL #
    ####################
    
    for(x in 1:N_areas){
      
      #-----------------------------------------#
      # Initial population size/density (t = 1) #
      #-----------------------------------------#
      
      # for (g in 1:max(N_grid)){ 
      #   
      #   # Constructing the spatial effect at grid cell level
      #   spatial.D1[x, g] <- inprod(X_grid[x, g, 1:K], beta.D1[1:K]) # estimating betas for each grid cell and spline basis function
      # }
      
      # for (j in 1:N_sites[x]){
      for (g in 1:N_grid[x]){
          
        ## Adult densities
        # Density[x, 2, j, 1] <- exp(log(Mu.D1[x]) + eps.D1[x, j])
        # Density[x, 2, j, 1] <- exp(log(Mu.D1[x]) + spatial.D1[x, transect_grid[x,j]] + eps.D1[x, j])
        # Density[x, 2, g, 1] <- exp(log(Mu.D1[x]) + eps.D1[x, g])
        Density[x, 2, g, 1] <- exp(log(Mu.D1[x]) + 
                                     PCA1_on * betaPCA1 * PCA1[x, g] + 
                                     PCA2_on * betaPCA2 * PCA2[x, g] + 
                                     eps.D1[x, g])
        
        ## Juvenile densities
        # if(R_perF){
        #   Density[x, 1, j, 1] <- (Density[x, 2, j, 1]/2)*R_year[x, 1] 
        # }else{
        #   Density[x, 1, j, 1] <- Density[x, 2, j, 1]*R_year[x, 1]
        # }
        
        # if(R_perF){
        #   Density[x, 1, g, 1] <- (Density[x, 2, g, 1]/2)*R_year[x, 1] 
        # }else{
        #   Density[x, 1, g, 1] <- Density[x, 2, g, 1]*R_year[x, 1]
        # }
        
        if(R_perF){
          Density[x, 1, g, 1] <- (Density[x, 2, g, 1]/2)*R_year[x, g, 1] 
        }else{
          Density[x, 1, g, 1] <- Density[x, 2, g, 1]*R_year[x, g, 1]
        }
      
        ## Adult and juvenile numbers
        # N_exp[x, 1:N_ageC, j, 1] <- Density[x, 1:N_ageC, j, 1]*L[x, j, 1]*W*2      
      }
      
      # for (j in 1:N_sites[x]){
      #   N_exp[x, 1:N_ageC, j, 1] <- Density[x, 1:N_ageC, transect_grid[x, j], 1]*L[x, j, 1]*W*2
      # }
      
      for (s in 1:N_segments[x]){
        N_exp_segment[x, 1:N_ageC, s, 1] <- Density[x, 1:N_ageC, segment_grid[x, s], 1]*L_segment[x, s, 1]*W*2
      }
      
      #-------------------------------#
      # Population dynamics for t > 1 #
      #-------------------------------#
      
      # for(j in 1:N_sites[x]){
      #   for(t in 2:N_years){
      for (t in 2:N_years){
        
        for(g in 1:N_grid[x]){
          
          ## Adult densities
          # Density[x, 2, j, t] <- sum(Density[x, 1:N_ageC, j, t-1])*S[x, t-1] # The original version
          # Density[x, 2, g, t] <- sum(Density[x, 1:N_ageC, g, t-1])*S[x, t-1] # The grid-level version
          Density[x, 2, g, t] <- sum(Density[x, 1:N_ageC, g, t-1])*S[x, g, t-1] # The grid-level version with grid-level survival
          
          
          ## Juvenile densities
          # if(R_perF){
          #   Density[x, 1, j, t] <- (Density[x, 2, j, t]/2)*R_year[x, t] 
          # }else{
          #   Density[x, 1, j, t] <- Density[x, 2, j, t]*R_year[x, t]
          # }
          # if(R_perF){
          #   Density[x, 1, g, t] <- (Density[x, 2, g, t]/2)*R_year[x, t] 
          # }else{
          #   Density[x, 1, g, t] <- Density[x, 2, g, t]*R_year[x, t]
          # }
          if(R_perF){
            Density[x, 1, g, t] <- (Density[x, 2, g, t]/2)*R_year[x, g, t] 
          }else{
            Density[x, 1, g, t] <- Density[x, 2, g, t]*R_year[x, g, t]
          }
          
          ## Adult and juvenile numbers
          # N_exp[x, 1:N_ageC, j, t] <- Density[x, 1:N_ageC, j, t]*L[x, j, t]*W*2
          
        } # g
        
        # for(j in 1:N_sites[x]){
        #   
        #   N_exp[x, 1:N_ageC, j, t] <- Density[x, 1:N_ageC, transect_grid[x, j], t]*L[x, j, t]*W*2
        #   
        #   } # j
        
        for(s in 1:N_segments[x]){
          
          N_exp_segment[x, 1:N_ageC, s, t] <- Density[x, 1:N_ageC, segment_grid[x, s], t]*L_segment[x, s, t]*W*2
          
        } # j
        
      } # t
      
      
      
      #--------------------#
      # Derived parameters #
      #--------------------#
      
      ## Area- and year-specific total densities
      for (t in 1:N_years){
        # N_tot_exp[x, t] <- sum(N_exp[x, 1, 1:N_sites[x], t] + N_exp[x, 2, 1:N_sites[x], t])
         N_tot_exp[x, t] <- sum(N_exp_segment[x, 1, 1:N_segments[x], t] + N_exp_segment[x, 2, 1:N_segments[x], t]) ## Segment version
      }
    
      ## Area-, year-, and age-class specific density (for monitoring)
      for(a in 1:N_ageC){
        for(t in 1:N_years){
          # meanDens[x, a, t] <- mean(Density[x, a, 1:N_sites[x], t])
          meanDens[x, a, t] <- mean(Density[x, a, 1:N_grid[x], t])
        } # t
      } # a
    } # x
    
    
    ####################
    # DATA LIKELIHOODS #
    ####################
    
    for(x in 1:N_areas){
      
      # ## Age-specific line transect counts
      # # N_a_line_year[x, a, j, t] = number of age class a individuals detected in site j of area x in year t
      # for(j in 1:N_sites[x]){
      #   for(t in 1:N_years){
      #     for(a in 1:N_ageC){
      #       
      #       N_a_line_year[x, a, j, t] ~ dpois(p[x, t]*N_exp[x, a, j, t])
      #     }
      #   }
      # }
      
      ## Age-specific line transect segment counts
      # N_a_segment_year[x, a, s, t] = number of age class a individuals detected in segment s of area x in year t
      for(s in 1:N_segments[x]){
        for(t in 1:N_years){
          for(a in 1:N_ageC){
            
            N_a_segment_year[x, a, s, t] ~ dpois(p[x, t]*N_exp_segment[x, a, s, t])
          }
        }
      }
      
      
      
      ## Juvenile:adult ratios from line transect observations
      # N_sumR_obs[x] = number of observations in juvenile:adult count data in area x
      # sumR_obs[x, i] = i'th entry in juvenile count data for area x
      # sumAd_obs[x, i] = i'th entry in adult count data for area x

      # for (i in 1:N_sumR_obs[x]){
      #   
      #   sumR_obs[x, i] ~ dpois(R_year[x, sumR_obs_year[x, i]]*sumAd_obs[x, i])
      # }
      
      for (i in 1:N_sumR_obs[x]){
        
        sumR_obs[x, i] ~ dpois(R_year[x, sumR_obs_grid[x, i], sumR_obs_year[x, i]]*sumAd_obs[x, i])
      } #Because now recruitment is R[x, g, t] rather than R[x, t]
      
      
      
      
      ## Line transect observation distances (likelihood using nimbleDistance::dHN)
      # N_obs[x] = number of observations in detection distance data in area x
      # y[x, i] = i'th entry in detection distance data for area x
      for (i in 1:N_obs[x]){ 
        
        y[x, i] ~ dHN(sigma = sigma[x, Year_obs[x, i]], Xmax = W, point = 0)
      }
    } # x
    
    
    ################################
    # PARAMETER MODELS/CONSTRAINTS #
    ################################
    
    for(x in 1:N_areas){
      
      ## Distance sampling detection parameters
      
      for(t in 1:N_years){
        
        # Detection decay
        log(sigma[x, t]) <- mu.dd[x] + epsT.dd[t] + epsR.dd[x, t]
        sigma2[x, t] <- sigma[x, t] * sigma[x, t]
        
        # Effective strip width
        esw[x, t] <- sqrt(pi * sigma2[x, t] / 2) 
        
        # Average detection rate 
        p[x, t] <- min(esw[x, t], W) / W
      }
      
      
      
      ## Annual recruitment rates
      
      # if(fitRodentCov){
      #   R_year[x, 1:N_years] <- exp(log(Mu.R[x]) + betaR.R[x]*RodentOcc[x, 1:N_years] + epsT.R[1:N_years] + epsR.R[x, 1:N_years])
      # }else{
      #   R_year[x, 1:N_years] <- exp(log(Mu.R[x]) + epsT.R[1:N_years] + epsR.R[x, 1:N_years])
      # }
      
      
    
      ## Annual survival probabilities
      
      logit(Mu.S[x]) <- mu.S[x]
      
      # Original version
      # if(survVarT){
      #   logit(S[x, 1:(N_years-1)]) <- logit(Mu.S[x]) + epsT.S[1:(N_years-1)] + epsR.S[x, 1:(N_years-1)]
      # }else{
      #   S[x, 1:(N_years-1)] <- Mu.S[x]
      # }
      
      # Grid-level survival rates
      for (g in 1:N_grid[x]){
          if(survVarT){
            # logit(S[x, g, 1:(N_years-1)]) <- logit(Mu.S[x]) + epsT.S[1:(N_years-1)] + epsR.S[x, 1:(N_years-1)]
            logit(S[x, g, 1:(N_years-1)]) <- logit(Mu.S[x]) + 
              betaMGDD * MeanGDD[x, g] + betaGDDA * GDDAnom[x, g, 1:(N_years-1)] +
              betaMSD * MeanSD[x, g] + betaSDA * SDAnom[x, g, 2:N_years] +
              epsT.S[1:(N_years-1)] + 
              # epsR.S[x, 1:(N_years-1)]
              epsG.S[x, g]
          }else{
            S[x, g, 1:(N_years-1)] <- Mu.S[x]
          }

      } # g
      
    } # x
    
    
    ## Annual recruitment rates
    
    for(x in 1:N_areas){
      
      for (g in 1:N_grid[x]){
        
        # for (t in 1:N_years){ 
        
        if(fitRodentCov){
          R_year[x, g, 1:N_years] <- exp(log(Mu.R[x]) + 
                                           # betaR.R[x]*RodentOcc[x, g, 1:N_years] + 
                                           betaR.R[x]*RodentOcc[x, 1:N_years] +
                                           MTemp_on * betaMTemp * MeanTemp[x, g] +
                                           TempA_on * betaTempA * TempAnom[x, g, 1:N_years] +
                                           epsT.R[1:N_years] + 
                                           # epsR.R[x, 1:N_years])
                                           epsG.R[x, g])
        }else{
          R_year[x, g, 1:N_years] <- exp(log(Mu.R[x]) + 
                                           MTemp_on * betaMTemp * MeanTemp[x, g] +
                                           TempA_on * betaTempA * TempAnom[x, g, 1:N_years] +
                                           epsT.R[1:N_years] + 
                                           # epsR.R[x, 1:N_years])
                                           epsG.R[x, g])
        }
          
        # } 
        
      }
      
    }
    
    
    ###########
    # PRIORS  #
    ###########
    
    #-----------------------#
    # Intercepts / averages #
    #-----------------------#
    
    h.Mu.R  ~ dunif(0, 20) # Recruitment
    h.Mu.S ~ dunif(0, 1) # Survival
    h.mu.dd ~ dunif(-10, 100) # Detection
    
    for(x in 1:N_areas){
      
      ## Initial density
      Mu.D1[x] ~ dunif(0, 10)
      
      ## Recruitment
      epsA.R[x]  ~ dnorm(0, sd = h.sigma.R)
      log(Mu.R[x]) <- log(h.Mu.R) + epsA.R[x]
      
      ## Survival
      epsA.S[x]  ~ dnorm(0, sd = h.sigma.S)
      mu.S[x] <- logit(h.Mu.S) + epsA.S[x]
      
      ## Detection
      epsA.dd[x] ~ dnorm(0, sd = h.sigma.dd)
      mu.dd[x] <- h.mu.dd + epsA.dd[x]
    }
    
    # #----------------#
    # # Spatial spline #
    # #----------------#
    # 
    # sigma.beta.D1 ~ dunif(0, 10)
    # 
    # for(k in 1:K){
    #   
    #   beta.D1[k] ~ dnorm(0, sd = sigma.beta.D1)
    # }
    # 
    
    #----------------#
    # Random effects #
    #----------------#
    
    ## Standard deviations
    
    # Recruitment
    h.sigma.R ~ dunif(0, 5)    
    sigmaT.R ~ dunif(0, 5)
    # sigmaR.R ~ dunif(0, 5)
    sigmaG.R ~ dunif(0, 5)
    
    # Survival 
    h.sigma.S ~ dunif(0, 5)
    
    if(survVarT){
      sigmaT.S ~ dunif(0, 5)
      # sigmaR.S ~ dunif(0, 5)
      sigmaG.S ~ dunif(0, 5)
    }
    
    # Detection
    h.sigma.dd ~ dunif(0, 5)
    sigmaT.dd ~ dunif(0, 20)
    sigmaR.dd ~ dunif(0, 20)
    
    # Initial density
    for(x in 1:N_areas){
      sigma.D[x] ~ dunif(0, 20)
    }
    
    
    ## Random effect levels
    
    # Shared year variation
    for(t in 1:N_years){
      
      epsT.R[t] ~ dnorm(0, sd = sigmaT.R) # Recruitment
      epsT.dd[t] ~ dnorm(0, sd = sigmaT.dd) # Detection
    }
    
    for(t in 1:(N_years-1)){
      
      if(survVarT){
        epsT.S[t] ~ dnorm(0, sd = sigmaT.S) # Survival
      }
    }
    
    # Residual variation
    for(x in 1:N_areas){
      for (t in 1:N_years){
        
        # epsR.R[x, t] ~ dnorm(0, sd = sigmaR.R) # Now below at grid cell variation
        epsR.dd[x, t] ~ dnorm(0, sd = sigmaR.dd)
      }
    }
    
    # for(x in 1:N_areas){
    #   for (t in 1:(N_years-1)){
    #     
    #     if(survVarT){
    #       epsR.S[x, t] ~ dnorm(0, sd = sigmaR.S)
    #     }
    #   }
    # }
    
    # # Site/transect variation
    # for(x in 1:N_areas){
    #   for(j in 1:N_sites[x]){
    #     eps.D1[x, j] ~ dnorm(0, sd = sigma.D[x])
    #   }
    # }
    
    # Grid cell variation
    for(x in 1:N_areas){
      for(g in 1:N_grid[x]){
        eps.D1[x, g] ~ dnorm(0, sd = sigma.D[x])
        epsG.R[x, g] ~ dnorm(0, sd = sigmaG.R)
        
        if(survVarT){
          epsG.S[x, g] ~ dnorm(0, sd = sigmaG.S)
        }
      }
    }
    
    #-------------------#
    # Covariate effects #
    #-------------------#
    
    ## Rodent effect on reproduction
    if(fitRodentCov){
      
      h.Mu.betaR.R ~ dunif(-5, 5)
      h.sigma.betaR.R ~ dunif(0, 5)
      
      for(x in 1:N_areas){
        epsA.betaR.R[x] ~ dnorm(0, sd = h.sigma.betaR.R)
        betaR.R[x] <- h.Mu.betaR.R + epsA.betaR.R[x]
      }
    }
    
    ## Spring temperature on recruitment
    betaMTemp ~ dunif(-5, 5) # mean temperature per grid cell (spatial effect)
    betaTempA ~ dunif(-5, 5) # temperature anomaly per year (temporal effect)
    
    ## GDD on survival
    betaMGDD ~ dunif(-5, 5)
    betaGDDA ~ dunif(-5, 5)
    
    ## Snow depth on survival
    betaMSD ~ dunif(-5, 5)
    betaSDA ~ dunif(-5, 5)
    
    ## PCA habitat descriptors
    betaPCA1 ~ dunif(-2, 2)
    betaPCA2 ~ dunif(-2, 2)
    
    #------------------#
    # Other parameters #
    #------------------#
    
    pi <- 3.141593
    
    
    ###############################
    # COVARIATE IMPUTATION MODELS #
    ###############################
    
    # if(fitRodentCov){
    #   for(x in 1:N_areas){
    #     for (g in 1:N_grid[x]){
    #       for (t in 1:N_years){
    #       
    #       RodentOcc[x, g, t] ~ dnorm(mean = 0, sd = 1)
    #       }
    #     }
    #   }
    # }
    
    if(fitRodentCov){
      for(x in 1:N_areas){
          for (t in 1:N_years){
            
            RodentOcc[x, t] ~ dnorm(mean = 0, sd = 1)
        }
      }
    }
    
    
  })
  
  return(IDSM.code)
}
