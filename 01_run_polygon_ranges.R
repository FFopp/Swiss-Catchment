
# Compute 1) species distribution per catchment (0/1), 2) occurrence probability per 25m-pixel (0-1)
# for both methods, NO BIOREGIONS

################################################ 
######                SETUP               ####
################################################

lib_vect <- c('raster', 'rgdal', 'tools', 'rgeos', "maptools", "gridExtra", 'FNN',  'maps', 'grDevices', 'ClusterR', 
              'mclust', 'ecospat', 'matrixStats', 'geometry')
sapply(lib_vect, library, character.only=T)

#setwd('/Volumes/swisscatchment/analysis/01_range_limit')

#############################
if(interactive()){
  #### local
  #setwd('/Volumes/swisscatchment/analysis/01_range_limit')
  fromhere <- 1
  tohere <- 150 #length(unique(sp_obs$name))#100 
} else{
  #### for ITES Server
  args <- commandArgs(trailingOnly = TRUE)
  fromhere <- as.numeric(args[1])
  tohere <- as.numeric(args[2])
  tempfiles <- as.character(args[3])
  rasterOptions(tmpdir = file.path(file.path('temp_raster_range', tempfiles)))
}
##########################


################################################ 
######                GENERAL               ####
################################################

rast_temp <- readRDS('data/ch_bioclim_chclim25_present_pixel_1981_2010_bio1_25.rds') # read raster layer file with resolution 25m x 25m
proj <- CRS(proj4string(rast_temp))
proj_old <- crs('+init=epsg:21781')
source('range_fun_pb.R')
ch_sp <- readRDS('gadm36_CHE_2_sp.rds') # read raster with polygons
ch_sp <- unionSpatialPolygons(ch_sp, ch_sp$GID_0)
ch_sp <- spTransform(ch_sp, proj)
catchments <- readOGR('data/catchments/catchments_1_5km.shp')
catchments <- catchments[catchments$CH==1,]

#read species observations #### NEW
sp_obs <- readRDS('../../data/swisscatchment_data_species/infospecies_2021_12/sp_obs_merged_renamed.rds')
sp_obs <- sp_obs[sp_obs$COORDINATEUNCERTAINTYINMETERS<10000,]
sp_obs <- sp_obs[sp_obs$YEARCOLLECTED>1980,]
sp_obs <- sp_obs[!is.element(sp_obs$ORIGINCH, c('NEO', 'NLI', 'NLS', 'NLV')),]

#keep only species with at least 5 observations
sp_freq <- table(sp_obs$name)
sp_freq <- sp_freq[sp_freq>=5]
sp_obs <- sp_obs[sp_obs$name %in% names(sp_freq),]
length(unique(sp_obs$name))
nrow(sp_obs)


#SDM maps
project_name <- 'all_species_marie-ange_06_2024_parallel'
#sdm_path <- file.path('data', project_name, 'maps')
sdm_path <- '../../data/swisscatchment_output/d8_ensembles/loc/covariate'
#sdm_metrics <- read.csv(file.path('data', project_name, 'evals/evals.csv'))
sdm_metrics <- read.csv('../../data/swisscatchment_output/d12_evals-final/species_info_7041_Fabian.csv', sep=';')
compare <- T #set if range only and sdm only should be saved and results plotted
plot_type <- 'normal' #set type of plots: "normal" 4 plots, "ma" for project of Marie-Ange


sdm_path_all <- list.files(sdm_path, recursive = T)
sdm_name_all <- strsplit(sdm_path_all, '/')
sdm_name_all <- unique(sapply(sdm_name_all, head, 1))


# colors for raster plot later
cuts <- seq(0,100,5)
pal <- colorRampPalette(RColorBrewer::brewer.pal(9, 'Blues'))(20)


if(!dir.exists(file.path(project_name, 'range_catchment'))){
  dir.create(file.path(project_name, 'range_catchment'), recursive=T)
}
if(!dir.exists(file.path(project_name, 'range_combined_catchment'))){
  dir.create(file.path(project_name, 'range_combined_catchment'), recursive=T)
}
if(!dir.exists(file.path(project_name, 'range_combined_probability'))){
  dir.create(file.path(project_name, 'range_combined_probability'), recursive=T)
}
if(!dir.exists(file.path(project_name, 'range_combined_binary'))){
  dir.create(file.path(project_name, 'range_combined_binary'), recursive=T)
}

t_start <- Sys.time()
for(i in unique(sp_obs$name)[fromhere:tohere]){
  cat('starting species', which(unique(sp_obs$name) %in% i), 'of', length(unique(sp_obs$name)), '=', 
                                which(unique(sp_obs$name) %in% i)/length(unique(sp_obs$name))*100, '% \n')
  
  #real data
  sp_i <- sp_obs[sp_obs$name==i,]
  sp_i <- sp_i[complete.cases(sp_i$SWISSCOORDINATE_X),]
  sp_i <- sp_i[complete.cases(sp_i$SWISSCOORDINATE_Y),]
  sp_i <- SpatialPoints(coords=sp_i[, c('SWISSCOORDINATE_X', 'SWISSCOORDINATE_Y')], proj4string = CRS(proj_old))
  sp_i <- spTransform(sp_i, proj)
  if(length(unique(paste(sp_i$SWISSCOORDINATE_X, sp_i$SWISSCOORDINATE_Y)))>2){
    if(i %in% sdm_name_all){
      tempdir <- paste0("temp",sample(1:99999999,1))
      shp_species <- range.fun(
        occ_coord = sp_i,
        species_name = i,
        degrees_outlier=400000, 
        clustered_points_outlier=1, 
        buffer_width_point=15000, 
        buffer_increment_point_line=2000, 
        buffer_width_polygon=20000,
        dir_temp=tempdir,
        Bioreg=NA
      )
    }else{
      cat('range only threshods \n')
      tempdir <- paste0("temp",sample(1:99999999,1))
      shp_species <- range.fun(
        occ_coord = sp_i,
        species_name = i,
        degrees_outlier=400000, 
        clustered_points_outlier=1, 
        buffer_width_point=1000, 
        buffer_increment_point_line=250, 
        buffer_width_polygon=1500,
        dir_temp=tempdir,
        Bioreg=NA
      )
    }
    
    shp_species_catch <- catchments
    shp_species_catch$presence <- over(shp_species_catch, shp_species)
    shp_species_catch$presence[is.na(shp_species_catch$presence)] <- 0
    
    shp_species_catch <- shp_species_catch[shp_species_catch$presence$ID>0,]
    
    
    library(terra)
  
    
    #### combine with SDM maps
    shp_species_catch <- vect(shp_species_catch)
    shp_species_catch_range <- shp_species_catch

    if(compare){
      shp_species_catch_m <- as.character(shp_species_catch$EZGNR)
      writeLines(shp_species_catch_m, con=file.path(project_name, 'range_catchment', paste0(i, '.txt')))
    }
    

    ### first: probabilities on 25m pixel level
    sdm_path_i <- file.path(sdm_path, i, paste0(gsub(' ', '.', i), '_reg_covariate_ensemble.rds'))
    if(file.exists(sdm_path_i)){
      rast_sdm <- rast(readRDS(sdm_path_i))
      rast_cropped <- mask(rast_sdm, shp_species_catch)
      rast_cropped[is.na(rast_cropped)] <- 0
      rast_cropped <- mask(rast_cropped, rast_sdm)
      writeRaster(rast_cropped, file.path(project_name, 'range_combined_probability', paste0(i, '.tif')), overwrite=T)


       # sdm_metrics_i <- readRDS(file.path('../../data/swisscatchment_output/d12_evals-final', i, paste(i, 'rds', sep='.')))$COV
        sdm_metrics_i <- sdm_metrics[sdm_metrics$species==i, 'Threshold']
        rast_sdm_aggr <- aggregate(rast_sdm, fact=4, fun=max, na.rm=T)
        shp_species_catch$sdm_max <- extract(rast_sdm_aggr, shp_species_catch, fun=max, na.rm=T, ID=F)[,1]
        shp_species_catch$sdm_max[is.na(shp_species_catch$sdm_max)] <- 0
        shp_species_catch$sdm_max <- as.vector(shp_species_catch$sdm_max)
        thres_sdm <- as.numeric(sdm_metrics_i)*100 #maybe optimize this (max prevalence or similar)
        shp_species_catch <- shp_species_catch[shp_species_catch$sdm_max>thres_sdm, ]
        shp_species_catch <- shp_species_catch[shp_species_catch$CH==1,]
        
        #binary
        rast_cropped_bin <- rast_cropped>sdm_metrics_i*100 
        writeRaster(rast_cropped_bin, file.path(project_name, 'range_combined_binary', paste0(i, '.tif')), overwrite=T)
        
        if(compare){
          # make a copy for sdm only
      #    shp_species_catch_sdm <- vect(catchments)
      #    shp_species_catch_sdm$sdm_max <- extract(rast_sdm_aggr, shp_species_catch_sdm, fun=max, na.rm=T, ID=F)[,1]
      #    shp_species_catch_sdm$sdm_max[is.na(shp_species_catch_sdm$sdm_max)] <- 0
      #    shp_species_catch_sdm$sdm_max <- as.vector(shp_species_catch_sdm$sdm_max)
      #    thres_sdm <- as.numeric(sdm_metrics_i)*100 #maybe optimize this (max prevalence or similar)
      #    shp_species_catch_sdm <- shp_species_catch_sdm[shp_species_catch_sdm$sdm_max>thres_sdm, ]
      #    if(!dir.exists(file.path(project_name, 'sdm_catchment'))){
      #      dir.create(file.path(project_name, 'sdm_catchment'), recursive=T)
      #    }
      #    
      #    writeVector(shp_species_catch_sdm, file.path(project_name, 'sdm_catchment', paste0(i, '.shp'), layer=i), overwrite=T)
      #    #shp_species_catch_sdm <- 
      #    #writeRaster(shp_species_catch_sdm, file.path(project_name, 'sdm_catchment', paste0(i, '.tif')), overwrite=T)
        
      
          #plot SDM, SDM catchment & combined
          if(!dir.exists(file.path(project_name, 'combined_plots_catchment'))){
            dir.create(file.path(project_name, 'combined_plots_catchment'), recursive=T)
          }
          
          if(plot_type=='ma'){
            jpeg(file.path(project_name, 'combined_plots_catchment', paste0(i, '.jpeg')), height=2000, width=6000, pointsize=72)
            par(mfrow=c(1,3))
          
            plot(ch_sp, lwd=2, main=paste(i, 'occurrence probability (pixel)'), cex.main=1)
            plot(rast_cropped, add=T, maxpixels=4000*3000) 
            plot(sp_i, col=rgb(1,0,0,0.5), add=T, cex=0.3, pch=16)
            
            plot(ch_sp, lwd=2, main=paste(i, 'occurrence binary (pixel)'), cex.main=1)
            plot(rast_cropped_bin, add=T, maxpixels=4000*3000) 
            plot(sp_i, col=rgb(1,0,0,0.5), add=T, cex=0.3, pch=16)
            
            
            plot(ch_sp, lwd=2, main=paste(i, 'occurrence binary (catchment)'), cex.main=1)
            plot(shp_species_catch, add=T, col='blue', lwd=0.01) 
            plot(sp_i, col=rgb(1,0,0,0.5), add=T, cex=0.3, pch=16)
            dev.off()
          
          }else if(plot_type=='normal'){
            jpeg(file.path(project_name, 'combined_plots_catchment', paste0(i, '.jpeg')), height=2000, width=6000, pointsize=72)
            par(mfrow=c(1,3))
            
            plot(ch_sp, lwd=2, main=paste(i, 'sdm original'))
            plot(rast_sdm > as.numeric(sdm_metrics_i)*100, add=T, maxpixels=4000*3000) 
            plot(sp_i, col=rgb(1,0,0,0.5), add=T, cex=0.3, pch=16)
            
           #plot(ch_sp, lwd=2, main=paste(i, 'sdm'), cex.main=1)
           #plot(shp_species_catch, add=T, col='deepskyblue3', lwd=0.01) 
           #plot(sp_i, col=rgb(1,0,0,0.5), add=T, cex=0.3, pch=16)
            
            plot(ch_sp, lwd=2, main=paste(i, 'range'))
            plot(shp_species_catch_range[shp_species_catch_range$CH==1,], col='darkgoldenrod', lwd=0.01, add=T)
            #plot(shp_species_catch[shp_species_catch$presence$ID==0, ], col=rgb(1,0,0,0.2), add=T)
            plot(sp_i, col=rgb(1,0,0,0.5), add=T, cex=0.3, pch=16)
            
            plot(ch_sp, lwd=2, main=paste(i, 'combined'))
            plot(shp_species_catch, add=T, col='olivedrab', lwd=0.01) #
            plot(sp_i, col=rgb(1,0,0,0.5), add=T, cex=0.3, pch=16)
            dev.off() 
          }

        
        }

        
        
        
    } else{
      cat('No SDM maps for species', i, 'available. Final map based on range only. \n')
    #  sp_obs_table[sp_obs_table$species_name==i, 'sdm_fitted'] <- F
      if(compare){
        if(!dir.exists(file.path(project_name, 'combined_plots_catchment'))){
          dir.create(file.path(project_name, 'combined_plots_catchment'), recursive=T)
        }
        jpeg(file.path(project_name,'combined_plots_catchment', paste0(i, '.jpeg')), height=2000, width=3000, pointsize=72)
        plot(ch_sp, lwd=2, main=paste(i, 'occurrence binary (range only)'), cex.main=0.6)
        plot(shp_species_catch[shp_species_catch$CH==1,], add=T, col='blue', lwd=0.01) 
        plot(sp_i, col=rgb(1,0,0,0.5), add=T, cex=0.3, pch=16)
        dev.off() 
      }
    }
   
    rm( shp_species_catch_m)
    shp_species_catch_m <- as.character(shp_species_catch$EZGNR)
    writeLines(shp_species_catch_m, con=file.path(project_name, 'range_combined_catchment', paste0(i, '.txt')))
     rm(rast_sdm)
    unlink(tempdir, recursive=T)
  
    
  }else{
    cat('Not more than 2 observations for species', i, '. skipping species. \n')
  }  
}
t_end <- Sys.time()
removeTmpFiles(h=0)
