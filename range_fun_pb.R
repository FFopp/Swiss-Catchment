##################################################
## Description: create range maps based on bioregions and mark outliers
## 
## Date: 2018-06-23 15:05
## Author: Fabian Fopp (fabian.fopp@usys.ethz.ch) adapted 
## from Oskar Hagen (oskar@hagen.bio) adapted 
## from Camille Albouy (albouycamille@gmail.com)
## scrambled and reassembled by Philipp Brun (philipp.brun@wsl.ch)
##################################################

#describe function
# This function estimates species ranges based on occurrence data, bioregions and a climatic layer. 
# It first deletes outliers from the observation dataset. it then creates a polygon (convex hull) 
# with a user specified buffer around all the observations of one bioregion. If there there is only 
# one observation in a bioregion, a buffer around this point will be created. If all points in a bioregion 
# are on a line, the function will also create a buffer around these points but the buffer size increases
# with the number of points in the line.

#describe parameters
# species_name: character string of the species name. E.g. "Anemone nemorosa"
# occ_coord: a SpatialPoints object
# Bioreg: shapefile containg different bioregions (convex hulls will be classified on a bioreg basis)
# degrees_otulier: distance threshold (degrees) for outlier classification. If the nearest minimal 
#   distance to the next point is larger than this threshold, it will be considered as an outlier. 
# clustered_points_outlier: maximum number of points which are closer to each other than the degrees_outlier, 
#   but should still be considered as outliers.
# buffer_width_point: buffer (in degrees) which will be applied around single observations.
# buffer_increment_point_line: how much should the buffer be increased for each point on a line.
# buffer_width_polygon: buffer (in degrees) which will be applied around distribution polygons (for each bioregion)
# dir_temp: where should the temporary text file for the convex hull be saved? (text file will be deleted again)
# Bioreg_name: how is the slot containing the bioregion names called?


#occ_coord = sp_i
#species_name = i
#degrees_outlier=100000
#clustered_points_outlier=1
#buffer_width_point=7000
#buffer_increment_point_line=2000
#buffer_width_polygon=10000
#dir_temp=tempdir
#Bioreg=NA
#Bioreg_name = 'CHE'


range.fun <- function (species_name, 
                       occ_coord, 
                       Bioreg, 
                       Bioreg_name = 'ECO_NAME', 
                       degrees_outlier=10,
                       clustered_points_outlier=3,
                       buffer_width_point=0.5, 
                       buffer_increment_point_line=0.5, 
                       buffer_width_polygon=0.1, 
                       catchments=catchments,
                       dir_temp=paste0("temp",sample(1:99999999,1))){
  
  ### =========================================================================
  ### remove duplicates
  ### =========================================================================

  occ_coord@coords <- round(occ_coord@coords, 4)
  occ_coord <- remove.duplicates(occ_coord)
  
  ### =========================================================================
  ### Check if sufficient data
  ### =========================================================================
  
  # Check if there sufficient species & if not, make an entry in the log-file and
  # end the function
  if (length(occ_coord)<=clustered_points_outlier+1){
    stop("Too few occurences!")
  } 
    
  cat("## Start of computation for species: ",species_name," ###", "\n") 
  
  ### =========================================================================
  ### Identify outliers
  ### =========================================================================
  
  #create distance matrix...
  mat_dist <- as.matrix(knn.dist(occ_coord@coords, k=clustered_points_outlier))
  
  #mark outliers
  cond <- apply(mat_dist, 1, function(x) x[clustered_points_outlier])>degrees_outlier
  rm(mat_dist) 
  
  cat(paste0(sum(cond), " outlier's from " ,length(occ_coord), " | proportion from total points: ", round((sum(cond)/length(occ_coord))*100,0), "%\n"))
  
  occ_coord_mod <- occ_coord[!cond,]

  # Stop if too many outliers in data set
  if(length(occ_coord_mod)==0){
    stop('Too few occurrences within outlier threshold!')
  } 

  ### =========================================================================
  ### Define those polygons
  ### =========================================================================
  if(!is.na(Bioreg)){
    ovo=over(occ_coord_mod,Bioreg)
    uniq <- levels(factor(ovo[,Bioreg_name]))
    
    # loop over bioregions
    SP_dist <- list()
    for(g in 1:length(uniq)) {
      
      cat('Bioregion', g, ' of ',length(uniq),": ",uniq[g], '\n')
      
      tmp <- as(gSimplify(Bioreg[Bioreg@data[[Bioreg_name]] == uniq[g],],tol=0.001,topologyPreserve=TRUE),"SpatialPolygons")
      a=occ_coord_mod[which(ovo[,Bioreg_name]==uniq[g])]
      
      if(length(a)<3){
        k <- 1
        cluster_k <- kmeans(a@coords,k)
        cluster_k$clusters <- cluster_k$cluster 
      } else {
        if(all(a@coords[,1]==a@coords[,2])){
          a@coords[,2] <- a@coords[,2]+0.00001
        }
        
        m_clust <- Mclust(a@coords+1000, verbose=F) #to determine number of clusters
        k <- m_clust$G #k=number of clusters
        
        while(k>length(a)-2){k <- k-1} #reduce k if necessary so that KMeans_rcpp() will run
        if(k==0){k <- 1}
        
        cluster_k <- KMeans_rcpp(a@coords, k, num_init = 20, initializer = 'random')
        
        while(length(unique(cluster_k$clusters))<k){
          k <- k-1
          cluster_k <- KMeans_rcpp(a@coords, k, num_init = 20, initializer = 'random')
        }
        
      }
      
      polygons_list <- list() 
      for(i in 1:k){
        a_temp <- a[cluster_k$clusters==i] #kmeans (with number of clusters from mcluster)
        
        
        my_shpe=conv_function(a_temp,
                              bwp=buffer_width_point,
                              bipl=buffer_increment_point_line,
                              bwpo=buffer_width_polygon,
                              temp_dir=dir_temp,
                              g=g)
        
        polygons_list[[i]] <- suppressWarnings(gIntersection(gBuffer(SpatialPolygons(Srl=list(my_shpe)), width=0),tmp)) #zero buffer to avoid error
        polygons_list[[i]]$ID <- i
      }  
      
      SP_dist[[g]] <- Reduce(rbind, polygons_list)
      
      if(class(SP_dist[[g]])=='SpatialCollections'){
        SP_dist[[g]] <- SP_dist[[g]]@polyobj #only keep SpatialPolygon
      }
      
    } 
    L <- SP_dist[!is.na(SP_dist)]
    } else{
      
      cat('no bioregion used', '\n')
      g <- 'CH-Bioregion'
      # loop over bioregions
      SP_dist <- list()
     
    #    tmp <- as(gSimplify(Bioreg[Bioreg@data[[Bioreg_name]] == uniq[g],],tol=0.001,topologyPreserve=TRUE),"SpatialPolygons")
     #   a=occ_coord_mod[which(ovo[,Bioreg_name]==uniq[g])]
        
        if(length(occ_coord_mod)<3){
          k <- 1
          cluster_k <- kmeans(occ_coord_mod@coords,k)
          cluster_k$clusters <- cluster_k$cluster 
        } else {
          if(all(occ_coord_mod@coords[,1]==occ_coord_mod@coords[,2])){
            occ_coord_mod@coords[,2] <- occ_coord_mod@coords[,2]+0.00001
          }
          
          m_clust <- Mclust(occ_coord_mod@coords+1000, verbose=F) #to determine number of clusters
          k <- m_clust$G #k=number of clusters
          
          while(k>length(occ_coord_mod)-2){k <- k-1} #reduce k if necessary so that KMeans_rcpp() will run
          if(k==0){k <- 1}
          
          cluster_k <- KMeans_rcpp(occ_coord_mod@coords, k, num_init = 20, initializer = 'random')
          
          while(length(unique(cluster_k$clusters))<k){
            k <- k-1
            cluster_k <- KMeans_rcpp(occ_coord_mod@coords, k, num_init = 20, initializer = 'random')
          }
          
        }
        
        polygons_list <- list() 
        for(i in 1:k){
          occ_coord_mod_temp <- occ_coord_mod[cluster_k$clusters==i] #kmeans (with number of clusters from mcluster)
          
          
          my_shpe=conv_function(occ_coord_mod_temp,
                                bwp=buffer_width_point,
                                bipl=buffer_increment_point_line,
                                bwpo=buffer_width_polygon,
                                temp_dir=dir_temp,
                                g=g)
          
          #polygons_list[[i]] <- suppressWarnings(gIntersection(gBuffer(SpatialPolygons(Srl=list(my_shpe)), width=0),tmp)) #zero buffer to avoid error
          polygons_list[[i]] <- suppressWarnings(gBuffer(SpatialPolygons(Srl=list(my_shpe)), width=0)) #zero buffer to avoid error
          polygons_list[[i]]$ID <- i
        }  
        
        SP_dist <- Reduce(rbind, polygons_list)
        
        if(class(SP_dist)=='SpatialCollections'){
          SP_dist <- SP_dist@polyobj #only keep SpatialPolygon
        }
        L <- SP_dist
  } #end else no bioregion
      
  #}


  
  ### =========================================================================
  ### Check and return output
  ### =========================================================================
  
  if(!dir.exists(dir_temp)){
    unlink(dir_temp, recursive=T)
  }
  
  if(length(L)==0){
    stop('No occurrences within Bioregions. Empty raster produced.')
  } 
  if(class(L)=='list'){
    shp_species <- Reduce(rbind, L)
  } else{
    shp_species <- L
  }

  # shp_species=gUnaryUnion(shp_species,checkValidity = 2)
  shp_species@proj4string=occ_coord@proj4string
  
  cat('intersecting with catchments', '\n')
  
  ### WIP ####
 
  
  
  
  
  cat("## End of computation for species: ",species_name," ###", "\n") 

  return(shp_species)

}

### =========================================================================
### Meta function: create polygon objects in different bioregions
### =========================================================================

conv_function <- function (sp_coord,
                           bwp,
                           bipl,
                           bwpo,
                           temp_dir,
                           g=g){
  
  x=sp_coord@coords

  if (nrow(x)<3){ #check number of observations points in each bioregion, if <3 create point buffer
    rtn=gBuffer(sp_coord,width=bwp+(nrow(x)-1)*bipl)@polygons[[1]]
    return(rtn) 
    
  } else {
    
    #test if points are on line, if yes create point buffer around points
    is_line <- 0
    for(i in 2:(nrow(x)-1)){
      dxc <- x[i,1]-x[i-1,1]
      dyc <- x[i,2]-x[i-1,2]
      dx1 <- x[i+1,1]-x[i-1,1]
      dy1 <- x[i+1,2]-x[i-1,2]  
      is_line[i-1] <- dxc*dy1-dyc*dx1
    }
    
    if(all(abs(is_line)==0)){ 
      cat('Bioreg=', g, nrow(x), 'points laying on one line. Using buffer width of ', bwp+(nrow(x)-1)*bipl, '\n')

      rtn=gBuffer(sp_coord,width=bwp+(nrow(x)-1)*bipl)@polygons[[1]]
      return(rtn)
    }
    else { #if they are not on a line, create a convex hull
      
      if(!dir.exists(temp_dir)){
        dir.create(temp_dir, recursive=T)
      }
      
      arg_file <- paste0('QJ Fx TO ', file.path(temp_dir, 'vert.txt'))
      vert0<-convhulln(x, arg_file)
      vert1<-scan(file.path(temp_dir,'vert.txt'),quiet=T)
      file.remove(file.path(temp_dir,'vert.txt'))
      vert2<-(vert1+1)[-1]
      FE_vert<-row.names(x)[vert2]
      coord_conv <- x[FE_vert,]  
      
      coord_conv <-rbind(coord_conv,coord_conv[1,])
      P1 <- Polygons(srl=list(Polygon(coord_conv,hole=FALSE)),ID="PolygA")
      P1 <- SpatialPolygons(Srl=list(P1),proj4string=sp_coord@proj4string)
      
      return(gBuffer(P1,width=bwpo)@polygons[[1]])
    }
    
    #end of ifelse  
  }# end of ifeslse
} # end of conv_function
