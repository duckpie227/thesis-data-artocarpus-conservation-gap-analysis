### SR alloy of SR_8b-calc_map_protected_areas_scores.R and SR_8-calc_map_exsitu_coverage.R
### Author: Emily Beckman Bruns & Kate Good (original material sources)
  ### with fairly substantial adaptation by Shannon Reilly (Chicago Botanic Garden)
### Supporting institutions: The Morton Arboretum, Botanic Gardens Conservation 
#   International-US, United States Botanic Garden, San Diego Botanic Garden,
#   Missouri Botanical Garden, USDA Forest Service
### Funding: 
#   -- USDA Forest Service (Cooperative Agreement 16-CA-11132546-045 with The
#        Morton Arboretum)
#   -- Institute of Museum and Library Services (IMLS MFA program grant
#        MA-30-18-0273-18 to The Morton Arboretum)
#   -- United States Botanic Garden (cooperative agreement with San Diego
#        Botanic Garden)
#   -- NSF (award 1759759 to The Morton Arboretum)
### Original source scripts: Last Updated: June 2023
### Original source scripts: R version 4.3.0
### SR: Last Updated: April 2026
### SR: R version 4.5.2

### DESCRIPTION:
## This script creates circular buffers around in situ points (wild occurrence
#   records) and ex situ points (wild locations where seeds were collected for
#   cultivation in a botanic garden or storage in a genebank) to calculate the 
#   geographic (area within buffers) and ecological (number of ecoregions 
#   within buffers) representation of points within vs outside of protected land areas.
## Optionally, an interactive map can be created to view ecoregions, buffers, 
#   and locations where points occur within protected land areas.

### INPUTS:
## target taxa list 
#   Can use target_taxa_with_synonyms.csv from 1-get_taxa_metadata, or can
#   create own list of accepted taxon names
## ecoregions shapefile
#   For calculations, there are three options. Script 1-prep_gis_layer.R 
#   describes each and instructions for download; options include:
#     - Global terrestrial ecoregions from The Nature Conservancy
#     - Ecoregions of North America (Canada, US, Mexico), Level III, from EPA
#     - Ecoregions of the Continental US, Level IV (finest level), from EPA
#   Right now everything is set up to use the global ecoregions layer. To
#   use a different layer for calculations, there are appropriate functions
#   already created and noted in that section of the script. For mapping 
#   (functions and palette prep), further edits would be needed to use one of 
#   the other ecoregion layers.
## world_countries_10m.shp
#   Shapefile created in 1-prep_gis_layers.R script. It's the Natural Earth 
#   10m countries layer with the lakes cut out and some ISO_2A issues fixed.
## occurrence point data, including points pre-checked as within PAs (see script SR-8b)
#   The script currently reads in occurrence point data from 
#   SR_8b-calc_map_protected_areas_scores.R (taxon_points_final_pas folder), for calculations
#   and mapping; you could also use occurrence points in a different format,
#   as long as the following fields are present: decimalLatitude,
#   decimalLongitude, PTinPA (must include some mix of InsidePA and OutsidePA values)


### OUTPUTS:
## Table of geographic and ecological coverage (%) based on three buffer sizes
#   (user defined, but defaults are 20, 50, and 100 km), plus Extent of 
#   Occurrence (EOO; convex hull around occurrence points) in km2
## (optional) Maps with occurrence points both in- and outside PA 
#   locations - plus buffer layers around each point layer - and ecoregions
#   and, optionally, state borders. The map is in an interactive HTML format
#   but has not been fully developed to be highly interactive but rather
#   for a screenshot to be used in a static report.

################################################################################
# Load libraries
################################################################################

# load packages
my.packages <- c('tidyverse','textclean','terra','leaflet','rnaturalearth',
                 'Polychrome','sf')
# SR versions used (in order above): 2.0.0, 0.9.7, 1.9-11, 1.2.0, 1.5.4, 1.5.4, 1.1-0
#install.packages (my.packages) #Turn on to install current versions
lapply(my.packages, require, character.only=TRUE)
rm(my.packages)


################################################################################
# Create functions
################################################################################

# format text in cell for output table (to be used in a static report)
format.cell <- function(ex_result,in_result,final_result){
  cell <- paste0(round(final_result,2),"%","\n",
                 "(",format(round(ex_result,0),format="d",big.mark=",")," / ",
                 format(round(in_result,0),format="d",big.mark=","),")")
  return(cell)
}

# create buffers around points, using specified projection
create.buffers <- function(df,radius,pt_proj,buff_proj,boundary){
  # turn occurrence point data into a SpatVector
  spat_pts <- vect(df, geom=c("decimalLongitude", "decimalLatitude"),
                   crs=pt_proj)
  # reproject to specified projection
  proj_df <- project(spat_pts,buff_proj)
  # place buffer around each point, then dissolve into one polygon
  buffers <- buffer(proj_df,width=radius)
  buffers <- aggregate(buffers,dissolve = TRUE)
  # clip by boundary so they don't extend into the water
  boundary <- project(boundary,buff_proj)
  buffers_clip <- crop(buffers,boundary)
  # return buffer polygons
  return(buffers_clip)
}

##SECOND VERSION IS FOR USE WITH PTs in PAs
# create buffers around points in PAs, using specified projection, clipping to PA boundaries
create.buffers.pas <- function(df,radius,pt_proj,buff_proj,boundary,boundary2){
  # turn occurrence point data into a SpatVector
  spat_pts <- vect(df, geom=c("decimalLongitude", "decimalLatitude"),
                   crs=pt_proj)
  # reproject to specified projection
  proj_df <- project(spat_pts,buff_proj)
  # place buffer around each point, then dissolve into one polygon
  buffers <- buffer(proj_df,width=radius)
  buffers <- aggregate(buffers,dissolve = TRUE)
  # clip by PAs boundary so they don't extend beyond PA borders;
  # boundary2 will be the aggregated PAs layer for a given taxon
  boundary2_proj <- project(boundary2,buff_proj)
    # #first attempt at validation
    # boundary2_valid <- terra::makeValid(boundary2_proj) #trying to validate via terra
    # boundary2_buff0 <- terra::buffer(boundary2_proj,0) #trying terra 0-width buffer to correct
    # #if terra validation not working, try converting to sf, correcting, and converting back
    # boundary2_sf <- st_as_sf(boundary2_proj) #convert to sf
    # boundary2_valid_sf <- st_make_valid(boundary2_sf) #try to make valid
    # boundary2_valid_terra <- terra::vect(boundary2_valid_sf) #convert back to spatvector
  # trying 0-width buffer, aggregated this time, for validation issue
  boundary2_buff0_ag <- terra::aggregate(buffer(boundary2_proj,0))
  buffers_clip_1 <- crop(buffers,boundary2_buff0_ag) #make sure second input name matches active functions!
  #then need to again clip by boundary so final buffers don't extend into the water
  boundary <- project(boundary,buff_proj)
  buffers_clip_2 <- crop(buffers_clip_1, boundary)
  # return buffer polygons
  return(buffers_clip_2)
}

# create buffers around in/ex situ spatial points in- or outside PAs, calculate areas,
#		then compare to calculate percent coverage
compare.buff.area <- function(insitu,exsitu,radius,pt_proj,buff_proj,boundary,boundary2){
  # create buffers
  buffer_insitu <- create.buffers(insitu,radius,pt_proj,buff_proj,boundary)
  buffer_exsitu <- create.buffers.pas(exsitu,radius,pt_proj,buff_proj,boundary,boundary2)
  # calculate buffer area
  print(paste("Based on ",radius/1000," km radius..."))
  area_exsitu <- expanse(buffer_exsitu)/1000000
  print(paste("Area covered by PA point buffers:", round(area_exsitu,0),"km²"))
  area_insitu <- expanse(buffer_insitu)/1000000
  print(paste("Area covered by in situ buffers:", round(area_insitu,0),"km²"))
  # calculate difference between in situ and PA point buffer areas (% coverage)
  area_diff_percent <- (area_exsitu/area_insitu)*100
  print(paste0("Percent geographic coverage: ", round(area_diff_percent,2), "%"))
  txt <- format.cell(area_exsitu,area_insitu,area_diff_percent)
  return(txt)
}

# create data frame with ecoregion data extracted for area covered by buffers
intersect.eco.buff <- function(df,radius,pt_proj,buff_proj,eco,boundary){
  # create buffers
  buffers <- create.buffers(df,radius,pt_proj,buff_proj,boundary)
  # make sure ecoregions are in same projection as buffers
  eco_proj <- project(eco,buff_proj)
  # intersect buffers with ecoregions
  buff_join_eco <- intersect(buffers,eco_proj)
  return(buff_join_eco)
}

##SECOND VERSION IS FOR USE WITH PTs IN PAs
# create data frame with ecoregion data extracted for area covered by buffers
intersect.eco.buff.pas <- function(df,radius,pt_proj,buff_proj,eco,boundary,boundary2){
  # create buffers
  buffers <- create.buffers.pas(df,radius,pt_proj,buff_proj,boundary,boundary2)
  # make sure ecoregions are in same projection as buffers
  eco_proj <- project(eco,buff_proj)
  # intersect buffers with ecoregions
  buff_join_eco <- intersect(buffers,eco_proj)
  return(buff_join_eco)
}

# create data frame with ecoregion data extracted for area covered by buffers,
#		for both in situ and ex situ points, in- and outside PAs, then compare count of ecoregions.
#   uses the *global terrestrial ecoregions TNC* layer
compare.ecoGlobal.count <- function(insitu,exsitu,radius,pt_proj,buff_proj,eco,boundary,boundary2){
  # create data frame of ecoregion-buffer intersection
  eco_insitu <- intersect.eco.buff(insitu,radius,pt_proj,buff_proj,eco,boundary)
  eco_exsitu <- intersect.eco.buff.pas(exsitu,radius,pt_proj,buff_proj,eco,boundary,boundary2)
  # count number of ecoregions under buffers
  print(paste("Based on ",radius/1000," km radius..."))
  count_exsitu <- length(unique(eco_exsitu$ECO_ID))
  print(paste0("Number of ecoregions under PA point buffers: ",count_exsitu))
  count_insitu <- length(unique(eco_insitu$ECO_ID))
  print(paste0("Number of ecoregions under in situ buffers: ",count_insitu))
  # calculate difference in number of ecoregions
  eco_diff_percent <- (count_exsitu/count_insitu)*100
  print(paste0("Percent ecological coverage: ", round(eco_diff_percent,2), "%"))
  txt <- format.cell(count_exsitu,count_insitu,eco_diff_percent)
  return(txt)
}

# clip points by boundary so only in target area
# (helpful if focusing on one country/region)
clip.pt.by.boundary <- function(pts,pt_proj,boundary){
  # turn occurrence point data into a SpatVector
  spat_pts <- vect(pts, geom=c("decimalLongitude", "decimalLatitude"),
                   crs=pt_proj)
  # clip by boundary created earlier
  spat_pts <- crop(spat_pts,boundary)
  # keep just the data (not the spatial info you added)
  pts_new <- as.data.frame(spat_pts)
  return(pts_new)
}

# function to create a custom, functional legend for maps
addLegendCustom <- function(map, position, title, colors, labels, sizes, opacity = 0.8){
  #titleAdditions <- paste0(title, "<div style='font-size: 14px; font-weight: bold")
  colorAdditions <- paste0(colors, "; border-radius: 50%; width:", sizes, "px; height:", sizes, "px")
  labelAdditions <- paste0("<div style='display: inline-block;height: ",
                           sizes, "px;margin-top: 4px;line-height: ",
                           sizes, "px;'>",
                           labels, "</div>")
  return(addLegend(map, position, colors = colorAdditions, #title = titleAdditions,
                   labels = labelAdditions, opacity = opacity))
}

# function to create ex situ coverage map, with ecoregions, buffers, and points
map.insitu.pa <- function(taxon,eco_now,in_buff,ex_buff,in_pts_pa,in_pts){
  # you can set the "maxZoom" to the level you'd like, or remove; used to 
  #   protect locations of rare wild plants
  map <- leaflet(options = leafletOptions(maxZoom = 9)) %>%
    ## background
    addProviderTiles(providers$CartoDB.VoyagerNoLabels) %>%
    ## taxon name bolded at top right
    addControl(paste0("<b>",taxon), position = "topright") %>%
    ## global ecoregions
    # if you want to label the ecoregions, I would suggest creating a map
    #   with no points, buffers, or state borders (but with ecoregions labeled)
    #   and using that as a reference guide for the taxon maps; labeling 
    #   ecoregions on the taxon maps is really difficult in leaflet
    # if you want to use other ecoregion layer, you just need to change the 
    #   ECO_ID column to the equivalent ecoregion ID column in your layer
    addPolygons(
      data = eco_now, fillColor = ~eco_pal(eco_now$ECO_ID),
      fillOpacity = 0.8, color = "#757575", weight = 1.5, opacity = 0.8) %>%
    ## state boundaries
    #addPolygons(
    #  data = states, fillColor = "transparent",
    #  weight = 1.5, opacity = 0.3, color = "black") %>%
    ## in situ buffers
    addPolygons(
      data = in_buff,
      fillColor = "#a3a3a3", fillOpacity = 0.57, #increasing opacity from 0.45, to help with contrast/visibility
      weight = 1.3, opacity = 1, color = "#c4c4c4", #increasing stroke opacity from 0.9
      smoothFactor = 0) %>%
    ## pts in pa buffers
    addPolygons(
      data = ex_buff,
      fillColor = "white", fillOpacity = 0.72, #increasing opacity from 0.52, to help with contrast/visibility
      weight = 1.3, color = "white", opacity = 0,
      smoothFactor = 0) %>%
    ## in situ points
    # can remove if you don't want these! remember to remove from legend too below
    addCircleMarkers(
      data = in_pts, lng = ~decimalLongitude, lat = ~decimalLatitude,
      color = "#dedcd7", stroke = F,  fillOpacity = 1,
      # you may want to change the radius
      radius = 2.75) %>%
    ## in situ points in pa
    # addMarkers(data = in_pts_pa,
    #            lng = ~decimalLongitude, lat = ~decimalLatitude, icon = triangle_sm) %>%
    addCircleMarkers(
      data = in_pts_pa, lng = ~decimalLongitude, lat = ~decimalLatitude,
      color = "black", stroke = F, fillOpacity = 0.9,
      radius = 2.75) %>% 
    # addCircleMarkers(
    #   data = in_pts_pa, lng = ~decimalLongitude, lat = ~decimalLatitude,
    #   color = "black", stroke = F,  fillOpacity = 1,
    #   # you may want to change the radius
    #   radius = 1.5) %>%
    ## add scale bar
    addScaleBar(position = "bottomright",
                options = scaleBarOptions(maxWidth = 150)) %>%
    ## add legend
    ##	not perfect, but something! Used https://imgbb.com to host the buffer
    ##	PNG images! So you could do that for any shape you'd like
    # in situ and ex situ buffers
    addControl(
      html = "<img src='https://i.ibb.co/1dW95pC/Insitu-buffer.png'
      		style='width:40px;height:40px;'> Taxon's estimated native distribution<br/>
      		(50km buffer around wild occurrence points)<br/>
      		<img src='https://i.ibb.co/SR71N6k/Exsitu-buffer.png'
      		style='width:40px;height:40px;'> Estimated coverage of range by protected areas<br/>
      		(50km buffer around wild occurrence points in protected areas)",
      position = "bottomleft") %>%
    addLegendCustom(
      position = "bottomleft",
      #title = "Number of Taxa",
      colors = c("#dedcd7","black"),
      labels = c("Wild occurrence points", "Wild occurrence points inside protected areas"),
      sizes = c(9, 9)
    ) %>% 
    # in situ, in PA occurrence pts
    # addControl(
    #   # html = "<img src='https://www.freeiconspng.com/uploads/circle-icon-16073.png'
    #   # style='width:9px;height:9px;'> Wild occurrence points",
    #   # position = "bottomleft") %>% 
    #   html = "<img src='https://www.freeiconspng.com/uploads/triangle-png-28.png'
    #   		style='width:8px;height:8px;'> Wild occurrence points in protected areas",
    #   position = "bottomleft") %>% 
    # # in situ occurrence points
    # addControl(
    #   html = "<img src='https://www.freeiconspng.com/uploads/grey-circle-icon-8.png'
    #     		style='width:9px;height:9px;'> Wild occurrence points",
    #   position = "bottomleft") %>%
    ## set view (long and lat) and zoom level, for when map initially opens
    setView(lng = 6, lat = 127, zoom = 3)
  
  return(map)
}

# function to create map for taxa with no points in protected areas
map.no.exsitu <- function(taxon,eco_now,in_buff,in_pts){ #states,
  # you can set the "maxZoom" to the level you'd like, or remove; used to 
  #   protect locations of rare wild plants
  map <- leaflet(options = leafletOptions(maxZoom = 9)) %>%
    ## background
    addProviderTiles(providers$CartoDB.VoyagerNoLabels) %>%
    ## taxon name bolded at top right
    addControl(paste0("<b>",taxon), position = "topright") %>%
    ## global ecoregions
    addPolygons(
      data = eco_now,
      fillColor = ~eco_pal(eco_now$ECO_ID),
      fillOpacity = 0.8, color = "#757575", weight = 1.5, opacity = 0.8) %>%
    ## state boundaries
    #addPolygons(
    #  data = states,
    #  fillColor = "transparent",
    #  weight = 1.5, opacity = 0.3, color = "black") %>%
    ## in situ buffers
    addPolygons(
      data = in_buff,
      fillColor = "#a3a3a3", fillOpacity = 0.57, #increasing opacity from 0.45, to help with contrast/visibility
      weight = 1.3, opacity = 1, color = "#c4c4c4", #increasing stroke opacity from 0.9
      smoothFactor = 0) %>%
    ## in situ points
    # can remove if you don't want these!
    addCircleMarkers(data = in_pts,
                     lng = ~decimalLongitude, lat = ~decimalLatitude,
                     color = "#dedcd7", 
                     # you may want to change the radius
                     radius = 2.75, fillOpacity = 1, stroke = F) %>%
    ## add scale bar
    addScaleBar(position = "bottomright",
                options = scaleBarOptions(maxWidth = 150)) %>%
    ## add legend
    ##	not perfect, but something! Used https://imgbb.com to host the buffer
    ##	PNG images! So you could do that for any shape you'd like
    # in situ buffers
    addControl(
      html = "<img src='https://i.ibb.co/1dW95pC/Insitu-buffer.png'
      		style='width:40px;height:40px;'> Taxon's estimated native distribution<br/>
      		(50km buffer around wild occurrence points)",
      position = "bottomleft") %>%
    # in situ occurrence points
    addLegendCustom(
      position = "bottomleft",
      #title = "Number of Taxa",
      colors = "#dedcd7",
      labels = "Wild occurrence points",
      sizes = 9
    ) %>%
    # addControl(
    #   html = "<img src='https://www.freeiconspng.com/uploads/grey-circle-icon-8.png'
    #       		style='width:9px;height:9px;'> Wild occurrence points",
    #   position = "bottomleft") %>%
    ## set view (long and lat) and zoom level, for when map initially opens
    setView(lng = 6, lat = 127, zoom = 3)
  
  return(map)
}

################################################################################
# Set working directory
################################################################################

# use 0-set_working_directory.R script:
# update to your path
source("/Users/sreilly/Documents/School/NU/Artocarpus/artocarpus-conservation-gap-analysis/spatial-analysis-workflow/SR_0-set_working_directory.R")

# assign folder where you have input occurrence point data
data_in <- "taxon_points_final_pas"

# create folder for protected area layer downloads
pa_dir <- "protected_areas_downloads"
if(!dir.exists(file.path(main_dir,gis_dir,pa_dir)))
  dir.create(file.path(main_dir,gis_dir,pa_dir), 
             recursive=T)

################################################################################
# Set up standards to use throughout
################################################################################

# choose buffer sizes (in meters!) to use in calculations;
#   we use the medium size for mapping
# note you could also make this into a list and update the calc section further 
#   down (note added) so it loops through each element, making the number of 
#   different-sized buffers flexible
large_buff <- 100000  # 100 km
med_buff <- 50000     # 50 km
small_buff <- 20000   # 20 km

## DECIDE if you'd like to make maps, or run calculations only
#   no maps = FALSE
#   yes maps = TRUE
make_maps <- TRUE
##temporarily turning off b/c previously made other maps and now still sorting out code mods

if(make_maps){
  # SELECT target countries (countries with taxa you're mapping); these are
  #   for getting state boundaries from rnaturalearth package
  #if want to check country name format from package
  #(swap countries for ne_states if looking at alt level):
  #library(rnaturalearth)
  #ne_states_test <- ne_states(returnclass = "sf")
  #ne_states_names_test <- ne_states_test$name
  #print(ne_states_names_test)
  target_countries <- c("Indonesia", "Kiribati", "Micronesia", "Marshall Is.", #"Guam", 
                        "Nauru", "N. Mariana Is.", "Palau", "Papua New Guinea", "Solomon Is.",
                        "Thailand", "Brunei", "Malaysia", "Singapore", "Philippines", "Cambodia",
                        "China", "Laos", "Myanmar", "Vietnam", "Bangladesh", "Bhutan",
                        "India", "Nepal", "Hong Kong", "Sri Lanka", "Taiwan")
  #"Guam", "Indonesia", "Kiribati", "Marshall Is.", "Micronesia",
  #"Nauru", "N. Mariana Is.", "Palau", "Papua New Guinea", "Solomon Is.",
  #"Thailand", "Brunei", "Malaysia", "Singapore", "Philippines", "Cambodia",
  #"China", "Laos", "Myanmar", "Vietnam",
  #"Bangladesh", "Bhutan", "India", "Nepal", "Hong Kong", "Sri Lanka"
  
  # create folder for output maps
  maps_out <- "protected_areas_ecogeo_coverage_maps"
  if(!dir.exists(file.path(main_dir,analysis_dir,maps_out)))
    dir.create(file.path(main_dir,analysis_dir,maps_out), 
               recursive=T)
  
}

# define projections
#	points will be WGS84
pt.proj <- "+proj=longlat +datum=WGS84"
# for calculations, we need something with units in meters and equal area
calc.proj <- "+proj=eqearth +datum=WGS84"

# read in target taxa list
# you can also simply create the "target_taxa" and "target_files" lists
#   manually, if desired
taxon_list <- read.csv(file.path(main_dir,taxa_dir,"target_taxa_with_synonyms.csv"), 
                       header=T, colClasses="character",na.strings=c("","NA"))
# list of accepted taxa to cycle through
target_taxa <- unique(taxon_list$taxon_name_accepted)
# make taxon list with underscores added where spaces, to format for reading/
#   writing when we cycle through in our loop below
target_files <- unique(mgsub(taxon_list$taxon_name_accepted, 
                             c(" ","var.","subsp."), c("_","var","subsp")))

################################################################################
# Download and read in protected areas layers
################################################################################

# you can download the global protected areas layer but it's very large
#   https://www.protectedplanet.net/en/thematic-areas/wdpa?tab=WDPA
## we are going to download PA layers by country instead (which
##  are still very large), so we can just get them for countries that have
##  target taxa...

# CHOOSE target countries (countries with target taxa), using the 
#   3-digit ISO code --> https://www.iban.com/country-codes
#   Note that Puerto Rico (PRI) is separate from the US
target_countries_short <- c("IDN","PNG","PYF","BGD","SLB",
                      "USA", #to account for Guam at least, + maybe Mariana Isls.
                      "FSM", #should theoretically work?? -- see FSM gov website:
                                # https://fsm-data.sprep.org/dataset/fsm-protected-areas-data-wdpa-august-2019
                      #"GUM" and "MNP" 404 not found
                      #"FSM" also not found--though database includes
                      #"Micronesia (Federated States of)" online???
                      "PLW","THA","MYS","SGP","BRN","PHL","MMR","KHM",
                      "VNM","CHN","BTN","IND","LAO","NPL","LKA","TWN")

# SET current month, using 3-letter abbreviation
current_month <- "Apr" #first calc'd in Mar, then updated/re-run in Apr
# SET current year
current_year <- "2026"

# set timeout value for when download.file will stop; default is 60 seconds
#   and this is too short for some of the larger protected areas files; we will
#   change to 600, but you can increase further if needed
getOption('timeout') # check what you have right now
options(timeout=600) # set to new value

# download protected areas layers
pa_list <- list()
for(i in 1:length(target_countries_short)){
  
  # set up file paths
  shp_path <- paste0("https://d1gam3xoknrgr2.cloudfront.net/current/WDPA_WDOECM_",
                     current_month,current_year,"_Public_",target_countries_short[i],
                     "_shp.zip")
  dest_dir <- file.path(main_dir,gis_dir,pa_dir)
  
  print(paste0("---Getting protected areas for ",target_countries_short[i],"---"))
  
  # download from web
  print("Downloading")
  if(grepl('http',shp_path)){
    dest <- paste0(dest_dir,"/",basename(shp_path))
    utils::download.file(shp_path, destfile = dest)
  }
  
  # unzip file downloaded
  print("Unzipping main download")
  if(grepl('.tgz$|.tar.gz$',dest)){
    utils::untar(dest, exdir = dest_dir)
  } else if(grepl('.zip$',dest)){
    utils::unzip(dest, exdir = dest_dir)
  } else{
    stop('Unsupported filetype')
  }
  
  # each protected areas download is split into three shapefiles;  
  #   we now unzip and read in each
  n <- 0
  shapes <- list()
  while(n < 3){
    path_now <- paste0(gsub(".zip","",dest),"_",n,".zip")
    dest_dir_now <- gsub(".zip","",path_now)
    dir.create(dest_dir_now)
    print(paste0("Unzipping part ",n))
    if(grepl('.tgz$|.tar.gz$',path_now)){
      utils::untar(path_now, exdir = dest_dir_now)
    } else if(grepl('.zip$',path_now)){
      utils::unzip(path_now, exdir = dest_dir_now)
    } else{
      stop('Unsupported filetype')
    }
    print(paste0("Reading in part ",n))
    shp_path <- paste0(gsub(".zip","",dest_dir_now),"/",
                       gsub(".zip","",basename(dest)),"-polygons.shp")
    temp_shape <- vect(shp_path)
    shapes[[n+1]] <- temp_shape
    n <- n + 1
  }
  
  # combine all shapefiles
  print("Combining into one shapefile")
  one_file <- Reduce(rbind,shapes)
  
  # add as item to list of country-level PAs
  pa_list[[i]] <- one_file
  
}

if(make_maps){
  # merge all PAs
  # we only need this for the map; for calculations we iterate instead
  # these functions can take a while...
  all_pa <- Reduce(rbind,pa_list)
}
rm(shapes,one_file,temp_shape,i,n)

# if you'd like, you can remove local downloads:
#unlink(file.path(main_dir,gis_dir,pa_dir), recursive = TRUE)

################################################################################
# Read in and prep world ctrys and ecoregions polygon data
################################################################################

# depending on the scale/region of your analysis, choose the ecoregion layer
#   you'd like to use (download instructions in 1-prep_gis_layers.R)...

###
### NEED TO TROUBLESHOOT ECOREGION FILES/ACCESS!!!! ###
###

## Global terrestrial ecoregions from The Nature Conservancy
#ecoregions <- vect(file.path(main_dir,gis_dir,"Terrestrial_Ecoregions",
#                             "Terrestrial_Ecoregions.shp"))
## Ecoregions of North America (Canada, US, Mexico), Level III, from the EPA
#ecoregions <- vect(file.path(main_dir,gis_dir,"NA_CEC_Eco_Level3",
#                             "NA_CEC_Eco_Level3.shp"))
## Ecoregions of the Continental US, Level IV (finest level), from the EPA
#ecoregions <- vect(file.path(main_dir,gis_dir,"us_eco_l4_state_boundaries",
#                             "us_eco_l4.shp"))

### To access files outside working directory, use function file.path, e.g.:
#path <- "C:/temp/data folder"
#filename <- "datastuff.csv"
#fullname <- file.path(path, filename)
#fullname
## 2017 Ecoregion dataset (stored outside repo!)
eco_path <- "/Users/sreilly/Documents/School/NU/Artocarpus/WWF_TerrestrialEcoregions"
ecoregions <- vect(file.path(eco_path, "wwf_terr_ecos.shp"))
#ecoregions <- st_read(file.path(eco_path,"Ecoregions2017.shp"))
#st_read instead of vect also works for bringing in shp,
#but then error pops up for "project"???

# read in world countries layer created in 1-prep_gis_layers.R
# this will be used to clip buffers so they're not in the water
world_poly_clip <- vect(file.path(main_dir,gis_dir,"world_countries_10m",
                                  "world_countries_10m.shp"))

#check validity of world_poly_clip (closed linestring errors down the way when trying to map results)
#terra::makeValid(world_poly_clip)

if(make_maps){
  
  # read in world countries layer from rnaturalearth package
  # this is for adding as a map layer
  world_poly_map <- ne_countries(scale = 50, type = "countries", 
                                 returnclass = "sf")
  
  # optionally, if you'd like to have state borders on your map:
  # read in state polygons for target countries using rnaturalearth package
  # country_ls <- list()
  # for(i in 1:length(target_countries)){
  #   country_ls[[i]] <- ne_countries(country=target_countries[i],returnclass = "sf")
  #   print(target_countries[i])
  # }
  # merge all state polygons
  #country_boundaries <- Reduce(rbind,country_ls)
  
  # prep ecoregions for mapping
  # transform ecoregion polygons to point projection, for mapping
  #eco_map <- st_transform(ecoregions,crs = '+proj=longlat +datum=WGS84')
  eco_map <- project(ecoregions, pt.proj)
  # select realm of interest; keep only ecoregions in that realm; this helps
  # with the mapping palette and size of output map
  #   OPTIONS:
  #     "Australasia" (AA) "Antarctic" (AN)  "Afrotropic" (AT) "Indo-Malay" (IM)
  #     "Nearctic" (NA)   "Neotropic" (NT)  "Oceania"  (OC)   "Palearctic" (PA)
  eco_map <- eco_map[eco_map$REALM == "AA" | 
                       eco_map$REALM == "OC" |
                       eco_map$REALM == "PA" |
                       # eco_map$REALM == "NT" |
                       #  eco_map$REALM == "AT" |
                       eco_map$REALM == "IM" ,]
  # the global ecoregions layer does not have major lakes cut out, so we'll do 
  #   that; takes a little while; you can skip if needed
  #eco_map <- st_crop(eco_map,world_poly_clip)
  eco_map <- crop(eco_map, world_poly_clip)
  # if you're using more than one realm and/or have concerns about the maps
  #   being too large, crop ecoregions by state layer as well
  # eco_map <- crop(eco_map,country_boundaries)
  # make sf object instead of terra, for input into leaflet
  eco_map <- st_as_sf(eco_map)
  
  # create ecoregion color palette, based on manually-selected 'seed colors'
  # P.S. apparently the seed colors don't make much of a difference:
  #   https://cran.r-project.org/web/packages/Polychrome/vignettes/creatingPalettes.html
  # Every time you run this section it creates a new palette; if you
  #   want the same color ecoregions for every taxon, run them all in one go;
  #   if you don't like the ecoregion colors, run this again or edit it
  ## NOTE that if you have a smaller set of ecoregions, you can also use an 
  #   online color-picker (there are lots) to simply choose a full of colors 
  #   you want instead of using the createPalette function
  eco_pal_colors <- createPalette(length(unique(eco_map$ECO_ID)),
                                  seedcolors = c("#ba3c3c","#ba7d3c","#baab3c",
                                                 "#3ca7ba","#3c6aba","#573cba",
                                                 "#943cba","#ba3ca1","#ba3c55"),
                                  range = c(5,45), target = "normal", M=50000)
  swatch(eco_pal_colors)
  eco_pal_colors <- as.vector(eco_pal_colors)
  eco_pal <- colorFactor(eco_pal_colors,eco_map$ECO_ID)
  
}

################################################################################
## Calculate & map geographic and ecological coverage of ex situ collections
################################################################################

# start summary table for analysis results
# we add each target taxon as we go along
# note that the formatting of this table was created as an easy input for a
#   table in a final report; you may want to format differently (split out
#   cell contents that are concatenated) if using for different output
summary_tbl <- data.frame(
  taxon = "start",
  geo_sm = "start", geo_md = "start",	geo_lg = "start",
  eco_sm = "start", eco_md = "start", eco_lg = "start",
  EOO = "start",
  stringsAsFactors=F)

### CYCLE THROUGH TARGET TAXA TO CALCULATE EX SITU COVERAGE

for(i in 1:length(target_taxa)){
  
  ## can test with one taxon first if you'd like - skip loop line above and
  ##  uncomment next line
  #i <- 16 #for A. elasticus as test taxon
  #i = 7 #for updating just A. borneensis
  
  # print progress
  cat("\nStarting", target_taxa[i], "\n")
  
  ### READ IN AND PREP POINT DATA
  
  ## read in occurrence points (includes pts within and outside PAs)
  insitu_pt <- read.csv(file.path(main_dir,occ_dir,standardized_occ,data_in,
                                  paste0(target_files[i],".csv")), 
                        na.strings=c("","NA"), stringsAsFactors = F)
  nrow(insitu_pt)
  
  #To avoid mapping errors w/ create.buffers while preserving calculations
  #need to filter out some ex-situ pts that came through without proper lat/long
  insitu_pt <- insitu_pt %>%
    filter(decimalLatitude!="NA")
  nrow(insitu_pt)
  
  ### CALCULATE EOO (Extent of Occurrence on the IUCN Red List; convex hull)
  
  # make points into vector spatial object
  spat_pts <- vect(insitu_pt, geom=c("decimalLongitude", "decimalLatitude"),
                   crs=pt.proj, keepgeom=FALSE)
  spat_pts.calc <- project(spat_pts,calc.proj)
  # calculate area of convex hull in km2
  hull_insitu <- convHull(spat_pts.calc)
  hull_area <- expanse(hull_insitu)/1000000
  print(paste("EOO:",round(hull_area,0),"km²"))
  
  ### CREATE DATA SUBSET WITH ONLY POINTS IN PAs
  
  # create subset with just points inside PAs
  PA_pt <- insitu_pt %>% filter(PTinPA == "InsidePA")
  # print number of individuals in PAs with lat-long data
  print(paste("Number of occurence points inside protected areas:",
              nrow(PA_pt)))
  
  # if no points inside PAs, skip calculations and create map without those elements
  if(nrow(PA_pt) == 0){
    print("No points inside protected areas; skipping buffer calculations")
    
    # add text results to summary table
    summary_add <- data.frame(
      taxon = target_taxa[i],
      geo_sm = "0%", geo_md = "0%",	geo_lg = "0%",
      eco_sm = "0%", eco_md = "0%", eco_lg = "0%",
      EOO = round(hull_area,0),
      stringsAsFactors=F)
    summary_tbl[i,] <- summary_add
    
    if(make_maps){
      # create buffers around in situ points, for mapping
      insitu_buff <- sf::st_as_sf(create.buffers(insitu_pt,med_buff,pt.proj,
                                                 pt.proj,world_poly_clip))
      # create map
      map <- map.no.exsitu(target_taxa[i],eco_map,insitu_buff,#state_boundaries,
                           insitu_pt); map
      # save map
      htmlwidgets::saveWidget(map,file.path(main_dir,analysis_dir,maps_out,
                                            paste0(target_files[i],
                                                   "__protected_areas_ecogeo_coverage_map",
                                                   ".html")))
    }
  } else {
    
    ### PREP PAs LAYER FOR USE IN BUFFER CREATION/CROPPING
    
    #add buffer around occurrence pts & crop PAs to that buffer
    occ_buff2 <- create.buffers(insitu_pt,100000,pt.proj,pt.proj,world_poly_clip)
    pa_crop2 <- mask(all_pa,occ_buff2)
    
    #aggregate PAs so that there are not multiple on top of each other
    pa_crop2 <- aggregate(pa_crop2,by="ISO3")
    
    # #encountering repeated error: TopologyException: side location conflict at
    # #   11187707.249152906 1126867.7274270148. This can occur if the input 
    # #   geometry is invalid.
    # 
    # #ergo will run test for validity:
    # terra::is.valid(pa_crop2)
    # 
    # #all were valid, so will then try again after projecting with calc.proj
    # pa_crop2_test <- project(pa_crop2,calc.proj)
    # terra::is.valid(pa_crop2_test)
    # 
    # #this shows several invalid polygons, so next trying a 0 buffer to correct
    # pa_crop2_test2 <- terra::buffer(pa_crop2_test, 0)
    # 
    # #then check validity again
    # terra::is.valid(pa_crop2_test2)
    # 
    # #yay this appears to have worked!!
    # #so need to edit create.buffers.pas function to include these parallel/bonus steps
    
    # #now showing fresh error: TopologyException: side location conflict at
    # #   9708792.7028388176 758881.07384809991. This can occur if the input
    # #   geometry is invalid.
    # 
    # #ultimate correction method: boundary2_buff0_ag <- terra::aggregate(buffer(boundary2_proj,0))

    
    ### CALCULATE ECO-GEO COVERAGE USING POINTS IN PAs
    
    # Note you could also make this section into a loop based on the number
    #   of different-sized buffers you'd like to test
    
    ## Geographic Coverage
    cat("GEOGRAPHIC COVERAGE\n")
    # calculate area based on large buffers
    geo_coverage_lg <- compare.buff.area(insitu_pt,PA_pt,large_buff,
                                         pt.proj,calc.proj,world_poly_clip,pa_crop2)
    # calculate area based on medium buffers
    geo_coverage_md <- compare.buff.area(insitu_pt,PA_pt,med_buff,
                                         pt.proj,calc.proj,world_poly_clip,pa_crop2)
    # calculate area based on small buffers
    geo_coverage_sm <- compare.buff.area(insitu_pt,PA_pt,small_buff,
                                         pt.proj,calc.proj,world_poly_clip,pa_crop2)
    
    ## Ecological Coverage
    cat("ECOLOGICAL COVERAGE\n")
    ##  change the function based on the ecoregions you want to use:
    ##    compare.ecoGlobal.count
    ##    compare.ecoNorthAm.count
    ##    compare.ecoUS.count
    # count ecoregions under large buffers
    eco_coverage_lg <- compare.ecoGlobal.count(insitu_pt,PA_pt,large_buff,
                                               pt.proj,calc.proj,ecoregions,
                                               world_poly_clip,pa_crop2)
    # count ecoregions under medium buffers
    eco_coverage_md <- compare.ecoGlobal.count(insitu_pt,PA_pt,med_buff,
                                               pt.proj,calc.proj,ecoregions,
                                               world_poly_clip,pa_crop2)
    # count ecoregions under small buffers
    eco_coverage_sm <- compare.ecoGlobal.count(insitu_pt,PA_pt,small_buff,
                                               pt.proj,calc.proj,ecoregions,
                                               world_poly_clip,pa_crop2)
    
    ## Summary Table
    # add text results to summary table
    summary_add <- data.frame(
      taxon = target_taxa[i],
      geo_sm = geo_coverage_sm,
      geo_md = geo_coverage_md,
      geo_lg = geo_coverage_lg,
      eco_sm = eco_coverage_sm,
      eco_md = eco_coverage_md,
      eco_lg = eco_coverage_lg,
      EOO = round(hull_area,0),
      stringsAsFactors=F)
    summary_tbl[i,] <- summary_add
    
    ### CREATE MAP
    
    if(make_maps){
      
      # prep buffer layers for mapping
      insitu_buff <- st_as_sf(create.buffers(insitu_pt,med_buff,
                                             pt.proj,pt.proj,world_poly_clip))
      PApt_buff <- st_as_sf(create.buffers.pas(PA_pt,med_buff,
                                             pt.proj,pt.proj,world_poly_clip,pa_crop2))
      
      #prep points-in-PA points for mapping
      PApt <- PA_pt
      
      # # split point-in-PA data by number of individuals, to use different symbols
      # PApt1 <- PA_pt %>% arrange(individualCount) %>%
      #   filter(individualCount < few_indiv)
      # PApt2 <- PA_pt %>% arrange(individualCount) %>%
      #   filter(individualCount >= few_indiv & individualCount < many_indiv)
      # PApt3 <- PA_pt %>% arrange(individualCount) %>%
      #   filter(individualCount >= many_indiv)
      
      # create buffers around in situ points, for mapping
      insitu_buff <- sf::st_as_sf(create.buffers(insitu_pt,med_buff,pt.proj,
                                                 pt.proj,world_poly_clip))
      # create map
      map <- map.insitu.pa(target_taxa[i],eco_map,insitu_buff,
                        PApt_buff,PApt,insitu_pt); map
      # save map
      htmlwidgets::saveWidget(map,file.path(main_dir,analysis_dir,maps_out,
                                            paste0(target_files[i],
                                                   "__protected_areas_ecogeo_coverage_map",
                                                   ".html")))
    } 
  }
}

## write summary table
summary_tbl
write.csv(summary_tbl, file.path(main_dir,analysis_dir,
                                 paste0("protected_areas_ecogeo_coverage_",Sys.Date(),".csv")),
          row.names = F)  
