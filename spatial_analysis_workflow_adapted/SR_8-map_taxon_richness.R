#### Primary Metadata ####
### SR version of 8-map_taxon_richness.R
### Original Author: Emily Beckman Bruns & Kate Good
### Supporting institutions: The Morton Arboretum
### Funding: 
#   -- Institute of Museum and Library Services (IMLS MFA program grant
#        MA-30-18-0273-18 to The Morton Arboretum)
#   -- NSF (award 1759759 to The Morton Arboretum)
### Original: Last Updated: June 2023 ; first written August 2022
### Original: R version 4.3.0
### SR: Last Updated: April 2025
### SR: R version 4.5.0

### DESCRIPTION:
  ## This script creates taxon richness maps at the country level (section 1) 
  #   and the state level (section 2). It could also be developed to create 
  #   taxon richness maps using other boundaries such as counties, ecoregions, 
  #   Key Biodiversity Areas (KBAs), Alliance for Zero Extinction (AZE) areas, 
  #   etc. The maps can also be edited to fit the formatting you would like...
  #   color, border weight, background tiles, etc.

### INPUTS:
  ## target_taxa_with_synonyms.csv
  #   If you ran 1-get_taxa_metdata.R and would like to map at the country level,
  #   you can use the target_taxa_with_synonyms.csv file
  ## occurrence point data
  #   If you're mapping at the state level, the script currently reads in 
  #   occurrence point data from 7-filter_occurrence_points.R 
  #   (taxon_points_final folder) to determine the number of taxa in each state;
  #   but you could also use occurrence points in a different format and edit 
  #   the code a little.
  ## (optional) geopolitical boundaries shapefile(s)
  #   Currently this script use country and state features from the rnaturalearth 
  #   package. But, if you would like to use other boundaries, you'll need to 
  #   have them as inputs.

### OUTPUTS:
  ## taxon_richness_maps (folder)
  #   If you run section 1: 
  #     Country-level taxon richness maps (HTML) for:
  #     - all taxa: country-level_taxon_richness_ALL.html
  #     - threatened taxa: country-level_taxon_richness_THREATENED.html
  #     - endemic taxa: country-level_taxon_richness_ENDEMIC.html
  #     [if there are no taxa in one of these subset, that map is skipped]
  #   If you run section 2: 
  #     State-level taxon richness maps (HTML), one for each country that has 
  #     your target taxa (e.g. state-level_taxon_richness_Mexico.html)

#### Workflow/Workspace Prep ####
################################################################################
# Load libraries
################################################################################

# load packages
my.packages <- c('tidyverse','sf','RColorBrewer','leaflet','leaflet.extras','rnaturalearth',
                 'countrycode','webshot','terra')#,'phyloraster','phylobase')
  # versions I used (in the order listed above): 2.0.0, 1.0-13, 1.1-3, 2.1.2, 0.3.3, 1.5.0 #original line--needs replacement
#install.packages (my.packages) #Turn on to install current versions
lapply(my.packages, require, character.only=TRUE)
rm(my.packages)

################################################################################
# Create functions
################################################################################

# function to create table of taxon richness and join to polygon data, for mapping
richness.countries <- function(df,polygons){
  # see max number of country codes for one taxon
  count_codes <- sapply(df$all_native_dist_iso2,function(x) str_count(x, pattern = "; "))
  # create an array of separated country codes
  iso_a2 <- str_split_fixed(df$all_native_dist_iso2, "; ", n = (max(count_codes)+1))
  # sum to calculate richness
  richness <- as.data.frame(table(iso_a2))
  # merge polygons with taxon richness data
  merged <- sp::merge(polygons,richness)
  # return shapefile with taxon richness added
  return(merged)
}

# create leaflet map for country-level taxon richness
carto_key <- "cb1_5gvz_1_7b87c02a77d86979e1a2ad3f"

map.countries <- function(countries,title,legend_text,legend_labels,pal,
                          my_lat,my_long,my_zoom){
  map <- leaflet() %>%
    # add background for the map; see additional background options here:
    #		https://leaflet-extras.github.io/leaflet-providers/preview/
    #addProviderTiles("CartoDB.PositronNoLabels") %>% #original needs API key to use now!!
      #Esri.WorldGrayCanvas is another option, but has conflicting labels still
    addTiles(urlTemplate = paste0("https://{s}.basemaps.cartocdn.com/light_nolabels/{z}/{x}/{y}{r}.png?key=",
        carto_key),
      attribution = '&copy; <a href="https://www.openstreetmap.org/copyright">OpenStreetMap</a> contributors &copy; <a href="https://carto.com/attributions">CARTO</a>',
      options = tileOptions(subdomains = "abcd", maxZoom = 20)) %>%
    # add countries to map
    addPolygons(data = countries,
                color = "grey", weight = 1.5, opacity = 1,
                fillColor = ~pal(countries$Freq), fillOpacity = 1) %>%
    # add legend with number of taxa represented by each color
    addLegend(values = countries$Freq,
              pal = pal, opacity = 1,
              title = legend_text,
              labFormat = function(type, cuts, p) {paste0(legend_labels)},
              position = "bottomright") %>%
    # add title
    addControl(title, position = "topright") %>%
    # set center coordinate and zoom level of the output map
    setView(lat = my_lat, lng = my_long, zoom = my_zoom)
  
  return(map)
}


# create leaflet map for state/province-level taxon richness
map.states <- function(state_richness,states_all,title,legend_text,
                       legend_labels,pal,centroids){
  map <- leaflet() %>%
    # add background for the map; see additional background options here:
    #		https://leaflet-extras.github.io/leaflet-providers/preview/
    #addProviderTiles("CartoDB.PositronNoLabels") %>% #API key (and alt tile import method) now req'd
    addTiles(urlTemplate = paste0("https://{s}.basemaps.cartocdn.com/light_nolabels/{z}/{x}/{y}{r}.png?key=",
                                  carto_key),
             attribution = '&copy; <a href="https://www.openstreetmap.org/copyright">OpenStreetMap</a> contributors &copy; <a href="https://carto.com/attributions">CARTO</a>',
             options = tileOptions(subdomains = "abcd", maxZoom = 20)) %>%
    # add state/province taxon richness to map
    addPolygons(data = state_richness,
                stroke = FALSE,
                fillColor = ~pal(state_richness$Freq), fillOpacity = 1) %>%
    # add all state/province borders
    addPolygons(data = states_all,
                color = "grey", weight = 1.5, opacity = 1,
                fillOpacity = 0) %>%
    # add labels for number of taxa per state
    addLabelOnlyMarkers(data = state_richness,
                        lng = ~longitude, lat = ~latitude, 
                        label = ~Freq,
                        labelOptions = 
                          labelOptions(noHide = TRUE, textOnly = TRUE,
                                       # can change the text size as needed!
                                       textsize = "12px", 
                                       style = list("font-weight" = "bold"))) %>%
    # add legend with number of taxa represented by each color
    addLegend(values = state_richness$Freq,
              pal = pal, opacity = 1,
              title = legend_text,
              labFormat = function(type, cuts, p) {paste0(legend_labels)},
              position = "bottomright") %>%
    # add title
    addControl(title, position = "topright")

  return(map)
}


################################################################################
# Set working directory
################################################################################

# use 0-set_working_directory.R script:
  # update to your path
source("/Users/sreilly/Documents/School/NU/Artocarpus/artocarpus-conservation-gap-analysis/spatial-analysis-workflow/SR_0-set_working_directory.R")

# create folder for output data
data_out <- "taxon_richness_maps"
if(!dir.exists(file.path(main_dir,analysis_dir,data_out)))
  dir.create(file.path(main_dir,analysis_dir,data_out), 
             recursive=T)


################################################################################
#### 1. Country-level taxon richness ####
################################################################################

## note that these calculations are based on native countries for each target 
##  taxon, based on the native countries of occurrence pulled in script
##  1-get_taxa_metadata.R, which gets countries listed in IUCN Red List
##  assessments, BGCI's GlobalTreeSearch database, and any manual edits you add. 
##  Native countries are NOT pulled from the taxon's occurrence points; if you'd
##  like to do that, reference section 2 and create a new section as needed

# read in world countries layer from rnaturalearth package
world_polygons <- ne_countries(scale = 50, type = "countries", 
                               returnclass = "sf")

#patch in iso_a2_eh value for iso_a2 value regarding TW specifically
world_polygons2 <- world_polygons
world_polygons2$iso_a2[world_polygons2$admin == "Taiwan"] <- "TW"


# read in target taxa list with native countries added in 1-get_taxa_metadata.R
taxon_list <- read.csv(file.path(main_dir,taxa_dir,"target_taxa_with_synonyms.csv"), 
                       header=T, colClasses="character",na.strings=c("","NA"))
# keep just our accepted taxa
taxon_list <- taxon_list %>% filter(taxon_name_status == "accepted")


### calculate and map country-level taxon richness using functions we created above
# note you can do this for all taxa, or for subsets, as desired; below we create
#   maps for taxa assesses as Threatened on the IUCN Red List and endemic taxa;
#   change as you like!


####
## country-level richness for ALL taxa
####

## calculate richness
ctry_richness_all <- richness.countries(taxon_list,world_polygons2) #updated to world_polygons2 to account for TW
## title text for map
my_title <- "Country-level richness (all taxa)"
## text for legend title
my_legend_title <- paste0("Number of native","<br/>"," target taxa")
## color bins and labels
  # can look at distribution of data to inform bins
hist(ctry_richness_all$Freq,breaks=30,xlim=c(0,40),xaxp=c(0,40,20),ylim=c(0,15))
  # BASED ON YOUR DATA, assign bin breaks and labels 
  #   most color palettes work will with max of 9 bins (not counting Inf)
  # you'll need to decide if you want to use natural breaks, even, exponential, etc.
bins <- c(1,2,4,6,8,10,12,14,16,Inf)
my_legend_labels <- c("1","2-3","4-5","6-7","8-9","10-11","12-13","14-15","16+")
  # create color palette
  #   see palette options by running display.brewer.all()
my_palette <- colorBin(palette = "YlGnBu", bins = bins,
                                domain = ctry_richness_all$Freq, 
                                reverse = F, na.color = "white")
## create map
map_richness_all <- map.countries(ctry_richness_all,my_title,my_legend_title,
                                  my_legend_labels,my_palette,
                                  # center lat and long of map, plus zoom level.
                                  # these are important if you want to save
                                  #   automatically as a PNG (line 219-222), but 
                                  # YOU WILL NEED TO PLAY WITH THESE TO GET RIGHT
                                  6, 127, 3) #these values center things around the Philippines,
                                  #with a zoom around S/SEA & some pacific islands
## view map
map_richness_all
## save map as HTML (interactive)
htmlwidgets::saveWidget(map_richness_all,
                        file.path(main_dir,analysis_dir,data_out,
                                  "country-level_taxon_richness_ALL.html"))
## optionally, save screenshot of map (PNG)
webshot(file.path(main_dir,analysis_dir,data_out,
                  "country-level_taxon_richness_ALL.html"), 
        file.path(main_dir,analysis_dir,data_out,
                  "country-level_taxon_richness_ALL.png"))

#plotting frequencies of ctry-lvl species richness
#   numbers derived from ctry_richness_all$Freq
ctry_richness_freq <- c(3,18,1,13,1,2,3,39,7,6,1,5,2,1,7,1,2,37,2,
                                1,9,14,2,2,14,17,11)
ctry_richness_freq <- tibble(ctry_richness_freq)
ctry_richness_freq$num_spp <- ctry_richness_freq$ctry_richness_freq
ctry_richness_freq <- ctry_richness_freq %>% 
  dplyr::select(num_spp)
head(ctry_richness_freq)
ggplot(ctry_richness_freq,aes(x=num_spp)) +
  geom_bar(stat = "count", fill = "darkblue", alpha = 0.85, color = "grey15",
           linetype = 1, linewidth = 0.2) +
  #scale_y_continuous(breaks = c(0,1,2,3,4,5,6), limits = c(0,6.5), expand=c(0,0.005)) +
  scale_y_continuous(n.breaks = 7, limits = c(0,6), expand = c(0,0.02)) +
  #scale_x_continuous(breaks = c(0,5,10,15,20,25,30,35,40), limits = c(0,40.5), expand=c(0,0.005)) +
  scale_x_continuous(n.breaks = 10, limits = c(0,40),expand = c(0,0.02)) +
  xlab("Native species richness\n(unique taxa per geographic unit)") +
  ylab("Count of units") +
  practical_theme() +
  theme(axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 9),
        axis.title = element_text(size = 10.5, face = "bold"))
#export at 500x380 (ish)

#updated version (for presentation)
ggplot(ctry_richness_freq,aes(x=num_spp)) +
  geom_bar(stat = "count", fill = "darkblue", alpha = 0.85, color = "navyblue",
           linetype = 1, linewidth = 0.2) +
  #scale_y_continuous(breaks = c(0,1,2,3,4,5,6), limits = c(0,6.5), expand=c(0,0.005)) +
  scale_y_continuous(breaks = c(0,1,2,3,4,5,6), limits = c(0,6.25), expand = c(0,0.02)) +
  #scale_x_continuous(breaks = c(0,5,10,15,20,25,30,35,40), limits = c(0,40.5), expand=c(0,0.005)) +
  scale_x_continuous(n.breaks = 10, limits = c(0,41),expand = c(0,0.02)) +
  xlab("Native species richness\n(unique taxa per geographic unit)") +
  ylab("Count of units") +
  practical_theme() +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 16, face = "bold"))
#export at 500x400 (ish)
#export at 800x560 (ish)

####
## country-level richness for THREATENED taxa
####

# select IUCN Red List Threatened taxa
threatened_taxa <- taxon_list %>%
	filter(rl_category == "critically endangered" | 
	       rl_category == "endangered" |
	       rl_category == "vulnerable")
if(nrow(threatened_taxa)>0){
  # reference comments in first section as needed; removed here since the same process
  ctry_richness_threatened <- richness.countries(threatened_taxa,world_polygons)
  my_title <- "Country-level richness (IUCN threatened taxa)"
  my_legend_title <- paste0("Number of native,","<br/>","threatened target taxa")
  hist(ctry_richness_threatened$Freq,breaks=10,xlim=c(0,10),ylim=c(0,10))
  bins <- c(1,2,3,4,5,Inf)
  my_legend_labels <- c("1","2","3","4","5+")
  my_palette <- colorBin(palette = "YlGnBu", bins = bins,
                         domain = ctry_richness_threatened$Freq, 
                         reverse = F, na.color = "white")
  map_richness_threatened <- map.countries(ctry_richness_threatened,my_title,
                                           my_legend_title,my_legend_labels,
                                           my_palette,
                                           8, 120, 3)
  map_richness_threatened
  htmlwidgets::saveWidget(map_richness_threatened,
                          file.path(main_dir,analysis_dir,data_out,
                                    "country-level_taxon_richness_THREATENED.html"))
} else { print("You have no IUCN Red List Threatened taxa") }

#alt map for presentation
ctry_richness_threatened <- richness.countries(threatened_taxa,world_polygons)
my_title <- "Country-level richness (IUCN threatened taxa)"
my_legend_title <- paste0("Number of native,","<br/>","threatened target taxa")
hist(ctry_richness_threatened$Freq,breaks=10,xlim=c(0,10),ylim=c(0,10))
bins <- c(1,2,3,4,5,6,Inf)
my_legend_labels <- c("1","2","3","4","5","6+")
my_palette <- colorBin(palette = "YlGnBu", bins = bins,
                       domain = ctry_richness_threatened$Freq, 
                       reverse = F, na.color = "white")
map_richness_threatened <- map.countries(ctry_richness_threatened,my_title,
                                         my_legend_title,my_legend_labels,
                                         my_palette,
                                         8, 120, 3)
htmlwidgets::saveWidget(map_richness_threatened,
                        file.path(main_dir,analysis_dir,data_out,
                                  "country-level_taxon_richness_THREATENED2.html"))

ctry_richness_threatened_freq <- c(1,4,1,5,9,2,1,2,1,10,1,2,3,4,2)
ctry_richness_threatened_freq <- tibble(ctry_richness_threatened_freq)
ctry_richness_threatened_freq$num_spp <- ctry_richness_threatened_freq$ctry_richness_threatened_freq
ctry_richness_threatened_freq <- ctry_richness_threatened_freq %>% 
  dplyr::select(num_spp)
head(ctry_richness_threatened_freq)
ggplot(ctry_richness_threatened_freq,aes(x=num_spp)) +
  geom_bar(stat = "count", fill = "darkblue", alpha = 0.85, color = "grey15",
           linetype = 1, linewidth = 0.2) +
  scale_y_continuous(breaks = c(0,1,2,3,4,5), limits = c(0,5.5), expand = c(0,0.02)) +
  scale_x_continuous(breaks = c(0,2,4,6,8,10), limits = c(0,11),expand = c(0,0.02)) +
  xlab("Native threatened species richness\n(unique taxa per geographic unit)") +
  ylab("Count of units") +
  practical_theme() +
  theme(axis.text.x = element_text(size = 9.5),
        axis.text.y = element_text(size = 9.5),
        axis.title = element_text(size = 12, face = "bold"),
        aspect.ratio = 1)
#export at 800x800 (ish)

####
## country-level richness for ENDEMIC taxa
####

# select endemic taxa (only in one country)
endemic_taxa <- taxon_list %>% filter(nchar(all_native_dist_iso2) == 2)
if(nrow(endemic_taxa)>0){
  # reference comments in first section as needed; removed here since the same process
  ctry_richness_endemic <- richness.countries(endemic_taxa,world_polygons)
  my_title <- "Country-level richness (endemic taxa)"
  my_legend_title <- paste0("Number of endemic","<br/>","target taxa")
  hist(ctry_richness_endemic$Freq,breaks=10,xlim=c(0,10),ylim=c(0,10))
  bins <- c(1,2,3,4,5,6,Inf)
  my_legend_labels <- c("1","2","3","4","5","6+")
  my_palette <- colorBin(palette = "YlGnBu", bins = bins,
                         domain = ctry_richness_endemic$Freq, 
                         reverse = F, na.color = "white")
  map_richness_endemic <- map.countries(ctry_richness_endemic,my_title,
                                        my_legend_title,my_legend_labels,
                                        my_palette,
                                        6, 122, 3)
  map_richness_endemic
  htmlwidgets::saveWidget(map_richness_endemic,
                          file.path(main_dir,analysis_dir,data_out,
                                    "country-level_taxon_richness_ENDEMIC.html"))
} else { print("You have no endemic taxa") }

ctry_richness_endemic_freq <- c(4,3,1,1,5,1,8,2)
ctry_richness_endemic_freq <- tibble(ctry_richness_endemic_freq)
ctry_richness_endemic_freq$num_spp <- ctry_richness_endemic_freq$ctry_richness_endemic_freq
ctry_richness_endemic_freq <- ctry_richness_endemic_freq %>% 
  dplyr::select(num_spp)
head(ctry_richness_endemic_freq)
ggplot(ctry_richness_endemic_freq,aes(x=num_spp)) +
  geom_bar(stat = "count", fill = "darkblue", alpha = 0.85, color = "grey15",
           linetype = 1, linewidth = 0.2) +
  scale_y_continuous(breaks = c(0,1,2,3), limits = c(0,3.5), expand = c(0,0.02)) +
  scale_x_continuous(breaks = c(0,2,4,6,8), limits = c(0,9),expand = c(0,0.02)) +
  xlab("Endemic species richness\n(unique taxa per geographic unit)") +
  ylab("Count of units") +
  practical_theme() +
  theme(axis.text.x = element_text(size = 9.5),
        axis.text.y = element_text(size = 9.5),
        axis.title = element_text(size = 12, face = "bold"),
        aspect.ratio = 1)
#export at 800x800 (ish)

################################################################################
#### 2. State/province-level taxon richness ####
################################################################################

## In this section we find native states for each target taxon by looking at 
## which states the points fall within.

####BEFORE CAN RE-RUN THIS, NEED TO UPDATE taxon_points_final FILES####

# read in occurrence point files for all target taxa (output of 
#   7-filter_occurrence_points.R) and combine into one dataframe
taxon_files <- list.files(path=file.path(main_dir,occ_dir,standardized_occ,
                                         "taxon_points_final_pas"), 
                          ignore.case=FALSE, full.names=TRUE, recursive=TRUE)
taxon_dfs <- lapply(taxon_files, read.csv, header = T, na.strings = c("","NA"),
                   colClasses = "character")
all_pts <- Reduce(bind_rows, taxon_dfs)
# keep only the columns we really need
all_pts <- all_pts %>% 
  dplyr::select(taxon_name_accepted,decimalLatitude,decimalLongitude,
         latlong_countryCode,rl_category) %>% 
  mutate(rl_category = case_when(
    rl_category == "not threatened" ~ "near threatened",
    .default = as.character(rl_category)
  ))
  # note that we are just creating a map that includes all target taxa; if you 
  #   want threatened, endemic, etc. you'll need to filter for that here and run 
  #   again (be sure to change the file output name in the loop below or it will
  #   save over your previous version)

# make latitude and longitude numeric
all_pts$decimalLatitude <- as.numeric(all_pts$decimalLatitude)
all_pts$decimalLongitude <- as.numeric(all_pts$decimalLongitude)
# convert point data to a spatial object
all_pts_sf <- st_as_sf(all_pts, coords = c("decimalLongitude","decimalLatitude"),
                       crs = 4326)

# create list of all countries with target taxa
target_codes <- unique(all_pts$latlong_countryCode)
target_countries <- countrycode(target_codes, origin = "iso2c",
                                destination = "country.name.en")
  # if you get the error "No such country ___ in the data" when running the loop
  #   below, you'll need to figure out which country name rnaturalearth uses 
  #   and replace it in your list of target countries; the US needs this:
  target_countries[target_countries=="United States"] <- "United States of America"
  target_countries[target_countries=="Micronesia (Federated States of)"] <- "Federated States of Micronesia"
  target_countries[target_countries=="Myanmar (Burma)"] <- "Myanmar"
# see your list of target countries
target_countries
  ## ! you can manually remove countries if you don't want to map them !
  target_countries <- target_countries[ !target_countries == "Brazil"]
  target_countries <- target_countries[ !target_countries == "Mexico"]
  target_countries <- target_countries[ !target_countries == "Jamaica"]
  target_countries <- target_countries[ !target_countries == "Trinidad & Tobago"]
  target_countries <- target_countries[ !target_countries == "Peru"]
  target_countries <- target_countries[ !target_countries == "Hong Kong SAR China"]
  target_countries <- target_countries[ !target_countries == "Macao SAR China"]
  target_countries <- target_countries[ !target_countries == "Ecuador"]
  target_countries <- target_countries[ !target_countries == "United States of America"]
  target_countries <- target_countries[ !target_countries == "Costa Rica"]
  target_countries <- target_countries[ !target_countries == "Central African Republic"]
  target_countries <- target_countries[ !target_countries == "Cameroon"]
  target_countries <- target_countries[ !target_countries == "Cook Islands"]
  target_countries <- target_countries[ !target_countries == "Samoa"]
  target_countries <- target_countries[ !target_countries == "Seychelles"]
  target_countries <- target_countries[ !target_countries == "Fiji"]
  target_countries <- target_countries[ !is.na(target_countries)]
  
# create map text inputs for each country; can be the same or different, but
#   if you want them all to be the same you can skip the dataframe and assign
#   each to a variable as we did in section 1
  # dataframe has one row for each country; countries in the order listed in 
  #   target_countries:
map_input <- data.frame(
  country = target_countries,
  my_title = c("Taxon richness map for Indonesia",
               "Taxon richness map for Papua New Guinea",
               "Taxon richness map for Guam",
               "Taxon richness map for the Northern Mariana Islands",
               "Taxon richness map for Micronesia",
               "Taxon richness map for French Polynesia",
               "Taxon richness map for Bangladesh",
               "Taxon richness map for the Solomon Islands",
               "Taxon richness map for Palau",
               "Taxon richness map for Thailand",
               "Taxon richness map for Malaysia",
               "Taxon richness map for Singapore",
               "Taxon richness map for Brunei",
               "Taxon richness map for the Philippines",
               "Taxon richness map for Myanmar",
               "Taxon richness map for Cambodia",
               "Taxon richness map for Vietnam",
               "Taxon richness map for China",
               "Taxon richness map for Bhutan",
               "Taxon richness map for India",
               "Taxon richness map for Laos",
               "Taxon richness map for Nepal",
               "Taxon richness map for Sri Lanka",
               "Taxon richness map for Taiwan"),
  my_legend_title = c(paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa"),
                      paste0("Number of native","<br/>"," target taxa")),
  my_bins <- c("0,1,5,9,13,17,21,Inf", #Indonesia
               "0,1,2,3,4,5,6,Inf", #Papua New Guinea
               "0,1,2,Inf", #Guam
               "0,1,2,Inf", #Mariana Islands
               "0,1,Inf", #Micronesia
               "0,1,Inf", #French Polynesia
               "0,1,2,3,4,Inf", #Bangladesh
               "0,1,2,Inf", #Solomon Islands
               "0,1,Inf", #Palau
               "0,1,3,5,7,9,Inf", #Thailand
               "0,1,5,9,13,17,21,25,Inf", #Malaysia
               "0,1,4,7,10,Inf", #Singapore
               "0,1,3,5,7,Inf", #Brunei
               "0,1,2,4,5,6,7,8,Inf", #Philippines
               "0,1,2,Inf", #Myanmar
               "0,1,2,Inf", #Cambodia
               "0,1,2,3,4,Inf", #Vietnam
               "0,1,4,7,10,Inf", #China
               "0,1,Inf", #Bhutan
               "0,1,2,3,4,Inf", #India
               "0,1,2,Inf", #Laos
               "0,1,Inf", #Nepal
               "0,1,2,Inf", #Sri Lanka
               "0,1,2,Inf"), #Taiwan
               #"0,1,2,3,4,5,6,7,Inf",
               #"0,1,2,Inf",
               #"0,1,2,Inf",
               #"0,1,2,3,Inf"),
  my_legend_labels <- c('"0","1-4","5-8","9-12","13-16","17-20","20+"',#Indonesia
                        '"0","1","2","3","4","5","6+"',#Papua New Guinea
                        '"0","1","2+"',#Guam
                        '"0","1","2+"',#Mariana Islands
                        '"0","1+"',#Micronesia
                        '"0","1"',#French Polynesia
                        '"0","1","2","3","4+"',#Bangladesh
                        '"0","1","2+"',#Solomon Islands
                        '"0","1+"',#Palau
                        '"0","1-2","3-4","5-6","7-8","9+"',#Thailand
                        '"0","1-4","5-8","9-12","13-16","17-20","21-24","25+"',#Malaysia
                        '"0","1-3","4-6","7-9","10+"',#Singapore
                        '"0","1-2","3-4","5-6","7+"',#Brunei
                        '"0","1","2","3","4","5","6","7","8+"',#Philippines
                        '"0","1","2+"',#Myanmar
                        '"0","1","2+"',#Cambodia
                        '"0","1","2","3","4+"',#Vietnam
                        '"0","1-3","4-6","7-9","10+"',#China
                        '"0","1"',#Bhutan
                        '"0","1","2","3","4+"',#India
                        '"0","1","2+"',#Laos
                        '"0","1+"',#Nepal
                        '"0","1","2+"',#Sri Lanka
                        '"0",1","2+"') #Taiwan
                       # '"0",1","2","3","4","5","6","7+"',
                       # '"0","1","2+"',
                       # '"0","1","2+"',
                       # '"0",1","2","3+"')
)

## loop through each country to read in a shapefile, calculate richness, and map
  # currently a separate map is created for each country; if you'd like one
  #   map for all countries, could add a section in the loop that joins the  
  #   country features so all can be visualized together.
for(i in 1:nrow(map_input)){
  
  # read in shapefile for the country, with state boundaries; we use the 
  #   rnaturalearth package to get the data
  state_polygons <- ne_states(country=map_input$country[i], returnclass = "sf")
  
  # join taxa points to states shapefile
  pts_state <- st_join(all_pts_sf, state_polygons)
  
  # count the number of target taxa in each state
  state_richness_df <- pts_state %>%
    group_by(name,taxon_name_accepted) %>%
    count() %>% ungroup() %>%
    group_by(name) %>%
    summarize(Freq = n_distinct(taxon_name_accepted))
  
  # rejoin this this richness data with the states shapefile
  state_richness <- st_join(state_polygons,state_richness_df)
  # replace NA values with 0
  state_richness$Freq[is.na(state_richness$Freq)] <- 0
  
  cat(paste0("--Number of taxa in states/provinces in ",map_input$country[i],": "))
  cat(sort(unique(state_richness$Freq)),"\n")
  
  # create palette for map; we'll use the same for every country
  my_palette <- colorBin(palette = "Greens", 
                         bins = as.numeric(unlist(strsplit(map_input$my_bins[i],split=","))),
                         domain = state_richness$Freq, 
                         reverse = F, na.color = "white")

  # create map
  map_richness <- map.states(state_richness,state_polygons,
                             map_input$my_title[i],
                             map_input$my_legend_title[i],
                             gsub("\"","",unlist(strsplit(map_input$my_legend_labels[i],split=","))),
                             my_palette, 
                             state_centroids)

  # save map
  htmlwidgets::saveWidget(map_richness,
                          file.path(main_dir,analysis_dir,data_out,
                                    paste0("state-level_taxon_richness_",
                                           gsub(" ","_",map_input$country[i]),
                                           ".html")))
  # print update
  cat("Created taxon richness map for ",map_input$country[i],"\n",sep="")
}


################################################################################
#### 3. Heat-map of taxon richness (TBD) ####
################################################################################

####SPECIES RICHNESS (and related) HEATMAPS--COME BACK LATER####

#####very rough first leaflet heatmap--all taxa#####

#can use leaflet.extras to generate ctry-level or regional heatmaps of species richness, perhaps?

leaflet(all_pts) %>% 
  addProviderTiles("CartoDB.PositronNoLabels") %>% 
  addHeatmap(
    lng = ~decimalLongitude,
    lat = ~decimalLatitude,
    radius = 15, #adjust radius for scale
    blur = 20, #smoothness
    max = 0.8 #intensity scaling
  )

#####set mapping/calculation standards#####

# define projections
#	points will be WGS84
pt.proj <- "+proj=longlat +datum=WGS84"
# for calculations, we need something with units in meters and equal area
calc.proj <- "+proj=eqearth +datum=WGS84"

#####notes on steps for zonal analysis--CAUSES R TO CRASH#####
##USEFUL SOURCES:
#   Morales-Rozo et al., 2024
#   Veach et al., 2017
#   Goettsch et al., 2019
#   Zair et al., 2021
#   Albuqyerque & Beier, 2015 (RWR metric value/application)
#   https://rpubs.com/jlehtoma/priocomp
#   Di Marco et al., 2016 (compromise grid size is 20-30km)

##KEY NOTES:
#   -Cannot use/run Zonation 5 software on MacOS (only Windows or Linux)
#   -Could consider potential calc/use fo weighted range size rarity, which "lowers the contribution
#     of wide ranging species to overall species richness and highlights the areas that
#     have a relatively high proportion of narrow range species" (Veach et al., 2017)

##ZONAL ANALYSIS STEPS
#first establish study area (subset world_countries_10m to just target ctrys)
#   this will be target_ctrys_map

# download world countries layer using rnaturalearth package; vect converts to
#   a terra object (SpatVector)
all_ctrys <- ne_countries(scale = 10, type = "countries", returnclass = "sf")
target_iso <- c("ID","MY","PH","TH","SG","CN","VN","PG") #starting with smaller subset of high diversity ctrys
study_ctrys <- all_ctrys %>% 
  filter(iso_a2 %in% target_iso)

study_ctrys_clip <- vect(study_ctrys)

# download layer of lakes using rnaturalearth package
lakes <- vect(ne_download(scale = 10, type = "lakes", category = "physical", 
                          returnclass = "sf"))
# remove lakes
study_ctrys_clip <- erase(study_ctrys_clip,lakes)
crs(study_ctrys_clip) <- pt.proj


# save file as backup
writeVector(study_ctrys_clip, file.path(main_dir,gis_dir,"study_countries_10m"),
            filetype = "ESRI Shapefile")

#then decide on area for raster cells, aka "units of analysis"
#   either equal area squares (size TBD) or perhaps by ecoregion extents
#   starting with equal area of 20km (in compromise range; size of sm buff from prior calcs)


study_area_template <- rast(ext(study_ctrys_clip), res = 0.01, crs = pt.proj)
values(study_area_template) <- 0
study_area_template <- mask(study_area_template,study_ctrys_clip)

plot(study_area_template)
lines(study_ctrys_clip)

# study_area_raster <- rasterize(study_ctrys_clip,study_area_template,background=0)
# 
# study_area_raster <- rasterize(study_ctrys_clip,study_area_template,field="ne_id",
#                                fun="mean",background=NA)
# #study_area_raster <- mask(study_area_raster,study_ctrys_clip)
# plot(study_area_raster)

#load occurrence pt data & rasterize taxa individually

head(all_pts)

occur_pts <- vect(all_pts,geom = c("decimalLongitude","decimalLatitude"),
                  crs = calc.proj)
taxa_list <- unique(occur_pts$taxon_name_accepted)
pa_layers <- lapply(taxa_list,function(sp){
  sp_points <- occur_pts[occur_pts$taxon_name_accepted == sp, ]
  rasterize(sp_points,study_area_template,fun = "count",background = 0) > 0
})
pa_stack <- rast(pa_layers)
# plot(pa_stack)
# lines(study_ctrys_clip)

#calculate rarity-weighted richness (RWR)
#   species' rarity characterized by the inverse of num of units in which it occurs

  #first calculate inverse range size (rarity weight)
inv.R <- inv.range(pa_stack)
  #then calculate weighted endemism/rarity weighted richness
rwr <- rast.we(pa_stack,inv.R)

  #then plot results
plot(rwr,main = "Rarity Weighted Richness")

#run zonal stats to aggregate RWR (total or mean w/in each zone)

#rank priority sites (higher values = higher priority)
#   AB 2015 steps:
#     -accummulate 5, 10, 15...60% sites with highest RWR values (where reached 99-100% spp coverage)
#     -at each 5% percentile, calculate S (spp represented 1+ times in that set of sites)
#     -plot S against sites (generate species curve)






#####weighted endemism (corrected)#####

###first attempted approach requires package biomapME:
##unfortunately the install process for the full package is breaking (HTTP error 401)??
# library(devtools)
# install_github("https://github.com/GregGuerin/biomapME", build_vignettes = TRUE, dependencies = FALSE)
# library(biomapME)
# help(biomapME)

##so would try alternative approach of manual work with script functions from Guerin et al. 2015
##except the dependency packages also cannot all be acquired (notably simba)

#####phyloraster weighted endemism#####
##therefore will give further attempt with phyloraster package?

#start with data prep

#load combined points and coordinates
head(all_pts)

#simplify via removal of A. altilis pts and reduction of cols to just taxon name, lat, and long
art_phylorast_prep <- all_pts %>% 
  dplyr::filter(taxon_name_accepted != "Artocarpus altilis") %>% 
  dplyr::select(taxon_name_accepted,decimalLongitude,decimalLatitude)

#then pivot to switch taxon info to presence/absence columns
art_phylorast_prep2 <- art_phylorast_prep %>% 
  pivot_wider(names_from = "taxon_name_accepted",
              values_from = "taxon_name_accepted",
              values_fill = 0,
              values_fn = function(x) 1)
view(art_phylorast_prep2)

#convert column names to standard needed for raster conversion
colnames(art_phylorast_prep2) <- gsub("Artocarpus ","Artocarpus_",colnames(art_phylorast_prep2))
colnames(art_phylorast_prep2) <- gsub("decimal","",colnames(art_phylorast_prep2))

#option to round lat and long values to standard length
# art_phylorast_prep2$Latitude <- round(art_phylorast_prep2$Latitude,5)
# art_phylorast_prep2$Longitude <- round(art_phylorast_prep2$Longitude,5)

#visualize (non) griddedness with plot
plot(art_phylorast_prep2[,1:2])

#convert to sf object that can subsequently be rasterized
art_phylorast_prep3 <- vect(art_phylorast_prep2, crs = pt.proj)
art_phylorast_prep3b <- project(art_phylorast_prep3,calc.proj)
  #st_as_sf(art_phylorast_prep2,coords = c("Longitude","Latitude"),crs = pt.proj)

#create template raster
phylorast_temp <- rast(ext(art_phylorast_prep3b),res=10000)
crs(phylorast_temp) <- crs(art_phylorast_prep3b)
#art_phylorast_prep3b <- rast(ext(art_phylorast_prep3),resolution = 0.01)

#rasterize
art_phylorast_prep4 <- rasterize(art_phylorast_prep3b,phylorast_temp,
                                 field="Artocarpus_altissimus",fun=max, touches = TRUE)
plot(art_phylorast_prep4)


#alternate approach to get raster from coords is lets.presab.points
#   take art_phylorast_prep and split into species list and long/lat list
#   reference: https://cran.r-project.org/web/packages/letsR/vignettes/A-guide-to-transform-species-distributions-into-a-presence-absence-matrix-based.html

#going to try taking out more spp to help with weird coordinate data if possible?
art_phylorast_prep_trim <- art_phylorast_prep %>% 
  dplyr::filter(decimalLongitude != -61.4298) #problematic A. camansi variable??

art_presab_spp <- art_phylorast_prep_trim %>% 
  dplyr::select(taxon_name_accepted)

art_presab_xy <- art_phylorast_prep_trim %>% 
  dplyr::select(decimalLongitude,decimalLatitude)
colnames(art_presab_xy) <- gsub("decimalL","l",colnames(art_presab_xy))

range(art_presab_xy$Longitude)
range(art_presab_xy$Latitude)

str(art_presab_xy)

longitude <- as.numeric(art_presab_xy$longitude)
latitude <- as.numeric(art_presab_xy$latitude)
xy <- cbind(longitude,latitude)
species <- as.character(art_presab_spp$taxon_name_accepted)

# run lets.presab.points
art_presab_pts <- lets.presab.points(xy,species, resol = 0.5) #this resol creates a ~55x55km cell near the equator

plot(art_presab_pts)

#can also plot individual species' dists?
plot(art_presab_pts,name = "Artocarpus altissimus")

# now back to reference for edemism calcs
#   https://gabferreira.github.io/phyloraster/articles/phyloraster-vignette.html#:~:text=phyloraster%20is%20an%20R%20package,weighted%20endemism%20and%20evolutionary%20distinctiveness.

str(art_presab_pts)
#Richness_Raster has raster layer

continents <- geodata::world(path = tempdir())

#species richness
art_richness <- rast.sr(art_presab_pts$Richness_Raster)
art_richness[art_richness == 0] <- NA
plot(art_richness, main = "Species richness",colNA = "transparent")
plot(continents, add = TRUE, border = "black", col = NA)

# #weighted endemism (funky to calculate robustly though)
# art_wer <- rast.we(x = art_presab_pts$Richness_Raster)
# art_wer[art_wer == 0] <- NA
# plot(art_wer$WE, main ="Weighted Endemism",colNA = "transparent")
# plot(continents, add = TRUE, border = "black", col = NA)

# #can also try to create equal area projection version of things
# area_weights <- terra::cellSize(art_presab_pts$Richness_Raster,unit = "m")
# 
# art_richness2 <- rast.sr(art_presab_pts$Richness_Raster, cell.area = area_weights)
# art_richness2[art_richness2 == 0] <- NA
# plot(art_richness2, main = "Species richness",colNA = "transparent")
# 
# art_wer2 <- rast.we(x = art_presab_pts$Richness_Raster, cell.area = area_weights)
# art_wer2[art_wer2 == 0] <- NA
# plot(art_wer2$WE, main ="Weighted Endemism",colNA = "transparent")
# plot(continents, add = TRUE, border = "black", col = NA)

#####collection density vs spp richness rasters#####
##what about ex-situ source points to compare against the full richness range?

all_pts2 <- Reduce(bind_rows, taxon_dfs)

#Ex_situ database is key filter here

all_pts2 <- all_pts2 %>% 
  dplyr::filter(database == "Ex_situ") %>% 
  dplyr::select(taxon_name_accepted,decimalLatitude,decimalLongitude,
                latlong_countryCode,rl_category) %>% 
  mutate(rl_category = case_when(
    rl_category == "not threatened" ~ "near threatened",
    .default = as.character(rl_category)
  ))

# make latitude and longitude numeric
all_pts2$decimalLatitude <- as.numeric(all_pts2$decimalLatitude)
all_pts2$decimalLongitude <- as.numeric(all_pts2$decimalLongitude)

art_phylorast_exsitu <- all_pts2 %>% 
  dplyr::filter(taxon_name_accepted != "Artocarpus altilis") %>% 
  dplyr::filter(decimalLongitude != -61.4298) %>% 
  dplyr::select(taxon_name_accepted,decimalLongitude,decimalLatitude)

colnames(art_phylorast_exsitu) <- gsub("decimalL","l",colnames(art_phylorast_exsitu))

longitude_ex <- as.numeric(art_phylorast_exsitu$longitude)
latitude_ex <- as.numeric(art_phylorast_exsitu$latitude)
xy_ex <- cbind(longitude_ex,latitude_ex)
colnames(xy_ex) <- gsub("_ex","",colnames(xy_ex))
species_ex <- as.character(art_phylorast_exsitu$taxon_name_accepted)

#create ex-situ richness raster
art_presab_ex <- lets.presab.points(xy_ex,species_ex, resol = 0.5) #this resol creates a ~55x55km cell near the equator

plot(art_presab_ex)

art_richness_ex <- rast.sr(art_presab_ex$Richness_Raster)
art_richness_ex[art_richness_ex == 0] <- NA
plot(art_richness_ex, main = "Species richness",colNA = "transparent")
plot(continents, add = TRUE, border = "black", col = NA)

#align ex-situ raster with species richness
art_richness_ex2 <- resample(art_richness_ex,art_richness,method="bilinear")

#normalize raster scales to 0-1 scores/cell
rast_normal_01 <- function(r){
  min_val <- minmax(r)[1,]
  max_val <- minmax(r)[2,]
  return((r-min_val)/(max_val-min_val))
}
art_richness_norm <- rast_normal_01(art_richness)
art_collection_norm <- rast_normal_01(art_richness_ex2)


#invert ex-situ richness
art_collection_norm_invert <- max(values(art_collection_norm),na.rm=T) - art_collection_norm

#add richness & inverted collection rasters together
priority_areas <- art_richness_norm + art_collection_norm_invert #could be either condition
priority_areas2 <- art_richness_norm * art_collection_norm_invert #must be both conditions

plot(priority_areas, main = "High Spp Richness & Low Ex-Situ Collections",
     colNA = "transparent")
plot(continents, add = TRUE, border = "black", col = NA)

plot(priority_areas2, main = "High Spp Richness & Low Ex-Situ Collections",
     colNA = "transparent")
plot(continents, add = TRUE, border = "black", col = NA)

#for useful/interesting visualization probably need to do this at ctry level?




